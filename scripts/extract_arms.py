"""Extract matched spaceflight-vs-ground contrasts ("arms") from GeneLab DGE tables.

An arm is a GeneLab contrast (A)v(B) where one group is flight and the other ground,
and every other factor (genotype, tissue, age, light) is identical. Optionally the
flight side may carry a gravity label "uG" while the ground side carries "1G on Earth".
Mutant genotypes are excluded unless KEEP_MUTANTS is set, so the core signature is
built from wild-type lines.

Output: one long-format parquet per study with gene, arm, lfc (flight over ground), se, p.
Usage: python extract_arms.py DGE_DIR OUT_DIR ID_COLUMN [--mutants]
"""
import glob, os, re, sys
import numpy as np, pandas as pd
from scipy.stats import norm

FLIGHT = re.compile(r"^(space ?flight|suborbital flight|flight)$", re.I)
GROUND = re.compile(r"^ground ?control$", re.I)
GRAV_OK_FLIGHT = re.compile(r"^(ug|micro-?g|microgravity)$", re.I)
GRAV_OK_GROUND = re.compile(r"^1g on earth$", re.I)
WILDTYPE = re.compile(r"^(col-0|ws|ws-2|ler-0|cvi-0|wild type|wassilewskija ecotype|c57bl/6j?|.*bl/6.*|balb/c.*)$", re.I)
GENOTYPE_HINT = re.compile(r"(sku|phy|bzip|ire1|elp2|met1|ko|knock|mutant|-/-|transgenic|mdx)", re.I)

def parse_group(g):
    toks = [t.strip() for t in g.split("&")]
    status = gravity = None
    rest = []
    for t in toks:
        if FLIGHT.match(t):
            status = "FLT"
        elif GROUND.match(t):
            status = "GC"
        elif GRAV_OK_FLIGHT.match(t) or GRAV_OK_GROUND.match(t) or "centrifug" in t.lower() or re.match(r"^[\d.]+ ?g", t, re.I):
            gravity = t
        else:
            rest.append(t)
    return status, gravity, frozenset(rest)

def matched(a, b, keep_mutants):
    sa, ga, ra = parse_group(a)
    sb, gb, rb = parse_group(b)
    if {sa, sb} != {"FLT", "GC"} or ra != rb:
        return None
    gf = ga if sa == "FLT" else gb
    gg = gb if sa == "FLT" else ga
    if gf is not None and not GRAV_OK_FLIGHT.match(gf):
        return None  # partial-g or 1g centrifuge arm: not a plain flight-vs-ground contrast
    if gg is not None and not GRAV_OK_GROUND.match(gg):
        return None
    if not keep_mutants and any(GENOTYPE_HINT.search(t) for t in ra):
        return None
    return "FLT_first" if sa == "FLT" else "GC_first"

def main(dge_dir, out_dir, idcol, keep_mutants=False):
    os.makedirs(out_dir, exist_ok=True)
    for f in sorted(glob.glob(os.path.join(dge_dir, "*differential_expression*.csv"))):
        study = os.path.basename(f).split("__")[0]
        cols = pd.read_csv(f, nrows=0).columns
        arms = []
        for c in cols:
            m = re.match(r"^Log2fc_\((.*)\)v\((.*)\)$", c)
            if m:
                orient = matched(m.group(1), m.group(2), keep_mutants)
                if orient:
                    arms.append((c, m.group(1), m.group(2), orient))
        # keep one orientation per pair
        seen, uniq = set(), []
        for c, a, b, o in arms:
            key = frozenset([a, b])
            if key not in seen:
                seen.add(key); uniq.append((c, a, b, o))
        if not uniq:
            print(study, "no matched arms"); continue
        use = [idcol] + [x for c, a, b, o in uniq for x in (c, c.replace("Log2fc_", "Stat_"), c.replace("Log2fc_", "P.value_"))]
        use = [u for u in use if u in cols]
        df = pd.read_csv(f, usecols=use)
        parts = []
        for c, a, b, o in uniq:
            lfc = df[c].astype(float)
            sign = 1.0 if o == "FLT_first" else -1.0
            stat_c, p_c = c.replace("Log2fc_", "Stat_"), c.replace("Log2fc_", "P.value_")
            if stat_c in df:
                se = (lfc / df[stat_c].astype(float)).abs()
            else:
                z = norm.isf(df[p_c].astype(float).clip(1e-300, 1) / 2)
                se = (lfc / z).abs()
            flt = a if o == "FLT_first" else b
            parts.append(pd.DataFrame({"gene": df[idcol].astype(str).str.upper(), "study": study,
                                       "arm": f"{study}|{flt}", "lfc": sign * lfc, "se": se,
                                       "p": df[p_c].astype(float) if p_c in df else np.nan}))
        out = pd.concat(parts).replace([np.inf, -np.inf], np.nan).dropna(subset=["lfc", "se"])
        out = out[out.se > 0]
        out.to_parquet(os.path.join(out_dir, f"{study}.parquet"))
        print(study, len(uniq), "arms:", [a for _, a, _, _ in uniq] if len(uniq) < 6 else len(uniq), "genes", out.gene.nunique(), flush=True)

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], "--mutants" in sys.argv)
