"""Hardware-aware random-effects meta-analysis of Arabidopsis spaceflight arms.

Steps
1. Load flight-vs-ground arms; drop duplicate-sample studies and suborbital flights.
2. Within each study, combine arms with inverse-variance fixed effect (pilot simplification:
   ignores correlation from shared ground controls, which makes within-study SEs optimistic).
3. Across studies, DerSimonian-Laird random effects per gene -> pooled lfc, SE, p, tau2, I2.
4. Within each hardware class, repeat 2-3 to get a class-level effect.
5. Core signature: BH FDR < 0.05 on the pooled effect AND same-sign nominal p < 0.05 in at
   least 3 of the 4 hardware classes. Leave-one-study-out (LOSO) sign stability is reported.
Outputs: results/arabidopsis_meta.csv, results/core_signature.csv
"""
import glob, os
import numpy as np, pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

ROOT = "/home/claude/nasa"
DROP = {"OSD-193", "OSD-281"}          # WT arms share samples with OSD-218 (lfc r = 0.97 / 0.88)
SUBORBITAL = {"OSD-406"}
HARDWARE = {"OSD-37": "BRIC", "OSD-38": "BRIC", "OSD-321": "BRIC",
            "OSD-217": "Veggie", "OSD-218": "Veggie", "OSD-427": "Veggie",
            "OSD-314": "EMCS", "OSD-437": "EMCS",
            "OSD-120": "CARA", "OSD-678": "CARA"}

def fe(df, keys):
    w = 1 / df.se ** 2
    g = df.assign(w=w, wl=w * df.lfc).groupby(keys)
    out = g[["w", "wl"]].sum()
    out["lfc"] = out.wl / out.w
    out["se"] = np.sqrt(1 / out.w)
    return out[["lfc", "se"]].reset_index()

def dl(df, unit):
    """DerSimonian-Laird across `unit` per gene. df has gene, unit, lfc, se."""
    w = 1 / df.se ** 2
    d = df.assign(w=w, wl=w * df.lfc, w2=w ** 2)
    g = d.groupby("gene")
    sw, swl, sw2, k = g.w.sum(), g.wl.sum(), g.w2.sum(), g.size()
    mu_fe = swl / sw
    q = d.assign(m=d.gene.map(mu_fe)).eval("w*(lfc-m)**2").groupby(d.gene).sum()
    c = sw - sw2 / sw
    tau2 = ((q - (k - 1)) / c).clip(lower=0).fillna(0)
    d["wr"] = 1 / (d.se ** 2 + d.gene.map(tau2))
    g2 = d.assign(wrl=d.wr * d.lfc).groupby("gene")
    mu = g2.wrl.sum() / g2.wr.sum()
    se = np.sqrt(1 / g2.wr.sum())
    i2 = ((q - (k - 1)) / q).clip(lower=0).fillna(0)
    res = pd.DataFrame({"lfc": mu, "se": se, "k": k, "tau2": tau2, "I2": i2})
    res["p"] = 2 * norm.sf((res.lfc / res.se).abs())
    return res

def main():
    arms = pd.concat(pd.read_parquet(f) for f in glob.glob(f"{ROOT}/data/arms_plant/*.parquet"))
    arms = arms[~arms.study.isin(DROP | SUBORBITAL)]
    arms = arms[arms.gene.str.match(r"^AT[1-5CM]G\d{5}$")]
    arms["hw"] = arms.study.map(HARDWARE)
    st = fe(arms, ["gene", "study"])
    st["hw"] = st.study.map(HARDWARE)
    # require gene measured in >= 6 of the studies
    nst = st.groupby("gene").study.nunique()
    st = st[st.gene.isin(nst[nst >= 6].index)]
    pooled = dl(st, "study")
    pooled["fdr"] = multipletests(pooled.p, method="fdr_bh")[1]
    for hw, sub in st.groupby("hw"):
        r = dl(sub, "study")
        pooled[f"lfc_{hw}"] = r.lfc
        pooled[f"p_{hw}"] = r.p
    hws = sorted(st.hw.unique())
    agree = sum(((np.sign(pooled[f"lfc_{h}"]) == np.sign(pooled.lfc)) & (pooled[f"p_{h}"] < 0.05)).astype(int) for h in hws)
    pooled["hw_classes_agree"] = agree
    # leave-one-study-out sign stability
    studies = sorted(st.study.unique())
    stab = pd.Series(0, index=pooled.index)
    for s in studies:
        r = dl(st[st.study != s], "study")
        stab = stab.add(((np.sign(r.lfc) == np.sign(pooled.lfc.reindex(r.index))) & (r.p < 0.05)).astype(int), fill_value=0)
    pooled["loso_stable"] = stab.reindex(pooled.index).fillna(0) / len(studies)
    pooled["core"] = (pooled.fdr < 0.05) & (pooled.hw_classes_agree >= 3)
    os.makedirs(f"{ROOT}/results", exist_ok=True)
    pooled.sort_values("p").to_csv(f"{ROOT}/results/arabidopsis_meta.csv")
    core = pooled[pooled.core].sort_values("p")
    core.to_csv(f"{ROOT}/results/core_signature.csv")
    print("studies:", studies)
    print("genes tested:", len(pooled), "| FDR<0.05:", int((pooled.fdr < 0.05).sum()),
          "| core (FDR<0.05 & >=3/4 hardware classes):", len(core),
          "| core up/down:", int((core.lfc > 0).sum()), "/", int((core.lfc < 0).sum()),
          "| core with LOSO stability >= 0.9:", int((core.loso_stable >= 0.9).sum()))
    print("median I2 all vs core:", round(pooled.I2.median(), 2), round(core.I2.median(), 2))

if __name__ == "__main__":
    main()
