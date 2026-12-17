"""OSD-375 confirmatory transfer test, run exactly as in the frozen plan (freeze/brachy_analysis_plan.txt,
sha256 5e146c04...), with the quantification deviation recorded in deviations.txt before any data were quantified.

Per tissue (root, shoot), all three accessions (Bd21, Bd21-3, Gaz8; 4 flight + 4 ground each):
  counts   kallisto est_counts summed to genes (BRADI ...v3); keep genes with >= 10 counts in >= 3 samples
  t        log2 CPM; flight-minus-ground difference averaged over accessions (accession as a block), divided by
           the pooled within-cell SD (cells = accession x condition) plus its median (moderation, as for tomato)
  primary  Spearman rho between the frozen Arabidopsis pooled z (mean over Arabidopsis genes mapping to one BRADI
           gene) and t, over all mapped genes; one-sided H1 rho > 0
  null     sample-label relabelling WITHIN accession (5,000 random relabellings; exact enumeration is 70^3);
           p = (1 + #null >= obs) / (1 + N); Holm across the two tissues; one-sided 95% upper bound = rho + 1.645 sd_null
  secondary  CAMERA-style test of the frozen top-200 up-minus-down mean t (variance inflated by inter-gene
           correlation); sign agreement for core26 / core48 (and one-to-one orthologs only)
  ceiling  (declared before data) Spearman between t from Bd21 alone and t from Bd21-3 alone, and the other pairs
Outputs results to brachy_results.csv and prints a summary."""
import glob, gzip, re, itertools, numpy as np, pandas as pd
from scipy.stats import rankdata, norm
B = "/home/claude/brachy"; RNG = np.random.default_rng(20261214); NPERM = 5000

# transcript -> gene map from the Ensembl cDNA headers
t2g = {}
with gzip.open(f"{B}/Brachypodium_distachyon.Brachypodium_distachyon_v3.0.cdna.all.fa.gz", "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            t2g[line[1:].split()[0]] = re.search(r"gene:(\S+)", line).group(1)
S = pd.read_csv(glob.glob(f"{B}/isa/s_*")[0], sep="\t").set_index("Sample Name")
import os
meta = pd.DataFrame({"acc": S["Factor Value[Accession]"], "tissue": S["Factor Value[Organism Part]"].str.replace("Plant ", ""),
                     "flt": S["Factor Value[Spaceflight]"].eq("Space Flight")})
meta = meta.drop([x for x in os.environ.get("EXCLUDE", "").split(",") if x])
OUT = os.environ.get("OUT", "brachy_results")
cnt = {}
for s in meta.index:
    a = pd.read_csv(f"{B}/{os.environ.get("QDIR", "q")}/{s}/abundance.tsv", sep="\t", usecols=["target_id", "est_counts"])
    cnt[s] = a.assign(g=a.target_id.map(t2g)).groupby("g").est_counts.sum()
cnt = pd.DataFrame(cnt)
P = pd.read_csv(os.environ.get("PRED", f"{B}/../nasa/results/brachy_predictions.csv"), index_col=0)
z = P.groupby("bd").z.mean()
top = P[P.set_top200]; up = set(top[top.lfc > 0].bd); dn = set(top[top.lfc < 0].bd)

def tstat(X, flt, acc):
    """X genes x samples; flt bool; acc labels. Block on accession."""
    d = np.zeros(X.shape[0]); rss = np.zeros(X.shape[0]); n = 0; k = 0; cells = []
    for a in np.unique(acc):
        m = acc == a; f, g = X[:, m & flt], X[:, m & ~flt]
        d += f.mean(1) - g.mean(1); k += 1
        rss += ((f - f.mean(1, keepdims=True)) ** 2).sum(1) + ((g - g.mean(1, keepdims=True)) ** 2).sum(1)
        n += f.shape[1] + g.shape[1]; cells.append((f.shape[1], g.shape[1]))
    d /= k; s = np.sqrt(rss / (n - 2 * k))
    se = s * np.sqrt(sum(1 / a + 1 / b for a, b in cells)) / k
    return d / (se + np.median(se))

rows, ceil_rows = [], []
for tis in ["Roots", "Shoots"]:
    m = meta[meta.tissue == tis]; C = cnt[m.index]; C = C[(C >= 10).sum(1) >= 3]
    X = np.log2(C / C.sum() * 1e6 + 1).values; genes = C.index
    flt, acc = m.flt.values, m.acc.values
    has = genes.isin(z.index); zr = rankdata(z.reindex(genes)[has].values)
    def rho_of(fl):
        return np.corrcoef(zr, rankdata(tstat(X, fl, acc)[has]))[0, 1]
    obs = rho_of(flt)
    null = np.empty(NPERM)
    for i in range(NPERM):
        fl = flt.copy()
        for a in np.unique(acc):
            ix = np.where(acc == a)[0]; fl[ix] = RNG.permutation(fl[ix])
        null[i] = rho_of(fl)
    p = (1 + (null >= obs).sum()) / (1 + NPERM)
    t = tstat(X, flt, acc)
    # secondary: CAMERA-style top-200 up minus down
    iu, idn = genes.isin(up), genes.isin(dn)
    res = np.hstack([X[:, (acc == a) & (flt == f)] - X[:, (acc == a) & (flt == f)].mean(1, keepdims=True)
                     for a in np.unique(acc) for f in (True, False)])
    def vif(ix):
        R = np.corrcoef(res[ix]); q = len(ix); rb = (R.sum() - q) / (q * (q - 1)); return 1 + (q - 1) * rb
    pool = np.where(has)[0]; diff = t[iu].mean() - t[idn].mean()
    zc = diff / np.sqrt(t[pool].var() * (vif(np.where(iu)[0]) / iu.sum() + vif(np.where(idn)[0]) / idn.sum()))
    sec = {}
    for name, col in [("core26", "set_core26"), ("core48", "set_core48")]:
        sub = P[P[col]].drop_duplicates("bd").set_index("bd")
        tt = pd.Series(t, index=genes).reindex(sub.index).dropna()
        agree = (np.sign(tt) == np.sign(sub.lfc.reindex(tt.index))).mean()
        o2o = sub[sub.type == "ortholog_one2one"].index.intersection(tt.index)
        agree1 = (np.sign(tt[o2o]) == np.sign(sub.lfc[o2o])).mean() if len(o2o) else np.nan
        sec[name] = (len(tt), round(agree, 3), len(o2o), round(agree1, 3) if len(o2o) else None)
    rows.append({"tissue": tis, "samples": len(m), "genes_tested": len(genes), "genes_mapped": int(has.sum()),
                 "rho": round(obs, 4), "p_one_sided": round(p, 4), "p_lower_tail_exploratory": round((1 + (null <= obs).sum()) / (1 + NPERM), 4), "null_sd": round(null.std(), 4),
                 "rho_upper95": round(obs + 1.645 * null.std(), 4), "top200_up_dn": f"{int(iu.sum())}/{int(idn.sum())}",
                 "top200_diff_t": round(diff, 3), "top200_camera_p_one_sided": round(norm.sf(zc), 4),
                 "core26_n_agree_n1to1_agree1to1": sec["core26"], "core48_n_agree_n1to1_agree1to1": sec["core48"]})
    # noise ceiling between accession pairs
    for a1, a2 in itertools.combinations(np.unique(acc), 2):
        t1 = tstat(X[:, acc == a1], flt[acc == a1], acc[acc == a1]); t2 = tstat(X[:, acc == a2], flt[acc == a2], acc[acc == a2])
        ceil_rows.append({"tissue": tis, "pair": f"{a1} vs {a2}", "rho": round(np.corrcoef(rankdata(t1[has]), rankdata(t2[has]))[0, 1], 3)})
R = pd.DataFrame(rows)
ps = R.p_one_sided.values; o = np.argsort(ps); holm = np.empty(2)
holm[o[0]] = min(1, ps[o[0]] * 2); holm[o[1]] = min(1, max(holm[o[0]], ps[o[1]]))
R["p_holm"] = holm.round(4)
R.to_csv(f"{B}/{OUT}.csv", index=False); pd.DataFrame(ceil_rows).to_csv(f"{B}/{OUT}_noise_ceiling.csv", index=False)
pd.set_option("display.width", 250); print(R.T.to_string()); print(pd.DataFrame(ceil_rows).to_string(index=False))
