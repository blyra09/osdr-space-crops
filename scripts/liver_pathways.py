"""Pathway-level liver pilot: does the spaceflight response depend on host factors?
Gene sets: MSigDB Hallmark 2020 (via Enrichr). Human symbols matched to mouse symbols by upper-case
(approximate orthology; pilot simplification). Per unit: pathway score = mean flight-vs-ground log2FC
over set genes, SE = SD/sqrt(n) (ignores gene-gene correlation, so SEs are optimistic).
Per pathway: DerSimonian-Laird pooled score across units, then weighted meta-regression
score ~ male + BALB/c + age (per 10 weeks). Output results/liver_pathways.csv."""
import sys
import numpy as np, pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, "/home/claude/nasa/scripts")
from meta_signature import dl
from liver_common import units, symbols, R

u = units(); sym = symbols()
u["sym"] = u.gene.map(sym).astype(str).str.upper()
sets = {}
for line in open(f"{R}/data/genesets/hallmark.gmt"):
    p = line.rstrip("\n").split("\t"); sets[p[0]] = {g for g in p[2:] if g}
rows = []
for name, genes in sets.items():
    d = u[u.sym.isin(genes)]
    g = d.groupby("unit").lfc.agg(["mean", "std", "count"])
    for unit, r in g.iterrows():
        rows.append({"gene": name, "unit": unit, "lfc": r["mean"], "se": r["std"] / np.sqrt(r["count"]), "n": r["count"]})
P = pd.DataFrame(rows)
pooled = dl(P.rename(columns={"unit": "study"}), "study")
pooled["fdr"] = multipletests(pooled.p, method="fdr_bh")[1]
host = u.drop_duplicates("unit").set_index("unit")[["male", "balbc", "age10"]]
P = P.join(host, on="unit")
P["w"] = 1 / (P.se ** 2 + P.gene.map(pooled.tau2))
res = {}
for name, d in P.groupby("gene"):
    X = np.column_stack([np.ones(len(d)), d.male, d.balbc, d.age10]); W = d.w.values
    cov = np.linalg.inv((X.T * W) @ X); b = cov @ ((X.T * W) @ d.lfc.values); se = np.sqrt(np.diag(cov))
    res[name] = np.r_[b, 2 * norm.sf(np.abs(b / se))]
M = pd.DataFrame.from_dict(res, orient="index", columns=["b0", "b_male", "b_balbc", "b_age10", "p0", "p_male", "p_balbc", "p_age10"])
for k in ["male", "balbc", "age10"]:
    M[f"fdr_{k}"] = multipletests(M[f"p_{k}"], method="fdr_bh")[1]
out = pooled.join(M).sort_values("p")
out.to_csv(f"{R}/results/liver_pathways.csv")
pd.set_option("display.width", 250)
print("pathways:", len(out), "| pooled FDR<0.05:", int((out.fdr < 0.05).sum()))
print(out.head(15)[["lfc", "fdr", "I2", "b_male", "fdr_male", "b_balbc", "fdr_balbc", "b_age10", "fdr_age10"]].round(3).to_string())
for k in ["male", "balbc", "age10"]:
    s = out[out[f"fdr_{k}"] < 0.05]
    print(f"\n{k}: {len(s)} pathways FDR<0.05:", s.index.tolist()[:12])
