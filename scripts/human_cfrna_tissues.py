"""Committed version of the ARCHS4 gene-set step for the OSD-530 astronaut cfRNA comparison, plus the
specificity check asked for in expert review: repeat the test on every ARCHS4 tissue set and count how many
give p < 0.05. If liver is one of many, the result is not liver-specific. Exploratory only: gene-gene
correlation makes these Spearman p-values optimistic. Output: results/human_cfrna_tissues.csv"""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
R = "/home/claude/nasa"
exec(open(f"{R}/scripts/human_cfrna_test.py").read().split("rows = []")[0])   # reuse loading + join -> J
sets = {}
for line in open(f"{R}/data/genesets/archs4_tissues.gmt"):
    p = line.rstrip("\n").split("\t"); sets[p[0]] = {g.upper() for g in p[2:] if g}
rows = []
for name, gs in sets.items():
    d = J[J.index.isin(gs)]
    if len(d) < 50: continue
    for hv, mv in [("flight", "inflight"), ("flight", "returned"), ("post", "inflight"), ("post", "returned")]:
        r = spearmanr(d[mv], d[hv]); rows.append({"set": name, "n": len(d), "human": hv, "mouse": mv, "rho": round(r.correlation, 3), "p": r.pvalue})
T = pd.DataFrame(rows); T.to_csv(f"{R}/results/human_cfrna_tissues.csv", index=False)
fl = T[(T.human == "flight") & (T.mouse.isin(["inflight", "returned"]))]
print(T[T.set.str.contains("LIVER|HEPATOCYTE", case=False)].to_string(index=False))
for mv in ["inflight", "returned"]:
    x = fl[fl.mouse == mv]; print(mv, "sets tested:", len(x), "p<0.05:", int((x.p < 0.05).sum()), "expected ~", round(0.05 * len(x), 1))
