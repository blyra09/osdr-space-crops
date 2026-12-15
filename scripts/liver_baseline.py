"""Baseline for the in-flight vs return comparison, added after expert review: pairwise Spearman correlation of
per-unit liver flight effects, summarised within on-orbit units, within return units and across the two groups.
If within-group agreement is no higher than across-group agreement, the units do not form two coherent states.
Also a muscle-contamination score per unit (mean lfc of Acta1, Ckm, Myh4, Mylpf, Tnnt3) and the clock gene Dbp.
Output: results/liver_baseline_pairs.csv, results/liver_unit_qc.csv"""
import numpy as np, pandas as pd, itertools
R = "/home/claude/nasa"
src = open(f"{R}/scripts/liver_context.py").read()
exec(src.split('n = u.groupby("gene")')[0])           # builds u (gene, unit, lfc, se) and CTX
W = u.pivot_table(index="gene", columns="unit", values="lfc").dropna()
C = W.rank().corr()
rows = []
for a, b in itertools.combinations(W.columns, 2):
    grp = "within on-orbit" if CTX[a] == CTX[b] == 0 else "within return" if CTX[a] == CTX[b] == 1 else "across"
    rows.append({"a": a, "b": b, "group": grp, "rho": round(C.loc[a, b], 3)})
P = pd.DataFrame(rows); P.to_csv(f"{R}/results/liver_baseline_pairs.csv", index=False)
print("genes:", len(W)); print(P.groupby("group").rho.describe()[["count", "mean", "50%", "min", "max"]].round(3))
muscle = {"ENSMUSG00000031972", "ENSMUSG00000030399", "ENSMUSG00000057003", "ENSMUSG00000061086", "ENSMUSG00000061723"}
q = u.pivot_table(index="gene", columns="unit", values="lfc")
qc = pd.DataFrame({"state": pd.Series(CTX), "muscle_score": q.reindex(list(muscle)).mean(), "Dbp": q.reindex(["ENSMUSG00000059824"]).iloc[0]}).round(2)
qc.to_csv(f"{R}/results/liver_unit_qc.csv"); print(qc.sort_values("state").to_string())
