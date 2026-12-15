"""Permutation null for the liver in-flight vs return comparison (asked for in expert review).
Per gene: tau2 from DerSimonian-Laird over all 14 units (held fixed), weights w = 1/(se^2 + tau2). For a labelling of
the 14 units into two groups of 7, group means m0, m1 (inverse-variance), difference z = (m1 - m0)/sqrt(1/W0 + 1/W1).
Statistics: Spearman(m0, m1) over genes; number of genes with |z| > 3.29 (p < 0.001); number of genes with
group-1 |z1| > 3.29. All C(14,7) = 3,432 relabellings are enumerated (exact null). A second, mission-blocked null
keeps every RR-6 and RR-8 orbit/return pair split across the groups (as in the real design).
Output: results/liver_permutation.csv"""
import itertools, numpy as np, pandas as pd, sys
from scipy.stats import rankdata
R = "/home/claude/nasa"
sys.path.insert(0, f"{R}/scripts")
from meta_signature import dl
src = open(f"{R}/scripts/liver_context.py").read()
exec(src.split('n = u.groupby("gene")')[0])            # u (gene, unit, lfc, se), CTX
n = u.groupby("gene").unit.nunique(); u = u[u.gene.isin(n[n >= 12].index)]
units = sorted(CTX); L = u.pivot_table(index="gene", columns="unit", values="lfc")[units]
S = u.pivot_table(index="gene", columns="unit", values="se")[units]
tau2 = dl(u.rename(columns={"unit": "study"}), "study").tau2.reindex(L.index).fillna(0)
W = (1 / (S.pow(2).add(tau2, axis=0))).where(L.notna(), 0).values; Lv = L.fillna(0).values
WL = W * Lv
def stat(mask):                                           # mask: True = group 1 ("return")
    W1, W0 = W[:, mask].sum(1), W[:, ~mask].sum(1)
    ok = (W1 > 0) & (W0 > 0)
    m1, m0 = WL[:, mask].sum(1)[ok] / W1[ok], WL[:, ~mask].sum(1)[ok] / W0[ok]
    z = (m1 - m0) / np.sqrt(1 / W1[ok] + 1 / W0[ok]); z1 = m1 * np.sqrt(W1[ok]); z0 = m0 * np.sqrt(W0[ok])
    rho = np.corrcoef(rankdata(m0), rankdata(m1))[0, 1]
    return rho, int((np.abs(z) > 3.29).sum()), int((np.abs(z1) > 3.29).sum()), int((np.abs(z0) > 3.29).sum())
real = np.array([CTX[x] == 1 for x in units])
obs = stat(real)
pairs = [("OSD-245 ISS", "OSD-245 return"), ("OSD-379 ISS young", "OSD-379 return young"), ("OSD-379 ISS old", "OSD-379 return old")]
idx = {x: i for i, x in enumerate(units)}
rows = []
for comb in itertools.combinations(range(14), 7):
    m = np.zeros(14, bool); m[list(comb)] = True
    blocked = all(m[idx[a]] != m[idx[b]] for a, b in pairs)
    rows.append((*stat(m), blocked))
N = pd.DataFrame(rows, columns=["rho", "n_diff", "n_g1", "n_g0", "blocked"])
N.to_csv(f"{R}/results/liver_permutation.csv", index=False)
print("genes:", len(L), "| observed rho, n_diff(p<.001), n_return(p<.001), n_inflight(p<.001):", [round(obs[0], 3), *obs[1:]])
for name, d in [("all 3432 relabellings", N), (f"mission-blocked ({int(N.blocked.sum())})", N[N.blocked])]:
    print(name, "| P(rho <= obs):", round((d.rho <= obs[0]).mean(), 3), "| null rho median", round(d.rho.median(), 3),
          "| P(n_diff >= obs):", round((d.n_diff >= obs[1]).mean(), 3), "| null n_diff median", d.n_diff.median(),
          "| P(max(n_g1,n_g0) >= obs return count):", round((np.maximum(d.n_g1, d.n_g0) >= obs[2]).mean(), 3),
          "| P(|n_g1-n_g0| >= obs gap):", round(((d.n_g1 - d.n_g0).abs() >= abs(obs[2] - obs[3])).mean(), 3))
