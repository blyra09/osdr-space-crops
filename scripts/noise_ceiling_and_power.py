"""Two numbers asked for in the second judging round.
(1) Noise ceiling for the tomato transfer correlation: the Spearman correlation between the flight-vs-ground moderated t
    of the blue-rich and red-rich arms of the same tissue (two independent replicate experiments of 'flight'), over the
    same mapped orthologs. A transfer rho can be compared with this ceiling (rho / ceiling).
(2) Liver power figures behind the Precision Health text: minimum detectable state difference (80% power) from the
    pilot standard errors, per gene at p < 0.05 and at p < 1e-4 (roughly FDR 0.05 over ~19k genes), and per Hallmark
    pathway (mean log2FC scale, p < 0.05 and Bonferroni over 50 pathways)."""
import numpy as np, pandas as pd
from scipy.stats import norm, rankdata
R = "/home/claude/nasa"
src = open(f"{R}/scripts/tomato_transfer_v2.py").read().split("rows = []")[0]
exec(src)
def tvec(t, l):
    cols = [c for c in cnt.columns if (("Root" in c) == (t == "Root")) and (l in c)]
    c = cnt[cols]; c = c[(c >= 10).sum(1) >= 3]; X = np.log2(c / c.sum() * 1e6 + 1)
    return pd.Series(mod_t(X.values, np.array(["-Flt-" in s for s in c.columns])), index=X.index)
for t in ["Leaf", "Root"]:
    b, r = tvec(t, "Blue"), tvec(t, "Red"); g = b.index.intersection(r.index).intersection(zmap.dropna().index)
    ceil = np.corrcoef(rankdata(b[g]), rankdata(r[g]))[0, 1]
    print(f"{t}: noise ceiling (blue-arm t vs red-arm t, {len(g)} orthologs) rho = {ceil:.3f}")
G = pd.read_csv(f"{R}/results/liver_context_genes.csv", index_col=0)
P = pd.read_csv(f"{R}/results/liver_context_pathways.csv", index_col=0)
sg = np.sqrt(G.se_inflight ** 2 + G.se_returned ** 2).median()
sp = np.sqrt(P.se_inflight ** 2 + P.se_returned ** 2).median()
z = lambda a: norm.isf(a / 2) + norm.isf(0.2)
print(f"liver gene: median SE(diff) {sg:.3f}; MDE p<0.05 {z(0.05)*sg:.2f}; MDE p<1e-4 {z(1e-4)*sg:.2f} log2")
print(f"liver pathway: median SE(diff) {sp:.3f}; MDE p<0.05 {z(0.05)*sp:.3f}; MDE Bonferroni/50 {z(0.05/50)*sp:.3f} (mean log2FC)")
