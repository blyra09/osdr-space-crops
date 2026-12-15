"""In-flight vs return-to-gravity liver response across OSDR rodent missions (Precision Health pilot).
Units (matched flight-vs-ground contrasts, ground group handled the same way as its flight group):
  on-orbit (euthanised on the ISS): OSD-47 (RR-1 CASIS), OSD-48 (RR-1 NASA, two preservation arms),
    OSD-137 (RR-3), OSD-245 ISS-terminal (RR-6), OSD-379 ISS-terminal young/old (RR-8)
  after return (dissected on Earth): OSD-173 (STS-135, 3.5-5.5 h after de-orbit), OSD-242 (RR-9),
    OSD-245 live return (RR-6), OSD-379 live return young/old (RR-8), OSD-463 (RR-23), OSD-686 (MHU-2)
Per gene: weighted meta-regression lfc ~ 1 + return (DerSimonian-Laird tau2), giving an in-flight
effect (intercept) and a return-minus-in-flight difference. Pathways (Hallmark) the same way.
Also leave-one-mission-out: does the in-flight signature from the other missions predict the
held-out on-orbit arm better than the return signature does? Outputs results/liver_context_*.csv."""
import glob, sys
import numpy as np, pandas as pd
from scipy.stats import norm, spearmanr
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, "/home/claude/nasa/scripts")
from meta_signature import fe, dl
from liver_common import symbols
R = "/home/claude/nasa"

A = pd.concat(pd.read_parquet(f) for f in glob.glob(f"{R}/data/arms_liver/*.parquet"))
A = A[A.study.isin(["OSD-47", "OSD-48", "OSD-137", "OSD-173", "OSD-242", "OSD-463", "OSD-686"]) & A.gene.str.startswith("ENSMUSG")]
A = A.assign(unit=A.study + np.where(A.arm.str.contains("Carcass"), " carcass", np.where(A.arm.str.contains("Upon euthanasia"), " dissected", "")))
u = fe(A, ["gene", "unit"])
# ISS-terminal and live-return arms of RR-6 and RR-8 (see liver_onorbit.py)
W = pd.read_csv(f"{R}/results/liver_onorbit.csv", index_col=0)
for c in [c for c in W if c.startswith("lfc|")]:
    name = c[4:]; p = W[f"p|{name}"].clip(1e-300, 1); l = W[c]
    se = (l / norm.isf(p / 2)).abs()
    u = pd.concat([u, pd.DataFrame({"gene": W.index, "unit": name, "lfc": l.values, "se": se.values})])
u = u.replace([np.inf, -np.inf], np.nan).dropna(); u = u[u.se > 0]
CTX = {"OSD-47": 0, "OSD-48 carcass": 0, "OSD-48 dissected": 0, "OSD-137": 0, "OSD-245 ISS": 0,
       "OSD-379 ISS young": 0, "OSD-379 ISS old": 0, "OSD-173": 1, "OSD-242": 1, "OSD-245 return": 1,
       "OSD-379 return young": 1, "OSD-379 return old": 1, "OSD-463": 1, "OSD-686": 1}
MISSION = {"OSD-47": "RR-1", "OSD-48 carcass": "RR-1", "OSD-48 dissected": "RR-1", "OSD-137": "RR-3",
           "OSD-245 ISS": "RR-6", "OSD-245 return": "RR-6", "OSD-379 ISS young": "RR-8", "OSD-379 ISS old": "RR-8",
           "OSD-379 return young": "RR-8", "OSD-379 return old": "RR-8", "OSD-173": "STS-135", "OSD-242": "RR-9",
           "OSD-463": "RR-23", "OSD-686": "MHU-2"}
u = u[u.unit.isin(CTX)]
u["ret"] = u.unit.map(CTX).astype(float)
n = u.groupby("gene").unit.nunique(); u = u[u.gene.isin(n[n >= 12].index)]

def metareg(df):
    tau2 = dl(df.rename(columns={"unit": "study"}), "study").tau2
    df = df.assign(w=1 / (df.se ** 2 + df.gene.map(tau2)))
    out = {}
    for g, d in df.groupby("gene"):
        X = np.column_stack([np.ones(len(d)), d.ret]); Wt = d.w.values
        cov = np.linalg.inv((X.T * Wt) @ X); b = cov @ ((X.T * Wt) @ d.lfc.values); se = np.sqrt(np.diag(cov))
        se_ret = np.sqrt(cov[0, 0] + cov[1, 1] + 2 * cov[0, 1])
        out[g] = [b[0], b[1], b[0] + b[1], 2 * norm.sf(abs(b[0] / se[0])), 2 * norm.sf(abs(b[1] / se[1])),
                  2 * norm.sf(abs((b[0] + b[1]) / se_ret)), se[0], se_ret]
    M = pd.DataFrame.from_dict(out, orient="index", columns=["inflight", "diff", "returned", "p_inflight", "p_diff", "p_returned", "se_inflight", "se_returned"])
    for k in ["inflight", "diff", "returned"]:
        M[f"fdr_{k}"] = multipletests(M[f"p_{k}"], method="fdr_bh")[1]
    return M

G = metareg(u).join(symbols())
G.sort_values("p_diff").to_csv(f"{R}/results/liver_context_genes.csv")
print("units:", u.unit.nunique(), "(on-orbit", int((u.drop_duplicates('unit').ret == 0).sum()), ", returned", int((u.drop_duplicates('unit').ret == 1).sum()), ") | genes:", len(G))
for k in ["inflight", "returned", "diff"]:
    print(f"FDR<0.05 {k}: {int((G[f'fdr_{k}'] < 0.05).sum())}")
print("Spearman(in-flight effect, returned effect) across all genes:", round(spearmanr(G.inflight, G.returned).correlation, 3))
top_in = G[G.fdr_inflight < 0.05]; top_re = G[G.fdr_returned < 0.05]
print("sign agreement of in-flight FDR genes in the returned estimate:", round((np.sign(top_in.inflight) == np.sign(top_in.returned)).mean(), 2) if len(top_in) else "n/a")
print(G.sort_values("p_inflight").head(10)[["SYMBOL", "inflight", "fdr_inflight", "returned", "fdr_returned"]].round(3).to_string())
print(G.sort_values("p_diff").head(10)[["SYMBOL", "inflight", "returned", "diff", "fdr_diff"]].round(3).to_string())

# pathways
sym = symbols(); u2 = u.assign(sym=u.gene.map(sym).astype(str).str.upper())
sets = {l.split("\t")[0]: set(x for x in l.rstrip("\n").split("\t")[2:] if x) for l in open(f"{R}/data/genesets/hallmark.gmt")}
rows = []
for name, genes in sets.items():
    g = u2[u2.sym.isin(genes)].groupby("unit").lfc.agg(["mean", "std", "count"])
    for unit, r in g.iterrows():
        rows.append({"gene": name, "unit": unit, "lfc": r["mean"], "se": r["std"] / np.sqrt(r["count"]), "ret": CTX[unit]})
P = metareg(pd.DataFrame(rows))
P.sort_values("p_diff").to_csv(f"{R}/results/liver_context_pathways.csv")
print("\npathways FDR<0.05 in-flight:", int((P.fdr_inflight < 0.05).sum()), "| returned:", int((P.fdr_returned < 0.05).sum()), "| differ:", int((P.fdr_diff < 0.05).sum()))
print(P.sort_values("p_diff").head(12)[["inflight", "fdr_inflight", "returned", "fdr_returned", "fdr_diff"]].round(3).to_string())

# leave-one-mission-out prediction of on-orbit arms
rows = []
for m in sorted(set(MISSION.values())):
    held = [k for k, v in MISSION.items() if v == m and CTX[k] == 0 and k in set(u.unit)]
    if not held: continue
    train = u[~u.unit.map(MISSION).eq(m)]
    M = metareg(train)
    for h in held:
        y = u[u.unit == h].set_index("gene").lfc
        idx = M.index.intersection(y.index)
        rows.append({"held_out": h, "rho_inflight_sig": spearmanr(M.loc[idx, "inflight"], y[idx]).correlation,
                     "rho_returned_sig": spearmanr(M.loc[idx, "returned"], y[idx]).correlation})
L = pd.DataFrame(rows); L.to_csv(f"{R}/results/liver_context_lomo.csv", index=False)
print("\nleave-one-mission-out, held-out on-orbit arms:"); print(L.round(3).to_string(index=False))
