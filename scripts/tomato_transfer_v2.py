"""Higher-power version of the Arabidopsis -> tomato transfer test (added after review; NOT part of the frozen test).
Why: the frozen test used 16-20 core genes, so it had ~21% power. Here every Arabidopsis-tomato ortholog pair is used.
Arabidopsis: signed z (pooled lfc / se) for every gene in the 10-study meta-analysis.
Tomato: per arm, log2 CPM (genes >= 10 counts in >= 3 samples), moderated t for flight vs ground (s0 = median SD).
Statistics per arm:
  rho  = Spearman(Arabidopsis z, tomato t) over all mapped genes (best-identity ortholog per Arabidopsis gene)
  diff = mean tomato t of the frozen top-200 Arabidopsis UP genes minus that of the top-200 DOWN genes
Null: EXACT enumeration of every flight/ground relabelling of the arm's samples (keeps gene-gene correlation, the
test the reviewer asked for). p is two-sided: share of relabellings with |stat| >= |observed|. Variant B drops
libraries < 1.5 M counts. Output: results/tomato_transfer_v2.csv"""
import itertools, numpy as np, pandas as pd
from scipy.stats import rankdata
R = "/home/claude/nasa"
cnt = pd.read_csv(f"{R}/data/crops/OSD-767__GLDS-709_rna_seq_STAR_Unnormalized_Counts_GLbulkRNAseq.csv", index_col=0)
cnt.index = cnt.index.str.replace("gene-", "").str.replace(r"\.\d+$", "", regex=True); cnt = cnt.groupby(level=0).sum()
A = pd.read_csv(f"{R}/results/arabidopsis_meta.csv", index_col=0); A["z"] = A.lfc / A.se
O = pd.read_csv(f"{R}/data/orth_slgca000188115v5cm.tsv", sep="\t").dropna()
O.columns = ["atg", "sl", "type", "pid"]; O = O[O.type.str.startswith("ortholog")]; O["sl"] = O.sl.str.replace("gene-", "").str.replace(r"\.\d+$", "", regex=True); O = O.sort_values("pid", ascending=False).drop_duplicates("atg")
O = O[O.atg.isin(A.index)]
zmap = O.assign(z=O.atg.map(A.z)).groupby("sl").z.mean()            # tomato gene -> Arabidopsis z
P = pd.read_csv(f"{R}/results/tomato_predictions.csv", index_col=0)
top = P[P.set_top200]; up = set(top[top.lfc > 0].sl.dropna()); dn = set(top[top.lfc < 0].sl.dropna())

def mod_t(X, g):                       # X genes x samples (log CPM), g boolean flight mask
    a, b = X[:, g], X[:, ~g]
    d = a.mean(1) - b.mean(1)
    s = np.sqrt(a.var(1, ddof=1) / a.shape[1] + b.var(1, ddof=1) / b.shape[1])
    return d / (s + np.median(s))

rows = []
for variant, mindepth in [("all libraries", 0), ("libraries >= 1.5 M", 1.5e6)]:
    for t in ["Leaf", "Root"]:
        for l in ["Blue", "Red"]:
            cols = [c for c in cnt.columns if (("Root" in c) == (t == "Root")) and (l in c)]
            c = cnt[cols]; c = c.loc[:, c.sum() >= mindepth]
            c = c[(c >= 10).sum(1) >= 3]
            X = np.log2(c / c.sum() * 1e6 + 1)
            genes = X.index; flt = np.array(["-Flt-" in s for s in c.columns])
            zm = zmap.reindex(genes); has = zm.notna().values; zr = rankdata(zm[has].values)
            iu = genes.isin(up); idn = genes.isin(dn)
            Xv = X.values
            def stats(mask):
                tt = mod_t(Xv, mask)
                tr = rankdata(tt[has]); rho = np.corrcoef(zr, tr)[0, 1]
                return rho, tt[iu].mean() - tt[idn].mean()
            obs = stats(flt)
            n, k = len(flt), int(flt.sum()); null = []
            for comb in itertools.combinations(range(n), k):
                m = np.zeros(n, bool); m[list(comb)] = True; null.append(stats(m))
            null = np.array(null)
            # competitive null: random gene sets of the same sizes among expressed tomato genes that have orthologs,
            # with inter-gene correlation inflation (CAMERA-style VIF) from the within-group residuals
            tt = mod_t(Xv, flt); pool = np.where(has)[0]; rg = np.random.default_rng(7)
            nu, nd = int(iu.sum()), int(idn.sum())
            comp = np.array([tt[rg.choice(pool, nu, replace=False)].mean() - tt[rg.choice(pool, nd, replace=False)].mean() for _ in range(10000)])
            res_ = np.hstack([Xv[:, flt] - Xv[:, flt].mean(1, keepdims=True), Xv[:, ~flt] - Xv[:, ~flt].mean(1, keepdims=True)])
            def vif(ix):
                Rm = np.corrcoef(res_[ix]); m = len(ix); rbar = (Rm.sum() - m) / (m * (m - 1)); return 1 + (m - 1) * rbar, rbar
            vu, ru = vif(np.where(iu)[0]); vd, rd = vif(np.where(idn)[0])
            sig2 = tt[pool].var(); zc = (obs[1] - (tt[pool].mean() * 0)) / np.sqrt(sig2 * (vu / nu + vd / nd))   # CAMERA-style: set means vs pool, variance inflated by VIF
            rows.append({"variant": variant, "arm": f"{t}-{l}", "n_flt": k, "n_gnd": n - k, "genes_mapped": int(has.sum()),
                         "top200_up_dn_in_tomato": f"{int(iu.sum())}/{int(idn.sum())}", "relabellings": len(null),
                         "rho": round(obs[0], 3), "p_rho": round((np.abs(null[:, 0]) >= abs(obs[0]) - 1e-12).mean(), 4),
                         "rho_null_sd": round(null[:, 0].std(), 3), "rho_upper95": round(obs[0] + 1.645 * null[:, 0].std(), 3),
                         "diff_t": round(obs[1], 3), "p_diff_selfcontained": round((np.abs(null[:, 1]) >= abs(obs[1]) - 1e-12).mean(), 4),
                         "p_diff_competitive": round((np.abs(comp - comp.mean()) >= abs(obs[1] - comp.mean())).mean(), 4),
                         "mean_intergene_r_up_dn": f"{ru:.3f}/{rd:.3f}",
                         "p_diff_competitive_vif": round(float(2 * __import__('scipy.stats', fromlist=['norm']).norm.sf(abs(zc))), 4)})
            print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(f"{R}/results/tomato_transfer_v2.csv", index=False)
