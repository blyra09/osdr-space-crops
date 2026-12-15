"""Score frozen Arabidopsis predictions on ISS tomato (OSD-767, Veg-05) flight vs ground.
DE per tissue x light arm with PyDESeq2; then for each prediction set compute sign agreement
with the tomato log2FC (all genes, and genes with tomato p<0.05), and an empirical p-value from
10,000 random gene sets of the same size drawn from all Arabidopsis-tomato ortholog pairs,
each keeping its own Arabidopsis effect sign (null = no gene-specific transfer)."""
import numpy as np, pandas as pd, re, warnings, logging
warnings.filterwarnings("ignore"); logging.disable(logging.WARNING)
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
R = "/home/claude/nasa"
cnt = pd.read_csv(f"{R}/data/crops/OSD-767__GLDS-709_rna_seq_STAR_Unnormalized_Counts_GLbulkRNAseq.csv", index_col=0)
cnt.index = cnt.index.str.replace("gene-", "").str.replace(r"\.\d+$", "", regex=True)
cnt = cnt.groupby(level=0).sum()
meta = pd.DataFrame(index=cnt.columns)
meta["cond"] = ["FLT" if "-Flt-" in c else "GND" for c in cnt.columns]
meta["tissue"] = ["Root" if "Root" in c else "Leaf" for c in cnt.columns]
meta["light"] = ["Red" if "Red" in c else "Blue" for c in cnt.columns]
res = {}
for (t, l), sub in meta.groupby(["tissue", "light"]):
    c = cnt[sub.index].T
    c = c.loc[:, (c >= 10).sum() >= 3]
    dds = DeseqDataSet(counts=c, metadata=sub[["cond"]], design="~cond", quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["cond", "FLT", "GND"], quiet=True); st.summary()
    res[f"{t}-{l}"] = st.results_df[["log2FoldChange", "pvalue", "padj"]]
    print(f"{t}-{l}: n={dict(sub.cond.value_counts())}, genes={c.shape[1]}, padj<0.05={int((st.results_df.padj<0.05).sum())}")
pred = pd.read_csv(f"{R}/results/tomato_predictions.csv", index_col=0)
rng = np.random.default_rng(1)
rows = []
for arm, d in res.items():
    j = pred.join(d, on="sl", how="inner").dropna(subset=["log2FoldChange"])
    agree_all = (np.sign(j.lfc) == np.sign(j.log2FoldChange)).values
    for s in ["set_core", "set_fdr05", "set_top200"]:
        idx = j[s].values
        n = int(idx.sum())
        obs = agree_all[idx].mean()
        null = np.array([agree_all[rng.choice(len(j), n, replace=False)].mean() for _ in range(10000)])
        sig = idx & (j.pvalue.values < 0.05)
        rows.append({"arm": arm, "set": s.replace("set_", ""), "n": n, "sign_agree": round(obs, 3),
                     "null_mean": round(null.mean(), 3), "emp_p": (np.sum(null >= obs) + 1) / 10001,
                     "n_tomato_p05": int(sig.sum()),
                     "agree_among_p05": round(agree_all[sig].mean(), 3) if sig.sum() else np.nan,
                     "spearman": round(j.loc[idx, "lfc"].corr(j.loc[idx, "log2FoldChange"], method="spearman"), 3)})
out = pd.DataFrame(rows)
out.to_csv(f"{R}/results/tomato_blind_test.csv", index=False)
pd.set_option("display.width", 200); print(out.to_string(index=False))
