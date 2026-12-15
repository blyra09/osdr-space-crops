"""Sample-size-robust measure of response size per tomato arm (OSD-767): DESeq2 fold changes shrunk
with the apeGLM-style prior in PyDESeq2 (lfc_shrink), then the median |shrunken log2FC| over all
expressed genes and the 90th percentile. Shrinkage pulls noisy (low-information) estimates toward 0,
so a larger value reflects larger true flight effects rather than more samples."""
import logging, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore"); logging.disable(logging.WARNING)
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pydeseq2.default_inference import DefaultInference
R = "/home/claude/nasa"; INF = DefaultInference(n_cpus=2)
cnt = pd.read_csv(f"{R}/data/crops/OSD-767__GLDS-709_rna_seq_STAR_Unnormalized_Counts_GLbulkRNAseq.csv", index_col=0)
cnt.index = cnt.index.str.replace("gene-", "").str.replace(r"\.\d+$", "", regex=True); cnt = cnt.groupby(level=0).sum()
meta = pd.DataFrame(index=cnt.columns)
meta["cond"] = ["FLT" if "-Flt-" in c else "GND" for c in cnt.columns]
meta["tissue"] = ["Root" if "Root" in c else "Leaf" for c in cnt.columns]
meta["light"] = ["Red" if "Red" in c else "Blue" for c in cnt.columns]
rows = []
for (t, l), sub in meta.groupby(["tissue", "light"]):
    c = cnt[sub.index].T; c = c.loc[:, (c >= 10).sum() >= 3]
    dds = DeseqDataSet(counts=c, metadata=sub[["cond"]], design="~cond", inference=INF, quiet=True); dds.deseq2()
    st = DeseqStats(dds, contrast=["cond", "FLT", "GND"], inference=INF, quiet=True); st.summary()
    coef = [k for k in dds.varm["LFC"].columns if "cond" in k][0]
    st.lfc_shrink(coeff=coef)
    s = st.results_df.log2FoldChange.abs()   # GND vs FLT coefficient sign irrelevant for |.|
    rows.append({"tissue": t, "light": l, "n_flt": int((sub.cond == "FLT").sum()), "n_gnd": int((sub.cond == "GND").sum()),
                 "genes": len(s), "median_abs_shrunk_lfc": round(s.median(), 3), "p90_abs_shrunk_lfc": round(s.quantile(0.9), 3),
                 "share_abs_gt1": round((s > 1).mean(), 3)})
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(f"{R}/results/light/tomato_effectsize.csv", index=False)
