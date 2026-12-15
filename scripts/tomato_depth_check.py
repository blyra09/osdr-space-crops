"""Depth-matched sensitivity check for the VEG-05 tomato light result (OSD-767), added after expert review.
The blue-rich ground leaf libraries are shallow (0.8-5.2 M assigned counts) while blue-rich flight leaves are
7.6-11 M, so library quality is confounded with the flight-vs-ground contrast in that arm.
Steps per tissue: drop libraries < 1.5 M counts, binomially thin every remaining library to the smallest
remaining depth, keep one fixed gene set (>=10 counts in >=3 samples of every arm), then
  (a) flight vs ground within each spectrum, and
  (b) blue vs red within ground and within flight (is the spectrum effect bigger on the ground?)
reporting median |shrunken log2FC| (PyDESeq2 lfc_shrink). Repeated over thinning seeds.
Output: results/light/tomato_depth_check.csv"""
import logging, warnings, sys
import numpy as np, pandas as pd
warnings.filterwarnings("ignore"); logging.disable(logging.WARNING)
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pydeseq2.default_inference import DefaultInference
R = "/home/claude/nasa"; INF = DefaultInference(n_cpus=2); MIN_DEPTH = 1.5e6
cnt = pd.read_csv(f"{R}/data/crops/OSD-767__GLDS-709_rna_seq_STAR_Unnormalized_Counts_GLbulkRNAseq.csv", index_col=0)
cnt.index = cnt.index.str.replace("gene-", "").str.replace(r"\.\d+$", "", regex=True); cnt = cnt.groupby(level=0).sum().round().astype(int)
meta = pd.DataFrame(index=cnt.columns)
meta["cond"] = ["FLT" if "-Flt-" in c else "GND" for c in cnt.columns]
meta["tissue"] = ["Root" if "Root" in c else "Leaf" for c in cnt.columns]
meta["light"] = ["Red" if "Red" in c else "Blue" for c in cnt.columns]

def shrunk(c, md, factor, num, den):
    dds = DeseqDataSet(counts=c, metadata=md[[factor]], design=f"~{factor}", inference=INF, quiet=True); dds.deseq2()
    st = DeseqStats(dds, contrast=[factor, num, den], inference=INF, quiet=True); st.summary()
    st.lfc_shrink(coeff=[k for k in dds.varm["LFC"].columns if factor in k][0])
    return st.results_df.log2FoldChange.abs()

rows = []
SEEDS = [int(x) for x in sys.argv[1].split(",")] if len(sys.argv) > 1 else [1, 2]
OUT = sys.argv[2] if len(sys.argv) > 2 else "tomato_depth_check.csv"
for seed in SEEDS:
    rng = np.random.default_rng(seed)
    for t in ["Leaf", "Root"]:
        m = meta[meta.tissue == t]; c = cnt[m.index]
        keep = c.sum() >= MIN_DEPTH; m, c = m[keep], c.loc[:, keep]
        target = int(c.sum().min())
        th = c.apply(lambda col: pd.Series(rng.binomial(col.values, target / col.sum()), index=col.index))
        arms = m.groupby(["cond", "light"]).groups
        ok = np.all([(th[list(ix)] >= 10).sum(axis=1) >= min(3, len(ix)) for ix in arms.values()], axis=0)
        th = th[ok]
        jobs = [("flight_vs_ground", l, m[m.light == l], "cond", "FLT", "GND") for l in ["Blue", "Red"]] + \
               [("blue_vs_red", e, m[m.cond == e], "light", "Blue", "Red") for e in ["GND", "FLT"]]
        for kind, within, md, f, a, b in jobs:
            s = shrunk(th[md.index].T, md, f, a, b)
            rows.append({"seed": seed, "tissue": t, "contrast": kind, "within": within, "target_depth_M": round(target / 1e6, 2),
                         "n": dict(md[f].value_counts()), "genes": len(s), "median_abs_shrunk_lfc": round(s.median(), 3),
                         "p90": round(s.quantile(0.9), 3), "share_gt1": round((s > 1).mean(), 3)})
            print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(f"{R}/results/light/{OUT}", index=False)
