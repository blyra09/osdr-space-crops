"""Does light spectrum change the size of the tomato spaceflight response (OSD-767, Veg-05)?

1. Equal-n subsampling: for each tissue x light arm, draw 3 flight vs 3 ground samples
   (N_ITER draws), refit DESeq2, count genes at padj < 0.05. Removes the unequal-n artefact.
2. Interaction model per tissue: ~ light + cond + light:cond on all samples; counts genes whose
   flight effect differs between red-rich and blue-rich light (Wald test on the interaction).
Outputs: results/light/subsample_counts.csv, results/light/interaction_<tissue>.csv
"""
import itertools, logging, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore"); logging.disable(logging.WARNING)
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pydeseq2.default_inference import DefaultInference

R = "/home/claude/nasa"
N_ITER = int(sys.argv[1]) if len(sys.argv) > 1 else 8
INF = DefaultInference(n_cpus=2)

cnt = pd.read_csv(f"{R}/data/crops/OSD-767__GLDS-709_rna_seq_STAR_Unnormalized_Counts_GLbulkRNAseq.csv", index_col=0)
cnt.index = cnt.index.str.replace("gene-", "").str.replace(r"\.\d+$", "", regex=True)
cnt = cnt.groupby(level=0).sum()
meta = pd.DataFrame(index=cnt.columns)
meta["cond"] = ["FLT" if "-Flt-" in c else "GND" for c in cnt.columns]
meta["tissue"] = ["Root" if "Root" in c else "Leaf" for c in cnt.columns]
meta["light"] = ["Red" if "Red" in c else "Blue" for c in cnt.columns]

def fit(samples, design, contrast=None):
    c = cnt[samples].T
    c = c.loc[:, (c >= 10).sum() >= 3]
    dds = DeseqDataSet(counts=c, metadata=meta.loc[samples], design=design, inference=INF, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=contrast, inference=INF, quiet=True) if contrast is not None else None
    return dds, st

def subsample():
    rng = np.random.default_rng(7)
    rows = []
    only = sys.argv[2] if len(sys.argv) > 2 else None
    for (t, l), sub in meta.groupby(["tissue", "light"]):
        if only and t != only:
            continue
        f = sub.index[sub.cond == "FLT"].tolist(); g = sub.index[sub.cond == "GND"].tolist()
        combos = [(a, b) for a in itertools.combinations(f, 3) for b in itertools.combinations(g, 3)]
        pick = rng.choice(len(combos), min(N_ITER, len(combos)), replace=False)
        for i in pick:
            a, b = combos[i]
            _, st = fit(list(a) + list(b), "~cond", ["cond", "FLT", "GND"])
            st.summary()
            r = st.results_df
            rows.append({"tissue": t, "light": l, "n_de": int((r.padj < 0.05).sum()),
                         "median_abs_lfc_de": float(r.loc[r.padj < 0.05, "log2FoldChange"].abs().median())})
            print(rows[-1], flush=True)
    out = pd.DataFrame(rows); out.to_csv(f"{R}/results/light/subsample_counts_{only or 'all'}.csv", index=False)
    print(out.groupby(["tissue", "light"]).n_de.describe().round(0).to_string())

def interaction():
    for t, sub in meta.groupby("tissue"):
        dds, _ = fit(sub.index.tolist(), "~light + cond + light:cond")
        coefs = dds.varm["LFC"].columns.tolist()
        name = [c for c in coefs if ":" in c][0]
        vec = np.array([1.0 if c == name else 0.0 for c in coefs])
        st = DeseqStats(dds, contrast=vec, inference=INF, quiet=True); st.summary()
        r = st.results_df
        r.to_csv(f"{R}/results/light/interaction_{t}.csv")
        print(t, "coefficients:", coefs, "| interaction term:", name,
              "| genes with padj<0.05 for flight x light:", int((r.padj < 0.05).sum()), flush=True)

if __name__ == "__main__":
    if "--interaction" in sys.argv:
        interaction()
    subsample()
