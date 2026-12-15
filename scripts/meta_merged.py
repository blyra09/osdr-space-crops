"""Sensitivity rerun of the Arabidopsis meta-analysis after expert review: OSD-120 (root tips) and OSD-678 (leaves)
come from the same CARA plants on the same flight (Zhou et al. 2024), so they are merged into one study
("CARA_flight") instead of two (hardware class stays "CARA").
Everything else is identical to meta_signature.py. Output: results/arabidopsis_meta_merged.csv, core_signature_merged.csv"""
import glob, numpy as np, pandas as pd, sys
sys.path.insert(0, "/home/claude/nasa/scripts")
import meta_signature as M
from statsmodels.stats.multitest import multipletests
M.HARDWARE = {k: v for k, v in M.HARDWARE.items() if k not in ("OSD-120", "OSD-678")}; M.HARDWARE["CARA_flight"] = "CARA"
arms = pd.concat(pd.read_parquet(f) for f in glob.glob(f"{M.ROOT}/data/arms_plant/*.parquet"))
arms = arms[~arms.study.isin(M.DROP | M.SUBORBITAL)]
arms = arms[arms.gene.str.match(r"^AT[1-5CM]G\d{5}$")]
arms["study"] = arms.study.replace({"OSD-120": "CARA_flight", "OSD-678": "CARA_flight"})
st = M.fe(arms, ["gene", "study"]); st["hw"] = st.study.map(M.HARDWARE)
nst = st.groupby("gene").study.nunique(); st = st[st.gene.isin(nst[nst >= 5].index)]   # 9 studies now: keep >=5 (was >=6 of 10)
pooled = M.dl(st, "study"); pooled["fdr"] = multipletests(pooled.p, method="fdr_bh")[1]
for hw, sub in st.groupby("hw"):
    r = M.dl(sub, "study"); pooled[f"lfc_{hw}"] = r.lfc; pooled[f"p_{hw}"] = r.p
hws = sorted(st.hw.unique())
pooled["hw_classes_agree"] = sum(((np.sign(pooled[f"lfc_{h}"]) == np.sign(pooled.lfc)) & (pooled[f"p_{h}"] < 0.05)).astype(int) for h in hws)
studies = sorted(st.study.unique()); stab = pd.Series(0, index=pooled.index)
for s in studies:
    r = M.dl(st[st.study != s], "study")
    stab = stab.add(((np.sign(r.lfc) == np.sign(pooled.lfc.reindex(r.index))) & (r.p < 0.05)).astype(int), fill_value=0)
pooled["loso_stable"] = stab.reindex(pooled.index).fillna(0) / len(studies)
pooled["core"] = (pooled.fdr < 0.05) & (pooled.hw_classes_agree >= 3)
pooled.sort_values("p").to_csv(f"{M.ROOT}/results/arabidopsis_meta_merged.csv")
core = pooled[pooled.core].sort_values("p"); core.to_csv(f"{M.ROOT}/results/core_signature_merged.csv")
old = pd.read_csv(f"{M.ROOT}/results/core_signature.csv", index_col=0)
print("studies:", studies); print("genes:", len(pooled), "FDR<0.05:", int((pooled.fdr < 0.05).sum()), "core:", len(core),
      "up/down:", int((core.lfc > 0).sum()), int((core.lfc < 0).sum()), "LOSO>=0.9:", int((core.loso_stable >= 0.9).sum()))
print("overlap with original 26-gene core:", len(set(core.index) & set(old.index)), "median I2:", round(pooled.I2.median(), 2))
# a-priori power: minimum detectable pooled |lfc| at 80% power, alpha giving FDR ~ 0.05 among ~24k genes (use p=1e-4)
from scipy.stats import norm
print("median pooled SE:", round(pooled.se.median(), 3), "-> min detectable |lfc| at p<1e-4, 80% power:",
      round((norm.isf(5e-5) + norm.isf(0.2)) * pooled.se.median(), 2))
