"""Mouse liver spaceflight meta-analysis with host-factor moderators (pilot, Precision Health).
Arms: matched flight-vs-ground contrasts from GeneLab DGE tables (extract_arms.py).
Exclusions: OSD-168 (reprocesses RR-1/RR-3 samples in OSD-47/48/137); OSD-25 (STS-135 microarray;
same mission as RNA-seq OSD-173, likely shared animals). Within-study arms are pooled by fixed effect,
except OSD-379, whose two age arms (10-12 vs 32 weeks) are kept as separate units for the age test.
Moderators per unit: sex (M/F), strain (BALB/c vs C57BL/6 family), age at launch (weeks).
Per gene: DerSimonian-Laird pooled effect; then weighted meta-regression lfc ~ sex + strain + age
with weights 1/(se^2 + tau2). Outputs results/liver_meta_mod.csv."""
import glob, sys
import numpy as np, pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, "/home/claude/nasa/scripts")
from meta_signature import fe, dl

R = "/home/claude/nasa"
HOST = {  # unit: (sex, strain, age_weeks); from OSDR sample characteristics
    "OSD-47": ("F", "B6", 8), "OSD-48": ("F", "B6", 16), "OSD-137": ("F", "BALBc", 12), "OSD-173": ("F", "B6", 9),
    "OSD-242": ("M", "B6", 10), "OSD-245": ("F", "B6", 36), "OSD-463": ("M", "B6", 16.5), "OSD-686": ("M", "B6", 9),
    "OSD-379-young": ("F", "BALBc", 11), "OSD-379-old": ("F", "BALBc", 32)}

A = pd.concat(pd.read_parquet(f) for f in glob.glob(f"{R}/data/arms_liver/*.parquet"))
A = A[~A.study.isin(["OSD-168", "OSD-25"]) & A.gene.str.startswith("ENSMUSG")].copy()
A["unit"] = A.study
A.loc[A.arm.str.contains("OSD-379") & A.arm.str.contains("10 to 12"), "unit"] = "OSD-379-young"
A.loc[A.arm.str.contains("OSD-379") & A.arm.str.contains("32 week"), "unit"] = "OSD-379-old"
u = fe(A, ["gene", "unit"])
n = u.groupby("gene").unit.nunique(); u = u[u.gene.isin(n[n >= 8].index)]
pooled = dl(u.rename(columns={"unit": "study"}), "study")
pooled["fdr"] = multipletests(pooled.p, method="fdr_bh")[1]

# vectorised weighted least squares per gene: lfc ~ 1 + male + balbc + age_c
u = u.join(pd.DataFrame(HOST, index=["sex", "strain", "age"]).T, on="unit")
u["male"] = (u.sex == "M").astype(float); u["balbc"] = (u.strain == "BALBc").astype(float)
u["age_c"] = (u.age.astype(float) - 12) / 10
u["w"] = 1 / (u.se ** 2 + u.gene.map(pooled.tau2))
res = {}
for g, d in u.groupby("gene"):
    X = np.column_stack([np.ones(len(d)), d.male, d.balbc, d.age_c]); W = d.w.values; y = d.lfc.values
    XtW = X.T * W
    try:
        cov = np.linalg.inv(XtW @ X)
    except np.linalg.LinAlgError:
        continue
    b = cov @ (XtW @ y); se = np.sqrt(np.diag(cov))
    res[g] = np.r_[b, 2 * norm.sf(np.abs(b / se))]
M = pd.DataFrame.from_dict(res, orient="index", columns=["b0", "b_male", "b_balbc", "b_age", "p0", "p_male", "p_balbc", "p_age"])
for k in ["male", "balbc", "age"]:
    M[f"fdr_{k}"] = multipletests(M[f"p_{k}"], method="fdr_bh")[1]
out = pooled.join(M)
sym = pd.read_csv(glob.glob(f"{R}/data/liver/OSD-48__*differential*")[0], usecols=["ENSEMBL", "SYMBOL"]).drop_duplicates("ENSEMBL").set_index("ENSEMBL")
out = out.join(sym).sort_values("p")
out.to_csv(f"{R}/results/liver_meta_mod.csv")
print("units:", sorted(u.unit.unique()))
print("genes:", len(out), "| pooled FDR<0.05:", int((out.fdr < 0.05).sum()), "| median I2:", round(out.I2.median(), 2))
for k in ["male", "balbc", "age"]:
    print(f"moderator {k}: genes FDR<0.05 = {int((out[f'fdr_{k}'] < 0.05).sum())}")
print(out[out.fdr < 0.05].head(12)[["SYMBOL", "lfc", "fdr", "I2", "b_male", "p_male", "b_age", "p_age"]].round(3).to_string())
