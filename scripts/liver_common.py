"""Shared liver inputs: host factors per analysis unit and the per-gene, per-unit flight effects.
Exclusions: OSD-168 (reprocesses RR-1/RR-3 samples in OSD-47/48/137); OSD-25 (STS-135 microarray,
same mission as RNA-seq OSD-173, likely shared animals). OSD-379's two age arms are separate units."""
import glob, sys
import pandas as pd
sys.path.insert(0, "/home/claude/nasa/scripts")
from meta_signature import fe
R = "/home/claude/nasa"
HOST = {  # unit: (sex, strain, age at launch in weeks), from OSDR sample characteristics
    "OSD-47": ("F", "B6", 8), "OSD-48": ("F", "B6", 16), "OSD-137": ("F", "BALBc", 12), "OSD-173": ("F", "B6", 9),
    "OSD-242": ("M", "B6", 10), "OSD-245": ("F", "B6", 36), "OSD-463": ("M", "B6", 16.5), "OSD-686": ("M", "B6", 9),
    "OSD-379-young": ("F", "BALBc", 11), "OSD-379-old": ("F", "BALBc", 32)}

def units():
    A = pd.concat(pd.read_parquet(f) for f in glob.glob(f"{R}/data/arms_liver/*.parquet"))
    A = A[~A.study.isin(["OSD-168", "OSD-25"]) & A.gene.str.startswith("ENSMUSG")].copy()
    A["unit"] = A.study
    A.loc[A.arm.str.contains("OSD-379") & A.arm.str.contains("10 to 12"), "unit"] = "OSD-379-young"
    A.loc[A.arm.str.contains("OSD-379") & A.arm.str.contains("32 week"), "unit"] = "OSD-379-old"
    u = fe(A, ["gene", "unit"])
    h = pd.DataFrame(HOST, index=["sex", "strain", "age"]).T
    u = u.join(h, on="unit")
    u["male"] = (u.sex == "M").astype(float); u["balbc"] = (u.strain == "BALBc").astype(float)
    u["age10"] = (u.age.astype(float) - 12) / 10
    return u

def symbols():
    f = glob.glob(f"{R}/data/liver/OSD-48__*differential*")[0]
    return pd.read_csv(f, usecols=["ENSEMBL", "SYMBOL"]).drop_duplicates("ENSEMBL").set_index("ENSEMBL").SYMBOL
