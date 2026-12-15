"""On-orbit vs after-return liver arms (pilot, Precision Health).
RR-6 (OSD-245) and RR-8 (OSD-379) each have a flight group dissected on the ISS (carcass, frozen
on orbit) and a group returned live and dissected on Earth, each with its own matched ground group.
This extracts the ISS-terminal contrasts that extract_arms.py skips (location labels differ), and
compares them with the live-return contrasts of the same mission. Outputs results/liver_onorbit.csv."""
import glob, re
import numpy as np, pandas as pd
R = "/home/claude/nasa"
PAIRS = {  # unit: (study, flight group, ground group)
    "OSD-245 ISS": ("OSD-245", "Space Flight & ~60 day & On ISS & Carcass", "Ground Control & ~60 day & On Earth & Carcass"),
    "OSD-245 return": ("OSD-245", "Space Flight & ~30 day & On Earth & Upon euthanasia", "Ground Control & ~30 day & On Earth & Upon euthanasia"),
    "OSD-379 ISS young": ("OSD-379", "Space Flight & 22 to 23 day & On ISS & Carcass & 10 to 12 week", "Ground Control & 24 day & On Earth & Carcass & 10 to 12 week"),
    "OSD-379 ISS old": ("OSD-379", "Space Flight & 22 to 23 day & On ISS & Carcass & 32 week", "Ground Control & 24 day & On Earth & Carcass & 32 week"),
    "OSD-379 return young": ("OSD-379", "Space Flight & ~40 day & On Earth & Upon euthanasia & 10 to 12 week", "Ground Control & ~40 day & On Earth & Upon euthanasia & 10 to 12 week"),
    "OSD-379 return old": ("OSD-379", "Space Flight & ~40 day & On Earth & Upon euthanasia & 32 week", "Ground Control & ~40 day & On Earth & Upon euthanasia & 32 week"),
}
cols, frames = {}, []
for unit, (st, f, g) in PAIRS.items():
    path = glob.glob(f"{R}/data/liver/{st}__*differential_expression*.csv")[0]
    hdr = pd.read_csv(path, nrows=0).columns
    c1, c2 = f"Log2fc_({f})v({g})", f"Log2fc_({g})v({f})"
    c, sign = (c1, 1) if c1 in hdr else (c2, -1)
    d = pd.read_csv(path, usecols=["ENSEMBL", c, c.replace("Log2fc_", "P.value_")])
    d = d[d.ENSEMBL.astype(str).str.startswith("ENSMUSG")].drop_duplicates("ENSEMBL").set_index("ENSEMBL")
    frames.append(pd.DataFrame({f"lfc|{unit}": sign * d[c], f"p|{unit}": d[c.replace('Log2fc_', 'P.value_')]}))
W = pd.concat(frames, axis=1)
W.to_csv(f"{R}/results/liver_onorbit.csv")
L = W[[c for c in W if c.startswith("lfc|")]]
L.columns = [c[4:] for c in L.columns]
print("correlation of flight effects (Spearman):"); print(L.corr(method="spearman").round(2).to_string())
core = pd.read_csv(f"{R}/results/liver_meta_mod.csv", index_col=0)
core = core[core.fdr < 0.05]
print("\npooled liver core genes (FDR<0.05):", len(core))
for u in L.columns:
    x = L.loc[L.index.intersection(core.index), u].dropna()
    agree = (np.sign(x) == np.sign(core.loc[x.index, "lfc"])).mean()
    print(f"{u:22s} core sign agreement {agree:.2f} (n={len(x)})")
