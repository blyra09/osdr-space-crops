"""Do astronaut plasma cfRNA changes in flight vs after return mirror the mouse liver split?
Human data: OSD-530 (JAXA Cell-Free Epigenome study, 6 astronauts, >120 days on ISS), GeneLab
processed table with EDGE tests Pre vs Flight and Pre vs Post (CLC signed fold changes).
Mouse: in-flight and after-return effects per gene from liver_context.py.
Mapping: mouse symbol upper-cased = human symbol (approximate orthology; pilot).
Tests: Spearman correlation of human (Flight vs Pre) and (Post vs Pre) log2 changes with the mouse
in-flight and after-return effects, over genes measured in both (all genes, and mouse-nominal p<0.05)."""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
R = "/home/claude/nasa"
f = f"{R}/data/human/GLDS-530_rna-seq_TGB_050_64samples_3group_totalcount_all0removed_scalingnormalized.xlsx"
H = pd.read_excel(f)
def signed_log2(fc):
    fc = fc.astype(float)
    return np.sign(fc) * np.log2(fc.abs().clip(lower=1))
H["flight"] = signed_log2(H["EDGE test: Pre vs Flight, tagwise dispersions - Fold change"])
H["post"] = signed_log2(H["EDGE test: Pre vs Post, tagwise dispersions - Fold change"])
# check sign convention against group means
chk = np.log2((H["Flight - Normalized means"] + 1) / (H["Pre - Normalized means"] + 1))
print("sign check, Spearman(flight change, log2 Flight/Pre means):", round(spearmanr(H.flight, chk).correlation, 3))
H["sym"] = H["Feature ID"].astype(str).str.upper()
H = H[(H["Pre - Normalized means"] + H["Flight - Normalized means"] + H["Post - Normalized means"]) > 30].drop_duplicates("sym").set_index("sym")
G = pd.read_csv(f"{R}/results/liver_context_genes.csv", index_col=0).dropna(subset=["SYMBOL"])
G["sym"] = G.SYMBOL.str.upper(); G = G.drop_duplicates("sym").set_index("sym")
J = G.join(H[["flight", "post"]], how="inner")
print("genes in both:", len(J))
rows = []
for subset, d in [("all genes", J), ("mouse in-flight p<0.05", J[J.p_inflight < 0.05]), ("mouse returned p<0.05", J[J.p_returned < 0.05])]:
    for hv in ["flight", "post"]:
        for mv in ["inflight", "returned"]:
            r = spearmanr(d[mv], d[hv]); rows.append({"genes": subset, "n": len(d), "human": hv, "mouse": mv, "rho": round(r.correlation, 3), "p": r.pvalue})
out = pd.DataFrame(rows); out.to_csv(f"{R}/results/human_cfrna_test.csv", index=False)
print(out.to_string(index=False))
