"""Figure 1 for the Precision Health proposal, v3 (after judge review; static, 6.5 in wide, text >= 11 pt).
A: exact permutation null (liver_permutation.py): correlation between the two groups' pooled liver flight effects for
   all 3,432 ways to split the 14 units 7 vs 7; the real on-orbit vs return split is marked.
B: skeletal-muscle contamination score per unit = median flight-vs-ground log2FC of 12 fast-muscle genes (Acta1, Ckm,
   Myh4, Mylpf, Tnnt3, Myl1, Tnni2, Actn3, Myh1, Tcap, Mb, Myh2), scored only where >= 5 are measured (saved to
   results/liver_muscle_score.csv). Replaces v2, whose 5-gene set wrongly included Myl4."""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
R = "/home/claude/nasa"; sys.path.insert(0, f"{R}/scripts")
from liver_common import symbols
BLUE, ORANGE, GRAY, INK, INK2 = "#257de0", "#f47230", "#9c9c9c", "#191919", "#666666"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False})
sym = symbols(); MK = ["Acta1", "Ckm", "Myh4", "Mylpf", "Tnnt3", "Myl1", "Tnni2", "Actn3", "Myh1", "Tcap", "Mb", "Myh2"]
gid = [sym[sym == s].index[0] for s in MK]
exec(open(f"{R}/scripts/liver_context.py").read().split('n = u.groupby("gene")')[0])
q = u.pivot_table(index="gene", columns="unit", values="lfc").reindex(gid)
M = pd.DataFrame({"state": pd.Series(CTX), "n_markers": q.notna().sum(), "muscle_median": q.median()})
M.loc[M.n_markers < 5, "muscle_median"] = np.nan
M.round(2).to_csv(f"{R}/results/liver_muscle_score.csv"); print(M.round(2))
N = pd.read_csv(f"{R}/results/liver_permutation.csv"); obs = 0.075
NAME = {"OSD-47": "RR-1 CASIS", "OSD-48 carcass": "RR-1 carcass", "OSD-48 dissected": "RR-1 dissected", "OSD-137": "RR-3",
        "OSD-245 ISS": "RR-6 orbit", "OSD-379 ISS young": "RR-8 orbit Y", "OSD-379 ISS old": "RR-8 orbit O",
        "OSD-173": "STS-135", "OSD-242": "RR-9", "OSD-245 return": "RR-6 return", "OSD-379 return young": "RR-8 return Y",
        "OSD-379 return old": "RR-8 return O", "OSD-463": "RR-23", "OSD-686": "MHU-2"}
fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.5, 6.3), gridspec_kw={"height_ratios": [0.8, 1.5]})
a1.hist(N.rho, bins=40, color="#c8c8c8", edgecolor="white")
a1.axvline(obs, color=BLUE, lw=2.2)
a1.annotate(f"Real split (on orbit vs return)\nρ = {obs:.3f}; lower than {100 * (N.rho > obs).mean():.0f}% of splits",
            (obs, 330), xytext=(8, 0), textcoords="offset points", va="top", fontsize=11, color=INK)
a1.set_ylim(0, N.rho.value_counts(bins=40).max() * 1.55)
a1.set_xlabel("Correlation between the two groups' pooled flight effects"); a1.set_ylabel("Random splits")
a1.set_title("A  The sampling-protocol split is unusual", loc="left", fontsize=12, color=INK, fontweight="bold")
Q = M.sort_values(["state", "muscle_median"]); y = np.arange(len(Q))
v = Q.muscle_median.fillna(0).values
a2.barh(y, v, color=[BLUE if s == 0 else ORANGE for s in Q.state], height=0.7)
for yi, val, n in zip(y, Q.muscle_median, Q.n_markers):
    txt = "not scored" if np.isnan(val) else f"{val:+.1f}"
    x = 0 if np.isnan(val) else val
    a2.annotate(txt, (x, yi), xytext=(4 if x >= 0 else -4, 0), textcoords="offset points", va="center",
                ha="left" if x >= 0 else "right", fontsize=11, color=INK2 if np.isnan(val) else INK)
a2.set_yticks(y); a2.set_yticklabels([NAME.get(i, i) for i in Q.index], fontsize=11)
a2.axvline(0, color=INK2, lw=0.8); a2.set_xlim(-11, 14.5)
a2.set_xlabel("Median log2FC of 12 skeletal-muscle genes (flight vs ground)")
a2.set_title("B  Muscle contamination differs by unit", loc="left", fontsize=12, color=INK, fontweight="bold")
a2.legend(handles=[Patch(color=BLUE, label="Euthanised on orbit"), Patch(color=ORANGE, label="Dissected after return")],
          frameon=False, fontsize=11, loc="lower right")
fig.tight_layout(); fig.savefig(f"{R}/figures/figure_liver.png", dpi=300, bbox_inches="tight")
