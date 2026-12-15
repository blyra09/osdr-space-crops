"""Figure 1 for the Space Crops proposal (static, print).
A: genome-wide transfer (tomato_transfer_v2.py, post hoc): Spearman rho between Arabidopsis pooled z and tomato
   flight t over ~11,000 orthologs per arm, with the 90% interval from exact relabelling nulls; label = one-sided 95% upper bound.
B: Depth-matched tomato response sizes (median |shrunken log2FC|; tomato_depth_check.py): flight effect within
   each spectrum and spectrum effect within each environment, leaf and root, mean of two thinning seeds.
"""
import pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = "/home/claude/nasa"
BLUE, ORANGE, GRAY, INK, INK2 = "#257de0", "#f47230", "#9c9c9c", "#191919", "#666666"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11.5, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False})

TV = pd.read_csv(f"{R}/results/tomato_transfer_v2.csv")
TV = TV[TV.variant == "all libraries"].set_index("arm").loc[["Leaf-Blue", "Leaf-Red", "Root-Blue", "Root-Red"]]
dc = pd.read_csv(f"{R}/results/light/tomato_depth_check.csv")
eff = dc.groupby(["tissue", "contrast", "within"]).median_abs_shrunk_lfc.mean()
BARS = [("flight_vs_ground", "Blue", BLUE, "Flight effect, blue-rich"), ("flight_vs_ground", "Red", ORANGE, "Flight effect, red-rich"),
        ("blue_vs_red", "GND", "#5a5a5a", "Spectrum effect, ground"), ("blue_vs_red", "FLT", "#b4b4b4", "Spectrum effect, flight")]

# Printed at 6.5 in (the text width at 1-inch margins), so font sizes here are the printed sizes.
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6.5, 5.6), gridspec_kw={"height_ratios": [0.85, 1.15]})
x = list(range(len(TV)))
for i, (arm, r) in enumerate(TV.iterrows()):
    lo, hi = r.rho - 1.645 * r.rho_null_sd, r.rho_upper95
    ax1.plot([i, i], [lo, hi], color=BLUE, lw=2.5, solid_capstyle="round")
    ax1.scatter([i], [r.rho], s=60, color=BLUE, edgecolor="white", linewidth=1.5, zorder=3)
    ax1.annotate(f"≤ {hi:.2f}", (i, hi), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=11, color=INK)
ax1.axhline(0, color=INK2, lw=0.8, ls=":")
ax1.set_xticks(x); ax1.set_xticklabels([s.replace("-", ", ") + "-rich" for s in TV.index]); ax1.set_xlim(-0.5, 3.5)
ax1.set_ylim(-0.42, 0.3); ax1.set_ylabel("Spearman ρ")
ax1.set_title("A  Seedling consensus vs ISS tomato, ~11,000 genes", loc="left", fontsize=12, color=INK, fontweight="bold")
w = 0.2
for j, (con, within, col, lab) in enumerate(BARS):
    for i, t in enumerate(["Leaf", "Root"]):
        v = eff[t, con, within]
        ax2.bar(i + (j - 1.5) * (w + 0.02), v, width=w, color=col, label=lab if i == 0 else None)
        ax2.annotate(f"{v:.2f}", (i + (j - 1.5) * (w + 0.02), v), textcoords="offset points", xytext=(0, 3), ha="center", fontsize=11, color=INK)
ax2.set_xticks([0, 1]); ax2.set_xticklabels(["Leaf", "Root"])
ax2.set_ylim(0, 0.5); ax2.set_ylabel("Median |shrunken log2FC|")
ax2.set_title("B  Tomato response sizes after depth matching", loc="left", fontsize=12, color=INK, fontweight="bold")
ax2.legend(frameon=False, fontsize=11, loc="upper center", ncol=2, bbox_to_anchor=(0.5, -0.12))
ax2.yaxis.grid(True, color="#ececec", lw=0.6); ax2.set_axisbelow(True)
fig.tight_layout()
fig.savefig(f"{R}/figures/figure1.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{R}/figures/figure1.pdf", bbox_inches="tight")
print(eff.round(3))
