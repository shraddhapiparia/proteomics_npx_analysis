"""Forest plot of the four candidates from aggregate estimates (no participant data).

Usage: python docs/figures/plot_candidate_forest.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
INK, MUTED, GRID = "#1f1f1f", "#5f5f5f", "#e4e4e4"
PANELS = [
    ("primary", "Primary: vs LC-NonNeuro (n = 18)", "Same center, uncorrected NPX", "#2a78d6"),
    ("expanded", "vs expanded reference (n = 76)", "Cross-center, ComBat NPX", "#767676"),
    ("healthy", "vs healthy controls (n = 19)", "Cross-center, ComBat NPX", "#767676"),
]
PROTEINS = ["FGF21", "CCL2", "TNFRSF11B", "IL17C"]

data = pd.read_csv(HERE / "table2_estimates.tsv", sep="\t")
plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK})
fig, axes = plt.subplots(1, 3, figsize=(12, 4.1), sharey=True, sharex=True)
for ax, (key, title, subtitle, color) in zip(axes, PANELS):
    sub = data[data["comparison"] == key].set_index("protein").loc[PROTEINS]
    ax.axvline(1, color=MUTED, lw=1, ls=(0, (4, 3)), zorder=1)
    for y, (_, r) in enumerate(sub.iterrows()):
        ax.plot([r.CI_low, r.CI_high], [y, y], color=color, lw=2, solid_capstyle="round", zorder=2)
        ax.plot(r.OR, y, "o", ms=9, color=color, mec="white", mew=1.5, zorder=3)
        ax.text(0.085, y - 0.22, f"OR {r.OR:.2f}  (p = {r.p:.3f}, q = {r.q:.2f})",
                ha="left", va="bottom", fontsize=8.5, color=INK,
                bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.5})
    ax.set_xscale("log")
    ax.set_xlim(0.08, 800)
    ax.set_xticks([0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
    ax.minorticks_off()
    ax.set_ylim(3.5, -0.75)
    ax.set_title(title, loc="left", fontsize=10.5, fontweight="bold", pad=20)
    ax.text(0, 1.03, subtitle, transform=ax.transAxes, fontsize=9, color=MUTED)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
axes[0].set_yticks(range(4), PROTEINS, fontsize=10.5)
axes[1].set_xlabel("Odds ratio for LC-Neuro (n = 16) per 1-unit higher NPX, 95% CI, log scale")
fig.tight_layout(w_pad=2)
fig.savefig(HERE / "candidate_forest.png", dpi=200, facecolor="white")
