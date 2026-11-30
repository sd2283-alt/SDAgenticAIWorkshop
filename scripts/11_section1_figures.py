"""Section 1 figures (from results/ only; run 10_spatial_coherence.py first).

  figures/section1.png  multi-panel: A label maps, B zone maps, C observed vs. null per section,
                        D % structured ours vs. authors' zones, E mean coherence per MP (Fig. 4C)
Panels are also saved individually as figures/section1_<panel>.png for the final figure page.
Run: python scripts/11_section1_figures.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES, FIG = ROOT / "results", ROOT / "figures"
FIG.mkdir(exist_ok=True)

EXAMPLES = ["GBM_ZH916bulk", "GBM_zh1019inf", "GBM_MGH258"]   # high / mid / low % structured
TEXT, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
# 14 MPs -> 7 display classes (coherence itself is always computed on the 14 MPs)
CLASSES = {
    "MES-Hyp": ["MES.Hyp"],
    "MES-like": ["MES", "MES.Ast"],
    "AC/OPC/NPC-like": ["AC", "OPC", "NPC"],
    "Chrom-Reg/Prolif-Metab": ["Chromatin.Reg", "Prolif.Metab"],
    "Myeloid": ["Mac", "Inflammatory.Mac"],
    "Vascular": ["Vasc"],
    "Normal brain": ["Neuron", "Oligo", "Reactive.Ast"],
}
# reference categorical order (validated: adjacent CVD dE >= 11.8, normal-vision >= 20.5)
CLASS_COL = dict(zip(CLASSES, ["#f2a600", "#f47230", "#257de0", "#6a4ce2", "#00b894", "#ee7fac", "#008a17"]))
MP2CLASS = {mp: c for c, mps in CLASSES.items() for mp in mps}
ZONE_COL = {"structured": "#257de0", "intermediate": "#c8c8c8", "disorganized": "#f47230"}

plt.rcParams.update({"font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": TEXT,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
                     "axes.spines.right": False, "font.family": "DejaVu Sans"})

spots = pd.read_csv(RES / "section1_spots.csv.gz")
samp = pd.read_csv(RES / "section1_sample_coherence.csv")
mpm = pd.read_csv(RES / "section1_mp_mean_coherence.csv")
a = spots[spots["labels"] == "authors"]
sa = samp[samp["labels"] == "authors"].copy()
short = lambda s: s.removeprefix("GBM_")  # noqa: E731


def hexmap(ax, g, colors, title):
    x = g["array_col"].to_numpy(); y = -g["array_row"].to_numpy() * np.sqrt(3)
    ax.scatter(x, y, c=colors, s=4.2, marker="h", linewidths=0)
    ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title, fontsize=8, color=TEXT, pad=2)


def panel_label(ax, s):
    ax.text(-0.02, 1.02, s, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom", ha="right")


def draw_A(axs):
    for ax, d in zip(axs, EXAMPLES):
        g = a[a["sample"] == d]
        hexmap(ax, g, g["label"].map(MP2CLASS).map(CLASS_COL), short(d))
    h = [Line2D([], [], marker="h", ls="", color=c, markersize=6, label=k) for k, c in CLASS_COL.items()]
    axs[-1].legend(handles=h, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=7,
                   title="Spot label (authors' MPs)", title_fontsize=7)


def draw_B(axs):
    for ax, d in zip(axs, EXAMPLES):
        g = a[a["sample"] == d]
        pctS = (g["zone_own"] == "structured").mean() * 100
        hexmap(ax, g, g["zone_own"].map(ZONE_COL), f"{short(d)}: {pctS:.0f}% structured")
    h = [Line2D([], [], marker="h", ls="", color=c, markersize=6, label=k) for k, c in ZONE_COL.items()]
    axs[-1].legend(handles=h, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=7,
                   title="Zone (this work)", title_fontsize=7)


def draw_C(ax):
    d = sa.sort_values("obs_same_nb")
    yy = np.arange(len(d))
    lo = d["null_same_nb_mean"] - 2 * d["null_same_nb_sd"]; hi = d["null_same_nb_mean"] + 2 * d["null_same_nb_sd"]
    ax.hlines(yy, lo, hi, color="#9c9c9c", lw=4, label="Shuffled labels (mean ± 2 SD, 100 perm.)")
    ax.scatter(d["obs_same_nb"], yy, s=22, color="#257de0", zorder=3, edgecolor="white", lw=0.8, label="Observed")
    ax.set_yticks(yy, [short(s) for s in d["sample"]], fontsize=6.5)
    ax.set_xlabel("Mean same-label neighbours per spot (of 6)")
    ax.set_xlim(0, 3.2); ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=6.5, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=1,
              handlelength=1.2, borderaxespad=0.2)


def draw_D(ax):
    x = sa["zone_paper3_pct_structured"]; y = sa["zone_own_pct_structured"]
    ax.plot([0, 100], [0, 100], color="#c8c8c8", lw=1, zorder=1)
    ax.scatter(x, y, s=22, color="#257de0", edgecolor="white", lw=0.8, zorder=3)
    for _, r in sa.iterrows():
        if abs(r["zone_own_pct_structured"] - r["zone_paper3_pct_structured"]) > 8:
            ax.annotate(short(r["sample"]), (r["zone_paper3_pct_structured"], r["zone_own_pct_structured"]),
                        fontsize=6, color=MUTED, xytext=(0, -10), textcoords="offset points", ha="center")
    ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.set_aspect("equal")
    ax.set_xlabel("% structured, authors' zones"); ax.set_ylabel("% structured, this work")
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)


def draw_E(ax):
    d = mpm[mpm["labels"] == "authors"].sort_values("mean")
    yy = np.arange(len(d))
    ax.errorbar(d["mean"], yy, xerr=d["std"], fmt="o", color="#257de0", ms=4.5, mec="white", mew=0.8,
                ecolor="#9c9c9c", elinewidth=1, capsize=0)
    ax.set_yticks(yy, [f"{p.replace('.', '-')} ({n})" for p, n in zip(d["program"], d["n_sections"])],
                  fontsize=6.5)
    ax.set_xlabel("Spatial coherence\n(mean ± SD; n sections)")
    ax.set_xlim(0, 1); ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)


if __name__ == "__main__":  # importable by 24_figure_page.py
    # ---- composite ----------------------------------------------------------------------------
    fig = plt.figure(figsize=(7.2, 7.0), dpi=300)
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1], hspace=0.22, wspace=0.12,
                          left=0.03, right=0.76, top=0.97, bottom=0.36)
    axA = [fig.add_subplot(gs[0, i]) for i in range(3)]
    axB = [fig.add_subplot(gs[1, i]) for i in range(3)]
    gs2 = fig.add_gridspec(1, 3, left=0.12, right=0.97, top=0.29, bottom=0.08, wspace=0.95,
                           width_ratios=[1.0, 0.8, 1.0])
    axC, axD, axE = (fig.add_subplot(gs2[0, i]) for i in range(3))
    draw_A(axA); draw_B(axB); draw_C(axC); draw_D(axD); draw_E(axE)
    for ax, s in [(axA[0], "A"), (axB[0], "B")]:
        panel_label(ax, s)
    for ax, s in [(axC, "C"), (axD, "D"), (axE, "E")]:
        ax.text(-0.45 if s != "D" else -0.35, 1.13, s, transform=ax.transAxes, fontsize=11, fontweight="bold")
    fig.savefig(FIG / "section1.png", dpi=300, facecolor="white")
    plt.close(fig)

    # ---- individual panels (for the final figure page) ------------------------------------------
    for name, fn, size, n in [("A_labels", draw_A, (7, 2.4), 3), ("B_zones", draw_B, (7, 2.4), 3),
                              ("C_null", draw_C, (3, 3.2), 1), ("D_vs_authors", draw_D, (2.8, 2.8), 1),
                              ("E_mp", draw_E, (3.2, 2.8), 1)]:
        fig, axs = plt.subplots(1, n, figsize=size, dpi=300)
        fn(list(np.atleast_1d(axs)) if n > 1 else axs)
        fig.savefig(FIG / f"section1_{name}.png", dpi=300, bbox_inches="tight", facecolor="white")
        plt.close(fig)
    print("wrote", sorted(p.name for p in FIG.glob("section1*.png")))
