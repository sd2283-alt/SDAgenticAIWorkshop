"""Section 2 figures (from results/ only; run 20, 21 first).

  figures/section2.png  A coherence (without MES-Hyp) vs. distance to hypoxic foci,
                        B % structured vs. distance, C GBM vs IDH-mutant % structured,
                        D GBM vs IDH-mutant coherence, E % hypoxic foci vs % structured (19 sections)
Individual panels: figures/section2_<panel>.png
Run: python scripts/23_section2_figures.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES, FIG = ROOT / "results", ROOT / "figures"
TEXT, MUTED, GRID, LINE = "#191919", "#666666", "#e6e6e6", "#b5b5b5"
BLUE, ORANGE = "#257de0", "#f47230"          # reference categorical slots 1-2 (all-pairs validated)
GROUP_COL = {"GBM": BLUE, "IDHm": ORANGE}
GROUP_LAB = {"GBM": "GBM", "IDHm": "IDH-mutant"}
PRIMARY = "primary: MES-Hyp top 5%, authors' labels"

plt.rcParams.update({"font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": TEXT,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
                     "axes.spines.right": False, "font.family": "DejaVu Sans"})

bins = pd.read_csv(RES / "section2A_section_bins.csv").query("config == @PRIMARY")
curve = pd.read_csv(RES / "section2A_curve.csv").query("config == @PRIMARY").sort_values("mean_dist_um")
eff = pd.read_csv(RES / "section2A_effects.csv").query("config == @PRIMARY").set_index("outcome")
sec = pd.read_csv(RES / "section2B_sections.csv")
tests = pd.read_csv(RES / "section2B_tests.csv").set_index("metric")
link = pd.read_csv(RES / "section2B_hypoxia_link.csv")


def dist_panel(ax, col, ylab, ylim):
    for _, g in bins.groupby("sample"):
        g = g.sort_values("mean_dist_um")
        ax.plot(g["mean_dist_um"] / 1000, g[col], color=LINE, lw=0.9, zorder=1)
    m, se = curve[f"{col}_mean"], curve[f"{col}_se"]
    x = curve["mean_dist_um"] / 1000
    ax.fill_between(x, m - se, m + se, color=BLUE, alpha=0.15, lw=0, zorder=2)
    ax.plot(x, m, color=BLUE, lw=2, marker="o", ms=4, mec="white", mew=0.8, zorder=3)
    e = eff.loc[col]
    unit = "" if col == "coh_noHyp" else " pct-pt"
    ax.set_title(f"slope {e['slope_per_mm']:+.2g}{unit}/mm (95% CI {e['slope_ci_low']:.2g} to "
                 f"{e['slope_ci_high']:.2g}), n = {int(e['n_sections'])} sections", fontsize=6.5, color=MUTED, loc="right")
    ax.set_xlabel("Distance to nearest hypoxic focus (mm)"); ax.set_ylabel(ylab)
    ax.set_xlim(0, 3.2); ax.set_ylim(*ylim); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)


def draw_A(ax):
    dist_panel(ax, "coh_noHyp", "Local coherence, r = 5\n(MES-Hyp left out)", (0, 1))
    ax.plot([], [], color=LINE, lw=0.9, label="Section"); ax.plot([], [], color=BLUE, lw=2, label="Mean ± SE")
    ax.legend(frameon=False, fontsize=6.5, loc="upper left")


def draw_B(ax):
    dist_panel(ax, "pct_structured", "% spots structured", (0, 100))


def group_panel(ax, metric, ylab, ylim):
    rng = np.random.default_rng(0)
    for i, gname in enumerate(["GBM", "IDHm"]):
        v = sec.loc[sec["group"] == gname, metric]
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(v)), v, s=20, color=GROUP_COL[gname], edgecolor="white", lw=0.8, zorder=3)
        ax.hlines(v.median(), i - 0.25, i + 0.25, color=TEXT, lw=1.5, zorder=4)
    t = tests.loc[metric]
    ax.text(0.5, 0.98, f"p = {t['p']:.2g} (Mann-Whitney)\nr = {t['rank_biserial_r']:.2f}", transform=ax.transAxes,
            ha="center", va="top", fontsize=6.5, color=MUTED)
    ax.set_xticks([0, 1], [f"GBM\n(n={int(t['n_GBM'])})", f"IDH-mutant\n(n={int(t['n_IDHm'])})"])
    ax.set_xlim(-0.6, 1.6); ax.set_ylim(*ylim); ax.set_ylabel(ylab)
    ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)


def draw_C(ax):
    group_panel(ax, "zone_own_pct_structured", "% spots structured", (0, 110))


def draw_D(ax):
    group_panel(ax, "mean_coherence_fig4b_set", "Mean MP coherence\n(Fig. 4B set)", (0, 0.55))


def draw_E(ax):
    for gname in ["GBM", "IDHm"]:
        d = sec[sec["group"] == gname]
        ax.scatter(d["pct_foci"], d["zone_own_pct_structured"], s=22, color=GROUP_COL[gname],
                   edgecolor="white", lw=0.8, label=GROUP_LAB[gname], zorder=3)
    r = link[(link["metric"] == "zone_own_pct_structured") & (link["sections"] == "all 19 sections")
             & (link["test"] == "Spearman vs % foci")].iloc[0]
    ax.set_title(f"Spearman ρ = {r['stat']:.2f}, p = {r['p']:.1g}, n = 19", fontsize=6.5, color=MUTED, loc="right")
    ax.set_xlabel("% spots in hypoxic foci\n(MES-Hyp ≥ GBM 95th pct.)"); ax.set_ylabel("% spots structured")
    ax.set_xlim(-0.5, 15); ax.set_ylim(-3, 100); ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=6.5, loc="upper left")


if __name__ == "__main__":  # importable by 24_figure_page.py
    fig = plt.figure(figsize=(7.2, 5.0), dpi=300)
    gs = fig.add_gridspec(2, 6, height_ratios=[1, 1], hspace=0.65, wspace=1.6,
                          left=0.09, right=0.98, top=0.95, bottom=0.12)
    axA = fig.add_subplot(gs[0, 0:3]); axB = fig.add_subplot(gs[0, 3:6])
    axC = fig.add_subplot(gs[1, 0:2]); axD = fig.add_subplot(gs[1, 2:4]); axE = fig.add_subplot(gs[1, 4:6])
    for ax, fn, s in [(axA, draw_A, "A"), (axB, draw_B, "B"), (axC, draw_C, "C"), (axD, draw_D, "D"), (axE, draw_E, "E")]:
        fn(ax)
        ax.text(-0.28 if s in "CDE" else -0.17, 1.04, s, transform=ax.transAxes, fontsize=11, fontweight="bold")
    fig.savefig(FIG / "section2.png", dpi=300, facecolor="white")
    plt.close(fig)

    for name, fn, size in [("A_dist_coherence", draw_A, (3.4, 2.4)), ("B_dist_structured", draw_B, (3.4, 2.4)),
                           ("C_group_structured", draw_C, (2.2, 2.4)), ("D_group_coherence", draw_D, (2.2, 2.4)),
                           ("E_hypoxia_link", draw_E, (2.6, 2.4))]:
        fig, ax = plt.subplots(figsize=size, dpi=300)
        fn(ax)
        fig.savefig(FIG / f"section2_{name}.png", dpi=300, bbox_inches="tight", facecolor="white")
        plt.close(fig)
    print("wrote", sorted(p.name for p in FIG.glob("section2*.png")))
