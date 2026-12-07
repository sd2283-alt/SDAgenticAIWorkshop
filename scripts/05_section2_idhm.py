"""Section 2, across tumors: are IDH-mutant tumors, which have little hypoxia, less organized than GBM?

Compares 13 GBM with 6 IDH-mutant sections, relates hypoxia to organization, and repeats the
comparison with other window sizes and cut-offs. Uses my labels, because the authors released none
for the IDH-mutant sections.
"""
from itertools import product

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

from common import (BLUE, FOCUS_QUANTILE, GBM, GRID, IDHM, MUTED, ORANGE, RADII, RESULTS, TEXT, ZONE_QUANTILE,
                    assign_zones, load_positions, save, section_coherence, window_coherence)

# Robustness grid
RADIUS_SETS = [(3, 5, 8), (5, 8, 11), (8, 11, 15)]
QUANTILES = [0.3, 0.4, 0.5]
COLORS = {"GBM": BLUE, "IDHm": ORANGE}


def analyze():
    scores = pd.read_csv(RESULTS / "mp_scores.csv.gz")
    gbm_spots = pd.read_csv(RESULTS / "section1_spots.csv.gz")
    cutoffs = pd.read_csv(RESULTS / "section1_zone_thresholds.csv").query("labels == 'independent'")
    cutoffs = cutoffs[[f"r{r}" for r in RADII]].to_numpy()[0]   # GBM cut-offs, so both groups share a scale

    # ---- Window scores at every radius, for all sections ----
    windows = {}    # (section, whose labels) -> (window scores, distances between spots)
    all_radii = sorted({r for radii in RADIUS_SETS for r in radii})
    for (section, who), spots in gbm_spots.groupby(["sample", "labels"]):
        windows[section, who] = window_coherence(spots["label"], spots["array_row"], spots["array_col"], all_radii)

    idhm = []
    for section in IDHM:
        labels = scores[scores["sample"] == section].set_index("barcode")["label"]
        row, col = load_positions(section).loc[labels.index, ["array_row", "array_col"]].to_numpy().T
        _, summary = section_coherence(labels, row, col)
        window, steps = windows[section, "independent"] = window_coherence(labels, row, col, all_radii)
        zones = assign_zones(window[[f"r{r}" for r in RADII]], cutoffs, steps)
        idhm.append({"sample": section, **summary, **{f"zone_own_pct_{z}": (zones == z).mean() * 100
                                                      for z in ["structured", "intermediate", "disorganized"]}})

    # ---- One row per section ----
    gbm = pd.read_csv(RESULTS / "section1_sample_coherence.csv").query("labels == 'independent'")
    columns = [c for c in idhm[0] if c != "null_same_nb_sd"]
    sections = pd.concat([gbm[columns], pd.DataFrame(idhm)[columns]], ignore_index=True)
    sections["group"] = sections["sample"].str.split("_").str[0]
    focus_cutoff = scores.loc[scores["sample"].isin(GBM), "MES.Hyp"].quantile(FOCUS_QUANTILE)
    by_section = scores.assign(focus=scores["MES.Hyp"] >= focus_cutoff,
                               is_hypoxic=scores["label"] == "MES.Hyp").groupby("sample")
    sections = sections.join(pd.DataFrame({
        "pct_foci": by_section["focus"].mean() * 100,
        "median_mes_hyp": by_section["MES.Hyp"].median(),
        "median_homogeneity": by_section["homogeneity"].median(),
        "pct_MESHyp_spots": by_section["is_hypoxic"].mean() * 100}), on="sample")
    save(sections, "section2B_sections.csv", "%.5g")

    # ---- GBM vs. IDH-mutant ----
    is_gbm = sections["group"] == "GBM"
    tests = []
    for metric in ["mean_coherence_all", "mean_coherence_fig4b_set", "zone_own_pct_structured",
                   "zone_own_pct_disorganized", "z", "pct_foci", "pct_MESHyp_spots", "median_homogeneity"]:
        a, b = sections.loc[is_gbm, metric], sections.loc[~is_gbm, metric]
        u, p = mannwhitneyu(a, b)
        tests.append({"metric": metric, "n_GBM": len(a), "n_IDHm": len(b), "median_GBM": a.median(),
                      "median_IDHm": b.median(), "diff_medians": a.median() - b.median(), "U": u,
                      "rank_biserial_r": 2 * u / (len(a) * len(b)) - 1, "p": p})
    save(pd.DataFrame(tests), "section2B_tests.csv")

    # ---- Does organization follow hypoxia? Or just how clear the labels are? ----
    groups = {"all 19 sections": sections, "GBM only": sections[is_gbm], "IDHm only": sections[~is_gbm]}
    metrics = ["zone_own_pct_structured", "mean_coherence_fig4b_set"]

    def correlate(metric, group, column, title):
        rho, p = spearmanr(groups[group][column], groups[group][metric])
        return {"metric": metric, "sections": group, "n": len(groups[group]), "test": title, "stat": rho, "p": p}

    link = []
    for metric in metrics:
        for group in ["all 19 sections", "GBM only"]:
            link.append(correlate(metric, group, "pct_foci", "Spearman vs % foci"))
        has_foci = groups["GBM only"]["pct_foci"] > 0
        a, b = groups["GBM only"].loc[has_foci, metric], groups["GBM only"].loc[~has_foci, metric]
        u, p = mannwhitneyu(a, b)
        link.append({"metric": metric, "sections": "GBM with vs without foci", "n": f"{len(a)} vs {len(b)}",
                     "test": "Mann-Whitney", "stat": u, "p": p,
                     "median_with": a.median(), "median_without": b.median()})
    for metric, group in product(metrics, groups):
        link.append(correlate(metric, group, "median_homogeneity",
                              "Spearman vs median homogeneity (confound check)"))
    save(pd.DataFrame(link), "section2B_hypoxia_link.csv")

    # ---- Robustness: other window sizes and cut-offs ----
    grid, per_section = [], {}
    for radii, quantile in product(RADIUS_SETS, QUANTILES):
        columns = [f"r{r}" for r in radii]
        structured = {}
        for who in ["authors", "independent"]:
            cutoff = pd.concat([windows[s, who][0][columns] for s in GBM]).quantile(quantile).to_numpy()
            for section in GBM + (IDHM if who == "independent" else []):
                window, steps = windows[section, who]
                structured[section, who] = assign_zones(window[columns], cutoff, steps) == "structured"
        percent = {key: spots.mean() * 100 for key, spots in structured.items()}
        a = [percent[s, "independent"] for s in GBM]
        b = [percent[s, "independent"] for s in IDHM]
        u, p = mannwhitneyu(a, b)
        per_section[radii, quantile] = [percent[s, "authors"] for s in GBM]
        grid.append({"radii": "/".join(map(str, radii)), "quantile": quantile,
                     "paper_setting": (radii, quantile) == (RADII, ZONE_QUANTILE),
                     "gbm_pooled_pct_structured_authors_labels":
                         np.concatenate([structured[s, "authors"] for s in GBM]).mean() * 100,
                     "gbm_median_pct_structured_indep": np.median(a),
                     "idhm_median_pct_structured_indep": np.median(b), "gbm_vs_idhm_U": u, "gbm_vs_idhm_p": p})
    grid = pd.DataFrame(grid)
    grid["spearman_sections_vs_paper_setting"] = [
        spearmanr(values, per_section[RADII, ZONE_QUANTILE])[0] for values in per_section.values()]
    save(grid, "section2_robustness.csv")


# ---- Figure panels (drawn by 07_figure_page.py) ----
def draw_groups(ax, metric, ylabel, top):
    sections = pd.read_csv(RESULTS / "section2B_sections.csv")
    test = pd.read_csv(RESULTS / "section2B_tests.csv").set_index("metric").loc[metric]
    rng = np.random.default_rng(0)      # sideways jitter, so the dots don't overlap
    for x, group in enumerate(COLORS):
        values = sections.loc[sections["group"] == group, metric]
        ax.scatter(x + rng.uniform(-0.12, 0.12, len(values)), values, s=20, color=COLORS[group],
                   edgecolor="white", lw=0.8, zorder=3)
        ax.hlines(values.median(), x - 0.25, x + 0.25, color=TEXT, lw=1.5, zorder=4)
    ax.text(0.5, 0.98, f"p = {test['p']:.2g} (Mann-Whitney)\nr = {test['rank_biserial_r']:.2f}",
            transform=ax.transAxes, ha="center", va="top", fontsize=6.5, color=MUTED)
    ax.set_xticks([0, 1], [f"GBM\n(n={test['n_GBM']:.0f})", f"IDH-mutant\n(n={test['n_IDHm']:.0f})"])
    ax.set(xlim=(-0.6, 1.6), ylim=(0, top), ylabel=ylabel)
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def draw_hypoxia_link(ax):
    sections = pd.read_csv(RESULTS / "section2B_sections.csv")
    for group, name in [("GBM", "GBM"), ("IDHm", "IDH-mutant")]:
        data = sections[sections["group"] == group]
        ax.scatter(data["pct_foci"], data["zone_own_pct_structured"], s=22, color=COLORS[group],
                   edgecolor="white", lw=0.8, label=name, zorder=3)
    test = pd.read_csv(RESULTS / "section2B_hypoxia_link.csv").iloc[0]     # all 19 sections, % structured
    ax.set_title(f"Spearman ρ = {test['stat']:.2f}, p = {test['p']:.1g}, n = 19", fontsize=6.5, color=MUTED, loc="right")
    ax.set(xlim=(-0.5, 15), ylim=(-3, 100), xlabel="% spots in hypoxic foci\n(MES-Hyp ≥ GBM 95th pct.)",
           ylabel="% spots structured")
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=6.5, loc="upper left")


if __name__ == "__main__":
    analyze()
