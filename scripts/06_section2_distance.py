"""Section 2, within a tumor: are cells near hypoxic areas more organized than cells far away?

Finds the hypoxic foci in each GBM section, measures every other spot's distance to the nearest one,
and tests whether organization changes with distance. Repeats this with alternative definitions.
"""
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon

from common import (BLUE, FOCUS_QUANTILE, GBM, GRID, HYPOXIA_SEED, MUTED, RESULTS, load_positions, load_section,
                    save, score_gene_sets, window_coherence)

CORE_HYPOXIA = ["VEGFA", "ADM", "NDRG1", "BNIP3", "CA9", "PGK1", "ERO1A", "SLC2A1", "P4HA1", "ANKRD37", "LDHA"]
MIN_FOCI = 10                   # skip sections with fewer hypoxic spots than this
NEAR, FAR = 600, 1500           # micrometers
BINS = [0, 300, 600, 1000, 1500, 2500, np.inf]
BIN_NAMES = ["<=300", "300-600", "600-1000", "1000-1500", "1500-2500", ">2500"]
PRIMARY = "primary: MES-Hyp top 5%, authors' labels"
ANALYSES = [  # name, hypoxia score, percentile for foci, whose labels, malignant spots only?
    (PRIMARY, "MES.Hyp", FOCUS_QUANTILE, "authors", False),
    ("MES-Hyp top 10%", "MES.Hyp", 0.90, "authors", False),
    ("core hypoxia genes top 5%", "core", FOCUS_QUANTILE, "authors", False),
    ("independent labels", "MES.Hyp", FOCUS_QUANTILE, "independent", False),
    ("malignant spots only (mal_lev >= 0.5)", "MES.Hyp", FOCUS_QUANTILE, "authors", True)]


def test_distance(bins, outcome):
    """Mixed model (outcome ~ distance, section = random effect) and a near vs. far comparison."""
    close = bins[(bins["mean_dist_um"] <= 2500) & bins[outcome].notna()]
    close = close.assign(dist_mm=close["mean_dist_um"] / 1000)
    fit = smf.mixedlm(f"{outcome} ~ dist_mm", close, groups=close["sample"]).fit()
    low, high = fit.conf_int().loc["dist_mm"]

    def section_means(part):
        return part.groupby("sample").apply(lambda x: np.average(x[outcome], weights=x["n_spots"]))

    pairs = pd.DataFrame({"near": section_means(bins[bins["mean_dist_um"] <= NEAR]),
                          "far": section_means(bins[bins["mean_dist_um"] > FAR])}).dropna()
    difference = pairs["near"] - pairs["far"]
    return {"outcome": outcome, "n_sections": close["sample"].nunique(), "n_section_bins": len(close),
            "slope_per_mm": fit.params["dist_mm"], "slope_ci_low": low, "slope_ci_high": high,
            "slope_p": fit.pvalues["dist_mm"], "intercept": fit.params["Intercept"],
            "n_sections_near_far": len(pairs), "near_mean": pairs["near"].mean(), "far_mean": pairs["far"].mean(),
            "near_minus_far_median": difference.median(), "n_sections_near_higher": (difference > 0).sum(),
            "wilcoxon_p": wilcoxon(difference).pvalue}


def analyze():
    # ---- Hypoxia scores and positions of all GBM spots ----
    rng = np.random.default_rng(HYPOXIA_SEED)
    scores = pd.read_csv(RESULTS / "mp_scores.csv.gz").set_index("barcode")
    hypoxia = {}
    for section in GBM:
        table = scores.loc[scores["sample"] == section, ["MES.Hyp"]]
        table["core"] = score_gene_sets(load_section(section), {"core": CORE_HYPOXIA}, rng)["core"]
        # Convert grid positions to micrometers (neighboring spots are 100 apart). Keep this order of
        # multiplication: some spots lie exactly on a bin edge, where rounding decides their bin.
        hypoxia[section] = table.join(load_positions(section)[["array_col", "array_row"]] * 50 * [1, np.sqrt(3)])
    all_spots = pd.concat(hypoxia.values())

    spots = pd.read_csv(RESULTS / "section1_spots.csv.gz")
    spots["structured"] = (spots["zone_own"] == "structured") * 100.0
    # Local coherence of the other programs only, so hypoxic cells don't count toward their own effect
    for _, group in spots.groupby(["sample", "labels"]):
        window, _ = window_coherence(group["label"], group["array_row"], group["array_col"], (5,), leave_out="MES.Hyp")
        spots.loc[group.index, "coherence"] = window["r5"].to_numpy()

    # ---- Average each section in distance bins ----
    bins, foci_counts = [], []
    for name, score, quantile, who, malignant_only in ANALYSES:
        cutoff = all_spots[score].quantile(quantile)
        for section in GBM:
            table = hypoxia[section]
            xy = table[["array_col", "array_row"]].to_numpy()
            focus = table[score] >= cutoff
            foci_counts.append({"config": name, "sample": section, "n_spots": len(table), "n_foci": focus.sum(),
                                "pct_foci": focus.mean() * 100, "threshold": cutoff})
            if focus.sum() < MIN_FOCI:
                continue
            distance = pd.Series(cKDTree(xy[focus]).query(xy)[0], index=table.index, name="distance")
            here = spots[(spots["sample"] == section) & (spots["labels"] == who)].set_index("barcode")
            here = here.join(distance[~focus], how="inner")
            if malignant_only:
                here = here[here["mal_lev"] >= 0.5]
            binned = here.groupby(pd.cut(here["distance"], BINS, labels=BIN_NAMES).rename("bin"), observed=True).agg(
                n_spots=("label", "size"), mean_dist_um=("distance", "mean"),
                coh_noHyp=("coherence", "mean"), pct_structured=("structured", "mean")).reset_index()
            binned.insert(0, "config", name)
            binned.insert(1, "sample", section)
            bins.append(binned)
    bins = pd.concat(bins)
    save(pd.DataFrame(foci_counts), "section2A_foci.csv")
    save(bins, "section2A_section_bins.csv", "%.5g")

    # ---- Test each analysis, and average the sections for the figure ----
    effects = []
    for name, *_ in ANALYSES:
        for outcome in ["coh_noHyp", "pct_structured"]:
            effects.append({"config": name, **test_distance(bins[bins["config"] == name], outcome)})
    save(pd.DataFrame(effects), "section2A_effects.csv")

    curve = bins.assign(bin=bins["bin"].astype(str)).groupby(["config", "bin"]).agg(
        n_sections=("sample", "nunique"), mean_dist_um=("mean_dist_um", "mean"),
        coh_noHyp_mean=("coh_noHyp", "mean"), coh_noHyp_se=("coh_noHyp", "sem"),
        pct_structured_mean=("pct_structured", "mean"), pct_structured_se=("pct_structured", "sem"))
    save(curve.reset_index(), "section2A_curve.csv", "%.5g")


# ---- Figure panel (drawn by 07_figure_page.py) ----
def draw_distance(ax, outcome, ylabel, top, unit=""):
    bins, curve, effects = [pd.read_csv(RESULTS / f"section2A_{name}.csv").query("config == @PRIMARY")
                            for name in ["section_bins", "curve", "effects"]]
    for _, section in bins.groupby("sample"):
        ax.plot(section["mean_dist_um"] / 1000, section[outcome], color="#b5b5b5", lw=0.9, zorder=1)
    curve = curve.sort_values("mean_dist_um")
    x, mean, se = curve["mean_dist_um"] / 1000, curve[f"{outcome}_mean"], curve[f"{outcome}_se"]
    ax.fill_between(x, mean - se, mean + se, color=BLUE, alpha=0.15, lw=0, zorder=2)
    ax.plot(x, mean, color=BLUE, lw=2, marker="o", ms=4, mec="white", mew=0.8, zorder=3)
    e = effects.set_index("outcome").loc[outcome]
    ax.set_title(f"slope {e['slope_per_mm']:+.2g}{unit}/mm (95% CI {e['slope_ci_low']:.2g} to "
                 f"{e['slope_ci_high']:.2g}), n = {e['n_sections']} sections", fontsize=6.5, color=MUTED, loc="right")
    ax.set(xlim=(0, 3.2), ylim=(0, top), xlabel="Distance to nearest hypoxic focus (mm)", ylabel=ylabel)
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)


if __name__ == "__main__":
    analyze()
