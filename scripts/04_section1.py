"""Section 1: how organized are GBM tumors?

Measures spatial coherence in the 13 GBM sections, compares it with shuffled labels, splits each
section into structured and disorganized zones, checks everything against the authors' own values,
and draws figures/section1.png.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from matplotlib.lines import Line2D
from statsmodels.stats.anova import anova_lm

from common import (AUTHORS, BLUE, FIGURES, GBM, GRID, MIN_ABUNDANCE, MUTED, ORANGE, RADII, RESULTS, TEXT,
                    ZONE_QUANTILE, assign_zones, load_positions, save, section_coherence, window_coherence)

R_COLS = [f"r{r}" for r in RADII]
ZONES = ["structured", "intermediate", "disorganized"]
# The authors split zones into malignant and normal; this maps them back to the three zones
AUTHORS_ZONES = {"st_mal": "structured", "st_norm": "structured", "dis_mal": "disorganized",
                 "dis_norm": "disorganized", "Intermediate": "intermediate"}


def authors_name(section):
    """GBM_ZH881_inf -> ZH881inf, GBM_zh1019inf -> ZH1019inf"""
    return section.removeprefix("GBM_").replace("_", "").replace("zh", "ZH")


def percent(column, values=ZONES):
    return {f"pct_{v}": (column == v).mean() * 100 for v in values}


def analyze():
    authors_labels = pd.read_csv(AUTHORS / "csv" / "spot_labels.csv")
    authors_windows = pd.read_csv(AUTHORS / "csv" / "window_scores.csv")
    authors_zones = pd.read_csv(AUTHORS / "csv" / "zones.csv")
    my_labels = pd.read_csv(RESULTS / "mp_scores.csv.gz")

    # ---- Coherence of every section, with the authors' labels and with mine ----
    programs, sections, spots, validation, steps = [], [], [], [], {}
    for section in GBM:
        name = authors_name(section)
        positions = load_positions(section)
        label_sets = {
            "authors": authors_labels[authors_labels["sample"] == name].set_index("barcode")["mp"],
            "independent": my_labels[my_labels["sample"] == section].set_index("barcode")["label"]}
        for who, labels in label_sets.items():
            row, col = positions.loc[labels.index, ["array_row", "array_col"]].to_numpy().T
            table, summary = section_coherence(labels, row, col)
            programs.append(table.assign(sample=section, labels=who, null="tissue"))
            sections.append({"sample": section, "labels": who, **summary})
            windows, steps[section, who] = window_coherence(labels, row, col)
            spots.append(pd.DataFrame({"sample": section, "labels": who, "barcode": labels.index,
                                       "label": labels.values, "array_row": row, "array_col": col}).join(windows))
            if who == "authors":
                table, _ = section_coherence(labels, row, col, shuffle="array")
                programs.append(table.assign(sample=section, labels=who, null="array"))
                # Do my window scores match the ones the authors saved?
                theirs = authors_windows[authors_windows["sample"] == name].set_index("barcode").loc[labels.index]
                for radius in RADII:
                    x, y = windows[f"r{radius}"], theirs[f"r{radius}"].reset_index(drop=True)
                    validation.append({"sample": section, "radius": radius, "n": (x.notna() & y.notna()).sum(),
                                       "pearson_r": x.corr(y), "median_abs_diff": (x - y).abs().median(),
                                       "nan_pattern_equal": (x.isna() == y.isna()).all()})
        print(f"{section} done")
    programs, spots = pd.concat(programs), pd.concat(spots, ignore_index=True)
    programs = programs[programs["abundance"] >= MIN_ABUNDANCE]
    save(pd.DataFrame(validation), "section1_window_validation.csv", "%.5g")

    # ---- Zones, using cut-offs from my 13 sections or from the authors' 26 ----
    cutoffs = {("authors", "own_13_sections"): spots[spots["labels"] == "authors"][R_COLS].quantile(ZONE_QUANTILE),
               ("independent", "own_13_sections"): spots[spots["labels"] == "independent"][R_COLS].quantile(ZONE_QUANTILE),
               ("authors", "authors_26_sections"): authors_windows[R_COLS].quantile(ZONE_QUANTILE)}
    save(pd.DataFrame([{"labels": who, "source": source, **c} for (who, source), c in cutoffs.items()]),
         "section1_zone_thresholds.csv", "%.5g")
    for (who, source), cutoff in cutoffs.items():
        column = "zone_own" if source == "own_13_sections" else "zone_authors26"
        for section in GBM:
            here = (spots["labels"] == who) & (spots["sample"] == section)
            spots.loc[here, column] = assign_zones(spots.loc[here, R_COLS], cutoff.to_numpy(), steps[section, who])

    # Add the authors' zones and malignancy scores
    theirs = authors_zones.rename(columns={"zone": "zone_paper"}).assign(labels="authors")
    theirs["sample"] = theirs["sample"].map({authors_name(s): s for s in GBM})
    spots = spots.merge(theirs, on=["sample", "labels", "barcode"], how="left")
    spots["zone_paper3"] = spots["zone_paper"].map(AUTHORS_ZONES)
    structured, disorganized = spots["zone_own"] == "structured", spots["zone_own"] == "disorganized"
    spots["zone4_own"] = np.select(
        [spots["labels"] != "authors", structured & (spots["mal_lev"] >= 0.4), structured,
         disorganized & (spots["mal_lev"] >= 0.5), disorganized],
        [None, "st_mal", "st_norm", "dis_mal", "dis_norm"], "Intermediate")
    save(spots, "section1_spots.csv.gz", "%.5g")

    # ---- Zone percentages per section ----
    for summary in sections:
        here = spots[(spots["sample"] == summary["sample"]) & (spots["labels"] == summary["labels"])]
        columns = ["zone_own", "zone_authors26", "zone_paper3"] if summary["labels"] == "authors" else ["zone_own"]
        for column in columns:
            summary.update({f"{column}_{k}": v for k, v in percent(here[column]).items()})
        if summary["labels"] == "authors":
            for source in ["own", "authors26"]:
                summary[f"zone_agreement_{source}_vs_paper_pct"] = (
                    here[f"zone_{source}"] == here["zone_paper3"]).mean() * 100
    save(pd.DataFrame(sections), "section1_sample_coherence.csv", "%.5g")

    # ---- Zone percentages over all spots (Table 1 in the report) ----
    with_authors, with_mine = spots[spots["labels"] == "authors"], spots[spots["labels"] == "independent"]
    all26 = authors_zones.assign(zone3=authors_zones["zone"].map(AUTHORS_ZONES))
    summary = []
    for title, who, table, zone, zone4 in [
            ("ours: own thresholds (13 sections)", "authors", with_authors, "zone_own", "zone4_own"),
            ("ours: authors' 26-section thresholds", "authors", with_authors, "zone_authors26", None),
            ("authors' final_zones, same 13 sections", "authors", with_authors, "zone_paper3", "zone_paper"),
            ("ours: own thresholds (13 sections)", "independent", with_mine, "zone_own", None),
            ("authors' final_zones, all 26 sections", "authors", all26, "zone3", "zone")]:
        line = {"zones": title, "labels": who, "n_spots": len(table), **percent(table[zone])}
        if zone4:
            line.update(percent(table[zone4], ["st_mal", "dis_mal", "st_norm", "dis_norm", "Intermediate"]))
        line["median_section_pct_structured"] = (
            (table[zone] == "structured").groupby(table["sample"]).mean().median() * 100)
        if table is with_authors:
            line["spot_agreement_with_authors_zones_pct"] = (table[zone] == table["zone_paper3"]).mean() * 100
        summary.append(line)
    summary.append({"zones": "paper text (26 sections)", "labels": "authors", "pct_structured": 48,
                    "pct_st_mal": 39, "pct_dis_mal": 22, "pct_st_norm": 8, "pct_dis_norm": 6})
    save(pd.DataFrame(summary), "section1_zone_summary.csv")

    # ---- How often do my labels agree with the authors'? ----
    both = with_authors.merge(with_mine, on=["sample", "barcode"])
    both["agree"] = (both["label_x"] == both["label_y"]) * 100
    agreement = both.groupby("sample")["agree"].agg(n_shared="size", pct_agree="mean").reset_index()
    agreement.loc[len(agreement)] = ["pooled", len(both), both["agree"].mean()]
    save(agreement, "section1_label_agreement.csv")

    # ---- Does coherence depend on the section or on the program? (two-way ANOVA) ----
    tissue = programs[programs["null"] == "tissue"]
    anova = []
    for who in ["authors", "independent"]:
        for exclude in [False, True]:   # with and without the paper's two exceptions
            data = tissue[tissue["labels"] == who]
            if exclude:
                data = data[~data["program"].isin(["MES.Hyp", "Prolif.Metab"])]
            result = anova_lm(smf.ols("coherence ~ C(sample) + C(program)", data=data).fit(), typ=2)
            for term, title, paper_p in [("C(sample)", "sample", 3e-6), ("C(program)", "state (MP)", 0.23)]:
                anova.append({"labels": who, "excludes_MESHyp_ProlifMetab": exclude, "term": title,
                              "df": result.loc[term, "df"], "F": result.loc[term, "F"],
                              "p": result.loc[term, "PR(>F)"], "n_obs": len(data), "paper_p": paper_p})
    save(pd.DataFrame(anova), "section1_anova.csv")

    means = tissue.groupby(["labels", "program"])["coherence"].agg(["mean", "std", "count"]).reset_index()
    save(means.rename(columns={"count": "n_sections"}), "section1_mp_mean_coherence.csv")

    # ---- Does the way of shuffling matter? (mine vs. the authors') ----
    pairs = programs[programs["labels"] == "authors"].pivot(
        index=["sample", "program"], columns="null", values=["null_mean", "coherence"])
    save(pd.DataFrame([{
        "n_sample_program_pairs": len(pairs),
        **{f"median_{value}_{null}": pairs[value, null].median()
           for value in ["null_mean", "coherence"] for null in ["tissue", "array"]},
        "spearman_coherence_tissue_vs_array": pairs["coherence"].corr("spearman").iloc[0, 1],
    }]), "section1_null_comparison.csv")


# ---- Figure panels (07_figure_page.py reuses these) ----
EXAMPLES = ["GBM_ZH916bulk", "GBM_zh1019inf", "GBM_MGH258"]  # high, medium and low % structured
PROGRAM_GROUPS = {      # group: (color, programs)
    "MES-Hyp": ("#f2a600", ["MES.Hyp"]),
    "MES-like": (ORANGE, ["MES", "MES.Ast"]),
    "AC/OPC/NPC-like": (BLUE, ["AC", "OPC", "NPC"]),
    "Chrom-Reg/Prolif-Metab": ("#6a4ce2", ["Chromatin.Reg", "Prolif.Metab"]),
    "Myeloid": ("#00b894", ["Mac", "Inflammatory.Mac"]),
    "Vascular": ("#ee7fac", ["Vasc"]),
    "Normal brain": ("#008a17", ["Neuron", "Oligo", "Reactive.Ast"])}
ZONE_COLORS = {"structured": BLUE, "intermediate": "#c8c8c8", "disorganized": ORANGE}


def read(name):
    table = pd.read_csv(RESULTS / name)
    return table[table["labels"] == "authors"]


def draw_maps(axes, column, colors, legend, legend_title):
    spots = read("section1_spots.csv.gz")
    for ax, section in zip(axes, EXAMPLES):
        here = spots[spots["sample"] == section]
        title = section.removeprefix("GBM_")
        if column == "zone_own":
            title += f": {(here[column] == 'structured').mean() * 100:.0f}% structured"
        ax.scatter(here["array_col"], -here["array_row"] * np.sqrt(3), c=here[column].map(colors),
                   s=4.2, marker="h", linewidths=0)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(title, fontsize=8, color=TEXT, pad=2)
    handles = [Line2D([], [], marker="h", ls="", color=c, markersize=6, label=k) for k, c in legend.items()]
    axes[-1].legend(handles=handles, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False,
                    fontsize=7, title=legend_title, title_fontsize=7)


def draw_labels(axes):
    colors = {program: color for color, members in PROGRAM_GROUPS.values() for program in members}
    legend = {group: color for group, (color, _) in PROGRAM_GROUPS.items()}
    draw_maps(axes, "label", colors, legend, "Spot label (authors' MPs)")


def draw_zones(axes):
    draw_maps(axes, "zone_own", ZONE_COLORS, ZONE_COLORS, "Zone (this work)")


def draw_shuffle_test(ax):
    data = read("section1_sample_coherence.csv").sort_values("obs_same_nb")
    y = np.arange(len(data))
    mean, sd = data["null_same_nb_mean"], data["null_same_nb_sd"]
    ax.hlines(y, mean - 2 * sd, mean + 2 * sd, color="#9c9c9c", lw=4,
              label="Shuffled labels (mean ± 2 SD, 100 perm.)")
    ax.scatter(data["obs_same_nb"], y, s=22, color=BLUE, zorder=3, edgecolor="white", lw=0.8, label="Observed")
    ax.set_yticks(y, data["sample"].str.removeprefix("GBM_"), fontsize=6.5)
    ax.set_xlabel("Mean same-label neighbours per spot (of 6)")
    ax.set_xlim(0, 3.2)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=6.5, loc="lower left", bbox_to_anchor=(0, 1.0),
              handlelength=1.2, borderaxespad=0.2)


def draw_vs_authors(ax):
    data = read("section1_sample_coherence.csv")
    ax.plot([0, 100], [0, 100], color="#c8c8c8", lw=1, zorder=1)
    ax.scatter(data["zone_paper3_pct_structured"], data["zone_own_pct_structured"], s=22, color=BLUE,
               edgecolor="white", lw=0.8, zorder=3)
    for name, x, y in zip(data["sample"], data["zone_paper3_pct_structured"], data["zone_own_pct_structured"]):
        if abs(x - y) > 8:
            ax.annotate(name.removeprefix("GBM_"), (x, y), fontsize=6, color=MUTED, xytext=(0, -10),
                        textcoords="offset points", ha="center")
    ax.set(xlim=(0, 100), ylim=(0, 100), aspect="equal", xlabel="% structured, authors' zones",
           ylabel="% structured, this work")
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def draw_programs(ax):
    data = read("section1_mp_mean_coherence.csv").sort_values("mean")
    y = np.arange(len(data))
    ax.errorbar(data["mean"], y, xerr=data["std"], fmt="o", color=BLUE, ms=4.5, mec="white", mew=0.8,
                ecolor="#9c9c9c", elinewidth=1, capsize=0)
    ax.set_yticks(y, [f"{p.replace('.', '-')} ({n})" for p, n in zip(data["program"], data["n_sections"])],
                  fontsize=6.5)
    ax.set_xlabel("Spatial coherence\n(mean ± SD; n sections)")
    ax.set_xlim(0, 1)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def make_figure():
    fig = plt.figure(figsize=(7.2, 7.0), dpi=300)
    maps = fig.add_gridspec(2, 3, hspace=0.22, wspace=0.12, left=0.03, right=0.76, top=0.97, bottom=0.36)
    plots = fig.add_gridspec(1, 3, left=0.12, right=0.97, top=0.29, bottom=0.08, wspace=0.95,
                             width_ratios=[1.0, 0.8, 1.0])
    a, b = [[fig.add_subplot(maps[i, j]) for j in range(3)] for i in range(2)]
    c, d, e = [fig.add_subplot(plots[0, j]) for j in range(3)]
    draw_labels(a)
    draw_zones(b)
    draw_shuffle_test(c)
    draw_vs_authors(d)
    draw_programs(e)
    for ax, letter in [(a[0], "A"), (b[0], "B")]:
        ax.text(-0.02, 1.02, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom", ha="right")
    for ax, letter, x in [(c, "C", -0.45), (d, "D", -0.35), (e, "E", -0.45)]:
        ax.text(x, 1.13, letter, transform=ax.transAxes, fontsize=11, fontweight="bold")
    fig.savefig(FIGURES / "section1.png", facecolor="white")


if __name__ == "__main__":
    analyze()
    make_figure()
