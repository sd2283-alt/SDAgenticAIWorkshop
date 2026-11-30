"""Section 1: reproduce spatial coherence (Fig. 4A-C) and organized vs. disorganized zones (Fig. 4D-E).

Method: scripts/coherence.py (own implementation; see the docstring there for the definitions and
for where it differs from the authors' Module2_spatial_coherence_org_zones.R).
Inputs:  data/visium (01), data/authors_inputs/csv (04), results/mp_scores.csv.gz (05)
Outputs: results/section1_*.csv, results/section1_spots.csv.gz
Run:     python scripts/10_spatial_coherence.py      (~1-2 min on 2 cores)

Independent unit = tumour section (n = 13 GBM sections). Spot-level counts are pooled only where
the paper pools them (the 48% structured figure).
"""
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from coherence import (assign_zones, hop_distances, hex_neighbors,  # noqa: E402
                       program_coherence, window_coherence, window_null_mc)
from visium_io import ROOT, VISIUM, read_positions  # noqa: E402

warnings.filterwarnings("ignore")
t0 = time.time()
RES = ROOT / "results"
CSV = ROOT / "data" / "authors_inputs" / "csv"
N_PERM, RADII, Q = 100, (5, 8, 11), 0.40
# Fig. 4B programs (authors' p1_samp list, renamed to the current MP names): no MES-Hyp,
# Prolif-Metab or Neuron.
FIG4B_SET = ["AC", "NPC", "OPC", "MES", "Chromatin.Reg", "MES.Ast", "Inflammatory.Mac", "Mac",
             "Vasc", "Oligo", "Reactive.Ast"]
# Paper values stated in the text (Greenwald et al. 2024, Results, "GBM tumors contain co-occurring
# structured and disorganized regions"); pooled over all 26 GBM sections.
PAPER = {"structured": 48.0, "st_mal": 39.0, "dis_mal": 22.0, "st_norm": 8.0, "dis_norm": 6.0,
         "anova_p_sample": 0.000003, "anova_p_state": 0.23}


def authors_name(d):  # GBM_ZH881_inf -> ZH881inf, GBM_zh1019inf -> ZH1019inf
    return d.removeprefix("GBM_").replace("_", "").replace("zh", "ZH")


labs = pd.read_csv(CSV / "spot_labels.csv")
awin = pd.read_csv(CSV / "window_scores.csv")
azones = pd.read_csv(CSV / "zones.csv")
indep = pd.read_csv(RES / "mp_scores.csv.gz", usecols=["sample", "barcode", "label"])

# authors' 40% thresholds, pooled over their 26 sections (as in Module 2)
th_authors26 = awin[[f"r{r}" for r in RADII]].quantile(Q).to_numpy()

gbm_dirs = sorted(p.name for p in VISIUM.iterdir() if p.name.startswith("GBM_"))
prog_rows, samp_rows, spot_rows, wval_rows = [], [], [], []
Dmats = {}

for d in gbm_dirs:
    s = authors_name(d)
    pos = read_positions(VISIUM / d / "outs")
    sets = {
        "authors": labs[labs["sample"] == s].set_index("barcode")["mp"],
        "independent": indep[indep["sample"] == d].set_index("barcode")["label"],
    }
    for lset, L in sets.items():
        p = pos.loc[L.index]
        lab = L.to_numpy()
        nulls = ["tissue", "array"] if lset == "authors" else ["tissue"]
        for null in nulls:
            df, perm, obs_sc, codes, progs = program_coherence(
                lab, p.array_row, p.array_col, n_perm=N_PERM, null=null, seed=1)
            df.insert(0, "null", null); df.insert(0, "labels", lset); df.insert(0, "sample", d)
            prog_rows.append(df)
            if null == "tissue":
                # sample-level statistic: mean same-label neighbours per spot, vs. shuffled labels
                nper = df["n_spots"].to_numpy()
                null_all = (perm * nper[:, None]).sum(0) / nper.sum()
                obs_all = obs_sc.mean()
                keep = df["abundance"] >= 0.05
                f4b = keep & df["program"].isin(FIG4B_SET)
                samp_rows.append({
                    "sample": d, "labels": lset, "n_spots": len(lab), "n_programs_5pct": int(keep.sum()),
                    "mean_coherence_all": df.loc[keep, "coherence"].mean(),
                    "mean_coherence_fig4b_set": df.loc[f4b, "coherence"].mean(),
                    "obs_same_nb": obs_all, "null_same_nb_mean": null_all.mean(),
                    "null_same_nb_sd": null_all.std(ddof=1),
                    "z": (obs_all - null_all.mean()) / null_all.std(ddof=1),
                    "p_perm": ((null_all >= obs_all).sum() + 1) / (N_PERM + 1),
                })
        W, D = window_coherence(lab, p.array_row, p.array_col, radii=RADII)
        W.index = L.index
        Dmats[(d, lset)] = D
        spot = pd.DataFrame({"sample": d, "labels": lset, "barcode": L.index, "label": lab,
                             "array_row": p.array_row.values, "array_col": p.array_col.values})
        spot = pd.concat([spot.reset_index(drop=True), W.reset_index(drop=True)], axis=1)
        spot_rows.append(spot)
        if lset == "authors":
            a = awin[awin["sample"] == s].set_index("barcode").loc[L.index]
            for r in RADII:
                x, y = W[f"r{r}"], a[f"r{r}"]
                ok = x.notna() & y.notna()
                wval_rows.append({"sample": d, "radius": r, "n": int(ok.sum()),
                                  "pearson_r": np.corrcoef(x[ok], y[ok])[0, 1],
                                  "median_abs_diff": float(np.median(np.abs(x[ok] - y[ok]))),
                                  "nan_pattern_equal": bool((x.isna() == y.isna()).all())})
    print(f"{d}: done ({time.time() - t0:.0f}s)")

prog = pd.concat(prog_rows, ignore_index=True)
samp = pd.DataFrame(samp_rows)
spots = pd.concat(spot_rows, ignore_index=True)
wval = pd.DataFrame(wval_rows)

# ---- zones ---------------------------------------------------------------------------------
th_rows = []
for lset in ["authors", "independent"]:
    sub = spots[spots["labels"] == lset]
    th_own = sub[[f"r{r}" for r in RADII]].quantile(Q).to_numpy()
    th_rows.append({"labels": lset, "source": "own_13_sections", **{f"r{r}": v for r, v in zip(RADII, th_own)}})
    for thname, th in [("own", th_own), ("authors26", th_authors26)]:
        if lset == "independent" and thname == "authors26":
            continue
        for d in gbm_dirs:
            m = (spots["labels"] == lset) & (spots["sample"] == d)
            z, st0, dis0 = assign_zones(spots.loc[m, [f"r{r}" for r in RADII]], th, Dmats[(d, lset)])
            spots.loc[m, f"zone_{thname}"] = z
th_rows.append({"labels": "authors", "source": "authors_26_sections",
                **{f"r{r}": v for r, v in zip(RADII, th_authors26)}})
thresholds = pd.DataFrame(th_rows)

# attach authors' zones + malignancy (authors' label spots only)
az = azones.copy()
az["sample"] = az["sample"].map({authors_name(d): d for d in gbm_dirs})
az = az.dropna(subset=["sample"])
spots = spots.merge(az.assign(labels="authors").rename(columns={"zone": "zone_paper"}),
                    on=["sample", "labels", "barcode"], how="left")
simple = {"st_mal": "structured", "st_norm": "structured", "dis_mal": "disorganized",
          "dis_norm": "disorganized", "Intermediate": "intermediate"}
spots["zone_paper3"] = spots["zone_paper"].map(simple)


def four_class(z, mal):  # paper: structured malignant if mal >= 0.4, disorganized malignant if >= 0.5
    return np.select([(z == "structured") & (mal >= 0.4), z == "structured",
                      (z == "disorganized") & (mal >= 0.5), z == "disorganized"],
                     ["st_mal", "st_norm", "dis_mal", "dis_norm"], "Intermediate")


A = spots["labels"] == "authors"
spots.loc[A, "zone4_own"] = four_class(spots.loc[A, "zone_own"], spots.loc[A, "mal_lev"])

# per-sample zone percentages
def pct(x, lev):
    return (x.value_counts(normalize=True).reindex(lev, fill_value=0) * 100)


ZL = ["structured", "intermediate", "disorganized"]
zrows = []
for (d, lset), g in spots.groupby(["sample", "labels"]):
    row = {"sample": d, "labels": lset}
    cols = ["zone_own", "zone_authors26", "zone_paper3"] if lset == "authors" else ["zone_own"]
    for c in cols:
        for k, v in pct(g[c], ZL).items():
            row[f"{c}_pct_{k}"] = v
    if lset == "authors":
        row["zone_agreement_own_vs_paper_pct"] = (g["zone_own"] == g["zone_paper3"]).mean() * 100
        row["zone_agreement_authors26_vs_paper_pct"] = (g["zone_authors26"] == g["zone_paper3"]).mean() * 100
    zrows.append(row)
zsamp = pd.DataFrame(zrows)
samp = samp.merge(zsamp, on=["sample", "labels"])

# pooled summary vs paper
FOUR = ["st_mal", "dis_mal", "st_norm", "dis_norm", "Intermediate"]
sumrows = []
a = spots[A]
for name, col3, col4 in [("ours: own thresholds (13 sections)", "zone_own", "zone4_own"),
                         ("ours: authors' 26-section thresholds", "zone_authors26", None),
                         ("authors' final_zones, same 13 sections", "zone_paper3", "zone_paper")]:
    r = {"zones": name, "labels": "authors", "n_spots": len(a),
         **{f"pct_{k}": v for k, v in pct(a[col3], ZL).items()}}
    if col4:
        r.update({f"pct_{k}": v for k, v in pct(a[col4], FOUR).items()})
    r["median_section_pct_structured"] = (a.groupby("sample")[col3]
                                          .apply(lambda x: (x == "structured").mean() * 100).median())
    r["spot_agreement_with_authors_zones_pct"] = (a[col3] == a["zone_paper3"]).mean() * 100
    sumrows.append(r)
ii = spots[spots["labels"] == "independent"]
sumrows.append({"zones": "ours: own thresholds (13 sections)", "labels": "independent", "n_spots": len(ii),
                **{f"pct_{k}": v for k, v in pct(ii["zone_own"], ZL).items()},
                "median_section_pct_structured": ii.groupby("sample")["zone_own"]
                .apply(lambda x: (x == "structured").mean() * 100).median()})
az26 = azones.copy(); az26["z3"] = az26["zone"].map(simple)
sumrows.append({"zones": "authors' final_zones, all 26 sections", "labels": "authors", "n_spots": len(az26),
                **{f"pct_{k}": v for k, v in pct(az26["z3"], ZL).items()},
                **{f"pct_{k}": v for k, v in pct(az26["zone"], FOUR).items()},
                "median_section_pct_structured": az26.groupby("sample")["z3"]
                .apply(lambda x: (x == "structured").mean() * 100).median()})
sumrows.append({"zones": "paper text (26 sections)", "labels": "authors",
                "pct_structured": PAPER["structured"], "pct_st_mal": PAPER["st_mal"],
                "pct_dis_mal": PAPER["dis_mal"], "pct_st_norm": PAPER["st_norm"], "pct_dis_norm": PAPER["dis_norm"]})
zsum = pd.DataFrame(sumrows)

# zone confusion: ours (own thresholds) vs authors' final zones
zconf = pd.crosstab(a["zone_own"], a["zone_paper3"]).reindex(index=ZL, columns=ZL, fill_value=0)

# ---- label agreement (independent vs authors), on spots present in both ----------------------
L2 = spots[A][["sample", "barcode", "label"]].merge(
    spots[~A][["sample", "barcode", "label"]], on=["sample", "barcode"], suffixes=("_authors", "_indep"))
lagree = (L2.assign(agree=L2["label_authors"] == L2["label_indep"])
          .groupby("sample").agg(n_shared=("agree", "size"), pct_agree=("agree", "mean")))
lagree["pct_agree"] *= 100
lagree.loc["pooled"] = [len(L2), (L2["label_authors"] == L2["label_indep"]).mean() * 100]
lconf = pd.crosstab(L2["label_authors"], L2["label_indep"])

# ---- two-way ANOVA (paper: sample effect p = 3e-6, state effect p = 0.23) ---------------------
an_rows = []
# The paper's sentence: "Apart from these exceptions [MES-Hyp high, Prolif-Metab low], spatial
# coherence varied more region specific than state specific (two-way ANOVA ...)". Whether the two
# exceptions were excluded is not stated, so both versions are run.
for lset in ["authors", "independent"]:
    for excl in [False, True]:
        pp = prog[(prog["labels"] == lset) & (prog["null"] == "tissue") & (prog["abundance"] >= 0.05)].copy()
        if excl:
            pp = pp[~pp["program"].isin(["MES.Hyp", "Prolif.Metab"])]
        fit = smf.ols("coherence ~ C(sample) + C(program)", data=pp).fit()
        tab = anova_lm(fit, typ=2)
        for term, lab_ in [("C(sample)", "sample"), ("C(program)", "state (MP)")]:
            an_rows.append({"labels": lset, "excludes_MESHyp_ProlifMetab": excl, "term": lab_,
                            "df": tab.loc[term, "df"], "F": tab.loc[term, "F"],
                            "p": tab.loc[term, "PR(>F)"], "n_obs": len(pp),
                            "paper_p": PAPER["anova_p_sample"] if lab_ == "sample" else PAPER["anova_p_state"]})
anova = pd.DataFrame(an_rows)

# effect of the null choice (authors' full-array scatter vs. within-tissue shuffle), authors' labels
nullcmp = (prog[(prog["labels"] == "authors") & (prog["abundance"] >= 0.05)]
           .pivot_table(index=["sample", "program"], columns="null", values=["null_mean", "coherence"]))
nullcmp.columns = [f"{a}_{b}" for a, b in nullcmp.columns]
nullcmp = nullcmp.reset_index()
nullsum = pd.DataFrame([{
    "n_sample_program_pairs": len(nullcmp),
    "median_null_mean_tissue": nullcmp["null_mean_tissue"].median(),
    "median_null_mean_array": nullcmp["null_mean_array"].median(),
    "median_coherence_tissue": nullcmp["coherence_tissue"].median(),
    "median_coherence_array": nullcmp["coherence_array"].median(),
    "spearman_coherence_tissue_vs_array": nullcmp[["coherence_tissue", "coherence_array"]].corr("spearman").iloc[0, 1],
}])

# per-MP mean coherence across sections (Fig. 4C)
mpmean = (prog[(prog["null"] == "tissue") & (prog["abundance"] >= 0.05)]
          .groupby(["labels", "program"])["coherence"].agg(["mean", "std", "count"]).reset_index()
          .rename(columns={"count": "n_sections"}))

# ---- check the exact window null against explicit permutations (one spot per sample) ------------
mc_rows = []
for d in gbm_dirs[:4]:
    g = spots[A & (spots["sample"] == d)]
    for r in RADII:
        t = window_null_mc(g["label"].values, g["array_row"].values, g["array_col"].values,
                           spot=len(g) // 2, r=r, n_perm=1000, seed=2)
        t = t[t["n"] >= 10]
        mc_rows.append({"sample": d, "radius": r, "n_programs": len(t),
                        "max_abs_diff_exact_vs_1000perm": float(np.abs(t["mc"] - t["exact"]).max())})
mccheck = pd.DataFrame(mc_rows)

# ---- write ------------------------------------------------------------------------------------
prog.to_csv(RES / "section1_program_coherence.csv", index=False, float_format="%.5g")
samp.to_csv(RES / "section1_sample_coherence.csv", index=False, float_format="%.5g")
zsum.to_csv(RES / "section1_zone_summary.csv", index=False, float_format="%.4g")
zconf.to_csv(RES / "section1_zone_confusion_vs_authors.csv")
thresholds.to_csv(RES / "section1_zone_thresholds.csv", index=False, float_format="%.5g")
lagree.to_csv(RES / "section1_label_agreement.csv", float_format="%.4g")
lconf.to_csv(RES / "section1_label_confusion.csv")
anova.to_csv(RES / "section1_anova.csv", index=False, float_format="%.4g")
mpmean.to_csv(RES / "section1_mp_mean_coherence.csv", index=False, float_format="%.4g")
wval.to_csv(RES / "section1_window_validation.csv", index=False, float_format="%.5g")
mccheck.to_csv(RES / "section1_window_null_check.csv", index=False, float_format="%.4g")
nullsum.to_csv(RES / "section1_null_comparison.csv", index=False, float_format="%.4g")
spots.to_csv(RES / "section1_spots.csv.gz", index=False, compression={"method": "gzip", "mtime": 0}, float_format="%.5g")

with pd.option_context("display.width", 200, "display.max_columns", 30, "display.precision", 3):
    print("\nWindow scores vs authors':\n", wval.groupby("radius")[["pearson_r", "median_abs_diff"]].agg(["min", "median"]))
    print("\nExact vs permutation window null (max abs diff):", mccheck["max_abs_diff_exact_vs_1000perm"].max())
    print("\nThresholds:\n", thresholds)
    print("\nZone summary (% of spots):\n", zsum)
    print("\nZone confusion (rows ours, cols authors'):\n", zconf)
    print("\nSample coherence:\n", samp[["sample", "labels", "n_spots", "mean_coherence_all", "mean_coherence_fig4b_set",
                                        "obs_same_nb", "null_same_nb_mean", "z", "p_perm", "zone_own_pct_structured"]])
    print("\nLabel agreement:\n", lagree.round(1).T)
    print("\nANOVA:\n", anova)
    print("\nNull comparison:\n", nullsum.T)
    print("\nMP mean coherence (authors' labels):\n", mpmean[mpmean["labels"] == "authors"].sort_values("mean", ascending=False))
print(f"\nTotal {time.time() - t0:.0f}s")
