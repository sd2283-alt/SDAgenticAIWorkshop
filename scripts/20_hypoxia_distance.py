"""Section 2A: is hypoxia a long-range organizer? Coherence and composition vs. distance to hypoxic foci.

Question: do spots closer to hypoxic foci sit in more organized neighbourhoods (beyond the
hypoxic MES-Hyp state itself), and does state composition change with distance?

Hypoxia score per spot (scalop-style scoring, scripts/mpscore.py):
  primary      MES-Hyp metaprogram (authors' 49-gene list; results/mp_scores.csv.gz)
  sensitivity  core hypoxia genes: the task brief's list (VEGFA, ADM, NDRG1, BNIP3, CA9, PGK1, ERO1A)
               plus four canonical HIF-1 targets (SLC2A1, P4HA1, ANKRD37, LDHA)
Hypoxic foci: spots at or above the 95th (sensitivity: 90th) percentile of the score pooled over
all GBM spots - one threshold for every section, so sections without hypoxia have few or no foci.
Sections with < 10 focus spots are excluded from the distance analysis.
Distance: Euclidean, um, from array coordinates (centre-to-centre spacing 100 um).
Outcomes (focus spots themselves excluded):
  coherence  window coherence at r = 5 (authors' rule), averaged over all MPs EXCEPT MES-Hyp
  structured fraction of spots in structured zones (Section 1 zones)
  composition fraction of each MP
Statistics: the section is the unit. (1) Linear mixed model on section x distance-bin means,
outcome ~ distance_mm + (1 | section) (statsmodels MixedLM, REML), bins up to 2.5 mm;
(2) per-section near (<= 600 um) minus far (> 1,500 um) difference, Wilcoxon signed-rank across
sections. Composition p values are BH-adjusted across the 14 MPs.
Labels: authors' MP labels (primary); independent labels (sensitivity).

Outputs: results/hypoxia_scores.csv.gz, results/section2A_*.csv
Run: python scripts/20_hypoxia_distance.py
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from coherence import window_coherence  # noqa: E402
from mpscore import prepare, score_sets  # noqa: E402
from visium_io import ROOT, VISIUM, load_sample, read_positions  # noqa: E402

warnings.filterwarnings("ignore")
RES = ROOT / "results"
CSV = ROOT / "data" / "authors_inputs" / "csv"
CORE_HYPOXIA = ["VEGFA", "ADM", "NDRG1", "BNIP3", "CA9", "PGK1", "ERO1A",
                "SLC2A1", "P4HA1", "ANKRD37", "LDHA"]
BINS = [0, 300, 600, 1000, 1500, 2500, np.inf]
BIN_LAB = ["<=300", "300-600", "600-1000", "1000-1500", "1500-2500", ">2500"]
NEAR, FAR = 600, 1500
MIN_FOCI = 10
SEED = 7


def authors_name(d):
    return d.removeprefix("GBM_").replace("_", "").replace("zh", "ZH")


# ---- 1. hypoxia scores for all 19 samples ------------------------------------------------------
mp = pd.read_csv(RES / "mp_scores.csv.gz")
rng = np.random.default_rng(SEED)
core = []
for sdir in sorted(p for p in VISIUM.iterdir() if p.is_dir()):
    Er, genes, bins, kept = prepare(load_sample(sdir.name))
    S, used = score_sets(Er, genes, bins, {"hypoxia_core": CORE_HYPOXIA}, rng)
    core.append(pd.DataFrame({"sample": sdir.name, "barcode": kept, "hypoxia_core": S["hypoxia_core"].values}))
    print(f"{sdir.name}: core hypoxia genes used {used['hypoxia_core']}/{len(CORE_HYPOXIA)}")
hyp = mp[["sample", "barcode", "MES.Hyp", "label"]].rename(columns={"MES.Hyp": "mes_hyp", "label": "label_indep"})
hyp = hyp.merge(pd.concat(core), on=["sample", "barcode"])
pos_all = []
for d in hyp["sample"].unique():
    p = read_positions(VISIUM / d / "outs").reset_index()[["barcode", "array_row", "array_col"]]
    pos_all.append(p.assign(sample=d))
hyp = hyp.merge(pd.concat(pos_all), on=["sample", "barcode"])
hyp["x_um"] = hyp["array_col"] * 50.0
hyp["y_um"] = hyp["array_row"] * 50.0 * np.sqrt(3)
hyp["group"] = hyp["sample"].str.split("_").str[0]
hyp.to_csv(RES / "hypoxia_scores.csv.gz", index=False, compression={"method": "gzip", "mtime": 0}, float_format="%.4f")

gbm = hyp[hyp["group"] == "GBM"].copy()
thr = {(s, q): gbm[s].quantile(q) for s in ["mes_hyp", "hypoxia_core"] for q in [0.95, 0.90]}

# ---- 2. spot table with labels, zones, malignancy -------------------------------------------------
s1 = pd.read_csv(RES / "section1_spots.csv.gz")
labs = pd.read_csv(CSV / "spot_labels.csv")

CONFIGS = [  # name, score, quantile, label set, malignant-only
    ("primary: MES-Hyp top 5%, authors' labels", "mes_hyp", 0.95, "authors", False),
    ("MES-Hyp top 10%", "mes_hyp", 0.90, "authors", False),
    ("core hypoxia genes top 5%", "hypoxia_core", 0.95, "authors", False),
    ("independent labels", "mes_hyp", 0.95, "independent", False),
    ("malignant spots only (mal_lev >= 0.5)", "mes_hyp", 0.95, "authors", True),
]

rows_bins, rows_comp, rows_foci = [], [], []
win_cache = {}
for cname, score, q, lset, mal_only in CONFIGS:
    th = thr[(score, q)]
    for d in sorted(gbm["sample"].unique()):
        g = gbm[gbm["sample"] == d].set_index("barcode")
        foci = g[score] >= th
        rows_foci.append({"config": cname, "sample": d, "n_spots": len(g), "n_foci": int(foci.sum()),
                          "pct_foci": foci.mean() * 100, "threshold": th})
        if foci.sum() < MIN_FOCI:
            continue
        tree = cKDTree(g.loc[foci, ["x_um", "y_um"]].to_numpy())
        dist, _ = tree.query(g[["x_um", "y_um"]].to_numpy())
        g = g.assign(dist_um=dist, focus=foci.values)
        # labels + window coherence without MES-Hyp in the average
        sp1 = s1[(s1["sample"] == d) & (s1["labels"] == lset)].set_index("barcode")
        if (d, lset) not in win_cache:
            W, _ = window_coherence(sp1["label"].values, sp1["array_row"].values, sp1["array_col"].values,
                                    radii=(5,), exclude=("MES.Hyp",))
            win_cache[(d, lset)] = pd.Series(W["r5"].values, index=sp1.index)
        t = sp1[["label", "zone_own"]].join(win_cache[(d, lset)].rename("coh_noHyp"))
        if lset == "authors":
            t = t.join(sp1[["mal_lev"]])
        t = t.join(g[["dist_um", "focus"]], how="inner")
        t = t[~t["focus"]]
        if mal_only:
            t = t[t["mal_lev"] >= 0.5]
        t["bin"] = pd.cut(t["dist_um"], BINS, labels=BIN_LAB, right=True)
        t["structured"] = (t["zone_own"] == "structured").astype(float)
        for b, tb in t.groupby("bin", observed=True):
            rows_bins.append({"config": cname, "sample": d, "bin": b, "n_spots": len(tb),
                              "mean_dist_um": tb["dist_um"].mean(),
                              "coh_noHyp": tb["coh_noHyp"].mean(), "pct_structured": tb["structured"].mean() * 100})
            comp = tb["label"].value_counts(normalize=True)
            for m in sorted(labs["mp"].unique()):
                rows_comp.append({"config": cname, "sample": d, "bin": b, "mp": m, "frac": comp.get(m, 0.0)})

bins_df = pd.DataFrame(rows_bins)
comp_df = pd.DataFrame(rows_comp)
foci_df = pd.DataFrame(rows_foci)


# ---- 3. statistics (section = unit) ----------------------------------------------------------
def effect(df, outcome, cname):
    d = df[(df["config"] == cname) & (df["mean_dist_um"] <= 2500) & df[outcome].notna()].copy()
    d["dist_mm"] = d["mean_dist_um"] / 1000
    out = {"config": cname, "outcome": outcome, "n_sections": d["sample"].nunique(), "n_section_bins": len(d)}
    try:
        fit = smf.mixedlm(f"{outcome} ~ dist_mm", d, groups=d["sample"]).fit(reml=True)
        ci = fit.conf_int().loc["dist_mm"]
        out.update(slope_per_mm=fit.params["dist_mm"], slope_ci_low=ci[0], slope_ci_high=ci[1],
                   slope_p=fit.pvalues["dist_mm"], intercept=fit.params["Intercept"])
    except Exception as e:  # report, don't hide
        out.update(model_error=str(e))
    full = df[df["config"] == cname]
    near = full[full["mean_dist_um"] <= NEAR].groupby("sample").apply(
        lambda x: np.average(x[outcome], weights=x["n_spots"]))
    far = full[full["mean_dist_um"] > FAR].groupby("sample").apply(
        lambda x: np.average(x[outcome], weights=x["n_spots"]))
    both = near.index.intersection(far.index)
    diff = near[both] - far[both]
    out.update(n_sections_near_far=len(both), near_mean=near[both].mean(), far_mean=far[both].mean(),
               near_minus_far_median=diff.median(), n_sections_near_higher=int((diff > 0).sum()),
               wilcoxon_p=wilcoxon(diff).pvalue if len(both) >= 5 else np.nan)
    return out


eff = pd.DataFrame([effect(bins_df, o, c[0]) for c in CONFIGS for o in ["coh_noHyp", "pct_structured"]])

crow = []
for cname, *_ in CONFIGS:
    cd = comp_df[comp_df["config"] == cname].merge(
        bins_df[["config", "sample", "bin", "mean_dist_um", "n_spots"]], on=["config", "sample", "bin"])
    for m, x in cd.groupby("mp"):
        near = x[x["mean_dist_um"] <= NEAR].groupby("sample").apply(lambda y: np.average(y["frac"], weights=y["n_spots"]))
        far = x[x["mean_dist_um"] > FAR].groupby("sample").apply(lambda y: np.average(y["frac"], weights=y["n_spots"]))
        both = near.index.intersection(far.index)
        diff = (near[both] - far[both]) * 100
        crow.append({"config": cname, "mp": m, "n_sections": len(both), "near_pct": near[both].mean() * 100,
                     "far_pct": far[both].mean() * 100, "near_minus_far_median_pctpt": diff.median(),
                     "wilcoxon_p": wilcoxon(diff).pvalue if len(both) >= 5 and (diff != 0).any() else np.nan})
comp_eff = pd.DataFrame(crow)
comp_eff["p_bh"] = np.nan
for cname in comp_eff["config"].unique():
    m = (comp_eff["config"] == cname) & comp_eff["wilcoxon_p"].notna()
    comp_eff.loc[m, "p_bh"] = multipletests(comp_eff.loc[m, "wilcoxon_p"], method="fdr_bh")[1]

# pooled curve (mean +- SE across sections per bin)
curve = (bins_df.groupby(["config", "bin"], observed=True)
         .agg(n_sections=("sample", "nunique"), mean_dist_um=("mean_dist_um", "mean"),
              coh_noHyp_mean=("coh_noHyp", "mean"), coh_noHyp_se=("coh_noHyp", lambda x: x.std(ddof=1) / np.sqrt(len(x))),
              pct_structured_mean=("pct_structured", "mean"),
              pct_structured_se=("pct_structured", lambda x: x.std(ddof=1) / np.sqrt(len(x))))
         .reset_index())

pd.DataFrame([{"score": s, "quantile": q, "threshold": v} for (s, q), v in thr.items()]).to_csv(
    RES / "section2A_thresholds.csv", index=False, float_format="%.4f")
foci_df.to_csv(RES / "section2A_foci.csv", index=False, float_format="%.4g")
bins_df.to_csv(RES / "section2A_section_bins.csv", index=False, float_format="%.5g")
curve.to_csv(RES / "section2A_curve.csv", index=False, float_format="%.5g")
eff.to_csv(RES / "section2A_effects.csv", index=False, float_format="%.4g")
comp_eff.to_csv(RES / "section2A_composition.csv", index=False, float_format="%.4g")

with pd.option_context("display.width", 220, "display.max_columns", 30, "display.precision", 3):
    print("\nFoci per section (primary):\n", foci_df[foci_df["config"] == CONFIGS[0][0]][["sample", "n_foci", "pct_foci"]])
    print("\nEffects:\n", eff.drop(columns=["intercept"], errors="ignore"))
    print("\nCurve (primary):\n", curve[curve["config"] == CONFIGS[0][0]])
    print("\nComposition (primary):\n", comp_eff[comp_eff["config"] == CONFIGS[0][0]].sort_values("wilcoxon_p"))
