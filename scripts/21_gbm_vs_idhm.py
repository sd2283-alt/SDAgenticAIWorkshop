"""Section 2B: is IDH-mutant glioma less spatially organized than GBM?

Identical coherence pipeline (scripts/coherence.py) on both groups, using the independent MP labels
(results/mp_scores.csv.gz; the authors released no IDH-mutant spot labels). IDH-mutant spots are
scored on the 14 GBM metaprograms; the paper instead used IDH-mutant MPs merged with five GBM MPs,
which are not in Inputs.zip. Zones use the GBM 40% thresholds (independent labels, Section 1) so
both groups are on the same scale.

Per section: mean coherence of MPs with >= 5% abundance (all, and the Fig. 4B set without MES-Hyp,
Prolif-Metab, Neuron), z vs. 100 label shuffles, % structured / disorganized, % hypoxic foci
(MES-Hyp score >= the GBM 95th percentile), label confidence (median homogeneity).
Tests: Mann-Whitney U (two-sided), GBM n = 13 vs IDH-mutant n = 6 sections; effect = difference in
medians and rank-biserial r. Hypoxia link across all 19 sections: Spearman, and within GBM,
sections with vs. without foci (Mann-Whitney). n is small; all p values are descriptive.

Outputs: results/section2B_*.csv, results/section2_spots_idhm.csv.gz
Run: python scripts/21_gbm_vs_idhm.py   (after 10 and 20)
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from coherence import assign_zones, program_coherence, window_coherence  # noqa: E402
from visium_io import ROOT, VISIUM, read_positions  # noqa: E402

warnings.filterwarnings("ignore")
RES = ROOT / "results"
N_PERM, RADII = 100, (5, 8, 11)
FIG4B_SET = ["AC", "NPC", "OPC", "MES", "Chromatin.Reg", "MES.Ast", "Inflammatory.Mac", "Mac",
             "Vasc", "Oligo", "Reactive.Ast"]

mp = pd.read_csv(RES / "mp_scores.csv.gz")
hyp = pd.read_csv(RES / "hypoxia_scores.csv.gz")
th = pd.read_csv(RES / "section1_zone_thresholds.csv")
th = th[(th["labels"] == "independent") & (th["source"] == "own_13_sections")][[f"r{r}" for r in RADII]].to_numpy()[0]
foci_thr = pd.read_csv(RES / "section2A_thresholds.csv").query("score == 'mes_hyp' and quantile == 0.95")["threshold"].iloc[0]
s1 = pd.read_csv(RES / "section1_sample_coherence.csv").query("labels == 'independent'")

rows, spot_rows = [], []
for d in sorted(p.name for p in VISIUM.iterdir() if p.name.startswith("IDHm_")):
    L = mp[mp["sample"] == d].set_index("barcode")
    p = read_positions(VISIUM / d / "outs").loc[L.index]
    df, perm, obs_sc, codes, progs = program_coherence(L["label"].values, p.array_row, p.array_col,
                                                       n_perm=N_PERM, null="tissue", seed=1)
    nper = df["n_spots"].to_numpy()
    null_all = (perm * nper[:, None]).sum(0) / nper.sum()
    keep = df["abundance"] >= 0.05
    W, D = window_coherence(L["label"].values, p.array_row, p.array_col, radii=RADII)
    z, _, _ = assign_zones(W, th, D)
    rows.append({"sample": d, "labels": "independent", "n_spots": len(L), "n_programs_5pct": int(keep.sum()),
                 "mean_coherence_all": df.loc[keep, "coherence"].mean(),
                 "mean_coherence_fig4b_set": df.loc[keep & df["program"].isin(FIG4B_SET), "coherence"].mean(),
                 "obs_same_nb": obs_sc.mean(), "null_same_nb_mean": null_all.mean(),
                 "null_same_nb_sd": null_all.std(ddof=1),
                 "z": (obs_sc.mean() - null_all.mean()) / null_all.std(ddof=1),
                 "p_perm": ((null_all >= obs_sc.mean()).sum() + 1) / (N_PERM + 1),
                 "zone_own_pct_structured": (z == "structured").mean() * 100,
                 "zone_own_pct_intermediate": (z == "intermediate").mean() * 100,
                 "zone_own_pct_disorganized": (z == "disorganized").mean() * 100})
    spot_rows.append(pd.DataFrame({"sample": d, "barcode": L.index, "label": L["label"].values,
                                   "array_row": p.array_row.values, "array_col": p.array_col.values,
                                   **{c: W[c].values for c in W}, "zone_own": z}))
    df.insert(0, "sample", d)
    rows[-1]["_prog"] = df
idhm = pd.DataFrame([{k: v for k, v in r.items() if k != "_prog"} for r in rows])
idhm_prog = pd.concat([r["_prog"] for r in rows], ignore_index=True)

cols = ["sample", "n_spots", "n_programs_5pct", "mean_coherence_all", "mean_coherence_fig4b_set",
        "obs_same_nb", "null_same_nb_mean", "z", "p_perm", "zone_own_pct_structured",
        "zone_own_pct_intermediate", "zone_own_pct_disorganized"]
sec = pd.concat([s1[cols], idhm[cols]], ignore_index=True)
sec["group"] = sec["sample"].str.split("_").str[0]
h = hyp.assign(focus=hyp["mes_hyp"] >= foci_thr).groupby("sample").agg(
    pct_foci=("focus", lambda x: x.mean() * 100), median_mes_hyp=("mes_hyp", "median"))
conf = mp.groupby("sample")["homogeneity"].median().rename("median_homogeneity")
mesfrac = mp.groupby("sample")["label"].apply(lambda x: (x == "MES.Hyp").mean() * 100).rename("pct_MESHyp_spots")
sec = sec.join(h, on="sample").join(conf, on="sample").join(mesfrac, on="sample")


def mwu(metric):
    a = sec.loc[sec["group"] == "GBM", metric].dropna(); b = sec.loc[sec["group"] == "IDHm", metric].dropna()
    res = mannwhitneyu(a, b, alternative="two-sided")
    return {"metric": metric, "n_GBM": len(a), "n_IDHm": len(b), "median_GBM": a.median(), "median_IDHm": b.median(),
            "diff_medians": a.median() - b.median(), "U": res.statistic,
            "rank_biserial_r": 2 * res.statistic / (len(a) * len(b)) - 1, "p": res.pvalue}


METRICS = ["mean_coherence_all", "mean_coherence_fig4b_set", "zone_own_pct_structured",
           "zone_own_pct_disorganized", "z", "pct_foci", "pct_MESHyp_spots", "median_homogeneity"]
tests = pd.DataFrame([mwu(m) for m in METRICS])

# hypoxia link at the section level
link = []
for metric in ["zone_own_pct_structured", "mean_coherence_fig4b_set"]:
    for grp, d in [("all 19 sections", sec), ("GBM only", sec[sec["group"] == "GBM"])]:
        rho, p = spearmanr(d["pct_foci"], d[metric])
        link.append({"metric": metric, "sections": grp, "n": len(d), "test": "Spearman vs % foci", "stat": rho, "p": p})
    g = sec[sec["group"] == "GBM"]
    a = g.loc[g["pct_foci"] > 0, metric]; b = g.loc[g["pct_foci"] == 0, metric]
    res = mannwhitneyu(a, b, alternative="two-sided")
    link.append({"metric": metric, "sections": "GBM with vs without foci", "n": f"{len(a)} vs {len(b)}",
                 "test": "Mann-Whitney", "stat": res.statistic, "p": res.pvalue,
                 "median_with": a.median(), "median_without": b.median()})
# confound check: label confidence (homogeneity) vs. organization. If noisier labels alone
# lowered coherence, homogeneity would track % structured within each group too.
for metric in ["zone_own_pct_structured", "mean_coherence_fig4b_set"]:
    for grp, d in [("all 19 sections", sec), ("GBM only", sec[sec["group"] == "GBM"]),
                   ("IDHm only", sec[sec["group"] == "IDHm"])]:
        rho, p = spearmanr(d["median_homogeneity"], d[metric])
        link.append({"metric": metric, "sections": grp, "n": len(d),
                     "test": "Spearman vs median homogeneity (confound check)", "stat": rho, "p": p})
link = pd.DataFrame(link)

sec.to_csv(RES / "section2B_sections.csv", index=False, float_format="%.5g")
tests.to_csv(RES / "section2B_tests.csv", index=False, float_format="%.4g")
link.to_csv(RES / "section2B_hypoxia_link.csv", index=False, float_format="%.4g")
idhm_prog.to_csv(RES / "section2B_idhm_program_coherence.csv", index=False, float_format="%.5g")
pd.concat(spot_rows).to_csv(RES / "section2_spots_idhm.csv.gz", index=False, compression={"method": "gzip", "mtime": 0}, float_format="%.5g")

with pd.option_context("display.width", 220, "display.max_columns", 30, "display.precision", 3):
    print(sec[["sample", "group", "n_spots", "mean_coherence_all", "mean_coherence_fig4b_set", "z",
               "zone_own_pct_structured", "pct_foci", "pct_MESHyp_spots", "median_homogeneity"]])
    print("\nGBM vs IDHm:\n", tests)
    print("\nHypoxia link:\n", link)
