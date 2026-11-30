"""Optional robustness check: how % structured depends on window radii and the quantile cut-off.

Window coherence (authors' rule) at r = 3, 5, 8, 11, 15; zones re-derived for each radius set
{3,5,8}, {5,8,11} (paper), {8,11,15} and quantile 0.3, 0.4 (paper), 0.5, with r = 4 smoothing.
Thresholds pooled over the 13 GBM sections of the same label set (IDH-mutant sections use the GBM
independent-label thresholds). Reports pooled GBM % structured (authors' labels), the per-section
Spearman correlation with the paper setting, and the GBM vs IDH-mutant difference (independent labels,
Mann-Whitney, 13 vs 6 sections).

Output: results/section2_robustness.csv
Run: python scripts/22_robustness.py
"""
import sys
import warnings
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from coherence import assign_zones, window_coherence  # noqa: E402
from visium_io import ROOT

warnings.filterwarnings("ignore")
RES = ROOT / "results"
ALL_R = (3, 5, 8, 11, 15)
RSETS = [(3, 5, 8), (5, 8, 11), (8, 11, 15)]
QS = [0.3, 0.4, 0.5]

s1 = pd.read_csv(RES / "section1_spots.csv.gz")
idhm = pd.read_csv(RES / "section2_spots_idhm.csv.gz")
tables = []
for (d, lset), g in s1.groupby(["sample", "labels"]):
    tables.append((d, lset, g))
for d, g in idhm.groupby("sample"):
    tables.append((d, "independent", g))

wins = {}
for d, lset, g in tables:
    W, D = window_coherence(g["label"].values, g["array_row"].values, g["array_col"].values, radii=ALL_R)
    wins[(d, lset)] = (W, D)
    print(d, lset, "windows done")

rows = []
for rs, q in product(RSETS, QS):
    cols = [f"r{r}" for r in rs]
    pct = {}
    for lset in ["authors", "independent"]:
        gbm_scores = pd.concat([wins[k][0][cols] for k in wins if k[1] == lset and k[0].startswith("GBM_")])
        th = gbm_scores.quantile(q).to_numpy()
        for k, (W, D) in wins.items():
            if k[1] != lset:
                continue
            z, _, _ = assign_zones(W[cols], th, D)
            pct[k] = ((z == "structured").mean() * 100, len(z), (z == "structured").sum())
    ga = {k: v for k, v in pct.items() if k[1] == "authors"}
    gi = {k[0]: v[0] for k, v in pct.items() if k[1] == "independent" and k[0].startswith("GBM_")}
    ii = {k[0]: v[0] for k, v in pct.items() if k[1] == "independent" and k[0].startswith("IDHm_")}
    mw = mannwhitneyu(list(gi.values()), list(ii.values()), alternative="two-sided")
    rows.append({"radii": "/".join(map(str, rs)), "quantile": q,
                 "paper_setting": rs == (5, 8, 11) and q == 0.4,
                 "gbm_pooled_pct_structured_authors_labels": sum(v[2] for v in ga.values()) / sum(v[1] for v in ga.values()) * 100,
                 "_per_section": {k[0]: v[0] for k, v in ga.items()},
                 "gbm_median_pct_structured_indep": np.median(list(gi.values())),
                 "idhm_median_pct_structured_indep": np.median(list(ii.values())),
                 "gbm_vs_idhm_U": mw.statistic, "gbm_vs_idhm_p": mw.pvalue})
ref = next(r["_per_section"] for r in rows if r["paper_setting"])
for r in rows:
    sec = r.pop("_per_section")
    r["spearman_sections_vs_paper_setting"] = spearmanr([sec[k] for k in ref], [ref[k] for k in ref])[0]
out = pd.DataFrame(rows)
out.to_csv(RES / "section2_robustness.csv", index=False, float_format="%.4g")
with pd.option_context("display.width", 200, "display.max_columns", 20, "display.precision", 3):
    print(out)
