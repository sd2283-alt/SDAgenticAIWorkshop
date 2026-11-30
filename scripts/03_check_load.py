"""Check that every downloaded Visium sample loads (scanpy + positions); write a summary table.

Run from the repo root:  python scripts/03_check_load.py
Output: results/sample_summary.csv  (one row per sample)
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from visium_io import ROOT, VISIUM, load_sample  # noqa: E402

warnings.filterwarnings("ignore")  # anndata var_names / FutureWarnings are noise here
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

rows = []
for sdir in sorted(p for p in VISIUM.iterdir() if p.is_dir()):
    row = {"sample": sdir.name, "group": sdir.name.split("_")[0]}
    try:
        ad = load_sample(sdir.name)
        umi = np.asarray(ad.X.sum(axis=1)).ravel()
        genes = np.asarray((ad.X > 0).sum(axis=1)).ravel()
        row.update(
            spots=ad.n_obs,
            genes=ad.n_vars,
            median_umi=float(np.median(umi)),
            median_genes=float(np.median(genes)),
            # every filtered spot should be in tissue and have array + pixel coordinates
            all_in_tissue=bool((ad.obs["in_tissue"] == 1).all()),
            has_coords=bool(np.isfinite(ad.obsm["spatial"]).all() and ad.obs["array_row"].notna().all()),
            loaded=True,
            error="",
        )
    except Exception as e:  # record, don't hide, failures
        row.update(loaded=False, error=f"{type(e).__name__}: {e}")
    rows.append(row)

res = pd.DataFrame(rows)
res.to_csv(RESULTS / "sample_summary.csv", index=False)
with pd.option_context("display.width", 140, "display.max_columns", 20):
    print(res.drop(columns="error") if res["loaded"].all() else res)
for g, d in res[res["loaded"]].groupby("group"):
    print(f"{g}: {len(d)} samples, {int(d['spots'].sum()):,} spots")
print(f"Failed to load: {int((~res['loaded']).sum())}")
