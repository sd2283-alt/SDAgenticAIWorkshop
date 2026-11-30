"""Convert the authors' R objects (Inputs.zip, extracted by 02_get_authors_inputs.sh) to CSV.

Reads .rds with the pure-Python `rdata` package (no R needed). Writes to data/authors_inputs/csv/:
  spot_labels.csv     sample, barcode, mp            (MP/mp_assign_124, 26 GBM samples)
  window_scores.csv   sample, barcode, r5, r8, r11   (Spatial_coh_zones/sc_windows, authors' values)
  zones.csv           sample, barcode, zone, mal_lev (final_zones.rds + CNA/mal_lev.rds)
  metaprograms.csv    mp, gene, rank                 (clean_spatial_gbm_metaprograms_124.rds)
Run: python scripts/04_convert_authors_inputs.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import rdata

ROOT = Path(__file__).resolve().parents[1]
IN = ROOT / "data" / "authors_inputs" / "Inputs"
OUT = ROOT / "data" / "authors_inputs" / "csv"
OUT.mkdir(parents=True, exist_ok=True)

samples = (IN / "general" / "GBM_samples.txt").read_text().split()

# spot labels
labs = []
for s in samples:
    d = rdata.read_rds(IN / "MP" / "mp_assign_124" / f"{s}.rds").dropna()
    labs.append(pd.DataFrame({"sample": s, "barcode": d.iloc[:, 0].astype(str).values,
                              "mp": d.iloc[:, 1].astype(str).values}))
labs = pd.concat(labs, ignore_index=True)
labs.to_csv(OUT / "spot_labels.csv", index=False)

# window scores: unnamed list in GBM_samples.txt order, each a named numeric vector
win = None
for r in (5, 8, 11):
    lst = rdata.read_rds(IN / "Spatial_coh_zones" / "sc_windows" / f"spatial_win{r}v3.rds")
    assert len(lst) == len(samples)
    d = pd.concat([pd.DataFrame({"sample": s, "barcode": x.dim_0.values.astype(str),
                                 f"r{r}": x.values}) for s, x in zip(samples, lst)])
    win = d if win is None else win.merge(d, on=["sample", "barcode"], how="outer")
win.to_csv(OUT / "window_scores.csv", index=False)

# final zones + malignancy level: named lists; element names (barcodes) are dropped by rdata
# for plain character vectors, so take barcodes from mal_lev (a named numeric vector of equal
# length) after checking that its order equals the spot-label order.
fz = rdata.read_rds(IN / "Spatial_coh_zones" / "final_zones.rds")
ml = rdata.read_rds(IN / "CNA" / "mal_lev.rds")
zs = []
for s in samples:
    bc = ml[s].dim_0.values.astype(str)
    lab_bc = labs.loc[labs["sample"] == s, "barcode"].values
    assert len(fz[s]) == len(bc) and np.array_equal(bc, lab_bc), s
    zs.append(pd.DataFrame({"sample": s, "barcode": bc, "zone": np.asarray(fz[s]).astype(str),
                            "mal_lev": ml[s].values}))
zs = pd.concat(zs, ignore_index=True)
zs.to_csv(OUT / "zones.csv", index=False)

# metaprogram gene lists (ranked)
mp = rdata.read_rds(IN / "MP" / "clean_spatial_gbm_metaprograms_124.rds")
mp = pd.concat([pd.DataFrame({"mp": str(k), "gene": np.asarray(v).astype(str),
                              "rank": np.arange(1, len(v) + 1)}) for k, v in mp.items()])
mp.to_csv(OUT / "metaprograms.csv", index=False)

print(f"spot_labels: {len(labs):,} spots, {labs['sample'].nunique()} samples, "
      f"{labs['mp'].nunique()} MPs: {sorted(labs['mp'].unique())}")
print(f"window_scores: {len(win):,} rows; zones: {len(zs):,} rows")
print("zone % over all 26 samples:", (zs["zone"].value_counts(normalize=True) * 100).round(1).to_dict())
print(f"metaprograms: {mp['mp'].nunique()} MPs: {sorted(mp['mp'].unique())}")
