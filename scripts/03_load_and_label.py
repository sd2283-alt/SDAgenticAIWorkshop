"""Load every tissue section, convert the authors' R files to CSV, and label each spot myself.

My label for a spot is the authors' gene program (metaprogram) that scores highest in it.
"""
import numpy as np
import pandas as pd
import rdata

from common import AUTHORS, SECTIONS, SEED, load_section, save, score_gene_sets

INPUTS = AUTHORS / "Inputs"
CSV = AUTHORS / "csv"
CSV.mkdir(exist_ok=True)

# ---- 1. Convert the authors' files (26 GBM sections) ----
names = (INPUTS / "general" / "GBM_samples.txt").read_text().split()
zones = rdata.read_rds(INPUTS / "Spatial_coh_zones" / "final_zones.rds")
malignancy = rdata.read_rds(INPUTS / "CNA" / "mal_lev.rds")

label_tables, zone_tables = [], []
for name in names:
    labels = rdata.read_rds(INPUTS / "MP" / "mp_assign_124" / f"{name}.rds").dropna()
    labels = pd.DataFrame({"sample": name, "barcode": labels.iloc[:, 0].astype(str).values,
                           "mp": labels.iloc[:, 1].astype(str).values})
    # The zones have no barcodes, so check that they follow the same order as the labels
    barcodes = malignancy[name].dim_0.values.astype(str)
    assert list(barcodes) == list(labels["barcode"]) and len(zones[name]) == len(barcodes)
    label_tables.append(labels)
    zone_tables.append(pd.DataFrame({"sample": name, "barcode": barcodes, "zone": np.asarray(zones[name]).astype(str),
                                     "mal_lev": malignancy[name].values}))
pd.concat(label_tables).to_csv(CSV / "spot_labels.csv", index=False)
pd.concat(zone_tables).to_csv(CSV / "zones.csv", index=False)

windows = []
for radius in (5, 8, 11):
    scores = rdata.read_rds(INPUTS / "Spatial_coh_zones" / "sc_windows" / f"spatial_win{radius}v3.rds")
    windows.append(pd.concat([
        pd.DataFrame({"sample": name, "barcode": s.dim_0.values.astype(str), f"r{radius}": s.values})
        for name, s in zip(names, scores)]).set_index(["sample", "barcode"]))
pd.concat(windows, axis=1).reset_index().to_csv(CSV / "window_scores.csv", index=False)

programs = rdata.read_rds(INPUTS / "MP" / "clean_spatial_gbm_metaprograms_124.rds")
programs = {str(name).replace("chromatin.reg", "Chromatin.Reg"): list(np.asarray(genes).astype(str))
            for name, genes in programs.items()}
programs = dict(sorted(programs.items()))

# ---- 2. Load and label all 19 sections ----
rng = np.random.default_rng(SEED)
summary, all_scores = [], []
for section in SECTIONS:
    data = load_section(section)
    summary.append({
        "sample": section, "group": section.split("_")[0], "spots": data.n_obs, "genes": data.n_vars,
        "median_umi": np.median(np.asarray(data.X.sum(axis=1))),
        "median_genes": np.median(np.asarray((data.X > 0).sum(axis=1))),
        "all_in_tissue": (data.obs["in_tissue"] == 1).all(),
        "has_coords": data.obs["array_row"].notna().all(), "loaded": True, "error": ""})

    scores = score_gene_sets(data, programs, rng)
    ranked = np.sort(scores.to_numpy(), axis=1)
    scores["label"] = scores.idxmax(axis=1)
    scores["homogeneity"] = ranked[:, -1] - ranked[:, -2]   # how clearly the top program wins
    scores.insert(0, "sample", section)
    all_scores.append(scores.reset_index())
    print(f"{section}: {len(scores)} of {data.n_obs} spots pass quality control")

save(pd.DataFrame(summary), "sample_summary.csv", None)
save(pd.concat(all_scores), "mp_scores.csv.gz", "%.4f")
