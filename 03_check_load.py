"""Check that every downloaded Visium sample loads; write a summary table.

Run from the repo root:   python scripts/03_check_load.py
Needs:                    pip install scanpy squidpy
Expects the layout made by scripts/01_download_data.sh:
    data/visium/<sample>/outs/filtered_feature_bc_matrix.h5
    data/visium/<sample>/outs/spatial/tissue_positions_list.csv
"""
from pathlib import Path

import pandas as pd
import scanpy as sc

VISIUM = Path("data/visium")
OUT = Path("results")
OUT.mkdir(exist_ok=True)


def load_sample(outs: Path):
    adata = sc.read_10x_h5(outs / "filtered_feature_bc_matrix.h5")
    adata.var_names_make_unique()
    spatial = outs / "spatial"
    pos_file = next(spatial.glob("tissue_positions*.csv"))
    header = 0 if pos_file.name == "tissue_positions.csv" else None
    pos = pd.read_csv(pos_file, header=header, index_col=0)
    pos.columns = ["in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
    pos = pos.loc[adata.obs_names]
    adata.obs[["array_row", "array_col"]] = pos[["array_row", "array_col"]].values
    adata.obsm["spatial"] = pos[["pxl_col", "pxl_row"]].to_numpy()
    return adata


rows = []
for sample_dir in sorted(p for p in VISIUM.iterdir() if p.is_dir()):
    try:
        a = load_sample(sample_dir / "outs")
        rows.append({"sample": sample_dir.name, "spots": a.n_obs, "genes": a.n_vars,
                     "median_umi": float(pd.Series(a.X.sum(axis=1).A1).median())})
    except Exception as e:  # report and keep going
        rows.append({"sample": sample_dir.name, "spots": None, "genes": None,
                     "median_umi": None, "error": str(e)})

df = pd.DataFrame(rows)
print(df.to_string(index=False))
df.to_csv(OUT / "sample_summary.csv", index=False)
print("Total spots:", int(df["spots"].fillna(0).sum()))  # MGH258 should have 2,397
