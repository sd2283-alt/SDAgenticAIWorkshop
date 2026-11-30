"""Shared Visium loader for this project (used by every numbered script).

Why not squidpy.read.visium / scanpy.read_visium directly: the Zenodo 12624860 archives ship no
tissue_hires_image.png, which those readers require, and with load_images=False squidpy also
skips the positions file, leaving no coordinates. So: counts via scanpy, positions joined here.
"""
import json
from pathlib import Path

import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
VISIUM = ROOT / "data" / "visium"


def read_positions(outs: Path) -> pd.DataFrame:
    """Space Ranger v1 (tissue_positions_list.csv, no header) or v2 (tissue_positions.csv)."""
    sp = Path(outs) / "spatial"
    f = sp / "tissue_positions_list.csv"
    if not f.exists():
        f = sp / "tissue_positions.csv"
    first = f.open().readline()
    pos = pd.read_csv(f, header=0 if first.startswith("barcode") else None)
    pos.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
    return pos.set_index("barcode")


def load_sample(sample: str, visium_dir: Path = VISIUM):
    """AnnData with obs[in_tissue, array_row, array_col] and obsm['spatial'] = (x, y) full-res px."""
    outs = Path(visium_dir) / sample / "outs"
    ad = sc.read_10x_h5(outs / "filtered_feature_bc_matrix.h5")
    ad.var_names_make_unique()
    pos = read_positions(outs)
    missing = ad.obs_names.difference(pos.index)
    if len(missing):
        raise ValueError(f"{sample}: {len(missing)} barcodes have no position")
    pos = pos.loc[ad.obs_names]
    ad.obs[["in_tissue", "array_row", "array_col"]] = pos[["in_tissue", "array_row", "array_col"]]
    ad.obsm["spatial"] = pos[["pxl_col", "pxl_row"]].to_numpy()  # squidpy convention (x, y)
    sf = json.loads((outs / "spatial" / "scalefactors_json.json").read_text())
    ad.uns["spatial"] = {sample: {"scalefactors": sf, "images": {}}}
    ad.obs["sample"] = sample
    return ad
