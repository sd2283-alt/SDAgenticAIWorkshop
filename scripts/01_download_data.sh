#!/usr/bin/env bash
# Download the Greenwald et al. 2024 (Cell) Visium data from Zenodo 12624860,
# verify md5, and unpack each sample into the standard Space Ranger layout
# so Seurat::Load10X_Spatial("data/visium/<sample>/outs") works.
#
# Usage:  bash scripts/01_download_data.sh            # 13 GBM samples (~0.4 GB)
#         INCLUDE_IDHM=1 bash scripts/01_download_data.sh   # + 6 IDH-mutant samples
#
# Never commit data/ to git (it is in .gitignore).
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
RAW="$ROOT/data/raw/zenodo"
OUT="$ROOT/data/visium"
mkdir -p "$RAW" "$OUT"
cd "$RAW"

echo ">> 1. Listing the Zenodo record (no download yet)"
curl -sSL --retry 5 https://zenodo.org/api/records/12624860 -o zenodo_record.json
python3 -I - <<'EOF' > zenodo_files.tsv
import json
for f in json.load(open("zenodo_record.json"))["files"]:
    print(f["key"], f["size"], f["checksum"].removeprefix("md5:"), sep="\t")
EOF

PATTERN='^(GBM_|visium_dataset_description\.csv|readme_CODEX\.txt)'
[[ "${INCLUDE_IDHM:-0}" == "1" ]] && PATTERN='^(GBM_|IDHm_|visium_dataset_description\.csv|readme_CODEX\.txt)'
grep -E "$PATTERN" zenodo_files.tsv | grep -v 'IDHm_BWH35A' > needed.tsv   # BWH35A is an empty archive
echo "   $(wc -l < needed.tsv) files, $(awk -F'\t' '{s+=$2} END {printf "%.0f MB", s/1e6}' needed.tsv)"

echo ">> 2. Downloading (Zenodo is slow: expect ~5 min)"
while IFS=$'\t' read -r name size md5; do
  if [[ -f "$name" ]] && [[ "$(stat -c %s "$name")" == "$size" ]]; then continue; fi
  echo "   $name"
  curl -sSL --retry 5 -C - -o "$name" "https://zenodo.org/records/12624860/files/${name}?download=1"
done < needed.tsv

echo ">> 3. Verifying md5"
awk -F'\t' '{print $3 "  " $1}' needed.tsv | md5sum -c --quiet && echo "   all checksums OK"

echo ">> 4. Unpacking into Space Ranger layout"
cp -f visium_dataset_description.csv "$ROOT/data/"
for archive in GBM_* IDHm_*; do
  [[ -f "$archive" ]] || continue
  sample="${archive%%.*}"                       # GBM_MGH258.tar.gz -> GBM_MGH258
  dest="$OUT/$sample/outs"
  [[ -f "$dest/filtered_feature_bc_matrix.h5" ]] && continue
  tmp="$(mktemp -d)"
  case "$archive" in
    *.zip) unzip -q "$archive" -d "$tmp" ;;
    *)     tar -xzf "$archive" -C "$tmp" ;;
  esac
  mkdir -p "$dest/spatial"
  pick() { find "$tmp" -type f -name "*$1" ! -name '._*' | head -1; }
  h5=$(pick filtered_feature_bc_matrix.h5)
  pos=$(pick tissue_positions_list.csv); [[ -z "$pos" ]] && pos=$(pick tissue_positions.csv)
  if [[ -z "$pos" ]]; then
    # GBM_zh1019inf.zip on Zenodo ships no tissue_positions file. Fall back to the authors' copy
    # from Inputs.zip (scripts/02_get_authors_inputs.sh extracts it); same h5 file size, same sample.
    pos=$(find "$ROOT/data/authors_inputs" -ipath "*/GBM_data/${sample#*_}/outs/spatial/tissue_positions_list.csv" 2>/dev/null | head -1)
    [[ -n "$pos" ]] && echo "   $sample: tissue positions taken from authors' Inputs.zip"
  fi
  sf=$(pick scalefactors_json.json)
  lo=$(pick tissue_lowres_image.png)
  hi=$(pick tissue_hires_image.png)
  if [[ -z "$h5" || -z "$pos" || -z "$sf" || -z "$lo" ]]; then
    echo "   !! $sample: missing a file (positions? run scripts/02_get_authors_inputs.sh, then rerun this)"
    rm -rf "$tmp" "$OUT/$sample"; continue
  fi
  cp "$h5"  "$dest/filtered_feature_bc_matrix.h5"
  cp "$pos" "$dest/spatial/$(basename "$pos" | sed 's/^.*tissue_positions/tissue_positions/')"
  cp "$sf"  "$dest/spatial/scalefactors_json.json"
  cp "$lo"  "$dest/spatial/tissue_lowres_image.png"
  [[ -n "$hi" ]] && cp "$hi" "$dest/spatial/tissue_hires_image.png"
  rm -rf "$tmp"
  echo "   $sample"
done

echo ">> Done. $(ls "$OUT" | wc -l) samples in data/visium/, $(du -sh "$OUT" | cut -f1)"
echo "   Optional: delete the archives to save space:  rm $RAW/GBM_* $RAW/IDHm_*"
