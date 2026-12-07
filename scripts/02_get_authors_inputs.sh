#!/usr/bin/env bash
# OPTIONAL: get the authors' spot labels etc. from Inputs.zip (Google Drive, 6.1 GB),
# keeping only the small folders Module 2 (spatial coherence, Figs. 4A-C) reads.
# The zip goes to /tmp (separate disk in Codespaces) and is deleted afterwards.
#
# Google Drive sometimes refuses this file for up to 24 h ("Too many users...").
# Download it ONCE per team and share the extracted folders (~10 MB).
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DEST="$ROOT/data/authors_inputs"
ZIP=/tmp/Inputs.zip
mkdir -p "$DEST"

python3 -m pip install --quiet gdown
[[ -f "$ZIP" ]] || gdown 1YFOwEDFLpyxG6WX243FNA7lnrVSaiVL- -O "$ZIP"
unzip -tq "$ZIP"

# See what is inside first; adjust the patterns below if folder names differ.
unzip -l "$ZIP" | grep -E 'MP/mp_assign_124/|Spatial_coh_zones/|CNA/mal_lev|tissue_positions' | head -40 || true   # head closes the pipe early (SIGPIPE) under pipefail

# Also keep the metaprogram gene lists and the sample list (needed for independent spot labels).
unzip -o -q "$ZIP" '*MP/mp_assign_124/*' '*Spatial_coh_zones/*' '*CNA/mal_lev.rds' \
  '*tissue_positions*' '*Summary_tables/*' '*MP/clean_spatial_gbm_metaprograms_124.rds' \
  '*general/GBM_samples.txt' -x '*/._*' -d "$DEST"

du -sh "$DEST"
echo "Extracted to data/authors_inputs/. Delete the zip when happy:  rm $ZIP"
