# Run log

Environment: GitHub Codespace, Debian 12, 2 cores, ~8 GB RAM, Python 3.12.16.
Project language switched from R to Python (scanpy 1.12.6, squidpy 1.8.4) on Nov 30, 2026, at the
user's request; wherever AGENT_TASK.md says R/Seurat, the Python equivalent is used.

## Step 0: environment and data (Nov 30, 2026)

| Step | Command | Result | Wall time |
|---|---|---|---|
| R install | `bash setup/install_r.sh` | First run failed: `sudo: command not found` (container runs as root without sudo). Script fixed to use sudo only when not root. Second run installed R 4.6.0 and was **stopped part-way through the R packages** when the project moved to Python. R is not used. | n/a |
| Python packages | `pip install scanpy squidpy` | OK; existing pins in requirements.txt unchanged. | 2 min 36 s |
| Data | `INCLUDE_IDHM=1 bash scripts/01_download_data.sh` | 20 archives (523 MB) downloaded from Zenodo 12624860; all md5 checksums OK. 18 of 19 samples unpacked on the first pass. | 6 min 49 s |
| Data fix | (same script, rerun) | `GBM_zh1019inf.zip` on Zenodo contains no `tissue_positions` file. The unpack step now falls back to the authors' copy of `tissue_positions_list.csv` from Inputs.zip (same sample; the h5 file in Zenodo and in Inputs.zip has the same size, 6,340,778 bytes). The script now also deletes a half-unpacked sample instead of leaving an empty folder. | < 1 min |
| Authors' inputs | `bash scripts/02_get_authors_inputs.sh` | Google Drive served Inputs.zip (6.07 GB) without refusal. First run exited 141 before extracting: `unzip -l ... \| head -40` raises SIGPIPE under `set -o pipefail`; fixed with `\|\| true`. Extraction also extended to the metaprogram gene lists (`MP/clean_spatial_gbm_metaprograms_124.rds`) and `general/GBM_samples.txt`. 11 MB extracted to `data/authors_inputs/`. | download 1 min 8 s; extraction 1 min 58 s |
| Load check | `python scripts/03_check_load.py` | First version used `squidpy.read.visium`: all 19 samples failed because the archives have no `tissue_hires_image.png`. With `load_images=False`, squidpy also skips the positions file (no coordinates). Replaced with a loader in `scripts/visium_io.py` (scanpy counts + positions joined on barcode, error if any barcode lacks a position). **All 19 samples load with coordinates.** | 16 s |

Load-check result (`results/sample_summary.csv`): 13 GBM samples, 25,488 spots; 6 IDH-mutant samples,
14,078 spots; 0 failures; every filtered spot is in tissue and has array and pixel coordinates.

Notes for later steps:
- The authors' spot labels (`MP/mp_assign_124/`) cover 26 GBM samples: the 13 in Zenodo plus 13 `UKF*`
  samples (not in this Zenodo record). The paper's 48% structured figure and its 40% quantile
  thresholds are pooled over all 26, so our 13-sample numbers are not expected to match exactly.
- Inputs.zip has no spot labels for the IDH-mutant samples; Section 2B will need independent labels.
- The zip itself is at `/tmp/Inputs.zip` (not in the repo); it can be deleted.
