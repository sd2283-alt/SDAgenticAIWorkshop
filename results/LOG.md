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

## Step 1: Section 1, spatial coherence and zones (Nov 30, 2026)

| Script | What it does | Result | Wall time |
|---|---|---|---|
| `04_convert_authors_inputs.py` | Reads the authors' `.rds` files with the pure-Python `rdata` package (no R) and writes CSVs to `data/authors_inputs/csv/` | 26 GBM sections, 60,189 labelled spots, 14 MPs. The authors' `final_zones.rds` pooled over 26 sections gives 47.6% structured (39.4 / 22.1 / 8.3 / 5.8% St-Malig / Dis-Malig / St-Norm / Dis-Norm), matching the paper text (48%; 39 / 22 / 8 / 6%). | 16 s |
| `05_score_metaprograms.py` | Independent spot labels for all 19 samples: paper QC (>= 1,000 UMI, <= 20% mito), log2(1+CPM/10), top 7,000 genes, centring, scalop-style MP scores (30 bins, 100 control genes per gene), top-scoring MP | QC keeps the same spot counts as the authors' labels (e.g. MGH258 2,212 / 2,212; ZH881_inf 1,045 vs 1,044). | 29 s |
| `10_spatial_coherence.py` | Per-MP coherence + 100-permutation null; window scores r = 5, 8, 11; zones; agreement; ANOVA | see below | 11 s |
| `11_section1_figures.py` | `figures/section1*.png` | 3 layout iterations (clipped tick labels, overlapping legend and annotation); final version checked by eye. | 6 s |

Checks that the implementation matches the authors' code:
- Window coherence vs. the authors' saved per-spot window scores (`sc_windows`): Pearson r >= 0.999 in every
  section and radius, per-section median absolute difference 0.0008-0.0019, identical NaN pattern
  (`section1_window_validation.csv`).
- Exact window null vs. 1,000 explicit permutations: max abs difference 0.020 (Monte-Carlo noise;
  `section1_window_null_check.csv`).
- With the authors' 26-section 40% thresholds, our zones agree with their `final_zones` on 99.5% of spots
  (99.0-99.8% per section); % structured 51.2% vs. their 51.1% on the same 13 sections.

Deviations, recorded rather than hidden:
- Only 13 of the paper's 26 GBM sections are public on Zenodo (the 13 UKF sections from Ravi et al. are not).
  With thresholds computed from our 13 sections, 47.6% of spots are structured (agreement with the authors'
  zones 94.9%). The match to the paper's 48% is partly coincidental: the same 13 sections are 51.1%
  structured in the authors' own zones, and our 13-section thresholds are higher than theirs
  (0.343 / 0.248 / 0.213 vs 0.328 / 0.232 / 0.197 for r = 5 / 8 / 11). The largest per-section shift is
  ZH1007nec (63.4% vs 79.9%).
- Null model: the brief asks for shuffling labels among in-tissue spots. The authors' code instead places
  barcodes on random positions of the whole 4,992-spot array, which lowers the null (median 0.21 vs 0.56
  same-label neighbours) and raises coherence (median 0.29 vs 0.23); the ranking is unchanged
  (Spearman 0.99; `section1_null_comparison.csv`). Reported values use the within-tissue shuffle.
- Two-way ANOVA: with all MPs the state effect is significant (p = 1.9e-7), unlike the paper (p = 0.23).
  Excluding the two programs the paper calls exceptions (MES-Hyp, Prolif-Metab) gives sample p = 1.0e-5,
  state p = 0.16, matching the paper's pattern (3e-6, 0.23). The paper does not say which version it ran.
- Malignancy split (4 zone classes) uses the authors' CNA-based `mal_lev`; CNA inference was not redone.
- Independent labels agree with the authors' on 88.1% of 23,358 shared spots (81.8-92.6% per section);
  lowest for Reactive-Ast (66.8%) and Prolif-Metab (71.7%).
