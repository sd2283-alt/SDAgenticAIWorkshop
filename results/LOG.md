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

## Step 2: Section 2, extensions (Nov 30, 2026)

| Script | What it does | Wall time |
|---|---|---|
| `mpscore.py` (refactor of 05) | Scoring moved to a shared module; `05` reruns to byte-identical `mp_scores.csv.gz` | n/a |
| `20_hypoxia_distance.py` | 2A: hypoxia scores, foci, distance bins, mixed model, composition | 29 s |
| `21_gbm_vs_idhm.py` | 2B: identical pipeline on the 6 IDH-mutant sections, group tests, hypoxia link, confound check | 10 s |
| `22_robustness.py` | Optional: % structured vs. radius set and quantile | 27 s |
| `23_section2_figures.py` | `figures/section2*.png` (2 layout iterations: annotations moved off the data) | 4 s |

Housekeeping: `coherence.window_coherence` gained an `exclude` option (default unchanged; Section 1
outputs rerun and identical). All `.csv.gz` outputs are now written with a fixed gzip timestamp so
reruns are byte-identical.

**2A, hypoxia as a long-range organizer** (unit = section; `section2A_*.csv`)
- Foci = spots with MES-Hyp score >= 1.539 (95th percentile of all GBM spots). 5 of 13 GBM sections
  have no focus spot at all (MGH258, ZH1007inf, ZH8812bulk, ZH881_inf, ZH916inf); 8 sections have >= 10
  and enter the distance analysis.
- Local coherence with MES-Hyp left out of the average does **not** fall with distance from foci:
  mixed-model slope +0.039 per mm (95% CI -0.023 to 0.102, p = 0.22, n = 8 sections); near (<= 600 um)
  0.432 vs far (> 1,500 um) 0.502, Wilcoxon p = 0.58 (n = 7). In the two other focus definitions
  (top 10%, core hypoxia genes) coherence *rises* with distance (+0.136 and +0.127 per mm, p < 1e-4),
  driven by a far bin (> 2.5 mm, 4 sections) that is rich in normal-brain programs.
- % structured falls with distance in the primary setting (-11.2 percentage points per mm, CI -20.6
  to -1.8, p = 0.019), also with independent labels (-14.0, p = 0.016) and malignant spots only
  (-13.3, p = 0.006), but not with the top-10% foci (-2.1, p = 0.70) or core hypoxia genes (-4.8,
  p = 0.34). Zones include MES-Hyp's own coherence, so this outcome is partly circular.
- Composition near vs. far: more MES-Hyp (21.7 vs 1.5%), MES (8.5 vs 2.4%), less Oligo (2.3 vs 11.7%)
  and AC (2.9 vs 17.9%); uncorrected Wilcoxon p 0.016-0.031, none significant after BH (p_BH >= 0.109).
- Verdict: no within-section evidence that hypoxia organizes other states at long range in these 8
  sections. Hypoxia and organization are linked across sections (2B).

**2B, GBM vs. IDH-mutant** (independent labels both groups; 13 vs 6 sections; `section2B_*.csv`)
- % structured: median 23.2% (GBM) vs 4.6% (IDHm), Mann-Whitney p = 0.031, rank-biserial r = 0.64.
- Mean coherence, Fig. 4B set: 0.179 vs 0.125, p = 0.036; all MPs >= 5%: 0.248 vs 0.137, p = 0.058.
- Both groups are far more organized than shuffled labels (z: 37.5 vs 33.8, p = 0.28).
- Hypoxia link: % foci vs % structured, Spearman rho = 0.70 (p = 8e-4, 19 sections); GBM sections with
  foci 75.4% vs without 9.4% structured (p = 0.0016, 8 vs 5); coherence without MES-Hyp also tracks
  % foci (GBM rho = 0.62, p = 0.025).
- Confound: label confidence (median homogeneity) is lower in IDHm (0.230 vs 0.306, p = 0.007) and
  tracks organization within each group (rho 0.64-0.79). Confident labels arise naturally in
  organized tissue, but noisier labels also lower coherence; the data cannot separate the two.
  IDHm spots were scored on GBM MPs (the paper's IDHm-specific MPs are not in Inputs.zip).
- One IDHm section (BWH23O) has hypoxic foci (6.6%) and is the most structured IDHm section
  (18.5%), consistent with the paper's note on hypoxic IDH-mutant tumors.

**Robustness** (`section2_robustness.csv`): over radius sets {3,5,8}, {5,8,11}, {8,11,15} and
quantiles 0.3 / 0.4 / 0.5, pooled GBM % structured ranges 27.2-63.5% (it is set mainly by the quantile;
the paper setting gives 47.6%), per-section ranks stay stable (Spearman 0.82-0.96 vs. the paper
setting), and GBM > IDHm in all 9 settings (p = 0.017-0.039).

## Step 3: report, notebook, session info (Nov 30, 2026)

| Script | What it does | Wall time |
|---|---|---|
| `24_figure_page.py` | Redraws all 10 panels (A-J) on one page-sized canvas from the drawing functions of 11 and 23 (those scripts now guard their file output with `__main__`; their figures are unchanged) | 2 s |
| `90_session_info.py` | `results/sessionInfo.txt` (Python equivalent of `sessionInfo()`) | 1 s |
| `30_build_report.py` | Fills `report/report.md.j2` with numbers read from `results/`, renders HTML and PDF (WeasyPrint 70.0), and checks the PDF: exactly 5 pages, Section 1 starting on page 1, Section 2 on page 3, figures on page 5 | 4 s |
| `31_make_notebook.py` | Writes and executes `notebooks/analysis.ipynb` (Python 3 kernel; 0 error outputs) | 2 s |

- No pandoc, Quarto, LaTeX or Chrome in the Codespace; WeasyPrint uses the system Pango already present.
  Only DejaVu fonts are installed, so the report uses DejaVu Serif/Sans.
- Layout iterations: (1) 8.6 pt text left pages 2 and 4 half empty and the reference list unrendered;
  fixed with 9.6 pt text, Markdown inside the reference block, and a Table 2 listing every 2A
  configuration. (2) A 7.2-inch figure pushed the last caption onto a sixth page (the page check failed
  as intended); 7.0 inches fits. (3) Figure page: clipped panel letters and overlapping titles fixed.
- One hard-coded number (60,189 spots) was caught in review and replaced with a value read from
  `results/section1_zone_summary.csv`; the paper's quoted values (48%, 39/22/8/6%, ANOVA p values) are
  also read from results files where 10_spatial_coherence.py stored them.
- End-to-end rerun of scripts 03-30 (data already downloaded): 146 s; all results, figures and the
  report were byte-identical to the previous run.

## Step 4: code simplified (Dec 4, 2026)

The entries above use the old script names. The code now lives in `common.py` and scripts 03-07:

| Old scripts | Now in |
|---|---|
| 03, 04, 05 | `03_load_and_label.py` |
| 10, 11 | `04_section1.py` |
| 21, 22 | `05_section2_idhm.py` |
| 20 | `06_section2_distance.py` |
| 23, 24 | `07_figure_page.py` |
| `coherence.py`, `mpscore.py`, `visium_io.py` | `common.py` |

- All remaining tables match the old ones to 6 decimals, and the three figures are pixel-identical.
- Removed outputs that nothing uses, so some files named above no longer exist: `hypoxia_scores`,
  `mp_label_qc`, `section1_label_confusion`, `section1_program_coherence`, `section1_window_null_check`,
  `section1_zone_confusion_vs_authors`, `section2A_composition`, `section2A_thresholds`,
  `section2B_idhm_program_coherence`, `section2_spots_idhm`, and the single-panel figures.
- Some spots lie exactly on a distance-bin edge (e.g. 300 um), so floating-point rounding decides their
  bin. Rounding the other way changes the 2A results only slightly (primary slope p = 0.223 instead of 0.219).
