# Spatial organization of glioblastoma and its relationship to hypoxia

**Sharanya Datta and Jina Park** · BME 6120, Agentic AI Workshop

A reproduction and extension of Greenwald et al. 2024, *Cell* 187:2485–2501
([doi:10.1016/j.cell.2024.03.029](https://doi.org/10.1016/j.cell.2024.03.029)).

- **Section 1 (reproduction):** rebuilds the paper's measure of how organized tumor tissue is
  (spatial coherence and structured vs. disorganized zones, Fig. 4A–C) in Python, and checks it
  against the authors' own files.
- **Section 2 (extension):** tests whether hypoxia (low oxygen) explains that organization,
  both between tumors (GBM vs. IDH-mutant glioma) and within tumors (distance from hypoxic areas).

| | |
|---|---|
| **Report (5 pages)** | [report/GenomicsAIReport.pdf](report/GenomicsAIReport.pdf) |
| **All tables and figures** | [notebooks/analysis.ipynb](notebooks/analysis.ipynb) |
| **Editable report source** | [report/report_source/](report/report_source/) |
| **Run log** | [results/LOG.md](results/LOG.md) |

## Main results

- **Our code reproduces the authors'.** Window scores correlate with theirs at r ≥ 0.999, and
  zone calls match for 99.5% of spots.
- **About half of spots are structured:** 47.6% in our 13 sections, vs. 48% in the paper. But
  sections vary widely, from about 0% to about 90%.
- **IDH-mutant tumors are less organized than GBM:** median 4.6% vs. 23.2% structured
  (p = 0.031, 13 vs. 6 sections).
- **More hypoxia goes with more organization across sections** (Spearman ρ = 0.70, n = 19).
- **But organization does not fade with distance from hypoxic areas within a tumor** (p = 0.22,
  n = 8 sections).
- **So hypoxia is linked to organization, but we could not show it organizes nearby tissue
  directly.**

## How to run it

Tested in a GitHub Codespace (Python 3.12). The data are downloaded by script and are never
committed to git.

```bash
pip install -r requirements.txt
bash scripts/02_get_authors_inputs.sh             # authors' files (6 GB download); run this one first
INCLUDE_IDHM=1 bash scripts/01_download_data.sh   # tissue sections (0.5 GB)
bash run_all.sh                                   # the analysis, about 2 minutes
jupyter nbconvert --execute --to notebook --inplace notebooks/analysis.ipynb
```

Script 02 goes first because one section's spot positions (ZH1019inf) are only in the authors'
files.

**Notes on the data**
- The Visium sections come from [Zenodo record 12624860](https://zenodo.org/records/12624860).
  Zenodo is slow, so expect about 5 minutes. Checksums are verified automatically.
- The authors' files (`Inputs.zip`) are on Google Drive. Google sometimes refuses the download
  for up to 24 hours when many people have downloaded it recently. If that happens, try again
  later.
- `Inputs.zip` is downloaded to `/tmp`, and only the small folders we need (about 10 MB) are kept.
- The paper analyzed 26 GBM sections. Only 13 are in the public record, so all our results
  cover those 13.

## What each script does

| Script | What it does |
|---|---|
| `01_download_data.sh` | Downloads the 13 GBM and 6 IDH-mutant sections |
| `02_get_authors_inputs.sh` | Downloads the authors' spot labels and other saved values |
| `common.py` | Settings and shared functions: loading, neighbors, coherence |
| `03_load_and_label.py` | Loads every section and labels each spot with a cell state |
| `04_section1.py` | Measures organization in GBM and compares it with chance and with the authors |
| `05_section2_idhm.py` | Compares GBM with IDH-mutant tumors, and hypoxia with organization |
| `06_section2_distance.py` | Tests whether organization drops with distance from hypoxic areas |
| `07_figure_page.py` | Draws the Section 2 figure and the report's figure page |

All settings (window radii, the 40% cut-off, the hypoxia threshold, the number of shuffles, and
the random seed) are at the top of `common.py`.

## Repository layout

```
scripts/      download and analysis scripts (above)
run_all.sh    runs scripts 03-07 in order
results/      output tables (.csv), run log (LOG.md), software versions (sessionInfo.txt)
figures/      output figures, including figure_page.png (page 5 of the report)
notebooks/    analysis.ipynb: loads and shows every table and figure in the report
report/       the final report PDF and its editable HTML source
data/         downloaded data (created by the scripts; not in git)
```

## How we used AI

This project was done with an AI coding agent, as the course encouraged.

- **Code:** Analysis code was written by Claude Code, running in a GitHub Codespace. We gave it one step at a time (set up and download data, reproduce Section 1, run the extensions, make the figures) and reviewed the results before moving to the next step.
- **How we checked the work:**
  - We compared our results with the authors' own intermediate files (window scores r ≥ 0.999;
    zone calls match for 99.5% of spots).
  - We had the agent label every spot independently as a second check (88.1% agreement with the
    authors' labels).
  - When we simplified the code, we confirmed that every results file stayed identical.
  - The run log in `results/LOG.md` records each step, including what failed.

## References

1. Greenwald AC, Galili Darnell N, Hoefflin R, et al. Integrative spatial analysis reveals a
   multi-layered organization of glioblastoma. *Cell* 187(10):2485–2501 (2024).
2. Authors' code: [github.com/tiroshlab/Spatial_Glioma](https://github.com/tiroshlab/Spatial_Glioma)
   (Module 2).
3. Data: [Zenodo record 12624860](https://zenodo.org/records/12624860).
