# Is glioblastoma organized, and is hypoxia the reason?

A reproduction and extension of Greenwald et al. 2024 (*Cell* 187:2485), for BME 6120 Project 4.
Section 1 rebuilds the paper's measure of how organized tumor tissue is. Section 2 tests whether
hypoxia (low oxygen) explains that organization.

- **Report:** [report/report.pdf](report/report.pdf)
- **All tables and figures:** [notebooks/analysis.ipynb](notebooks/analysis.ipynb)

## How to run it

```bash
pip install -r requirements.txt
bash scripts/02_get_authors_inputs.sh             # authors' files (6 GB download); run this one first
INCLUDE_IDHM=1 bash scripts/01_download_data.sh   # tissue sections (0.5 GB)
bash run_all.sh                                   # the analysis, about 2 minutes
jupyter nbconvert --execute --to notebook --inplace notebooks/analysis.ipynb
```

Script 02 goes first because one section's spot positions are only in the authors' files.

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

Tables are saved in `results/` and figures in `figures/`. [results/LOG.md](results/LOG.md) has the
detailed notes.
