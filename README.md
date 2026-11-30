# Agentic AI session TA

Template repository for the BME 6120 Project 4 agentic AI session.

**Homework assignment (due Dec 8, 2026):** [docs/homework-before-session-2.md](docs/homework-before-session-2.md)

Opening a GitHub Codespace from this repo builds the dev container defined in
[`.devcontainer/devcontainer.json`](.devcontainer/devcontainer.json), so every student gets the
same environment:

- Python 3.12, with numpy, pandas, scipy, matplotlib, seaborn, statsmodels, scikit-learn and
  ipykernel (versions pinned in [`requirements.txt`](requirements.txt))
- Node.js
- Claude Code (`claude`)
- GitHub Copilot CLI (`copilot`)
- OpenAI Codex CLI (`codex`)
- Google Antigravity CLI (`agy`)

## Open a codespace

Click **Use this template → Create a new repository** to make your own copy. Then, in your copy,
click **Code → Codespaces → Create codespace on main**. Do not open a codespace on this repository
itself: you cannot push to it.

## Status

Draft. The dev container was test-built on Nov 16, 2026, and all four agent CLIs installed.
`requirements.txt` was added on Nov 18 and test-installed on Python 3.12. Still to add: R.

## Greenwald et al. 2024 project: rerun from scratch

The analysis is in Python (scanpy/squidpy); R is not needed. From the repo root:

```bash
pip install -r requirements.txt                 # adds scanpy, squidpy, gdown
bash scripts/02_get_authors_inputs.sh           # authors' Inputs.zip (6.1 GB, Google Drive) -> data/authors_inputs/
INCLUDE_IDHM=1 bash scripts/01_download_data.sh # 13 GBM + 6 IDH-mutant Visium samples, md5-checked -> data/visium/
python scripts/03_check_load.py                 # load check -> results/sample_summary.csv
python scripts/04_convert_authors_inputs.py     # authors' .rds -> CSV (pure Python, no R)
python scripts/05_score_metaprograms.py         # independent MP scores/labels -> results/mp_scores.csv.gz
python scripts/10_spatial_coherence.py          # Section 1 -> results/section1_*.csv
python scripts/11_section1_figures.py           # Section 1 figures -> figures/section1*.png
python scripts/20_hypoxia_distance.py           # Section 2A -> results/section2A_*.csv
python scripts/21_gbm_vs_idhm.py                # Section 2B -> results/section2B_*.csv
python scripts/22_robustness.py                 # optional robustness -> results/section2_robustness.csv
python scripts/23_section2_figures.py           # Section 2 figures -> figures/section2*.png
python scripts/24_figure_page.py                # the report's single figure page -> figures/figure_page.png
python scripts/90_session_info.py               # software versions -> results/sessionInfo.txt
python scripts/30_build_report.py               # report -> report/report.{md,html,pdf} (checks: exactly 5 pages)
python scripts/31_make_notebook.py              # executes notebooks/analysis.ipynb (Python kernel)
```

The analysis after the downloads takes about 2.5 minutes on 2 cores, and reruns are byte-identical.

**Outputs.** `report/report.pdf` (5 pages: Section 1 on pages 1-2, Section 2 on pages 3-4, all
figures on page 5) and `report/report.html` are built from `report/report.md.j2` (text) plus
`report/report.css`; every number in the report is filled in by `scripts/30_build_report.py`
from files in `results/`. `notebooks/analysis.ipynb` shows all tables and figures; set
`RUN_PIPELINE = True` in its first cell to rerun every analysis script from inside the notebook.
The project brief asked for R Markdown and an R notebook; at the owner's request the whole project
uses Python instead (scanpy/squidpy, a Jinja/Markdown report rendered with WeasyPrint, a Python
notebook).

Run `02` before `01`: the Zenodo archive for `GBM_zh1019inf` lacks its `tissue_positions` file, and
`01` takes it from the authors' inputs (if you ran `01` first, run it again after `02`). Nothing
under `data/` is committed. Step-by-step notes and run times are in [`results/LOG.md`](results/LOG.md).
