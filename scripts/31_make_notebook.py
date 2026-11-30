"""Write and execute notebooks/analysis.ipynb (Python kernel): compiles all results and figures.

The notebook either reads results/ (default, ~10 s) or, with RUN_PIPELINE = True in its first code
cell, reruns every numbered script first (~3 min after the data are downloaded).
Run: python scripts/31_make_notebook.py
"""
from pathlib import Path

import nbformat as nbf
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]
NB = ROOT / "notebooks" / "analysis.ipynb"
NB.parent.mkdir(exist_ok=True)

md = nbf.v4.new_markdown_cell
code = nbf.v4.new_code_cell
cells = [
    md("# Greenwald et al. 2024 (Cell): reproduction and extension, compiled results\n\n"
       "This notebook gathers every table and figure used in `report/report.pdf`. All numbers come from "
       "files in `results/` written by the numbered scripts in `scripts/`. Set `RUN_PIPELINE = True` to "
       "rerun the scripts first (the data must already be downloaded; see `README.md`)."),
    code("import subprocess, sys\nfrom pathlib import Path\nimport pandas as pd\nfrom IPython.display import Image, display, Markdown\n\n"
         "ROOT = Path.cwd().parent if Path.cwd().name == 'notebooks' else Path.cwd()\n"
         "RES, FIG = ROOT / 'results', ROOT / 'figures'\n"
         "pd.set_option('display.width', 200); pd.set_option('display.max_columns', 30); pd.set_option('display.precision', 3)\n\n"
         "RUN_PIPELINE = False  # True: rerun all analysis scripts (not the downloads)\n"
         "SCRIPTS = ['03_check_load.py', '04_convert_authors_inputs.py', '05_score_metaprograms.py',\n"
         "           '10_spatial_coherence.py', '11_section1_figures.py', '20_hypoxia_distance.py',\n"
         "           '21_gbm_vs_idhm.py', '22_robustness.py', '23_section2_figures.py', '24_figure_page.py',\n"
         "           '90_session_info.py', '30_build_report.py']\n"
         "if RUN_PIPELINE:\n"
         "    for s in SCRIPTS:\n"
         "        print('>>', s)\n"
         "        subprocess.run([sys.executable, str(ROOT / 'scripts' / s)], cwd=ROOT, check=True)"),
    md("## Step 0: data\nAll 19 sections load with spot coordinates."),
    code("summ = pd.read_csv(RES / 'sample_summary.csv')\n"
         "display(summ.drop(columns=['error'], errors='ignore'))\n"
         "summ.groupby('group')['spots'].agg(['count', 'sum'])"),
    md("## Section 1: reproduction\n### Check against the authors' intermediate files"),
    code("wv = pd.read_csv(RES / 'section1_window_validation.csv')\n"
         "display(wv.groupby('radius')[['pearson_r', 'median_abs_diff']].agg(['min', 'median', 'max']))\n"
         "pd.read_csv(RES / 'section1_window_null_check.csv')"),
    md("### Zones: % of spots (Table 1 of the report)"),
    code("zs = pd.read_csv(RES / 'section1_zone_summary.csv')\n"
         "zs[['zones', 'labels', 'n_spots', 'pct_structured', 'pct_intermediate', 'pct_disorganized', 'pct_st_mal',\n"
         "    'pct_dis_mal', 'pct_st_norm', 'pct_dis_norm', 'spot_agreement_with_authors_zones_pct']]"),
    md("### Per section: observed vs. shuffled labels, mean coherence, % structured"),
    code("sc = pd.read_csv(RES / 'section1_sample_coherence.csv')\n"
         "sc[sc['labels'] == 'authors'][['sample', 'n_spots', 'obs_same_nb', 'null_same_nb_mean', 'z', 'p_perm',\n"
         "    'mean_coherence_all', 'zone_own_pct_structured', 'zone_paper3_pct_structured']]"),
    md("### Coherence by metaprogram, two-way ANOVA, label agreement, null-model comparison"),
    code("display(pd.read_csv(RES / 'section1_mp_mean_coherence.csv').query(\"labels == 'authors'\").sort_values('mean', ascending=False))\n"
         "display(pd.read_csv(RES / 'section1_anova.csv'))\n"
         "display(pd.read_csv(RES / 'section1_label_agreement.csv').tail(1))\n"
         "pd.read_csv(RES / 'section1_null_comparison.csv')"),
    code("display(Image(filename=str(FIG / 'section1.png'), width=800))"),
    md("## Section 2A: distance to hypoxic foci (unit = section)"),
    code("display(pd.read_csv(RES / 'section2A_foci.csv').query(\"config.str.startswith('primary')\", engine='python'))\n"
         "pd.read_csv(RES / 'section2A_effects.csv')"),
    code("pd.read_csv(RES / 'section2A_composition.csv').query(\"config.str.startswith('primary')\", engine='python').sort_values('wilcoxon_p')"),
    md("## Section 2B: GBM vs IDH-mutant (13 vs 6 sections)"),
    code("display(pd.read_csv(RES / 'section2B_tests.csv'))\n"
         "pd.read_csv(RES / 'section2B_hypoxia_link.csv')"),
    md("## Robustness: window radii and quantile cut-off"),
    code("pd.read_csv(RES / 'section2_robustness.csv')"),
    code("display(Image(filename=str(FIG / 'section2.png'), width=800))"),
    md("## The report's figure page"),
    code("display(Image(filename=str(FIG / 'figure_page.png'), width=800))"),
    md("## Software environment"),
    code("print((RES / 'sessionInfo.txt').read_text().split('All installed')[0])"),
]
nb = nbf.v4.new_notebook(cells=cells, metadata={
    "kernelspec": {"name": "python3", "display_name": "Python 3", "language": "python"},
    "language_info": {"name": "python"}})
NotebookClient(nb, timeout=900, kernel_name="python3", resources={"metadata": {"path": str(NB.parent)}}).execute()
nbf.write(nb, NB)
print(f"wrote and executed {NB.relative_to(ROOT)} ({len(cells)} cells)")
