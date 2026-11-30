"""Build the report: report/report.md.j2 (+ numbers from results/) -> report/report.md, .html, .pdf.

Every number in the report is read here from a file in results/ (written by scripts 03-23, 90);
the template only holds text and {{ placeholders }}. The PDF is checked for exactly 5 pages with
Section 1 on pages 1-2, Section 2 on pages 3-4 and the figure page on page 5.
Run: python scripts/30_build_report.py
"""
import base64
import re
import sys
from pathlib import Path

import jinja2
import markdown
import numpy as np
import pandas as pd
from pypdf import PdfReader
from weasyprint import HTML

ROOT = Path(__file__).resolve().parents[1]
RES, REP, FIG = ROOT / "results", ROOT / "report", ROOT / "figures"


def f(x, d=1):
    return f"{x:,.{d}f}"


def p(x):
    """p value: 2 significant digits, scientific below 0.001."""
    return f"{x:.1e}".replace("e-0", "e-") if x < 0.001 else (f"{x:.2g}" if x < 0.1 else f"{x:.2f}")


r = lambda name, **kw: pd.read_csv(RES / name, **kw)  # noqa: E731

# ---- Section 1 ---------------------------------------------------------------------------------
summ = r("sample_summary.csv")
zs = r("section1_zone_summary.csv").set_index(["zones", "labels"])
own = zs.loc[("ours: own thresholds (13 sections)", "authors")]
own_i = zs.loc[("ours: own thresholds (13 sections)", "independent")]
a26t = zs.loc[("ours: authors' 26-section thresholds", "authors")]
pap13 = zs.loc[("authors' final_zones, same 13 sections", "authors")]
pap26 = zs.loc[("authors' final_zones, all 26 sections", "authors")]
th = r("section1_zone_thresholds.csv")
tho = th[(th["labels"] == "authors") & (th["source"] == "own_13_sections")].iloc[0]
tha = th[th["source"] == "authors_26_sections"].iloc[0]
wv = r("section1_window_validation.csv")
mc = r("section1_window_null_check.csv")
sc = r("section1_sample_coherence.csv")
sa = sc[sc["labels"] == "authors"].set_index("sample")
an = r("section1_anova.csv")
mpm = r("section1_mp_mean_coherence.csv").query("labels == 'authors'").set_index("program")
nc = r("section1_null_comparison.csv").iloc[0]
la = r("section1_label_agreement.csv", index_col=0)
conf = r("section1_label_confusion.csv", index_col=0)
per_mp_agree = (pd.Series(np.diag(conf.reindex(columns=conf.index, fill_value=0)), index=conf.index)
                / conf.sum(axis=1) * 100)
qc = r("mp_label_qc.csv")


def anova(lset, excl, term):
    x = an[(an["labels"] == lset) & (an["excludes_MESHyp_ProlifMetab"] == excl) & (an["term"] == term)].iloc[0]
    return x


S1 = dict(
    n_gbm=int((summ["group"] == "GBM").sum()), n_idhm=int((summ["group"] == "IDHm").sum()),
    spots_gbm=f(summ.loc[summ["group"] == "GBM", "spots"].sum(), 0),
    spots_idhm=f(summ.loc[summ["group"] == "IDHm", "spots"].sum(), 0),
    n_lab=f(own["n_spots"], 0), n_lab_26=f(pap26["n_spots"], 0),
    win_r_min=f(wv["pearson_r"].min(), 3),
    win_mad_lo=f(wv["median_abs_diff"].min(), 4), win_mad_hi=f(wv["median_abs_diff"].max(), 4),
    mc_max=f(mc["max_abs_diff_exact_vs_1000perm"].max(), 3),
    th_own=" / ".join(f(tho[c], 3) for c in ["r5", "r8", "r11"]),
    th_auth=" / ".join(f(tha[c], 3) for c in ["r5", "r8", "r11"]),
    st_own=f(own["pct_structured"]), dis_own=f(own["pct_disorganized"]), int_own=f(own["pct_intermediate"]),
    st_own_i=f(own_i["pct_structured"]),
    st_a26=f(a26t["pct_structured"]), st_p13=f(pap13["pct_structured"]), st_p26=f(pap26["pct_structured"]),
    agree_own=f(own["spot_agreement_with_authors_zones_pct"]), agree_a26=f(a26t["spot_agreement_with_authors_zones_pct"]),
    agree_a26_lo=f(sa["zone_agreement_authors26_vs_paper_pct"].min()),
    agree_a26_hi=f(sa["zone_agreement_authors26_vs_paper_pct"].max()),
    med_sec_own=f(own["median_section_pct_structured"]), med_sec_p13=f(pap13["median_section_pct_structured"]),
    nec_own=f(sa.loc["GBM_ZH1007nec", "zone_own_pct_structured"]), nec_pap=f(sa.loc["GBM_ZH1007nec", "zone_paper3_pct_structured"]),
    c4_p26=" / ".join(f(pap26[f"pct_{k}"]) for k in ["st_mal", "dis_mal", "st_norm", "dis_norm"]),
    c4_p13=" / ".join(f(pap13[f"pct_{k}"]) for k in ["st_mal", "dis_mal", "st_norm", "dis_norm"]),
    c4_own=" / ".join(f(own[f"pct_{k}"]) for k in ["st_mal", "dis_mal", "st_norm", "dis_norm"]),
    obs_lo=f(sa["obs_same_nb"].min(), 2), obs_hi=f(sa["obs_same_nb"].max(), 2),
    null_lo=f(sa["null_same_nb_mean"].min(), 2), null_hi=f(sa["null_same_nb_mean"].max(), 2),
    z_lo=f(sa["z"].min(), 0), z_hi=f(sa["z"].max(), 0), p_min=p(sa["p_perm"].max()),
    coh_lo=f(sa["mean_coherence_all"].min(), 2), coh_hi=f(sa["mean_coherence_all"].max(), 2),
    coh_med=f(sa["mean_coherence_all"].median(), 2),
    hyp_m=f(mpm.loc["MES.Hyp", "mean"], 2), hyp_sd=f(mpm.loc["MES.Hyp", "std"], 2), hyp_n=int(mpm.loc["MES.Hyp", "n_sections"]),
    pm_m=f(mpm.loc["Prolif.Metab", "mean"], 2), pm_sd=f(mpm.loc["Prolif.Metab", "std"], 2), pm_n=int(mpm.loc["Prolif.Metab", "n_sections"]),
    mes_m=f(mpm.loc["MES", "mean"], 2),
    an_s_all=p(anova("authors", False, "sample")["p"]), an_m_all=p(anova("authors", False, "state (MP)")["p"]),
    an_s_ex=p(anova("authors", True, "sample")["p"]), an_m_ex=p(anova("authors", True, "state (MP)")["p"]),
    an_n_all=int(anova("authors", False, "sample")["n_obs"]), an_n_ex=int(anova("authors", True, "sample")["n_obs"]),
    an_s_ex_i=p(anova("independent", True, "sample")["p"]), an_m_ex_i=p(anova("independent", True, "state (MP)")["p"]),
    null_t=f(nc["median_null_mean_tissue"], 2), null_a=f(nc["median_null_mean_array"], 2),
    coh_t=f(nc["median_coherence_tissue"], 2), coh_a=f(nc["median_coherence_array"], 2),
    null_rho=f(nc["spearman_coherence_tissue_vs_array"], 2),
    lab_agree=f(la.loc["pooled", "pct_agree"]), lab_n=f(la.loc["pooled", "n_shared"], 0),
    lab_lo=f(la.drop("pooled")["pct_agree"].min()), lab_hi=f(la.drop("pooled")["pct_agree"].max()),
    lab_ra=f(per_mp_agree["Reactive.Ast"]), lab_pm=f(per_mp_agree["Prolif.Metab"]),
    qc_mgh=f"{qc.set_index('sample').loc['GBM_MGH258', 'spots_qc']:,}",
    # values quoted from the paper text, stored in results/ by 10_spatial_coherence.py
    paper_st=f(zs.loc[("paper text (26 sections)", "authors"), "pct_structured"], 0),
    paper_c4=" / ".join(f(zs.loc[("paper text (26 sections)", "authors"), f"pct_{k}"], 0)
                        for k in ["st_mal", "dis_mal", "st_norm", "dis_norm"]),
    paper_an_s=p(anova("authors", False, "sample")["paper_p"]),
    paper_an_m=f(anova("authors", False, "state (MP)")["paper_p"], 2),
)

# ---- Section 2 ---------------------------------------------------------------------------------
PRI = "primary: MES-Hyp top 5%, authors' labels"
eff = r("section2A_effects.csv").set_index(["config", "outcome"])
foci = r("section2A_foci.csv")
thr2 = r("section2A_thresholds.csv")
comp = r("section2A_composition.csv").query("config == @PRI").set_index("mp")
fp = foci[foci["config"] == PRI]
tests = r("section2B_tests.csv").set_index("metric")
link = r("section2B_hypoxia_link.csv")
sec2 = r("section2B_sections.csv").set_index("sample")
rob = r("section2_robustness.csv")


def e(cfg, out, k, d=3):
    v = eff.loc[(cfg, out), k]
    return p(v) if k.endswith("p") else f(v, d)


def L(metric, sections, test_prefix):
    x = link[(link["metric"] == metric) & (link["sections"] == sections) & link["test"].str.startswith(test_prefix)].iloc[0]
    return x


S2 = dict(
    foci_thr=f(thr2.query("score == 'mes_hyp' and quantile == 0.95")["threshold"].iloc[0], 2),
    n_nofoci=int((fp["n_foci"] == 0).sum()), n_withfoci=int((fp["n_foci"] >= 10).sum()),
    nofoci=", ".join(s.removeprefix("GBM_") for s in fp.loc[fp["n_foci"] == 0, "sample"]),
    coh_slope=e(PRI, "coh_noHyp", "slope_per_mm"), coh_lo=e(PRI, "coh_noHyp", "slope_ci_low"),
    coh_hi=e(PRI, "coh_noHyp", "slope_ci_high"), coh_p=e(PRI, "coh_noHyp", "slope_p"),
    coh_near=e(PRI, "coh_noHyp", "near_mean"), coh_far=e(PRI, "coh_noHyp", "far_mean"),
    coh_wp=e(PRI, "coh_noHyp", "wilcoxon_p"), coh_nf=int(eff.loc[(PRI, "coh_noHyp"), "n_sections_near_far"]),
    coh10_slope=e("MES-Hyp top 10%", "coh_noHyp", "slope_per_mm"), coh10_p=e("MES-Hyp top 10%", "coh_noHyp", "slope_p"),
    cohcore_slope=e("core hypoxia genes top 5%", "coh_noHyp", "slope_per_mm"), cohcore_p=e("core hypoxia genes top 5%", "coh_noHyp", "slope_p"),
    cohmal_slope=e("malignant spots only (mal_lev >= 0.5)", "coh_noHyp", "slope_per_mm"),
    cohmal_p=e("malignant spots only (mal_lev >= 0.5)", "coh_noHyp", "slope_p"),
    st_slope=e(PRI, "pct_structured", "slope_per_mm", 1), st_lo=e(PRI, "pct_structured", "slope_ci_low", 1),
    st_hi=e(PRI, "pct_structured", "slope_ci_high", 1), st_p=e(PRI, "pct_structured", "slope_p"),
    st10_slope=e("MES-Hyp top 10%", "pct_structured", "slope_per_mm", 1), st10_p=e("MES-Hyp top 10%", "pct_structured", "slope_p"),
    stcore_slope=e("core hypoxia genes top 5%", "pct_structured", "slope_per_mm", 1),
    stcore_p=e("core hypoxia genes top 5%", "pct_structured", "slope_p"),
    sti_slope=e("independent labels", "pct_structured", "slope_per_mm", 1), sti_p=e("independent labels", "pct_structured", "slope_p"),
    **{f"c_{k.replace('.', '')}_{w}": f(comp.loc[k, f"{w}_pct"]) for k in ["MES.Hyp", "MES", "Oligo", "AC"] for w in ["near", "far"]},
    comp_pmin=p(comp["wilcoxon_p"].min()), comp_pbh=p(comp["p_bh"].min()), comp_n=int(comp["n_sections"].max()),
    t_st_g=f(tests.loc["zone_own_pct_structured", "median_GBM"]), t_st_i=f(tests.loc["zone_own_pct_structured", "median_IDHm"]),
    t_st_p=p(tests.loc["zone_own_pct_structured", "p"]), t_st_r=f(tests.loc["zone_own_pct_structured", "rank_biserial_r"], 2),
    t_dis_g=f(tests.loc["zone_own_pct_disorganized", "median_GBM"]), t_dis_i=f(tests.loc["zone_own_pct_disorganized", "median_IDHm"]),
    t_dis_p=p(tests.loc["zone_own_pct_disorganized", "p"]),
    t_c4_g=f(tests.loc["mean_coherence_fig4b_set", "median_GBM"], 3), t_c4_i=f(tests.loc["mean_coherence_fig4b_set", "median_IDHm"], 3),
    t_c4_p=p(tests.loc["mean_coherence_fig4b_set", "p"]), t_c4_r=f(tests.loc["mean_coherence_fig4b_set", "rank_biserial_r"], 2),
    t_ca_g=f(tests.loc["mean_coherence_all", "median_GBM"], 3), t_ca_i=f(tests.loc["mean_coherence_all", "median_IDHm"], 3),
    t_ca_p=p(tests.loc["mean_coherence_all", "p"]),
    t_z_g=f(tests.loc["z", "median_GBM"], 1), t_z_i=f(tests.loc["z", "median_IDHm"], 1), t_z_p=p(tests.loc["z", "p"]),
    t_h_g=f(tests.loc["median_homogeneity", "median_GBM"], 2), t_h_i=f(tests.loc["median_homogeneity", "median_IDHm"], 2),
    t_h_p=p(tests.loc["median_homogeneity", "p"]),
    t_f_g=f(tests.loc["pct_foci", "median_GBM"]), t_f_i=f(tests.loc["pct_foci", "median_IDHm"], 2), t_f_p=p(tests.loc["pct_foci", "p"]),
    link_rho=f(L("zone_own_pct_structured", "all 19 sections", "Spearman vs % foci")["stat"], 2),
    link_p=p(L("zone_own_pct_structured", "all 19 sections", "Spearman vs % foci")["p"]),
    link_with=f(L("zone_own_pct_structured", "GBM with vs without foci", "Mann")["median_with"]),
    link_without=f(L("zone_own_pct_structured", "GBM with vs without foci", "Mann")["median_without"]),
    link_wp=p(L("zone_own_pct_structured", "GBM with vs without foci", "Mann")["p"]),
    link_c_rho=f(L("mean_coherence_fig4b_set", "GBM only", "Spearman vs % foci")["stat"], 2),
    link_c_p=p(L("mean_coherence_fig4b_set", "GBM only", "Spearman vs % foci")["p"]),
    hom_lo=f(link[link["test"].str.contains("homogeneity")]["stat"].min(), 2),
    hom_hi=f(link[link["test"].str.contains("homogeneity")]["stat"].max(), 2),
    b23_foci=f(sec2.loc["IDHm_BWH23O", "pct_foci"]), b23_st=f(sec2.loc["IDHm_BWH23O", "zone_own_pct_structured"]),
    rob_lo=f(rob["gbm_pooled_pct_structured_authors_labels"].min()), rob_hi=f(rob["gbm_pooled_pct_structured_authors_labels"].max()),
    rob_rho_lo=f(rob["spearman_sections_vs_paper_setting"].min(), 2),
    rob_p_lo=p(rob["gbm_vs_idhm_p"].min()), rob_p_hi=p(rob["gbm_vs_idhm_p"].max()), rob_n=len(rob),
)
# Table 2: every 2A configuration (mixed-model slope per mm, 95% CI, p; sections)
NICE = {PRI: "MES-Hyp ≥ 95th pct., authors' labels (primary)", "MES-Hyp top 10%": "MES-Hyp ≥ 90th pct.",
        "core hypoxia genes top 5%": "Core hypoxia genes ≥ 95th pct.", "independent labels": "Independent labels",
        "malignant spots only (mal_lev >= 0.5)": "Malignant spots only (malignancy ≥ 0.5)"}
S2["table2"] = [dict(
    name=NICE[c], n=int(eff.loc[(c, "coh_noHyp"), "n_sections"]),
    coh=f"{e(c, 'coh_noHyp', 'slope_per_mm')} ({e(c, 'coh_noHyp', 'slope_ci_low')} to {e(c, 'coh_noHyp', 'slope_ci_high')}), p = {e(c, 'coh_noHyp', 'slope_p')}",
    st=f"{e(c, 'pct_structured', 'slope_per_mm', 1)} ({e(c, 'pct_structured', 'slope_ci_low', 1)} to {e(c, 'pct_structured', 'slope_ci_high', 1)}), p = {e(c, 'pct_structured', 'slope_p')}")
    for c in NICE]

# ---- versions ------------------------------------------------------------------------------------
si = (RES / "sessionInfo.txt").read_text()
V = {k: re.search(rf"^\s+{re.escape(k)}==(\S+)", si, re.M).group(1)
     for k in ["scanpy", "squidpy", "anndata", "numpy", "pandas", "scipy", "statsmodels", "matplotlib", "rdata"]}
V["python"] = re.search(r"^Python (\S+)", si).group(1)

# ---- render ------------------------------------------------------------------------------------
env = jinja2.Environment(loader=jinja2.FileSystemLoader(REP), undefined=jinja2.StrictUndefined)
md = env.get_template("report.md.j2").render(s1=S1, s2=S2, v=V)
(REP / "report.md").write_text(md)
body = markdown.markdown(md, extensions=["tables", "attr_list", "md_in_html"])
img = base64.b64encode((FIG / "figure_page.png").read_bytes()).decode()
body = body.replace("FIGURE_PAGE_SRC", f"data:image/png;base64,{img}")
css = (REP / "report.css").read_text()
html = f"""<!doctype html><html><head><meta charset="utf-8">
<title>Spatial organization of glioblastoma: reproduction and extension</title>
<style>{css}</style></head><body>{body}</body></html>"""
(REP / "report.html").write_text(html)
HTML(string=html, base_url=str(REP)).write_pdf(REP / "report.pdf")

# ---- page check ----------------------------------------------------------------------------------
pages = [pg.extract_text() or "" for pg in PdfReader(REP / "report.pdf").pages]
where = {key: [i + 1 for i, t in enumerate(pages) if key in t] for key in
         ["1. Reproduction", "2. Extension", "Figure 1"]}
print(f"PDF pages: {len(pages)}; headings found on pages: {where}")
print("words per page:", [len(t.split()) for t in pages])
ok = (len(pages) == 5 and where["1. Reproduction"][:1] == [1] and where["2. Extension"][:1] == [3]
      and 5 in where["Figure 1"])
print("PAGE CHECK:", "OK" if ok else "FAILED")
sys.exit(0 if ok else 1)
