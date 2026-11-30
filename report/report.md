# Spatial coherence and organizational zones in glioblastoma: a reproduction and two extensions

<p class="byline">[NAME] · BME 6120, Project 4 · Reproduction of Greenwald et al., <i>Cell</i> 187:2485–2501 (2024) · Code, data download and run log: this repository (<code>README.md</code>, <code>results/LOG.md</code>)</p>

Greenwald et al. (2024) profiled glioblastoma (GBM) with spatial transcriptomics and proposed that tumors combine *structured* regions, where spots are surrounded by spots of the same cell state, with *disorganized* regions, and that hypoxia drives this structure [1]. Their headline number is that 48% of spots lie in structured regions. Here I re-implement their spatial-coherence and zone procedure (Module 2 of the authors' code [2], Figs. 4A–E) in Python from the public data [3], check it against the authors' own intermediate files, and then test two predictions: that organization weakens with distance from hypoxic foci, and that IDH-mutant gliomas, which usually lack hypoxia, are less organized. Throughout, the independent unit is the tumor section, not the spot.

## 1. Reproduction: spatial coherence and organizational zones

### Data and methods

**Data.** 13 GBM and 6 IDH-mutant 10x Visium sections from Zenodo record 12624860 [3] (25,488 and 14,078 spots), md5-checked; all load with coordinates (one archive, ZH1019inf, lacks its spot-position file, which I took from the authors' input bundle). The paper analyzed 26 GBM sections; the other 13 (Ravi et al. [4]) are not in this record, so every pooled number below covers 13 sections unless stated.

**Spot labels.** Primary: the authors' assignment of each spot to one of 14 metaprograms (MPs; `MP/mp_assign_124`, 23,360 spots in our 13 sections), read from R files with the pure-Python `rdata` package. Independent: I re-scored every spot on the authors' 14 MP gene lists following the paper's methods (spots with ≥1,000 UMI and ≤20% mitochondrial reads; log2(1+CPM/10); top 7,000 genes, centered; score = mean relative expression of the MP genes minus that of 100 expression-matched control genes per gene from 30 bins) and assigned the top-scoring MP. QC retains the same spots the authors labelled (e.g. 2,212 for MGH258).

**Spatial coherence** of an MP in a section is the mean number of its spots' six hexagonal neighbors that carry the same MP, rescaled so that 0 is the mean under 100 random shuffles of labels among the section's spots (positions fixed) and 1 is the value for the same number of spots packed into a regular hexagon; values are clipped to [0, 1] and MPs below 5% abundance are ignored, as in the authors' code. A section-level test compares the observed mean same-label neighbor count with its 100-shuffle null.

**Zones.** For every spot, the same score is computed inside windows of radius 5, 8 and 11 spots (mean over MPs with ≥10 spots in the window; score = obs/max when one MP fills ≥60% of the window). A spot is *structured* if its window score is at or above the 40% quantile of all spots at all three radii, *disorganized* if at or below it at all three, and *intermediate* otherwise, followed by majority smoothing within 4 spots. Malignant/normal sub-classes use the authors' CNA-based malignancy score (thresholds 0.4 and 0.5); CNA inference was not redone. One deliberate change: the window null is computed exactly (expected same-label count under random permutation within the window = mean internal degree × (n<sub>MP</sub>−1)/(N−1)) instead of averaging 100 random permutations per window; on test windows the two differ by at most 0.020, i.e. Monte-Carlo noise.

**Software.** Python 3.12.16, scanpy 1.12.6 [5], squidpy 1.8.4 [6] (data structures only; spot positions are joined by our own loader because the archives lack the high-resolution image squidpy expects), numpy 2.5.5, pandas 3.1.1, scipy 1.18.1, statsmodels 0.15.0 [7], matplotlib 3.11.2. The authors used R and the scalop package; all of their steps were re-written, not called.

### Results

**The implementation matches the authors' code.** My per-spot window scores correlate with the authors' saved values (`sc_windows`) at r ≥ 0.999 in every section and radius (median absolute difference 0.0008–0.0034, identical missing-value pattern). Applying the authors' thresholds (40% quantiles over their 26 sections) to my scores reproduces their final zones for 99.5% of spots (99.0–99.8% per section).

**About half of the spots are structured, but the exact figure depends on which sections set the threshold** (Table 1, Fig. 1A–B, D). The authors' zone file pooled over all 26 sections gives 47.6% structured, matching the paper's 48%, and 39.4 / 22.1 / 8.3 / 5.8% for structured-malignant / disorganized-malignant / structured-normal / disorganized-normal (paper: 39 / 22 / 8 / 6%). In the 13 public sections, thresholds computed from those 13 sections alone give 47.6% structured, 23.6% intermediate and 28.8% disorganized, agreeing with the authors' zones for 94.9% of spots. The close match to 48% is partly coincidental: the authors' own zones for these 13 sections are 51.1% structured, and my 13-section thresholds (0.343 / 0.248 / 0.213 for r = 5/8/11) are slightly higher than theirs (0.328 / 0.232 / 0.197), which moves borderline regions to *intermediate*; the largest shift is ZH1007nec (63.4% vs 79.9%). Sections differ far more than this: the median section is 20.7% structured, from near 0% (MGH258) to near 90% (ZH916bulk).

<p class="tcap"><b>Table 1.</b> Percent of spots by zone (authors' MP labels unless stated). St/Dis = structured/disorganized; Malig/Norm by the authors' CNA malignancy score.</p>

| Zones | Sections | Spots | % structured | St-Malig / Dis-Malig / St-Norm / Dis-Norm (%) |
|---|---|---|---|---|
| Paper text | 26 | – | 48 | 39 / 22 / 8 / 6 |
| Authors' zone file | 26 | 60,190 | 47.6 | 39.4 / 22.1 / 8.3 / 5.8 |
| Authors' zone file | 13 public | 23,360 | 51.1 | 47.8 / 15.3 / 3.3 / 11.8 |
| This work, authors' 26-section thresholds | 13 public | 23,360 | 51.2 | – |
| This work, own 13-section thresholds | 13 public | 23,360 | 47.6 | 44.7 / 16.1 / 3.0 / 12.7 |
| This work, independent labels, own thresholds | 13 public | – | 47.5 | – |

**Every section is more organized than chance** (Fig. 1C). Spots have 1.29–2.84 same-label neighbors on average, versus 0.55–0.83 after shuffling labels (z = 23–94; none of 100 shuffles reached the observed value in any section, p = 0.0099, the smallest attainable). Mean MP coherence per section ranges from 0.14 to 0.47 (median 0.22).

**Coherence varies more between sections than between states, apart from two exceptions** (Fig. 1E). As in the paper, MES-Hyp is the most coherent state (0.66 ± 0.08, n = 8 sections) and Prolif-Metab the least (0.06 ± 0.04, n = 4). The paper reports a two-way ANOVA with a strong section effect (p = 3.0e-6) and no state effect (p = 0.23). With all MPs included I find both effects (section p = 4.7e-5, state p = 1.9e-7; n = 92 section × MP values); leaving out the two exceptions reproduces the paper's pattern (section p = 1.0e-5, state p = 0.16; n = 80; independent labels: 7.1e-7 and 0.12). The paper does not say which version it ran.

**Independent labels agree with the authors' for 88.1% of 23,358 spots** (81.8–92.6% per section; lowest for Reactive-Ast, 66.8%, and Prolif-Metab, 71.7%), and give the same overall picture (47.5% structured).

### Where this differs from the paper, and why

- *13 of 26 sections.* The pooled percentage and the 40% thresholds depend on which sections are pooled; with the authors' thresholds the zones agree with theirs for 99.5% of spots.
- *Null model.* The brief specifies shuffling labels among in-tissue spots. The authors' code instead places each barcode on a random position of the full 4,992-spot capture array, which scatters the spots and lowers the null (median 0.21 vs 0.56 same-label neighbors). Their coherence values are therefore somewhat higher (median 0.29 vs 0.23), but the ranking of section × MP values is unchanged (Spearman 0.99). The zone procedure is unaffected, because windows use a within-window null in both versions.
- *ANOVA.* Matches the paper only when MES-Hyp and Prolif-Metab are excluded (above).
- *Software and labels.* Python instead of R/scalop; malignancy scores reused from the authors; ZH1019inf positions taken from the authors' bundle.

<div class="pagebreak"></div>

## 2. Extension: is hypoxia what organizes the tumor?

The paper argues that hypoxia confers structure that extends beyond the hypoxic state itself, and predicts that tumors without hypoxia, such as IDH-mutant gliomas, are less organized. I tested two consequences: (A) within a section, organization of the *other* states should decay with distance from hypoxic foci; (B) across sections, IDH-mutant tumors should be less organized than GBM.

### A. Coherence and composition versus distance to hypoxic foci

**Methods.** Each spot was scored for the MES-Hyp metaprogram (primary) and, as a sensitivity check, for a core hypoxia gene set (the seven genes named in the task brief, VEGFA, ADM, NDRG1, BNIP3, CA9, PGK1, ERO1A, plus four canonical HIF-1 targets I added, SLC2A1, P4HA1, ANKRD37, LDHA; not a published signature). *Hypoxic foci* are spots at or above the 95th percentile of the score over all GBM spots (MES-Hyp ≥ 1.54): one threshold for every section, so a section without hypoxia has no foci. For each other spot I computed the Euclidean distance to the nearest focus (spot spacing 100 µm). Outcomes: local coherence in a radius-5 window *with MES-Hyp left out of the average*, so that the hypoxic state cannot score itself; the fraction of spots in structured zones; and MP composition. To avoid treating thousands of spatially correlated spots as independent, spots were first averaged within section × distance bin (≤0.3, 0.3–0.6, 0.6–1, 1–1.5, 1.5–2.5, >2.5 mm). I then fitted a linear mixed model, outcome ~ distance (mm) + (1 | section) (statsmodels MixedLM, REML; bins up to 2.5 mm), and compared near (≤600 µm) with far (>1,500 µm) values within each section (Wilcoxon signed-rank across sections). Composition p values are Benjamini–Hochberg adjusted over the 14 MPs.

**Results.** 5 of 13 GBM sections contain no focus spot at all (MGH258, ZH1007inf, ZH8812bulk, ZH881_inf, ZH916inf); 8 sections enter the analysis. **Coherence of the non-hypoxic states does not decline with distance from foci** (Fig. 1F): slope 0.039 per mm (95% CI -0.023 to 0.102, p = 0.22, n = 8 sections); near 0.432 vs far 0.502 (p = 0.58, n = 7). With the alternative focus definitions coherence even *rises* with distance (top 10%: 0.136 per mm, p = 4.1e-6; core genes: 0.127, p = 2.6e-5), driven by distant bins rich in highly coherent normal-brain states; restricting to malignant spots removes that rise (0.028 per mm, p = 0.38). **The fraction of structured spots does fall with distance** in the primary analysis (-11.2 percentage points per mm, CI -20.6 to -1.8, p = 0.019; Fig. 1G) and with independent labels (-14.0, p = 0.016), but not with the 10% foci (-2.1, p = 0.70) or core genes (-4.8, p = 0.34). Because zones include MES-Hyp's own coherence and MES-Hyp clusters around foci, this outcome is partly circular. Near foci, spots are more often MES-Hyp (21.7% vs 1.5% far) and MES (8.5% vs 2.4%) and less often Oligo (2.3% vs 11.7%) and AC (2.9% vs 17.9%), but with n = 7 sections no MP survives correction (smallest raw p = 0.016, adjusted p ≥ 0.11). *Within sections, I find no evidence that hypoxia organizes the surrounding non-hypoxic states.*

<p class="tcap"><b>Table 2.</b> Distance effects in every configuration: mixed-model slope per mm of distance from the nearest hypoxic focus (95% CI), section as random effect; n = sections with ≥10 focus spots.</p>

| Focus definition / spots | n | Local coherence, MES-Hyp left out | % structured (pct-points) |
|---|---|---|---|
| MES-Hyp ≥ 95th pct., authors' labels (primary) | 8 | 0.039 (-0.023 to 0.102), p = 0.22 | -11.2 (-20.6 to -1.8), p = 0.019 |
| MES-Hyp ≥ 90th pct. | 9 | 0.136 (0.078 to 0.194), p = 4.1e-6 | -2.1 (-12.5 to 8.4), p = 0.70 |
| Core hypoxia genes ≥ 95th pct. | 9 | 0.127 (0.068 to 0.186), p = 2.6e-5 | -4.8 (-14.8 to 5.1), p = 0.34 |
| Independent labels | 8 | 0.038 (-0.022 to 0.098), p = 0.21 | -14.0 (-25.3 to -2.6), p = 0.016 |
| Malignant spots only (malignancy ≥ 0.5) | 8 | 0.028 (-0.034 to 0.089), p = 0.38 | -13.3 (-22.8 to -3.8), p = 0.006 |


### B. GBM versus IDH-mutant glioma

**Methods.** The identical pipeline was run on the 6 usable IDH-mutant sections (BWH35A is an empty archive). The authors did not release IDH-mutant labels, and their IDH-mutant MPs are not in the input bundle, so both groups use the independent labels on the 14 GBM MPs, and zones use the GBM thresholds so both groups are on one scale. Per section: % structured, mean coherence of MPs ≥5% (the Fig. 4B set, without MES-Hyp, Prolif-Metab and Neuron), and the fraction of hypoxic-focus spots. Groups were compared with two-sided Mann–Whitney tests on per-section values, n = 13 vs 6 sections; with n this small, p values are descriptive.

**Results.** **IDH-mutant sections are less organized** (Fig. 1H–I): median 4.6% vs 23.2% structured (p = 0.031, rank-biserial r = 0.64), 77.3% vs 22.8% disorganized (p = 0.038), and mean coherence 0.125 vs 0.179 (p = 0.036, r = 0.62; all MPs: 0.137 vs 0.248, p = 0.058). Both groups remain far above the shuffled null (median z 33.8 vs 37.5, p = 0.28). **Across sections, hypoxia and organization go together** (Fig. 1J): the fraction of focus spots correlates with % structured over all 19 sections (Spearman ρ = 0.70, p = 8.2e-4); GBM sections with foci are a median 75.5% structured versus 9.4% without (p = 0.0016); and coherence of the Fig. 4B set, which excludes MES-Hyp, also tracks focus fraction within GBM (ρ = 0.62, p = 0.025). The one IDH-mutant section with foci (BWH23O, 6.6%) is the most structured IDH-mutant section (18.5%).

**Robustness.** Over 9 combinations of window radii ({3,5,8}, {5,8,11}, {8,11,15}) and quantile cut-off (0.3, 0.4, 0.5), pooled GBM % structured ranges from 27.2% to 63.5%, so the absolute "48%" is set mostly by the chosen 40% quantile; the ranking of sections is stable (Spearman ≥ 0.82 against the paper's setting) and GBM exceeds IDH-mutant in every setting (p = 0.017–0.039).

### Limitations

- **Small n.** 13 GBM sections from fewer patients (several sections per tumor; sections were treated as independent, as in the paper) and 6 IDH-mutant sections; the distance analysis rests on the 8 sections with foci.
- **Label confidence is a confound for B.** IDH-mutant spots fit the GBM programs less well (median top-minus-second score 0.23 vs 0.31, p = 0.0066), and label confidence tracks organization within each group (Spearman 0.64–0.79). Organized tissue produces confident labels, but noisy labels also lower coherence; these data cannot separate the two.
- **Association, not mechanism.** Part B is cross-sectional; tumors with hypoxia may differ in grade, sampling site or necrosis. Part A tests one specific form of long-range organization (decay of local coherence with distance); the paper's Fig. 4F used windows with ≥10% MES-Hyp, a different contrast.
- Hypoxia is inferred from expression; distances are within a 2-D section; the sensitivity gene set is ad hoc.

<div class="refs" markdown="1">

### References


[1] Greenwald AC, Galili Darnell N, Hoefflin R, et al. Integrative spatial analysis reveals a multi-layered organization of glioblastoma. *Cell* 187(10):2485–2501 (2024). doi:10.1016/j.cell.2024.03.029.

[2] Tirosh lab. Spatial_Glioma analysis code, Module 2 (spatial coherence and organizational zones). github.com/tiroshlab/Spatial_Glioma.

[3] Greenwald et al. Visium and CODEX data, Zenodo record 12624860. zenodo.org/records/12624860.

[4] Ravi VM, Will P, Kueckelhaus J, et al. Spatially resolved multi-omics deciphers bidirectional tumor-host interdependence in glioblastoma. *Cancer Cell* 40(6):639–655 (2022).

[5] Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol* 19:15 (2018).

[6] Palla G, Spitzer H, Klein M, et al. Squidpy: a scalable framework for spatial omics analysis. *Nat Methods* 19:171–178 (2022).

[7] Seabold S, Perktold J. statsmodels: econometric and statistical modeling with Python. *Proc. 9th Python in Science Conf.* (2010).

</div>

<div class="figpage" markdown="1">

## Figure 1

<img src="FIGURE_PAGE_SRC" alt="Figure 1, panels A to J">

<div class="caps" markdown="1">

**A** Spot labels (authors' 14 MPs, grouped into 7 display classes for legibility; all analyses use the 14 MPs) for a highly, a moderately and a poorly structured section.

**B** Zones for the same sections (this work, 13-section thresholds); % structured in each title.

**C** Mean number of the 6 hexagonal neighbors that share a spot's label, per section: observed (blue) vs. 100 shuffles of labels among the section's spots (grey bar, mean ± 2 SD).

**D** % structured per section, this work vs. the authors' zone file (13 sections; grey line = identity). ZH1007nec differs most, because of the 13- vs 26-section thresholds.

**E** Spatial coherence per MP (0 = shuffled, 1 = compact hexagon), mean ± SD across sections where the MP has ≥5% of spots; n sections in brackets (cf. paper Fig. 4C).

**F** Local coherence (radius 5, MES-Hyp left out) vs. distance to the nearest hypoxic focus (MES-Hyp score ≥ GBM 95th percentile). Grey: one line per section (n = 8 sections with foci); blue: mean ± SE across sections. Slope from a mixed model with section as random effect.

**G** As F, for the % of spots in structured zones.

**H** % structured per section, GBM vs IDH-mutant (independent labels, GBM thresholds); bar = median; two-sided Mann–Whitney, n = 13 vs 6 sections.

**I** As H, for mean MP coherence (Fig. 4B set, without MES-Hyp, Prolif-Metab, Neuron).

**J** % of spots in hypoxic foci vs. % structured, one point per section (n = 19); Spearman correlation.

</div>
</div>