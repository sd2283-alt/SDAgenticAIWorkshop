# Task brief for the coding agent: Greenwald et al. 2024 reproduction + extension

You are working in a GitHub Codespace (2 cores, ~8 GB RAM, ~15 GB disk). Produce a complete,
reproducible BME 6120 Project 4 submission. Work step by step, commit after each step, and
never commit anything under `data/`. Never invent numbers: every number in the report must
come from a file in `results/` that a script in this repo produced. If something fails,
record it honestly in `results/LOG.md` and in the report rather than hiding it.

Paper: Greenwald, Galili Darnell, Hoefflin et al. "Integrative spatial analysis reveals a
multi-layered organization of glioblastoma." Cell 187(10):2485-2501, 2024.
doi:10.1016/j.cell.2024.03.029. Authors' code: https://github.com/tiroshlab/Spatial_Glioma
(Module 2 = spatial coherence and organizational zones, Figs. 4A-C).

Deliverables (the course's requirements):
- `report/report.Rmd` -> `report/report.html` (or PDF): exactly 5 pages: Section 1 (2 pages,
  reproduce), Section 2 (2 pages, extend), 1 page holding ALL figures (multi-panel).
- `notebooks/analysis.ipynb` (R kernel) that compiles all results and figures by calling
  the scripts / reading `results/`.
- `scripts/` with numbered, runnable scripts; `README.md` explaining how to rerun
  everything from scratch, data download included.
- Record `sessionInfo()` to `results/sessionInfo.txt`.

## Step 0: environment and data
1. `bash setup/install_r.sh` (R 4.6 from Posit + Seurat etc.). Install any further packages you need.
2. `bash scripts/01_download_data.sh` (13 GBM Visium samples from Zenodo 12624860, md5-checked,
   into `data/visium/<sample>/outs`). Also run with `INCLUDE_IDHM=1` to get the IDH-mutant samples
   (Section 2 needs them).
3. `Rscript scripts/03_check_load.R`: fix the unpacking script if any sample fails to load.
4. `bash scripts/02_get_authors_inputs.sh` for the authors' spot labels (Inputs.zip, Google Drive).
   If Google Drive refuses it, note that and continue with the independent route below.
   Inspect `unzip -l /tmp/Inputs.zip` and also extract the metaprogram gene lists if present
   (look under `MP/`).

## Step 1 (Section 1): reproduce spatial coherence and organized vs. disorganized zones
Goal: reproduce the paper's finding that GBM consists of structured regions (spots surrounded by
spots of the same metaprogram/state) and disorganized regions, and the per-sample spatial coherence
values of Fig. 4A-C. The paper reports ~48% of spots in structured regions (preprint value; check
the published text).

1. Read `Module2_spatial_coherence_org_zones.R` from the authors' repo to learn the exact
   definition of spatial coherence and the window / zone procedure. Write your own clean
   implementation in `scripts/10_spatial_coherence.R` (do not just copy; cite their code).
2. Spot labels:
   - Preferred: the authors' spot-to-metaprogram assignments (`MP/mp_assign_124/`).
   - Fallback (if Inputs.zip is unavailable): score every spot on the paper's metaprogram gene
     lists (supplementary table of the paper, or `MP/` in Inputs.zip) with
     `Seurat::AddModuleScore` (or the Tirosh-lab scoring: mean expression minus a control gene set
     binned by average expression), and assign each spot its top-scoring program. If no MP list
     is obtainable, use the Neftel 2019 GBM state signatures (MES1, MES2, AC, OPC, NPC1, NPC2)
     plus hypoxia and normal-brain/immune/vascular markers, and say so clearly in the report.
   - If you have both, report the agreement (confusion matrix, % agreement) between your labels
     and theirs.
3. Compute per sample: spatial coherence score; observed vs. shuffled-label null (permute labels
   >=100 times, keep positions); % of spots in structured vs. disorganized zones.
4. Figures: (a) spatial maps of spot labels for 2-3 example samples; (b) a coherence map
   showing structured vs. disorganized zones for the same samples; (c) per-sample coherence,
   observed vs. null, compared with the paper's values where they are stated.
5. Save tables to `results/section1_*.csv`.

## Step 2 (Section 2): extensions (do A; do B if time allows)
A. Hypoxia as a long-range organizer. For each spot, compute a hypoxia score (e.g. the paper's
   hypoxia/MES-hypoxia program, or a standard hypoxia signature: VEGFA, ADM, NDRG1, BNIP3, CA9,
   PGK1, ERO1A, ...). Define hypoxic foci (top-scoring spots) and each spot's distance to the
   nearest focus. Test whether local coherence and state composition change with distance (bin the
   distance; fit a mixed model with sample as a random effect, e.g. `lme4::lmer`). Report effect
   sizes with n = 13 samples, not n = spots.
B. GBM vs. IDH-mutant glioma. Run the identical coherence pipeline on the IDH-mutant samples
   (6 usable; IDHm_BWH35A is empty) and compare per-sample coherence and % structured between the
   groups (Wilcoxon on per-sample values). The paper predicts IDH-mutant tumors are less
   organized because they lack hypoxia. Say plainly that n is small.
Optional robustness check: how % structured changes with window size / neighborhood radius.

Figures: distance-to-hypoxia curves (per sample + pooled); per-sample coherence GBM vs. IDHm.

## Step 3: report
- Write `report/report.Rmd` rendering to HTML (and PDF if `pagedown`/LaTeX works) with:
  Title, author placeholder `[NAME]`, a short intro (3-4 sentences), Section 1 (methods, results
  with exact numbers from `results/`, agreement with or deviation from the paper, and why),
  Section 2 (question, methods, results, limitations), and a single figure page with all panels
  (labeled A, B, C...) and a caption per panel. References: the paper, the authors' code, the
  Zenodo record, Seurat, and any signature sources.
- Keep strictly to 5 pages. Use plain, precise language. State the independent unit
  (tumor section) wherever you test anything. State what differs from the paper (R/Seurat
  versions, labels used, fallback choices).
- Finish with `results/LOG.md`: every step, what worked, what failed, run times.

When done, print a short summary of the key numbers and list any place where the human must
check or decide something.
