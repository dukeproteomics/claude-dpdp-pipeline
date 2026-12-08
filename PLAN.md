# Claude Proteomics Pipeline — Plan

Goal: move the shiny_DPDP workflow (https://github.com/gmw12/shiny_DPDP) to a Claude-driven
pipeline, one nav-menu step at a time. The deterministic R code stays in R; Claude runs
steps, reads the plots and summaries, suggests options, and the user decides.

## Layout
- `shiny_DPDP/` — clone of the Shiny app (source of the R logic; don't modify in place)
- `data/input/<project>/` — starting files (data report + sample description), one folder per project. Kept out of git.
  - `10658_triple_spike/` — three-species spike-in (known ratios); designs `_101926` (with SPQC), `_noSPQC`, `_noSPQC_mix`; raw + background exports, old `_MOD` files.
  - Exports replaced 2026-11-06: every current `_Report.tsv` has `EG.ApexRT` and run-wise `EG.Qvalue` (only the old 10658 `_MOD` files lack them).
  - `11431_IP/` — immunoprecipitation (new 2026-11-06); raw `_Report.tsv` + `_impute_background_Report.tsv`. Not run yet.
  - `11484_Tissue/` — tissue (new 2026-11-06); raw + `_impute_background_Report.tsv`. Not run yet.
  - `11485_phos/` — phospho, groups 1050 / DMSO / SPQC x3; raw `_Report.tsv` + `_ImputeBackground_Report.tsv`.
  - `11488/` — main test set (below); four Spectronaut exports (none / background / global / run-wise) + Shiny reference `.zip`.
  - `11502_BrainTissue/` — brain tissue (new 2026-11-06); raw + `_impute_background_Report.tsv`. Not run yet.
  - `11504_BioID/` — BioID proximity labeling (new 2026-11-06); raw + `_impute_background_Report.tsv`. Not run yet.
  - `11517_phos/` — phospho, WT/KO x 30/37 C + SPQC; raw `_Report.tsv` + `_ImputeBackground_Report.tsv`.
  - `11531_secretome/` — secretome (folder name, 2026-11-06), groups CreNeg/CrePos x Biotin/NoBiotin + SPQC (CrePos_Biotin x6, others x3);
    raw + `_ImputeBackground_Report.tsv`.
  - `11538_StemCells/` — stem cells, groups KD / NTC / SPQC x3; raw + `_ImputeBackground_Report.tsv`.
- `PLAN.md` — this file; update the status as each step is finished.
- `pipeline/` — `common.R`, `compare.R`, `steps/NN_<step>.R`
- `.claude/skills/dpdp-<step>/SKILL.md` — one skill per step
- `CLAUDE.md` — short orientation for new sessions

## How each step runs
1. Run: the step's CLI calls the existing `*_bg` R function with the chosen options.
2. Show: it saves the same plots as the app (PNG) plus `summary.json` with the key numbers.
3. Recommend: Claude reads the plots and summary and suggests options for the next step.
4. Decide: the user approves or changes them; every choice is logged.
State stays in the app's SQLite `.db` format, so a Claude run can be opened in Shiny.

## How each step is built
1. Read that step's Shiny code (options on screen, compute function, plots).
2. User explains how they choose options from the plots; this goes into the skill.
3. Build the CLI wrapper and `SKILL.md`.
4. Run on the test dataset and check it matches the Shiny output.
5. Move to the next step.

## Environment notes
- R 4.6.1. Packages live in the shared library `/home/R_Packages` (set in `~/.Renviron`
  and `/etc/R/Renviron.site`). Use plain `Rscript`, never `--vanilla`.
- Not installed: `rmotifx`, `PTMphinder` (Phos motif step only); `pca3d` is loaded from
  `shiny_DPDP/Packages/`.
- Duke cluster: later, after the local pipeline works (renv or an Apptainer image built
  from `gregwaitt/dpmsr_proteomics`).

## Test dataset (project 11488)
- Data: `data/input/11488/20261104_140253_11488_Enkbayar_103126_Report.tsv` (same as the original `20261031_081024_..._Report.tsv`, now removed)
  (Spectronaut precursor report, 131,975 precursors, 9 samples, EG.TotalQuantity)
- Design: `data/input/11488/11488_SampleList_110226.xlsx`
  (groups A ×3, B ×3, SPQC ×3; has a QC spike level column)
- Parameters findings: total intensity even (0.91–1.20× median, B_1 highest). Histogram is a single peak
  with no noise shoulder. Group A has more missing values (A total_na 32,753 vs about 19.5–20k)
  with normal intensity, so fewer IDs rather than low load.
- Path: precursor → protein
- Load check (2026-11-03): detected SP / precursor / short format, no PTM → Protein output.
  All 9 design IDs match the data columns in Raw_Order. 7,245 protein groups (7,218 mouse;
  a few human, bovine, yeast, pig: contaminants or spike-in?). 99,941 peptides; no duplicate
  precursor IDs. Missing values: A_2 and A_3 about 12k vs about 6.5–9k for the other samples.
  Look at this in TIC and QC.
- Note: the app's ID check strips `_N` suffixes, so SPQC_1/2/3 all match `154038` and can't
  catch an SPQC order swap.
- Shiny reference run: `data/reference_shiny/11488_110226.db` (unzipped from `data/input/11488/11488_110226.zip`).
  Full run through Stats (B_v_A). Its `params` table records the user's choices at each step.
- Claude run: `data/11488_110326/` (prefix `11488_110326`; folder deleted 2026-11-05 at the user's request; re-run from the inputs if needed)
- User confirmed: yeast = spike-in; SPQC = pooled QC (order within SPQC doesn't matter).
- Spike-ins: bovine casein P02662/P02663 at design `QC Spike Level` (varies); yeast ADH P00330/P00331 at the same level in all samples.
- QC finding: casein is high only in A_2 (about 20x the others); B_1/B_3 (level 2) are at background; SPQC is about A_2/5.
  ADH1 CV 4.3% before normalization, 10.2% after SL+TMM (B_1 lowest).
- Stats B_v_A: 221 Up/Down (133/88) by raw p (checkbox_filter_adjpval off); 0 pass FDR (min adj p 0.104).
  57 of the 221 have |FC| >= 10, mostly detected in B and imputed in A. PCA: PC1 separates A from B; SPQC tight in the
  centre; A_2 sits next to A_3 (not a proteome outlier); B samples spread out (B_3 near the centre/SPQC).

## Steps (precursor → protein path first)
| # | Step | Status |
|---|------|--------|
| 0 | Sample sheet (pipeline only) | done 2026-12-08: `00_samplesheet.R`, `samplesheet.R`, skill `dpdp-samplesheet`; draft from the PAMLIMS export + run names, editable page |
| 1 | Load | done 2026-11-03: `pipeline/steps/01_load.R`, skill `dpdp-load`; matches Shiny ref |
| 2 | TIC | skipped for now (needs raw files; the reference run didn't use it) |
| 3 | Parameters | done 2026-11-03: `03_parameters.R`, skill `dpdp-parameters`; matches Shiny ref (except random colors) |
| 4 | Noise | done 2026-11-03: `04_noise.R`, skill `dpdp-noise`. **Human decision step.** User chose none; matches Shiny ref |
| 5 | Filter | done 2026-11-03: `05_filter.R`, skill `dpdp-filter`; ref settings via `--settings_from`; matches Shiny ref (127,756 precursors / 7,155 proteins) |
| 6 | Normalize | done 2026-11-03: `06_normalize.R`, skill `dpdp-normalize`; sltmm (SL now, TMM after impute); matches Shiny ref |
| 7 | Impute | done 2026-11-03: `07_impute.R`, skill `dpdp-impute`; duke, bottom_x 2; TMM applied here for sltmm; matches Shiny ref |
| 8 | Rollup | done 2026-11-03: `08_rollup.R`, skill `dpdp-rollup`; iq_maxlfq + scale; also runs QC CV stats like the app; matches Shiny ref |
| 9 | QC | done 2026-11-03: `09_qc.R`, skill `dpdp-qc`; casein spike by level + ADH per sample. casein deviates from the design (sample problem, per user) |
| 10 | Stats (Setup, Comparisons, Graphs, Data, Protein Plots) | Setup/Comparisons/Graphs done 2026-11-03: `10_stats.R`, `10b_stats_graphs.R`, skill `dpdp-stats`; matches Shiny ref. Excel + Protein Plots done: `10c_stats_output.R` (own protein plot prep, app version broken for group 'A') |
| 11 | Pathway (Wiki, GO Profile/Analysis/Volcano, STRING, STRING Enrich) | skipped for now (user choice 2026-11-03) |
| 12 | Phos (Setup, Motif), PTM datasets only | not applicable to 11488 (no PTM) |
| 13 | Report | skipped for now (user choice 2026-11-04); requirements kept below for later |

Later: other data types (protein, peptide, phospho), then the Duke cluster.

## Reference run choices (from its params table), for later steps
noise_type=none · filter: min_measured_all=2, x_percent 50, misaligned 51 (dataset), precursor_quality on,
spqc_ratio on · norm_exclude description `trypsin|keratin|casein` · norm_type=sltmm · impute=duke ·
rollup=iq_maxlfq (maxlfq_scale on) · stats: B_v_A, fdr adj p<0.05, FC 1.5, missing_factor 0.6, peptide_refilter on

## Packaging for other analysts (agreed 2026-11-04)
- Claude Code plugin (skills + step scripts + review template), shared from a private repo; app commit and R packages pinned
  (renv); the same setup later becomes the Apptainer image for the cluster.
- Each step builds a self-contained review page `data/<prefix>/review/<step>.html` (graphs embedded, interactive parts inline),
  plus `review/index.html` with all pages and the decision log. Claude asks each decision as a multiple-choice question
  (AskUserQuestion); the decision is logged to `decisions.jsonl` with `--analyst` and `--note`.
- **Done 2026-11-04:** review pages for every built step (01, 03-10): `pipeline/review.R` (shared page code), `pipeline/reviews/NN_<step>.R`,
  `pipeline/review_page.R` (rebuild any page), `pipeline/accept.R` (accept 01/03). Decision steps refuse `apply` without
  `--decided_by=user` and record `--analyst`/`--note`; QC and Stats have `--action=accept`. `08_rollup.R` and `10_stats.R` now
  need `--action`. Skill `dpdp-run` covers start to end.
- **Plugin:** `tools/build_plugin.sh` builds `dist/dpdp-marketplace/` (marketplace + plugin `dpdp`: 10 skills, pipeline, hook) from
  `pipeline/`, `.claude/skills/dpdp-*` and `tools/plugin_src/`. Validated with `claude plugin validate`, and installed + run in a scratch
  HOME. Hook `require_answer.py` blocks a second `--decided_by=user` command without an analyst answer in between.
  The hook is only active where the plugin is installed (not in this project's own settings).
- **Packaging is paused (user, 2026-11-04):** the plugin, hook and lockfile exist, but are parked until the pipeline covers more
  sample/project types and the user has tested it. Don't extend them unprompted.
- Was open for packaging: author/owner name and a LICENSE (needed only for the public plugin directory), where to host the
  marketplace (a private Duke git repo), then the Apptainer image for the cluster.
- **renv lockfile done 2026-11-04:** `tools/renv/renv.lock` (363 packages, R 4.6.1, Bioc 3.23), `tools/renv/snapshot.R` to regenerate,
  `tools/renv/README.md` (restore steps, Ubuntu system libraries). Copied into the plugin as `renv/`. Partial restore tested.
  Not locked: rmotifx, PTMphinder (Phos only, not installed).

## Editable options panel on review pages (decided 2026-11-09; Filter and Parameters built 2026-11-09, Noise 2026-11-13)
- The step's options panel becomes the form, like the Shiny app: **every option** shown and editable (no "Advanced" split; options
  get retired over time instead). Fields that don't apply are greyed with the reason; changed-from-default fields are marked;
  Reset to defaults. The top box keeps status, next step and a note; a free-text box stays for anything the form can't say.
- **Apply only after Preview:** editing a field disables Apply until "Preview with these settings" has rebuilt the page, so the
  graphs always match what is applied.
- One option list per step (name, type, allowed values, default, meaning, when it applies), used by both the step script's
  validation and the page form; Claude runs the step with the sent settings (no choice->command table). One decision per answer
  stays. Finished steps show their settings read-only.
- Order: Filter first (settles the layout), then Noise, Impute, Rollup, Normalize (method + subset rule), Stats (needs a
  comparison builder). Load stays accept/fix. Parameters added (user, 2026-11-09).
- The user's aim: not just replicate the Shiny app but improve on it; better ways are welcome as we go.
- **Filter built:** `pipeline/options.R` (opt/opt_section, opts_spec, opts_validate, page_args for `--from_page`, apply_settings,
  options_form + OPTIONS_JS/CSS), `pipeline/options/05_filter.R` (the app's 18 options; labels from ui.R; the quality
  method option was removed 2026-11-09, profile only).
  Page choices: `preview` / `apply` from the panel, `other` (free text) in the top box. A preview archives the page request
  (`decisions_done/*_preview.json`), so the buttons free up. The hook doesn't count a `preview` request as an answer for apply.
  Tested on a throwaway 11504 run (zz_opt, deleted): headless-Chrome clicks (edit -> Apply off + marked, Preview sends all 19
  values), preview/apply from the page, apply with a different value refused, apply without a new preview refused.
- **Parameters built:** `pipeline/options/03_parameters.R`. Options that never apply to the data source are hidden (`hide`), as
  the app hides them: peptide_select and use_isoform (Proteome Discoverer only), multi_tmt (TMT only); the page lists them as not
  shown. `depends` can name a value: ptm needs `data_output=Peptide`; ptm_grep / ptm_local need ptm; ptm is disabled when the
  report has no EG.PTMProbabilities; Primary is disabled when no group has a `_`. Buttons: **Run with these settings** (re-runs
  the step, choice `preview`) and **Accept these settings** (`accept.R --from_page`, choice `apply`; refused when it differs from
  the last run). The step refuses to re-run when later steps exist (`--force` overrides).
  - User notes: Peptide output is also for sets that are not phospho-enriched; primary_group gives more choices for Stats groups.
  - **Primary fixes:** Stats checked comparisons against sample_groups (the pooled names under Primary); the app uses the full
    design groups (`unique_groups`), so Step 10 now does too. And the app's sort check (check_design_sort) passes a sheet whose
    groups are split (A_1 A_1 B_1 B_1 A_2 A_2 under Primary), so sample_groups start..end covered the wrong samples. Step 3 now
    sorts the design by group when a group is not one block (sheet order kept, SPQC last); columns follow Raw_Order.
  - Tested on throwaway runs (deleted): 11531 secretome Primary + Peptide output without PTM, Load to Stats (CreNeg = CreNeg_Biotin
    + CreNeg_NoBiotin after the sort; CrePos_Biotin v CreNeg_Biotin used samples 7-12 v 1-3); 11517 phospho defaults (Peptide + PTM);
    headless-Chrome clicks on the page; accept refusals (different value, a `preview` request, chat accept with a different value).
- **Noise built (2026-11-13):** `pipeline/options/04_noise.R` (noise_type, noise_baseline_value [fixed], noise_keep [fixed or
  dynamic: `depends = "noise_type!=none"`], noise_keep_value greyed: not used). `--action=preview` (old name `inflection`)
  recalculates the inflection and the counts at the baseline and saves the settings; apply takes the preview's settings. The
  reproducibility panel's **Use as fixed baseline** fills the panel (`window.dpdpSetOption`). Options not in use (greyed) are no
  longer compared at apply or counted as changes since the preview. Tested on a throwaway 11504 run (deleted): page clicks
  (dynamic -> Use as fixed baseline 32 -> noise_keep -> Preview), preview/apply from the page, a changed baseline refused, apply
  twice refused, none with a greyed noise_keep accepted, Filter's noise_keep restore after it (41,582 values put back).
  - **No preview needed for none** (user, 2026-11-13): an option list can name settings with nothing to preview
    (`attr(sections, "no_preview")`; Noise: noise_type = none). Apply is on for them on the page and the script applies them
    without a preview when they are given explicitly; a bare apply still uses the last preview. Tested (zz_np, deleted): apply
    none with no preview (chat and page, on an old-style summary without settings), fixed without a preview refused, bare apply
    after a dynamic preview applied dynamic.

## Pathway step 1 of the improvements: GSEA, publication charts, overview (user, 2026-11-13)
- GSEA in 11_pathway.R: fgseaMultilevel on sign(FC) x -log10(p) of every tested protein; gene sets from STRING's per-species
  annotation file (`string_terms()`, cached in <data>/.dpdp_cache; same categories as ORA, no KEGG), 10-500 tested proteins.
  11517: 25-167 sets at FDR 0.05 per comparison, ~10 s each; Excel sheet C<n> GSEA.
- Page: ORA top-terms chart (diverging bars Up / Down or dot plot), GSEA NES bars + table + running-score plot, overview dot plot
  across comparisons (ORA or GSEA). Checked in headless Chrome (screens of every chart).
- Next (steps 2-3): topGO weight01 GO with GOSemSim grouping; term drill-down (volcano, heatmap); GO slim profile.

## Pathway step 2: GO with the hierarchy (topGO weight01) and grouping (GOSemSim) (user, 2026-11-13)
- 11_pathway.R: topGO weight01 + classic Fisher per comparison x Up/Down x BP/MF/CC, background = tested proteins with GO
  annotation (STRING species file), weight01 p <= 0.01; GOSemSim Wang similarity (godata without an OrgDb), average-linkage groups
  at 1 - 0.7; Excel sheet C<n> GO topGO. ~1 min more for 11517 (4 comparisons).
- Page: GO section (ontology, Up/Down, groups table with expand, bars or treemap, click -> network highlight + proteins); GO in the
  overview. 11517 KO_37_v_KO_30: Down BP 7 terms (STRING ORA 34), Up groups signal transduction + stress-activated MAPK cascade.

## Pathway step 3: term drill-down and GO slim profile (user, 2026-11-13)
- Annotation files now match the API version (protein.enrichment.terms.v12.5, was v12.0: STRING cluster ids renumbered, term sizes
  off). This changed GSEA / topGO on 11517 (KO_37_v_KO_30 BP topGO: Up 9, Down 9 terms).
- 11_pathway.R writes review/11_pathway_drill_<n>.json.gz per comparison: tested proteins (one per accession; phospho = most significant
  site), log2 values of the comparison samples (N, D, SPQC; base table rows), members among the tested proteins of every ORA / GSEA
  term (STRING file as is, plus STRING's own hits; < 90% of hits in the file -> hits only, "partial", e.g. KEGG) and of every topGO /
  slim term (GO with ancestors from GO.db, go_terms). GO slim: GO Consortium generic slim (cached .dpdp_cache/goslim_generic.obo);
  share of annotated tested / Up / Down per category, Fisher (greater) Up or Down v tested, BH per ontology; Excel C<n> GO slim.
- Page: GO slim section (ontology, order, bars tested / Up / Down %, * FDR <= 0.05, table); Term drill-down section (any click on an
  ORA, GSEA, GO or slim term or a network cluster): volcano with the term members (20 smallest p named), heatmap (z-score or log2,
  hits only / 50 / 100 / 300 smallest p, ordered by FC, group labels), member table with Explore links.
- Tested on 11517 (phospho) and 10658 (protein, human; 7m51s with the first human file download) in headless Chrome.
- Downloads (user: every table and chart): COMMON_JS adds "Data (CSV)" to every chart toolbar (heatmap matrix, treemap tree, points with
  axis titles and trace.meta.cd names; gd.dpdpData overrides) and dpdpCsvButton for tables; Pathway: all 7 tables (full content), the
  network and drill-down volcano overrides; Excel workbook link via the new read-only `<run>/files/<folder>/<file>.xlsx` route in both
  servers (real path must stay inside the run). Fixed: Plotly own camera button was not removed (the line was inside a comment).
- Same on Stats (comparisons, before/after, significant list in full, samples, protein plot values; volcano and heatmap data;
  Excel links in Output files) and Phospho (summary, all kinases, motifs, all filtered sites; Excel link). dpdpTableData: CSV of a
  static table as shown.

## Step 12 Phospho: Kinase Library, logos, motif-x (user, 2026-11-13; UniProt sequences, kinase-library installed)
- `pipeline/phospho_motifs.R` (UniProt FASTA by accession, cached; site table from Protein_PTM_Loc + Local2; 15-mer windows checked
  against the residue; pLogo-style logo; motif-x re-implemented), `pipeline/kinase_library_run.py` (kinase-library 1.8: percentile rank
  top 15, DiffPhosData Up / Down v unchanged sites, Fisher BH; per-site top 3), options / step / page / skill `dpdp-phospho`.
  Python: DPDP_KL_PYTHON, /srv/dpdp/venv (install.sh now installs kinase-library), or the dev `.venv-kl/` (gitignored).
  Site tables in review/12_phospho_sites_<n>.json.gz (page 4 MB instead of 31 MB).
- Tested on 11517 (Cryptococcus phospho, ~35k sites per comparison, 99.9% windows matched, ~1.5 min): 37 C Up = p38 / JNK / ERK
  (adj p ~1e-22; logo P at +1; motif-x sP, tP), Down = CK2 / GRK (s..E, sD); page clicks; accept.
- Next: per-site windows and kinases in the Explore tab; KSEA / PTM-SEA for human and mouse (PhosphoSitePlus) later.

## Step 11 Pathway: STRING over-representation and network (user, 2026-11-13; STRING website OK; ORA + network first)
- `pipeline/string_api.R` (STRING API at the version's stable address, chunked id mapping, enrichment with a custom background,
  network, link; organism from "org=" / "OS="), `pipeline/options/11_pathway.R`, `pipeline/steps/11_pathway.R`, `pipeline/reviews/11_pathway.R`,
  skill `dpdp-pathway`. Up and Down separately against the proteins tested in the comparison; other species / flagged left out;
  Peptide output collapsed to proteins. Network of the hits (max 300 by p), Louvain clusters, each 5+ cluster enriched; layout of
  the connected proteins, the others in a grid (hidden by default); names from the data when STRING has only a UniProt code.
  Excel Pathway/Pathway_STRING_<norm>.xlsx; Run / Accept (accept = the last run's settings). In STEP_ORDER (out of date after Stats).
- Tested: 10658 triple-spike (human constant: nothing enriched, as it should be), 11517 phospho Cryptococcus (3,546 proteins mapped,
  4-60 terms per direction, 7-9 clusters), page clicks (comparison, Up/Down, term -> highlight + members, cluster), accept refused
  with a changed setting. ~1-1.5 min per run (mapping cached).
- Next: ranked analysis (GSEA), grouping of redundant terms, term drill-down (volcano, heatmap).

## Sample and column names as written (user, 2026-11-13)
- RSQLite::dbReadTable() cleans names on every read (make.names: "55Ex 152025 Normalized" -> "X55Ex.152025.Normalized"; also spaces
  -> dots for every run); the app depends on it internally. `display_names()` (common.R) maps names made from the design (headers,
  labels, IDs, groups, group CVs) or a comparison back to the original; other names only lose an "X" before a leading digit.
  Used for the Excel workbook (10c rewrites the header rows of every sheet: test_project 46 names, 10658 81) and the Explore table.

## Protein plots and the Explore tab (user, 2026-11-13)
- The Stats page's top-hit protein plots never drew for Protein output: the script read the (missing) peptide sequence of a protein
  row and stopped. Fixed; runs whose 10c output predates the sample list skip the section (re-run 10c).
- New Step 10e (`steps/10e_explore.R`, page `reviews/10e_explore.R`): search any protein / peptide and plot it (value per sample;
  its peptides mean +- SD per group, log2 or z-score = the app's Peptide Plot), for a comparison (+ pool) or all samples, with the
  calls in every comparison. Data in `review/10e_explore_data.json.gz` (served with Content-Encoding gzip by both servers; 10658:
  15,114 proteins / 231,445 peptides = 9.4 MB, 11517: 6.3 MB, test_project: 3.8 MB), built in ~4 s. In the replay (redo) after
  10b/10c. Tested in headless Chrome on 10658 (ADH1), 11517 (phospho sites) and test_project (Actb).
- Then (user): plots stacked full width; the comparison's full table (its Excel sheet: the _final table without _FC2), one file per
  comparison, filter / Up/Down only / sort / pages / CSV, row click plots it. Tested on 10658 (14,998 rows, 21 columns) and 11517
  (73,675 peptide rows, 31 columns).

## Chart downloads (user, 2026-11-13)
- Every Plotly chart on every page (COMMON_JS in review.R wraps Plotly.newPlot / react): "PNG (email/slides)" at 3x (~300 dpi at a
  normal width) and "SVG (report)" instead of the camera; the toolbar shows on hover on every chart (also those that had it off).
  The file: white background and dark text (also from dark mode), the chart heading plus its menu choices (e.g. the volcano's
  comparison, p type, cutoff) and the run as title, the chart as on screen; name <run>_<step>_<title>.png/.svg.
- Checked: volcano (3414 x 1680 PNG, SVG), Noise inflection plot exported from dark mode, buttons on all charts of Noise and Filter.
  Also fixed a script error on Stats pages without sample graphs (pset missing).

## Stats extra columns checked (2026-11-13, throwaway 11531 run, perseus + iq_maxlfq)
- Cohen's d: matches effsize::cohen.d (unpooled, Hedges) exactly; Hedges shrinks |d| x0.80 at 3 v 3, x0.89 at 6 v 3; sign = FC sign.
  On raw intensities (app), not log2 like the t-test: rank cor 0.94 with log2 d. Unpaired even with pair_comp.
- limma p: identical to an independent limma fit on log2 (unpaired).
- pair_comp: paired t-test on log2 and mean of per-pair ratios, pairs by sheet order (152798~152545, ...); calls 52/9 -> 115/12 on
  3 v 3. The app crashed with unequal sides (6 v 3: "undefined columns selected"): now refused at preview (step and page), and the
  page lists the pairs. All four columns reach the Excel sheets.
- **Then corrected (user: "statistically and programmatically correct"):** the pipeline computes Cohen's d and the limma p itself
  (refilter_flags.R stat_calc_norefilter_bg; the app's are switched off for stat_add): d on log2 with the pooled SD (Hedges J), paired
  d_z; limma p on log2, paired with the pair as a blocking factor. Verified: Hedges g = effsize(log2, pooled, hedges) to rounding,
  limma p = independent lmFit/eBayes (rel diff 5e-7), paired d_z = t / sqrt(n), paired limma = ~ pair + group.
- **PCA with the pool:** every comparison's sample set in 10b (PCA, distance, heatmap, totals) includes the SPQC samples; "all
  samples" only when it adds samples. Checked on the page: the pool sits tightly between the groups.

## Fixes from note.md (test_project web session, 2026-11-13)
1. Group names starting with a digit (51C, 55Ex): the app's stats tables get R-style names (`X55Ex_v_51C_FC`, also sample and CV
   columns), the pipeline looked up `55Ex_v_51C_FC` and Stats failed. `comp_col()` / `comp_get()` (common.R) apply make.names when
   writing (refilter flags, limpa) and reading (10_stats summary, 10c, Stats page); unchanged for normal names. Tested 11504 to Stats
   twice (perseus + iq_maxlfq as test_project; limpa): every comparison column X-prefixed, volcano data, Excel.
2. "Something else" as the only choice: shown as "Ask Claude something", Send off until there is text (also when picked elsewhere).
3. wait_decision.py sets aside requests no step command records (other, plots, fix, stop) once read (decisions.jsonl step
   "request"), so the next wait doesn't return the same one.
4. Web app session start: a waiting page decision of the user's runs is passed to Claude as its first message; web-mode CLAUDE.md
   and dpdp-run say to check pending_decision.json after a restart.

## Stats options panel with a comparison builder (user, 2026-11-13)
- `pipeline/options/10_stats.R`: every Stats option (Comparisons, SPQC group, normalization, significance, refilter flags, filters,
  extra columns, report; peptide_refilter hidden: retired). Option type `comparisons` ("N1,N2|D;..."): the panel draws rows of
  numerator v denominator dropdown checklists (user: buttons for every group clutter large sets; search when > 8 groups; pooling =
  several on a side), Swap, Remove, + Add comparison, + Every pair (> 2 groups; asks first above 10). Tested on a 14-group mock.
  Default: second group v first. Apply only after preview; the panel stays editable on the results page until they are accepted.
- Dropped the pipeline's 31-character stop on comparison names: the app's Excel writer already cuts sheet names to 31 and each
  starts with "Table<n> ", so they stay unique (11531's CrePos_NoBiotin_v_CreNeg_NoBiotin is 33).
- Tested on a throwaway 11531 run (zz_st, deleted): page clicks (Swap, Every pair = 6, a pooled row 9 v 6 samples, Remove, incomplete
  row blocks Preview), preview/apply from the page, a different comparison at apply refused, swapped comparison mirrors the calls
  (14 up / 539 down -> 539 / 14), Excel with shortened sheet names; finished runs' pages show their comparisons read-only.

## Go straight to the next step (user, 2026-11-13)
- Once a step's decision is applied, Claude runs the next step's preview right away (dpdp-run, CLAUDE.md, web-mode CLAUDE.md);
  it stops only for a stop condition or warning, or when the analyst asked to pause. The analyst goes back by clicking a step.
- Web app Follow Claude: moves the panel when the newest page of one of *my* runs is a different step than at the last poll
  (the next step's page appeared). Clicking a step no longer turns Follow off, and rebuilding the same page doesn't move it.
  Tested on a dev copy with a stub terminal: new page -> moves; click back -> stays; same page rebuilt -> stays; next new page -> moves.
- Done pages say "Claude goes straight on to it ... click a step above to come back here".

## Going back to an earlier step (user, 2026-11-13: in place with a backup; default: redo the rest automatically)
- `pipeline/revisit.R` (Change this step / Keep what I had), `pipeline/replay.R` (redo the later steps with the earlier settings),
  `pipeline/redo.R` (the commands per step: preview + apply with `--settings_from=<backup .db>`; QC with the earlier accessions and
  flags; Stats + 10b/10c, never accepted automatically). `review.R`: STEP_ORDER, `stale_steps()` (a step is out of date when an earlier
  step was decided or re-run after it), `review/state.json` (servers: banner, step bar), page choices `revisit`, `cancel_revisit`,
  `accept_rest`. Hook: `replay.R` allowed when `revisit.json` is open with mode auto. One backup per run (dropped at the next change).
- Tested on a throwaway 11531 run Load to Stats (zz_rv, deleted): Filter x% 50 -> 75, auto redo of 06-10 with identical settings (Stats
  down calls 539 -> 301, shown before/after); Noise in step mode from the page (Change this step, out-of-date banner, Accept the rest
  from the Filter page, redo incl. 10b); Keep what I had while open and after an auto redo from the Stats page (db byte-identical);
  Parameters -> Primary, auto redo 04-10; Impute -> perseus: redo stopped at Rollup (limpa no longer fits), change kept open.

## Web app for other users (decided 2026-11-06)
- Users won't SSH; they have the Shiny/RStudio bookmark. The user wants an app-like page, not RStudio.
- No central API key (Duke has no contact for it), and Remote Control is off by Duke's policy (tested: "disabled by your
  organization's policy"). So: **official Claude Code in a browser terminal**, each user on their own Linux account and own
  Duke Claude login. That is the same as RStudio's Terminal tab, so it is allowed; an Agent SDK app with claude.ai logins is not.
- Built `web/`: `server.py` (aiohttp; PAM login, group `rstudio-users`; one PTY per user running `session_start.sh` as that user;
  review pages + decisions in the review-server format; upload to `<data>/input/<name>/`), `static/` (page, xterm.js 6),
  `install.sh` (sudo: `/srv/dpdp/{data,web,dpdp-marketplace,shiny_DPDP,venv}`, PAM file, self-signed cert, Apache `/dpdp/`
  on 80->443, systemd `dpdp-web`). User choices: shared run folder, upload in the page, HTTPS self-signed.
- Review pages now call the API relative to the page (`API` in `review.R`), so they work under the review server and the web
  app; the web app also rewrites old pages. In the web app the analyst is the logged-in user (the page field is read-only).
- Tested in `--dev` mode (as user, one-time login link): login/401, runs list, pages with token, status, decision file (analyst
  from the login, not the body), upload (names cleaned), path traversal 404, bad websocket origin 403, terminal runs Claude
  Code (trust prompt shown), reattach, Restart Claude. Not tested yet: `install.sh` (needs sudo), PAM password login, Apache.

## Spectronaut imputation path (discussion 2026-11-04, next major piece of work)
- The lab finds Spectronaut's imputation gives better data quality than the app's duke/bottom-X. Plan: use Spectronaut's filled
  values (not replicate them) and track which values were measured vs filled.
- Spectronaut options: **background signal** (signal extracted at the expected RT/m/z in runs where the precursor wasn't identified;
  not imputation, so `EG.IsImputed` is False for these, confirmed by the user), **global** and **run-wise** imputation (random draws from
  low-abundance signals of the experiment / the run; these do set `EG.IsImputed`, per the user).
- Tracking: global/run-wise -> `EG.IsImputed`; background -> per-run `EG.Qvalue` (identified = q <= 0.01). Check the q-value rule once
  against a paired export of the same analysis with no imputation and q-value filtering (filled = present in A, empty in B).
- Order: factors from identified values only, applied to all values, so "impute first, normalize second" is safe. Check whether
  Spectronaut cross-run normalization was on (11488 looks un-normalized: medians 9.53-9.91, totals 0.91-1.20x) to avoid normalizing twice.
- Pipeline changes: Load reads quantity + IsImputed/Qvalue per run and stores a measured/filled mask; Noise mostly redundant
  (q-value is the noise criterion); Filter and Stats (missing factor, Detected_Imputed, one-group-only) use the mask; Impute skipped.
- Then compare on 11488: app imputation vs Spectronaut background / global / run-wise, scored by SPQC CV, ADH CV, casein level
  agreement, one-group-only calls and the p-value histogram.
- **Exports received 2026-11-04** (data/input/11488, no Spectronaut normalization): `..._Report.tsv` (no imputation; identical to the original
  11488 report), `_background_`, `_impute_global_`, `_impute_runwise_`. Same 131,975 precursors and run order in all four.
- Findings:
  - `EG.IsImputed` (revisited after the user's pushback): TRUE for all 72,232 filled values and also for 79,547 measured values whose
    quantity is unchanged. Those flagged-but-measured values are **not random**: flag rate rises with run q-value (2% -> 21%) and falls with
    intensity (40% below log2 4, 0.1% above 12); they sit at their precursor's own level (median -0.06 log2) but are noisier (IQR +/-0.5 vs
    +/-0.2). The flag is set run by run, not per peptide or protein. Best explanation: Spectronaut treats them as not fully meeting its
    quantification/FDR criteria (weak or partial peaks) and flags them, but keeps the measured precursor quantity. Untested guesses: a
    fragment-level fill, or a protein-level use. The q-values and RTs are identical in all four exports.
  - Why identified values (q <= 0.01) are blanked in the no-imputation export (13,573): ~15% are protein-group x run combinations where the
    whole protein group is blanked (1,499 of 2,256 such combinations still had an identified precursor, so likely a run-wise protein FDR
    cutoff). The other ~11,500 need another rule (candidates: precursor PEP cutoff, minimum fragments for quantification).
  - Background can't fill 3,956 gaps although RT and q exist for 3,943 of them: no usable signal at the expected position.
  - **Mask for the pipeline: filled = empty in the no-imputation export (exact). Keep `EG.IsImputed` as a second flag for "weak measured value".**
  - **User requirement (2026-11-04): one Spectronaut analysis, one TSV.** Single-export rules (script 13): `q > 0.01 (or no q)` finds 81% of
    fills with zero measured values misclassified; the other 13,573 fills (identified, q <= 0.01, but blanked by Spectronaut) can't be told
    apart from flagged measured values in a global/run-wise export (2% false calls if the fill range is used). In a background export those
    13,573 hold real extracted signal (median 0.58 log2 below the precursor's level, between measured and q > 0.01 fills).
  - To settle the rest: Spectronaut analysis settings (identification cutoffs incl. PEP and run-wise protein q; quantification filtering,
    minimum fragments, interference correction), per-run EG.PEP, per-run PG.Quantity in the none vs global exports, fragment-level columns
    for a subset.
  - Global: uniform on log2 between the ~1.5th and ~9th percentile of all measured values (4.43-6.58), the same in every run.
    Run-wise: the same rule per run (1.48-1.54% / 8.98-9.19%). Fills are unrelated to the precursor (cor 0.00). **Replicable.**
  - Background: fills 68,289 of 72,245 gaps (3,956 stay empty); median log2 6.3 (measured 9.6); **correlates with the precursor's level in
    its measured runs (r = 0.69)**, about 0.84 log2 below it. It needs the raw chromatograms, so **not replicable**: import it.
  - 46% of gaps (33,022) have both other group replicates measured (missing at random). Global puts these a median 1.95 log2 below the
    group mean (49% more than 4x below); background a median 0.87 below (24%). SPQC precursors missing 1 of 3 injections: median CV after
    filling 52% background vs 71% global/run-wise (fully measured: 15%).
  - The app's bottom-X 2% fills lower (min to 2nd percentile, log2 0-4.7) than Spectronaut (1.5-9%); duke fills missing-at-random gaps
    near the group mean, which Spectronaut's global/run-wise don't do.

## Decision: how to tell measured from filled in a Spectronaut export (user, 2026-11-04)
One Spectronaut analysis, one TSV, with per-run `EG.TotalQuantity`, `EG.Qvalue` and `EG.IsImputed`.
- **Background signal export:** filled = `EG.Qvalue > 0.01` (or no q-value). Values with q <= 0.01 count as measured (this includes the
  identified-but-blanked ones, which hold real extracted signal). Gaps with no value at all are still missing and the pipeline fills them.
- ~~Global or run-wise imputation export: filled = EG.IsImputed~~ **Dropped (user, 2026-11-04):** the flag has false positives (it marks
  79,547 measured, unchanged values in 11488, some strong and well identified), and rule-bending workarounds aren't acceptable.
  **Accepted inputs: background-signal exports, or raw exports (no background, no imputation). For raw input the pipeline imputes, with
  several improved, best-practice methods to choose from (to be designed and tested).**
- No-imputation exports keep working as now (empty = missing; the app's imputation step fills them).
- **Built in Load (2026-11-04):** `pipeline/spectronaut.R::sp_detect_fill()`; Load refuses imputed exports (IsImputed True), reads the type
  from run-wise q-values, needs `--sp_fill=raw` when there are none (background without q refused), writes `precursor_fill` + param
  `sp_fill_mode`. 11488: raw 0 filled / 72,245 empty; background 55,705 filled / 3,956 empty; global and run-wise refused (151,779 flagged).
  Triple-spike `_MOD` exports have no q-values (raw loads with `--sp_fill=raw`; the background one can't be loaded).
- **Steps 3-7 use the mask (built 2026-11-04, `pipeline/background.R`; user rule: background = signal, not identification):**
  Step 3 moves background values out of `precursor_start` (kept in `precursor_start_bg`), so Parameters, Noise and Filter see measured
  values only; Step 5 puts them back for precursors that pass (not where the misaligned filter blanked, not below the noise baseline
  unless noise_keep); Step 6 builds the factor subset from `precursor_filter_measured` and allows only sl/tmm/sltmm on background runs;
  Step 7 imputes only empty values and writes `precursor_missing`/`protein_missing` with background = not detected (stats missing factor).
- **sltmm, all runs:** the app computes TMM after imputation on the imputed table; the pipeline now computes it from measured values
  (Step 7, `tmm_measured_factors`). 11488 raw: factors differ by up to 1.14%; triple-spike background: 3.83%.
- Tested end to end on the new triple-spike background export (10658, 15 runs, no SPQC): all steps ran, measured and background values
  only rescaled, only empty values imputed. Normalize on human only for this design (`--norm_include=description
  --norm_include_grep="org=Homo sapiens$"`): SL on all proteins pushes human E45/E5 to +0.67 log2 because total signal isn't constant.
- **No SPQC:** Stats defaults to no pool (`comp_spqc=0`) when there's no SPQC group; Noise/QC/07b already handle it. A one-sample group
  breaks the app's filter (Shiny_Filter.R:274), so Load now warns STOP. New sheets: `10658_SampleList_noSPQC.xlsx` (true groups, E30
  alone) and `_noSPQC_mix.xlsx` (E20 x2 + E30 x1 as group Mix_E20_E30).

## Imputation benchmark (2026-11-04)
- 11488 (step 07b, no known truth) and the triple-spike known-ratio data (`tools/impute_benchmark/triple_spike.R`, data
  `data/input/10658_triple_spike`, 10658, design after Guzman et al. 2024; the "SPQC" columns in the `_MOD` files are the E20H50Y30 x2 + E30H50Y20 x1 runs, renamed because the app needs an SPQC; dropped).
- Triple-spike, 6 comparisons, adj p <= 0.05 and FC >= 1.5: limpa observed FDR 3.2% mean / 4.8% worst, background 3.5 / 6.2,
  Perseus 3.9 / 9.4, duke+bottom-X 8.6 / 22.7 (most true calls), kNN and group-blind mixed compress ratios (dropped).
- Rerun on the new exports (2026-11-04, `data/10658_triplespike_bench2`, 5 groups, E30 dropped as a one-sample group, 10 comparisons):
  same ranking. Observed FDR mean / worst: limpa 3.1 / 5.1, background 3.5 / 6.8, Perseus 3.7 / 9.0, duke+bottom-X 8.3 / 22.5.
- **Open question (identified-but-blanked):** 84,753 values are empty in the raw export but have q <= 0.01 in the background export
  (Load counts them as measured). Their accuracy is between measured and background (spread vs true level: measured MAD 0.43-0.65 log2,
  these 1.18-1.41, background 1.55-1.91; S/N medians 18.7 / 6.4 / 2.1). Nothing in one background export separates them from
  measured values (IsImputed all False, PG.Qvalue global). Ask the user whether a Spectronaut setting/column explains the blanking.
- **Impute step options built (2026-11-04):** perseus, minprob, qrilc next to the app's duke/bottomx (measured-only fill distribution,
  background never overwritten). limpa not yet: DPC-Quant values + plain limma lose most of its advantage (triple-spike 4.2 / 8.3% vs
  3.1 / 5.1% with dpcDE), so it needs Rollup (dpcQuant) and Stats (dpcDE p-values) changes.
- **limpa built into Impute / Rollup / Stats (2026-11-04, `pipeline/limpa.R`).** Tested end to end on 11488 (raw) and triple-spike
  (raw and background). Pipeline triple-spike E45/E5, E10/E5 observed FDR: raw 4.0 / 5.6%; background export with background left
  missing 4.9 / 5.6% (default `limpa_background=missing`), with background used 6.9 / 9.2%. Remaining gap raw vs background is most
  likely the identified-but-blanked values (open question above). Detected_Imputed: the app adds it in Stats, in the peptide
  refilter path (precursor_refilter_rollup, refilter is on by default), so it is in every normal data return. With refilter off, Stats
  reads it from protein_<norm>_final, which the Rollup step doesn't write, and fails (tested on 11488 with duke + iq_maxlfq). limpa
  runs need refilter off, so the limpa rollup writes the column itself.
- **Peptide refilter removed (user decision 2026-11-04):** Stats never re-rolls a comparison's samples; what the refilter would remove is
  flagged (`pipeline/refilter_flags.R`). Found and handled two app bugs in the no-refilter path (Detected_Imputed missing from
  protein_<norm>_final; CV columns read as samples). The earlier limpa test tables had wrong sample/CV columns (FC and p were right).
- **Phospho / peptide output (built 2026-11-04, user away; test runs zz_phos_bg / zz_phos_raw, decisions logged as code tests).** Data:
  `data/input/11517_phos`, 11517 (Cryptococcus, WT/KO x 30/37 C + SPQC, 148,530 precursors, 93,815 phospho). `_Report.tsv` = raw,
  `_preimpute.tsv` = background (214,754 fills). Load/Parameters (PTM localization, ~7 min), Filter, Normalize, Impute work unchanged;
  Rollup now allows Peptide output (app sum per modified peptide, or limpa per peptide), QC runs on summed proteins, Stats / refilter flags /
  limpa key on the peptide (Accession, Sequence, PTM_Loc, Protein_PTM_Loc, PeptidePosition, ...), 10c plots top peptides.
  Results: app t-test finds 0 adjusted calls (WT_37 vs WT_30 has 17,441 raw p < 0.05, 3x chance); limpa finds 3,410 (background export) /
  3,372 (raw); null splits 0.09-0.34% p < 0.01 (expect 1%). Raw, limpa: WT 37 vs 30 3,372; KO 37 vs 30 2; KO vs WT 37 C 40; 30 C 0.
  Not done: 10b graphs on the raw run (stopped: system low on memory); no phospho benchmark with known truth.
- **PTM runs: phosphopeptides only for normalization and output (user rule 2026-11-05: enriched samples, non-phospho peptides are not
  supposed to be there).** Parameters `ptm` = TRUE makes the defaults: Normalize `norm_include=sequence` + `ptm_grep` (factors from PTM
  precursors; TMM part of sltmm too; non-PTM rows stay in the data), Stats `checkbox_report_ptm` + `peptide_report_grep=ptm_grep`.
  Differs from the app: the app adjusts p over all peptides and then hides the non-PTM rows; the pipeline drops them **before** testing
  (app path and limpa dpcDE), so adj p and limma's prior cover PTM peptides only. Filter's `filter_ptm` stays off (rows are kept).
  zz_phos_raw rerun (raw, limpa, sltmm): 92,775 of 146,982 precursors used for factors; 75,813 phosphopeptides tested (42,079 not).
  Adjusted calls, all peptides -> phospho only: KO vs WT 30 C 0 -> 0; WT 37 vs 30 3,372 -> 5,340 (2,669 up / 2,671 down);
  KO vs WT 37 C 40 -> 358; KO 37 vs 30 2 -> 31. Null splits (30 C, mixed genotype): 0.40-0.49% p < 0.01, 0 calls.
  ADH (non-phospho standard) CV on sltmm rose 14-15% -> 17-18%, expected when factors come from phosphopeptides.
  Bovine caseins (phospho spike, levels 1/1.5/2 by design) are significant in WT 37 vs 30 and KO vs WT 37: flagged, not removed.
- **Live run 11517_110526 (phospho, raw export; 2026-11-05, complete, accepted).** Decisions: noise none, filter as shown
  (146,982 precursors), normalize phospho-only default + sltmm, impute limpa, rollup limpa, QC accepted (no flags), stats run with raw-p
  calls. Raw-p / adjusted calls: KO_30 v WT_30 5,360 / 0; WT_37 v WT_30 19,514 / 5,340; KO_37 v WT_37 11,740 / 358; KO_37 v KO_30
  12,643 / 31. Raw-p calls include many chance hits (~3,700 expected at p < 0.05 among ~74k tests). Caseins significant everywhere (flagged).
  Same session: all review pages got interactive charts (app PNGs collapsed); 10b/10c write chart data (heatmap = 1,000 most variable rows).
- **Impute defaults (user decision 2026-11-04): limpa for raw exports, perseus for background exports.** The form preselects the run's
  default. Rollup and Stats go by the imputation that was applied (Step 7 summary), not the param a preview writes.
- Proposed Impute options (decided above): raw default limpa; background default Spectronaut background + Perseus for
  empty gaps; Perseus / MinProb baselines; duke+bottom-X for comparison with old runs.

## Normalization rework (2026-11-05)
- **User rule:** methods for every kind of dataset (nothing changes ... everything changes); remove a method only if it has no value on
  any dataset type, never because of one benchmark. Two separate choices: what is constant (subset / preset) and which bias is corrected (method).
- `pipeline/normalize.R`: every method is fitted on the subset (measured values) and applied to all values, so all methods work on
  background exports. sl / sltmm still run through the app. Fixed: tmm (app never corrected loading), loess / vsn / quantile (ignored
  the subset; quantile lost the sample names; vsn had a /10 hack), mi -> median, lr -> rlr. New: medianratio, rt and rt_loess
  (need `EG.ApexRT`; 10658 and 11488 exports have it), none, presets `--norm_preset=adh|carboxylases`. Removed: ai, ti (SL duplicates),
  mti (never existed). directlfq: belongs in Rollup, not built (Python package not installed).
- Step 6b `06b_normalize_compare.R` + page: CVs (groups, pool), sample spread by intensity and by RT, fold-change spread vs SL,
  median FC per comparison, ADH CV (information only), known-truth error for species-mix designs.
- Tested on six datasets (code-test runs `data/zz_norm_*`, Steps 1-5 defaults; deleted 2026-11-06):
  - TMM / medianratio / sltmm agree everywhere; plain sl and median leave more intensity bias (11488: 0.08 / 0.045 vs 0.02).
  - loess flattens the intensity bias in every dataset (0.004-0.027) with FC spread 0.98-1.01 and CVs equal to sltmm.
  - rt / rt_loess remove a gradient drift (11488 RT spread 0.059 -> 0.006) and lower CVs (11488 groups 19.6 -> 19.0%, SPQC 14.3 -> 13.5%);
    FC spread 0.93-0.97.
  - vsn has the lowest CVs everywhere but shrinks fold changes (spread 0.36-0.80; triple-spike truth error 0.60 vs 0.08).
  - quantile: no advantage on these datasets (no large cohort available).
  - ADH CV is lowest with none in 5 of 6 (constant spike, loads differ), so it can't rank methods.
  - 11531 (secretome, per the folder name added 2026-11-06; design unknown to the user at the time; mouse, albumin / fibrinogen top, totals vary 7x, within-group CV 57-66% for every method): looks
    like a pulldown from plasma/serum where everything changes. No method fixes the replicate spread; ADH-only factors made it worse (71%).
- **Through Stats (2026-11-06; limpa impute + rollup + dpcDE, test runs zz_norm_11488 and zz_norm_10658, since deleted; 10658 = raw triple-spike export,
  human-only subset, 6 comparisons of the pure groups):** the 06b gains barely change the calls.
  - 11488 B_v_A: sltmm / loess / rt_loess 224 / 225 / 224 raw-p calls, 1 adjusted call each, same p-value distribution.
  - 10658, adj p <= 0.05 and FC >= 1.5, mean over 6 comparisons: true calls 4,527 / 4,526 / 4,518; false calls 151 / 171 / 139;
    observed FDR 4.17 / 4.53 / 4.01% (worst 9.1 / 9.3 / 9.7%, E10 vs E5); human log2 FC MAD 0.17 / 0.17 / 0.16.
  - Reading: the biases these methods remove (0.04-0.06 log2) are far below the FC cutoff (0.585), so they rarely move a call.
    rt_loess is a small, consistent gain when RT is exported; loess is not better than sltmm in Stats on these data.
- Exports without `EG.ApexRT`: 11485, 11517, 11531, 11538 (11531 and 11538 also lack run-wise `EG.Qvalue`). Replaced by the user 2026-11-06 with exports that have both.

## Misaligned filter test (2026-11-06, triple-spike raw export)
- Runs zz_misal_off / _dataset / _group (deleted after the test): same settings (Noise none, Filter defaults, sltmm human subset, limpa Impute + Rollup, dpcDE,
  6 comparisons); only the misaligned filter differs (cutoff 50%, intensity mean + 0.5 SD = 1,674). Off reproduces the earlier baseline exactly.
- Flags 664 group-rows in 565 precursors (0.19%); dataset target removes them (3 one-precursor human proteins lost, one is trypsin);
  group target blanks the group. Read-only check on 10658_110426: flagged human lone values sit +0.87 log2 (median) above the row's
  level in fully measured groups; 52% are off by more than 2x vs 4% for normal human precursors.
- Mean over 6 comparisons (off / dataset / group): true calls 4,527 / 4,537 / 4,534; false 151.3 / 149.8 / 153.7; observed FDR
  4.17 / 4.11 / 4.26% (worst 9.09 / 8.86 / 9.41%); human MAD 0.17 for all. Protein-level, summed over comparisons vs off:
  dataset +67 / -7 true, +13 / -16 false; group +44 / -5 true, +16 / -8 false.
- Reading: dataset target is a small, consistent gain (more true calls, slightly fewer false); group target adds false calls (blanking the
  group makes limpa treat it as low). App detail: the step-5 re-apply of the X%-per-group rule is not assigned (`filter_min_group(df, ...)`
  without `df <-`, Shiny_Filter.R), so groups the misaligned filter blanks are not re-checked.
- Decision (user, 2026-11-06): misaligned filter on by default, target=dataset. Step 7 refuses limpa after target=group (other imputations
  warn). With nothing flagged (e.g. groups of 2), the filter is skipped for that run instead of the app dropping every row.

## Precursor quality filter test (2026-11-06, triple-spike raw export)
- Runs zz_pq_off / zz_pq_50 / zz_pq_100: new defaults (misaligned on, dataset) + sltmm human subset, limpa, dpcDE, 6 comparisons; only
  precursor_quality differs (off; CV of share > 50% (app default); > 100%; intensity 500, min 300). Off reproduces zz_misal_dataset exactly.
- The filter (Shiny_Filter.R precursor_quality): proteins with 3+ precursors; each precursor's share of (itself + the weaker precursors),
  CV across all samples. Missing values in the weaker precursors shrink the denominator, so the share moves when a protein changes a lot.
- At 50%: removes 16,595 precursors: 0.9% of human, 11.7% of E. coli, 15.3% of yeast. Removed human precursors fit their protein badly
  (residual SD 0.87 vs 0.44 log2), but removed E. coli / yeast fit better than the kept ones (0.57 / 0.48 vs 0.67 / 0.58): it removes good
  precursors of proteins that change. Stats mean: true calls 4,537 -> 4,502, false 149.8 -> 153.2, observed FDR 4.11 -> 4.57% (worst
  8.86 -> 11.31%); protein-level vs off: true +68 / -279, false +41 / -21.
- At 100%: removes 2,108 (human 62, mostly yeast); Stats unchanged (4,536 true, 149.8 false, 4.12%).
- Reading: harmful at the app default on a design where proteins change; no gain at 100%. Kept off by default (pipeline and app default).
  The idea has merit for constant proteins (removed human precursors are 2x worse); a fix would compute the share per group or only on
  samples where the protein's precursors are all measured.
- **Fix built (pipeline/filter_quality.R, `--precursor_quality_method=profile`):** median polish per protein on log2 values (precursor
  + sample effects, missing values skipped); score = SD of a precursor's residuals as a CV %; same limits as the app (3+ precursors,
  intensity >= 500, values >= 300); worst first, a protein keeps at least 2 precursors. Runs after the app's filter on measured values
  (before noise_keep / background restore), so after the SPQC ratio and duplicate stages instead of before them. Runs zz_pqp_50 / _100.
  - At 50%: removes 4,439 (human 1.3%, E. coli 2.6%, yeast 1.8%); removed precursors fit their protein worse in every species
    (residual SD 0.99 / 1.00 / 1.04 vs kept 0.44 / 0.65 / 0.55). Stats mean: true 4,537 -> 4,544, false 149.8 -> 145.7, observed FDR
    4.11 -> 4.05% (worst 8.86 -> 8.90%), human MAD 0.17 -> 0.16; protein-level vs off: true +76 / -32, false +43 / -67.
  - At 100%: removes 815; true 4,542, false 151.0, FDR 4.14%: no change.
  - Reading: the fix removes the species bias; at 50% a small gain (fewer false calls), like the misaligned filter. Not yet tested on a
    background export or a dataset where nothing changes. **User decision 2026-11-09: profile is the only method; the app's method is retired** (no benefit). precursor_quality stays off by default.

## Peptide output wording and quality filter (2026-11-06)
- Phospho / PTM runs (Peptide output) are per peptide: precursors (charge states) roll up to peptides, Stats tests peptides. Pages
  said "protein" for those rows. `feat(p)` (common.R) gives the word; Impute, Impute comparison, Rollup, Stats pages and the Rollup /
  Stats forms use it. Rollup page in Peptide output: peptide CV, precursors per peptide, a peptide explorer (charge states + sum /
  DPC-Quant; the comparison now includes limpa for peptides), only sum / limpa offered. 07b rolls up per peptide (`feature_key`).
- Summaries: 08 `tables[]` and `limpa` add `level`, `features`, `total_cv_pct`, `features_cv_under_20_pct` (`proteins` = protein
  accessions for Peptide output; old names kept); 10 `comparisons[]` adds `features` (rows tested after the missing factor).
- Precursor quality filter in Peptide output groups by peptide (charge states), not protein: phosphopeptides of one protein change
  independently. 11517: by protein it would remove 14,644 precursors (10%); by peptide it tests 3,439 and removes 51. The app's method
  is a no-op for peptides.
- Tested: test run zz_pep_11517 (11517 raw export, Load to Stats, limpa, profile quality filter) and Rollup + Stats re-applied on
  zz_pq_off (protein output, fields unchanged in value); pages rebuilt on the live runs 11517_110526 and 10658_110426 (HTML only).

## Live run 10658_110426 (triple-spike background export, complete 2026-11-04)
- Load accept; Parameters accept; Noise none; Filter as shown (294,715 precursors / 15,114 proteins; 311,693 background values back);
  Normalize SL, human only; Impute perseus (81,509 empty values); Rollup iq_maxlfq scaled; QC accept, no spikes (the 11488 ADH/casein
  defaults don't apply), no flags; Stats 6 comparisons, calls by adjusted p; results accepted.
- Scored against the true ratios: observed FDR 0.9-2.9%, 22,624 true calls; E. coli FC compressed when E5 is the low group (+2.59 vs
  +3.17): app FC is the ratio of linear means, inflated by noisy background values. Open question for the user: app t-test / ratio-of-means
  vs limma or limpa as the Stats default.

## Live run 11488_110426b (paused 2026-11-04 at Step 6 Normalize; deleted 2026-11-05)
- Paused before the Spectronaut/limpa/phospho changes; run folder deleted at the user's request.

## In-page decisions (option B, built 2026-11-04)
- `pipeline/review_server.py` (localhost only, per-start token, writes only `review/pending_decision.json`), a form on every page
  (`pipeline/review.R`: `decision_spec()` + `DECISION_JS`), `pipeline/wait_decision.py`, `log_decision()` archives the page decision and logs
  `source`. The plugin hook accepts a pending page decision for the same step. Tested end to end with curl + headless Chrome; not yet
  clicked by the user.

## App issues found (not fixed; the app is reference only)
- `table_exists()` uses unqualified `dbConnect` (works only because the app loads RSQLite).
- `create_dir()` deletes an existing folder.
- `parameter_create_plots()`: the wait loop never ends if the bar plot PNG isn't written; `sesion` typo.
- `update_widgets_parameters()`: `params$primary_goup` typo.
- `noise_remove_bg()`: `noise_keep` is **inverted** (confirmed with the user 2026-11-04). Intended: rows with ≥ x values above
  noise keep their measured low values; rows below that are cleaned (all-noise precursors are dropped later). The code cleans
  rows with `noise_above >= noise_keep_value`. **Fixed in the pipeline 2026-11-04:** step 4 removes all noise, then step 5 puts the
  measured values back for precursors that pass the filter (`pipeline/noise_keep.R`). `noise_keep_value` is unused. The app itself is unchanged.
- `filter_data_bg()`: reapply stage doesn't assign `filter_min_group()`; `meta_*_filter` taken before SPQC ratio and dedupe
  (UI shows 128,647 precursors, real count 127,756); misaligned target=dataset with 0 misaligned rows deletes all rows;
  `precursor_spqc_quality()` also deletes all rows when no precursor fails (`df[-bad_final,]`). Pipeline stops on 0 rows.
- Normalize: `mti` is in the dropdown but `mti_normalize()` doesn't exist; `norm_apply_widget_save` saves `norm_ptp` (typo).
  `norm_apply_bg()` calls `ai_normalize()` / `mi_normalize()` with 2 arguments (they need 3), so ai and mi fail; the pipeline refuses them.
  `vsn_normalize()` has `data_out < data.frame(data_out)` (typo for `<-`, harmless).
- Stats Protein Plots: `create_stats_oneprotein_plots_bg` finds sample columns with grep(group name), so group 'A' matches
  'Accession' and it crashes; it also has a leftover `save(..., file="z1b24")` debug line. Excel Table1 Sample Info is always empty.
- Impute: dropdown lists floor/min/avg/knn/lls/... but `impute_apply_bg2()` only implements duke and bottomx.
  Duke SD bins are built from `precursor_filter` (before normalization) but looked up with the normalized group mean; small mismatch.
- Rollup: only sum and iq_maxlfq work. `rollup_median`/`rollup_mean` group without `Name` and then call sum/median on the character
  `Name` column (error); `rollup_mean` is called with 1 argument (needs 2) and uses an undefined `df`; `rollup_median_polish` calls
  `replace_na` without `tidyr::`; `rollup_topn` is passed `params` as `topn_count` and logs the Precursors column. Pipeline refuses them.
- Start histogram: "Misaligned Intensity Cutoff" label is cut off at the right edge.

## Working rules from the user
- Every step shows the user ALL graphs it makes; the human makes the choice (first said for Noise).
- First pass: match the Shiny run's settings and show the plots. Add detailed decision rules later.

## Report step needs (from Shiny_Report*.R; details checked 2026-11-14, not started: user not ready for the report)
- Template: `/mnt/DocShare/Proteomics_Report_Templates/base_templates/proteomics_report_protein_SP_v1.docx` (+ .xlsx key map);
  text blocks from the same share (`instrument_methods/`, `sample_prep/`, `data_analysis/`, ...), e.g. `spd30_dia.txt`,
  `tip_loading_peptide_quant.txt`. Target to match: a finished report, e.g. `/mnt/RawData/11517/11517_Report_103026.docx`.
- The app's chain (`template_parameters` in `Shiny_Report_Functions.R`):
  1. **Raw file path** (`raw_data_paths`, chosen on the app's TIC tab) -> project number from `.../RawData/<number>/...`.
  2. **Google Sheet** `get_google_data(project)`: service-account key `GSA_KEY_PATH`; the tracking sheet's "Current Projects" tab,
     then "Completed", row `Project Group #` -> `Order #`, `Sample_Amount`, `Recon_Vol`, `Trypsin_Amount`.
  3. **PamLims** `get_pamlims_data(order)` (`Shiny_PamLims.R`): login POST `staff.pamlims.net/log_in_for_visitor` with the email and
     password in the `.rds` at `PAMLIMS_LOGIN_PATH`, then the page `/order?id=<order>`, scraped with regexes -> project number,
     customer name, PI name (taken as the 3rd "name" on the page: fragile, check it), project title; last names for the text and file name.
  4. **Method from the raw file** `extract_method_info` (rawrr, Thermo .raw only): header (serial number, sample comment, user text 0,
     time range, instrument method), scan 1 (FT resolution, max ion time, mass range, AGC target), scan 2 (mass range, max ion time,
     isolation width, AGC target, HCD energy), DIA range (min / max precursor mass -/+ half the isolation width) and window
     (spacing of the precursor masses).
- Status here (2026-11-14): `PAMLIMS_LOGIN_PATH` and `GSA_KEY_PATH` set, files present (not opened); `/mnt/RawData` and `/mnt/DocShare`
  mounted; rawrr 1.20.0 and dotnet installed but rawrr's reader is not (`rawrr::installRawrrExe()`, Thermo RawFileReader licence).
- Pipeline plan: the pipeline has no raw file path yet; record one per run (an option at setup or the report step: pick one raw file
  of the set, or find it under `/mnt/RawData/<project>/`). Fetch the project / order / PamLims / method information early, as part of
  the run's setup, store it with the run (summary + decisions), and show it on a review page for the analyst to check and correct
  before the report uses it. Web app: credentials stay server-side, never in a page or log.
- Report tab inputs: staff roles, report type, searched databases, Duke Box folder
- Don't call Google/LIMS without the user's explicit OK.


## Open items (answered by the user 2026-11-04)
- Casein spike: the description sheet is correct. Mismatches (A_2 high, B_1/B_3 at background) are a sample problem.
- ADH: added by volume before injection, loaded on the EvoSep tip with the sample. Judge it without normalization
  (CV 4.3% un-normalized is the injection check; 10.2% after SL+TMM is expected).
- Norm exclude: only added material: digestion trypsin (pig/cow/other), human contaminant keratins, bovine alpha/beta casein.
  New default regex in the dpdp-normalize skill: 18 proteins / 415 precursors for 11488, against 45 / 1,014 in the Shiny run.
  The current 11488 runs (Shiny and Claude) used the old regex.
- noise_keep: fixed in the pipeline (see App issues). All later test runs use the fix.
- Credentials file: the user says it's fine for now.
- Contaminants: **flag, don't remove** (user 2026-11-04). `pipeline/contaminants.R`; shown on the stats page, in the summary, and as a
  'Flagged proteins' Excel sheet. 11488: 7 of the 221 calls are human keratins, all higher in A (A has more keratin contamination).
  The 11488 Excel hasn't been regenerated yet (that needs 10c, which also remakes the protein plots).

## Raw-file search with DIA-NN (side project, started 2026-12-02)
- DIA-NN 2.7.0 Academia at `/home/user/tools/diann-2.7.0/` (reads Astral .raw on Linux with the system .NET 8). Library-free search:
  trypsin, 2 missed cleavages, length 7-40, charge 2-4, fixed C CAM, variable M ox + protein N-term acetyl (max 2), 1% FDR, MBR,
  `--no-norm`. FASTA: UniProt reviewed downloads in `data/fasta/` (Spectronaut's `.bgsfasta` can't be read).
- Search outputs: `data/diann_11504/all9`, `data/diann_10658/all15` (scripts `run_all9.sh` / `run_all15.sh` next to them). 10658 raw file
  `E20H50Y30_..._03.raw` is damaged (8.5 of 9.1 GB zeros); Spectronaut never used it either, so 14 shared runs.
- **Load reads DIA-NN** (`pipeline/diann.R`, 2026-12-03): `report.parquet` is converted to the Spectronaut precursor layout (design order,
  Q.Value and PG.Q.Value <= 0.01, organisms from FASTA), so every later step and every Filter option runs unchanged.
- 10658 through the pipeline, same 14 runs and the settings of `10658_110426` (noise none, filter 2 / 50%, SL on human, perseus,
  iq_maxlfq, adj p <= 0.05 and FC >= 1.5, 6 comparisons): runs `10658_diann_120326` and `10658_sn_raw_120326` (raw export, 14 runs).
  Mean true calls / observed FDR / worst: Spectronaut raw 4,069 / 1.6% / 2.9%; DIA-NN 3,812 / 2.4% / 5.3%; Spectronaut background
  (`10658_110426`, 15 runs) 4,057 / 1.5% / 1.9%. DIA-NN has about 10x more misaligned values (strong precursors reported in one replicate
  and missing in the other two, mostly human); the likely cause of its extra false calls with perseus. Not yet tested: misaligned filter,
  limpa imputation, DIA-NN q 0.05 rerun of the final step.
- Variants (2026-12-03, same 14 runs, otherwise the settings of `10658_110426`). Mean true calls / observed FDR / worst:
  misaligned filter on (dataset, 50%, mean + 0.5 SD): Spectronaut raw 4,069 / 1.5% / 1.9%, DIA-NN 3,806 / 2.3% / 4.5% (removed 506 vs
  3,940 precursors); limpa (impute + rollup + dpcDE): Spectronaut raw 4,539 / 3.1% / 4.6%, DIA-NN 4,460 / 4.3% / 6.6%.
- Why DIA-NN misaligns: second pass redone with the same MBR library reporting up to q 0.05 (`data/diann_10658/all14_q05`, 1 h 04 min).
  Of the 13,358 missing values in DIA-NN's misaligned precursors, 26% pass 1% in the rerun, 26% have q 0.01-0.02, 20% 0.02-0.05, 28% are
  not reported; recovered values are close to the measured replicate (median 0.83x). So most are real signal just past the run-level
  1% cutoff. Next idea: precursor identity at 1% global / library q, values kept at run q <= 0.05 (like Spectronaut).
- DIA-NN q 0.05 report loaded with run q <= 0.05 and global precursor + protein q <= 0.01 (`10658_diann_q05_120326`, perseus;
  `_q05_limpa_`): 3.21M values (+11%), misaligned about 17% fewer. Perseus: 3,896 true calls, observed FDR 1.5% / worst 2.1% (Spectronaut
  raw 4,069 / 1.6 / 2.9; DIA-NN 1% 3,812 / 2.4 / 5.3), wrong-direction 8.7 (1%: 13.7). But E. coli ratios compress: mean |bias| 0.39
  vs 0.14, worst in comparisons against E5 (E40/E5 -0.74 log2), so the extra values at low abundance read high. limpa: 4,463 / 4.2 / 6.9.
- Run q 0.02 (+ global 0.01) from the same q 0.05 report (`10658_diann_q02_120326`, `_q02_limpa_`): 3.07M values. Perseus 3,888 true calls,
  observed FDR 2.2% / worst 4.7%, wrong-direction 10.7, E. coli |bias| 0.24. In between 1% and 0.05 on every measure, no sweet spot:
  recovering values trades fewer false calls for compressed low-abundance ratios.

## Step 0: sample sheet from the PAMLIMS export (user, 2026-12-08)
- Goal: a first-pass SampleList from the LIMS order export (`order_<order>_sample_details.xlsx`, the "download sample list"
  button) and the report's run names; the analyst edits it in an editable table on the review page, then Load reads it.
- Facts from the user: the casein layout is standard (samples 1, 2, 1, 2 ... in run order, SPQC 1.5; 0 when not spiked). Groups
  come from the customer's emails: sometimes right in the LIMS, often not. SPQC may get a new ID, or none (text such as spqc_01).
  Order and project numbers get mixed up: the step checks them. Test only with files in data/input (the user downloads exports).
- Exports in data/input (2026-12-08): 11485 (order 11503), 11488 (11548), 11504 (11528), 11531 (11550). Draft vs hand-made:
  11485 and 11488 identical; 11504 right groups but LIMS names (9_14_51 / 9_14_55; analyst used 51C / 55Ex); 11531 no groups in
  the LIMS (Name S1-S15, Notes mouse numbers), Solvent column ignored on purpose (its "elutant / eluent" typo looked like groups).
  11504 end to end (throwaway run `11504_sstest`): page edits in headless Chrome -> save -> identical to the hand-made sheet -> Load OK.
- Page decisions: field `sheet` (the whole table as JSON) may be up to 190,000 characters (review_server.py and web/server.py; other
  fields stay at 500). Load keeps `samplesheet/`, Step 0's page and its decisions, and needs no --overwrite when only Step 0 ran.
- Orders (user, 2026-12-08): acquisition order is randomized and is not Raw_Order (= the report column position, how Load maps
  rows). LIMS order = numerical ID order; spikes always alternate in ID order; replicates numbered in ID order. Rows: groups in
  blocks (analyst can reorder groups), SPQC always last. A sample is injected once (only SPQC repeats): two runs block the save.
  Test: `data/input/11488_shuffle_test/` (run columns shuffled) -> right sheet, Load + Parameters map every label to its own run (100%).
- `--order=<id>` (user OK to log in, 2026-12-08): `pipeline/pamlims.R` logs in like the app and reads the order page's embedded
  OrderPageContent JSON (samples with id, name, indexInOrder, notes, solvent, volume, pH ...; projectNumber; customerName;
  principalInvestigator = the order's PI, principalInvestigators = all the customer's PIs; the app's "3rd name" PI guess can be
  wrong). Identical to the Excel exports of orders 11503, 11548, 11528, 11550; 11488 from --order alone = the hand-made sheet.
  The Excel button calls write_/send_sample_details_spreadsheet_for_user: not used (send may email). Login per account:
  `~/.pamlims_credentials.rds` (tools/pamlims_credentials.R, mode 600); greg's /etc/secrets file is not readable by `user` and is
  left alone. Web app: each server account needs its own file. Page data is not an official API: a LIMS update may break it
  (the step then stops with a clear message).
- LIMS-only preview (2026-12-08): Step 0 without --data shows the order's samples, guessed groups and spikes before the report
  exists (first use: order 11630 = project 11625, 3 samples DMSO / bNF 5 uM / bNF 10 uM, no groups, no spqc row; customer is the PI).
- Order from the project (2026-12-08): Step 0 without --order/--lims reads the project number from the run names / report name,
  uses the LIMS search (GET /search?query=<n>&within=["Orders"]) and keeps the hits whose order page has that projectNumber.
  5 of 5 projects found the right order; the search also returns order #<project> (a different project), removed by the check.
- Later: TIC/raw-file order
  when the report's run order is not the acquisition order; more exports to test group guessing.

