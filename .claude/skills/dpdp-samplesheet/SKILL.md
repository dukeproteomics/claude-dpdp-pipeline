---
name: dpdp-samplesheet
description: Step 0 of the DPDP proteomics pipeline (before Load; the Shiny app has no such step). Use when an analyst has the PAMLIMS order export (order_<n>_sample_details.xlsx) and the search report but no sample sheet, or asks to "make the sample sheet", "build the design file", "start from the LIMS sample list". Drafts the SampleList (groups, SPQC, Raw_Order, replicates, labels, QC spike levels) from the export and the report's run names, shows it on an editable review page, and saves the analyst's version for Load.
---

# Step 0 - Sample sheet

The draft is a first pass. **The analyst checks it and fixes it on the page.** Groups often come from the customer's email and
not from the LIMS: never present the draft's groups as final.

## Inputs
- **Nothing but the report** (default): the step reads the project number from the run names and the report file name
  (`..._OA10034_11488_103026`; `--project=<n>` if it can't), searches the LIMS for it, and keeps only the orders whose
  project number matches (the search also finds e.g. order #11488, which is project 11470). One match: used, and the page asks
  the analyst to confirm it (customer, PI, samples). Several: the step stops and lists them; ask the analyst which, then rerun
  with `--order`. None, or an order with no samples: ask for the order ID or the Excel export.
  Checked 2026-12-08: 11485 -> 11503, 11488 -> 11548, 11504 -> 11528, 11531 -> 11550, 11625 -> 11630; 10658 -> order 10699 (no samples).
- **PAMLIMS order ID** (`--order=11630`, when known or to choose among several): the step logs in to PAMLIMS and reads the order's sample list from the order
  page (`pipeline/pamlims.R`). Needs this account's login file `~/.pamlims_credentials.rds` (or `$DPDP_PAMLIMS_CREDENTIALS`): if it
  is missing, ask the analyst to run `Rscript tools/pamlims_credentials.R` **in their own terminal** (it asks for the password
  hidden; never ask for the password in the chat). The app's file (`PAMLIMS_LOGIN_PATH`) belongs to the app's account: don't use it.
  The page gives the same IDs, order, names, notes, solvent, volume, pH, project, customer and PI as the Excel export (checked on
  4 orders, 2026-12-08). The Excel button's endpoints (`write_` / `send_sample_details_spreadsheet_for_user`) are not called
  (send may email the sheet). What was read is kept as `data/<prefix>/samplesheet/order_<n>_samples.json`.
- **PAMLIMS export** (instead of `--order`, e.g. without a login): `order_<order>_sample_details.xlsx` (the LIMS "download sample list" button). Its name and its Order ID use
  the **order** number, which is not the project number (e.g. order 11548 = project 11488). The header block gives the project
  number, customer and PI. The sample table is `ID | Name | ...` (Notes, Solvent, Volume ... by sample type) up to `[end samples]`.
- **Report**: the Spectronaut precursor `.tsv` or the DIA-NN `report.parquet` that Load will use. Run names give the IDs and the order.
- **Prefix**: the run prefix for Load, e.g. `11488_120826` (project number first).
Ask the analyst for the order ID (or the export); don't look for files on the network shares. The order ID is not the project
number: the page shows both, and the step checks the project number against the report and the prefix.

## Run
```
cd /home/user/Claude_Shiny
Rscript pipeline/steps/00_samplesheet.R --action=draft --data=<report> --prefix=<prefix> [--spike=standard|none]
#   + --order=<order ID> or --lims=<order_export.xlsx> to give the order instead of finding it; --project=<n> to override the number
```
**No report yet?** Leave out `--data`: a **LIMS-only preview** (read-only page) shows the samples in ID order, the guessed groups,
replicates, labels and spike levels, and the group problems already visible (no groups, one-sample groups, no spqc row). No run
IDs, SPQC injections or Raw_Order, and nothing to save: run the draft with `--data` when the report is in data/input (same prefix).

It writes `data/<prefix>/samplesheet/` (a copy of the export), `steps/00_samplesheet/summary.json` and
`review/00_samplesheet.html`. Open the page through the review server (skill `dpdp-run`) and start `wait_decision.py --step=00_samplesheet`.

## Three orders (user, 2026-12-08)
- **Raw_Order** = the run's column position in the report: how Load and the app find each row's data. Not editable. It is **not**
  the acquisition (run) order, which is randomized; Spectronaut often lists the runs in LIMS order, but not always.
- **ID order** = the LIMS order (how the sample owner listed them, numerical ID order). Spike levels and replicate numbers follow it.
- **Row order** = how the analysis organizes the samples: each group in one block, SPQC always last.

## What the draft does
- **One row per run**; rows sorted by group (group order = first appearance in ID order, or the analyst's order), ID order within
  a group, SPQC last. `Raw_Order` points each row at its column, so the rows can be in any order.
- **ID** from the run name: `ID152270_01_...` -> `152270`; SPQC injections `ID152692_01/02/03` -> `152692_1/2/3`; text names
  `spqc_01_...` -> `spqc_01` (kept as written: some scientists don't give the SPQC an ID).
- **SPQC**: the order's `spqc` row, text run names with spqc/pool/qc, or a numeric ID not in the order (a pool given a new ID;
  flagged). Group `SPQC`, labels `SPQC_1..n`.
- **Groups** from the LIMS `Name` or `Notes` column when it reads `<group>_<n>` / `<group><n>` (DMSO_1, A1, 9-14_51-1) or
  repeats (WT, WT, KO), with >= 2 groups of >= 2 samples. Only Name and Notes are used (not Solvent etc.). Otherwise groups are
  left empty. Group names are cleaned to letters, digits and `_` (9-14_51 -> 9_14_51).
- **Replicate** 1..n within each group in ID order; **Label** = `Group_Replicate`; **Set** = 1.
- **QC Spike Level**: `standard` = the lab's casein layout (user, 2026-12-08): samples 1, 2, 1, 2 ... in **ID order**, SPQC 1.5.
  `none` = 0 everywhere (projects without the casein spike).
- **Checks**: order / project numbers (file name vs export; the project number should be in the report and run names; if the
  order number is there instead they may be swapped in the export; prefix vs project), order samples without a run, runs not in the
  order. **A sample is injected once** (only SPQC repeats; user, 2026-12-08): a sample with two runs blocks the save; the run
  names have a mistyped ID, or the extra run must come out of the report. Ask the analyst to double-check the export when a number check fails.

Tested on 11485, 11488, 11504, 11531 (2026-12-08) against the hand-made sheets: 11485 and 11488 identical; 11504 right
groups, named 9_14_51 / 9_14_55 (the analyst used 51C / 55Ex from the customer); 11531 no groups in the LIMS (S1-S15, notes are
mouse numbers): the analyst assigns CreNeg/CrePos x Biotin/NoBiotin by LIMS # range (done on the page: identical to the hand-made sheet).
Runs out of ID order in the report: `data/input/11488_shuffle_test/` (the 11488 report with its run columns shuffled) -> same sheet
as the hand-made one with Raw_Order pointing at the shuffled columns; Load and Parameters gave every label its own run's data.

## The page
An editable table (ID, Group, Replicate, Label, QC Spike Level, Set) next to the run name and the LIMS name and notes, with tools:
groups from a LIMS column, **Set group** for a range of LIMS # (the sample's place in the LIMS list), **Rename group**, QC spike
layout, Replicate/Label following Group (on by default; a label edited by hand is kept), and the **Group order** (arrows); the rows
re-sort at once (groups together, SPQC last). Columns shown: Row, LIMS #, Report column (Raw_Order), run name, LIMS name and notes. Load's rules are checked as the analyst types (every row has a group, no
one-sample group, unique IDs and labels, the ID matches its run); **Send to Claude** with "Save this sheet" is blocked until they pass.

## Decision -> command
| choice | command |
|---|---|
| `save` | `Rscript pipeline/steps/00_samplesheet.R --action=save --prefix=<prefix> --from_page --decided_by=user` |
| `other` | discuss `fields.request` |

In the chat instead: write the edited rows as JSON (`[{"Raw_Order":1,"ID":..,"Group":..,"Replicate":..,"Label":..,"QC Spike Level":..,"Set":..}, ...]`)
to the scratchpad and run `--action=save --sheet=<file> --decided_by=user`. Without `--from_page` / `--sheet` the draft is saved as it is.
Save refuses a sheet that fails the checks (and sets the page decision aside so the page can send again); show the analyst the reasons.

Save writes `data/<prefix>/samplesheet/<project>_SampleList_<mmddyy>.xlsx` (sheet `SampleList`, Load's columns). Then go straight
on to Load with `--design=<that file> --prefix=<prefix>` (skill `dpdp-load`): Load keeps the samplesheet folder, this step's page and
its decisions, and needs no `--overwrite` when only Step 0 has run.
