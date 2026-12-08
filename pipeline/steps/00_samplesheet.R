# Step 0 - Sample sheet (before Load; not in the Shiny app, which needs the sheet made by hand)
# Drafts the design file (SampleList) from the PAMLIMS order export and the search report's run names, shows it on an editable
# review page, and saves the analyst's version as the .xlsx that Load reads.
#
# Usage:
#   Rscript pipeline/steps/00_samplesheet.R --action=draft --order=<PAMLIMS order ID> --data=<report .tsv|.parquet> \
#       --prefix=<run prefix> [--outdir=$DPDP_DATA] [--spike=standard|none]
#     or --lims=<order_<n>_sample_details.xlsx> (the LIMS Excel export) instead of --order.
#     Neither: the order is found from the project number (from the report's run names and file name, or --project=<n>): the LIMS
#     search for the number, keeping only orders whose project number matches (pipeline/pamlims.R). One match: used (shown on the
#     page to confirm); several: the step stops and lists them (rerun with --order); none: give --order or --lims.
#     Without --data: a LIMS-only preview (no report yet): the samples, guessed groups, replicates, labels and spike levels, and
#     the group problems already visible; read-only, nothing to save. Run the draft with --data when the report is there.
#   --order logs in to PAMLIMS with this account's login (tools/pamlims_credentials.R) and reads the order page (pipeline/pamlims.R);
#   the sample list read is kept as <run>/samplesheet/order_<n>_samples.json.
#   Rscript pipeline/steps/00_samplesheet.R --action=save --prefix=<run prefix> [--from_page | --sheet=<rows.json>] \
#       [--decided_by=user] [--analyst=<name>] [--note=<why>]
#
# draft: groups from the LIMS Name or Notes column when they follow "<group>_<n>" (or repeat), else left empty for the analyst;
#   SPQC runs from the order's spqc row, from text run names (spqc_01_...) or from IDs that are not in the order (flagged);
#   Raw_Order = the run's column position in the report (how Load maps rows to data; not the acquisition order);
#   Replicate and Label (Group_n) numbered in ID (LIMS) order; QC Spike Level = the lab's casein layout (samples 1, 2, 1, 2 ...
#   in ID order, one level per sample, SPQC 1.5) or --spike=none (0). Rows: groups in blocks (first appearance in ID order,
#   or the analyst's order on the page), ID order within a group, SPQC last.
# save: the table from the page (field "sheet") or --sheet (JSON array of rows), else the draft as it is; checked with Load's rules
#   (group per row, no one-sample group, unique IDs and labels, ID matches its run), then written to
#   <run>/samplesheet/<project>_SampleList_<mmddyy>.xlsx. Load: --design=<that file> (Load keeps the samplesheet folder).
#
# Output: <outdir>/<prefix>/steps/00_samplesheet/summary.json, review/00_samplesheet.html, decisions.jsonl

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "..", "common.R"))
source(file.path(here, "..", "review.R"))
source(file.path(here, "..", "samplesheet.R"))
source(file.path(here, "..", "pamlims.R"))
source(file.path(here, "..", "reviews", "00_samplesheet.R"))

args <- parse_args()
need(args, c("action", "prefix"))
outdir <- normalizePath(args$outdir %||% Sys.getenv("DPDP_DATA", "/home/user/Claude_Shiny/data"), mustWork = TRUE)
prefix <- args$prefix
if (!grepl("^[A-Za-z0-9_.-]+$", prefix)) stop("Prefix may only contain letters, digits, _ . -")
run_dir <- file.path(outdir, prefix)
sd <- step_dir(run_dir, "00_samplesheet")
sfile <- file.path(sd, "summary.json")

if (args$action == "draft") {
  if (!is.null(args$lims) && !is.null(args$order)) stop("Give --order or --lims, not both", call. = FALSE)
  preview <- is.null(args$data)
  if (preview && is.null(args$lims) && is.null(args$order)) stop("A LIMS-only preview (no --data) needs --order=<order ID> or --lims=<export>", call. = FALSE)
  data_file <- if (preview) NA_character_ else abs_path(args$data)
  runs <- if (preview) character(0) else ss_report_runs(data_file)
  order_source <- if (!is.null(args$order)) "given (--order)" else if (!is.null(args$lims)) "LIMS export (--lims)" else NULL
  session <- NULL
  if (is.null(args$lims) && is.null(args$order)) {   # find the order from the project number
    proj <- if (!is.null(args$project)) as.character(args$project) else ss_project_from_report(data_file, runs)
    if (length(proj) != 1) stop(if (!length(proj)) "No project number in the report's run names or file name"
      else paste("The report has more than one possible project number:", paste(proj, collapse = ", ")),
      ": give --project=<project number> (or --order=<order ID>).", call. = FALSE)
    session <- pamlims_session()
    found <- tryCatch(pamlims_find_orders(proj, session), error = function(e) { session$close(); stop(e) })
    hits <- attr(found, "hits")
    cat(sprintf("Project %s: %d LIMS search hit(s) (%s), %d with project number %s\n", proj, length(hits), paste(hits, collapse = ", "), nrow(found), proj))
    if (nrow(found) != 1) {
      session$close()
      if (nrow(found)) print(found, row.names = FALSE)
      stop(if (!nrow(found)) sprintf("No LIMS order has project number %s: give --order=<order ID> or --lims=<export>.", proj)
           else sprintf("Project %s has %d orders (listed above): rerun with --order=<the one to use>.", proj, nrow(found)), call. = FALSE)
    }
    args$order <- found$order_id
    order_source <- sprintf("found from project %s (the only order with that project number; LIMS search hits: %s)", proj, paste(hits, collapse = ", "))
  }
  spike <- args$spike %||% "standard"
  if (!spike %in% c("standard", "none")) stop("--spike must be standard or none")
  ss_dir <- file.path(run_dir, "samplesheet"); dir.create(ss_dir, showWarnings = FALSE, recursive = TRUE)
  if (!is.null(args$order)) {
    lims <- tryCatch(pamlims_order(args$order, session), finally = if (!is.null(session)) session$close())
    lims_file <- file.path(ss_dir, sprintf("order_%s_samples.json", lims$order_id))   # what was read, as a record
    write_json(list(source = sprintf("%s/order?id=%s", PAMLIMS_URL, lims$order_id), read = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                    order_id = lims$order_id, project = lims$project, customer = lims$customer, pi = lims$pi, label = lims$label,
                    status = lims$status, sample_format = lims$sheet, samples = lims$samples), lims_file, auto_unbox = TRUE, pretty = TRUE, na = "null")
    lims$file <- lims_file
  } else {
    lims_file <- abs_path(args$lims)
    lims <- ss_read_lims(lims_file)
    invisible(file.copy(lims_file, file.path(ss_dir, basename(lims_file)), overwrite = TRUE))   # the export as it was used
  }
  dr <- if (preview) ss_preview(lims, spike) else ss_draft(lims, runs, spike)

  # Order / project numbers: the export, the report and the prefix should agree (they are easy to mix up).
  checks <- character(0)
  fo <- sub("^order_([0-9]+).*", "\\1", basename(lims_file))
  if (grepl("^order_[0-9]+", basename(lims_file)) && !identical(fo, lims$order_id))
    checks <- c(checks, sprintf("The file name says order %s but the export says Order ID %s.", fo, lims$order_id))
  in_name <- function(n, x) !is.na(n) && grepl(paste0("(^|[^0-9])", n, "([^0-9]|$)"), x)
  where <- if (preview) character(0) else c(report = basename(data_file), runs = paste(runs, collapse = " "))
  for (w in names(where)) {
    if (!in_name(lims$project, where[[w]]) && in_name(lims$order_id, where[[w]]))
      checks <- c(checks, sprintf("The %s name%s has the order number %s, not the project number %s: are they swapped in the export?", w, if (w == "runs") "s" else "", lims$order_id, lims$project))
    else if (!in_name(lims$project, where[[w]]))
      checks <- c(checks, sprintf("The project number %s (from the export) is not in the %s name%s: is this the right export?", lims$project, w, if (w == "runs") "s" else ""))
  }
  pp <- sub("^([0-9]+).*", "\\1", prefix)
  if (grepl("^[0-9]+", prefix) && !identical(pp, lims$project))
    checks <- c(checks, sprintf("The run prefix starts with %s but the export's project is %s.", pp, lims$project))
  if (file.exists(file.path(run_dir, paste0(prefix, ".db"))))
    checks <- c(checks, "This run is already loaded: saving a new sheet means Load again with --overwrite (the later steps start over).")

  summary <- list(step = "00_samplesheet", action = if (preview) "lims_preview" else "draft", run_dir = run_dir,
    inputs = list(lims = lims_file, order = args$order, order_source = order_source, data = data_file),
    lims = list(order_id = lims$order_id, project = lims$project, customer = lims$customer, pi = lims$pi, sheet = lims$sheet,
                samples = nrow(lims$samples), spqc_ids = lims$spqc_ids,
                columns = setdiff(names(lims$samples), "ID"), table = lims$samples),
    runs = runs, spike = spike, group_from = dr$group_from, candidates = dr$candidates,
    rows = dr$rows, notes = dr$notes, checks = checks, problems = if (preview) dr$problems else ss_validate(dr$rows, runs))
  write_summary(summary, sd)
  log_decision(run_dir, "00_samplesheet", list(action = summary$action, lims = if (is.null(args$order)) lims_file else paste("PAMLIMS order page", lims$order_id), order_source = order_source, data = data_file, order_id = lims$order_id,
                                               project = lims$project, group_from = dr$group_from, spike = spike), analyst = args$analyst)
  cat(sprintf("Order %s, project %s (%s; PI %s): %d samples in the order, %s\n", lims$order_id, lims$project,
              lims$customer, lims$pi, nrow(lims$samples), if (preview) "LIMS-only preview (no report yet)" else paste(length(runs), "runs in the report")))
  cat("Groups from:", if (nzchar(dr$group_from)) dr$group_from else "(none: the analyst types them)", "\n")
  print(dr$rows[, c(SS_COLS, "lims_name")], row.names = FALSE)
  for (x in c(checks, dr$notes)) cat("  - ", x, "\n", sep = "")
  if (length(summary$problems)) cat(if (preview) "Already visible:\n" else "Not ready to save:\n", paste0("  * ", summary$problems, collapse = "\n"), "\n")
  cat("Review page:", review_samplesheet(run_dir), "\n")
  cat(if (preview) sprintf(">>> Preview only. When the report is in data/input, run the draft: --action=draft %s --data=<report> --prefix=%s\n",
                           if (!is.null(args$order)) paste0("--order=", args$order) else paste0("--lims=", args$lims), prefix)
      else ">>> Waiting for the analyst to edit and save the sheet on the page.\n")

} else if (args$action == "save") {
  if (!file.exists(sfile)) stop("No draft for ", prefix, ": run --action=draft first.", call. = FALSE)
  summ <- fromJSON(sfile, simplifyVector = TRUE)
  if (identical(summ$action, "lims_preview")) stop("This is a LIMS-only preview: run --action=draft with --data=<report> first, then save.", call. = FALSE)
  runs <- summ$runs
  rows <- as.data.frame(summ$rows, check.names = FALSE)
  src <- "draft as it is"
  sheet_json <- NULL
  if (isTRUE(args$from_page) || identical(args$from_page, "TRUE")) {
    pend <- file.path(run_dir, "review", "pending_decision.json")
    if (!file.exists(pend)) stop("--from_page: no decision from the review page (", pend, ")", call. = FALSE)
    pd <- fromJSON(pend, simplifyVector = FALSE)
    if (!identical(pd$step, "00_samplesheet") || !identical(pd$choice, "save")) stop("--from_page: the page decision is not a save of the sample sheet", call. = FALSE)
    sheet_json <- pd$fields$sheet; src <- "review page"
  } else if (!is.null(args$sheet)) { sheet_json <- paste(readLines(abs_path(args$sheet), warn = FALSE), collapse = "\n"); src <- basename(args$sheet) }
  if (!is.null(sheet_json)) {
    ed <- as.data.frame(fromJSON(sheet_json, simplifyVector = TRUE), check.names = FALSE)
    miss <- setdiff(SS_COLS, names(ed)); if (length(miss)) stop("The sheet sent has no column(s): ", paste(miss, collapse = ", "), call. = FALSE)
    ed[] <- lapply(ed, function(x) trimws(as.character(x)))
    i <- match(as.integer(ed$Raw_Order), rows$Raw_Order)
    if (anyNA(i) || nrow(ed) != nrow(rows)) stop("The sheet sent does not have one row per run (Raw_Order 1..", nrow(rows), ")", call. = FALSE)
    before <- rows
    for (k in setdiff(SS_COLS, "Raw_Order")) rows[[k]][i] <- ed[[k]]
    changed <- sum(vapply(setdiff(SS_COLS, "Raw_Order"), function(k) sum(as.character(before[[k]]) != as.character(rows[[k]]), na.rm = TRUE), 0))
    rows <- rows[i, , drop = FALSE]   # the row order sent (groups in blocks, SPQC last)
  } else changed <- 0
  problems <- ss_validate(rows, runs)
  if (length(problems)) {
    summ$rows <- rows; summ$problems <- problems; summ$action <- "draft"
    write_summary(summ, sd)
    pend <- file.path(run_dir, "review", "pending_decision.json")   # set the refused page decision aside, so the page can send again
    if (file.exists(pend)) { done <- file.path(run_dir, "review", "decisions_done"); dir.create(done, showWarnings = FALSE)
      file.rename(pend, file.path(done, paste0(format(Sys.time(), "%Y%m%d_%H%M%S"), "_00_samplesheet_refused.json"))) }
    review_samplesheet(run_dir)
    stop("The sheet is not saved:\n  * ", paste(problems, collapse = "\n  * "), call. = FALSE)
  }
  out <- file.path(run_dir, "samplesheet", sprintf("%s_SampleList_%s.xlsx", summ$lims$project %||% prefix, format(Sys.Date(), "%m%d%y")))
  ss_write(rows, out)
  summ$rows <- rows; summ$problems <- character(0); summ$action <- "save"; summ$saved <- out; summ$source <- src
  write_summary(summ, sd)
  grp <- table(rows$Group)
  log_decision(run_dir, "00_samplesheet", list(action = "save", saved = out, source = src, cells_changed = changed,
                                               groups = as.list(setNames(as.integer(grp), names(grp))),
                                               decided_by = args$decided_by %||% "claude"),
               note = args$note %||% "", analyst = args$analyst)
  cat("Saved:", out, sprintf("(%d cells changed from the draft; %s)\n", changed, src))
  print(rows[, SS_COLS], row.names = FALSE)
  cat("Review page:", review_samplesheet(run_dir), "\n")
  cat(sprintf(">>> Next: Load with --design=%s --prefix=%s\n", out, prefix))
} else stop("--action must be draft or save")
