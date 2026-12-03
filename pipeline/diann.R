# DIA-NN precursor reports (report.parquet, DIA-NN 2.x) -> a precursor table with the Spectronaut export's column names, so Load
# (the app's load_unknown_data_bg / precursor_to_precursor_bg), Parameters, every Filter option and the later steps run unchanged.
#
# Values: Precursor.Quantity where the run-specific precursor q-value (Q.Value) <= q and the run-specific protein group q-value
# (PG.Q.Value) <= pg_q, and the precursor and its protein group pass global_q across the experiment (Global.Q.Value,
# Global.PG.Q.Value); anything else is missing (DIA-NN does not fill values, so the export loads as Spectronaut "raw").
# Identity at 1% global with values at run q <= 0.05 (search with --qvalue 0.05) works like Spectronaut's default: in the 10658 test
# most values DIA-NN drops at run q 1% were real signal just past the cutoff (PLAN.md).
# Run-wise EG.Qvalue (= Q.Value) and EG.ApexRT (= RT) columns are written too: Load's fill check and the RT normalizations use them.
#
# Column mapping (Spectronaut <- DIA-NN):
#   PG.ProteinGroups / PG.ProteinAccessions <- Protein.Group;  PG.Genes <- Genes;  PG.ProteinNames <- Protein.Names
#   PG.ProteinDescriptions <- FASTA description of each group member (report.protein_description.tsv), unique, ";"-joined
#   PG.Organisms           <- OS= of each member in the FASTA headers, unique, ";"-joined (as Spectronaut writes it)
#   PEP.StrippedSequence <- Stripped.Sequence;  PEP.PeptidePosition <- 1-based start in each group member, ";"-joined
#   PEP.IsProteinGroupSpecific <- True when every protein that contains the peptide (Protein.Ids) is in its group
#   EG.ModifiedSequence / EG.PrecursorId <- Modified.Sequence with UniMod ids as Spectronaut modification names, "_SEQ_" and "_SEQ_.z"
#   "[i] <run>.raw.EG.TotalQuantity (Settings)" <- Precursor.Quantity (search with --no-norm: the pipeline normalizes)
# Sample columns follow the design's Raw_Order (each design ID must match exactly one run, same rules as Load's sample ID check).
# PTM / phospho reports (UniMod:21) are refused for now: the app's PTM path needs Spectronaut's EG.PTMProbabilities.

DIANN_MODS <- c("UniMod:4" = "Carbamidomethyl (C)", "UniMod:35" = "Oxidation (M)", "UniMod:1" = "Acetyl (Protein N-term)",
                "UniMod:7" = "Deamidation (NQ)", "UniMod:28" = "Gln->pyro-Glu", "UniMod:27" = "Glu->pyro-Glu", "UniMod:121" = "GlyGly (K)")

diann_is_report <- function(path) {
  grepl("\\.parquet$", path, ignore.case = TRUE) &&
    all(c("Run", "Precursor.Id", "Precursor.Quantity", "Q.Value") %in% names(arrow::open_dataset(path)$schema))
}

# FASTA files: from --fasta (comma-separated), else from the DIA-NN command line in report.log.txt next to the report.
diann_fasta_files <- function(report, fasta = NULL) {
  if (!is.null(fasta) && nzchar(fasta)) return(normalizePath(strsplit(fasta, ",")[[1]], mustWork = TRUE))
  log <- sub("\\.parquet$", ".log.txt", report)
  if (!file.exists(log)) return(character(0))
  cmd <- grep("--fasta ", readLines(log, warn = FALSE), value = TRUE, fixed = TRUE)[1]
  if (is.na(cmd)) return(character(0))
  f <- regmatches(cmd, gregexpr("--fasta\\s+\\S+", cmd))[[1]]
  f <- sub("^--fasta\\s+", "", f)
  f[file.exists(f)]
}

diann_fasta_info <- function(files) {
  out <- list()
  for (f in files) {
    h <- grep("^>", readLines(f, warn = FALSE), value = TRUE)
    acc <- sub("^>[a-z]+\\|([^|]+)\\|.*", "\\1", h)
    os <- ifelse(grepl(" OS=", h), sub(" (OX|GN|PE|SV)=.*$", "", sub(".* OS=", "", h)), NA_character_)
    out[[f]] <- data.frame(acc = acc, os = os)
  }
  d <- do.call(rbind, out); d[!duplicated(d$acc), ]
}

diann_run_version <- function(report) {
  log <- sub("\\.parquet$", ".log.txt", report)
  if (!file.exists(log)) return(NA_character_)
  v <- grep("^DIA-NN [0-9]", readLines(log, n = 5, warn = FALSE), value = TRUE)[1]
  if (is.na(v)) NA_character_ else sub("\\s+\\(.*$", "", v)
}

# Map each design ID (in Raw_Order) to one run name. Same matching as Load's sample ID check.
diann_match_runs <- function(design, runs) {
  d <- design[order(design$Raw_Order), ]
  hit <- lapply(d$ID, function(id) {
    parts <- strsplit(as.character(id), "_")[[1]]
    col <- paste0(runs, ".raw")
    ok <- if (length(parts) > 1) {
      grepl(paste0(parts[1], "_0*", parts[2], "(_|\\.)"), col) |
        (grepl(parts[1], col, fixed = TRUE) & grepl(paste0("_0*", parts[2], "\\.raw$"), col))
    } else grepl(parts[1], col, fixed = TRUE)
    runs[ok]
  })
  n <- lengths(hit)
  problems <- c(
    if (any(n == 0)) sprintf("no DIA-NN run matches design ID(s) %s", paste(d$ID[n == 0], collapse = ", ")),
    if (any(n > 1)) sprintf("design ID(s) %s match more than one run", paste(d$ID[n > 1], collapse = ", ")),
    if (all(n == 1) && anyDuplicated(unlist(hit))) "two design IDs match the same run",
    if (all(n == 1) && length(setdiff(runs, unlist(hit)))) sprintf("DIA-NN run(s) not in the design: %s", paste(setdiff(runs, unlist(hit)), collapse = ", ")))
  list(runs = if (all(n == 1)) unlist(hit) else NULL, problems = problems, ids = d$ID)
}

# Returns list(table = data.frame in Spectronaut layout, info = list for the Load summary).
diann_to_sp <- function(report, design, fasta = NULL, q = 0.01, pg_q = 0.01, global_q = 0.01) {
  cols <- c("Run", "Precursor.Id", "Modified.Sequence", "Stripped.Sequence", "Precursor.Charge", "Protein.Ids", "Protein.Group",
            "Protein.Names", "Genes", "Precursor.Quantity", "Q.Value", "PG.Q.Value", "Global.Q.Value", "Global.PG.Q.Value", "RT")
  d <- as.data.frame(arrow::read_parquet(report, col_select = dplyr::all_of(cols)))
  if (any(grepl("UniMod:21", d$Modified.Sequence, fixed = TRUE)))
    stop("This DIA-NN report has phospho (UniMod:21). PTM reports aren't supported yet: the app's PTM path needs Spectronaut's EG.PTMProbabilities.", call. = FALSE)
  runs_all <- unique(d$Run)
  m <- diann_match_runs(design, runs_all)
  if (length(m$problems)) stop("DIA-NN runs don't match the design: ", paste(m$problems, collapse = "; "), call. = FALSE)
  runs <- m$runs

  # one row per precursor; protein assignment is global in DIA-NN
  pre <- d[!duplicated(d$Precursor.Id), c("Precursor.Id", "Modified.Sequence", "Stripped.Sequence", "Precursor.Charge",
                                          "Protein.Ids", "Protein.Group", "Protein.Names", "Genes")]
  keep <- d$Q.Value <= q & d$PG.Q.Value <= pg_q & d$Global.Q.Value <= global_q & d$Global.PG.Q.Value <= global_q &
    is.finite(d$Precursor.Quantity) & d$Precursor.Quantity > 0
  max_q <- max(d$Q.Value, na.rm = TRUE)
  wide <- function(v, sel = rep(TRUE, nrow(d))) {
    M <- matrix(NA_real_, nrow(pre), length(runs))
    i <- match(d$Precursor.Id[sel], pre$Precursor.Id); j <- match(d$Run[sel], runs)
    M[cbind(i, j)] <- v[sel]; M
  }
  Q <- wide(d$Precursor.Quantity, keep); V <- wide(d$Q.Value); RT <- wide(d$RT)
  has <- rowSums(!is.na(Q)) > 0
  pre <- pre[has, ]; Q <- Q[has, , drop = FALSE]; V <- V[has, , drop = FALSE]; RT <- RT[has, , drop = FALSE]

  # modified sequence in Spectronaut notation
  ms <- pre$Modified.Sequence
  ids <- unique(unlist(regmatches(ms, gregexpr("UniMod:[0-9]+", ms))))
  for (u in ids) ms <- gsub(paste0("(", u, ")"), paste0("[", if (u %in% names(DIANN_MODS)) DIANN_MODS[[u]] else u, "]"), ms, fixed = TRUE)
  unknown <- setdiff(ids, names(DIANN_MODS))

  # protein annotation
  desc_file <- sub("\\.parquet$", ".protein_description.tsv", report)
  pdsc <- if (file.exists(desc_file)) as.data.frame(data.table::fread(desc_file, sep = "\t", quote = "")) else NULL
  ffiles <- diann_fasta_files(report, fasta)
  fin <- if (length(ffiles)) diann_fasta_info(ffiles) else NULL
  groups <- unique(pre$Protein.Group)
  members <- strsplit(groups, ";", fixed = TRUE)
  join_u <- function(x) paste(unique(x[!is.na(x) & nzchar(x)]), collapse = ";")
  g_desc <- if (!is.null(pdsc)) vapply(members, function(a) join_u(pdsc$Description[match(a, pdsc$Protein.Id)]), "") else rep("", length(groups))
  g_org <- if (!is.null(fin)) vapply(members, function(a) join_u(fin$os[match(a, fin$acc)]), "") else rep("", length(groups))
  gi <- match(pre$Protein.Group, groups)

  # peptide position in each group member, and group specificity
  seqs <- if (!is.null(pdsc)) setNames(pdsc$Sequence, pdsc$Protein.Id) else NULL
  pos <- if (!is.null(seqs)) mapply(function(g, s) {
    a <- strsplit(g, ";", fixed = TRUE)[[1]]
    paste(vapply(a, function(x) { p <- regexpr(s, seqs[[x]] %||% "", fixed = TRUE); if (p > 0) as.character(p) else "" }, ""), collapse = ";")
  }, pre$Protein.Group, pre$Stripped.Sequence, USE.NAMES = FALSE) else rep("", nrow(pre))
  specific <- mapply(function(ids, g) all(strsplit(ids, ";", fixed = TRUE)[[1]] %in% strsplit(g, ";", fixed = TRUE)[[1]]),
                     pre$Protein.Ids, pre$Protein.Group, USE.NAMES = FALSE)

  out <- data.frame(
    PG.ProteinGroups = pre$Protein.Group, PG.ProteinAccessions = pre$Protein.Group, PG.Genes = pre$Genes,
    PG.Organisms = g_org[gi], PG.ProteinDescriptions = g_desc[gi], PG.ProteinNames = pre$Protein.Names,
    PEP.StrippedSequence = pre$Stripped.Sequence, PEP.PeptidePosition = pos,
    PEP.IsProteinGroupSpecific = ifelse(specific, "True", "False"),
    EG.PrecursorId = paste0("_", ms, "_.", pre$Precursor.Charge), EG.ModifiedSequence = paste0("_", ms, "_"),
    check.names = FALSE, stringsAsFactors = FALSE)
  for (j in seq_along(runs)) {
    p <- sprintf("[%d] %s.raw.", j, runs[j])
    out[[paste0(p, "EG.ApexRT")]] <- RT[, j]
    out[[paste0(p, "EG.Qvalue")]] <- V[, j]
    out[[paste0(p, "EG.TotalQuantity (Settings)")]] <- Q[, j]
  }
  out <- out[order(out$PG.ProteinGroups, out$EG.PrecursorId), ]

  notes <- c(
    sprintf("DIA-NN report converted to the Spectronaut precursor layout: Precursor.Quantity where run Q.Value <= %s and PG.Q.Value <= %s, global precursor and protein q <= %s.", q, pg_q, global_q),
    if (q > max_q + 1e-9) sprintf("The report only goes up to run q %.3g (DIA-NN --qvalue), so --diann_qvalue=%s keeps nothing extra: search with --qvalue %s for that.", max_q, q, q),
    if (!length(ffiles)) "FASTA files not found (no --fasta and none in report.log.txt): PG.Organisms is empty, so organism-based normalization subsets won't work.",
    if (is.null(pdsc)) "report.protein_description.tsv not found: protein descriptions and peptide positions are empty.",
    if (length(unknown)) sprintf("Modifications without a Spectronaut name kept as [UniMod:n]: %s.", paste(unknown, collapse = ", ")))
  info <- list(report = normalizePath(report), version = diann_run_version(report), fasta = ffiles, q_value = q, pg_q_value = pg_q,
               global_q_value = global_q, report_max_q = max_q,
               runs = runs, design_ids = m$ids, rows_in_report = nrow(d), precursors = nrow(out),
               values = sum(!is.na(Q)), dropped_by_qvalue = sum(!keep), precursors_without_values = sum(!has),
               protein_groups = length(groups), not_group_specific = sum(!specific), unknown_mods = unknown, notes = notes)
  list(table = out, info = info)
}
