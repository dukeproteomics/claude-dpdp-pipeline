# PAMLIMS order -> the same structure as ss_read_lims() (samplesheet.R), read from the order page (step 00_samplesheet --order).
#
# Login: POST https://staff.pamlims.net/log_in_for_visitor {email_address, password} (as the app's Shiny_PamLims.R), with this
# account's credentials file $DPDP_PAMLIMS_CREDENTIALS (default ~/.pamlims_credentials.rds; make it with
# tools/pamlims_credentials.R). The app's own file (PAMLIMS_LOGIN_PATH) is not used: it belongs to the app's account.
# Page: GET /order?id=<order>. The page hands the whole order to its OrderPageContent component as a JSON string
# (vuetilities.instantiateEntryComponent("OrderPageContent", "<json>")); values are wrapped as String(...) / Date(...).
# Checked 2026-12-08 against the Excel exports of orders 11503, 11548, 11528, 11550: same IDs in the same order, names, notes,
# solvent, volume, pH, project, customer and PI (principalInvestigator = the order's PI; principalInvestigators = all the
# customer's PIs). The Excel button's endpoints (write_/send_sample_details_spreadsheet_for_user) are not called.
# Nothing is written but the cookie jar (a temp file, deleted); the password is never printed or logged.

PAMLIMS_URL <- "https://staff.pamlims.net"
# page sample keys -> the export's column names
PAMLIMS_COLS <- c(id = "ID", name = "Name", notes = "Notes", solvent = "Solvent", volume = "Volume", quantity = "Quantity",
                  ph = "pH", wetWeight = "Wet weight", beadVolume = "Bead volume", residualBuffer = "Residual buffer")

pamlims_cred_path <- function() Sys.getenv("DPDP_PAMLIMS_CREDENTIALS", file.path(Sys.getenv("HOME"), ".pamlims_credentials.rds"))

pamlims_unwrap <- function(v) {
  if (is.null(v)) return(NA_character_)
  if (is.character(v)) return(sub("^(?:String|Date)\\((.*)\\)$", "\\1", v, perl = TRUE))
  v
}

pamlims_order <- function(order_id) {
  order_id <- as.character(order_id)
  if (!grepl("^[0-9]+$", order_id)) stop("The order ID must be a number (got '", order_id, "')", call. = FALSE)
  cp <- pamlims_cred_path()
  if (!file.exists(cp)) stop("No PAMLIMS login for this account (", cp, "). Make it in a terminal: Rscript tools/pamlims_credentials.R", call. = FALSE)
  cr <- tryCatch(readRDS(cp), error = function(e) stop("Cannot read the PAMLIMS login file ", cp, ": ", conditionMessage(e), call. = FALSE))
  if (!nzchar(cr$email %||% "") || !nzchar(cr$password %||% "")) stop("The PAMLIMS login file has no email or password: run tools/pamlims_credentials.R again", call. = FALSE)
  jar <- tempfile(fileext = ".cookies"); on.exit(unlink(jar), add = TRUE)
  login <- httr2::request(PAMLIMS_URL) |> httr2::req_url_path("log_in_for_visitor") |> httr2::req_cookie_preserve(jar) |>
    httr2::req_body_json(list(email_address = cr$email, password = cr$password)) |> httr2::req_timeout(30) |>
    httr2::req_error(is_error = function(r) FALSE) |> httr2::req_perform()
  rm(cr)
  if (httr2::resp_status(login) >= 400) stop("PAMLIMS login failed (HTTP ", httr2::resp_status(login), "): check the login with tools/pamlims_credentials.R", call. = FALSE)
  page <- httr2::request(PAMLIMS_URL) |> httr2::req_url_path("order") |> httr2::req_url_query(id = order_id) |>
    httr2::req_cookie_preserve(jar) |> httr2::req_timeout(30) |> httr2::req_error(is_error = function(r) FALSE) |> httr2::req_perform()
  if (httr2::resp_status(page) >= 400) stop("PAMLIMS order ", order_id, ": HTTP ", httr2::resp_status(page), call. = FALSE)
  html <- httr2::resp_body_string(page, encoding = "UTF-8")
  d <- pamlims_parse_order(html)
  if (is.null(d)) stop("PAMLIMS order ", order_id, ": the page has no order data. Not logged in, no access to this order, or the LIMS page changed (pipeline/pamlims.R).", call. = FALSE)
  if (!identical(as.character(d$id), order_id)) stop("PAMLIMS returned order ", d$id, " for order ", order_id, call. = FALSE)
  pamlims_to_lims(d)
}

# The OrderPageContent JSON from the page's HTML (NULL if it isn't there).
pamlims_parse_order <- function(html) {
  m <- regmatches(html, regexec('instantiateEntryComponent\\("OrderPageContent", "((?:[^"\\\\]|\\\\.)*)"', html, perl = TRUE))[[1]]
  if (length(m) < 2) return(NULL)
  lit <- gsub("\\\\'", "'", m[2])                       # a JS string literal: \' is not a JSON escape
  txt <- tryCatch(jsonlite::fromJSON(paste0('"', lit, '"')), error = function(e) NULL)
  if (is.null(txt)) return(NULL)
  tryCatch(jsonlite::fromJSON(txt, simplifyVector = FALSE), error = function(e) NULL)
}

pamlims_to_lims <- function(d) {
  sm <- d$samples
  if (!length(sm)) stop("PAMLIMS order ", d$id, " has no samples yet", call. = FALSE)
  sm <- sm[order(vapply(sm, function(x) as.numeric(x$indexInOrder %||% NA), 0))]
  keys <- intersect(names(PAMLIMS_COLS), unique(unlist(lapply(sm, names))))
  t <- as.data.frame(lapply(setNames(keys, PAMLIMS_COLS[keys]), function(k)
    vapply(sm, function(x) { v <- pamlims_unwrap(x[[k]]); if (length(v) != 1 || is.na(v)) NA_character_ else trimws(as.character(v)) }, "")),
    check.names = FALSE, stringsAsFactors = FALSE)
  t <- t[!is.na(t$ID) & nzchar(t$ID), c("ID", "Name", setdiff(names(t), c("ID", "Name"))), drop = FALSE]
  t$Name[is.na(t$Name)] <- ""
  pi <- d$principalInvestigator$name %||% if (isTRUE(d$customerIsPrincipalInvestigator)) d$customerName else NULL
  list(file = NA_character_, sheet = paste(pamlims_unwrap(d$details$sampleFormat %||% "?"), "(PAMLIMS order page)"),
       order_id = as.character(d$id), project = if (is.null(d$projectNumber)) NA_character_ else as.character(d$projectNumber),
       customer = pamlims_unwrap(d$customerName), pi = if (is.null(pi)) NA_character_ else pamlims_unwrap(pi),
       label = pamlims_unwrap(d$label), status = pamlims_unwrap(d$status),
       samples = t, spqc_ids = t$ID[grepl(SPQC_RE, t$Name, ignore.case = TRUE)])
}

`%||%` <- function(a, b) if (is.null(a)) b else a
