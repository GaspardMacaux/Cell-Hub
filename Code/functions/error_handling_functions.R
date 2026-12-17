# ============================================================================
# Error Handling Functions for Cell-Hub
# ============================================================================
# Shared error handling for all server modules (single, multiple, spatial,
# CellChat, trajectory).
#
# Why: in Shiny, an uncaught error inside observe() / observeEvent() closes the
# whole session (grey screen) and the user loses the analysis in progress.
# Shiny offers no global handler that keeps the session alive, so every
# observer body is wrapped in run_safely(), which turns any error into a
# visible notification instead.
#
# Rules:
# - No reactive code in this file (no reactiveVal, observe, output$, session$):
#   observers stay in the *_server.R files.
# - req() and validate() keep their usual silent behaviour.
# - Coverage is checked by tests/check_error_handling.R:
#     Rscript ../tests/check_error_handling.R         # audit
#     Rscript ../tests/check_error_handling.R --fix   # wraps unprotected observers
#
# Author: Gaspard
# Last updated: 2026-10-21
# ============================================================================

# Run an observer body so that an error never closes the session: req()/validate() stops stay silent,
# any other error closes the progress modal and is shown to the user (persistent for user actions)
run_safely <- function(context, expr, persistent = TRUE) {
  tryCatch(expr, error = function(e) {
    if (inherits(e, c("shiny.silent.error", "validation"))) return(invisible(NULL))
    msg <- conditionMessage(e)[1]
    message(sprintf("[%s] ERROR: %s", context, msg))
    removeModal()
    showNotification(sprintf("%s failed: %s", context, msg), type = "error", duration = if (persistent) NULL else 10)
    invisible(NULL)
  })
}

# Numeric field check shared by every module: returns the value (as integer when integer = TRUE) or stops with a message naming
# the field and its range. Empty fields, letters, NA, Inf, decimals for whole numbers and out-of-range values were passed on
# unchecked and gave raw R errors, silent defaults or silently wrong settings
check_number <- function(value, label, min = -Inf, max = Inf, integer = FALSE) {
  ok <- is.numeric(value) && length(value) == 1 && is.finite(value) && value >= min && value <= max && (!integer || value == round(value))
  if (!ok) {
    fmt <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
    range_txt <- if (is.finite(min) && is.finite(max)) sprintf(" between %s and %s", fmt(min), fmt(max))
                 else if (is.finite(min)) sprintf(" of at least %s", fmt(min)) else if (is.finite(max)) sprintf(" of at most %s", fmt(max)) else ""
    stop(sprintf("%s must be %s%s", label, if (integer) "a whole number" else "a number", range_txt), call. = FALSE)
  }
  return(if (integer) as.integer(value) else value)
}

# Same check for several fields at once: a named list of list(value, label, min, max, integer); returns the checked values
check_numbers <- function(specs) {
  return(lapply(specs, function(s) check_number(s$value, s$label, s$min %||% -Inf, s$max %||% Inf, isTRUE(s$integer))))
}

# Prerequisite of a button: FALSE with a warning when the object is missing. req() stopped silently (the button seemed to do
# nothing) and, inside tryCatch(), its silent condition was shown as an empty "...error: " message
need_object <- function(obj, message) {
  if (is.null(obj)) { showNotification(message, type = "warning", duration = 6); return(FALSE) }
  return(TRUE)
}

# readRDS() of an uploaded file with a readable message: an empty, truncated or text file gave the raw "error reading from
# connection" / "unknown input format"
read_rds_upload <- function(path) {
  info <- file.info(path)
  if (is.na(info$size) || info$size == 0) stop("The file is empty: upload a .rds file saved from R or from Cell-Hub", call. = FALSE)
  return(tryCatch(readRDS(path), error = function(e) {
    stop("The file is not a readable R object (.rds): it is truncated or has another format. Upload a .rds file saved from R or from Cell-Hub", call. = FALSE)
  }))
}

# Ranges of every numericInput of the interface, read once from the UI file: id, label, min, max (NA when absent). The servers
# check typed values against the same limits as the interface shows (the browser does not enforce min / max on typed values)
numeric_input_ranges <- function(ui_file) {
  txt <- paste(readLines(ui_file, warn = FALSE), collapse = "\n")
  starts <- gregexpr('numericInput\\(\\s*(inputId\\s*=\\s*)?"[A-Za-z0-9_.]+"', txt)[[1]]
  if (starts[1] == -1) return(data.frame(id = character(0), label = character(0), min = numeric(0), max = numeric(0)))
  rows <- lapply(seq_along(starts), function(i) {
    end <- if (i < length(starts)) starts[i + 1] - 1 else nchar(txt)
    seg <- substr(txt, starts[i], min(end, starts[i] + 500))
    id <- sub('^numericInput\\(\\s*(inputId\\s*=\\s*)?"([A-Za-z0-9_.]+)".*$', "\\2", seg)
    label <- if (grepl('^numericInput\\(\\s*(inputId\\s*=\\s*)?"[^"]+"\\s*,\\s*(label\\s*=\\s*)?"', seg))
      sub('^numericInput\\(\\s*(inputId\\s*=\\s*)?"[^"]+"\\s*,\\s*(label\\s*=\\s*)?"([^"]*)".*$', "\\3", seg) else NA_character_
    num <- function(name) { m <- regmatches(seg, regexpr(paste0("\\b", name, "\\s*=\\s*-?[0-9.]+(e-?[0-9]+)?"), seg)); if (length(m) == 0) NA_real_ else as.numeric(sub(".*=\\s*", "", m)) }
    data.frame(id = id, label = sub(":\\s*$", "", trimws(label)), min = num("min"), max = num("max"), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  return(out[!duplicated(out$id), , drop = FALSE])
}

# Interface limits read once per R process, on first use, from the UI file of the app folder (image: main_ui_docker.R, local
# copy: main_ui.R). Kept here rather than in main_server so that the image and local copies of main_server stay unchanged
.ui_ranges_cache <- new.env(parent = emptyenv())
get_ui_numeric_ranges <- function() {
  if (is.null(.ui_ranges_cache$ranges)) {
    ui_file <- c("main_ui_docker.R", "main_ui.R")[file.exists(c("main_ui_docker.R", "main_ui.R"))][1]
    if (is.na(ui_file)) stop("Interface file (main_ui_docker.R or main_ui.R) not found in the app folder: numeric fields cannot be checked", call. = FALSE)
    .ui_ranges_cache$ranges <- numeric_input_ranges(ui_file)
  }
  return(.ui_ranges_cache$ranges)
}

# Typed value of a numericInput checked against the limits of the interface (ranges from numeric_input_ranges()); max / min
# override missing or too loose interface limits, label overrides the interface label
check_ui_number <- function(value, id, ranges, integer = FALSE, min = NULL, max = NULL, label = NULL) {
  r <- ranges[ranges$id == id, , drop = FALSE]
  lo <- min %||% (if (nrow(r) == 1 && !is.na(r$min)) r$min else -Inf)
  hi <- max %||% (if (nrow(r) == 1 && !is.na(r$max)) r$max else Inf)
  lab <- label %||% (if (nrow(r) == 1 && !is.na(r$label) && nzchar(r$label)) r$label else id)
  return(check_number(value, lab, lo, hi, integer))
}
