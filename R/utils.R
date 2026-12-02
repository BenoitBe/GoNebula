# Small helpers shared by all modules -----------------------------------------

GONEBULA_VERSION <- "0.1.0"

`%||%` <- function(a, b) if (is.null(a)) b else a

log_msg <- function(...) message(sprintf(...))

#' Resolve a path from the config: `{group}` placeholder, relative to the
#' config file, glob patterns allowed (first match used, Office lock files ignored).
resolve_path <- function(p, base_dir, group = NULL, required = TRUE) {
  if (is.null(p) || is.na(p) || !nzchar(p)) return(NULL)
  if (!is.null(group)) p <- gsub("{group}", group, p, fixed = TRUE)
  p <- path.expand(p)
  if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(base_dir, p)
  hits <- Sys.glob(p)
  if (length(hits) == 0 && file.exists(p)) hits <- p   # names with glob metacharacters
  hits <- hits[!grepl("^~\\$", basename(hits))]
  if (length(hits) == 0) {
    if (required) stop("No file matches: ", p, call. = FALSE)
    return(NULL)
  }
  if (length(hits) > 1) warning("Several files match ", p, "; using ", hits[1], call. = FALSE)
  normalizePath(hits[1])
}

#' Normalise gene identifiers: trim, optional regex removal (e.g. transcript suffix).
clean_ids <- function(x, strip_regex = NULL) {
  x <- trimws(as.character(x))
  if (!is.null(strip_regex) && nzchar(strip_regex)) x <- sub(strip_regex, "", x, perl = TRUE)
  x
}

#' Safe Excel sheet name (31 characters, no []:*?/\).
sheet_name <- function(x) substr(gsub("[][*?:/\\\\]", "", x), 1, 31)

#' Label of a list x direction, used for sheet names and plot columns.
list_label <- function(list_name, direction, sep = "_") {
  ifelse(direction == "none", list_name, paste(list_name, direction, sep = sep))
}
