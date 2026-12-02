# Readers for backgrounds and gene lists ---------------------------------------
# Accepted formats: .xlsx, .csv, .tsv, .txt (one ID per line or tab-delimited).

read_table_any <- function(path, sheet = NULL) {
  ext <- tolower(tools::file_ext(path))
  df <- switch(ext,
    xlsx = openxlsx::read.xlsx(path, sheet = sheet %||% 1, check.names = FALSE,
                               sep.names = " ", skipEmptyRows = TRUE),
    csv  = utils::read.csv(path, check.names = FALSE, colClasses = "character",
                           strip.white = TRUE, na.strings = c("", "NA")),
    tsv  = ,
    tab  = utils::read.delim(path, check.names = FALSE, colClasses = "character",
                             strip.white = TRUE, na.strings = c("", "NA")),
    txt  = {
      first <- readLines(path, n = 1, warn = FALSE)
      if (length(first) && grepl("\t", first)) {
        utils::read.delim(path, check.names = FALSE, colClasses = "character",
                          na.strings = c("", "NA"))
      } else {
        data.frame(gene = readLines(path, warn = FALSE), stringsAsFactors = FALSE)
      }
    },
    stop("Unsupported file type '.", ext, "' for ", path,
         " (use xlsx, csv, tsv or txt)", call. = FALSE))
  if (is.null(df)) df <- data.frame()
  df
}

#' Column selector: NULL -> first column, number -> index, name -> case-insensitive match.
pick_col <- function(df, col, what = "column", path = "") {
  if (is.null(col)) return(1L)
  if (is.numeric(col)) {
    if (col > ncol(df)) stop(sprintf("%s %d not found in %s", what, col, path), call. = FALSE)
    return(as.integer(col))
  }
  i <- which(tolower(names(df)) == tolower(col))
  if (length(i) == 0)
    stop(sprintf("%s '%s' not found in %s. Available: %s", what, col, path,
                 paste(names(df), collapse = ", ")), call. = FALSE)
  i[1]
}

read_background <- function(spec, base_dir, group, strip_regex) {
  if (is.character(spec)) spec <- list(file = spec)
  path <- resolve_path(spec$file, base_dir, group)
  df <- read_table_any(path, spec$sheet)
  ids <- clean_ids(df[[pick_col(df, spec$gene_col, "gene_col", path)]], strip_regex)
  ids <- unique(ids[!is.na(ids) & nzchar(ids)])
  log_msg("  background: %d genes (%s)", length(ids), basename(path))
  ids
}

# Long data.frame: family, list_name, direction, gene ---------------------------
lists_frame <- function(family, list_name, direction, genes) {
  genes <- unique(genes[!is.na(genes) & nzchar(genes)])
  if (length(genes) == 0) genes <- NA_character_      # keep empty lists visible in QC
  data.frame(family = family, list_name = list_name, direction = direction,
             gene = genes, stringsAsFactors = FALSE)
}

#' Split one list by a direction column into Up / Down / All (union).
split_by_direction <- function(df, gcol, dcol, spec, directions, family, list_name) {
  if (is.null(dcol)) return(lists_frame(family, list_name, "none", df[[gcol]]))
  up_v   <- tolower(spec$up_values   %||% c("up", "upregulated", "up-regulated", "+", "1"))
  down_v <- tolower(spec$down_values %||% c("down", "downregulated", "down-regulated", "-", "-1"))
  reg <- tolower(trimws(as.character(df[[dcol]])))
  out <- list()
  for (d in directions) {
    keep <- switch(d, Up = reg %in% up_v, Down = reg %in% down_v, All = rep(TRUE, nrow(df)),
                   stop("Unknown direction '", d, "' (use Up, Down, All)", call. = FALSE))
    if (any(keep)) out[[d]] <- lists_frame(family, list_name, d, df[[gcol]][keep])
  }
  do.call(rbind, out)
}

#' Read one entry of `lists:`. Types:
#'  - table   : long table, one row per gene x list (list_col optional, direction_col optional)
#'  - sheets  : one list per Excel sheet (direction_col optional)
#'  - columns : wide table, one list per column
#'  - file    : a single list (txt one ID per line, or any table + gene_col)
read_list_spec <- function(spec, base_dir, group, strip_regex, directions) {
  path <- resolve_path(spec$file, base_dir, group, required = !isFALSE(spec$required))
  if (is.null(path)) {
    log_msg("  [%s] no file for group %s, skipped", spec$family, group)
    return(NULL)
  }
  type <- spec$type %||% "table"
  family <- spec$family %||% tools::file_path_sans_ext(basename(path))
  rd <- function(sheet = spec$sheet) read_table_any(path, sheet)
  ids_of <- function(df, col) clean_ids(df[[col]], strip_regex)

  out <- switch(type,
    table = {
      df <- rd()
      g <- pick_col(df, spec$gene_col, "gene_col", path); df[[g]] <- ids_of(df, g)
      d <- if (is.null(spec$direction_col)) NULL else pick_col(df, spec$direction_col, "direction_col", path)
      if (is.null(spec$list_col)) {
        split_by_direction(df, g, d, spec, directions, family, spec$name %||% family)
      } else {
        l <- pick_col(df, spec$list_col, "list_col", path)
        do.call(rbind, lapply(unique(stats::na.omit(df[[l]])), function(nm)
          split_by_direction(df[which(df[[l]] == nm), , drop = FALSE], g, d, spec,
                             directions, family, as.character(nm))))
      }
    },
    sheets = {
      if (tolower(tools::file_ext(path)) != "xlsx") stop("type 'sheets' needs an .xlsx file: ", path, call. = FALSE)
      sh <- openxlsx::getSheetNames(path)
      if (!is.null(spec$sheets)) sh <- intersect(sh, spec$sheets)
      do.call(rbind, lapply(sh, function(s) {
        df <- rd(s)
        if (nrow(df) == 0) return(lists_frame(family, s, "none", character()))
        g <- pick_col(df, spec$gene_col, "gene_col", paste0(path, "[", s, "]")); df[[g]] <- ids_of(df, g)
        d <- if (is.null(spec$direction_col)) NULL else pick_col(df, spec$direction_col, "direction_col", path)
        split_by_direction(df, g, d, spec, directions, family, s)
      }))
    },
    columns = {
      df <- rd()
      cols <- spec$columns %||% names(df)
      do.call(rbind, lapply(cols, function(cn)
        lists_frame(family, cn, "none", ids_of(df, pick_col(df, cn, "column", path)))))
    },
    file = {
      df <- rd()
      lists_frame(family, spec$name %||% tools::file_path_sans_ext(basename(path)), "none",
                  ids_of(df, pick_col(df, spec$gene_col, "gene_col", path)))
    },
    stop("Unknown list type '", type, "' (table, sheets, columns, file)", call. = FALSE))
  log_msg("  [%s] %d lists from %s", family,
          nrow(unique(out[, c("list_name", "direction")])), basename(path))
  out
}

collect_lists <- function(specs, base_dir, group, strip_regex, directions) {
  out <- do.call(rbind, lapply(specs, read_list_spec, base_dir = base_dir, group = group,
                               strip_regex = strip_regex, directions = directions))
  if (is.null(out) || nrow(out) == 0) stop("No gene list found for group ", group, call. = FALSE)
  out
}

#' Optional gene labels (e.g. ortholog or symbol) shown next to IDs in outputs.
read_labels <- function(spec, base_dir, strip_regex) {
  if (is.null(spec)) return(NULL)
  if (is.character(spec)) spec <- list(file = spec)
  path <- resolve_path(spec$file, base_dir)
  sep <- spec$sep %||% switch(tolower(tools::file_ext(path)), csv = ",", "\t")
  df <- if (tolower(tools::file_ext(path)) == "xlsx") read_table_any(path, spec$sheet) else
    utils::read.table(path, sep = sep, header = TRUE, quote = "", comment.char = "",
                      colClasses = "character", fill = TRUE, check.names = FALSE)
  gene <- clean_ids(df[[pick_col(df, spec$gene_col, "gene_col", path)]], strip_regex)
  lab  <- trimws(df[[pick_col(df, spec$label_col %||% 2L, "label_col", path)]])
  bad  <- is.na(lab) | !nzchar(lab) | lab %in% (spec$na_values %||% c("NA", "NO HIT", "-"))
  lab  <- lab[!bad]; gene <- gene[!bad]
  log_msg("Labels: %d genes (%s)", length(unique(gene)), basename(path))
  stats::setNames(lab, gene)[!duplicated(gene)]
}

format_genes <- function(genes, labels) {
  genes <- sort(genes)
  if (!is.null(labels)) {
    l <- labels[genes]
    genes <- ifelse(is.na(l), genes, paste0(genes, "(", l, ")"))
  }
  paste(genes, collapse = ", ")
}
