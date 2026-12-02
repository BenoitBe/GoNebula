#!/usr/bin/env Rscript
# =============================================================================
# GoNebula: GO over-representation analysis of gene lists against a custom
# background, for any species with a gene-to-GO annotation.
#
# Usage:
#   Rscript gonebula.R <config.yaml> [--groups=A,B] [--no-compare]
#
# See README.md and config/template.yaml.
# =============================================================================

local({
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  home <- if (length(f)) dirname(normalizePath(f)) else getwd()
  for (s in list.files(file.path(home, "R"), pattern = "\\.R$", full.names = TRUE)) source(s)
})

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) == 0 || any(args %in% c("-h", "--help"))) {
    cat("Usage: Rscript gonebula.R <config.yaml> [--groups=A,B] [--no-compare]\n")
    return(invisible(NULL))
  }
  if (any(args %in% c("-v", "--version"))) { cat("GoNebula", GONEBULA_VERSION, "\n"); return(invisible(NULL)) }
  cfg_path <- args[!grepl("^--", args)][1]
  grp <- sub("^--groups=", "", args[grepl("^--groups=", args)])
  groups <- if (length(grp)) strsplit(grp, ",")[[1]] else NULL
  compare <- if ("--no-compare" %in% args) FALSE else NULL
  suppressPackageStartupMessages({
    for (p in c("yaml", "openxlsx", "ggplot2", "GO.db", "AnnotationDbi", "GOSemSim"))
      if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package: ", p, call. = FALSE)
    library(GO.db)
  })
  run_gonebula(cfg_path, groups = groups, compare = compare)
}

if (sys.nframe() == 0L) main()
