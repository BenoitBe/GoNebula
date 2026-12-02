# GO annotation: read gene2GO, drop obsolete ids, propagate to ancestors -------

#' Read a gene-to-GO file. Works for both layouts, auto-detected:
#'  - wide : gene <tab> GO:0000001,GO:0000002   (separators , ; | or space)
#'  - long : gene <tab> GO:0000001   (one row per annotation)
#' Extra columns are ignored; a header line is detected and skipped.
read_gene2go <- function(spec, base_dir, strip_regex = NULL) {
  if (is.character(spec)) spec <- list(file = spec)
  path <- resolve_path(spec$file, base_dir)
  sep <- spec$sep %||% switch(tolower(tools::file_ext(path)), csv = ",", "\t")
  x <- utils::read.table(path, sep = sep, header = FALSE, quote = "", comment.char = "",
                         colClasses = "character", fill = TRUE)
  gcol <- spec$gene_col %||% 1L; ocol <- spec$go_col %||% 2L
  if (nrow(x) && !grepl("GO:", x[1, ocol])) x <- x[-1, , drop = FALSE]   # header
  terms <- strsplit(x[[ocol]], "[,;| ]+")
  d <- data.frame(gene = rep(clean_ids(x[[gcol]], strip_regex), lengths(terms)),
                  go = trimws(unlist(terms)), stringsAsFactors = FALSE)
  d <- unique(d[grepl("^GO:[0-9]{7}$", d$go) & nzchar(d$gene), ])
  known <- d$go %in% AnnotationDbi::keys(GO.db::GO.db)
  log_msg("gene2GO: %d genes, %d annotations, %d GO ids; %d ids absent from GO.db %s (obsolete) dropped",
          length(unique(d$gene)), nrow(d), length(unique(d$go)), length(unique(d$go[!known])),
          as.character(utils::packageVersion("GO.db")))
  attr_out <- d[known, ]
  attr(attr_out, "n_obsolete") <- length(unique(d$go[!known]))
  attr(attr_out, "source") <- path
  attr_out
}

#' Direct annotations -> one TERM2GENE table per ontology, propagated to all
#' ancestors (true-path rule), using GO.db.
propagate_annotation <- function(direct, ontologies) {
  ont_of <- AnnotationDbi::Ontology(GO.db::GOTERM[unique(direct$go)])
  out <- list()
  for (ont in ontologies) {
    anc_map <- switch(ont, BP = GO.db::GOBPANCESTOR, MF = GO.db::GOMFANCESTOR,
                      CC = GO.db::GOCCANCESTOR, stop("Unknown ontology ", ont))
    d <- direct[direct$go %in% names(ont_of)[ont_of == ont], ]
    a <- as.list(anc_map[unique(d$go)])[d$go]
    full <- data.frame(term = c(d$go, unlist(a, use.names = FALSE)),
                       gene = c(d$gene, rep(d$gene, lengths(a))), stringsAsFactors = FALSE)
    out[[ont]] <- unique(full[full$term != "all", ])
  }
  out
}

go_term_name <- function(ids) {
  n <- AnnotationDbi::Term(GO.db::GOTERM[unique(ids)])
  unname(n[ids])
}
