# Sensitivity analysis with topGO (optional, needs the topGO package) ---------
# topGO handles the GO graph itself, so it receives the direct annotations.

topgo_available <- function() requireNamespace("topGO", quietly = TRUE)

run_topgo <- function(genes, universe, gene2go_list, ont, cfg) {
  all_genes <- factor(as.integer(universe %in% genes), levels = c(0, 1))
  names(all_genes) <- universe
  god <- suppressMessages(methods::new("topGOdata", ontology = ont, allGenes = all_genes,
                                       annot = topGO::annFUN.gene2GO, gene2GO = gene2go_list,
                                       nodeSize = cfg$node_size))
  r_w  <- suppressMessages(topGO::runTest(god, algorithm = cfg$algorithm, statistic = cfg$statistic))
  r_cl <- suppressMessages(topGO::runTest(god, algorithm = "classic", statistic = cfg$statistic))
  s_w <- topGO::score(r_w); s_cl <- topGO::score(r_cl)
  if (length(s_w) == 0) return(NULL)
  ids <- names(s_w)
  st <- topGO::termStat(god, ids)
  sig <- topGO::sigGenes(god)
  data.frame(Ontology = ont, ID = ids, Annotated = st$Annotated, Significant = st$Significant,
             Expected = st$Expected, p_topgo = unname(s_w), p_classic = unname(s_cl[ids]),
             n_list_annotated = length(sig), stringsAsFactors = FALSE)
}

#' topGO for every list x ontology of one group; returns a long table.
topgo_group <- function(lists, qc, universe, direct, cfg, ontologies) {
  if (!topgo_available()) {
    warning("topgo.enabled is true but the topGO package is not installed; skipped", call. = FALSE)
    return(NULL)
  }
  invisible(utils::capture.output(suppressPackageStartupMessages(library(topGO))))   # needs GO<ont>Term objects attached
  g2g <- split(direct$go, direct$gene)
  g2g <- g2g[names(g2g) %in% universe]
  univ <- intersect(universe, names(g2g))
  out <- list()
  for (i in which(qc$status == "run")) {
    q <- qc[i, ]
    ids <- lists$gene[lists$family == q$family & lists$list_name == q$list_name &
                      lists$direction == q$direction]
    for (ont in ontologies) {
      r <- run_topgo(ids, univ, g2g, ont, cfg)
      if (is.null(r)) next
      out[[length(out) + 1]] <- cbind(family = q$family, list_name = q$list_name,
                                      direction = q$direction, r)
    }
  }
  res <- do.call(rbind, out)
  if (!is.null(res)) {
    res$Term <- go_term_name(res$ID)
    res$significant <- res$p_topgo < cfg$p_cutoff & res$Significant >= cfg$min_sig
  }
  res
}
