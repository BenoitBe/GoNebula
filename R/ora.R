# Over-representation analysis (one-sided hypergeometric test) ----------------
# Reproduces clusterProfiler::enricher (DOSE 3.28 / clusterProfiler 4.10):
#   N = universe genes annotated in the ontology
#   n = list genes annotated in the ontology (list restricted to the universe)
#   M = term size in the universe, k = list genes in the term
#   p = P(X >= k), X ~ Hypergeometric(M, N - M, n)
#   tested terms: k >= 1 and min_gs_size <= M <= max_gs_size; BH over tested terms.
# Validated against clusterProfiler 4.10.0 outputs (see README, "Validation").

ora_test <- function(genes, t2g, universe, min_gs_size = 10, max_gs_size = 500,
                     p_adjust = "BH") {
  t2g <- t2g[t2g$gene %in% universe, ]
  N <- length(unique(t2g$gene))
  q <- intersect(unique(genes), t2g$gene)
  n <- length(q)
  if (n == 0) return(NULL)
  sets <- split(t2g$gene, t2g$term)
  M <- lengths(sets)
  sets <- sets[M >= min_gs_size & M <= max_gs_size]
  hits <- lapply(sets, function(s) s[s %in% q])
  k <- lengths(hits)
  keep <- k > 0
  if (!any(keep)) return(NULL)
  sets <- sets[keep]; hits <- hits[keep]; k <- k[keep]; M <- lengths(sets)
  p <- stats::phyper(k - 1, M, N - M, n, lower.tail = FALSE)
  res <- data.frame(ID = names(sets), Count = unname(k),
                    GeneRatio = paste0(k, "/", n), BgRatio = paste0(M, "/", N),
                    FoldEnrichment = unname((k / n) / (M / N)),
                    pvalue = unname(p), p.adjust = stats::p.adjust(p, method = p_adjust),
                    stringsAsFactors = FALSE)
  res$geneID <- vapply(hits, function(h) paste(sort(h), collapse = "/"), character(1))
  res <- res[order(res$pvalue, -res$Count), ]
  rownames(res) <- NULL
  attr(res, "n") <- n; attr(res, "N") <- N
  res
}
