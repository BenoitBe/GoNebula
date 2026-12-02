# Redundancy reduction, rrvgo algorithm without OrgDb --------------------------
# Information content is computed from the user's own annotation, so any species
# works. As in rrvgo::reduceSimMatrix, terms are clustered (hclust, complete
# linkage) on 1 - semantic similarity and the tree is cut at height = threshold;
# representative ("parent") = term with the lowest FDR in its cluster.

build_semdata <- function(direct, ont) {
  ont_of <- AnnotationDbi::Ontology(GO.db::GOTERM[unique(direct$go)])
  anno <- direct[direct$go %in% names(ont_of)[ont_of == ont], ]
  anno <- data.frame(GENE = anno$gene, GO = anno$go, ONTOLOGY = ont)
  methods::new(methods::getClass("GOSemSimDATA", where = asNamespace("GOSemSim")), keys = unique(anno$GENE), ont = ont, geneAnno = anno,
               IC = utils::getFromNamespace("computeIC", "GOSemSim")(anno, ont),
               metadata = data.frame())
}

reduce_terms <- function(sig, semdata, measure = "Rel", threshold = 0.7) {
  out <- data.frame(ID = sig$ID, cluster = seq_len(nrow(sig)), parent = sig$ID,
                    stringsAsFactors = FALSE)
  ic <- semdata@IC
  ids <- sig$ID[sig$ID %in% names(ic) & is.finite(ic[sig$ID])]
  if (length(ids) < 2) return(out)
  m <- GOSemSim::goSim(ids, ids, semData = semdata, measure = measure)
  m <- matrix(m, ncol = length(ids), dimnames = list(ids, ids))
  m[is.na(m)] <- 0; diag(m) <- 1
  cl <- stats::cutree(stats::hclust(stats::as.dist(1 - m)), h = threshold)
  score <- stats::setNames(-log10(sig$p.adjust), sig$ID)[ids]
  rep_of <- tapply(ids, cl, function(x) x[which.max(score[x])])
  k <- match(ids, out$ID)
  out$cluster[k] <- cl + nrow(sig)          # terms without IC stay singletons
  out$parent[k]  <- rep_of[as.character(cl)]
  out$cluster <- as.integer(factor(out$cluster))
  out
}
