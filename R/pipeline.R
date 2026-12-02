# Per-group orchestration: read -> annotate -> test -> reduce -> export -------

list_qc <- function(lists, universe, min_genes) {
  qc <- unique(lists[, c("family", "list_name", "direction")])
  key_l <- paste(lists$family, lists$list_name, lists$direction, sep = "\r")
  key_q <- paste(qc$family, qc$list_name, qc$direction, sep = "\r")
  genes <- split(lists$gene, key_l)[key_q]
  qc$n_genes <- vapply(genes, function(g) sum(!is.na(g)), 1L)
  qc$n_annotated <- vapply(genes, function(g) sum(g %in% universe), 1L)
  qc$pct_annotated <- round(100 * qc$n_annotated / pmax(qc$n_genes, 1), 1)
  qc$status <- ifelse(qc$n_annotated >= min_genes, "run",
                      sprintf("skipped (<%d annotated genes)", min_genes))
  rownames(qc) <- NULL
  qc
}

run_group <- function(group, cfg, annot) {
  gspec <- cfg$groups[[group]]
  a <- cfg$analysis
  log_msg("== %s %s ==", cfg$group_label, group)
  outdir <- file.path(cfg$output_dir, group)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  universe_all <- read_background(gspec$background, cfg$base_dir, group, cfg$id_strip_regex)
  universe <- intersect(universe_all, unique(annot$direct$gene))
  lists <- collect_lists(gspec$lists, cfg$base_dir, group, cfg$id_strip_regex, a$directions)
  outside <- setdiff(stats::na.omit(lists$gene), universe_all)
  if (length(outside))
    log_msg("  warning: %d list genes are absent from the background (excluded)", length(outside))
  list_order <- unique(lists$list_name)
  qc <- list_qc(lists, universe, a$min_list_genes)
  uqc <- list(n_univ = length(universe_all), n_annot = length(universe),
              pct = round(100 * length(universe) / max(length(universe_all), 1), 1),
              gene2go = attr(annot$direct, "source"), n_obsolete = attr(annot$direct, "n_obsolete"),
              versions = gonebula_versions())
  log_msg("  universe: %d background genes, %d with GO (%.1f%%)", uqc$n_univ, uqc$n_annot, uqc$pct)
  if (uqc$pct < 50) log_msg("  warning: low annotation coverage; check that IDs match the gene2GO file (id_strip_regex?)")

  res <- list()
  for (i in which(qc$status == "run")) {
    q <- qc[i, ]
    ids <- intersect(lists$gene[lists$family == q$family & lists$list_name == q$list_name &
                                lists$direction == q$direction], universe)
    for (ont in a$ontologies) {
      r <- ora_test(ids, annot$t2g[[ont]], universe, a$min_gs_size, a$max_gs_size, a$p_adjust)
      if (is.null(r)) next
      r$Description <- go_term_name(r$ID)
      r$Ontology <- ont
      r$significant <- r$p.adjust < a$fdr_cutoff
      r$cluster <- NA_integer_; r$parent <- NA_character_
      if (isTRUE(cfg$reduction$enabled) && any(r$significant)) {
        red <- reduce_terms(r[r$significant, ], annot$semdata[[ont]],
                            cfg$reduction$measure, cfg$reduction$threshold)
        k <- match(red$ID, r$ID)
        r$cluster[k] <- red$cluster; r$parent[k] <- red$parent
      } else if (any(r$significant)) {           # no reduction: every term is its own parent
        r$cluster[r$significant] <- seq_len(sum(r$significant))
        r$parent[r$significant] <- r$ID[r$significant]
      }
      r$parent_term <- ifelse(is.na(r$parent), NA_character_, go_term_name(ifelse(is.na(r$parent), r$ID, r$parent)))
      r$is_representative <- !is.na(r$parent) & r$parent == r$ID
      r$Genes <- vapply(strsplit(r$geneID, "/"), format_genes, "", labels = annot$labels)
      res[[length(res) + 1]] <- cbind(group = group, family = q$family, list_name = q$list_name,
                                      direction = q$direction, n_list_annotated = attr(r, "n"),
                                      N_universe_ontology = attr(r, "N"), r)
    }
    log_msg("  %s | %s | %s: %d genes tested", q$family, q$list_name, q$direction, length(ids))
  }
  res <- if (length(res)) do.call(rbind, res) else empty_results()

  # Sensitivity: topGO
  res$topGO_p <- NA_real_
  if (isTRUE(cfg$topgo$enabled)) {
    log_msg("  topGO %s/%s ...", cfg$topgo$algorithm, cfg$topgo$statistic)
    tg <- topgo_group(lists, qc, universe_all, annot$direct, cfg$topgo, a$ontologies)
    if (!is.null(tg)) {
      tg <- cbind(group = group, tg)
      utils::write.csv(tg, file.path(outdir, sprintf("GO_%s_topGO_all_terms_long.csv", group)), row.names = FALSE)
      kr <- paste(res$family, res$list_name, res$direction, res$ID)
      kt <- paste(tg$family, tg$list_name, tg$direction, tg$ID)
      res$topGO_p <- tg$p_topgo[match(kr, kt)]
    }
  }

  res <- res[, c(setdiff(names(res), "geneID"))]
  utils::write.csv(res, file.path(outdir, sprintf("GO_%s_all_tested_terms_long.csv", group)), row.names = FALSE)
  utils::write.csv(qc, file.path(outdir, sprintf("GO_%s_QC_lists.csv", group)), row.names = FALSE)
  for (fam in unique(qc$family)) export_family(res, qc, uqc, cfg, group, fam, list_order, outdir)
  write_summary(res, qc, outdir, group)
  log_msg("  %d significant terms (%d representative) -> %s", sum(res$significant),
          sum(res$is_representative), outdir)
  invisible(res)
}

empty_results <- function() {
  data.frame(group = character(), family = character(), list_name = character(),
             direction = character(), n_list_annotated = integer(), N_universe_ontology = integer(),
             ID = character(), Count = integer(), GeneRatio = character(), BgRatio = character(),
             FoldEnrichment = numeric(), pvalue = numeric(), p.adjust = numeric(), geneID = character(),
             Description = character(), Ontology = character(), significant = logical(),
             cluster = integer(), parent = character(), parent_term = character(),
             is_representative = logical(), Genes = character(), stringsAsFactors = FALSE)
}

gonebula_versions <- function() {
  pk <- c("GO.db", "AnnotationDbi", "GOSemSim", "topGO", "openxlsx", "ggplot2", "yaml")
  v <- vapply(pk, function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_), "")
  paste(c(sprintf("GoNebula %s", GONEBULA_VERSION), sprintf("R %s", getRversion()),
          sprintf("%s %s", pk[!is.na(v)], v[!is.na(v)])), collapse = ", ")
}

prepare_annotation <- function(cfg) {
  direct <- read_gene2go(cfg$annotation$gene2go, cfg$base_dir, cfg$id_strip_regex)
  ont <- cfg$analysis$ontologies
  list(direct = direct,
       t2g = propagate_annotation(direct, ont),
       semdata = if (isTRUE(cfg$reduction$enabled))
         stats::setNames(lapply(ont, function(o) build_semdata(direct, o)), ont),
       labels = read_labels(cfg$annotation$labels, cfg$base_dir, cfg$id_strip_regex))
}

run_gonebula <- function(config_path, groups = NULL, compare = NULL) {
  cfg <- load_config(config_path)
  if (!is.null(groups)) {
    miss <- setdiff(groups, names(cfg$groups))
    if (length(miss)) stop("Unknown group(s): ", paste(miss, collapse = ", "), call. = FALSE)
  } else groups <- names(cfg$groups)
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  file.copy(cfg$config_file, file.path(cfg$output_dir, "gonebula_config_used.yaml"), overwrite = TRUE)
  annot <- prepare_annotation(cfg)
  res <- lapply(stats::setNames(groups, groups), run_group, cfg = cfg, annot = annot)
  do_compare <- compare %||% isTRUE(cfg$compare$enabled)
  if (do_compare && length(groups) >= max(2, cfg$compare$min_groups))
    compare_groups(do.call(rbind, res), cfg, groups)
  writeLines(c(gonebula_versions(), utils::capture.output(utils::sessionInfo())),
             file.path(cfg$output_dir, "session_info.txt"))
  log_msg("Done: %s", cfg$output_dir)
  invisible(res)
}
