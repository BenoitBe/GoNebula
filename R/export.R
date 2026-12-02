# Excel workbooks, summary tables and dotplots --------------------------------

EXCEL_COLS <- c("Ontology", "ID", "Description", "Count", "GeneRatio", "BgRatio",
                "FoldEnrichment", "pvalue", "p.adjust", "cluster", "is_representative",
                "parent", "parent_term", "topGO_p", "Genes")

header_style <- function() openxlsx::createStyle(textDecoration = "bold", fgFill = "#DDEBF7")

method_readme <- function(cfg, group, family, uqc) {
  a <- cfg$analysis; r <- cfg$reduction; t <- cfg$topgo
  data.frame(
    Field = c(tools::toTitleCase(cfg$group_label), "Gene list family", "Method", "Annotation",
              "Universe", "Term size", "Significance", "Directions", "Redundancy",
              "Sensitivity", "Genes", "Versions"),
    Value = c(group, family,
      sprintf("Over-representation analysis, one-sided hypergeometric test (clusterProfiler::enricher model), one run per ontology (%s)", paste(a$ontologies, collapse = ", ")),
      sprintf("%s: direct annotations propagated to all ancestors (GO.db); %d obsolete GO ids dropped", basename(uqc$gene2go), uqc$n_obsolete),
      sprintf("Background genes with >= 1 GO term: %d of %d (%.1f%%)", uqc$n_annot, uqc$n_univ, uqc$pct),
      sprintf("%d to %d annotated universe genes", a$min_gs_size, a$max_gs_size),
      sprintf("%s-adjusted p-value (p.adjust) < %.2f; sheets list significant terms only", a$p_adjust, a$fdr_cutoff),
      sprintf("Up and Down tested separately, All = Up + Down; lists without direction tested as is. ORA run only if >= %d annotated genes (see QC_lists)", a$min_list_genes),
      if (isTRUE(r$enabled)) sprintf("rrvgo algorithm: %s similarity (IC from the annotation above), hclust cut at %.2f; representative (parent) = lowest FDR in cluster", r$measure, r$threshold) else "Not performed",
      if (isTRUE(t$enabled)) sprintf("topGO_p = topGO %s/%s p-value for the same term and list (NA if not tested by topGO)", t$algorithm, t$statistic) else "Not performed",
      "List genes annotated to the term (label in brackets when provided)",
      uqc$versions))
}

export_family <- function(res, qc, uqc, cfg, group, family, list_order, outdir) {
  wb <- openxlsx::createWorkbook(); hs <- header_style()
  openxlsx::addWorksheet(wb, "README")
  openxlsx::writeData(wb, "README", method_readme(cfg, group, family, uqc), headerStyle = hs)
  openxlsx::setColWidths(wb, "README", 1:2, c(18, 130))
  openxlsx::addWorksheet(wb, "QC_lists")
  openxlsx::writeData(wb, "QC_lists", qc[qc$family == family, ], headerStyle = hs)

  rf <- res[res$family == family, ]
  if (nrow(rf)) {
    keys <- unique(rf[, c("list_name", "direction")])
    keys <- keys[order(match(keys$list_name, list_order),
                       match(keys$direction, c("Up", "Down", "All", "none"))), ]
    used <- character()
    for (i in seq_len(nrow(keys))) {
      d <- rf[rf$list_name == keys$list_name[i] & rf$direction == keys$direction[i] &
                rf$significant, EXCEL_COLS]
      d <- d[order(d$Ontology, d$cluster, -d$is_representative, d$p.adjust), ]
      sh <- make.unique(c(used, sheet_name(list_label(keys$list_name[i], keys$direction[i]))))
      sh <- sheet_name(utils::tail(sh, 1)); used <- c(used, sh)
      openxlsx::addWorksheet(wb, sh)
      openxlsx::writeData(wb, sh, d, headerStyle = hs)
      if (nrow(d) > 0) {
        openxlsx::addStyle(wb, sh, openxlsx::createStyle(numFmt = "0.00E+00"),
                           rows = seq_len(nrow(d)) + 1, cols = c(8, 9, 14), gridExpand = TRUE)
        openxlsx::addStyle(wb, sh, openxlsx::createStyle(textDecoration = "bold"),
                           rows = which(d$is_representative) + 1, cols = 3, gridExpand = TRUE, stack = TRUE)
      }
      openxlsx::setColWidths(wb, sh, seq_along(EXCEL_COLS), c(8, 11, 45, 6, 9, 11, 9, 10, 10, 7, 9, 11, 35, 10, 80))
      openxlsx::freezePane(wb, sh, firstRow = TRUE)
    }
  }
  openxlsx::saveWorkbook(wb, file.path(outdir, sprintf("GO_%s_%s.xlsx", group, family)), overwrite = TRUE)
  if (isTRUE(cfg$plots$enabled) && nrow(rf)) plot_family(rf, cfg, group, family, list_order, outdir)
}

save_plot <- function(g, base, w, h, cfg) {
  for (f in cfg$plots$formats) {
    args <- list(filename = paste0(base, ".", f), plot = g, width = w, height = h, limitsize = FALSE)
    if (f %in% c("png", "tiff", "jpeg")) args$dpi <- cfg$plots$dpi
    do.call(ggplot2::ggsave, args)
  }
}

#' Dotplot per direction: representative terms (top N per list x ontology),
#' shown in every list where they are significant.
plot_family <- function(rf, cfg, group, family, list_order, outdir) {
  for (dir_ in unique(rf$direction)) {
    sel <- rf[rf$direction == dir_ & rf$significant & rf$is_representative, ]
    if (nrow(sel) == 0) next
    top <- do.call(rbind, lapply(split(sel, list(sel$list_name, sel$Ontology), drop = TRUE),
                                 function(x) utils::head(x[order(x$p.adjust), ], cfg$plots$top_n)))
    d <- rf[rf$direction == dir_ & rf$significant & rf$ID %in% top$ID, ]
    d$TermLab <- paste0(substr(d$Description, 1, cfg$plots$label_width), " (", d$ID, ")")
    ord <- stats::aggregate(p.adjust ~ TermLab, d, min)
    d$TermLab <- factor(d$TermLab, levels = ord$TermLab[order(-ord$p.adjust)])
    lvl <- intersect(list_order, unique(rf$list_name))
    d$list_name <- factor(d$list_name, levels = lvl)
    d$Ontology <- factor(d$Ontology, levels = cfg$analysis$ontologies)
    g <- ggplot2::ggplot(d, ggplot2::aes(list_name, TermLab, size = Count, colour = -log10(p.adjust))) +
      ggplot2::geom_point() +
      ggplot2::scale_colour_gradient(low = "#9ecae1", high = "#08306b", name = "-log10(FDR)") +
      ggplot2::scale_size_area(max_size = 6, name = "Genes (n)") +
      ggplot2::facet_grid(Ontology ~ ., scales = "free_y", space = "free_y") +
      ggplot2::scale_x_discrete(drop = FALSE) +
      ggplot2::labs(x = NULL, y = NULL,
        title = sprintf("%s | %s | %s", group, family, if (dir_ == "none") "lists" else dir_),
        subtitle = sprintf("ORA, %s FDR < %.2f, %stop %d per list and ontology",
                           cfg$analysis$p_adjust, cfg$analysis$fdr_cutoff,
                           if (isTRUE(cfg$reduction$enabled)) "representative terms, " else "",
                           cfg$plots$top_n)) +
      ggplot2::theme_bw(base_size = 9) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                     strip.text.y = ggplot2::element_text(face = "bold"))
    h <- max(4, 1.5 + 0.17 * length(unique(d$TermLab)))
    w <- 7 + 0.35 * length(lvl)
    save_plot(g, file.path(outdir, sprintf("Dotplot_%s_%s_%s", group, family, dir_)), w, h, cfg)
  }
}

write_summary <- function(res, qc, outdir, group) {
  if (nrow(res) == 0) {
    utils::write.csv(qc, file.path(outdir, sprintf("GO_%s_summary.csv", group)), row.names = FALSE)
    return(invisible(qc))
  }
  s <- stats::aggregate(cbind(n_significant = significant, n_representative = is_representative) ~
                          family + list_name + direction + Ontology, data = res, FUN = sum)
  s <- stats::reshape(s, idvar = c("family", "list_name", "direction"), timevar = "Ontology",
                      direction = "wide")
  s <- merge(qc, s, all.x = TRUE)
  utils::write.csv(s, file.path(outdir, sprintf("GO_%s_summary.csv", group)), row.names = FALSE)
  invisible(s)
}
