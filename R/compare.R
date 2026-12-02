# Cross-group comparison of significant terms ----------------------------------
# Shared term = significant in >= min_groups groups for the same family, list and
# direction, and representative in at least one of them.
# Heatmap value = -log10(FDR); blank when not significant.

compare_groups <- function(res, cfg, groups) {
  outdir <- file.path(cfg$output_dir, "cross_group")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  min_g <- cfg$compare$min_groups; max_terms <- cfg$compare$max_terms
  gl <- cfg$group_label
  res <- res[res$significant, ]
  if (nrow(res) == 0) { log_msg("Comparison: no significant term"); return(invisible(NULL)) }
  res$group <- factor(res$group, levels = groups)
  res$list_dir <- list_label(res$list_name, res$direction, sep = " ")
  key <- paste(res$family, res$list_dir, res$Ontology, res$ID)
  res$n_groups <- as.integer(tapply(as.character(res$group), key, function(x) length(unique(x)))[key])
  res$rep_any <- tapply(res$is_representative, key, any)[key]
  shared <- res[res$n_groups >= min_g & res$rep_any, ]

  wb <- openxlsx::createWorkbook(); hs <- header_style()
  openxlsx::addWorksheet(wb, "README")
  openxlsx::writeData(wb, "README", data.frame(Field = c("Definition", "Values", tools::toTitleCase(gl)), Value = c(
    sprintf("GO terms significant (%s FDR < %.2f) in >= %d %ss for the same gene list and direction, and representative in at least one", cfg$analysis$p_adjust, cfg$analysis$fdr_cutoff, min_g, gl),
    sprintf("FDR_<%s> = adjusted p-value; empty = not significant there", gl),
    paste(groups, collapse = ", "))), headerStyle = hs)
  openxlsx::setColWidths(wb, "README", 1:2, c(12, 140))
  if (nrow(shared)) {
    cols <- c("family", "list_dir", "Ontology", "ID", "Description", "n_groups")
    wide <- stats::reshape(shared[, c(cols, "group", "p.adjust")], idvar = cols, timevar = "group",
                           direction = "wide")
    names(wide) <- sub("^p.adjust\\.", "FDR_", names(wide))
    wide <- wide[order(wide$family, wide$list_dir, wide$Ontology, -wide$n_groups), ]
    u <- shared[!duplicated(paste(shared$family, shared$list_dir, shared$Ontology, shared$ID)), ]
    summ <- stats::aggregate(ID ~ family + list_dir + Ontology + n_groups, u, length)
    names(summ)[5] <- "n_shared_terms"
    openxlsx::addWorksheet(wb, "Summary"); openxlsx::writeData(wb, "Summary", summ, headerStyle = hs)
    openxlsx::addWorksheet(wb, "Shared_terms"); openxlsx::writeData(wb, "Shared_terms", wide, headerStyle = hs)
    openxlsx::freezePane(wb, "Shared_terms", firstRow = TRUE)
  }
  openxlsx::saveWorkbook(wb, file.path(outdir, "GO_cross_group_shared_terms.xlsx"), overwrite = TRUE)
  if (!isTRUE(cfg$plots$enabled)) return(invisible(shared))

  for (fam in unique(shared$family)) for (ont in cfg$analysis$ontologies) {
    d <- shared[shared$family == fam & shared$Ontology == ont, ]
    if (nrow(d) == 0) next
    best <- do.call(rbind, lapply(split(d, d$ID), function(x)
      data.frame(ID = x$ID[1], n = max(x$n_groups), p = min(x$p.adjust))))
    keep <- utils::head(best$ID[order(-best$n, best$p)], max_terms)
    d <- res[res$family == fam & res$Ontology == ont & res$ID %in% keep, ]
    d$TermLab <- paste0(substr(d$Description, 1, 50), " (", d$ID, ")")
    m <- tapply(-log10(d$p.adjust), list(d$TermLab, paste(d$group, d$list_dir)), max)
    m[is.na(m)] <- 0
    ord <- if (nrow(m) > 2) rownames(m)[stats::hclust(stats::dist(m > 0), method = "average")$order] else rownames(m)
    d$TermLab <- factor(d$TermLab, levels = ord)
    d$list_dir <- factor(d$list_dir, levels = unique(res$list_dir[res$family == fam]))
    g <- ggplot2::ggplot(d, ggplot2::aes(list_dir, TermLab, fill = pmin(-log10(p.adjust), 20))) +
      ggplot2::geom_tile(colour = "white") +
      ggplot2::scale_fill_gradient(low = "#c6dbef", high = "#08306b", name = "-log10(FDR)\n(capped at 20)") +
      ggplot2::facet_grid(. ~ group, scales = "free_x", space = "free_x", drop = FALSE) +
      ggplot2::labs(x = NULL, y = NULL, title = sprintf("Shared GO terms across %ss | %s | %s", gl, fam, ont),
                    subtitle = sprintf("Significant in >= %d %ss for the same list; top %d", min_g, gl, max_terms)) +
      ggplot2::theme_bw(base_size = 9) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                     panel.grid = ggplot2::element_blank())
    h <- max(4, 1.8 + 0.17 * length(keep)); w <- 7 + 0.25 * length(unique(paste(d$group, d$list_dir)))
    save_plot(g, file.path(outdir, sprintf("Heatmap_shared_%s_%s", fam, ont)), w, h, cfg)
  }
  log_msg("Comparison: %d shared terms -> %s", length(unique(paste(shared$family, shared$list_dir, shared$ID))), outdir)
  invisible(shared)
}
