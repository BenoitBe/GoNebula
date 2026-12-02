#!/usr/bin/env Rscript
# Builds the small synthetic data set used by example/config.yaml and the tests.
# Fake genes (Gene0001...), real GO ids, planted enrichments:
#   Heat lists, Up   : response to heat, protein folding, unfolded protein binding, ER
#   Heat lists, Down : photosynthesis, chlorophyll binding, thylakoid membrane, photosystem II
# Run from the repository root: Rscript example/make_example_data.R

set.seed(42)
out <- file.path("example", "data")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

pool <- c(
  # BP
  "GO:0009409", "GO:0006412", "GO:0006979", "GO:0009737", "GO:0006355", "GO:0055085",
  "GO:0005975", "GO:0006629", "GO:0009733", "GO:0006468", "GO:0042542", "GO:0015995",
  "GO:0006511", "GO:0009644",
  # MF
  "GO:0005524", "GO:0003700", "GO:0004672", "GO:0003735", "GO:0004601", "GO:0046872",
  "GO:0022857", "GO:0016787",
  # CC
  "GO:0005737", "GO:0005634", "GO:0005886", "GO:0005840", "GO:0005829", "GO:0005739")
heat  <- c("GO:0009408", "GO:0006457", "GO:0051082", "GO:0005783")
photo <- c("GO:0015979", "GO:0019684", "GO:0016168", "GO:0009535", "GO:0009523")

n <- 2000
genes <- sprintf("Gene%04d", seq_len(n))
heat_genes  <- genes[1:60]
photo_genes <- genes[61:130]
annot <- lapply(genes, function(g) {
  t <- sample(pool, sample(1:4, 1))
  if (g %in% heat_genes)  t <- c(t, sample(heat, sample(2:4, 1)))
  if (g %in% photo_genes) t <- c(t, sample(photo, sample(2:5, 1)))
  if (runif(1) < 0.04) t <- c(t, sample(c(heat, photo), 1))   # background noise
  unique(t)
})
annotated <- runif(n) > 0.1          # ~10 % of genes without GO annotation
g2g <- data.frame(gene = genes, go = vapply(annot, paste, "", collapse = ","))[annotated, ]
# add a transcript suffix to show id_strip_regex at work
g2g$gene <- paste0(g2g$gene, ".1")
write.table(g2g, file.path(out, "gene2go.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)

labels <- data.frame(gene_id = genes, symbol = sprintf("SYM%04d", seq_len(n)))
labels$symbol[1:60] <- sprintf("HSP-like%02d", 1:60)
labels$symbol[61:130] <- sprintf("PHOTO-like%02d", 1:70)
write.table(labels, file.path(out, "labels.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

pick <- function(x, k) sample(x, min(k, length(x)))
other <- genes[131:n]
for (grp in c("leaf", "root")) {
  bg <- sort(c(genes[1:130], sample(other, if (grp == "leaf") 1500 else 1200)))
  writeLines(c("gene_id", bg), file.path(out, sprintf("background_%s.csv", grp)))
  strength <- if (grp == "leaf") 1 else 0.6
  rows <- list()
  for (cond in c("T1", "T2", "T3")) {
    up   <- c(pick(heat_genes, round(30 * strength)), pick(setdiff(bg, c(heat_genes, photo_genes)), 25))
    down <- c(pick(photo_genes, round(35 * strength * (cond != "T3"))), pick(setdiff(bg, c(heat_genes, photo_genes)), 25))
    rows[[cond]] <- rbind(data.frame(gene_id = up, condition = cond, regulation = "Up"),
                          data.frame(gene_id = down, condition = cond, regulation = "Down"))
  }
  write.csv(do.call(rbind, rows), file.path(out, sprintf("DEGs_%s.csv", grp)), row.names = FALSE)
  # one list per sheet (already oriented), e.g. clusters or memory patterns
  wb <- openxlsx::createWorkbook()
  for (s in c("Pattern_A_Up", "Pattern_B_Down", "Pattern_C_small")) {
    rest <- setdiff(bg, c(heat_genes, photo_genes))
    ids <- switch(s, Pattern_A_Up = c(pick(heat_genes, 20), pick(rest, 20)),
                  Pattern_B_Down = c(pick(photo_genes, 25), pick(rest, 20)),
                  Pattern_C_small = pick(rest, 6))
    openxlsx::addWorksheet(wb, s)
    openxlsx::writeData(wb, s, data.frame(gene_id = ids))
  }
  openxlsx::saveWorkbook(wb, file.path(out, sprintf("patterns_%s.xlsx", grp)), overwrite = TRUE)
}
message("Example data written to ", out)
