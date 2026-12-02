tmp <- function(ext) tempfile(fileext = ext)

test_that("gene2GO wide and long layouts give the same annotation", {
  w <- tmp(".tsv"); l <- tmp(".tsv")
  writeLines(c("gene\tgo", "a.1\tGO:0009408,GO:0006457", "b.1\tGO:0015979"), w)
  writeLines(c("a.1\tGO:0009408", "a.1\tGO:0006457", "b.1\tGO:0015979", "b.1\tGO:9999999"), l)
  dw <- read_gene2go(w, dirname(w), "\\.[0-9]+$"); dl <- read_gene2go(l, dirname(l), "\\.[0-9]+$")
  key <- function(d) sort(paste(d$gene, d$go))
  expect_equal(key(dw), key(dl))           # GO:9999999 is unknown -> dropped
  expect_setequal(dw$gene, c("a", "b"))
})

test_that("propagation adds ancestors within the right ontology", {
  d <- data.frame(gene = "a", go = "GO:0009408")         # response to heat
  t2g <- propagate_annotation(d, c("BP", "MF"))
  expect_true("GO:0006950" %in% t2g$BP$term)             # response to stress
  expect_false("all" %in% t2g$BP$term)
  expect_equal(nrow(t2g$MF), 0)
})

test_that("table lists are split by condition and direction", {
  f <- tmp(".csv")
  write.csv(data.frame(id = c("a", "b", "c", "d", "e"), cond = c("X", "X", "X", "Y", "Y"),
                       reg = c("Up", "Down", "up", "Down", "NS")), f, row.names = FALSE)
  spec <- list(family = "F", type = "table", file = basename(f), gene_col = "id",
               list_col = "cond", direction_col = "reg")
  x <- read_list_spec(spec, dirname(f), "g", NULL, c("Up", "Down", "All"))
  expect_setequal(x$gene[x$list_name == "X" & x$direction == "Up"], c("a", "c"))
  expect_setequal(x$gene[x$list_name == "Y" & x$direction == "All"], c("d", "e"))
  expect_false(any(x$list_name == "Y" & x$direction == "Up"))
})

test_that("sheets, columns and single-file lists are read", {
  f <- tmp(".xlsx"); wb <- openxlsx::createWorkbook()
  for (s in c("S1", "S2")) { openxlsx::addWorksheet(wb, s); openxlsx::writeData(wb, s, data.frame(Gene = paste0(s, 1:3))) }
  openxlsx::saveWorkbook(wb, f)
  x <- read_list_spec(list(family = "M", type = "sheets", file = f, gene_col = "gene"), "/", "g", NULL, "All")
  expect_equal(unique(x$list_name), c("S1", "S2")); expect_true(all(x$direction == "none"))

  w <- tmp(".tsv"); write.table(data.frame(L1 = c("a", "b"), L2 = c("c", NA)), w, sep = "\t", row.names = FALSE, quote = FALSE)
  y <- read_list_spec(list(family = "W", type = "columns", file = w), "/", "g", NULL, "All")
  expect_equal(sort(y$gene[y$list_name == "L2"]), "c")

  t <- tmp(".txt"); writeLines(c("a.2", "b.2", ""), t)
  z <- read_list_spec(list(family = "T", type = "file", file = t, name = "mylist"), "/", "g", "\\.[0-9]+$", "All")
  expect_equal(sort(z$gene), c("a", "b"))
})

test_that("the {group} placeholder and globs are resolved", {
  d <- tempfile(); dir.create(file.path(d, "leaf"), recursive = TRUE)
  writeLines("x", file.path(d, "leaf", "bg_2024.txt"))
  expect_match(resolve_path("{group}/bg_*.txt", d, "leaf"), "bg_2024.txt$")
  expect_error(resolve_path("{group}/none*.txt", d, "leaf"), "No file matches")
  expect_null(resolve_path("{group}/none*.txt", d, "leaf", required = FALSE))
})

test_that("config validation catches common mistakes", {
  f <- tmp(".yaml")
  yaml::write_yaml(list(annotation = list(gene2go = "x.tsv"), groups = list()), f)
  expect_error(load_config(f), "groups")
  yaml::write_yaml(list(annotation = list(gene2go = "x.tsv"),
                        groups = list(list(name = "A", background = "bg.txt"))), f)
  expect_error(load_config(f), "lists")
  yaml::write_yaml(list(annotation = list(gene2go = "x.tsv"), lists = list(list(file = "l.txt")),
                        groups = list(A = list(background = "bg.txt"))), f)
  cfg <- load_config(f)
  expect_equal(names(cfg$groups), "A")
  expect_equal(cfg$analysis$fdr_cutoff, 0.05)
})
