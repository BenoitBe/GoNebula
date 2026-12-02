test_that("ora_test reproduces the hypergeometric model of clusterProfiler::enricher", {
  t2g <- data.frame(term = c(rep("T1", 12), rep("T2", 30), rep("T3", 5)),
                    gene = c(paste0("g", 1:12), paste0("g", 11:40), paste0("g", 41:45)))
  universe <- paste0("g", 1:60)            # g46..g60 have no annotation
  genes <- c(paste0("g", 1:8), "g20", "g50")
  r <- ora_test(genes, t2g, universe, min_gs_size = 10, max_gs_size = 500)
  expect_equal(attr(r, "N"), 45)           # universe genes annotated in the ontology
  expect_equal(attr(r, "n"), 9)            # list genes annotated (g50 dropped)
  expect_setequal(r$ID, c("T1", "T2"))     # T3 < min_gs_size
  t1 <- r[r$ID == "T1", ]
  expect_equal(t1$Count, 8)
  expect_equal(t1$pvalue, phyper(7, 12, 45 - 12, 9, lower.tail = FALSE))
  expect_equal(r$p.adjust, p.adjust(r$pvalue, "BH"))
  expect_equal(t1$GeneRatio, "8/9"); expect_equal(t1$BgRatio, "12/45")
})

test_that("terms without list genes are not tested", {
  t2g <- data.frame(term = rep(c("A", "B"), each = 10), gene = paste0("g", 1:20))
  r <- ora_test(paste0("g", 1:3), t2g, paste0("g", 1:20), 5, 500)
  expect_equal(r$ID, "A")
})
