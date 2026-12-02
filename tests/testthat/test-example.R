test_that("the example recovers the planted enrichments", {
  skip_if_not(file.exists("../../example/config.yaml"))
  skip_on_cran()
  cfg_file <- normalizePath("../../example/config.yaml")
  out <- tempfile()
  y <- yaml::read_yaml(cfg_file); y$output_dir <- out; y$topgo$enabled <- FALSE
  f <- file.path(dirname(cfg_file), "tmp_test_config.yaml"); yaml::write_yaml(y, f)
  on.exit(unlink(f))
  res <- suppressMessages(run_gonebula(f, groups = "leaf"))$leaf
  sig <- function(list_name, dir, id) any(res$significant & res$list_name == list_name &
                                            res$direction == dir & res$ID == id)
  expect_true(sig("T1", "Up", "GO:0009408"))     # response to heat
  expect_true(sig("T1", "Down", "GO:0015979"))   # photosynthesis
  expect_false(sig("T3", "Down", "GO:0015979"))  # no photosynthesis genes planted in T3
  expect_false(sig("T1", "Up", "GO:0015979"))
  expect_true(file.exists(file.path(out, "leaf", "GO_leaf_Heat.xlsx")))
  qc <- read.csv(file.path(out, "leaf", "GO_leaf_QC_lists.csv"))
  expect_match(qc$status[qc$list_name == "Pattern_C_small"], "skipped")
})
