# Run from the repository root: Rscript tests/testthat.R
suppressPackageStartupMessages({ library(testthat); library(GO.db) })
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
Sys.setenv(NOT_CRAN = "true")
test_dir("tests/testthat", stop_on_failure = TRUE)
