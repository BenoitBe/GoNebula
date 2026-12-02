# Install GoNebula dependencies (R >= 4.3). Bioconductor 3.18 reproduces the
# versions used for validation; any recent Bioconductor release works.
#   Rscript install.R            # then, optionally: Rscript -e 'renv::snapshot()'
bioc <- Sys.getenv("GONEBULA_BIOC", "3.18")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(version = bioc, ask = FALSE, update = FALSE)
BiocManager::install(c("yaml", "openxlsx", "ggplot2", "testthat", "renv",
                       "GO.db", "AnnotationDbi", "GOSemSim", "topGO"),
                     ask = FALSE, update = FALSE)
