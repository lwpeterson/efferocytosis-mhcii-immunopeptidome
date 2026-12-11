# scripts/install_dependencies.r -- checks (and, if asked, installs) the R packages the analysis needs.
# Sourced by run_all.R; can also be run alone: Rscript scripts/install_dependencies.r
# The submission was run with R 4.6.0 and Bioconductor 3.23 (exact versions: sessionInfo.txt). The annotation packages (org.Mm.eg.db, org.Hs.eg.db,
# GO.db) are release-specific: other Bioconductor releases can change gene-to-term assignments and therefore the enrichment results.
CRAN_PACKAGES <- c("dplyr", "readr", "tidyr", "purrr", "stringr", "tibble", "tidyverse", "stringi", "igraph", "openxlsx", "ggplot2", "ggtext", "ggrepel")
BIOC_PACKAGES <- c("AnnotationDbi", "org.Mm.eg.db", "org.Hs.eg.db", "GO.db", "Biostrings", "BiocGenerics")

check_dependencies <- function(install = FALSE) {
  need <- function(p) p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
  miss_cran <- need(CRAN_PACKAGES); miss_bioc <- need(BIOC_PACKAGES)
  if (length(c(miss_cran, miss_bioc)) == 0) { message("All R packages are installed."); return(invisible(TRUE)) }
  msg <- paste0("Missing R packages: ", paste(c(miss_cran, miss_bioc), collapse = ", "))
  if (!install) stop(msg, ". Set INSTALL_MISSING_PACKAGES <- TRUE in run_all.R or run scripts/install_dependencies.r.", call. = FALSE)
  message(msg, " -- installing")
  if (length(miss_cran)) utils::install.packages(miss_cran)
  if (length(miss_bioc)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) utils::install.packages("BiocManager")
    BiocManager::install(miss_bioc, update = FALSE, ask = FALSE)
  }
  still <- c(need(CRAN_PACKAGES), need(BIOC_PACKAGES))
  if (length(still)) stop("Could not install: ", paste(still, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}
if (sys.nframe() == 0) check_dependencies(install = TRUE)
