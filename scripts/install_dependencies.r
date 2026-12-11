# scripts/install_dependencies.r -- checks (and, if asked, installs) the R packages the analysis needs.
# Sourced by run_all.R; can also be run alone: Rscript scripts/install_dependencies.r
# The submission was run with R 4.6.0 and Bioconductor 3.23 (exact versions: sessionInfo.txt). The annotation packages (org.Mm.eg.db, org.Hs.eg.db,
# GO.db) are release-specific: other Bioconductor releases change gene-to-term assignments and therefore the enrichment results (a clean install of
# Bioconductor 3.24 changed 161 result tables). Bioconductor packages are therefore installed from release BIOC_VERSION, and check_annotation_versions()
# warns if the installed annotation packages differ from the ones of the submission.
BIOC_VERSION <- "3.23"
ANNOTATION_VERSIONS <- c(AnnotationDbi = "1.74.0", org.Mm.eg.db = "3.23.0", org.Hs.eg.db = "3.23.1", GO.db = "3.23.1")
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
    # installed from the repositories of release BIOC_VERSION directly: BiocManager::install(version=) refuses to mix releases (it asks to
    # downgrade the installed packages first), which would also touch unrelated packages
    utils::install.packages(miss_bioc, repos = BiocManager::repositories(version = BIOC_VERSION))
  }
  still <- c(need(CRAN_PACKAGES), need(BIOC_PACKAGES))
  if (length(still)) stop("Could not install: ", paste(still, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}
check_annotation_versions <- function() {
  have <- vapply(names(ANNOTATION_VERSIONS), function(p) as.character(utils::packageVersion(p)), "")
  bad <- have != ANNOTATION_VERSIONS
  if (any(bad)) warning("Annotation packages differ from the submission (Bioconductor ", BIOC_VERSION, "): ",
                        paste0(names(have)[bad], " ", have[bad], " (submission: ", ANNOTATION_VERSIONS[bad], ")", collapse = "; "),
                        ". Enrichment results will differ; install the Bioconductor ", BIOC_VERSION, " versions (BiocManager::install(version = \"", BIOC_VERSION, "\")).", call. = FALSE)
  else message("Annotation packages match the submission (Bioconductor ", BIOC_VERSION, ").")
  invisible(!any(bad))
}
if (sys.nframe() == 0) { check_dependencies(install = TRUE); check_annotation_versions() }
