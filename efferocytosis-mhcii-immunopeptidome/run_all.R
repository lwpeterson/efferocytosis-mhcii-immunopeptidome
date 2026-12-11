# run_all.R -- runs the whole immunopeptidome analysis, in order, from the search-engine result tables to the supplementary tables and figures.
#
# Usage:   Rscript run_all.R            (from any directory)      or      source("run_all.R")      in an R session
#
# Inputs   0_search_results/, projects/<project>/manifest.tsv, reference/ (term maps, GO slim list, UniProt FASTA files as .fasta.gz)
#          NetMHCIIpan-4.3 is only needed to recompute the predictions (see RECOMPUTE_NETMHCIIPAN and scripts/install_netmhciipan.r)
# Outputs  results/ (new, written only by this script; results_deposited/ holds the results of the submission and is never written to)
#
# Every setting has a default in scripts/settings.r; uncomment and edit a line below only to change it (or set an environment variable of the same name).
# ---- settings -------------------------------------------------------------------------------------------------------------------------------
# RESULTS_DIR            <- "results"                          # where everything is written (default: results/ in this package)
# MOUSE_FASTA            <- "reference/fasta/uniprotkb_mouse_10090_2026_08_04_canonical_isoform.fasta.gz"    # UniProt reference proteomes (included)
# HUMAN_FASTA            <- "reference/fasta/uniprotkb_human_9606_2025_08_04_canonical_isoforms.fasta.gz"
# SIPROS_PSM_DIR         <- "0_search_results/SILAM/sipros/percolator"   # Percolator inputs of step 0 (PRIDE); if absent, step 0 is skipped
RECOMPUTE_NETMHCIIPAN  <- FALSE                              # FALSE: reuse the submitted NetMHCIIpan predictions; TRUE: predict again (needs NetMHCIIpan installed at NETMHCIIPAN_HOME below)
# NETMHCIIPAN_HOME       <- "reference/netmhciipan"            # NetMHCIIpan-4.3 install folder (default: reference/netmhciipan/)
INSTALL_MISSING_PACKAGES <- TRUE    # install missing R packages (CRAN and Bioconductor) instead of stopping
CLEAN_RESULTS            <- TRUE   # TRUE: delete RESULTS_DIR first if a previous run_all.R created; FALSE: tolerates prior results
RUN_PLOTTING             <- TRUE    # figure panels (needs ggplot2, ggtext, ggrepel; Arial font)
COMPARE_TO_DEPOSITED     <- TRUE    # compare the new results with results_deposited/ at the end
# ---------------------------------------------------------------------------------------------------------------------------------------------

# package root = the folder of this file
if (!exists("PKG_ROOT")) {
  .f <- gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)
  PKG_ROOT <- if (length(.f)) dirname(normalizePath(.f[1])) else if (!is.null(sys.frame(1)$ofile)) dirname(normalizePath(sys.frame(1)$ofile)) else getwd()
  rm(.f)
}
if (!file.exists(file.path(PKG_ROOT, "run_all.R"))) stop("Run from the package directory (the folder with run_all.R), or use Rscript run_all.R.")
PKG_ROOT <- normalizePath(PKG_ROOT)
source(file.path(PKG_ROOT, "scripts", "settings.r"))
S <- function(...) file.path(PKG_ROOT, "scripts", ...)
t_start <- Sys.time()
say <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

run_step <- function(label, script) {
  say("== ", label, "  (", script, ")")
  t0 <- Sys.time()
  tryCatch(sys.source(S(script), envir = new.env(parent = globalenv()), keep.source = FALSE),
           error = function(e) stop("Step '", label, "' failed: ", conditionMessage(e), call. = FALSE))
  say("   done in ", format(round(difftime(Sys.time(), t0, units = "mins"), 1)))
}
set_projects <- function(p) assign("RUN_PROJECTS", paste(p, collapse = ","), envir = globalenv())

# ---- 1. packages and inputs --------------------------------------------------------------------------------------------------------------
say("Package: ", PKG_ROOT, "\nResults: ", RESULTS_DIR)
if (getRversion() < "4.5.0") warning("The analysis was run with R 4.6.0; you have ", getRversion(), ".", call. = FALSE)
source(S("install_dependencies.r")); check_dependencies(install = INSTALL_MISSING_PACKAGES); check_annotation_versions()
if (!nzchar(Sys.which("cut"))) warning("The `cut` command is not on the PATH; step 0 (Sipros group FDR) needs it.", call. = FALSE)

needed <- c(MOUSE_FASTA, HUMAN_FASTA,
            file.path(PKG_ROOT, "reference", c("term_map_configs/term_map_config.tsv", ".goslim.obo", "uniprot_gene_symbol_cache.tsv")),
            file.path(PKG_ROOT, "projects", c("apoT", "apoA20_apoJ", "SILAC", "SILAM"), "manifest.tsv"))
if (any(!file.exists(needed))) stop("Missing input files:\n  ", paste(needed[!file.exists(needed)], collapse = "\n  "), call. = FALSE)

# NetMHCIIpan: reuse the submitted predictions, or recompute them
if (RECOMPUTE_NETMHCIIPAN) {
  if (!file.exists(file.path(NETMHCIIPAN_HOME, "bin", "NetMHCIIpan-4.3")))
    stop("RECOMPUTE_NETMHCIIPAN is TRUE but NetMHCIIpan-4.3 is not at ", NETMHCIIPAN_HOME, ".\n",
         "Download it (academic licence, https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.3/) and run\n",
         "  Rscript scripts/install_netmhciipan.r /path/to/netMHCIIpan-4.3*.tar.gz\n", "or set RECOMPUTE_NETMHCIIPAN <- FALSE.", call. = FALSE)
  say("NetMHCIIpan predictions: recomputed with ", NETMHCIIPAN_HOME)
} else say("NetMHCIIpan predictions: reused from results_deposited/ (set RECOMPUTE_NETMHCIIPAN <- TRUE to recompute)")

# clean results directory
marker <- file.path(RESULTS_DIR, ".written_by_run_all")
if (dir.exists(RESULTS_DIR) && length(list.files(RESULTS_DIR, all.files = TRUE, no.. = TRUE))) {
  if (CLEAN_RESULTS && file.exists(marker)) { unlink(RESULTS_DIR, recursive = TRUE); say("Deleted the previous results in ", RESULTS_DIR) }
  else stop("RESULTS_DIR (", RESULTS_DIR, ") is not empty. Choose a new RESULTS_DIR, or set CLEAN_RESULTS <- TRUE to delete a previous run_all.R output ",
            "(only folders that run_all.R created are deleted).", call. = FALSE)
}
dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE); invisible(file.create(marker))

# ---- 2. standardization, core assignment and the SILAM Sipros group-specific FDR ----------------------------------------------------------
# Step 0 needs the apoT 1D file (reference peptides) and its output is read by 1A for SILAM, so apoT is processed first, then the other projects.
has_percolator <- file.exists(file.path(SIPROS_PSM_DIR, "target_swissprot_plus_contam.fasta"))
if (has_percolator) {
  say("Percolator inputs found in ", SIPROS_PSM_DIR, ": the SILAM group-specific FDR is recomputed")
  set_projects("apoT");                                  run_step("1A standardize (apoT)", "1A_standardize.r"); run_step("1D cores and species (apoT)", "1D_process.r")
  run_step("0 Sipros group-specific FDR (SILAM)", "0_sipros_group_fdr.R")
  set_projects(c("apoA20_apoJ", "SILAC", "SILAM"));      run_step("1A standardize (other projects)", "1A_standardize.r"); run_step("1D cores and species (other projects)", "1D_process.r")
} else {
  say("Percolator inputs not found (they are deposited with the PRIDE submission): step 0 is skipped and the submitted Sipros PSM table is used")
  dep <- file.path(DEPOSITED_DIR, "0_group_fdr_results", "SILAM", "sipros_psm_standard.tsv")
  if (!file.exists(dep)) stop("Missing ", dep, call. = FALSE)
  dir.create(file.path(RESULTS_DIR, "0_group_fdr_results", "SILAM"), recursive = TRUE, showWarnings = FALSE)
  invisible(file.copy(dep, file.path(RESULTS_DIR, "0_group_fdr_results", "SILAM", "sipros_psm_standard.tsv")))
  set_projects(c("apoT", "apoA20_apoJ", "SILAC", "SILAM")); run_step("1A standardize", "1A_standardize.r"); run_step("1D cores and species", "1D_process.r")
}
set_projects(c("apoT", "apoA20_apoJ", "SILAC", "SILAM"))

# ---- 3. enrichment, meta-analysis, tables, figures ------------------------------------------------------------------------------------------
run_step("2A rank enrichment",           "2A_rank_enrichment.r")
run_step("2A whole-proteome ORA",        "2A_wholeproteome_ORA.r")
run_step("2B meta-analysis",             "2B_meta.r")
run_step("2C supplementary tables",      "2C_supplementary_tables.r")
if (RUN_PLOTTING) tryCatch(
  { say("== figure panels  (plotting/figure_dotplots.R)"); sys.source(file.path(PKG_ROOT, "plotting", "figure_dotplots.R"), envir = new.env(parent = globalenv()), keep.source = FALSE) },
  error = function(e) warning("Figure panels failed (the tables are complete): ", conditionMessage(e), call. = FALSE))

# ---- 4. record the session and compare with the submitted results -----------------------------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(RESULTS_DIR, "sessionInfo.txt"))
if (COMPARE_TO_DEPOSITED) {
  say("== comparison with results_deposited/")
  deposited <- list.files(DEPOSITED_DIR, pattern = "\\.(csv|tsv)$", recursive = TRUE)
  cmp <- do.call(rbind, lapply(deposited, function(f) {
    a <- file.path(DEPOSITED_DIR, f); b <- file.path(RESULTS_DIR, f)
    if (!file.exists(b)) return(data.frame(file = f, status = "not regenerated"))
    if (unname(tools::md5sum(a)) == unname(tools::md5sum(b))) return(data.frame(file = f, status = "identical"))
    rd <- function(x) suppressMessages(readr::read_delim(x, delim = if (grepl("\\.tsv$", f)) "\t" else ",", col_types = readr::cols(.default = "c"), progress = FALSE))
    ra <- rd(a); rb <- rd(b)
    same <- identical(dim(ra), dim(rb)) && identical(names(ra), names(rb)) && all(vapply(seq_along(ra), function(i) {
      x <- ra[[i]]; y <- rb[[i]]; nx <- suppressWarnings(as.numeric(x)); ny <- suppressWarnings(as.numeric(y))
      if (identical(x, y)) TRUE else if (identical(is.na(nx), is.na(x)) && identical(is.na(ny), is.na(y))) isTRUE(all.equal(nx, ny, tolerance = 1e-8)) else FALSE
    }, logical(1)))
    data.frame(file = f, status = if (same) "equal (numeric tolerance 1e-8)" else "DIFFERENT")
  }))
  utils::write.csv(cmp, file.path(RESULTS_DIR, "comparison_to_deposited.csv"), row.names = FALSE)
  say("Files compared: ", nrow(cmp)); print(table(cmp$status))
  if (any(cmp$status == "DIFFERENT")) warning("Files that differ from the submitted results are listed in ", file.path(RESULTS_DIR, "comparison_to_deposited.csv"), call. = FALSE)
}
say("Finished in ", format(round(difftime(Sys.time(), t_start, units = "mins"), 1)), ". Results: ", RESULTS_DIR)
