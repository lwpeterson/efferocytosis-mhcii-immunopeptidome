# scripts/settings.r -- the only place where locations and switches are defined (sourced by every script and by run_all.R).
# PKG_ROOT (the package directory, the one that holds run_all.R) is set by the caller. Every setting below can be changed by assigning it
# before this file is sourced (the settings block at the top of run_all.R) or by an environment variable of the same name.
.setting <- function(var, default) {
  if (exists(var, envir = globalenv(), inherits = FALSE)) return(invisible())
  v <- Sys.getenv(var, unset = "")
  assign(var, if (nzchar(v)) v else default, envir = globalenv())
}
.flag <- function(var, default) {
  .setting(var, default)
  v <- get(var, envir = globalenv()); if (is.character(v)) assign(var, toupper(v) %in% c("TRUE", "T", "1", "YES"), envir = globalenv())
}

pipe_root <- file.path(PKG_ROOT, "scripts")      # (kept for the sourced functions)
tools_dir <- file.path(PKG_ROOT, "reference")    # term maps, orthologs, GO-slim list, gene-symbol cache

# --- outputs: every script writes to RESULTS_DIR only; the archived results of the submission are in DEPOSITED_DIR and are never written to
.setting("RESULTS_DIR",   file.path(PKG_ROOT, "results"))
.setting("DEPOSITED_DIR", file.path(PKG_ROOT, "results_deposited"))

# --- the two inputs that are not search-engine results
# UniProt reference proteomes used by 1D_process.r: the mouse file is the gene space of every project, the human file is added for apoA20_apoJ and SILAC.
# To use other releases, point these two settings at the new files (FASTA, optionally .gz); nothing else depends on the file names.
.setting("MOUSE_FASTA", file.path(PKG_ROOT, "reference", "fasta", "uniprotkb_mouse_10090_2026_08_04_canonical_isoform.fasta.gz"))
.setting("HUMAN_FASTA", file.path(PKG_ROOT, "reference", "fasta", "uniprotkb_human_9606_2025_08_04_canonical_isoforms.fasta.gz"))
# NetMHCIIpan-4.3 (licensed software, not redistributable; see scripts/install_netmhciipan.r). Only needed when RECOMPUTE_NETMHCIIPAN is TRUE.
.setting("NETMHCIIPAN_HOME", file.path(PKG_ROOT, "reference", "netmhciipan"))
# FALSE: the NetMHCIIpan predictions of the submission (results_deposited/<project>/netmhciipan/1B_netmhciipan_output.csv) are reused; peptides they do not
#        cover are predicted with NetMHCIIpan. TRUE: all predictions are recomputed with NetMHCIIpan.
.flag("RECOMPUTE_NETMHCIIPAN", FALSE)

# --- SILAM Sipros group-specific FDR (step 0): Percolator tables and .pin files (deposited with the PRIDE submission, about 660 MB)
.setting("SIPROS_PSM_DIR", file.path(PKG_ROOT, "0_search_results", "SILAM", "sipros", "percolator"))

# --- projects processed by 1A_standardize.r and 1D_process.r (comma-separated; default all)
.setting("RUN_PROJECTS", "apoT,apoA20_apoJ,SILAC,SILAM")

# --- run_all.R switches (defaults here; documented at the top of run_all.R)
.flag("INSTALL_MISSING_PACKAGES", TRUE)
.flag("CLEAN_RESULTS", FALSE)
.flag("RUN_PLOTTING", TRUE)
.flag("COMPARE_TO_DEPOSITED", TRUE)
run_projects <- function(all) { p <- trimws(strsplit(RUN_PROJECTS, "[,;]")[[1]]); all[all %in% p] }
