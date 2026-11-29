# config/paths.r -- the only place machine-specific locations are defined.
# PKG_ROOT is set by the bootstrap in each script; everything inside the package is relative to it.
pipe_root <- file.path(PKG_ROOT, "scripts")      # (kept for the sourced functions)
tools_dir <- file.path(PKG_ROOT, "reference")    # term maps, orthologs, GO-slim list, gene-symbol cache

# Inputs that are not part of the package. Set them as environment variables or in config/local_paths.r
# (see local_paths.example.r).
if (file.exists(file.path(PKG_ROOT, "config", "local_paths.r"))) source(file.path(PKG_ROOT, "config", "local_paths.r"))
.ext <- function(var, default = NA_character_) {
  v <- if (exists(var, envir = globalenv())) get(var, envir = globalenv()) else Sys.getenv(var, unset = "")
  assign(var, if (nzchar(v)) v else default, envir = globalenv())
}
.ext("NETMHCIIPAN_HOME")   # NetMHCIIpan-4.3 install; only needed to regenerate netmhciipan/1B_netmhciipan_output.csv
.ext("FASTA_DIR")          # UniProt FASTA files listed in README.md (1D_process.r)
.ext("SIPROS_PSM_DIR", file.path(PKG_ROOT, "0_search_results", "SILAM", "sipros", "percolator"))   # Percolator tables and .pin files (0_sipros_group_fdr.R)
