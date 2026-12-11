# scripts/install_netmhciipan.r -- puts NetMHCIIpan-4.3 where the pipeline expects it (NETMHCIIPAN_HOME, default reference/netmhciipan/).
#
# NetMHCIIpan is licensed software (free for academic use) and cannot be redistributed with this package, so the one manual step is the download:
#   1. Request the standalone package at https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.3/ (Downloads tab; DTU emails the link).
#      Choose the version for your platform (Linux or macOS/Darwin).
#   2. Run:  Rscript scripts/install_netmhciipan.r /path/to/the/downloaded/netMHCIIpan-4.3*.tar.gz
#      or, from R:  source("scripts/install_netmhciipan.r"); install_netmhciipan("/path/to/tarball")
#   The script unpacks the archive into NETMHCIIPAN_HOME, makes sure <NETMHCIIPAN_HOME>/bin/NetMHCIIpan-4.3 exists (the file 1D_process.r calls)
#   and predicts one test peptide to confirm that the installation works. DTU's own instructions (tcsh and gawk must be installed; edit the NMHOME
#   line of the `netMHCIIpan` wrapper) apply to the wrapper script; 1D_process.r calls the binary directly and sets NetMHCIIpan to the home folder.
# This is only needed with RECOMPUTE_NETMHCIIPAN <- TRUE (or when the data contain peptides that the submitted predictions do not cover).
if (!exists("PKG_ROOT")) {
  .a <- gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)
  .d <- if (length(.a)) dirname(normalizePath(.a[1])) else getwd()
  while (!file.exists(file.path(.d, "run_all.R"))) { .p <- dirname(.d); if (.p == .d) stop("run from inside the package directory"); .d <- .p }
  PKG_ROOT <- .d; rm(.a, .d)
}
source(file.path(PKG_ROOT, "scripts", "settings.r"))

install_netmhciipan <- function(tarball, dest = NETMHCIIPAN_HOME) {
  stopifnot(file.exists(tarball))
  tmp <- file.path(tempdir(), "netmhciipan_unpack"); unlink(tmp, recursive = TRUE); dir.create(tmp)
  utils::untar(tarball, exdir = tmp)
  top <- list.dirs(tmp, recursive = FALSE); if (length(top) != 1) top <- tmp
  unlink(dest, recursive = TRUE); dir.create(dirname(dest), showWarnings = FALSE, recursive = TRUE)
  if (!file.rename(top, dest)) { dir.create(dest); file.copy(list.files(top, full.names = TRUE), dest, recursive = TRUE) }
  exe <- file.path(dest, "bin", "NetMHCIIpan-4.3")
  if (!file.exists(exe)) {   # some archives keep the binary in a platform folder
    hit <- list.files(dest, pattern = "^NetMHCIIpan-4\\.3$", recursive = TRUE, full.names = TRUE)
    if (!length(hit)) stop("NetMHCIIpan-4.3 binary not found in ", tarball)
    dir.create(file.path(dest, "bin"), showWarnings = FALSE); file.copy(hit[1], exe)
  }
  Sys.chmod(exe, "755")
  Sys.setenv(NetMHCIIpan = dest)
  pep <- tempfile(fileext = ".txt"); writeLines("AAYSDQATPLLLSPR", pep)
  out <- suppressWarnings(system2(exe, c("-f", pep, "-inptype", "1", "-a", "H-2-IAb", "-BA", "-s"), stdout = TRUE, stderr = TRUE))
  ok <- any(grepl("AAYSDQATPLLLSPR", out))
  message(if (ok) "NetMHCIIpan-4.3 installed and working: " else "NetMHCIIpan-4.3 unpacked but the test prediction failed (see its output): ", dest)
  if (!ok) print(utils::head(out, 20))
  invisible(ok)
}
.args <- commandArgs(TRUE)
if (length(.args) && !interactive()) install_netmhciipan(.args[1])
