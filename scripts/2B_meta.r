# ---- package bootstrap: locate the package root and load config/paths.r --------------------
if (!exists("PKG_ROOT")) {
  .a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  .d <- if (length(.a)) dirname(normalizePath(.a[1])) else getwd()
  while (!file.exists(file.path(.d, "config", "paths.r"))) {
    .p <- dirname(.d); if (.p == .d) stop("run from inside the package directory"); .d <- .p }
  PKG_ROOT <- .d; rm(.a, .d)
}
source(file.path(PKG_ROOT, "config", "paths.r"))
# -------------------------------------------------------------------------------------------
# 2B_meta.r -- Stouffer meta-analysis across experiments of the 2A results (apoT, SILAC, SILAM; apoA20/apoJ have one experiment).
# Usage: Rscript scripts/2B_meta.r
# Rank meta  : per (contrast, map, side, term) the one-sided Mann-Whitney p-values of the experiments are combined,
#              z = qnorm(p, upper), Stouffer z = sum(z) / sqrt(number of experiments of the contrast) (an experiment that did not test the
#              term contributes z = 0, i.e. p = 0.5; the denominator still counts every experiment), BH across terms per side; effect = median AUC, signed_log2FE = log2(AUC/(1-AUC)).
# Input : projects/<project>/results/2A_rank_gene
# Output: projects/<project>/results/2B_meta_gene
#           term_rank_meta/<contrast>/<map folder>/<contrast>__term_rank_meta_<map>.csv
suppressPackageStartupMessages({ library(dplyr); library(readr); library(purrr) })
Q_EXPERIMENT <- 0.01   # per-experiment BH threshold used to count significant experiments
MIN_EXPERIMENTS <- 2L
# unit lists of one term over the experiments: union of the ";"-separated IDs, with their symbols in the same order
union_units <- function(ids, symbols) {
  i <- unlist(strsplit(na.omit(ids), ";", fixed = TRUE)); s <- unlist(strsplit(na.omit(symbols), ";", fixed = TRUE))
  u <- !duplicated(i)
  list(ids = paste(i[u], collapse = ";"), symbols = paste(s[u], collapse = ";"), n = sum(u))
}
META_COLS <- c("contrast", "map_key", "side", "direction", "ID", "Description", "n_total", "n_tested", "median_auc", "signed_log2FE", "n_sig_experiments", "n_concordant",
               "stouffer_z", "stouffer_p", "stouffer_q", "n_units_union", "member_unit_ids", "member_symbols", "n_evidence", "evidence_unit_ids", "evidence_symbols",
               "n_evidence_ctrl", "evidence_unit_ids_ctrl", "evidence_symbols_ctrl")
zscore <- function(p) qnorm(pmin(pmax(p, 1e-15), 1 - 1e-15), lower.tail = FALSE)

for (project in c("apoT", "SILAC", "SILAM")) {
  unit <- "gene"
  in_dir <- file.path(PKG_ROOT, "projects", project, "results", paste0("2A_rank_", unit))
  out_dir <- file.path(PKG_ROOT, "projects", project, "results", paste0("2B_meta_", unit))
  unlink(out_dir, recursive = TRUE)

  # ---- rank meta
  files <- list.files(file.path(in_dir, "term_rank_enrichment"), pattern = "__term_rank_enrichment_.*\\.csv$", recursive = TRUE, full.names = TRUE)
  per_exp <- purrr::map_dfr(files, function(f) dplyr::mutate(readr::read_csv(f, show_col_types = FALSE,
    col_types = readr::cols(.default = readr::col_guess(), ID = "c", Description = "c", member_unit_ids = "c", member_symbols = "c", evidence_unit_ids = "c", evidence_symbols = "c", evidence_unit_ids_ctrl = "c", evidence_symbols_ctrl = "c", experiment = "c", contrast = "c")), map_folder = basename(dirname(f))))
  meta <- list()
  for (g in split(per_exp, list(per_exp$contrast, per_exp$map_key, per_exp$side), drop = TRUE)) {
    n_total <- dplyr::n_distinct(g$experiment)
    if (n_total < MIN_EXPERIMENTS) next
    m <- g |> dplyr::mutate(z = zscore(pvalue)) |> dplyr::group_by(ID) |>
      dplyr::summarise(
        Description = dplyr::first(Description), map_folder = dplyr::first(map_folder),
        n_tested = dplyr::n(), n_total = n_total, z_sum = sum(z),
        median_auc = median(auc),
        n_sig_experiments = sum(p.adjust <= Q_EXPERIMENT),
        n_concordant = sum(if (dplyr::first(side) == "treatment") auc > 0.5 else auc < 0.5),
        # unions over the experiments of the member units, and of those with treatment- and control-arm evidence
        .mem = list(union_units(member_unit_ids, member_symbols)), .evd = list(union_units(evidence_unit_ids, evidence_symbols)),
        .evc = list(union_units(evidence_unit_ids_ctrl, evidence_symbols_ctrl)), .groups = "drop") |>
      dplyr::mutate(
        member_unit_ids = vapply(.mem, `[[`, "", "ids"), member_symbols = vapply(.mem, `[[`, "", "symbols"), n_units_union = vapply(.mem, `[[`, 0L, "n"),
        evidence_unit_ids = vapply(.evd, `[[`, "", "ids"), evidence_symbols = vapply(.evd, `[[`, "", "symbols"), n_evidence = vapply(.evd, `[[`, 0L, "n"),
        evidence_unit_ids_ctrl = vapply(.evc, `[[`, "", "ids"), evidence_symbols_ctrl = vapply(.evc, `[[`, "", "symbols"), n_evidence_ctrl = vapply(.evc, `[[`, 0L, "n")) |>
      dplyr::mutate(
        stouffer_z = z_sum / sqrt(n_total), stouffer_p = pnorm(stouffer_z, lower.tail = FALSE),
        stouffer_q = p.adjust(stouffer_p, "BH"),
        signed_log2FE = log2(pmin(pmax(median_auc, 1e-3), 1 - 1e-3) / (1 - pmin(pmax(median_auc, 1e-3), 1 - 1e-3))),
        direction = ifelse(median_auc >= 0.5, "treatment", "control"),
        contrast = g$contrast[1], map_key = g$map_key[1], side = g$side[1])
    meta[[length(meta) + 1]] <- m
  }
  # one file per (contrast, map) holding both sides
  meta <- dplyr::bind_rows(meta)
  for (m in split(meta, list(meta$contrast, meta$map_key), drop = TRUE)) {
    base <- file.path(out_dir, "term_rank_meta", m$contrast[1], m$map_folder[1]); dir.create(base, recursive = TRUE, showWarnings = FALSE)
    readr::write_csv(dplyr::select(m, dplyr::all_of(META_COLS)), file.path(base, paste0(m$contrast[1], "__term_rank_meta_", m$map_key[1], ".csv")))
  }
}
