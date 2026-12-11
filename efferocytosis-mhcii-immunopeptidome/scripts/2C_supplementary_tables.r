# ---- package bootstrap: locate the package root and load scripts/settings.r --------------------
if (!exists("PKG_ROOT")) {
  .a <- gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)
  .d <- if (length(.a)) dirname(normalizePath(.a[1])) else getwd()
  while (!file.exists(file.path(.d, "run_all.R"))) {
    .p <- dirname(.d); if (.p == .d) stop("run from inside the package directory"); .d <- .p }
  PKG_ROOT <- .d; rm(.a, .d)
}
source(file.path(PKG_ROOT, "scripts", "settings.r"))
# -------------------------------------------------------------------------------------------
# 2C_supplementary_tables.r -- supplementary tables (run after 2A_rank_enrichment.r, 2A_wholeproteome_ORA.r and 2B_meta.r)
# Usage: Rscript scripts/2C_supplementary_tables.r
# Output: <RESULTS_DIR>/supplementary_tables/
#   Supplementary_Table1_peptide_cores.xlsx   peptides, cores, species and label assignments (one sheet per project)
#   Supplementary_Table2_Figure1.xlsx, Supplementary_Table3_EDFigure1.xlsx, Supplementary_Table4_Figure2.xlsx
#                                             per figure panel a term-statistics sheet followed by the ranked units with one TRUE/FALSE column per significant term
#   Each workbook starts with a Legend sheet (reference/supplementary_table_legends/<workbook>.csv); csv/ holds the sheets as CSV files.
# Table 2-4 columns: unit_symbols, unit_entrez_ids (unit = genes linked through shared cores; see the legend); score (one experiment) or
#   score_median + score_<experiment> (2A unit score: median over the unit's cores of the log2 intensity ratio, treatment minus control; median over
#   the experiments that scored the unit; empty = not scored); detection_group (membership panels: treat_only, shared, ctrl_only); the term columns.
#   Core panels (ED1e): core_value, gene_symbols, protein_ids_all, core_source_species instead of the unit columns.
# Significant term: q <= Q_TERM in the panel's direction, at the meta level (2B) for apoT, SILAC and SILAM and per experiment for apoA20
# (test statistics per term are in the 2A and 2B results).
# Rows are sorted by score (descending); the membership and whole-proteome panels have no score and are sorted by detection group and number of terms.
suppressPackageStartupMessages({ library(dplyr); library(readr); library(purrr); library(tidyr); library(AnnotationDbi); library(org.Mm.eg.db); library(org.Hs.eg.db) })
Q_TERM <- 0.01
OUT <- file.path(RESULTS_DIR, "supplementary_tables"); CSV <- file.path(OUT, "csv"); dir.create(CSV, recursive = TRUE, showWarnings = FALSE)
LEGENDS <- file.path(PKG_ROOT, "reference", "supplementary_table_legends")
unlink(c(list.files(CSV, full.names = TRUE), list.files(OUT, pattern = "\\.xlsx$", full.names = TRUE)))
A20 <- "apoA20_vs_BMDC_all_mouse_all"
PANELS <- tibble::tribble(
  ~panel,     ~kind,        ~project,       ~contrast,                      ~map,                     ~direction,
  "Fig1i_CC", "ora",        "apoA20_apoJ",  "BMDC_mouse_wholeproteome",     "go_standard_cc",         "treatment",
  "Fig1i_MF", "ora",        "apoA20_apoJ",  "BMDC_mouse_wholeproteome",     "go_standard_mf",         "treatment",
  "Fig1k",    "rank",       "apoA20_apoJ",  A20,                            "go_slim_cc",             "treatment",
  "Fig1l",    "rank",       "apoA20_apoJ",  A20,                            "go_slim_mf",             "treatment",
  "Fig1n",    "rank",       "apoT",         "apoT_vs_BMDC_all_mouse_all",   "go_slim_cc",             "treatment",
  "Fig1o",    "rank",       "apoT",         "apoT_vs_BMDC_all_mouse_all",   "go_slim_mf",             "treatment",
  "Fig2d",    "rank",       "SILAC",        "exogenous_vs_BMDC",            "go_slim_cc",             "treatment",
  "Fig2e",    "rank",       "SILAC",        "exogenous_vs_BMDC",            "go_slim_mf",             "treatment",
  "Fig2h_CC", "rank",       "SILAM",        "exogenous_vs_endogenous",      "go_slim_cc",             "treatment",
  "Fig2h_MF", "rank",       "SILAM",        "exogenous_vs_endogenous",      "go_slim_mf",             "treatment",
  "ED1d",     "rank",       "apoA20_apoJ",  A20,                            "go_slim_cc",             "control",
  "ED1e_CC",  "rank_core",  "apoA20_apoJ",  A20,                            "go_slim_cc",             "treatment",
  "ED1e_MF",  "rank_core",  "apoA20_apoJ",  A20,                            "go_slim_mf",             "treatment",
  "ED1f_CC",  "membership", "apoA20_apoJ",  A20,                            "go_slim_cc",             "treatment",
  "ED1f_MF",  "membership", "apoA20_apoJ",  A20,                            "go_slim_mf",             "treatment",
  "ED1g",     "rank",       "apoA20_apoJ",  A20,                            "hcm_localization_mouse", "treatment")

chr_cols <- readr::cols(.default = readr::col_guess(), ID = "c", Description = "c", member_unit_ids = "c", unit_ids = "c",
                        experiment = "c", contrast = "c", unit_id = "c", members = "c", unit_symbols = "c")
read_chr <- function(f) suppressWarnings(readr::read_csv(f, show_col_types = FALSE, col_types = chr_cols))
read_dir <- function(d, pattern = "\\.csv$") {
  f <- list.files(d, pattern = pattern, recursive = TRUE, full.names = TRUE)
  if (length(f)) purrr::map_dfr(f, read_chr) else NULL
}
res_dir <- function(project, ...) file.path(RESULTS_DIR, project, ...)
split_ids <- function(x) strsplit(x, "/", fixed = TRUE)

# UniProt accessions (";"-separated) -> gene symbols: cached UniProt symbols first, then the mouse and human annotation packages
uniprot_symbols <- function(x) {
  cache <- readr::read_tsv(file.path(PKG_ROOT, "reference", "uniprot_gene_symbol_cache.tsv"), show_col_types = FALSE, progress = FALSE) |> dplyr::filter(!is.na(symbol))
  acc <- unique(sub("-\\d+$", "", unlist(strsplit(x, ";"))))
  sym <- setNames(cache$symbol[match(acc, cache$accession)], acc)
  for (db in list(org.Mm.eg.db, org.Hs.eg.db)) {
    miss <- intersect(names(sym)[is.na(sym)], AnnotationDbi::keys(db, "UNIPROT"))
    if (length(miss)) sym[miss] <- suppressMessages(AnnotationDbi::mapIds(db, keys = miss, keytype = "UNIPROT", column = "SYMBOL", multiVals = "first"))
  }
  vapply(strsplit(x, ";"), function(a) { a <- sub("-\\d+$", "", a); paste(ifelse(is.na(sym[a]), a, sym[a]), collapse = ";") }, "")
}

# Table 2 for one panel. ug: experiment, unit_id, members, unit_symbols; scores: experiment, unit_id, score (or NULL); flags: experiment, unit_id, ID;
# terms: one row per term column; extra: unit_id + detection_group (or NULL); core_info: core_value + annotation columns (core panel, units are cores).
assemble <- function(ug, scores, flags, terms, extra = NULL, core_info = NULL) {
  is_core <- !is.null(core_info)
  tab <- dplyr::distinct(ug, unit_id)
  if (is_core) {
    tab <- tab |> dplyr::rename(core_value = unit_id) |> dplyr::left_join(core_info, by = "core_value") |> dplyr::rename(unit_id = core_value)
  } else {
    gene_sym <- dplyr::distinct(tibble::tibble(gene = unlist(split_ids(ug$members)), symbol = unlist(split_ids(ug$unit_symbols))))
    tab <- ug |> dplyr::group_by(unit_id) |> dplyr::summarise(member_genes = paste(sort(unique(unlist(split_ids(members)))), collapse = "/"), .groups = "drop")
    tab$member_symbols <- vapply(split_ids(tab$member_genes), function(g) paste(gene_sym$symbol[match(g, gene_sym$gene)], collapse = "/"), "")
  }
  if (!is.null(extra)) tab <- dplyr::left_join(tab, extra, by = "unit_id")
  if (!is.null(scores)) {
    ex <- sort(unique(scores$experiment)); cols <- paste0("score_", ex)
    w <- tidyr::pivot_wider(scores, names_from = experiment, values_from = score, names_prefix = "score_")
    if (length(ex) > 1) { w$score_median <- apply(w[cols], 1, stats::median, na.rm = TRUE); w <- w[, c("unit_id", "score_median", cols)] }
    else names(w)[names(w) == cols] <- "score"
    tab <- dplyr::left_join(tab, w, by = "unit_id")
  }
  fl <- flags |> dplyr::inner_join(dplyr::select(terms, ID, column), by = "ID") |> dplyr::distinct(unit_id, column) |>
    dplyr::mutate(v = TRUE) |> tidyr::pivot_wider(names_from = column, values_from = v, values_fill = FALSE)
  tab <- dplyr::left_join(tab, fl, by = "unit_id")
  for (cn in terms$column) tab[[cn]] <- dplyr::coalesce(if (cn %in% names(tab)) tab[[cn]] else NA, FALSE)
  if (!is.null(scores)) tab <- dplyr::arrange(tab, dplyr::desc(dplyr::coalesce(.data[[intersect(c("score_median", "score"), names(tab))]], -Inf)))
  else tab <- tab |> dplyr::mutate(.n = rowSums(dplyr::across(dplyr::all_of(terms$column)))) |>
    dplyr::arrange(if ("detection_group" %in% names(tab)) factor(detection_group, c("treat_only", "shared", "ctrl_only")), dplyr::desc(.n), unit_id) |> dplyr::select(-.n)
  if (is_core) dplyr::rename(tab, core_value = unit_id)
  else dplyr::select(tab, unit_symbols = member_symbols, unit_entrez_ids = member_genes, dplyr::any_of("detection_group"), dplyr::everything(), -unit_id)
}
write_panel <- function(pn, terms, tab, stats) {
  readr::write_csv(tab, file.path(CSV, paste0(pn$panel, "__", pn$contrast, "__", pn$map, ".csv")))
  readr::write_csv(stats, file.path(CSV, paste0("termstats_", pn$panel, ".csv")))
  message(pn$panel, ": ", nrow(tab), " units, ", nrow(terms), " terms (", terms$test[1], ")")
}
# term statistics of a rank panel: the terms enriched in the panel's direction, with the meta statistics and per-experiment AUC and q where there are several experiments
rank_stats <- function(r, m, rk, pn) {
  if (!is.null(m) && nrow(m)) {
    per_exp <- rk |> dplyr::filter(contrast == pn$contrast, map_key == pn$map, side == pn$direction) |> dplyr::select(ID, experiment, auc, q = p.adjust) |>
      tidyr::pivot_wider(names_from = experiment, values_from = c(auc, q), names_glue = "{.value}_{experiment}")
    m |> dplyr::filter(direction == pn$direction) |>
      dplyr::select(ID, Description, n_total, n_tested, median_auc, signed_log2FE, n_sig_experiments, n_concordant, stouffer_z, stouffer_p, stouffer_q, n_units_union,
                    n_evidence, n_evidence_ctrl) |>
      dplyr::left_join(per_exp, by = "ID") |> dplyr::mutate(significant = stouffer_q <= Q_TERM) |> dplyr::arrange(stouffer_q)
  } else {
    r |> dplyr::filter(direction == pn$direction) |>
      dplyr::transmute(ID, Description, n_units, n_member_units, n_evidence, n_evidence_ctrl, auc, signed_log2FE, pvalue, qvalue = p.adjust, significant = p.adjust <= Q_TERM) |>
      dplyr::arrange(qvalue)
  }
}
term_columns <- function(df) dplyr::mutate(df, column = ifelse(ID == Description, ID, paste0(ID, " | ", Description)))
# member units of each term: the ";"-separated unit-ID lists in the given columns (union)
long_ids <- function(df, cols) df |> dplyr::mutate(unit_id = strsplit(do.call(paste, c(df[cols], sep = ";")), ";", fixed = TRUE)) |> tidyr::unnest(unit_id) |>
  dplyr::filter(nzchar(unit_id), unit_id != "NA") |> dplyr::distinct(experiment, ID, unit_id)

cache <- new.env()
load_rank <- function(project, level) {
  key <- paste(project, level)
  if (is.null(cache[[key]])) {
    d <- res_dir(project, paste0("2A_rank_", level))
    cache[[key]] <- list(us = read_dir(file.path(d, "unit_id_rank")), rk = read_dir(file.path(d, "term_rank_enrichment")),
                         meta = if (level == "gene") read_dir(res_dir(project, "2B_meta_gene", "term_rank_meta")) else NULL)
  }
  cache[[key]]
}

for (pn in split(PANELS, seq_len(nrow(PANELS)))) {
  tab <- NULL; stats <- NULL
  if (pn$kind %in% c("rank", "rank_core")) {
    ld <- load_rank(pn$project, if (pn$kind == "rank") "gene" else "core")
    us <- dplyr::filter(ld$us, contrast == pn$contrast, map_key == pn$map)
    r <- dplyr::filter(ld$rk, contrast == pn$contrast, map_key == pn$map, side == pn$direction)
    m <- if (is.null(ld$meta)) NULL else dplyr::filter(ld$meta, contrast == pn$contrast, map_key == pn$map, side == pn$direction)
    if (!is.null(m) && nrow(m)) {
      terms <- m |> dplyr::filter(direction == pn$direction, stouffer_q <= Q_TERM) |>
        dplyr::transmute(ID, Description, test = "meta Stouffer", q = stouffer_q, effect_type = "median AUC", effect = median_auc, n_sig_experiments, n_experiments = n_total)
    } else {
      terms <- r |> dplyr::filter(direction == pn$direction, p.adjust <= Q_TERM) |> dplyr::group_by(ID) |>
        dplyr::summarise(Description = dplyr::first(Description), test = "per-experiment BH", q = min(p.adjust), effect_type = "AUC", effect = stats::median(auc),
                         n_sig_experiments = dplyr::n(), n_experiments = dplyr::n_distinct(us$experiment), .groups = "drop")
    }
    if (nrow(terms)) {
      terms <- term_columns(terms)
      core_info <- if (pn$kind == "rank_core")
        readr::read_csv(res_dir(pn$project, "1D_core_contig_species_labelstate.csv"), show_col_types = FALSE, col_types = readr::cols(.default = "c")) |>
          dplyr::distinct(core_value, protein_ids_all, core_source_species) |> dplyr::mutate(gene_symbols = uniprot_symbols(protein_ids_all)) |>
          dplyr::select(core_value, gene_symbols, protein_ids_all, core_source_species)
      tab <- assemble(dplyr::distinct(us, experiment, unit_id, members, unit_symbols), dplyr::select(us, experiment, unit_id, score),
                      long_ids(dplyr::filter(r, ID %in% terms$ID), "member_unit_ids"), terms, core_info = core_info)
      stats <- rank_stats(r, m, ld$rk, pn)
    }
  } else if (pn$kind == "membership") {
    d <- res_dir(pn$project, "2A_rank_gene")
    # test groups: treat_only (foreground) vs ctrl_only, shared and ctrl_weak (reported as ctrl_only); treat_weak units are in neither group
    cl <- read_dir(file.path(d, "unit_id_membership")) |>
      dplyr::filter(contrast == pn$contrast, detection_group %in% c("treat_only", "shared", "ctrl_only", "ctrl_weak")) |>
      dplyr::mutate(detection_group = dplyr::recode(detection_group, ctrl_weak = "ctrl_only"))
    mc <- read_chr(file.path(d, "term_membership_ora", "term_membership_ora.csv")) |> dplyr::filter(contrast == pn$contrast, map_key == pn$map)
    terms <- mc |> dplyr::filter(side == pn$direction, odds_ratio >= 1, p.adjust <= Q_TERM) |>
      dplyr::transmute(ID, Description, test = "membership hypergeometric", q = p.adjust, effect_type = "odds ratio", effect = odds_ratio,
                       n_sig_experiments = NA_integer_, n_experiments = dplyr::n_distinct(cl$experiment))
    if (nrow(terms)) {
      terms <- term_columns(terms)
      tab <- assemble(dplyr::distinct(cl, experiment, unit_id, members, unit_symbols), NULL, long_ids(dplyr::filter(mc, ID %in% terms$ID, !is.na(unit_ids)), "unit_ids"),
                      terms, extra = dplyr::distinct(cl, unit_id, detection_group))
      stats <- mc |> dplyr::filter(side == pn$direction, odds_ratio >= 1) |>
        dplyr::transmute(ID, Description, treat_only_units = n_A_treat_only, comparison_units = n_B_bmdc, treat_only_in_term = a_in_term, comparison_in_term = b_in_term,
                         odds_ratio, pvalue, qvalue = p.adjust, significant = p.adjust <= Q_TERM) |> dplyr::arrange(qvalue)
    }
  } else {
    d <- res_dir(pn$project, "term_wholeproteome_ora", pn$contrast)
    find <- function(stub) list.files(d, pattern = paste0(stub, pn$map, "\\.csv$"), recursive = TRUE, full.names = TRUE)
    o <- read_chr(find("term_wholeproteome_ora_")); fg <- read_chr(find("unit_id_wholeproteome_"))
    terms <- o |> dplyr::filter(p.adjust <= Q_TERM, signed_log2FE > 0) |>
      dplyr::transmute(ID, Description, test = "whole-proteome hypergeometric", q = p.adjust, effect_type = "log2 fold enrichment", effect = signed_log2FE,
                       n_sig_experiments = NA_integer_, n_experiments = 1L)
    if (nrow(terms)) {
      terms <- term_columns(terms)
      fg <- dplyr::mutate(fg, experiment = "LWP17")
      tab <- assemble(dplyr::select(fg, experiment, unit_id, members, unit_symbols), NULL,
                      long_ids(dplyr::mutate(dplyr::filter(o, ID %in% terms$ID), experiment = "LWP17"), "unit_ids"), terms)
      stats <- o |> dplyr::filter(signed_log2FE > 0) |>
        dplyr::transmute(ID, Description, n_universe_units, n_foreground_units, n_term_units_universe, n_term_units_foreground, signed_log2FE, pvalue,
                         qvalue = p.adjust, significant = p.adjust <= Q_TERM) |> dplyr::arrange(qvalue)
    }
  }
  if (is.null(tab)) message(pn$panel, ": no term at q <= ", Q_TERM) else write_panel(pn, terms, tab, stats)
}

# Table 1: peptides, cores, species and label assignments (cores passing the NetMHCIIpan filter, as in 1D)
T1_COLS <- c("experiment", "engine", "condition", "bioreplicate", "peptide_mod", "peptide_strip", "label_state", "intensity", "core_value", "pair_rankel",
             "core_source_species", "protein_ids_all", "core_label_arm")
for (project in c("apoT", "apoA20_apoJ", "SILAC", "SILAM"))
  readr::read_csv(res_dir(project, "1D_core_contig_species_labelstate.csv"), show_col_types = FALSE, guess_max = 1e5) |>
    dplyr::select(dplyr::all_of(T1_COLS)) |> readr::write_csv(file.path(CSV, paste0("Table1_peptides_", project, ".csv")))

# Workbooks: a Legend sheet and one sheet per file; Tables 2-4 have a term-statistics sheet followed by the unit sheet for each panel
panel_csv <- function(panel) paste0(panel, "__", PANELS$contrast[PANELS$panel == panel], "__", PANELS$map[PANELS$panel == panel], ".csv")
panels_of <- list(
  Supplementary_Table2_Figure1 = c("Fig1i_CC", "Fig1i_MF", "Fig1k", "Fig1l", "Fig1n", "Fig1o"),
  Supplementary_Table3_EDFigure1 = c("ED1d", "ED1e_CC", "ED1e_MF", "ED1f_CC", "ED1f_MF", "ED1g"),
  Supplementary_Table4_Figure2 = c("Fig2d", "Fig2e", "Fig2h_CC", "Fig2h_MF"))
sheets_of <- list(Supplementary_Table1_peptide_cores = setNames(paste0("Table1_peptides_", c("apoT", "apoA20_apoJ", "SILAC", "SILAM"), ".csv"), c("apoT", "apoA20_apoJ", "SILAC", "SILAM")))
for (nm in names(panels_of)) sheets_of[[nm]] <- unlist(lapply(panels_of[[nm]], function(p)
  setNames(c(paste0("termstats_", p, ".csv"), panel_csv(p)), c(paste0(p, "_terms"), paste0(p, if (startsWith(p, "ED1e")) "_cores" else "_units")))))
add_sheet <- function(wb, name, d) {
  openxlsx::addWorksheet(wb, name)
  openxlsx::writeData(wb, name, d, headerStyle = openxlsx::createStyle(textDecoration = "bold"))
  openxlsx::freezePane(wb, name, firstRow = TRUE)
  w <- vapply(d, function(x) min(60, max(nchar(as.character(utils::head(x, 200))), 0, na.rm = TRUE)), 1)
  openxlsx::setColWidths(wb, name, cols = seq_along(d), widths = pmax(10, pmin(60, pmax(w, nchar(names(d)) * 0.9))))
}
for (nm in names(sheets_of)) {
  wb <- openxlsx::createWorkbook()
  add_sheet(wb, "Legend", readr::read_csv(file.path(LEGENDS, paste0(nm, ".csv")), show_col_types = FALSE, progress = FALSE))
  for (sh in names(sheets_of[[nm]])) {
    f <- file.path(CSV, sheets_of[[nm]][[sh]])
    if (file.exists(f)) add_sheet(wb, sh, readr::read_csv(f, show_col_types = FALSE, guess_max = 1e5, progress = FALSE))
  }
  openxlsx::saveWorkbook(wb, file.path(OUT, paste0(nm, ".xlsx")), overwrite = TRUE)
}
