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
# 1A_standardize.r -- engine result tables -> 1A_standardized_<engine>.csv, one row per (peptide_mod, run), for every project.
# Usage: Rscript scripts/1A_standardize.r
# Input : projects/<project>/manifest.tsv (`inputs` section: file, engine, quant_column, experiment, condition, bioreplicate, isotope_label)
#         FragPipe combined_modified_peptide.tsv, PEAKS peptide CSV exports, and the Sipros table written by 0_sipros_group_fdr.R
#         (manifest path {RESULTS}/0_group_fdr_results/SILAM/sipros_psm_standard.tsv = <RESULTS_DIR>/...)
# Output: <RESULTS_DIR>/<project>/1A_standardized_<engine>.csv with the columns
#         experiment, engine, run, condition, bioreplicate, peptide_mod, peptide_strip, label_state, intensity, neglog10p,
#         protein_ids_engine, ptm_summary, source_file
# Rows are dropped when every protein is a contaminant entry (all engines) or a FragPipe decoy (rev_ prefix); Sipros decoys are handled in 0_sipros_group_fdr.R.
# Peptide label state (label_state) by project
#   apoT, apoA20_apoJ (unlabeled)  N for every peptide.
#   SILAC (FragPipe, PEAKS)        heavy Lys (+8) and Arg (+10) sites counted from the modification string (PEAKS also from the AScore text):
#                                  N = no K/R, L = none heavy, H = all heavy, M = some heavy.
#   SILAM FragPipe                 the 14N and 15N searches are separate fixed-mass database searches; the manifest isotope_label gives
#                                  L (14N) or H (15N); N if the peptide has no nitrogen.
#   SILAM Sipros                   15N enrichment of the PSM (MS2IsotopicAbundances, %): L < 10, H >= 90, M in between, N if not estimated.
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr); library(purrr); library(stringr); library(tibble) })

LABEL_SCHEME <- list(apoT = c(fragpipe = "none", peaks = "none"), apoA20_apoJ = c(fragpipe = "none", peaks = "none"),
                     SILAC = c(fragpipe = "silac", peaks = "silac"), SILAM = c(fragpipe = "silam", sipros = "sip"))
SIP_L_MAX <- 10; SIP_H_MIN <- 90; SIP_Q_MAX <- 0.01
CANONICAL_COLS <- c("experiment", "engine", "run", "condition", "bioreplicate", "peptide_mod", "peptide_strip", "label_state", "intensity",
                    "neglog10p", "protein_ids_engine", "ptm_summary", "source_file")

# ---- peptide and label helpers -----------------------------------------------------------------------------------------------------------
# modification-free sequence of a FragPipe / PEAKS peptide string
clean_peptide <- function(x) {
  x <- as.character(x)
  for (p in c("\\[[0-9.+-]+\\]", "\\(\\+?[0-9.+-]+\\)", "\\[[^]]*\\]", "\\([^)]*\\)")) x <- str_replace_all(x, p, "")
  x <- str_replace(str_replace(str_to_upper(x), "^[A-Z-]\\.", ""), "\\.[A-Z-]$", "")
  str_replace_all(x, "[^ACDEFGHIKLMNPQRSTVWYX]", "")
}
SILAC_HEAVY <- list(fragpipe = c(K = "K\\[8(?:\\.[0-9]+)?\\]", R = "R\\[10(?:\\.[0-9]+)?\\]"),
                    peaks = c(K = "K\\(\\+?8(?:\\.[0-9]+)?\\)", R = "R\\(\\+?10(?:\\.[0-9]+)?\\)"))
# SILAC label state of one peptide; PEAKS also lists heavy sites in the AScore field ("K12:13C(6) 15N(2) Silac label")
silac_state <- function(peptide_raw, engine, ascore = NA_character_) {
  clean <- clean_peptide(peptide_raw)
  total <- str_count(clean, "[KR]")
  inline <- str_count(peptide_raw, SILAC_HEAVY[[engine]][["K"]]) + str_count(peptide_raw, SILAC_HEAVY[[engine]][["R"]])
  from_ascore <- 0L
  if (engine == "peaks" && !is.na(ascore) && nzchar(ascore)) {
    k <- str_match_all(ascore, "K(\\d+):13C\\(6\\) 15N\\(2\\) Silac label")[[1]]; r <- str_match_all(ascore, "R(\\d+):13C\\(6\\) 15N\\(4\\) Silac label")[[1]]
    pos <- c(if (nrow(k)) paste0("K", k[, 2]), if (nrow(r)) paste0("R", r[, 2])); from_ascore <- length(unique(pos[!is.na(pos) & !grepl("NA$", pos)]))
  }
  heavy <- min(max(inline, from_ascore), total)
  tibble(peptide_strip = clean, label_state = if (total <= 0) "N" else if (heavy <= 0) "L" else if (heavy >= total) "H" else "M")
}
# nitrogen atoms per residue (backbone plus side chain); a peptide without nitrogen cannot carry the 15N label
N_PER_AA <- c(G = 1, A = 1, S = 1, T = 1, C = 1, P = 1, V = 1, L = 1, I = 1, F = 1, D = 1, E = 1, M = 1, Y = 1, N = 2, Q = 2, K = 2, W = 2, H = 3, R = 4)
silam_state <- function(isotope_label, clean) {
  n <- vapply(strsplit(clean, ""), function(a) sum(N_PER_AA[a], na.rm = TRUE), numeric(1))
  if (any(n > 0 & is.na(isotope_label))) stop("isotope_label is missing for a SILAM FragPipe/PEAKS row")
  if (any(n > 0 & !isotope_label %in% c("14N", "15N"))) stop("isotope_label must be 14N or 15N")
  tibble(peptide_strip = clean, label_state = ifelse(n <= 0, "N", ifelse(isotope_label == "15N", "H", "L")))
}
sip_state <- function(pct) {
  e <- suppressWarnings(as.numeric(pct)); e[!is.na(e) & (e < 0 | e > 100)] <- NA_real_
  case_when(is.na(e) ~ "N", e < SIP_L_MAX ~ "L", e >= SIP_H_MIN ~ "H", TRUE ~ "M")
}
# a row is dropped only when every protein is a contaminant entry
all_contaminant <- function(x, delim = ";") {
  re <- "(?i)(^|[|;,# _])(#?contam#?|contam_|cont_|con__|crap)"
  vapply(as.character(x), function(s) {
    if (is.na(s) || !nzchar(s)) return(FALSE)
    t <- trimws(unlist(strsplit(s, delim, fixed = TRUE))); t <- t[nzchar(t)]
    if (!length(t)) t <- s
    all(grepl(re, t, perl = TRUE))
  }, logical(1), USE.NAMES = FALSE)
}

# FragPipe decoy hits (rev_ prefix): a row is dropped only when its representative protein and every mapped protein are decoys
all_decoy <- function(protein_id, mapped) {
  vapply(seq_along(protein_id), function(i) {
    p <- trimws(c(protein_id[i], unlist(strsplit(mapped[i], ",", fixed = TRUE)))); p <- p[!is.na(p) & nzchar(p)]
    length(p) > 0 && all(startsWith(p, "rev_"))
  }, logical(1))
}

# ---- manifest ----------------------------------------------------------------------------------------------------------------------------
read_inputs <- function(path, project_dir) {
  l <- readLines(path, warn = FALSE); h <- grep("^#\\s*===\\s*SECTION:", l)
  k <- which(sub("^#\\s*===\\s*SECTION:\\s*(.*?)\\s*===\\s*$", "\\1", l[h]) == "inputs")
  end <- if (k < length(h)) h[k + 1L] - 1L else length(l)
  b <- l[(h[k] + 1L):end]; b <- b[!grepl("^\\s*\"?#|^\\s*$", b)]
  m <- read_tsv(I(paste(b, collapse = "\n")), show_col_types = FALSE, progress = FALSE, col_types = cols(.default = "c"))
  colnames(m) <- tolower(gsub("[^A-Za-z0-9]+", "", colnames(m)))
  m$file <- ifelse(startsWith(m$file, "{RESULTS}"), paste0(RESULTS_DIR, substring(m$file, 10)), m$file)   # {RESULTS} = RESULTS_DIR
  m |> transmute(file = ifelse(grepl("^(/|~)", file), file, normalizePath(file.path(project_dir, file), mustWork = FALSE)), engine = tolower(engine),
                 quant_column = quantcolumn, experiment, condition, bioreplicate,
                 isotope_label = if ("isotopelabel" %in% names(m)) isotopelabel else NA_character_,
                 run = paste(experiment, condition, bioreplicate, sep = "__"))
}
# one row per (peptide_mod, run); anything else would double-count intensity
canonical <- function(std, engine) {
  if (anyDuplicated(paste(std$peptide_mod, std$run, sep = "\r"))) stop(engine, ": duplicate (peptide_mod, run) rows")
  std |> mutate(engine = engine, across(c(experiment, run, condition, bioreplicate, peptide_mod, peptide_strip, label_state, protein_ids_engine, ptm_summary, source_file), as.character),
                intensity = as.numeric(intensity), neglog10p = as.numeric(neglog10p)) |>
    filter(!is.na(peptide_strip), peptide_strip != "", !is.na(run), run != "") |> select(all_of(CANONICAL_COLS)) |> as.data.frame()
}

for (project in run_projects(names(LABEL_SCHEME))) {
  project_dir <- file.path(PKG_ROOT, "projects", project)
  dir.create(file.path(RESULTS_DIR, project), showWarnings = FALSE, recursive = TRUE)
  inputs <- read_inputs(file.path(project_dir, "manifest.tsv"), project_dir)
  for (engine in sort(unique(inputs$engine))) {
    scheme <- LABEL_SCHEME[[project]][[engine]]
    inp <- inputs[inputs$engine == engine, ]
    if (!all(file.exists(inp$file))) { message(project, " / ", engine, ": input file not found yet (run 0_sipros_group_fdr.R first); skipped"); next }
    message(project, " / ", engine, " (", scheme, "): ", nrow(inp), " runs")

    if (engine == "fragpipe") {
      tables <- lapply(setNames(unique(inp$file), unique(inp$file)), read_tsv, show_col_types = FALSE, progress = FALSE)
      dat <- map_dfr(seq_len(nrow(inp)), function(i) {
        t <- tables[[inp$file[i]]]; col <- function(n) if (n %in% names(t)) as.character(t[[n]]) else NA_character_
        tibble(experiment = inp$experiment[i], run = inp$run[i], condition = inp$condition[i], bioreplicate = inp$bioreplicate[i],
               isotope_label = inp$isotope_label[i], peptide_mod = as.character(t[["Modified Sequence"]]),
               intensity = suppressWarnings(as.numeric(t[[inp$quant_column[i]]])), protein_id = col("Protein ID"),
               mapped_proteins = col("Mapped Proteins"), ptm_summary = col("Assigned Modifications"), source_file = basename(inp$file[i]))
      }) |> filter(!is.na(intensity), intensity > 0)
      dat <- dat[!all_contaminant(dat$protein_id) & !all_decoy(dat$protein_id, dat$mapped_proteins), ]
      ls <- switch(scheme, none = tibble(peptide_strip = clean_peptide(dat$peptide_mod), label_state = "N"),
                   silac = map_dfr(dat$peptide_mod, silac_state, engine = "fragpipe"),
                   silam = silam_state(dat$isotope_label, clean_peptide(dat$peptide_mod)))
      dat <- bind_cols(dat, ls)
      # protein_ids_engine = FragPipe's representative protein plus every other protein in "Mapped Proteins" (comma list -> ":" groups)
      mapped <- ifelse(is.na(dat$mapped_proteins) | !nzchar(dat$mapped_proteins), NA_character_, gsub(",\\s*", ":", dat$mapped_proteins))
      dat$protein_ids_engine <- case_when(is.na(dat$protein_id) | !nzchar(dat$protein_id) ~ mapped, is.na(mapped) ~ dat$protein_id,
                                          TRUE ~ paste(dat$protein_id, mapped, sep = ":"))
      std <- dat |> mutate(neglog10p = NA_real_)
    } else if (engine == "peaks") {
      tables <- lapply(setNames(unique(inp$file), unique(inp$file)), read_csv, show_col_types = FALSE, progress = FALSE)
      dat <- map_dfr(seq_len(nrow(inp)), function(i) {
        t <- tables[[inp$file[i]]]; col <- function(n) if (n %in% names(t)) t[[n]] else NA_character_
        tibble(experiment = inp$experiment[i], run = inp$run[i], condition = inp$condition[i], bioreplicate = inp$bioreplicate[i],
               isotope_label = inp$isotope_label[i], peptide_mod = as.character(t$Peptide), intensity = suppressWarnings(as.numeric(t[[inp$quant_column[i]]])),
               neglog10p = suppressWarnings(as.numeric(col("-10lgP"))), protein_ids_engine = as.character(col("Accession")),
               ptm_summary = as.character(col("PTM")), ascore = as.character(col("AScore")), source_file = basename(inp$file[i]))
      }) |> filter(!is.na(intensity), intensity > 0)
      dat <- dat[!all_contaminant(dat$protein_ids_engine), ]
      ls <- switch(scheme, none = tibble(peptide_strip = clean_peptide(dat$peptide_mod), label_state = "N"),
                   silac = map2_dfr(dat$peptide_mod, dat$ascore, ~ silac_state(.x, "peaks", .y)),
                   silam = silam_state(dat$isotope_label, clean_peptide(dat$peptide_mod)))
      std <- bind_cols(dat, ls)
    } else {   # sipros: PSM table from 0_sipros_group_fdr.R; quant_column names the sample
      tbl <- read_tsv(unique(inp$file), show_col_types = FALSE, progress = FALSE)
      dat <- map_dfr(seq_len(nrow(inp)), function(i) {
        tbl |> filter(sample == inp$quant_column[i]) |>
          transmute(experiment = inp$experiment[i], run = inp$run[i], condition = inp$condition[i], bioreplicate = inp$bioreplicate[i], psm_id, label, q_group,
                    peptide_mod_in = peptide_mod, peptide_strip, proteins, enrichment_pct, log10_precursor_intensity, source_file = basename(inp$file[i]))
      }) |> filter(label == "target", !is.na(q_group), q_group <= SIP_Q_MAX)
      dat <- dat[!all_contaminant(dat$proteins, ","), ]
      dat$label_state <- sip_state(dat$enrichment_pct)
      dat$peptide_mod <- paste0(dat$peptide_mod_in, "[15N_", dat$label_state, "]")
      if (any(clean_peptide(dat$peptide_mod) != dat$peptide_strip)) stop("label tag changed the peptide sequence")
      # PSMs of one peptide and label in one run are summed (precursor intensity); rows without any intensity are not observations
      std <- dat |> group_by(experiment, run, condition, bioreplicate, peptide_mod, peptide_strip, label_state, source_file) |>
        summarise(n_psms = n(), intensity = if (all(is.na(log10_precursor_intensity))) NA_real_ else sum(10^log10_precursor_intensity, na.rm = TRUE),
                  best_q = min(q_group, na.rm = TRUE), enr_median = median(enrichment_pct, na.rm = TRUE),
                  enr_min = suppressWarnings(min(enrichment_pct, na.rm = TRUE)), enr_max = suppressWarnings(max(enrichment_pct, na.rm = TRUE)),
                  protein_ids_engine = paste(sort(unique(unlist(strsplit(proteins, "[,;]\\s*")))), collapse = ";"), .groups = "drop") |>
        filter(!is.na(intensity), intensity > 0) |>
        mutate(neglog10p = -log10(pmax(best_q, .Machine$double.xmin)),
               ptm_summary = sprintf("15N_pct=%.4g[%.4g-%.4g];n_psms=%d", enr_median, enr_min, enr_max, n_psms))
    }
    write_csv(canonical(std, engine), file.path(RESULTS_DIR, project, paste0("1A_standardized_", engine, ".csv")))
  }
}
