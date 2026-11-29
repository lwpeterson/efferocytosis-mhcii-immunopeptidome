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
# 0_sipros_group_fdr.R -- SILAM Sipros/Percolator PSMs -> group-specific FDR -> sipros_psm_standard.tsv (input of 1A_standardize.r).
# Usage: Rscript scripts/0_sipros_group_fdr.R
# Steps
#   1. Reference sets from the apoT 1D file (label-free data; experiments LWP07, LWP12, LWP13 and LWP14, no SILAM data): the observed peptide
#      sequences and the UniProt accessions of their source proteins that are present in the Sipros search database.
#   2. Every PSM is assigned to one group: narrow_peptide (sequence is an observed peptide), narrow_protein_other (not observed, but all source
#      proteins are in the accession list) or rest_of_proteome. Decoys are reversed back to target orientation first, so they inherit their
#      target's group. Within each group q = (cumulative decoys + 1) / cumulative targets in descending Percolator score, taken as a cumulative
#      minimum from the lowest score up. Percolator is not rerun.
#   3. Export: targets with min(q_global, q_group) <= 0.01 in the standard long format, with the modification-bearing peptide recovered from
#      the Percolator target table and the per-PSM 15N enrichment (MS2IsotopicAbundances, 0-100). Exp10_v2 (unlabeled control) is not exported.
# Input : projects/apoT/results/1D_core_contig_species_labelstate.csv (experiments other than LWP10)
#         SIPROS_PSM_DIR (config/paths.r): {sample}_target_psms.tsv, {sample}_decoy_psms.tsv, {sample}.pin, target_swissprot_plus_contam.fasta
# Output: 0_group_fdr_results/SILAM/{narrow_accessions.tsv, observed_peptides.tsv, <sample>_group_fdr_psms.tsv.gz, group_fdr_summary.tsv}
#         0_search_results/SILAM/sipros/sipros_psm_standard.tsv
# Needs the `cut` command (the .pin files are wide; only five columns are read).
suppressPackageStartupMessages({ library(tidyverse); library(stringi) })

SAMPLES <- c("Exp10_v1", "Exp10_v2", "Exp10_v3", "Exp11_v1", "Exp11_v3")
NOT_EXPORTED <- "Exp10_v2"
Q <- 0.01
out_dir  <- file.path(PKG_ROOT, "0_group_fdr_results", "SILAM")
std_file <- file.path(PKG_ROOT, "0_search_results", "SILAM", "sipros", "sipros_psm_standard.tsv")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE); dir.create(dirname(std_file), showWarnings = FALSE, recursive = TRUE)

# ---- 1. observed peptides and source-protein accessions ---------------------------------------------------------------------------------
one_d <- read_csv(file.path(PKG_ROOT, "projects", "apoT", "results", "1D_core_contig_species_labelstate.csv"), show_col_types = FALSE, progress = FALSE) |>
  filter(experiment != "LWP10")   # LWP10 is also a SILAM experiment and is not used for the reference lists
if (!dir.exists(SIPROS_PSM_DIR)) stop("Percolator inputs not found in ", SIPROS_PSM_DIR, ": they are deposited separately (see README); the results of this step are included in 0_group_fdr_results/")
hdr <- grep("^>", readLines(file.path(SIPROS_PSM_DIR, "target_swissprot_plus_contam.fasta")), value = TRUE)
db_acc <- str_match(hdr, "^>(?:sp|tr)\\|([^|]+)\\|")[, 2]; db_acc <- db_acc[!is.na(db_acc)]   # contaminant entries are never narrow
acc_tbl <- one_d |> distinct(peptide_strip, protein_ids_mouse) |> separate_longer_delim(protein_ids_mouse, ";") |>
  mutate(acc = str_remove(str_trim(protein_ids_mouse), "-\\d+$")) |> filter(!is.na(acc), acc != "") |> distinct(peptide_strip, acc)
narrow_acc <- unique(acc_tbl$acc[acc_tbl$acc %in% db_acc])
observed_peps <- unique(one_d$peptide_strip)
write_tsv(tibble(accession = narrow_acc), file.path(out_dir, "narrow_accessions.tsv"))
write_tsv(tibble(peptide = observed_peps), file.path(out_dir, "observed_peptides.tsv"))

# ---- 2. group-specific FDR per sample ---------------------------------------------------------------------------------------------------
read_psms <- function(path, label) {
  read_tsv(path, show_col_types = FALSE, progress = FALSE) |>
    transmute(PSMId, score, q_global = `q-value`, peptide_bracket = peptide,
              pep = str_remove_all(str_match(peptide, "\\[(.*)\\]")[, 2], "[^A-Z]"),   # Sipros writes F[PEPTIDE]G; keep the residues
              proteins = str_remove_all(proteinIds, "[{}]"), label = label)
}
# only the needed .pin columns are read, by index with `cut` (the Proteins field can contain tabs)
read_pin <- function(path) {
  hdr <- strsplit(readLines(path, n = 1), "\t")[[1]]
  idx <- match(c("SpecId", "MS1IsotopicAbundances", "MS2IsotopicAbundances", "log10_precursorIntensities", "peptideLengths"), hdr)
  tmp <- tempfile(fileext = ".tsv"); on.exit(unlink(tmp))
  system2("cut", c(paste0("-f", paste(idx, collapse = ",")), shQuote(path)), stdout = tmp)
  read_tsv(tmp, show_col_types = FALSE, progress = FALSE) |> rename(PSMId = SpecId)
}
# accessions of a Percolator protein field; Decoy_ prefixes are removed so a decoy inherits its target's group
parse_accessions <- function(x) {
  a <- str_remove(str_split(str_remove_all(x, "[{}]"), "[,;\\s]+")[[1]], "^Decoy_")
  str_match(a, "^(?:sp|tr)\\|([^|]+)\\|")[, 2] |> discard(is.na)
}

all_res <- map(SAMPLES, function(s) {
  psms <- bind_rows(read_psms(file.path(SIPROS_PSM_DIR, paste0(s, "_target_psms.tsv")), "target"),
                    read_psms(file.path(SIPROS_PSM_DIR, paste0(s, "_decoy_psms.tsv")), "decoy")) |>
    mutate(pep_t = if_else(label == "decoy", stri_reverse(pep), pep))
  memb <- tibble(pep_t = unique(psms$pep_t)) |> mutate(narrow_pep = pep_t %in% observed_peps)
  prot <- psms |> distinct(proteins) |> mutate(all_narrow = map_lgl(proteins, function(p) { a <- parse_accessions(p); length(a) > 0 && all(a %in% narrow_acc) }))
  res <- psms |> left_join(memb, by = "pep_t") |> left_join(prot, by = "proteins") |>
    mutate(group = case_when(narrow_pep ~ "narrow_peptide", all_narrow ~ "narrow_protein_other", TRUE ~ "rest_of_proteome")) |>
    group_by(group) |> arrange(desc(score), .by_group = TRUE) |>
    mutate(n_decoy_cum = cumsum(label == "decoy"), n_target_cum = cumsum(label == "target"),
           fdr_running = (n_decoy_cum + 1) / pmax(n_target_cum, 1), q_group = rev(cummin(rev(fdr_running)))) |>
    ungroup() |> select(-n_decoy_cum, -n_target_cum, -fdr_running) |>
    left_join(read_pin(file.path(SIPROS_PSM_DIR, paste0(s, ".pin"))), by = "PSMId")
  final <- res |> mutate(sample = s) |>
    select(sample, PSMId, label, group, score, q_global, q_group, peptide = pep, peptide_target_orientation = pep_t, proteins, peptide_bracket,
           any_of(c("MS1IsotopicAbundances", "MS2IsotopicAbundances", "log10_precursorIntensities", "peptideLengths")))
  write_tsv(select(final, -peptide_bracket), file.path(out_dir, paste0(s, "_group_fdr_psms.tsv.gz")))
  final
}) |> list_rbind()

all_res |> group_by(sample, group) |>
  summarise(targets = sum(label == "target"), decoys = sum(label == "decoy"), target_decoy = round(targets / pmax(decoys, 1), 2),
            global_pass = sum(label == "target" & q_global <= Q), group_pass = sum(label == "target" & q_group <= Q),
            group_decoys_at_thr = sum(label == "decoy" & q_group <= Q), .groups = "drop") |>
  arrange(group, sample) |> write_tsv(file.path(out_dir, "group_fdr_summary.tsv"))

# ---- 3. standard long table for 1A_standardize.r ----------------------------------------------------------------------------------------
std <- all_res |>
  filter(!sample %in% NOT_EXPORTED, label == "target", pmin(q_global, q_group, na.rm = TRUE) <= Q) |>
  transmute(sample, psm_id = PSMId, label, group, score, q_global, q_group,
            peptide_mod = coalesce(str_match(peptide_bracket, "\\[(.*)\\]")[, 2], peptide),   # modification symbols inside the brackets are kept
            peptide_strip = peptide, proteins,
            enrichment_pct = suppressWarnings(as.numeric(MS2IsotopicAbundances)), enrichment_source = "ms2_isotopic_abundance",
            log10_precursor_intensity = suppressWarnings(as.numeric(log10_precursorIntensities)),
            ms1_isotopic_abundance = suppressWarnings(as.numeric(MS1IsotopicAbundances)),
            peptide_length = suppressWarnings(as.integer(peptideLengths)), search_type = "Regular", validation_status = "group_fdr")
bad <- !is.na(std$peptide_mod) & str_remove_all(std$peptide_mod, "[^A-Z]") != std$peptide_strip
std$peptide_mod[bad] <- std$peptide_strip[bad]
write_tsv(std, std_file)
