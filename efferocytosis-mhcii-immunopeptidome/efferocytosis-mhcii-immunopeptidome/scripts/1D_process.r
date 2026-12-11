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
# 1D_process.r -- 1A_standardized_<engine>.csv -> 1D_core_contig_species_labelstate.csv, for every project.
# Usage: Rscript scripts/1D_process.r
# Steps per project
#   1. NetMHCIIpan-4.3 (H-2-IAb, -BA) on every unique 9-50 mer; the parsed table is kept in <RESULTS_DIR>/<project>/netmhciipan/1B_netmhciipan_output.csv.
#      Unless RECOMPUTE_NETMHCIIPAN is TRUE, the table of the submission (DEPOSITED_DIR) is copied there first and only peptides it does not cover
#      are predicted (NetMHCIIpan is not part of the package; install it with scripts/install_netmhciipan.r, location NETMHCIIPAN_HOME).
#   2. Cores: a 9-mer core is kept when its best RankEL over all its peptides is <= 5; every peptide-core pair on a kept core stays.
#   3. Species: each core's proteins come from the engines' own accessions when the peptide is an exact substring of that accession's sequence
#      in the reference proteome, else from an exact search of the peptide against the whole proteome (multi-hits narrowed by sibling
#      peptides of the same core). core_source_species = human, mouse, ambiguous (both) or neither.
#   4. Label: core_label_arm pools the peptide label states of a core over its runs and engines per experiment and condition:
#      M if any M or both H and L, else H if only H, L if only L, N if nothing labelable.
# Input : <RESULTS_DIR>/<project>/1A_standardized_*.csv, reference FASTA files (MOUSE_FASTA, HUMAN_FASTA in scripts/settings.r)
# Output: <RESULTS_DIR>/<project>/1D_core_contig_species_labelstate.csv, netmhciipan/{1B_netmhciipan_output.csv,1D_core_selection.tsv}
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr); library(purrr); library(stringr); library(tibble) })
`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

ALLELE <- "H-2-IAb"; MIN_PEPTIDE_LENGTH <- 9L; MAX_PEPTIDE_LENGTH <- 50L; CHUNK_SIZE <- 100000L
CORE_RANKEL_MAX <- 5; MIN_CORE_LENGTH <- 9L
PROJECTS <- list(apoT = FALSE, apoA20_apoJ = TRUE, SILAC = TRUE, SILAM = FALSE)   # name = human proteome needed

# ---- NetMHCIIpan ------------------------------------------------------------------------------------------------------------------------
run_netmhciipan <- function(peptides, work) {
  exe <- file.path(NETMHCIIPAN_HOME, "bin", "NetMHCIIpan-4.3")
  if (is.na(NETMHCIIPAN_HOME) || !file.exists(exe)) stop("NetMHCIIpan-4.3 not found at ", NETMHCIIPAN_HOME, " (expected bin/NetMHCIIpan-4.3). Install it with scripts/install_netmhciipan.r (see README), or set RECOMPUTE_NETMHCIIPAN to FALSE to reuse the predictions of the submission.")
  Sys.setenv(NETMHCIIpan = NETMHCIIPAN_HOME)
  dir.create(work, showWarnings = FALSE, recursive = TRUE)
  chunk <- ceiling(seq_along(peptides) / CHUNK_SIZE)
  outs <- vapply(unique(chunk), function(i) {
    inp <- file.path(work, sprintf("chunk_%03d_peptides.txt", i)); out <- file.path(work, sprintf("chunk_%03d_output.txt", i))
    readr::write_lines(peptides[chunk == i], inp)
    st <- system2(exe, c("-f", inp, "-inptype", "1", "-a", ALLELE, "-rankS", "1", "-rankW", "5", "-BA", "-s"), stdout = out, stderr = out)
    if (!identical(st, 0L)) stop("NetMHCIIpan failed on ", inp)
    out
  }, character(1))
  # NetMHCIIpan's last column (<=SB / <=WB) exists only for binders: dropped so every line has the same number of fields
  clean <- function(f) { l <- trimws(readLines(f, warn = FALSE)); l <- l[nzchar(l) & !grepl("^#|^-{5,}$|^Number of strong binders", l)]
                         trimws(gsub("<=\\s*(SB|WB)\\s*$", "", l)) }
  norm_header <- function(x) {
    from <- c("%Rank_EL", "Score_EL", "Exp_Bind", "Score_BA", "%Rank_BA", "Core_Rel")
    to   <- c("RankEL", "ScoreEL", "ExpBind", "ScoreBA", "RankBA", "CoreRel")
    for (i in seq_along(from)) x <- gsub(from[i], to[i], x, fixed = TRUE)
    trimws(gsub("\\s*BindLevel\\s*$", "", x))
  }
  chunks <- lapply(outs, clean)
  hdr_re <- "^Pos +MHC +Peptide +Of +Core"
  header <- norm_header(chunks[[1]][grep(hdr_re, chunks[[1]])[1]])
  body <- unlist(lapply(chunks, function(l) { i <- grep(hdr_re, l); b <- l[(i[1] + 1L):length(l)]; b <- b[nzchar(b)]; b[b != header] }), use.names = FALSE)
  parsed <- tibble::as_tibble(readr::read_table(I(paste(c(header, body), collapse = "\n")), show_col_types = FALSE))
  parsed |> dplyr::mutate(RankEL = suppressWarnings(as.numeric(RankEL)),
    binder_class = dplyr::case_when(!is.na(RankEL) & RankEL <= 1 ~ "strong_binder", !is.na(RankEL) & RankEL <= 5 ~ "weak_binder",
                                    !is.na(RankEL) ~ "non_binder", TRUE ~ NA_character_))
}

# ---- reference proteomes and protein assignment ----------------------------------------------------------------------------------------
parse_fasta <- function(file, species) {
  l <- readLines(file, warn = FALSE); h <- which(substr(l, 1, 1) == ">"); e <- c(h[-1] - 1L, length(l))
  acc <- function(x) { x <- sub("^>", "", x); if (grepl("^[^|]+\\|[^|]+\\|", x)) sub("^[^|]+\\|([^|]+)\\|.*$", "\\1", x) else sub("^([^ ]+).*$", "\\1", x) }
  purrr::map2_dfr(h, e, function(i, j) tibble::tibble(accession = acc(l[i]), sequence = toupper(paste(l[(i + 1L):j], collapse = "")), fasta_species = species))
}
empty_fasta <- tibble::tibble(accession = character(), sequence = character(), fasta_species = character())
# bare accessions from an engine protein string; PEAKS separates several proteins with ":"
engine_accessions <- function(x) {
  one <- function(g) {
    t <- strsplit(g, "\\|")[[1]]; t <- t[!grepl("_", t)]; t <- unique(t[!(tolower(t) %in% c("tr", "sp", "decoy", "rev", "contam", ""))])
    if (!length(t)) return(NA_character_)
    shaped <- t[grepl("^[A-Z][0-9][A-Z0-9]{3,8}[0-9]$", sub("-\\d+$", "", t))]
    sub("-\\d+$", "", if (length(shaped)) shaped[1] else t[1])
  }
  lapply(as.character(x), function(s) if (is.na(s) || !nzchar(s)) character(0) else unique(na.omit(vapply(strsplit(s, ":")[[1]], one, character(1)))))
}
# one concatenated sequence per proteome ("*" between proteins) so one match call searches the whole proteome
proteome_index <- function(fa) {
  if (!nrow(fa)) return(NULL)
  n <- nchar(fa$sequence); ends <- cumsum(n) + seq_along(n) - 1L
  list(seq = Biostrings::AAString(paste(fa$sequence, collapse = "*")), starts = ends - n + 1L, accession = fa$accession)
}
proteome_hits <- function(pep, ix) {
  if (is.null(ix)) return(character(0))
  st <- BiocGenerics::start(Biostrings::matchPattern(pep, ix$seq, fixed = TRUE))
  if (!length(st)) character(0) else sort(unique(ix$accession[findInterval(st, ix$starts)]))
}
# pep_dist: distinct (core_value, peptide_strip, engine, protein_ids_engine). Returns one row per core.
resolve_proteins <- function(pep_dist, human_fa, mouse_fa) {
  pd <- pep_dist |> dplyr::mutate(norm_acc = engine_accessions(protein_ids_engine)) |> tidyr::unnest(norm_acc, keep_empty = TRUE)
  hl <- if (nrow(human_fa)) split(human_fa$sequence, human_fa$accession) else list()
  ml <- if (nrow(mouse_fa)) split(mouse_fa$sequence, mouse_fa$accession) else list()
  has <- function(pep, acc, lk) { s <- lk[[acc]]; !is.null(s) && grepl(pep, s[1], fixed = TRUE) }
  # Step 1: the engine's own accession, confirmed when the peptide is a substring of that accession's sequence
  s1 <- pd |> dplyr::filter(!is.na(norm_acc)) |> dplyr::distinct(peptide_strip, norm_acc) |>
    dplyr::mutate(species = dplyr::case_when(norm_acc %in% names(hl) & norm_acc %in% names(ml) ~ "ambiguous_db", norm_acc %in% names(hl) ~ "human",
                                             norm_acc %in% names(ml) ~ "mouse", TRUE ~ NA_character_), valid = FALSE)
  if (nrow(s1)) s1$valid <- purrr::pmap_lgl(list(s1$peptide_strip, s1$norm_acc, s1$species), function(p, a, sp) {
    if (is.na(sp)) FALSE else if (sp == "human") has(p, a, hl) else if (sp == "mouse") has(p, a, ml) else has(p, a, hl) || has(p, a, ml) })
  s1 <- dplyr::filter(s1, valid)
  conf1 <- pd |> dplyr::filter(!is.na(norm_acc)) |> dplyr::inner_join(s1, by = c("peptide_strip", "norm_acc")) |>
    dplyr::distinct(core_value, accession = norm_acc, species)
  # Step 2: peptides without any confirmed engine accession are searched against the whole proteome
  cand <- pd |> dplyr::filter(!peptide_strip %in% s1$peptide_strip) |> dplyr::distinct(core_value, peptide_strip)
  hi <- proteome_index(human_fa); mi <- proteome_index(mouse_fa)
  hits <- cand |> dplyr::mutate(all_hits = purrr::map(peptide_strip, function(p) { h <- proteome_hits(p, hi); m <- proteome_hits(p, mi)
    tibble::tibble(accession = c(h, m), species = c(rep("human", length(h)), rep("mouse", length(m)))) }), n_hits = purrr::map_int(all_hits, nrow))
  one_hit <- if (any(hits$n_hits == 1)) hits |> dplyr::filter(n_hits == 1) |> tidyr::unnest(all_hits) |> dplyr::distinct(core_value, accession, species) else
    tibble::tibble(core_value = character(), accession = character(), species = character())
  pre <- dplyr::bind_rows(conf1, one_hit) |> dplyr::distinct(core_value, accession, species)
  # multi-hit peptides: keep the candidates confirmed by sibling peptides of the same core; if none, keep all candidates
  multi <- dplyr::filter(hits, n_hits > 1); resolved <- list()
  if (nrow(multi)) {
    sib <- split(pre$accession, pre$core_value)
    for (i in seq_len(nrow(multi))) {
      cand_i <- multi$all_hits[[i]]; keep <- dplyr::filter(cand_i, accession %in% (sib[[multi$core_value[i]]] %||% character(0)))
      resolved[[i]] <- dplyr::mutate(if (nrow(keep)) keep else cand_i, core_value = multi$core_value[i])
    }
  }
  conf <- dplyr::bind_rows(pre, dplyr::bind_rows(resolved)) |> dplyr::distinct(core_value, accession, species)
  by_core <- conf |> dplyr::group_by(core_value) |>
    dplyr::summarise(protein_ids_human = { h <- sort(unique(accession[species == "human"])); if (length(h)) paste(h, collapse = ";") else NA_character_ },
                     protein_ids_mouse = { m <- sort(unique(accession[species == "mouse"])); if (length(m)) paste(m, collapse = ";") else NA_character_ },
                     protein_ids_all = { u <- sort(unique(accession)); if (length(u)) paste(u, collapse = ";") else NA_character_ },
                     human_id_count = dplyr::n_distinct(accession[species == "human"]), mouse_id_count = dplyr::n_distinct(accession[species == "mouse"]), .groups = "drop")
  rep_pep <- pd |> dplyr::mutate(pep_len = nchar(peptide_strip)) |> dplyr::group_by(core_value) |> dplyr::slice_max(pep_len, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |> dplyr::select(core_value, representative_peptide = peptide_strip)
  tibble::tibble(core_value = unique(pd$core_value)) |> dplyr::left_join(by_core, by = "core_value") |>
    dplyr::mutate(human_id_count = tidyr::replace_na(human_id_count, 0L), mouse_id_count = tidyr::replace_na(mouse_id_count, 0L),
                  core_source_species = dplyr::case_when(human_id_count > 0 & mouse_id_count > 0 ~ "ambiguous", human_id_count > 0 ~ "human",
                                                         mouse_id_count > 0 ~ "mouse", TRUE ~ "neither")) |>
    dplyr::left_join(rep_pep, by = "core_value") |>
    dplyr::select(core_value, core_source_species, human_id_count, mouse_id_count, protein_ids_human, protein_ids_mouse, protein_ids_all, representative_peptide)
}

# label state of one core in one arm, from its peptides' label states
arm_label <- function(states) {
  st <- states[!is.na(states) & states %in% c("L", "M", "H", "N")]
  nL <- sum(st == "L"); nM <- sum(st == "M"); nH <- sum(st == "H"); nN <- sum(st == "N")
  tibble::tibble(core_label_arm = if (nL + nM + nH == 0) "N" else if (nM > 0 || (nH > 0 && nL > 0)) "M" else if (nH > 0) "H" else "L",
                 n_pep_H = nH, n_pep_M = nM, n_pep_L = nL, n_pep_N = nN)
}

mouse_fa <- parse_fasta(MOUSE_FASTA, "mouse")
human_fa <- NULL
for (project in run_projects(names(PROJECTS))) {
  message("\n== ", project)
  res <- file.path(RESULTS_DIR, project); dir.create(file.path(res, "netmhciipan"), showWarnings = FALSE, recursive = TRUE)
  files <- sort(list.files(res, pattern = "^1A_standardized_.*\\.csv$", full.names = TRUE))
  engine_tbl <- dplyr::bind_rows(lapply(files, readr::read_csv, show_col_types = FALSE)) |> dplyr::filter(!is.na(peptide_strip), peptide_strip != "")

  # 1. NetMHCIIpan: the saved table is reused; peptides it does not cover are predicted now
  f1b <- file.path(res, "netmhciipan", "1B_netmhciipan_output.csv")
  if (RECOMPUTE_NETMHCIIPAN) unlink(f1b) else if (!file.exists(f1b)) {
    dep <- file.path(DEPOSITED_DIR, project, "netmhciipan", "1B_netmhciipan_output.csv")
    if (file.exists(dep)) file.copy(dep, f1b)
  }
  peps <- engine_tbl |> dplyr::mutate(len = nchar(peptide_strip)) |> dplyr::filter(len >= MIN_PEPTIDE_LENGTH, len <= MAX_PEPTIDE_LENGTH) |>
    dplyr::distinct(peptide_strip, len) |> dplyr::arrange(len, peptide_strip)
  parsed <- if (file.exists(f1b)) readr::read_csv(f1b, show_col_types = FALSE, col_types = readr::cols(.default = "c", RankEL = "d")) else NULL
  todo <- setdiff(peps$peptide_strip, parsed$Peptide)
  if (length(todo)) {
    message(project, ": running NetMHCIIpan for ", length(todo), " peptide(s)")
    parsed <- dplyr::bind_rows(parsed, run_netmhciipan(todo, file.path(tempdir(), paste0("netmhciipan_", project))) |> dplyr::mutate(dplyr::across(-RankEL, as.character)))
    readr::write_csv(parsed, f1b, na = "")
  }

  # 2. cores
  net <- parsed |> dplyr::transmute(peptide_strip = Peptide, core_value = Core, pair_rankel = RankEL, MHC = MHC) |>
    dplyr::filter(!is.na(peptide_strip), peptide_strip != "", !is.na(core_value), core_value != "", nchar(core_value) >= MIN_CORE_LENGTH,
                  peptide_strip %in% engine_tbl$peptide_strip)   # only peptides of the current 1A tables take part in core selection
  core_best <- net |> dplyr::group_by(core_value) |>
    dplyr::summarise(core_best_rankel = min(pair_rankel, na.rm = TRUE), n_pairs = dplyr::n(), .groups = "drop") |>
    dplyr::mutate(core_passes = core_best_rankel <= CORE_RANKEL_MAX)
  readr::write_tsv(core_best, file.path(res, "netmhciipan", "1D_core_selection.tsv"))
  keep <- net |> dplyr::filter(core_value %in% core_best$core_value[core_best$core_passes]) |> dplyr::distinct(peptide_strip, core_value, pair_rankel, MHC)
  pep <- dplyr::inner_join(engine_tbl, keep, by = "peptide_strip", relationship = "many-to-many")
  if (anyDuplicated(paste(pep$engine, pep$peptide_mod, pep$label_state, pep$core_value, pep$run, sep = "\r")))
    stop(project, ": duplicate (engine, peptide_mod, label_state, core, run) rows after the core join")

  # 3. species and proteins
  if (PROJECTS[[project]] && is.null(human_fa)) human_fa <- parse_fasta(HUMAN_FASTA, "human")
  contig_map <- resolve_proteins(dplyr::distinct(pep, core_value, peptide_strip, engine, protein_ids_engine),
                                 if (PROJECTS[[project]]) human_fa else empty_fasta, mouse_fa)

  # 4. label per core and arm
  core_arm <- pep |> dplyr::group_by(core_value, experiment, condition) |>
    dplyr::group_modify(function(df, key) arm_label(df$label_state)) |> dplyr::ungroup()
  readr::write_csv(pep |> dplyr::left_join(contig_map, by = "core_value") |> dplyr::left_join(core_arm, by = c("core_value", "experiment", "condition")),
                   file.path(res, "1D_core_contig_species_labelstate.csv"))
}
