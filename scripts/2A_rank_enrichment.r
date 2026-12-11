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
# 2A_rank_enrichment.r -- per-experiment rank enrichment for every project, plus the membership ORA.
# Usage: Rscript scripts/2A_rank_enrichment.r
# Input : projects/<project>/manifest.tsv and <RESULTS_DIR>/<project>/1D_core_contig_species_labelstate.csv
# Output: <RESULTS_DIR>/<project>/2A_rank_gene/ (and 2A_rank_core/ for the CORE_RUN contrast)
#           unit_id_rank/<experiment>__<contrast>__<map>.csv     one row per ranked unit: symbols, member genes, cores, score, detection in each arm
#           term_rank_enrichment/<contrast>/<map folder>/*.csv   Mann-Whitney rank enrichment per term (maps listed in the manifest)
#           unit_id_membership/, term_membership_ora/term_membership_ora.csv   (MEMBERSHIP_RUN contrast only) detection group of each unit and the
#                                                                hypergeometric test of treatment-only vs control / detected units per term
# Contrast types (manifest sections)
#   contrasts    apoT, apoA20, apoJ: treatment vs control, all label states, species set per contrast
#   comparisons  SILAC, SILAM: numerator vs denominator rows defined by label state and species (see manifests)
# Unit "gene" (protein-antigen unit) = median score over all cores of the unit; genes linked through shared cores form one unit (union of their terms, counted once; see
# analysis_functions.r, ambig_unit_map). Unit "core" ranks cores directly (sensitivity run); a multi-gene core is counted once with the union of its genes' terms.
source(file.path(PKG_ROOT, "scripts", "analysis_functions.r"))

projects <- c("apoT", "apoA20_apoJ", "SILAC", "SILAM")
# analyses beyond the gene-unit rank run that the supplementary tables use: core ranking (ED1e) and membership check (ED1f), one contrast and map each
CORE_RUN <- list(project = "apoA20_apoJ", contrast = "apoA20_vs_BMDC_all_mouse_all", maps = c("go_slim_cc", "go_slim_mf"))
MEMBERSHIP_RUN <- list(project = "apoA20_apoJ", contrast = "apoA20_vs_BMDC_all_mouse_all", maps = c("go_slim_cc", "go_slim_mf"))

pairs_of <- function(x) lapply(trimws(strsplit(as.character(x), ";")[[1]]), function(z) trimws(strsplit(z, ":")[[1]]))
split_list <- function(x) trimws(strsplit(as.character(x), "[,;]")[[1]])

# manifest `contrasts` rows -> analyses
read_contrasts <- function(mf) {
  m <- read_manifest_section(mf, "contrasts")
  if (is.null(m)) return(list())
  lapply(seq_len(nrow(m)), function(i) list(
    kind = "contrast", name = m$contrastname[i], experiment = m$experiment[i], treatment = m$treatment[i], control = m$control[i],
    species_select = m$speciesselect[i], go_map = m$universegomap[i], maps = split_list(m$mapsource[i])))
}
# manifest `comparisons` rows -> analyses. Universe and species set follow from the species tokens of the pairs.
read_comparisons <- function(mf) {
  m <- read_manifest_section(mf, "comparisons")
  if (is.null(m)) return(list())
  inp <- read_manifest_section(mf, "inputs")
  has_iso <- "isotopelabel" %in% colnames(inp) && any(!is.na(inp$isotopelabel))
  lapply(seq_len(nrow(m)), function(i) {
    num <- pairs_of(m$numerator[i]); dn <- trimws(m$denominator[i])
    den_pairs <- NULL; den_arm <- "control"
    if (dn != "same") { mt <- regmatches(dn, regexec("^(control|treatment)\\s*:\\s*(.+)$", dn))[[1]]; den_arm <- mt[2]; den_pairs <- pairs_of(mt[3]) }
    S <- unique(unlist(lapply(c(num, den_pairs), function(p) select_species(p[2]))))
    ssel <- if (setequal(S, ALL_SP)) "any_species" else if (setequal(S, c("mouse", "ambiguous"))) "mouse_all" else
      if (setequal(S, c("human", "ambiguous"))) "human_all" else if (setequal(S, "mouse")) "mouse_only" else "human_only"
    ex <- if (m$experiments[i] == "all") NULL else split_list(m$experiments[i])
    list(kind = "comparison", name = m$contrastname[i], experiment = ex, treatment = m$treatment[i], control = m$control[i],
         pairs = num, den_pairs = den_pairs, den_arm = den_arm, universe = S, species_select = ssel, go_map = m$space[i],
         maps = split_list(m$maps[i]), injection = if (has_iso) "condition" else "run")
  })
}

for (project in projects) {
  message("\n== ", project)
  mf <- file.path(PKG_ROOT, "projects", project, "manifest.tsv"); res_root <- file.path(RESULTS_DIR, project)
  d1 <- read_1d(file.path(res_root, "1D_core_contig_species_labelstate.csv"))
  c2u <- core_to_uniprot(d1)
  native <- NULL
  analyses <- c(read_contrasts(mf), read_comparisons(mf))
  out_dirs <- c(gene = file.path(res_root, "2A_rank_gene"))
  if (project == CORE_RUN$project) out_dirs <- c(out_dirs, core = file.path(res_root, "2A_rank_core"))
  unlink(file.path(res_root, "2A_rank_core"), recursive = TRUE)
  for (d in out_dirs) { unlink(d, recursive = TRUE); dir.create(d, recursive = TRUE) }
  membership <- list()

  for (a in analyses) {
    exps <- a$experiment %||% unique(d1$experiment[d1$condition == a$treatment])
    for (ex in exps) {
      engines <- unique(d1$engine[d1$experiment == ex])
      sc <- tryCatch(
        if (a$kind == "contrast") contrast_scores(d1, ex, a$treatment, a$control, engines, a$species_select)
        else comparison_scores(d1, ex, a$treatment, a$control, a$pairs, a$universe, engines, a$injection, den_pairs = a$den_pairs, den_arm = a$den_arm),
        error = function(e) { message("  skip ", ex, " / ", a$name, ": ", conditionMessage(e)); NULL })
      if (is.null(sc) || nrow(sc) == 0 || sum(sc$k_treat > 0) < 1) next
      message("  ", ex, " / ", a$name, ": ", nrow(sc), " cores")
      rank_enrichment(sc, c2u, a, ex, "gene", out_dirs[["gene"]])
      is_run <- function(r) project == r$project && a$name == r$contrast
      if (is_run(CORE_RUN)) rank_enrichment(sc, c2u, modifyList(a, list(maps = CORE_RUN$maps)), ex, "core", out_dirs[["core"]])
      if (is_run(MEMBERSHIP_RUN)) {
        if (is.null(native)) native <- core_genes_native(c2u)
        gl <- gene_classes(sc, native, a$go_map)
        dir.create(file.path(out_dirs[["gene"]], "unit_id_membership"), showWarnings = FALSE)   # detection group of every unit in the membership check
        dplyr::distinct(attr(gl, "umap"), unit_id, n_members, members) |> dplyr::inner_join(gl, by = c("unit_id" = "gene")) |>
          dplyr::transmute(experiment = ex, contrast = a$name, go_map = a$go_map, unit_id, unit_symbols = unit_symbols(members, a$go_map), members, n_members,
                           detection_group = class_gene) |>
          readr::write_csv(file.path(out_dirs[["gene"]], "unit_id_membership", paste0(ex, "__", a$name, ".csv")))
        m <- membership_ora(gl, modifyList(a, list(maps = MEMBERSHIP_RUN$maps)), ex, if (a$kind == "contrast") "contrast" else "comparison")
        if (!is.null(m)) membership[[length(membership) + 1]] <- m
      }
    }
  }
  if (length(membership)) {
    md <- file.path(out_dirs[["gene"]], "term_membership_ora"); dir.create(md)
    readr::write_csv(dplyr::bind_rows(membership), file.path(md, "term_membership_ora.csv"))
  }
}
