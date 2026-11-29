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
# 2A_wholeproteome_ORA.r -- BMDC whole-proteome over-representation analysis (LWP17 triplicate).
# Usage: Rscript scripts/2A_wholeproteome_ORA.r
# Foreground = protein-antigen units of the mouse genes of the cores detected in the BMDC arm (genes linked through shared cores form one unit); universe = every
# annotated mouse gene, with the detected genes merged into their units (GO standard, CC and MF; a unit carries the union of its genes' terms, counted once);
# one-sided hypergeometric per term, BH across terms with >= 10 foreground units.
# Input : projects/apoA20_apoJ/results/1D_core_contig_species_labelstate.csv
# Output: projects/apoA20_apoJ/results/term_wholeproteome_ora/<contrast>/<map folder>/ term_wholeproteome_ora_<map>.csv (one row per term) and
#         unit_id_wholeproteome_<map>.csv (foreground units with symbols)
source(file.path(PKG_ROOT, "scripts", "analysis_functions.r"))

work_dir <- file.path(PKG_ROOT, "projects", "apoA20_apoJ")
out_dir  <- file.path(work_dir, "results", "term_wholeproteome_ora")
name <- "BMDC_mouse_wholeproteome"; ex <- "LWP17"; go_map <- "mouse"
maps <- c("go_standard_cc", "go_standard_mf")
min_genes <- 10L

d1 <- read_1d(file.path(work_dir, "results", "1D_core_contig_species_labelstate.csv"))
c2u <- core_to_uniprot(d1)
engines <- unique(d1$engine[d1$experiment == ex])
sc <- comparison_scores(d1, ex, "BMDC", "BMDC", pairs = list(c("all", "mouse_all")), univ_species = "mouse", engines = engines,
                        inj_mode = "run", den_arm = "none")
unlink(out_dir, recursive = TRUE); dir.create(out_dir, recursive = TRUE)

fg_cores <- sc$core_value[sc$k_treat > 0]
cg <- core_genes(c2u, fg_cores, go_map, "mouse_all")
um <- ambig_unit_map(cg)      # union rule: foreground genes linked through shared cores form one unit
to_unit <- function(df) df |> dplyr::left_join(dplyr::select(um, gene, unit_id), by = "gene") |> dplyr::mutate(gene = dplyr::coalesce(unit_id, gene)) |> dplyr::select(-unit_id)
cg_u <- dplyr::distinct(to_unit(cg))
fg_units <- dplyr::distinct(um, unit_id, n_members, members) |> dplyr::mutate(unit_symbols = unit_symbols(members, go_map))
usym <- setNames(fg_units$unit_symbols, fg_units$unit_id)
all_genes <- unique(unlist(lapply(go_map, function(m) AnnotationDbi::keys(org_db(m), keytype = "ENTREZID"))))
for (mk in maps) {
  mcfg <- resolve_map(mk)
  tm <- load_term_map(mcfg, all_genes, go_map)
  tm$term2gene <- dplyr::distinct(to_unit(dplyr::select(tm$term2gene, term, gene)))   # term annotations of a unit = union over its genes; counted once
  gs <- tm$term2gene |> dplyr::count(term, name = "m") |>
    dplyr::filter(m >= ifelse(is.na(mcfg$min_gs_size), 1L, mcfg$min_gs_size), m <= mcfg$max_gs_size)
  t2g <- dplyr::semi_join(tm$term2gene, gs, by = "term")
  universe <- unique(t2g$gene); N <- length(universe)
  fg <- intersect(unique(cg_u$gene), universe); k <- length(fg)
  x_tab <- dplyr::count(t2g[t2g$gene %in% fg, ], term, name = "x")
  uv <- t2g[t2g$gene %in% fg, ] |> dplyr::group_by(term) |> dplyr::summarise(unit_ids = paste(gene, collapse = ";"), unit_symbols = paste(usym[gene], collapse = ";"))
  res <- gs |> dplyr::left_join(x_tab, by = "term") |> dplyr::left_join(uv, by = "term") |> dplyr::left_join(tm$go_desc, by = "term") |>
    dplyr::mutate(x = dplyr::coalesce(x, 0L)) |>
    dplyr::filter(x >= min_genes) |>
    dplyr::mutate(pvalue = stats::phyper(x - 1, m, N - m, k, lower.tail = FALSE),
                  p.adjust = stats::p.adjust(pvalue, "BH"),
                  signed_log2FE = log2(((x + .5) / (k + 1)) / ((m + .5) / (N + 1))),
                  experiment = ex, contrast = name, map_key = mk, ID = term, Description = dplyr::coalesce(Description, term),
                  n_fg_genes = k, n_universe_genes = N)
  base <- file.path(out_dir, name, mcfg$folder); dir.create(base, recursive = TRUE, showWarnings = FALSE)
  dplyr::filter(fg_units, unit_id %in% fg) |> readr::write_csv(file.path(base, paste0(ex, "__", name, "__unit_id_wholeproteome_", mk, ".csv")))
  dplyr::transmute(res, experiment, contrast, map_key, ID, Description, n_universe_units = n_universe_genes, n_foreground_units = n_fg_genes,
                    n_term_units_universe = m, n_term_units_foreground = x, signed_log2FE, pvalue, p.adjust, unit_ids, unit_symbols) |>
    readr::write_csv(file.path(base, paste0(ex, "__", name, "__term_wholeproteome_ora_", mk, ".csv")))
}
