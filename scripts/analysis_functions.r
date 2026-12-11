# analysis_functions.r -- functions shared by 2A_rank_enrichment.r, 2A_wholeproteome_ORA.r and 2B_meta.r.
# Defines functions only; nothing runs when it is sourced. Requires PKG_ROOT, tools_dir (scripts/settings.r).
#
# Statistics used by the analysis scripts
#   Rank test       one-sided Mann-Whitney U (normal approximation, tie-corrected, 0.5 continuity correction) of member vs non-member
#                   units over all scored units; AUC = U/(n1 n2); signed_log2FE = log2(AUC/(1-AUC)); BH per side.
#   Membership ORA  one-sided hypergeometric per term, BH per side/family.
#   Whole proteome  one-sided hypergeometric of BMDC-detected protein-antigen units vs all annotated units, BH.
#   Protein-antigen unit (all gene-level analyses): genes linked through shared core-antigens (connected components of the core-gene graph, per experiment and contrast)
#                   form one unit, annotated with the UNION of its genes' terms and counted once per term; its score is the median over all of its cores.
#                   Most units are a single gene. The core-level analyses already count a multi-gene core once, with the union of its genes' terms.

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(purrr); library(stringr); library(tibble)
  library(AnnotationDbi); library(org.Mm.eg.db); library(org.Hs.eg.db); library(GO.db)
})
`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

GO_MAX_GENE_SET <- 500L                                            # cap on observed genes per GO term; other maps use the registry value

# ---- manifest -----------------------------------------------------------------------------------------------------------------------------
read_manifest_section <- function(path, section) {
  lines <- readLines(path, warn = FALSE)
  hdr <- grep("^#\\s*===\\s*SECTION:", lines)
  nm <- sub("^#\\s*===\\s*SECTION:\\s*(.*?)\\s*===\\s*$", "\\1", lines[hdr])
  k <- which(nm == section)
  if (length(k) != 1) return(NULL)
  end <- if (k < length(hdr)) hdr[k + 1L] - 1L else length(lines)
  block <- lines[(hdr[k] + 1L):end]
  block <- block[!grepl("^\\s*\"?#|^\\s*$", block)]
  if (!length(block)) return(NULL)
  m <- readr::read_tsv(I(paste(block, collapse = "\n")), show_col_types = FALSE, progress = FALSE)
  colnames(m) <- tolower(gsub("[^A-Za-z0-9]+", "", colnames(m)))
  m
}

# species token -> core_source_species values
select_species <- function(x) switch(x,
  mouse_only = "mouse", human_only = "human", ambiguous = "ambiguous",
  mouse_all = c("mouse", "ambiguous"), human_all = c("human", "ambiguous"),
  any_species = c("mouse", "human", "ambiguous"), stop("unknown species token '", x, "'"))
ALL_SP <- c("mouse", "human", "ambiguous")

# ---- 1D table -----------------------------------------------------------------------------------------------------------------------------
read_1d <- function(path) {
  cols <- c("experiment", "engine", "run", "condition", "core_value", "intensity", "core_source_species",
            "protein_ids_human", "protein_ids_mouse", "core_label_arm", "label_state")
  readr::read_csv(path, show_col_types = FALSE, progress = FALSE, col_select = dplyr::all_of(cols),
                  col_types = readr::cols(.default = readr::col_character(), intensity = readr::col_double()))
}

# core -> UniProt accession, by species of the protein id
core_to_uniprot <- function(d1) {
  d1 |>
    dplyr::distinct(core_value, protein_ids_human, protein_ids_mouse) |>
    tidyr::pivot_longer(c(protein_ids_human, protein_ids_mouse), names_to = "id_species", values_to = "u") |>
    dplyr::mutate(id_species = ifelse(id_species == "protein_ids_human", "human", "mouse")) |>
    dplyr::filter(!is.na(u), u != "", u != "NA") |>
    tidyr::separate_rows(u, sep = ";") |>
    dplyr::transmute(core_value, uniprot = stringr::str_trim(u), id_species) |>
    dplyr::filter(uniprot != "") |>
    dplyr::distinct()
}

# ---- presence classes (engines are detectors, never replicates) -----------------------------------------------------------------------
# Per engine: runs detecting the core in each arm vs thr = floor(n_runs/3) + 1. member_class: treat_only = some engine reaches thr in the
# treatment arm and no engine detects the core in the control arm; ctrl_only symmetric; shared = detected in both; *_weak = one arm, below thr.
engine_presence <- function(det, opp, treat, ctrl, has_control = TRUE) {
  nopp <- opp |> dplyr::count(engine, condition) |> tidyr::pivot_wider(names_from = condition, values_from = n, values_fill = 0L)
  for (cc in c(treat, ctrl)) if (!cc %in% names(nopp)) nopp[[cc]] <- 0L
  nt <- stats::setNames(nopp[[treat]], nopp$engine); nc <- stats::setNames(nopp[[ctrl]], nopp$engine)
  ke <- det |> dplyr::filter(condition %in% c(treat, ctrl)) |> dplyr::distinct(core_value, run, engine, condition) |>
    dplyr::count(core_value, engine, condition) |> tidyr::pivot_wider(names_from = condition, values_from = n, values_fill = 0L)
  for (cc in c(treat, ctrl)) if (!cc %in% names(ke)) ke[[cc]] <- 0L
  ke$kt <- ke[[treat]]; ke$kc <- if (has_control) ke[[ctrl]] else 0L
  ke$nt <- nt[ke$engine]; ke$nc <- nc[ke$engine]
  ke <- ke |> dplyr::mutate(thr_t = floor(nt / 3) + 1, thr_c = floor(nc / 3) + 1, ok = nt > 0 & nc > 0,
    pref_e = ifelse(ok, kt / nt - kc / nc, NA_real_),
    lo_e = ifelse(ok, log((kt + .5) / (nt - kt + .5)) - log((kc + .5) / (nc - kc + .5)), NA_real_))
  med <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
  ke |> dplyr::group_by(core_value) |>
    dplyr::summarise(k_treat = max(kt), k_ctrl = max(kc), f_treat = med(ifelse(ok, kt / nt, NA_real_)), f_ctrl = med(ifelse(ok, kc / nc, NA_real_)),
                     pref = med(pref_e), logodds = med(lo_e), treat_pass = any(nt > 0 & kt >= thr_t), ctrl_pass = any(has_control & nc > 0 & kc >= thr_c),
                     any_t = any(kt > 0), any_c = any(kc > 0), .groups = "drop") |>
    dplyr::mutate(member_class = dplyr::case_when(treat_pass & !any_c ~ "treat_only", ctrl_pass & !any_t ~ "ctrl_only", any_t & any_c ~ "shared",
                                                  any_t ~ "treat_weak", any_c ~ "ctrl_weak", TRUE ~ "none")) |>
    dplyr::select(-any_t, -any_c)
}

# ---- core scores: plain contrasts (apoT, apoA20, apoJ; all labels) --------------------------------------------------------------------
# fc_int = per engine [mean over ALL runs of the arm of the core's median-centred log2 intensity, missing runs at the engine's 1st-percentile
# floor] treatment minus control; median over engines. Peptides are summed within core, run and engine.
contrast_scores <- function(d1, ex, treat, ctrl, engines, species_select, floor_q = 0.01) {
  d <- d1 |> dplyr::filter(experiment == ex, condition %in% c(treat, ctrl), engine %in% engines)
  opp <- d |> dplyr::distinct(run, engine, condition)
  n_t <- max(dplyr::count(opp[opp$condition == treat, ], engine)$n); n_c <- max(dplyr::count(opp[opp$condition == ctrl, ], engine)$n)
  det <- d |> dplyr::distinct(core_value, run, engine, condition)
  pres <- engine_presence(det, opp, treat, ctrl, TRUE)
  cr <- d |> dplyr::filter(!is.na(intensity), intensity > 0) |>
    dplyr::group_by(core_value, run, engine) |> dplyr::summarise(li = log2(sum(intensity)), .groups = "drop") |>
    dplyr::group_by(run, engine) |> dplyr::mutate(li = li - stats::median(li)) |> dplyr::ungroup()
  floors <- cr |> dplyr::group_by(engine) |> dplyr::summarise(floor = stats::quantile(li, floor_q, names = FALSE), .groups = "drop")
  arm <- det |> dplyr::distinct(core_value, engine) |>
    dplyr::inner_join(opp, by = "engine", relationship = "many-to-many") |>
    dplyr::left_join(cr, by = c("core_value", "run", "engine")) |>
    dplyr::left_join(floors, by = "engine") |>
    dplyr::mutate(li = dplyr::coalesce(li, floor)) |>
    dplyr::group_by(core_value, engine, condition) |> dplyr::summarise(m = mean(li), .groups = "drop") |>
    tidyr::pivot_wider(names_from = condition, values_from = m)
  arm$fc_engine <- arm[[treat]] - arm[[ctrl]]
  fc <- arm |> dplyr::group_by(core_value) |> dplyr::summarise(fc_int = stats::median(fc_engine), n_engines = dplyr::n(), .groups = "drop")
  sp <- d |> dplyr::group_by(core_value) |> dplyr::summarise(core_source_species = dplyr::first(core_source_species), .groups = "drop")
  out <- dplyr::left_join(pres, fc, by = "core_value") |> dplyr::left_join(sp, by = "core_value") |>
    dplyr::filter(core_source_species %in% select_species(species_select))
  attr(out, "n_treat_opp") <- n_t; attr(out, "n_ctrl_opp") <- n_c
  out
}

# ---- core scores: label-aware comparisons (SILAC, SILAM) and the BMDC whole-proteome foreground -----------------------------------------
# Numerator rows (label:species pairs, treatment arm) vs denominator rows (den_pairs or the same pairs; den_arm "control" | "treatment" | "none").
# score = log2(mean numerator intensity) - log2(mean denominator intensity), per engine with missing runs at the floor, median over engines.
pair_match <- function(label, species, pairs) {
  ok <- rep(FALSE, length(label))
  for (p in pairs) {
    lab_ok <- if (p[1] == "all") rep(TRUE, length(label)) else if (p[1] == "any") label %in% c("H", "M") else label == p[1]
    ok <- ok | (lab_ok & species %in% select_species(p[2]))
  }
  ok
}
comparison_scores <- function(d1, ex, treat, ctrl, pairs, univ_species, engines, inj_mode = "run", floor_q = 0.01, den_pairs = NULL, den_arm = "control") {
  d <- d1 |> dplyr::filter(experiment == ex, condition %in% c(treat, ctrl), engine %in% engines)
  # inj_mode "condition": the 14N and 15N searches of one sample are one injection
  d$inj <- if (inj_mode == "condition") paste(if (all(grepl("__", d$run))) sub("__.*", "", d$run) else d$experiment, d$condition, sep = "__") else d$run
  opp <- dplyr::distinct(d, inj, engine, condition)
  den_cond <- if (identical(den_arm, "treatment")) treat else ctrl
  n_t <- max(0L, dplyr::count(opp[opp$condition == treat, ], engine)$n); n_c <- max(0L, dplyr::count(opp[opp$condition == den_cond, ], engine)$n)
  if (n_t == 0 || n_c == 0) stop("arm missing: ", treat, "/", den_cond)
  du <- d[d$core_source_species %in% univ_species, ]
  du$q <- pair_match(du$label_state, du$core_source_species, pairs)
  qd <- if (is.null(den_pairs)) du$q else pair_match(du$label_state, du$core_source_species, den_pairs)
  cores <- unique(du$core_value)
  det <- dplyr::bind_rows(
    du[du$q & du$condition == treat, ] |> dplyr::distinct(core_value, run = inj, engine, condition),
    if (identical(den_arm, "none")) NULL else
      du[qd & du$condition == den_cond, ] |> dplyr::distinct(core_value, run = inj, engine) |> dplyr::mutate(condition = "__den__"))
  if (!"condition" %in% names(det)) det$condition <- character()
  opp_r <- dplyr::bind_rows(opp[opp$condition == treat, ], opp[opp$condition == den_cond, ] |> dplyr::mutate(condition = "__den__")) |>
    dplyr::rename(run = inj)
  pres <- tibble::tibble(core_value = cores) |>
    dplyr::left_join(engine_presence(det, opp_r, treat, "__den__", !identical(den_arm, "none")), by = "core_value") |>
    dplyr::mutate(k_treat = dplyr::coalesce(k_treat, 0L), k_ctrl = dplyr::coalesce(k_ctrl, 0L), f_treat = dplyr::coalesce(f_treat, 0), f_ctrl = dplyr::coalesce(f_ctrl, 0),
                  pref = dplyr::coalesce(pref, 0), logodds = dplyr::coalesce(logodds, 0), treat_pass = dplyr::coalesce(treat_pass, FALSE),
                  ctrl_pass = dplyr::coalesce(ctrl_pass, FALSE), member_class = dplyr::coalesce(member_class, "none"))
  cr_all <- du |> dplyr::filter(!is.na(intensity), intensity > 0) |>
    dplyr::group_by(core_value, inj, engine) |> dplyr::summarise(li = log2(sum(intensity)), .groups = "drop")
  off <- cr_all |> dplyr::group_by(inj, engine) |> dplyr::summarise(off = stats::median(li), .groups = "drop")
  floors <- cr_all |> dplyr::inner_join(off, by = c("inj", "engine")) |> dplyr::mutate(li = li - off) |>
    dplyr::group_by(engine) |> dplyr::summarise(floor = stats::quantile(li, floor_q, names = FALSE), .groups = "drop")
  mk_cq <- function(sel) du[sel & !is.na(du$intensity) & du$intensity > 0, ] |>
    dplyr::group_by(core_value, inj, engine, condition) |> dplyr::summarise(li = log2(sum(intensity)), .groups = "drop") |>
    dplyr::inner_join(off, by = c("inj", "engine")) |> dplyr::mutate(li = li - off) |> dplyr::select(-off)
  cq <- mk_cq(du$q); cq_den <- if (is.null(den_pairs)) cq else mk_cq(qd)
  ce <- dplyr::distinct(du, core_value, engine)
  side_mean <- function(obs, cond) ce |>
    dplyr::inner_join(opp[opp$condition == cond, c("inj", "engine")], by = "engine", relationship = "many-to-many") |>
    dplyr::left_join(obs[obs$condition == cond, c("core_value", "inj", "engine", "li")], by = c("core_value", "inj", "engine")) |>
    dplyr::left_join(floors, by = "engine") |> dplyr::mutate(li = dplyr::coalesce(li, floor)) |>
    dplyr::group_by(core_value, engine) |> dplyr::summarise(m = mean(li), .groups = "drop")
  nn <- side_mean(cq, treat)
  arm <- if (identical(den_arm, "none")) dplyr::left_join(nn, floors, by = "engine") |> dplyr::mutate(fc_engine = m - floor) else
    dplyr::inner_join(nn, side_mean(cq_den, den_cond), by = c("core_value", "engine"), suffix = c("_n", "_d")) |> dplyr::mutate(fc_engine = m_n - m_d)
  fc <- arm |> dplyr::group_by(core_value) |>
    dplyr::summarise(fc_int = if (all(is.na(fc_engine))) NA_real_ else stats::median(fc_engine, na.rm = TRUE), .groups = "drop")
  sp <- du |> dplyr::group_by(core_value) |> dplyr::summarise(core_source_species = dplyr::first(core_source_species), .groups = "drop")
  out <- pres |> dplyr::left_join(fc, by = "core_value") |> dplyr::left_join(sp, by = "core_value")
  attr(out, "n_treat_opp") <- n_t; attr(out, "n_ctrl_opp") <- n_c
  out
}

# ---- term maps and core -> gene mapping -----------------------------------------------------------------------------------------------
.reg <- new.env(parent = emptyenv())
resolve_map <- function(map_key) {
  if (is.null(.reg$cfg)) .reg$cfg <- readr::read_tsv(file.path(tools_dir, "term_map_configs", "term_map_config.tsv"), comment = "#", show_col_types = FALSE) |>
    dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  row <- .reg$cfg[.reg$cfg$map_key == map_key, , drop = FALSE]
  if (nrow(row) != 1) stop("map_key '", map_key, "' not found exactly once in registry")
  mx <- suppressWarnings(as.numeric(row$max_gs_size))
  if (identical(row$kind, "go")) mx <- GO_MAX_GENE_SET
  list(map_key = map_key, kind = row$kind, go_level = row$go_level, ontology = row$ontology,
       map_file = if (identical(row$kind, "file")) file.path(tools_dir, "term_map_configs", row$map_file) else NA_character_,
       folder = row$folder, min_gs_size = suppressWarnings(as.integer(row$min_gs_size)), max_gs_size = if (is.na(mx)) Inf else mx,
       organism = row$organism)
}
org_db <- function(go_map) switch(go_map, mouse = org.Mm.eg.db, human = org.Hs.eg.db, stop("gene space must be mouse or human"))
# gene symbols of units: members "a/b" (Entrez IDs) -> "A/B"; in list columns the units are separated by ";"
unit_symbols <- function(members, go_map) {
  genes <- unique(unlist(strsplit(members[!is.na(members)], "/", fixed = TRUE)))
  s <- suppressMessages(AnnotationDbi::mapIds(org_db(go_map), keys = genes, keytype = "ENTREZID", column = "SYMBOL", multiVals = "first"))
  sm <- setNames(ifelse(is.na(s), genes, s), genes)
  vapply(strsplit(members, "/", fixed = TRUE), function(g) if (anyNA(g)) NA_character_ else paste(sm[g], collapse = "/"), "")
}
slim_ids <- function() {
  if (is.null(.reg$slim)) {
    l <- readLines(file.path(tools_dir, ".goslim.obo"), warn = FALSE)
    .reg$slim <- unique(stringr::str_match(l[grepl("^id: GO:", l)], "(GO:\\d+)")[, 2])
  }
  .reg$slim
}
go_ancestors <- function(ont) {
  if (is.null(.reg[[ont]])) .reg[[ont]] <- AnnotationDbi::as.list(switch(ont, CC = GO.db::GOCCANCESTOR, MF = GO.db::GOMFANCESTOR))
  .reg[[ont]]
}
ortholog_table <- function() {
  if (is.null(.reg$ortho)) .reg$ortho <- readr::read_csv(file.path(tools_dir, "term_map_configs/maps/processed/ortholog_one_to_one_human_mouse.csv"),
                                                          show_col_types = FALSE, col_types = "cc")
  .reg$ortho
}

# core -> Entrez gene in the map's species space. Proteins of the other species enter through one-to-one orthologs
# (any_species, or the species opposite the gene space).
core_genes <- function(c2u, cores, go_map, species_select) {
  own <- go_map; other <- setdiff(c("human", "mouse"), own)
  native <- function(sp) {
    cu <- c2u |> dplyr::filter(core_value %in% cores, id_species == sp)
    if (!nrow(cu)) return(tibble::tibble(core_value = character(), gene = character()))
    db <- org_db(sp)
    u <- intersect(unique(cu$uniprot), AnnotationDbi::keys(db, keytype = "UNIPROT"))
    if (!length(u)) return(tibble::tibble(core_value = character(), gene = character()))
    tab <- suppressMessages(AnnotationDbi::select(db, keys = u, keytype = "UNIPROT", columns = "ENTREZID")) |>
      tibble::as_tibble() |> dplyr::filter(!is.na(ENTREZID)) |> dplyr::distinct(UNIPROT, ENTREZID)
    cu |> dplyr::inner_join(tab, by = c("uniprot" = "UNIPROT"), relationship = "many-to-many") |> dplyr::distinct(core_value, gene = ENTREZID)
  }
  sp_keep <- switch(species_select, mouse_only = , mouse_all = "mouse", human_only = , human_all = "human", ambiguous = , any_species = c("human", "mouse"))
  cross <- identical(species_select, "any_species") || (own == "mouse" && species_select %in% c("human_only", "human_all")) ||
    (own == "human" && species_select %in% c("mouse_only", "mouse_all"))
  if (!cross) return(if (own %in% sp_keep) native(own) else native(own)[0, ])
  nat <- native(own)
  oth <- native(other)
  orth <- ortholog_table()
  conv <- oth |> dplyr::inner_join(orth, by = c("gene" = other), relationship = "many-to-many") |> dplyr::transmute(core_value, gene = .data[[own]])
  dplyr::distinct(dplyr::bind_rows(nat, conv))
}

# term -> gene table for a map (GO maps are built from the Bioconductor annotation; HCM from the .rds)
load_term_map <- function(mcfg, genes, go_map) {
  if (identical(mcfg$kind, "file")) {
    m <- readRDS(mcfg$map_file)
    t2g <- m$TERM2GENE |> dplyr::transmute(term = as.character(term), gene = as.character(gene)) |> dplyr::filter(!is.na(gene), gene != "") |> dplyr::distinct()
    t2n <- if (!is.null(m$TERM2NAME) && all(c("term", "name") %in% names(m$TERM2NAME)))
      m$TERM2NAME |> dplyr::transmute(term = as.character(term), Description = as.character(name)) |> dplyr::distinct()
    else tibble::tibble(term = unique(t2g$term), Description = unique(t2g$term))
    return(list(term2gene = t2g, go_desc = t2n, meta = m$meta))
  }
  db <- org_db(go_map)
  e <- intersect(unique(genes), AnnotationDbi::keys(db, keytype = "ENTREZID"))
  if (!length(e)) return(NULL)
  ent2go <- suppressMessages(AnnotationDbi::select(db, keys = e, keytype = "ENTREZID", columns = c("GO", "ONTOLOGY"))) |>
    tibble::as_tibble() |> dplyr::filter(ONTOLOGY == mcfg$ontology, !is.na(GO)) |> dplyr::distinct(ENTREZID, GO)
  if (!nrow(ent2go)) return(NULL)
  t2g <- if (mcfg$go_level == "go_slim") {
    anc <- go_ancestors(mcfg$ontology); sl <- slim_ids()
    ent2go |> dplyr::mutate(slim = purrr::map(GO, ~ intersect(c(.x, anc[[.x]]), sl))) |> tidyr::unnest(cols = slim) |>
      dplyr::transmute(term = slim, gene = ENTREZID) |> dplyr::distinct()
  } else ent2go |> dplyr::transmute(term = GO, gene = ENTREZID) |> dplyr::distinct()
  desc <- suppressMessages(AnnotationDbi::select(GO.db::GO.db, keys = unique(t2g$term), keytype = "GOID", columns = "TERM")) |>
    tibble::as_tibble() |> dplyr::transmute(term = GOID, Description = TERM)
  list(term2gene = t2g, go_desc = desc, meta = NULL)
}
# the HCM map is defined for one organism only
map_fits_space <- function(mcfg, go_map) identical(mcfg$kind, "go") || grepl(go_map, tolower(mcfg$organism %||% ""), fixed = TRUE)

# ---- union rule helper: genes linked through shared cores form one unit (connected components of the core-gene graph) -------------------------
# Returns gene, unit_id (smallest member id), n_members, members.
ambig_unit_map <- function(cg) {
  gr <- igraph::graph_from_data_frame(dplyr::distinct(dplyr::transmute(cg, a = paste0("c:", core_value), b = paste0("g:", gene))), directed = FALSE)
  mem <- igraph::components(gr)$membership; gv <- grepl("^g:", names(mem))
  tibble::tibble(gene = sub("^g:", "", names(mem)[gv]), comp = mem[gv]) |> dplyr::group_by(comp) |>
    dplyr::mutate(unit_id = sort(gene)[1], n_members = dplyr::n(), members = paste(sort(gene), collapse = "/")) |> dplyr::ungroup() |> dplyr::select(gene, unit_id, n_members, members)
}

# ---- the rank test --------------------------------------------------------------------------------------------------------------------
# us: tibble(unit, score, evid, evid_c); memb: distinct tibble(unit, term). Returns two rows (treatment / control side) per term, BH per side.
rank_test <- function(us, memb, min_members = 1L) {
  N <- nrow(us)
  r <- rank(us$score, ties.method = "average")
  tt <- rle(sort(us$score))$lengths; tie_T <- sum(tt^3 - tt)
  idx <- match(memb$unit, us$unit); memb <- memb[!is.na(idx), , drop = FALSE]; idx <- idx[!is.na(idx)]
  memb$rank <- r[idx]; memb$score <- us$score[idx]
  tot <- sum(us$score)
  res <- memb |> dplyr::group_by(term) |>
    dplyr::summarise(n1 = dplyr::n(), R1 = sum(rank), sum_in = sum(score), median_in = stats::median(score), .groups = "drop") |>
    dplyr::filter(n1 >= 1, n1 < N)
  if (!nrow(res)) return(res)
  res <- res |> dplyr::mutate(
    n2 = N - n1, U = R1 - n1 * (n1 + 1) / 2, auc = U / (n1 * n2),
    sigma = sqrt(n1 * n2 / 12 * ((N + 1) - tie_T / (N * (N - 1)))),
    p_greater = ifelse(sigma > 0, stats::pnorm((U - n1 * n2 / 2 - 0.5) / sigma, lower.tail = FALSE), 1),
    p_less    = ifelse(sigma > 0, stats::pnorm((U - n1 * n2 / 2 + 0.5) / sigma), 1),
    mean_in = sum_in / n1, mean_out = (tot - sum_in) / n2, n_units = N,
    auc_c = pmin(pmax(auc, 0.5 / (n1 * n2)), 1 - 0.5 / (n1 * n2)), signed_log2FE = log2(auc_c / (1 - auc_c))) |>
    dplyr::select(-R1, -sum_in, -sigma, -auc_c, -U)
  res$bh_family <- res$n1 >= min_members
  dplyr::bind_rows(dplyr::mutate(res, side = "treatment", pvalue = p_greater), dplyr::mutate(res, side = "control", pvalue = p_less)) |>
    dplyr::group_by(side) |>
    dplyr::mutate(p.adjust = { q <- rep(1, dplyr::n()); q[bh_family] <- stats::p.adjust(pvalue[bh_family], "BH"); q }) |>
    dplyr::ungroup() |>
    dplyr::mutate(neglog10q = -log10(pmax(p.adjust, 1e-300)), direction = ifelse(auc >= 0.5, "treatment", "control"))
}

# Rank enrichment of one score table against every map of an analysis; writes one CSV per map.
# unit = "gene": gene score = median over the gene's cores; "core": cores are ranked directly. Only units annotated in the map are tested.
rank_enrichment <- function(sc, c2u, a, ex, unit, out_dir) {
  for (mk in a$maps) {
    mcfg <- resolve_map(mk)
    if (!map_fits_space(mcfg, a$go_map)) next
    tm <- if (identical(mcfg$kind, "file")) load_term_map(mcfg, character(), a$go_map) else NULL
    cg <- core_genes(c2u, sc$core_value, a$go_map, a$species_select)
    if (!nrow(cg)) next
    if (is.null(tm)) tm <- load_term_map(mcfg, unique(cg$gene), a$go_map)
    if (is.null(tm)) next
    cg <- cg[cg$gene %in% as.character(tm$meta$evaluable_genes %||% unique(tm$term2gene$gene)), , drop = FALSE]
    t2g <- tm$term2gene[tm$term2gene$gene %in% unique(cg$gene), , drop = FALSE]
    # UNION RULE (gene unit): genes linked through shared cores form one protein-antigen unit (connected components of the core-gene graph).
    # The unit is annotated with the UNION of its genes' terms and is counted once per term; its score is the median over all cores of the unit.
    if (unit == "gene") {
      gr <- igraph::graph_from_data_frame(dplyr::distinct(dplyr::transmute(cg, a = paste0("c:", core_value), b = paste0("g:", gene))), directed = FALSE)
      mem <- igraph::components(gr)$membership; gv <- grepl("^g:", names(mem))
      um <- tibble::tibble(gene = sub("^g:", "", names(mem)[gv]), comp = mem[gv]) |> dplyr::group_by(comp) |> dplyr::mutate(unit_id = sort(gene)[1], n_members = dplyr::n(), members = paste(sort(gene), collapse = "/")) |> dplyr::ungroup()
      cg <- cg |> dplyr::left_join(dplyr::select(um, gene, unit_id), by = "gene") |> dplyr::transmute(core_value, gene = unit_id) |> dplyr::distinct()
      t2g <- t2g |> dplyr::left_join(dplyr::select(um, gene, unit_id), by = "gene") |> dplyr::transmute(term, gene = dplyr::coalesce(unit_id, gene)) |> dplyr::distinct()
    }
    gs <- t2g |> dplyr::count(term, name = "n_genes") |>
      dplyr::filter(n_genes >= ifelse(is.na(mcfg$min_gs_size), 1L, mcfg$min_gs_size), n_genes <= mcfg$max_gs_size)
    t2g <- dplyr::semi_join(t2g, gs, by = "term")
    cg_t <- cg |> dplyr::inner_join(t2g, by = "gene", relationship = "many-to-many")
    if (unit == "core") {
      memb_base <- dplyr::distinct(cg_t, unit = core_value, term)
      u <- sc[sc$core_value %in% cg$core_value, ]
      us <- tibble::tibble(unit = u$core_value, score = u$fc_int, evid = u$k_treat > 0, evid_c = u$k_ctrl > 0)
    } else {
      memb_base <- dplyr::distinct(t2g, unit = gene, term)
      us <- cg |> dplyr::inner_join(sc, by = "core_value") |> dplyr::group_by(unit = gene) |>
        dplyr::summarise(score = suppressWarnings(stats::median(fc_int, na.rm = TRUE)), evid = any(k_treat > 0, na.rm = TRUE), evid_c = any(k_ctrl > 0, na.rm = TRUE), .groups = "drop")
    }
    us <- us[is.finite(us$score), ]
    # unit table (one row per ranked unit): members, symbols, cores and the score that enters the rank test
    ut <- if (unit == "gene") dplyr::distinct(um, unit = unit_id, n_members, members) |>
            dplyr::left_join(cg |> dplyr::group_by(unit = gene) |> dplyr::summarise(cores = paste(sort(unique(core_value)), collapse = "/"), n_cores = dplyr::n_distinct(core_value)), by = "unit")
          else cg |> dplyr::group_by(unit = core_value) |> dplyr::summarise(n_members = dplyr::n_distinct(gene), members = paste(sort(unique(gene)), collapse = "/"), .groups = "drop") |>
            dplyr::mutate(cores = unit, n_cores = 1L)
    ut <- dplyr::inner_join(us, ut, by = "unit") |> dplyr::mutate(unit_symbols = unit_symbols(members, a$go_map))
    dir.create(file.path(out_dir, "unit_id_rank"), showWarnings = FALSE)
    ut |> dplyr::transmute(experiment = ex, contrast = a$name, map_key = mk, go_map = a$go_map, unit_id = unit, unit_symbols, members, n_members, cores, n_cores,
                           score, detected_treatment = evid, detected_control = evid_c) |> dplyr::arrange(dplyr::desc(score)) |>
      readr::write_csv(file.path(out_dir, "unit_id_rank", paste0(ex, "__", a$name, "__", mk, ".csv")))
    usym <- setNames(ut$unit_symbols, ut$unit)
    memb <- dplyr::semi_join(memb_base, us, by = "unit")
    long <- rank_test(us, memb, 1L)
    if (!nrow(long)) next
    ids <- function(u, flag) list(paste(u[flag %in% TRUE], collapse = ";"), paste(usym[u[flag %in% TRUE]], collapse = ";"))
    ev <- memb |> dplyr::inner_join(us[, c("unit", "evid", "evid_c")], by = "unit") |> dplyr::group_by(term) |>
      dplyr::summarise(member_unit_ids = paste(unit, collapse = ";"), member_symbols = paste(usym[unit], collapse = ";"),
                       n_evidence = sum(evid, na.rm = TRUE), evidence_unit_ids = ids(unit, evid)[[1]], evidence_symbols = ids(unit, evid)[[2]],
                       n_evidence_ctrl = sum(evid_c, na.rm = TRUE), evidence_unit_ids_ctrl = ids(unit, evid_c)[[1]], evidence_symbols_ctrl = ids(unit, evid_c)[[2]], .groups = "drop")
    long <- long |> dplyr::left_join(tm$go_desc, by = "term") |>
      dplyr::mutate(ID = term, Description = dplyr::coalesce(Description, term), n_member_units = n1, experiment = ex, contrast = a$name, map_key = mk) |>
      dplyr::left_join(ev, by = "term") |>
      dplyr::select(experiment, contrast, map_key, side, direction, ID, Description, n_units, n_member_units, auc, signed_log2FE, pvalue, p.adjust,
                    member_unit_ids, member_symbols, n_evidence, evidence_unit_ids, evidence_symbols, n_evidence_ctrl, evidence_unit_ids_ctrl, evidence_symbols_ctrl)
    base <- file.path(out_dir, "term_rank_enrichment", a$name, mcfg$folder); dir.create(base, recursive = TRUE, showWarnings = FALSE)
    readr::write_csv(long, file.path(base, paste0(ex, "__", a$name, "__term_rank_enrichment_", mk, ".csv")))
  }
}

# ---- membership ORA (gene level) ------------------------------------------------------------------------------------------------------
# Native Entrez genes per core from the Bioconductor annotation, falling back to the cached UniProt gene symbol; the other species enters the
# gene space through one-to-one orthologs.
core_genes_native <- function(c2u) {
  sym <- readr::read_tsv(file.path(tools_dir, "uniprot_gene_symbol_cache.tsv"), show_col_types = FALSE, progress = FALSE) |> dplyr::filter(!is.na(symbol))
  one <- function(sp, db) {
    x <- c2u |> dplyr::filter(id_species == sp) |> dplyr::mutate(acc = stringr::str_remove(uniprot, "-\\d+$"))
    a <- suppressMessages(AnnotationDbi::select(db, keys = intersect(unique(x$acc), AnnotationDbi::keys(db, "UNIPROT")), keytype = "UNIPROT", columns = "ENTREZID")) |>
      tibble::as_tibble() |> dplyr::filter(!is.na(ENTREZID)) |> dplyr::transmute(acc = UNIPROT, entrez = ENTREZID)
    miss <- x |> dplyr::filter(!acc %in% a$acc) |> dplyr::distinct(acc) |> dplyr::inner_join(sym, by = c("acc" = "accession"))
    b <- suppressMessages(AnnotationDbi::select(db, keys = intersect(unique(miss$symbol), AnnotationDbi::keys(db, "SYMBOL")), keytype = "SYMBOL", columns = "ENTREZID")) |>
      tibble::as_tibble() |> dplyr::filter(!is.na(ENTREZID)) |> dplyr::inner_join(miss, by = c("SYMBOL" = "symbol"), relationship = "many-to-many") |>
      dplyr::transmute(acc, entrez = ENTREZID)
    x |> dplyr::inner_join(dplyr::bind_rows(a, b), by = "acc", relationship = "many-to-many") |> dplyr::distinct(core_value, entrez) |> dplyr::mutate(native = sp)
  }
  dplyr::bind_rows(one("human", org.Hs.eg.db), one("mouse", org.Mm.eg.db))
}
core_genes_in_space <- function(native, space) {
  o <- ortholog_table()
  other <- setdiff(c("human", "mouse"), space)
  dplyr::bind_rows(
    native |> dplyr::filter(native == space) |> dplyr::transmute(core_value, gene = entrez, route = "native"),
    native |> dplyr::filter(native == other) |> dplyr::inner_join(o, by = c("entrez" = other)) |> dplyr::transmute(core_value, gene = .data[[space]], route = "ortholog")) |>
    dplyr::arrange(route != "native") |> dplyr::distinct(core_value, gene, .keep_all = TRUE)
}
# gene classes: treat_only = some core passes the engine/run threshold in the treatment arm and no core of the gene is detected in the control arm
gene_classes <- function(sc, native, space) {
  cg <- core_genes_in_space(native, space) |> dplyr::inner_join(sc, by = "core_value")
  um <- ambig_unit_map(dplyr::distinct(cg, core_value, gene)); cg <- cg |> dplyr::left_join(dplyr::select(um, gene, unit_id), by = "gene") |> dplyr::mutate(gene = unit_id)
  out <- cg |> dplyr::group_by(gene) |>
    dplyr::summarise(any_t = any(k_treat > 0), any_c = any(k_ctrl > 0), treat_pass = any(treat_pass), ctrl_pass = any(ctrl_pass), .groups = "drop") |>
    dplyr::mutate(class_gene = dplyr::case_when(treat_pass & !any_c ~ "treat_only", ctrl_pass & !any_t ~ "ctrl_only", any_t & any_c ~ "shared",
                                                any_t ~ "treat_weak", any_c ~ "ctrl_weak", TRUE ~ "none"))
  attr(out, "umap") <- um
  out
}
# design "contrast" (apoT, apoA20, apoJ): treatment-only genes vs BMDC-detected genes (ctrl_only, shared, ctrl_weak), both directions.
# design "comparison" (SILAC, SILAM): numerator-only genes vs the universe of genes detected in either arm, treatment side.
membership_ora <- function(gl, an, ex, design) {
  cn <- an$name; space <- an$go_map
  out <- list()
  if (design == "contrast") {
    A <- gl$gene[gl$class_gene %in% "treat_only"]; B <- gl$gene[gl$class_gene %in% c("ctrl_only", "shared", "ctrl_weak")]
    if (length(A) < 5 || length(B) < 5) return(NULL)
  } else {
    fg <- gl$gene[gl$class_gene %in% "treat_only"]; uni <- gl$gene[gl$any_t | gl$any_c]
    if (length(fg) < 5) return(NULL)
  }
  for (mk in an$maps) {
    mcfg <- resolve_map(mk)
    if (!map_fits_space(mcfg, space)) next
    tm <- if (identical(mcfg$kind, "file")) load_term_map(mcfg, character(), space) else load_term_map(mcfg, unique(gl$gene), space)
    if (is.null(tm)) next
    um <- attr(gl, "umap")
    umd <- dplyr::distinct(um, unit_id, members); usym <- setNames(unit_symbols(umd$members, space), umd$unit_id)
    if (!is.null(um)) tm$term2gene <- tm$term2gene |> dplyr::left_join(dplyr::select(um, gene, unit_id), by = "gene") |> dplyr::transmute(term, gene = dplyr::coalesce(unit_id, gene)) |> dplyr::distinct()   # union of the unit's gene terms, counted once
    ev <- as.character(tm$meta$evaluable_genes %||% unique(tm$term2gene$gene))
    if (!is.null(um)) ev <- unique(dplyr::coalesce(um$unit_id[match(ev, um$gene)], ev))
    gs <- tm$term2gene |> dplyr::count(term, name = "n_term_genes") |>
      dplyr::filter(n_term_genes >= ifelse(is.na(mcfg$min_gs_size), 1L, mcfg$min_gs_size), n_term_genes <= mcfg$max_gs_size)
    if (design == "contrast") {
      AA <- intersect(A, ev); BB <- intersect(B, ev); nA <- length(AA); nB <- length(BB)
      if (nA < 5 || nB < 5) next
      t2g <- tm$term2gene[tm$term2gene$gene %in% c(AA, BB), ]
      cnt <- t2g |> dplyr::group_by(term) |> dplyr::summarise(a = sum(gene %in% AA), b = sum(gene %in% BB), .groups = "drop") |>
        dplyr::inner_join(gs, by = "term") |> dplyr::mutate(m = a + b, n = nA + nB - m)
      if (!nrow(cnt)) next
      gv <- function(G) t2g[t2g$gene %in% G, ] |> dplyr::group_by(term) |> dplyr::summarise(unit_ids = paste(gene, collapse = ";"), unit_symbols = paste(usym[gene], collapse = ";"), .groups = "drop")
      gvl <- dplyr::bind_rows(dplyr::mutate(gv(AA), side = "treatment"), dplyr::mutate(gv(BB), side = "control"))
      long <- dplyr::bind_rows(
        dplyr::mutate(cnt, side = "treatment", p = stats::phyper(a - 1, m, n, nA, lower.tail = FALSE)),
        dplyr::mutate(cnt, side = "control", p = stats::phyper(b - 1, m, n, nB, lower.tail = FALSE))) |>
        dplyr::mutate(odds_ratio = ((a + .5) / (nA - a + .5)) / ((b + .5) / (nB - b + .5)), fam = m >= 1L) |>
        dplyr::group_by(side) |> dplyr::mutate(p.adjust = { q <- rep(1, dplyr::n()); q[fam] <- stats::p.adjust(p[fam], "BH"); q }) |> dplyr::ungroup() |>
        dplyr::left_join(tm$go_desc, by = "term") |> dplyr::left_join(gvl, by = c("term", "side")) |>
        dplyr::transmute(experiment = ex, contrast = cn, map_key = mk, side, ID = term,
                         Description = dplyr::coalesce(Description, term), n_A_treat_only = nA, n_B_bmdc = nB, a_in_term = a, b_in_term = b,
                         odds_ratio, pvalue = p, p.adjust, unit_ids, unit_symbols)
    } else {
      ut <- gl |> dplyr::filter(gene %in% ev) |> dplyr::distinct(gene) |>
        dplyr::inner_join(dplyr::semi_join(tm$term2gene, gs, by = "term"), by = "gene", relationship = "many-to-many") |> dplyr::transmute(unit = gene, term)
      U <- intersect(uni, ut$unit); Aa <- intersect(fg, U); N <- length(U); K <- length(Aa)
      if (K < 5 || N <= K) next
      ut <- ut[ut$unit %in% U, ]
      cnt <- ut |> dplyr::group_by(term) |> dplyr::summarise(a = sum(unit %in% Aa), m = dplyr::n(), .groups = "drop")
      gv <- ut[ut$unit %in% Aa, ] |> dplyr::group_by(term) |> dplyr::summarise(unit_ids = paste(unit, collapse = ";"), unit_symbols = paste(usym[unit], collapse = ";"), .groups = "drop")
      long <- cnt |> dplyr::mutate(fam = m >= 1L, p = stats::phyper(a - 1, m, N - m, K, lower.tail = FALSE),
                                   odds_ratio = ((a + .5) / (K - a + .5)) / ((m - a + .5) / (N - K - m + a + .5))) |>
        dplyr::mutate(p.adjust = { q <- rep(1, dplyr::n()); q[fam] <- stats::p.adjust(p[fam], "BH"); q }) |>
        dplyr::left_join(tm$go_desc, by = "term") |> dplyr::left_join(gv, by = "term") |>
        dplyr::transmute(experiment = ex, contrast = cn, map_key = mk, side = "treatment",
                         ID = term, Description = dplyr::coalesce(Description, term), n_A_treat_only = K, n_B_bmdc = N - K, a_in_term = a, b_in_term = m - a,
                         odds_ratio, pvalue = p, p.adjust, unit_ids, unit_symbols, n_universe = N, m_in_universe = m, design = "union")
    }
    out[[length(out) + 1]] <- long
  }
  if (length(out)) dplyr::bind_rows(out) else NULL
}
