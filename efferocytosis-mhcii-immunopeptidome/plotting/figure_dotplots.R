# figure_dotplots.R -- dot plots (Figures 1 and 2) and volcano plots (Supplementary Figure 1, apoA20) from the results in this package.
# Usage: Rscript plotting/figure_dotplots.R        (reads <RESULTS_DIR>/<project>/..., writes one folder per panel set to <RESULTS_DIR>/figures/)
# Only treatment-enriched terms with treatment-side adjusted q <= Q_MAX are drawn. x = log2[AUC/(1-AUC)] (meta analyses: of the median AUC),
# dot area = protein-antigen units of the term with evidence in the treatment arm; the number (treatment / control) = units of the term with evidence in the treatment / control arm (meta panels: union over experiments), fill = -log10 adjusted q
# (white = 0, capped at 10). Meta-analysis panels use the Stouffer q, single-experiment panels the Benjamini-Hochberg q.
# Volcano plots (suppfig1_apoA20_volcanoes): every tested term once, on the side where it is enriched (x > 0 treatment, x < 0 control);
# y = -log10 adjusted q; dashed line = q 0.01; dot area = antigens (genes or cores) of the term in the treatment arm (rank tests: with evidence in the treatment arm;
# over-representation: treatment-only protein-antigens in the term), as in the dot plots.
# All text is Arial and backgrounds are transparent.
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(readr); library(stringr); library(ggtext) })
Q_MAX <- 0.01
FAM <- "Arial"
# area scale for antigen counts, with the same legend in every plot ('N protein-antigens'; 'N core-antigens' for the core-level panel)
size_scale <- function(max_n, name = "N protein-antigens", force4 = FALSE, bottom = FALSE) {
  mx <- max(max_n, 20); br <- pretty(c(0, mx), 4); br <- br[br > 0 & br <= mx]
  if (force4 && length(br) != 4) {   # volcano plots: always four legend sizes at round values (the size limit is raised to the largest legend value)
    raw <- mx / 4; e10 <- 10^floor(log10(raw)); cand <- c(1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10) * e10
    step <- cand[cand >= raw][1]; br <- step * (1:4); mx <- step * 4
  }
  scale_size_area(max_size = 6.5, limits = c(0, mx), breaks = br, name = name, guide = if (bottom) guide_legend(nrow = 1, title.position = "top", order = 2) else "legend")
}
# save a plot with a fixed panel size: panel height ph (in) and panel width ph * ratio (the bordered plot area is 2:3 wide:high); labels and legends add to the page size
save_panel <- function(p, nm, ph, ratio = 2 / 3) {
  g <- ggplot2::ggplotGrob(p); pn <- g$layout[grepl("^panel", g$layout$name), , drop = FALSE]
  g$widths[unique(pn$l)] <- grid::unit(ph * ratio, "in"); g$heights[unique(pn$t)] <- grid::unit(ph, "in")
  W <- grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE); H <- grid::convertHeight(sum(g$heights), "in", valueOnly = TRUE)
  ggsave(paste0(nm, ".pdf"), g, width = W, height = H, device = cairo_pdf, bg = "transparent"); ggsave(paste0(nm, ".png"), g, width = W, height = H, dpi = 300, bg = "transparent")
}
EXCLUDE_TERMS <- "organelle"   # broad term left out of the manuscript dot plots (RANK_PLOT_EXCLUDE_TERMS in the analysis settings); tests and q values are unchanged
script_dir <- tryCatch(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), error = function(e) getwd())
PKG_DIR <- dirname(script_dir)
PK <- Sys.getenv("FIG_PK", if (exists("RESULTS_DIR")) RESULTS_DIR else file.path(PKG_DIR, "results"))   # results tree: <PK>/<project>/... (FIG_PK=results_deposited plots the archived results); FIG_OUT: output folder (default: <PK>/figures)
here <- if (nzchar(Sys.getenv("FIG_OUT"))) Sys.getenv("FIG_OUT") else file.path(PK, "figures")
dir.create(here, showWarnings = FALSE, recursive = TRUE)
maps <- list(CC = list(map = "go_slim_cc", folder = "GO_CC", title = "GO (slim)\nCellular Component"),
             MF = list(map = "go_slim_mf", folder = "GO_MF", title = "GO (slim)\nMolecular Function"))
# set: output folder; kind meta (2B rank_meta) or single (2A rank_ora, per-experiment); panel letters in the manuscript figure
sets <- list(
  list(dir = "figure2_SILAM_panels", fig = "Fig2", project = "SILAM", kind = "meta", contrast = "exogenous_vs_endogenous", letters = c(CC = "h", MF = "i")),
  list(dir = "figure2_SILAC_panels", fig = "Fig2", project = "SILAC", kind = "meta", contrast = "exogenous_vs_BMDC", letters = c(CC = "d", MF = "e")),
  list(dir = "figure1_apoA20_panels", fig = "Fig1", project = "apoA20_apoJ", kind = "single", contrast = "apoA20_vs_BMDC_all_mouse_all", experiment = "LWP17", letters = c(CC = "k", MF = "l")),
  list(dir = "figure1_apoT_panels", fig = "Fig1", project = "apoT", kind = "meta", contrast = "apoT_vs_BMDC_all_mouse_all", letters = c(CC = "n", MF = "o")))
args <- commandArgs(TRUE)
if (length(args)) sets <- Filter(function(s) s$dir %in% args, sets)

read_terms <- function(s, m) {
  res <- if (s$kind == "meta") {
    f <- file.path(PK, s$project, "2B_meta_gene/term_rank_meta", s$contrast, m$folder, paste0(s$contrast, "__term_rank_meta_", m$map, ".csv"))
    read_csv(f, show_col_types = FALSE, col_types = cols(.default = col_guess(), ID = "c", Description = "c")) |> mutate(effect = signed_log2FE, q = stouffer_q, n_ag = n_evidence, n_ctrl = n_evidence_ctrl)
  } else {
    f <- file.path(PK, s$project, "2A_rank_gene/term_rank_enrichment", s$contrast, m$folder, paste0(s$experiment, "__", s$contrast, "__term_rank_enrichment_", m$map, ".csv"))
    read_csv(f, show_col_types = FALSE, col_types = cols(.default = col_guess(), ID = "c", Description = "c")) |> mutate(effect = signed_log2FE, q = p.adjust, n_ag = n_evidence, n_ctrl = n_evidence_ctrl)
  }
  # unique to the treatment arm (evidence in the treatment arm, none in the control arm); only present in results from the no-cap test run
  res$n_uq <- if ("n_unique_union" %in% names(res)) res$n_unique_union else if ("n_unique" %in% names(res)) res$n_unique else NA_integer_
  res |> filter(side == "treatment", direction == "treatment", q <= Q_MAX, !Description %in% EXCLUDE_TERMS) |> arrange(desc(effect))
}
for (s in sets) {
  od <- file.path(here, s$dir); dir.create(od, showWarnings = FALSE); unlink(list.files(od, full.names = TRUE))
  tabs <- lapply(maps, function(m) read_terms(s, m))
  write_csv(bind_rows(lapply(names(tabs), function(k) mutate(tabs[[k]], panel = s$letters[[k]], .before = 1) |>
              transmute(panel, ID, Description, n_antigens = n_ag, n_antigens_control = n_ctrl, n_unique_to_treatment = n_uq, log2_AUC_odds = effect, q, neglog10q = -log10(pmax(q, 1e-300))))), file.path(od, paste0(s$dir, "_data.csv")))
  size_max <- max(sapply(tabs, function(t) if (nrow(t)) max(t$n_ag) else 0), 20)
  for (k in names(tabs)) {
    if (!nrow(tabs[[k]])) next
    has_uq <- all(!is.na(tabs[[k]]$n_uq))
    d <- tabs[[k]] |> mutate(lab = if (has_uq) paste0(str_wrap(Description, 20), "\n(", n_ag, "; ", n_uq, ")") else str_wrap(Description, 20), lab = factor(lab, levels = rev(lab)), num = paste0("(", n_ag, " / ", n_ctrl, ")"), fill_val = pmin(-log10(pmax(q, 1e-300)), 10))
    xmax <- max(d$effect) * 1.12; step <- if (xmax > 1.5) 1 else 0.5
    p <- ggplot(d, aes(effect, lab)) +
      geom_point(aes(size = n_ag, fill = fill_val), shape = 21, colour = "black", stroke = 0.4) +
      { if (!has_uq) geom_text(aes(x = Inf, label = num), hjust = -0.12, size = 3.1, colour = "grey25", family = FAM) } +
      { if (!has_uq) annotate("text", x = Inf, y = Inf, label = "treatment /\ncontrol", hjust = -0.1, vjust = -0.35, size = 2.6, colour = "grey25", family = FAM, lineheight = 0.9) } +
      coord_cartesian(clip = "off") +
      size_scale(size_max, name = "N protein-antigens<br>(treatment)") +
      scale_fill_gradient(low = "white", high = "#A50F15", limits = c(0, 10), breaks = c(2.5, 5, 7.5, 10), name = "−log<sub>10</sub> q",
                          guide = guide_colourbar(barheight = unit(1.15, "in"), barwidth = unit(0.13, "in"))) +
      scale_x_continuous(limits = c(0, xmax), breaks = seq(0, floor(xmax / step) * step, step), labels = function(x) sprintf("%.2f", x), expand = expansion(mult = c(0.02, 0.03))) +
      labs(x = "log<sub>2</sub> [AUC/(1-AUC)]", y = NULL, title = maps[[k]]$title, caption = if (all(!is.na(d$n_uq))) "(N protein-antigens; N unique to treatment arm)") +
      theme_minimal(base_size = 9, base_family = FAM) +
      theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7), panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
            panel.grid.major.y = element_line(colour = "grey88", linewidth = 0.3), axis.text = element_text(colour = "black"), axis.ticks = element_line(colour = "black", linewidth = 0.3),
            plot.title = element_text(hjust = 0, size = 9, lineheight = 0.95), plot.title.position = "plot", plot.caption = element_text(size = 7, colour = "grey30", hjust = 0), axis.title.x = element_markdown(), plot.background = element_rect(fill = "transparent", colour = NA), panel.background = element_rect(fill = "transparent", colour = NA), legend.box.spacing = unit(1.0, "in"), legend.title = element_markdown(size = 7.5), legend.text = element_text(size = 7))
    ph <- max(2.4, (if (has_uq) 0.45 else 0.33) * nrow(d) + 0.35); nm <- file.path(od, paste0(s$fig, s$letters[[k]], "_", s$project, "_", s$contrast, "_", maps[[k]]$map))
    save_panel(p, nm, ph)
  }
  message(s$dir, ": ", paste(sapply(names(tabs), function(k) paste0(s$letters[[k]], "=", nrow(tabs[[k]]), " terms")), collapse = ", "))
}


# ---- Supplementary Figure 1: volcano plots, apoA20 vs BMDC (LWP17) --------------------------------------------------------------------
if (!length(args) || "suppfig1_apoA20_volcanoes" %in% args) {
  suppressPackageStartupMessages(library(ggrepel))
  R <- file.path(PK, "apoA20_apoJ"); CN <- "apoA20_vs_BMDC_all_mouse_all"; EX <- "LWP17"
  od <- file.path(here, "suppfig1_apoA20_volcanoes"); dir.create(od, showWarnings = FALSE); unlink(list.files(od, full.names = TRUE))
  cc <- cols(.default = col_guess(), ID = "c", Description = "c")
  # antigens of a term in the arm where it is enriched: treatment side = members with evidence in the treatment arm (n_evidence),
  # control side = members detected in the control arm (n_evidence_ctrl: units, or cores for the core-level panel, with k_ctrl > 0)
  source_functions <- function() {
    PKG_ROOT <<- PKG_DIR; tools_dir <<- file.path(PKG_ROOT, "reference")
    source(file.path(PKG_ROOT, "scripts", "analysis_functions.r"))
  }
  source_functions()
  rank_terms <- function(unit, folder, map) {
    read_csv(file.path(R, paste0("2A_rank_", unit), "term_rank_enrichment", CN, folder, paste0(EX, "__", CN, "__term_rank_enrichment_", map, ".csv")), show_col_types = FALSE, col_types = cc) |>
      filter(side == direction) |>
      mutate(n_arm = ifelse(side == "treatment", coalesce(n_evidence, 0L), coalesce(n_evidence_ctrl, 0L))) |>
      transmute(term = Description, x = signed_log2FE, q = p.adjust, n = n_arm)
  }
  ora_terms <- function(map) {
    read_csv(file.path(R, "2A_rank_gene/term_membership_ora/term_membership_ora.csv"), show_col_types = FALSE, col_types = cc) |>
      filter(contrast == CN, map_key == map) |> mutate(x = log2(odds_ratio), direction = ifelse(x >= 0, "treatment", "control")) |> filter(side == direction) |>
      transmute(term = Description, x, q = p.adjust, n = ifelse(side == "treatment", a_in_term, b_in_term))   # treatment-only genes vs genes detected in the control arm
  }
  analyses <- list(
    list(id = "d_gene_rank_GOslimCC", d = rank_terms("gene", "GO_CC", "go_slim_cc"), title = "GO (slim) Cellular Component", sub = "protein-antigen level, rank-based", xlab = "log<sub>2</sub> [AUC/(1-AUC)]"),
    list(id = "d_gene_rank_GOslimMF", d = rank_terms("gene", "GO_MF", "go_slim_mf"), title = "GO (slim) Molecular Function", sub = "protein-antigen level, rank-based", xlab = "log<sub>2</sub> [AUC/(1-AUC)]"),
    list(id = "e_core_rank_GOslimCC", size_name = "N core-antigens", d = rank_terms("core", "GO_CC", "go_slim_cc"), title = "GO (slim) Cellular Component", sub = "core-antigen level, rank-based", xlab = "log<sub>2</sub> [AUC/(1-AUC)]"),
    list(id = "e_core_rank_GOslimMF", size_name = "N core-antigens", d = rank_terms("core", "GO_MF", "go_slim_mf"), title = "GO (slim) Molecular Function", sub = "core-antigen level, rank-based", xlab = "log<sub>2</sub> [AUC/(1-AUC)]"),
    list(id = "f_ORA_GOslimCC", d = ora_terms("go_slim_cc"), title = "GO (slim) Cellular Component", sub = "over-representation, treatment-only vs control protein-antigens", xlab = "log<sub>2</sub> odds ratio"),
    list(id = "f_ORA_GOslimMF", d = ora_terms("go_slim_mf"), title = "GO (slim) Molecular Function", sub = "over-representation, treatment-only vs control protein-antigens", xlab = "log<sub>2</sub> odds ratio"),
    list(id = "g_gene_rank_HumanCellMap", d = rank_terms("gene", "HCM_localization", "hcm_localization_mouse") |> mutate(term = sub(" \\(HCM localization roll-up;.*\\)$", "", term)),
         title = "Human Cell Map localization", sub = "protein-antigen level, rank-based", xlab = "log<sub>2</sub> [AUC/(1-AUC)]"))
  MAX_LAB <- 30
  for (a in analyses) {
    if (is.null(a$size_name)) a$size_name <- "N protein-antigens"
    d <- a$d |> mutate(neglog10q = -log10(pmax(q, 1e-300)), cls = case_when(q <= Q_MAX & x > 0 ~ "treatment", q <= Q_MAX & x < 0 ~ "control", x > 0 ~ "treatment_ns", TRUE ~ "control_ns"))
    write_csv(dplyr::select(d, term, x, q, neglog10q, n_antigens = n, side_class = cls), file.path(od, paste0("SuppFig1", a$id, "_data.csv")))
    lab <- d |> filter(cls %in% c("treatment", "control")) |> arrange(desc(cls == "control"), desc(neglog10q)) |> head(MAX_LAB)   # all control-side terms first, then the strongest treatment-side terms
    p <- ggplot(d, aes(x, neglog10q)) +
      geom_hline(yintercept = -log10(Q_MAX), linetype = "dashed", colour = "grey40", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
      geom_point(aes(size = pmax(n, 1), fill = cls), shape = 21, colour = "black", stroke = 0.3, alpha = 0.9) +   # terms without treatment-arm antigens are drawn at the minimum size
      geom_text_repel(data = lab, aes(label = str_wrap(term, 24)), size = 2.5, family = FAM, lineheight = 0.9, min.segment.length = 0, segment.size = 0.25, segment.colour = "grey50",
                      box.padding = 0.25, max.overlaps = Inf, seed = 5) +
      scale_fill_manual(values = c(treatment = "#A50F15", control = "#2166AC", treatment_ns = "#EBC4C6", control_ns = "#C3D4E8"), guide = "none") +
      size_scale(max(d$n), a$size_name, force4 = TRUE) +
      labs(x = a$xlab, y = "−log<sub>10</sub> q", title = a$title, subtitle = a$sub) +
      theme_minimal(base_size = 9, base_family = FAM) +
      theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7), panel.grid = element_blank(), axis.text = element_text(colour = "black"),
            axis.ticks = element_line(colour = "black", linewidth = 0.3), plot.title = element_text(hjust = 0.5, size = 9.5), axis.title.x = element_markdown(), axis.title.y = element_markdown(), plot.subtitle = element_text(hjust = 0.5, size = 8, colour = "grey25"),
            plot.background = element_rect(fill = "transparent", colour = NA), panel.background = element_rect(fill = "transparent", colour = NA))
    nm <- file.path(od, paste0("SuppFig1", a$id))
    ggsave(paste0(nm, ".pdf"), p, width = 4.3, height = 4.1, device = cairo_pdf, bg = "transparent"); ggsave(paste0(nm, ".png"), p, width = 4.3, height = 4.1, dpi = 300, bg = "transparent")
    message(a$id, ": ", nrow(d), " terms, ", sum(d$cls == "treatment"), " treatment / ", sum(d$cls == "control"), " control at q <= ", Q_MAX)
  }
}


# ---- Figure 1i: BMDC whole-proteome over-representation (LWP17) ---------------------------------------------------------------------
if (!length(args) || "figure1_BMDC_wholeproteome_panels" %in% args) {
  suppressPackageStartupMessages(library(ggrepel))
  od <- file.path(here, "figure1_BMDC_wholeproteome_panels"); dir.create(od, showWarnings = FALSE); unlink(list.files(od, full.names = TRUE))
  wp <- list(list(map = "go_standard_cc", folder = "GO_CC", title = "GO (standard) Cellular Component", id = "1i"),
             list(map = "go_standard_mf", folder = "GO_MF", title = "GO (standard) Molecular Function", id = "1i_MF"))
  for (w in wp) {
    d <- read_csv(file.path(PK, "apoA20_apoJ/term_wholeproteome_ora/BMDC_mouse_wholeproteome", w$folder, paste0("LWP17__BMDC_mouse_wholeproteome__term_wholeproteome_ora_", w$map, ".csv")),
                  show_col_types = FALSE, col_types = cols(.default = col_guess(), ID = "c", Description = "c")) |>
      transmute(term = Description, n = n_term_units_foreground, x = signed_log2FE, q = p.adjust, neglog10q = -log10(pmax(p.adjust, 1e-300)), cls = ifelse(p.adjust <= Q_MAX, "sig", "ns"))   # n = foreground genes in the term
    write_csv(dplyr::select(d, term, log2_fold_enrichment = x, q, neglog10q, n_protein_antigens = n, class = cls), file.path(od, paste0("Fig", w$id, "_BMDC_wholeproteome_", w$map, "_data.csv")))
    lab <- d |> filter(cls == "sig") |> arrange(desc(neglog10q)) |> head(MAX_LAB <- 30)
    p <- ggplot(d, aes(x, neglog10q)) +
      geom_hline(yintercept = -log10(Q_MAX), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
      geom_point(aes(size = n, fill = cls), shape = 21, colour = "black", stroke = 0.3, alpha = 0.9) +
      geom_text_repel(data = lab, aes(label = str_wrap(term, 24)), size = 2.5, family = FAM, lineheight = 0.9, min.segment.length = 0, segment.size = 0.25, segment.colour = "grey50",
                      box.padding = 0.25, max.overlaps = Inf, seed = 5) +
      scale_fill_manual(values = c(sig = "#2166AC", ns = "grey80"), guide = "none") +   # blue as in the original Fig 1i (BMDC alone)
      size_scale(max(d$n), force4 = TRUE) +
      labs(x = "log<sub>2</sub> fold enrichment vs proteome", y = "\u2212log<sub>10</sub> q", title = w$title, subtitle = "BMDC alone, over-representation\nvs annotated mouse proteome") +
      theme_minimal(base_size = 9, base_family = FAM) +
      theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7), panel.grid = element_blank(), axis.text = element_text(colour = "black"),
            axis.ticks = element_line(colour = "black", linewidth = 0.3), plot.title = element_text(hjust = 0, size = 9.5), plot.subtitle = element_text(hjust = 0, size = 8, colour = "grey25"), plot.title.position = "plot",
            axis.title.x = element_markdown(), axis.title.y = element_markdown(), legend.title = element_text(size = 8),
            plot.background = element_rect(fill = "transparent", colour = NA), panel.background = element_rect(fill = "transparent", colour = NA))
    nm <- file.path(od, paste0("Fig", w$id, "_BMDC_wholeproteome_", w$map))
    save_panel(p, nm, 3.1)
    message("wholeproteome ", w$map, ": ", nrow(d), " terms, ", sum(d$cls == "sig"), " at q <= ", Q_MAX)
  }
}


# ---- Supplementary Figure 1g: Human Cell Map dot plot, apoA20 vs BMDC (LWP17) -------------------------------------------------------------
# Same layout as the Figure 1 dot plots: treatment-enriched Human Cell Map localization terms with BH q <= Q_MAX; x = log2[AUC/(1-AUC)], dot area and the number = protein-antigen units
# of the term with evidence in the treatment arm, fill = -log10 q. (The volcano version of panel g stays in suppfig1_apoA20_volcanoes.)
if (!length(args) || "suppfig1_apoA20_HCM_dotplot" %in% args) {
  od <- file.path(here, "suppfig1_apoA20_HCM_dotplot"); dir.create(od, showWarnings = FALSE); unlink(list.files(od, full.names = TRUE))
  f <- file.path(PK, "apoA20_apoJ/2A_rank_gene/term_rank_enrichment/apoA20_vs_BMDC_all_mouse_all/HCM_localization/LWP17__apoA20_vs_BMDC_all_mouse_all__term_rank_enrichment_hcm_localization_mouse.csv")
  d <- read_csv(f, show_col_types = FALSE, col_types = cols(.default = col_guess(), ID = "c", Description = "c")) |>
    filter(side == "treatment", direction == "treatment", p.adjust <= Q_MAX) |>
    transmute(term = sub(" \\(HCM localization roll-up;.*\\)$", "", Description), effect = signed_log2FE, q = p.adjust, n_ag = n_evidence, n_ctrl = n_evidence_ctrl) |> arrange(desc(effect))
  write_csv(transmute(d, panel = "g", Description = term, n_antigens = n_ag, n_antigens_control = n_ctrl, log2_AUC_odds = effect, q, neglog10q = -log10(pmax(q, 1e-300))), file.path(od, "SuppFig1g_HCM_dotplot_data.csv"))
  d <- d |> mutate(lab = factor(str_wrap(term, 22), levels = rev(str_wrap(term, 22))), num = paste0("(", n_ag, " / ", n_ctrl, ")"), fill_val = pmin(-log10(pmax(q, 1e-300)), 10))
  xmax <- max(d$effect) * 1.12; step <- if (xmax > 1.5) 1 else 0.5
  p <- ggplot(d, aes(effect, lab)) +
    geom_point(aes(size = n_ag, fill = fill_val), shape = 21, colour = "black", stroke = 0.4) +
    geom_text(aes(x = Inf, label = num), hjust = -0.12, size = 3.1, colour = "grey25", family = FAM) +
    annotate("text", x = Inf, y = Inf, label = "treatment /\ncontrol", hjust = -0.1, vjust = -0.35, size = 2.6, colour = "grey25", family = FAM, lineheight = 0.9) + coord_cartesian(clip = "off") +
    size_scale(max(d$n_ag, 20), name = "N protein-antigens<br>(treatment)") +
    scale_fill_gradient(low = "white", high = "#A50F15", limits = c(0, 10), breaks = c(2.5, 5, 7.5, 10), name = "−log<sub>10</sub> q", guide = guide_colourbar(barheight = unit(1.15, "in"), barwidth = unit(0.13, "in"))) +
    scale_x_continuous(limits = c(0, xmax), breaks = seq(0, floor(xmax / step) * step, step), labels = function(x) sprintf("%.2f", x), expand = expansion(mult = c(0.02, 0.03))) +
    labs(x = "log<sub>2</sub> [AUC/(1-AUC)]", y = NULL, title = "Human Cell Map\nlocalization") +
    theme_minimal(base_size = 9, base_family = FAM) +
    theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7), panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(colour = "grey88", linewidth = 0.3), axis.text = element_text(colour = "black"), axis.ticks = element_line(colour = "black", linewidth = 0.3),
          plot.title = element_text(hjust = 0, size = 9, lineheight = 0.95), plot.title.position = "plot", axis.title.x = element_markdown(), plot.background = element_rect(fill = "transparent", colour = NA), panel.background = element_rect(fill = "transparent", colour = NA), legend.box.spacing = unit(1.0, "in"), legend.title = element_markdown(size = 7.5), legend.text = element_text(size = 7))
  ph <- max(2.4, 0.42 * nrow(d) + 0.35); nm <- file.path(od, "SuppFig1g_HCM_dotplot")
  save_panel(p, nm, ph)
  message("SuppFig1g HCM dot plot: ", nrow(d), " terms")
}
