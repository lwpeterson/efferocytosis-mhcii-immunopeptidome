# MHC-II immunopeptidome analysis: scripts, standardized data and results

Code and data for the computational analysis in "Efferocytosis supplies homeostatic self-antigens that tickle the regulatory T cell repertoire" of the BM-APC MHC class II immunopeptidome after efferocytosis (unlabeled apoA20, apoJ and apoT datasets, SILAC, SILAM). Search parameters, instrument settings and sample information are in the manuscript's Extended Data tables and the PRIDE/ProteomeXchange submission; this package starts from the search-engine result tables.

**For reviewers:** the proteins, scores and term statistics behind every figure panel are in `results_deposited/supplementary_tables/` (Supplementary Tables 1-4, Excel, each with a Legend sheet; the sheets are also in `csv/`). `scripts/2C_supplementary_tables.r` builds them.

## Contents

```
README.md
run_all.R                      runs the whole analysis in order (see "Run order")
scripts/                       the analysis (one script per stage, each loops over all projects), settings.r (locations and switches),
                               install_dependencies.r, install_netmhciipan.r
plotting/figure_dotplots.R     R script for the dot plots and volcano plots (Figs 1-2, Supplementary Fig 1)
reference/                     term maps, ortholog table, GO-slim term list, gene-symbol cache, UniProt FASTA files (fasta/, gzip),
                               Supplementary Table legends (supplementary_table_legends/); netmhciipan/ is where NetMHCIIpan is installed (optional)
0_search_results/<project>/    the engine tables read by 1A_standardize.r and the FragPipe run parameters
projects/<project>/manifest.tsv  inputs (file, engine, sample, experiment, condition, replicate, isotope label) and, for
                               SILAC/SILAM, the comparisons; for apoT/apoA20/apoJ the treatment-vs-control contrasts
results_deposited/             the results of the submission (never written to): <project>/ (1A and 1D tables, NetMHCIIpan output, 2A/2B results),
                               0_group_fdr_results/SILAM/ (Sipros group-specific FDR: narrow lists, per-sample PSM tables, summary, sipros_psm_standard.tsv),
                               supplementary_tables/ (Supplementary Tables 1-4)
results/                       created by run_all.R: the same layout, written from scratch
```

Projects: `apoT` (five independent experiments: LWP07, 10, 12, 13, 14), `apoA20_apoJ` (one experiment, LWP17, three replicate runs per condition), `SILAC` (LWP01, LWP05), `SILAM` (LWP10, LWP11).

## Run order

`Rscript run_all.R` (or `source("run_all.R")` in R) runs every step below in order and writes only to `results/` (a new folder; `results_deposited/` is not touched). It needs R 4.6.0 and the packages listed under Software (missing ones are installed on request), about 1 GB of free disk space, and the `cut` command for step 0. At the end it compares the new tables with `results_deposited/` and writes `results/comparison_to_deposited.csv`. Locations and switches (output folder, the mouse and human FASTA files `MOUSE_FASTA` and `HUMAN_FASTA`, NetMHCIIpan location) are in `scripts/settings.r`; they can be set at the top of `run_all.R` or as environment variables. Each script can also be run alone (`Rscript scripts/<script>`), in this order:

| Step | Script | Reads | Writes (`results/`) |
|---|---|---|---|
| 1 | `scripts/1A_standardize.r` | engine tables in `0_search_results/` | `<project>/1A_standardized_<engine>.csv` |
| 2 | `scripts/1D_process.r` | 1A files, reference proteomes (`reference/fasta/`), NetMHCIIpan predictions | `<project>/1D_core_contig_species_labelstate.csv`, `<project>/netmhciipan/` |
| 3 | `scripts/0_sipros_group_fdr.R` (only with the Percolator inputs, see below) | apoT 1D file, Sipros/Percolator files | `0_group_fdr_results/SILAM/` (including `sipros_psm_standard.tsv`) |
| 4 | `scripts/2A_rank_enrichment.r` | 1D files, manifests, `reference/` | `<project>/2A_rank_gene/`, `2A_rank_core/` (apoA20 slim CC and MF) |
| 5 | `scripts/2A_wholeproteome_ORA.r` | apoA20_apoJ 1D file | `apoA20_apoJ/term_wholeproteome_ora/` |
| 6 | `scripts/2B_meta.r` | 2A results | `{apoT,SILAC,SILAM}/2B_meta_gene/` |
| 7 | `scripts/2C_supplementary_tables.r` | 1D files, 2A (`unit_id_rank`, `unit_id_membership`, `term_rank_enrichment`, `term_membership_ora`, `2A_rank_core`), 2B, `term_wholeproteome_ora/`, `reference/supplementary_table_legends/` | `supplementary_tables/`: `Supplementary_Table1_peptide_cores.xlsx`, `Supplementary_Table2_Figure1.xlsx`, `Supplementary_Table3_EDFigure1.xlsx`, `Supplementary_Table4_Figure2.xlsx` (each with a Legend sheet; per panel a term-statistics sheet followed by the unit sheet; the sheets also as CSV in `csv/`) |
| 8 | `plotting/figure_dotplots.R` | 2A, 2B and whole-proteome results | `figures/` |

**Percolator inputs (not in this repository):** the Sipros/Percolator tables and `.pin` files read by step 3 (about 660 MB) are too large for GitHub and will be deposited with the PRIDE/ProteomeXchange submission at publication. Without them `run_all.R` skips step 3 and uses the step 3 result of the submission (`results_deposited/0_group_fdr_results/SILAM/sipros_psm_standard.tsv`), so all other steps run unchanged. To rerun step 3, put the files in `0_search_results/SILAM/sipros/percolator/` (or set `SIPROS_PSM_DIR`).

Step 3 builds its reference peptide and protein lists from the apoT 1D file (experiments other than LWP10), and 1A reads its output for the SILAM Sipros engine. `run_all.R` therefore processes apoT first (steps 1-2), runs step 3, and then processes the other projects (steps 1-2), so no project is processed twice. All scripts overwrite their outputs and are deterministic (no random numbers).

**NetMHCIIpan-4.3** (licensed software, not redistributable) is only needed to recompute the predictions. By default (`RECOMPUTE_NETMHCIIPAN <- FALSE`) step 2 reuses the predictions of the submission (`results_deposited/<project>/netmhciipan/1B_netmhciipan_output.csv`) and only predicts peptides that file does not cover. To recompute them, request NetMHCIIpan-4.3 from https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.3/, run `Rscript scripts/install_netmhciipan.r <downloaded .tar.gz>` (it installs into `reference/netmhciipan/`, the default `NETMHCIIPAN_HOME`, and runs a test prediction) and set `RECOMPUTE_NETMHCIIPAN <- TRUE`.

## What each stage does

**1A_standardize.r** converts FragPipe `combined_modified_peptide.tsv`, PEAKS peptide exports and the Sipros PSM table to one long format, one row per (modified peptide, run). Zero or missing intensities and contaminant-only proteins and FragPipe decoy-only peptides (every protein a `rev_` entry) are removed. The peptide label state is assigned here:

| Dataset | label_state |
|---|---|
| unlabeled (apoT, apoA20, apoJ) | N for every peptide |
| SILAC (FragPipe, PEAKS) | heavy Lys (+8) and Arg (+10) sites counted from the modification string (PEAKS also from the AScore field): N = no K/R, L = no heavy site, H = all sites heavy, M = some heavy |
| SILAM FragPipe | the 14N and 15N searches are separate fixed-mass database searches; the manifest `isotope_label` gives L (14N) or H (15N); N if the peptide has no nitrogen |
| SILAM Sipros | per-PSM 15N enrichment (`MS2IsotopicAbundances`, %): L < 10, H >= 90, M in between, N if not estimated; PSMs of one peptide and label in a run are summed (precursor intensity) |

**1D_process.r** runs NetMHCIIpan-4.3 (allele H-2-IAb, peptides of 9-50 residues) and keeps a 9-mer core when the best RankEL of its peptides is <= 5; every peptide-core pair on a kept core is retained. Proteins and species are assigned per core: the engine's own accession is accepted when the peptide is an exact substring of that accession in the reference proteome, otherwise the peptide is searched in the whole proteome (multiple hits are narrowed to proteins confirmed by sibling peptides of the same core). `core_source_species` is mouse, human, ambiguous (both) or neither. The label of a core is pooled over its peptides, runs and engines per experiment and condition (`core_label_arm`): M if any M peptide or both H and L, H if only H, L if only L, N if nothing is labelable.

**0_sipros_group_fdr.R** (SILAM) takes the Percolator target and decoy PSMs of Sipros5/SIP searches (53 15N-enrichment configurations for the labeled samples; 0-10% for the BMDC controls Exp10_v1 and Exp11_v1) and recomputes the q-value within three groups: peptides observed in the apoT experiments LWP07, 12, 13 and 14 (narrow_peptide), other peptides from the proteins of those peptides (narrow_protein_other) and everything else (rest_of_proteome). Decoys are reversed back to target orientation first. q = (cumulative decoys + 1) / cumulative targets by descending score, cumulative minimum from the bottom. Percolator is not rerun. The export (`sipros_psm_standard.tsv`) keeps target PSMs with min(q_global, q_group) <= 0.01; `1A_standardize.r` then keeps only PSMs with q_group <= 0.01, so the analysed PSMs are the group-FDR PSMs (the export also holds 705 PSMs that pass only the global q-value, which 1A drops). In these data all PSMs with q_group <= 0.01 belong to the narrow_peptide group; the other two groups have none (`group_fdr_summary.tsv`).

**2A_rank_enrichment.r** scores every core, then every gene, and tests term maps by rank.
- Core score: peptide intensities are summed within core, run and engine, log2 transformed and median-centred per run and engine; a core missing from a run receives the engine's first-percentile value; per arm the mean over all runs is taken; the score is treatment minus control, and the median over engines is used (`fc_int`). Protein-antigen score (`gene` unit) = median over all cores of the unit. Genes linked through shared core-antigens (connected components of the core-gene graph, per experiment and contrast) form one protein-antigen unit; the unit carries the union of its genes' terms and is counted once per term. Most units are a single gene. The `core` unit ranks cores directly (sensitivity analysis, apoA20 only); a multi-gene core is counted once, with the union of its genes' terms.
- apoT, apoA20, apoJ (manifest `contrasts`): treatment vs BMDC control, all label states, one species set per contrast.
- SILAC, SILAM (manifest `comparisons`): numerator rows (label state and species) in the treatment arm against denominator rows in the control or treatment arm, for example `exogenous_vs_BMDC`; the 14N and 15N searches of one sample count as one injection.
- Term maps: GO cellular component and molecular function, generic slim (GO release 2026-07-26 slim list; slim terms are the gene's GO annotations rolled up to their slim ancestors), and, for apoA20, Human Cell Map localization (human map converted to mouse by one-to-one orthologs). The maps run per contrast are listed in each `manifest.tsv`. Gene sets of 5-500 observed units (GO) or at least 10 (Human Cell Map); the limits count a term's units among the units observed in that experiment, so a union over experiments in a meta-analysis can exceed 500. Species other than the gene space (mouse) enter through one-to-one orthologs.
- Test: one-sided Mann-Whitney U (normal approximation, tie and continuity corrected) of the member units against all other annotated units, in both directions; `auc = U/(n1 n2)`, `signed_log2FE = log2(AUC/(1-AUC))`; Benjamini-Hochberg per direction.
- Membership check (apoA20 contrast, GO slim CC and MF): units seen only in the treatment arm (some engine detects a core of the unit in more than a third of its runs, no core of the unit detected in the control arm) against the units detected in the control arm; one-sided hypergeometric test per term, Benjamini-Hochberg per direction.

**2A_wholeproteome_ORA.r**: protein-antigen units of the cores detected in the BMDC arm (mouse and species-ambiguous cores, `mouse_all`; the BMDC sample is mouse) against the annotated mouse genes, one-sided hypergeometric test, Benjamini-Hochberg. Genes linked through shared BMDC cores form one unit; in the background the detected genes are merged into their units (undetected genes cannot be grouped) and a unit carries the union of its genes' terms, counted once. GO terms are used with 5-500 annotated units and tested when at least 10 of their units are in the foreground; the background is the set of units in the terms that pass the size limit.

**2B_meta.r**: per contrast, term map and direction, the one-sided p-values of the experiments are converted to z = qnorm(1 - p) (p limited to 1e-15 .. 1 - 1e-15) and combined with equal weights, Stouffer z = sum(z) / sqrt(number of experiments); an experiment that did not test the term contributes z = 0 (equivalent to p = 0.5) to the sum, while the denominator still counts every experiment of the contrast. Benjamini-Hochberg per direction; effect = median AUC over the experiments that tested the term. Applied to apoT (5 experiments), SILAC (2) and SILAM (2); apoA20 and apoJ are a single experiment.

## Column dictionaries

**1A_standardized_<engine>.csv** `experiment, engine, run (experiment__condition__replicate), condition, bioreplicate, peptide_mod (modified peptide; Sipros: tagged with [15N_<label>]), peptide_strip (sequence), label_state (H/M/L/N), intensity (FragPipe intensity, PEAKS area, Sipros summed precursor intensity), neglog10p (PEAKS -10lgP; Sipros -log10 of the best q; FragPipe NA), protein_ids_engine (the engine's protein accessions; FragPipe: representative plus mapped proteins), ptm_summary (engine modification string; Sipros 15N percentage summary), source_file`

**1D_core_contig_species_labelstate.csv** the 1A columns plus `core_value` (9-mer core), `pair_rankel` (RankEL of the peptide-core pair), `MHC` (allele), `core_source_species`, `human_id_count`, `mouse_id_count`, `protein_ids_human`, `protein_ids_mouse`, `protein_ids_all` (accessions of the core's source proteins), `representative_peptide` (longest member peptide), `core_label_arm` (H/M/L/N of the core in this experiment and condition), `n_pep_H/M/L/N` (peptide rows per label state behind it).

**netmhciipan/1B_netmhciipan_output.csv** parsed NetMHCIIpan-4.3 output (`Pos, MHC, Peptide, Of, Core, CoreRel, Inverted, Identity, ScoreEL, RankEL, ExpBind, ScoreBA, RankBA, Affinity(nM), binder_class`); **1D_core_selection.tsv** `core_value, core_best_rankel, n_pairs, core_passes`.

**unit_id_rank/<experiment>__<contrast>__<map>.csv** one row per ranked unit (`2A_rank_gene`; in `2A_rank_core` the unit is the core): `experiment, contrast, map_key, go_map, unit_id (smallest member Entrez ID), unit_symbols, members (Entrez IDs, /), n_members, cores, n_cores, score (unit score), detected_treatment, detected_control` (a core of the unit is detected in the treatment / control arm). The unit is formed per map from the genes annotated in it, so the same gene can be in a differently composed unit in another map (<1% of genes).

**unit_id_membership/<experiment>__<contrast>.csv** (membership contrast only) one row per unit formed from all genes: `experiment, contrast, go_map, unit_id, unit_symbols, members, n_members, detection_group` (treat_only, shared, ctrl_only, treat_weak, ctrl_weak).

**term_rank_enrichment/<contrast>/<map folder>/<experiment>__<contrast>__term_rank_enrichment_<map>.csv** two rows per term (treatment and control side): `experiment, contrast, map_key, side, direction (side with AUC >= 0.5), ID, Description, n_units (units ranked), n_member_units (ranked units annotated to the term), auc, signed_log2FE, pvalue, p.adjust (BH per side), member_unit_ids, member_symbols (the ranked units annotated to the term, separated by ;; a multi-gene unit shows its symbols joined by /), n_evidence, evidence_unit_ids, evidence_symbols (member units with a core detected in the treatment arm), n_evidence_ctrl, evidence_unit_ids_ctrl, evidence_symbols_ctrl (control arm)`. In the SILAC and SILAM comparisons some ranked units are detected in neither arm (score 0, imputed): they are in the ranking and in the member list but in neither evidence list.

**term_membership_ora/term_membership_ora.csv** (membership contrast only) `experiment, contrast, map_key, side, ID, Description, n_A_treat_only, n_B_bmdc, a_in_term, b_in_term, odds_ratio, pvalue, p.adjust, unit_ids, unit_symbols` (units of the treatment-only group or of the comparison group in the term, depending on `side`; separated by ;).

**term_rank_meta/<contrast>/<map folder>/<contrast>__term_rank_meta_<map>.csv** per term and side: `contrast, map_key, side, direction, ID, Description, n_total (experiments of the contrast), n_tested (experiments that tested the term), median_auc, signed_log2FE (of the median AUC), n_sig_experiments (per-experiment q <= 0.01), n_concordant, stouffer_z, stouffer_p, stouffer_q, n_units_union, member_unit_ids, member_symbols, n_evidence, evidence_unit_ids, evidence_symbols, n_evidence_ctrl, evidence_unit_ids_ctrl, evidence_symbols_ctrl` (the unit columns are unions over the experiments, as in `term_rank_enrichment`).

**term_wholeproteome_ora/<contrast>/<map folder>/** `term_wholeproteome_ora_<map>.csv` per term (only terms with at least 10 foreground units): `experiment, contrast, map_key, ID, Description, n_universe_units (all units in the annotated universe), n_foreground_units (units of the BMDC-detected cores), n_term_units_universe, n_term_units_foreground (units in the term), signed_log2FE` (log2 of the enrichment over the proteome with a 0.5 pseudocount)`, pvalue, p.adjust, unit_ids, unit_symbols` (foreground units in the term, separated by ;); `unit_id_wholeproteome_<map>.csv` the foreground units (`unit_id, n_members, members, unit_symbols`).

**0_group_fdr_results/SILAM/** `narrow_accessions.tsv` (accessions), `observed_peptides.tsv`, `<sample>_group_fdr_psms.tsv.gz` (`sample, PSMId, label, group, score, q_global, q_group, peptide, peptide_target_orientation, proteins, MS1IsotopicAbundances, MS2IsotopicAbundances, log10_precursorIntensities, peptideLengths`), `group_fdr_summary.tsv` (targets, decoys and PSMs passing q <= 0.01 per sample and group).

## Reference data

| File | Content |
|---|---|
| `reference/term_map_configs/term_map_config.tsv` | registry of term maps (gene-set size limits, sources) |
| `reference/term_map_configs/maps/HCM_localization_mouse.rds` | Human Cell Map localization (file dated 2025-10-14; human map converted to mouse with NCBI gene_orthologs one-to-one orthologs, retrieved 2026-10-16) |
| `reference/term_map_configs/maps/processed/ortholog_one_to_one_human_mouse.csv` | one-to-one human-mouse Entrez orthologs |
| `reference/.goslim.obo` | GO generic slim term list (GO release 2026-07-26) |
| `reference/supplementary_table_legends/` | Legend sheets of Supplementary Tables 1-4 |
| `reference/uniprot_gene_symbol_cache.tsv` | UniProt accession to gene symbol, used only for accessions missing from the Bioconductor annotation (membership check) |

UniProt FASTA files (`reference/fasta/`, gzip-compressed; the md5 is of the uncompressed file): `uniprotkb_mouse_10090_2026_08_04_canonical_isoform.fasta` (97,202 entries, md5 6cba90aec52feb8e56bc645616ecd470), `uniprotkb_human_9606_2025_08_04_canonical_isoforms.fasta` (232,922 entries, md5 ee6c3d1c121f0edba53febc7618a8c6e). The Sipros search database `target_swissprot_plus_contam.fasta` (17,376 entries, md5 6ec1df2198879d15d7d50eb01954dc75) is part of the separately deposited Percolator inputs.

## Software

R 4.6.0 (the exact versions of the run are in `sessionInfo.txt`); Bioconductor 3.23: AnnotationDbi 1.74.0, org.Mm.eg.db 3.23.0, org.Hs.eg.db 3.23.1, GO.db 3.23.1, Biostrings 2.80.1, BiocGenerics 0.58.1; CRAN: igraph, openxlsx (supplementary workbooks), ggplot2, ggtext, ggrepel (plotting), dplyr 1.2.1, readr 2.2.0, tidyr 1.3.2, purrr 1.2.2, stringr 1.6.0, tibble 3.3.1, tidyverse 2.0.0, stringi 1.8.7. NetMHCIIpan-4.3 (not included, see Run order). `run_all.R` writes the versions of your own run to `results/sessionInfo.txt`. Search engines (not included): PEAKS Studio 10.6 and 13; FragPipe 24.0 with MSFragger 4.4.1, Philosopher 5.1.3-RC9, IonQuant 1.11.20, MSBooster 1.4.14 and Percolator 3.7.1; Sipros 5.0.1 with Percolator 3.06.5.

## Figure preparation

Figure panels were produced in R as vector graphics and assembled in Adobe Illustrator for layout and typography only. Quantitative elements (data points, scales, axes, values) were not altered.

| Manuscript panels | Script (`Rscript plotting/figure_dotplots.R`) | Results read |
|---|---|---|
| Fig 1k, 1l (apoA20 dot plots) | `plotting/figure_dotplots.R` | `term_rank_enrichment` (apoA20_apoJ) |
| Fig 1n, 1o (apoT dot plots) | same | `2B_meta_gene/term_rank_meta` (apoT) |
| Fig 2d, 2e (SILAC), Fig 2h (SILAM) dot plots | same | `2B_meta_gene/term_rank_meta` (SILAC, SILAM) |
| Fig 1i (BM-APC alone, GO standard) | same | `term_wholeproteome_ora` |
| Supplementary Fig 1 / ED Fig 1 d-g volcano plots and Human Cell Map dot plot | same | `term_rank_enrichment` (gene and core), `term_membership_ora` |

The script reads `results/` (`FIG_PK=results_deposited` plots the archived results) and writes one folder per panel set, each with a `_data.csv` table of the plotted values, to `results/figures/` (override with `FIG_OUT`). It needs ggplot2, ggtext, ggrepel and the Arial font. The term lists, statistics and proteins behind the panels are in the Supplementary Tables. Regenerated panels can differ from the submitted figures in label placement and text spacing (label placement by `ggrepel`, `ggtext` and font versions); the plotted data are the same. The Illustrator step (layout and typography) is not scripted.

The Supplementary Figure heatmap shows the nuclear antigens detected in the apoA20 and apoT treatment arms, with direct SLE autoantibody targets and their CORUM complex partners annotated. The nuclear antigens are the units with TRUE in the `GO:0005634 | nucleus` column of the apoA20 (Fig1k) and apoT (Fig1n) sheets of Supplementary Table 2; the heatmap shows those detected in at least 2 of the 3 apoA20 treatment runs.

## Use of AI tools

R scripts for data processing, statistical analysis, and figure generation were drafted using natural-language prompting with Claude (Anthropic) inside the Positron IDE. All generated code, intermediate data tables, statistical outputs, and resulting visualizations were independently inspected, cross-checked, and validated by the authors, who take full responsibility for the accuracy and integrity of the analyses.

## License and citation

Code is released under the MIT license (`LICENSE`) and the data and tables under `LICENSE-DATA`. Please cite this work using `CITATION.cff` (Zenodo DOI 10.5281/zenodo.24707640, all versions).

## Reproducibility

All results in this package were generated by running the scripts in the order above, starting from the engine tables in `0_search_results/`. Intermediate results that the supplementary tables do not use are not included; re-running steps 5 and 6 does not write them.
