#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 88_figure4_step2_intermediate_specific_programs_v2_filter_fix.R
#
# Figure 4 Step 2: intermediate-specific molecular programs.
#
# Purpose:
#   The previous Figure 4 Step 1 global dynamic-module analysis captured broad
#   dynamic programs along the C19-to-C10 corridor, but GO terms were dominated
#   by broad cellular processes and did not sufficiently resolve B3-B7 or
#   C7/C16 intermediate programs. This script directly tests intermediate-
#   specific gene sets using the existing Figure 3 core corridor.
#
# Key questions:
#   1. Which genes are enriched in B3-B4 or B5-B7 relative to early/late bins?
#   2. Which genes are enriched in C7, C16, or C7+C16 relative to C19/C10?
#   3. Which GO terms characterize these intermediate-specific gene sets?
#   4. Do intermediate-specific programs map to C7/C16 on the corridor UMAP?
#
# Guardrails:
#   - No reclustering.
#   - No new pseudotime inference.
#   - No candidate genes used to define programs.
#   - ATML1/PDF2/FAR2/LACS1/ABCG12 are not part of this main analysis.
#   - Curated biological categories are assessed only post hoc through GO
#     keyword summaries and optional source tables.
#
# Inputs:
#   - Seurat object:
#       data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds
#   - Figure 3 Step 2 cell scores:
#       outputs/tables/Figure3_transition_corridor_step2_v2/Fig3_step2_cell_scores_all_spaces.csv
#
# Outputs:
#   outputs/figures/manuscript_figures/Figure4_step2_intermediate_specific_programs_v2_filter_fix/
#   outputs/tables/Figure4_step2_intermediate_specific_programs_v2_filter_fix/
# -------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
  library(patchwork)
  library(tibble)
})

set.seed(123)

# -------------------------------------------------------------------------
# User options
# -------------------------------------------------------------------------

figure_font <- "Arial"
png_dpi <- 600

corridor_space_use <- "core"
core_clusters <- c("C19", "C7", "C16", "C10")
pseudotime_bins <- paste0("B", 1:10)

early_bins <- c("B1", "B2")
intermediate_early_bins <- c("B3", "B4")
intermediate_late_bins <- c("B5", "B6", "B7")
intermediate_bins <- c(intermediate_early_bins, intermediate_late_bins)
late_bins <- c("B8", "B9", "B10")

# Gene filtering and top set selection.
min_cells_expressed_fraction <- 0.01
min_cells_expressed_absolute <- 20
min_average_expression <- 0.02
min_specificity_score <- 0.03
top_genes_per_set <- 300
top_genes_for_program_score <- 120
top_genes_for_dotplot_per_set <- 5

out_fig_dir <- file.path("outputs", "figures", "manuscript_figures", "Figure4_step2_intermediate_specific_programs_v2_filter_fix")
out_table_dir <- file.path("outputs", "tables", "Figure4_step2_intermediate_specific_programs_v2_filter_fix")
dir.create(out_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table_dir, recursive = TRUE, showWarnings = FALSE)

rds_candidates <- c(
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"),
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed.rds"),
  file.path("data", "raw", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014.rds")
)

corridor_cell_score_candidates <- c(
  file.path("outputs", "tables", "Figure3_transition_corridor_step2_v2", "Fig3_step2_cell_scores_all_spaces.csv"),
  file.path("outputs", "tables", "Figure3_transition_corridor_step2", "Fig3_step2_cell_scores_all_spaces.csv"),
  file.path("outputs", "tables", "Figure3_transition_corridor_main_v11e", "Figure3_source_panels_C_D_core_corridor_cells.csv"),
  file.path("outputs", "tables", "Figure3_transition_corridor_main_v11c", "Figure3_source_panels_C_D_core_corridor_cells.csv"),
  file.path("outputs", "tables", "Figure3_transition_corridor_main_v11b", "Figure3_source_panels_C_D_core_corridor_cells.csv")
)

# -------------------------------------------------------------------------
# Helper functions
# -------------------------------------------------------------------------

message2 <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

find_first_existing <- function(paths, label = "file") {
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0) {
    stop("Could not find ", label, ". Tried:\n  ", paste(paths, collapse = "\n  "), call. = FALSE)
  }
  hit[[1]]
}

get_data_matrix <- function(obj, assay = DefaultAssay(obj)) {
  tryCatch(
    GetAssayData(obj, assay = assay, layer = "data"),
    error = function(e) GetAssayData(obj, assay = assay, slot = "data")
  )
}

normalize_feature <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.\\d+$", "", x)
  toupper(x)
}

base_theme <- function(base_size = 7.6) {
  theme_classic(base_size = base_size, base_family = figure_font) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1),
      legend.title = element_text(size = base_size - 0.5, hjust = 0),
      legend.text = element_text(size = base_size - 1),
      strip.background = element_rect(fill = "grey92", color = NA),
      strip.text = element_text(face = "bold", size = base_size - 0.8),
      plot.margin = margin(4, 4, 4, 4)
    )
}

save_plot <- function(plot, stem, width, height) {
  pdf_path <- file.path(out_fig_dir, paste0(stem, ".pdf"))
  png_path <- file.path(out_fig_dir, paste0(stem, ".png"))
  ggsave(pdf_path, plot, width = width, height = height, units = "in", device = cairo_pdf)
  ggsave(png_path, plot, width = width, height = height, units = "in", dpi = png_dpi)
  invisible(data.frame(file = stem, pdf = pdf_path, png = png_path))
}

row_zscore <- function(mat) {
  m <- rowMeans(mat, na.rm = TRUE)
  s <- apply(mat, 1, sd, na.rm = TRUE)
  s[is.na(s) | s == 0] <- 1
  z <- sweep(mat, 1, m, "-")
  z <- sweep(z, 1, s, "/")
  z[!is.finite(z)] <- 0
  z
}

aggregate_average <- function(expr_mat, group_factor) {
  group_factor <- factor(group_factor)
  design <- Matrix::sparse.model.matrix(~ 0 + group_factor)
  colnames(design) <- gsub("^group_factor", "", colnames(design))
  group_counts <- Matrix::colSums(design)
  sums <- expr_mat %*% design
  avg <- sweep(as.matrix(sums), 2, as.numeric(group_counts), "/")
  avg[, group_counts == 0] <- NA_real_
  avg
}

aggregate_pct <- function(expr_mat, group_factor) {
  group_factor <- factor(group_factor)
  design <- Matrix::sparse.model.matrix(~ 0 + group_factor)
  colnames(design) <- gsub("^group_factor", "", colnames(design))
  group_counts <- Matrix::colSums(design)
  sums <- (expr_mat > 0) %*% design
  pct <- sweep(as.matrix(sums), 2, as.numeric(group_counts), "/") * 100
  pct[, group_counts == 0] <- NA_real_
  pct
}

select_top_set <- function(score_df, score_col, set_name,
                           min_score = min_specificity_score,
                           top_n = top_genes_per_set) {
  score_df |>
    filter(is.finite(.data[[score_col]]), .data[[score_col]] > min_score) |>
    arrange(desc(.data[[score_col]])) |>
    slice_head(n = top_n) |>
    transmute(
      gene_set = set_name,
      feature,
      score = .data[[score_col]],
      expressed_cells,
      max_avg_expression,
      peak_bin,
      peak_cluster
    )
}

run_go_for_gene_sets <- function(gene_sets, universe_features) {
  go_all <- data.frame()

  if (!(requireNamespace("clusterProfiler", quietly = TRUE) &&
        requireNamespace("org.At.tair.db", quietly = TRUE) &&
        requireNamespace("AnnotationDbi", quietly = TRUE))) {
    message2("GO enrichment skipped: clusterProfiler/org.At.tair.db/AnnotationDbi not all available.")
    return(go_all)
  }

  OrgDb <- org.At.tair.db::org.At.tair.db
  keytypes_available <- AnnotationDbi::keytypes(OrgDb)
  keytype_use <- if ("TAIR" %in% keytypes_available) "TAIR" else if ("ENSEMBL" %in% keytypes_available) "ENSEMBL" else keytypes_available[1]

  universe_ids <- unique(gsub("\\.\\d+$", "", normalize_feature(universe_features)))

  for (set_name in unique(gene_sets$gene_set)) {
    ids <- gene_sets |>
      filter(gene_set == set_name) |>
      pull(feature) |>
      normalize_feature() |>
      gsub("\\.\\d+$", "", x = _) |>
      unique()

    ids <- intersect(ids, universe_ids)

    if (length(ids) < 5) {
      next
    }

    ego <- tryCatch(
      clusterProfiler::enrichGO(
        gene = ids,
        universe = universe_ids,
        OrgDb = OrgDb,
        keyType = keytype_use,
        ont = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.2,
        readable = FALSE
      ),
      error = function(e) NULL
    )

    if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
      go_df <- as.data.frame(ego) |>
        mutate(gene_set = set_name, keytype = keytype_use)
      go_all <- bind_rows(go_all, go_df)
    }
  }

  go_all
}

keyword_category <- function(desc) {
  d <- tolower(desc)
  dplyr::case_when(
    str_detect(d, "cell wall|pectin|cellulose|xylan|xyloglucan|lignin|extracellular matrix") ~ "cell wall",
    str_detect(d, "auxin|cytokinin|ethylene|jasmonic|abscisic|gibberellin|brassinosteroid|hormone") ~ "hormone",
    str_detect(d, "redox|reactive oxygen|oxidative|oxidation|oxygen|hypoxia") ~ "redox / oxygen",
    str_detect(d, "chromatin|histone|methylation|epigenetic|nucleosome") ~ "chromatin / epigenetic",
    str_detect(d, "root|shoot|meristem|embryo|organ development|morphogenesis|pattern specification|development") ~ "development",
    str_detect(d, "wound|stress|defense|response to") ~ "stress / response",
    str_detect(d, "lipid|fatty acid|cuticle|wax|terpenoid|isoprenoid") ~ "lipid / surface",
    str_detect(d, "translation|ribosome|rna splicing|mrna|rrna|ribosomal|spliceosome") ~ "broad RNA/translation",
    str_detect(d, "cell cycle|mitotic|chromosome segregation|dna replication") ~ "cell cycle",
    TRUE ~ "other"
  )
}

# -------------------------------------------------------------------------
# Read inputs
# -------------------------------------------------------------------------

rds_path <- find_first_existing(rds_candidates, "Seurat object")
cell_score_path <- find_first_existing(corridor_cell_score_candidates, "Figure 3 Step 2 cell score table")

message2("Reading Seurat object: ", rds_path)
obj <- readRDS(rds_path)
assay <- DefaultAssay(obj)
expr <- get_data_matrix(obj, assay = assay)

message2("Reading corridor cells: ", cell_score_path)
corridor_cells <- read.csv(cell_score_path, stringsAsFactors = FALSE, check.names = FALSE)

required_cols <- c("cell", "corridor_space", "cluster_display", "pseudotime_bin", "corridor_UMAP_1", "corridor_UMAP_2")
missing_cols <- setdiff(required_cols, colnames(corridor_cells))
if (length(missing_cols) > 0) {
  stop("Corridor cell table is missing required columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
}

corridor_cells <- corridor_cells |>
  filter(corridor_space == corridor_space_use) |>
  mutate(
    pseudotime_bin = factor(as.character(pseudotime_bin), levels = pseudotime_bins),
    cluster_display = factor(as.character(cluster_display), levels = core_clusters),
    phase = dplyr::case_when(
      as.character(pseudotime_bin) %in% early_bins ~ "early_B1_B2",
      as.character(pseudotime_bin) %in% intermediate_early_bins ~ "intermediate_B3_B4",
      as.character(pseudotime_bin) %in% intermediate_late_bins ~ "intermediate_B5_B7",
      as.character(pseudotime_bin) %in% late_bins ~ "late_B8_B10",
      TRUE ~ NA_character_
    ),
    phase = factor(phase, levels = c("early_B1_B2", "intermediate_B3_B4", "intermediate_B5_B7", "late_B8_B10"))
  ) |>
  filter(!is.na(pseudotime_bin), !is.na(cluster_display), !is.na(phase), cell %in% colnames(expr))

if (nrow(corridor_cells) == 0) {
  stop("No core corridor cells found after filtering.", call. = FALSE)
}

message2("Core corridor cells: ", nrow(corridor_cells))
message2("Core corridor bins: ", paste(names(table(corridor_cells$pseudotime_bin)), as.integer(table(corridor_cells$pseudotime_bin)), collapse = "; "))

# Match cell order to expression matrix.
cells_use <- corridor_cells$cell
expr_sub <- expr[, cells_use, drop = FALSE]
corridor_cells <- corridor_cells[match(colnames(expr_sub), corridor_cells$cell), ]

# -------------------------------------------------------------------------
# Gene filtering and expression summaries
# -------------------------------------------------------------------------

message2("Computing expression summaries...")

expressed_cells <- Matrix::rowSums(expr_sub > 0)
min_cells_expressed <- max(min_cells_expressed_absolute, ceiling(ncol(expr_sub) * min_cells_expressed_fraction))

avg_by_bin <- aggregate_average(expr_sub, factor(corridor_cells$pseudotime_bin, levels = pseudotime_bins))
avg_by_phase <- aggregate_average(expr_sub, corridor_cells$phase)
avg_by_cluster <- aggregate_average(expr_sub, factor(corridor_cells$cluster_display, levels = core_clusters))

pct_by_bin <- aggregate_pct(expr_sub, factor(corridor_cells$pseudotime_bin, levels = pseudotime_bins))
pct_by_cluster <- aggregate_pct(expr_sub, factor(corridor_cells$cluster_display, levels = core_clusters))

max_avg <- apply(avg_by_bin, 1, max, na.rm = TRUE)
keep_gene <- expressed_cells >= min_cells_expressed &
  max_avg >= min_average_expression &
  is.finite(max_avg)

features_use <- rownames(expr_sub)[keep_gene]

avg_by_bin <- avg_by_bin[features_use, , drop = FALSE]
avg_by_phase <- avg_by_phase[features_use, , drop = FALSE]
avg_by_cluster <- avg_by_cluster[features_use, , drop = FALSE]
pct_by_bin <- pct_by_bin[features_use, , drop = FALSE]
pct_by_cluster <- pct_by_cluster[features_use, , drop = FALSE]

message2("Genes retained for intermediate-specific screen: ", length(features_use))

# -------------------------------------------------------------------------
# Intermediate-specific and cluster-specific scores
# -------------------------------------------------------------------------

message2("Computing intermediate-specific scores...")

# Ensure all needed columns exist.
needed_phase_cols <- c("early_B1_B2", "intermediate_B3_B4", "intermediate_B5_B7", "late_B8_B10")
for (cc in needed_phase_cols) {
  if (!cc %in% colnames(avg_by_phase)) {
    avg_by_phase <- cbind(avg_by_phase, setNames(data.frame(rep(NA_real_, nrow(avg_by_phase))), cc))
  }
}
avg_by_phase <- avg_by_phase[, needed_phase_cols, drop = FALSE]

needed_cluster_cols <- core_clusters
for (cc in needed_cluster_cols) {
  if (!cc %in% colnames(avg_by_cluster)) {
    avg_by_cluster <- cbind(avg_by_cluster, setNames(data.frame(rep(NA_real_, nrow(avg_by_cluster))), cc))
  }
}
avg_by_cluster <- avg_by_cluster[, needed_cluster_cols, drop = FALSE]

bin_z <- row_zscore(avg_by_bin)
cluster_z <- row_zscore(avg_by_cluster)

peak_bin <- apply(bin_z, 1, function(x) pseudotime_bins[which.max(x)])
peak_cluster <- apply(cluster_z, 1, function(x) core_clusters[which.max(x)])

score_df <- data.frame(
  feature = features_use,
  expressed_cells = expressed_cells[features_use],
  max_avg_expression = max_avg[features_use],
  peak_bin = peak_bin,
  peak_cluster = peak_cluster,
  B3_B4_score = avg_by_phase[, "intermediate_B3_B4"] -
    pmax(avg_by_phase[, "early_B1_B2"], avg_by_phase[, "late_B8_B10"], na.rm = TRUE),
  B5_B7_score = avg_by_phase[, "intermediate_B5_B7"] -
    pmax(avg_by_phase[, "early_B1_B2"], avg_by_phase[, "late_B8_B10"], na.rm = TRUE),
  B3_B7_score = rowMeans(avg_by_phase[, c("intermediate_B3_B4", "intermediate_B5_B7"), drop = FALSE], na.rm = TRUE) -
    pmax(avg_by_phase[, "early_B1_B2"], avg_by_phase[, "late_B8_B10"], na.rm = TRUE),
  C7_score = avg_by_cluster[, "C7"] -
    pmax(avg_by_cluster[, "C19"], avg_by_cluster[, "C16"], avg_by_cluster[, "C10"], na.rm = TRUE),
  C16_score = avg_by_cluster[, "C16"] -
    pmax(avg_by_cluster[, "C19"], avg_by_cluster[, "C7"], avg_by_cluster[, "C10"], na.rm = TRUE),
  C7_C16_score = rowMeans(avg_by_cluster[, c("C7", "C16"), drop = FALSE], na.rm = TRUE) -
    pmax(avg_by_cluster[, "C19"], avg_by_cluster[, "C10"], na.rm = TRUE),
  C10_late_score = avg_by_cluster[, "C10"] -
    pmax(avg_by_cluster[, "C19"], avg_by_cluster[, "C7"], avg_by_cluster[, "C16"], na.rm = TRUE),
  stringsAsFactors = FALSE
)

gene_sets <- bind_rows(
  select_top_set(score_df, "B3_B4_score", "B3_B4_enriched"),
  select_top_set(score_df, "B5_B7_score", "B5_B7_enriched"),
  select_top_set(score_df, "B3_B7_score", "B3_B7_intermediate_enriched"),
  select_top_set(score_df, "C7_score", "C7_enriched"),
  select_top_set(score_df, "C16_score", "C16_enriched"),
  select_top_set(score_df, "C7_C16_score", "C7_C16_intermediate_enriched"),
  select_top_set(score_df, "C10_late_score", "C10_late_enriched")
) |>
  distinct(gene_set, feature, .keep_all = TRUE)

gene_set_summary <- gene_sets |>
  group_by(gene_set) |>
  summarise(
    n_genes = n(),
    mean_score = mean(score, na.rm = TRUE),
    median_score = median(score, na.rm = TRUE),
    top_genes = paste(head(feature, 10), collapse = ";"),
    .groups = "drop"
  )

message2("Gene sets selected: ", paste(gene_set_summary$gene_set, gene_set_summary$n_genes, sep = "=", collapse = "; "))

# -------------------------------------------------------------------------
# GO enrichment and keyword summaries
# -------------------------------------------------------------------------

message2("Running GO enrichment for intermediate-specific gene sets...")
go_all <- run_go_for_gene_sets(gene_sets, universe_features = features_use)

if (nrow(go_all) > 0) {
  go_all <- go_all |>
    mutate(
      keyword_category = keyword_category(Description),
      neg_log10_padj = -log10(p.adjust)
    )

  broad_pattern <- "ribosome|translation|rna splicing|mrna|rrna|ribosomal|spliceosome|cell cycle|mitotic|chromosome segregation|dna replication|photosynthesis|chloroplast|protein folding|proteolysis|proteasome"
  go_filtered <- go_all |>
    filter(!str_detect(tolower(Description), broad_pattern))

  go_keyword_summary <- go_all |>
    count(gene_set, keyword_category, name = "n_terms") |>
    group_by(gene_set) |>
    mutate(frac_terms = n_terms / sum(n_terms)) |>
    ungroup()

  go_status <- gene_set_summary |>
    select(gene_set, n_genes) |>
    left_join(go_all |> count(gene_set, name = "n_GO_terms"), by = "gene_set") |>
    left_join(go_filtered |> count(gene_set, name = "n_non_broad_GO_terms"), by = "gene_set") |>
    mutate(
      n_GO_terms = ifelse(is.na(n_GO_terms), 0L, n_GO_terms),
      n_non_broad_GO_terms = ifelse(is.na(n_non_broad_GO_terms), 0L, n_non_broad_GO_terms)
    )
} else {
  go_filtered <- data.frame()
  go_keyword_summary <- data.frame()
  go_status <- gene_set_summary |>
    transmute(gene_set, n_genes, n_GO_terms = 0L, n_non_broad_GO_terms = 0L)
}

# -------------------------------------------------------------------------
# Program scores per cell
# -------------------------------------------------------------------------

message2("Computing intermediate program scores per cell...")

program_score_cells <- corridor_cells[, c("cell", "cluster_display", "pseudotime_bin", "phase", "corridor_UMAP_1", "corridor_UMAP_2")]

for (gs in unique(gene_sets$gene_set)) {
  genes_gs <- gene_sets |>
    filter(gene_set == gs) |>
    arrange(desc(score)) |>
    pull(feature) |>
    unique() |>
    head(top_genes_for_program_score)
  genes_gs <- intersect(genes_gs, rownames(expr_sub))

  score_col <- paste0(make.names(gs), "_score")
  if (length(genes_gs) == 0) {
    program_score_cells[[score_col]] <- NA_real_
  } else {
    program_score_cells[[score_col]] <- Matrix::colMeans(expr_sub[genes_gs, , drop = FALSE])
  }
}

program_score_long <- program_score_cells |>
  pivot_longer(cols = ends_with("_score"), names_to = "gene_set", values_to = "score") |>
  mutate(
    gene_set = gsub("_score$", "", gene_set),
    gene_set = gsub("\\.", "_", gene_set),
    pseudotime_bin = factor(pseudotime_bin, levels = pseudotime_bins),
    cluster_display = factor(cluster_display, levels = core_clusters)
  )

program_score_summary <- program_score_long |>
  group_by(gene_set, pseudotime_bin, cluster_display) |>
  summarise(
    mean_score = mean(score, na.rm = TRUE),
    median_score = median(score, na.rm = TRUE),
    n_cells = n(),
    .groups = "drop"
  )

# -------------------------------------------------------------------------
# Dotplot of top intermediate genes across pseudotime bins
# -------------------------------------------------------------------------

message2("Preparing top-gene dotplot...")

dotplot_genes <- gene_sets |>
  filter(gene_set %in% c("B3_B4_enriched", "B5_B7_enriched", "B3_B7_intermediate_enriched",
                         "C7_enriched", "C16_enriched", "C7_C16_intermediate_enriched")) |>
  group_by(gene_set) |>
  slice_max(order_by = score, n = top_genes_for_dotplot_per_set, with_ties = FALSE) |>
  ungroup() |>
  distinct(feature, .keep_all = TRUE)

dot_rows <- list()
k <- 1
for (i in seq_len(nrow(dotplot_genes))) {
  g <- dotplot_genes[i, ]
  for (b in pseudotime_bins) {
    cells_b <- which(corridor_cells$pseudotime_bin == b)
    vals <- as.numeric(expr_sub[g$feature, cells_b, drop = TRUE])
    dot_rows[[k]] <- data.frame(
      gene_set = g$gene_set,
      feature = g$feature,
      pseudotime_bin = b,
      mean_expression = mean(vals, na.rm = TRUE),
      pct_expressing = mean(vals > 0, na.rm = TRUE) * 100,
      stringsAsFactors = FALSE
    )
    k <- k + 1
  }
}

top_gene_dotplot <- bind_rows(dot_rows) |>
  group_by(feature) |>
  mutate(scaled_mean_expression = as.numeric(scale(mean_expression))) |>
  ungroup() |>
  mutate(scaled_mean_expression = ifelse(is.nan(scaled_mean_expression), 0, scaled_mean_expression))

# -------------------------------------------------------------------------
# Figures
# -------------------------------------------------------------------------

message2("Generating diagnostic figures...")

# A. Specificity score overview
score_long <- score_df |>
  select(feature, B3_B4_score, B5_B7_score, B3_B7_score, C7_score, C16_score, C7_C16_score, C10_late_score) |>
  pivot_longer(cols = -feature, names_to = "score_type", values_to = "score") |>
  filter(is.finite(score)) |>
  mutate(
    score_type = factor(score_type, levels = c("B3_B4_score", "B5_B7_score", "B3_B7_score",
                                               "C7_score", "C16_score", "C7_C16_score", "C10_late_score"))
  )

p_score <- ggplot(score_long, aes(x = score_type, y = score)) +
  geom_violin(fill = "grey92", color = "grey55", linewidth = 0.25, scale = "width") +
  geom_boxplot(width = 0.15, outlier.size = 0.1, linewidth = 0.25) +
  coord_cartesian(ylim = quantile(score_long$score, c(0.01, 0.99), na.rm = TRUE)) +
  labs(
    title = "Figure 4 Step 2A  Intermediate-specific gene scores",
    x = NULL,
    y = "specificity score"
  ) +
  base_theme(base_size = 7.2) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

# B. Heatmap of top intermediate genes
heat_genes <- dotplot_genes$feature
heat_mat <- avg_by_bin[intersect(heat_genes, rownames(avg_by_bin)), , drop = FALSE]
heat_z <- row_zscore(heat_mat)
heat_order <- dotplot_genes |>
  filter(feature %in% rownames(heat_z)) |>
  arrange(gene_set, desc(score)) |>
  pull(feature) |>
  unique()

heat_df <- as.data.frame(heat_z[heat_order, , drop = FALSE]) |>
  rownames_to_column("feature") |>
  left_join(dotplot_genes[, c("feature", "gene_set")], by = "feature") |>
  mutate(feature = factor(feature, levels = heat_order)) |>
  pivot_longer(cols = all_of(pseudotime_bins), names_to = "pseudotime_bin", values_to = "z") |>
  mutate(pseudotime_bin = factor(pseudotime_bin, levels = pseudotime_bins))

p_heat <- ggplot(heat_df, aes(x = pseudotime_bin, y = feature, fill = z)) +
  geom_raster() +
  facet_grid(gene_set ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0,
                       limits = c(-2.5, 2.5), oob = scales::squish) +
  labs(
    title = "Figure 4 Step 2B  Top genes from intermediate-specific sets",
    x = "pseudotime bins",
    y = NULL,
    fill = "row z-score"
  ) +
  base_theme(base_size = 7.0) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

# C. Program scores on corridor UMAP
plot_gene_sets <- c("B3_B4_enriched", "B5_B7_enriched", "B3_B7_intermediate_enriched",
                    "C7_enriched", "C16_enriched", "C7_C16_intermediate_enriched")

# Program-score column names are made with make.names() and then dots are
# converted back to underscores in program_score_long. Build the expected
# names explicitly before filtering. This avoids a dplyr filter error caused
# by applying gsub() to a logical vector.
plot_gene_sets_clean <- gsub("\\.", "_", make.names(plot_gene_sets))

program_plot <- program_score_long |>
  filter(gene_set %in% plot_gene_sets_clean) |>
  mutate(gene_set = factor(gene_set, levels = plot_gene_sets_clean))

p_umap <- ggplot(program_plot,
                 aes(x = corridor_UMAP_1, y = corridor_UMAP_2, color = score)) +
  geom_point(size = 0.08, alpha = 0.85) +
  facet_wrap(~gene_set, ncol = 3) +
  scale_color_viridis_c(option = "magma") +
  coord_equal() +
  labs(
    title = "Figure 4 Step 2C  Intermediate program scores on the corridor UMAP",
    x = "corridor UMAP_1",
    y = "corridor UMAP_2",
    color = "score"
  ) +
  base_theme(base_size = 7.0)

# D. GO enrichment for intermediate-specific gene sets
if (nrow(go_all) > 0) {
  go_top <- go_all |>
    group_by(gene_set) |>
    arrange(p.adjust, .by_group = TRUE) |>
    slice_head(n = 5) |>
    ungroup() |>
    mutate(
      Description = stringr::str_trunc(Description, 55),
      Description = factor(Description, levels = rev(unique(Description))),
      gene_set = factor(gene_set, levels = unique(gene_sets$gene_set)),
      neg_log10_padj = -log10(p.adjust)
    )

  p_go <- ggplot(go_top,
                 aes(x = gene_set, y = Description, size = Count, color = neg_log10_padj)) +
    geom_point(alpha = 0.9) +
    scale_color_viridis_c(option = "plasma") +
    labs(
      title = "Figure 4 Step 2D  GO terms for intermediate-specific gene sets",
      x = "gene set",
      y = NULL,
      color = "-log10\nFDR",
      size = "genes"
    ) +
    base_theme(base_size = 7.0) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
} else {
  p_go <- ggplot() +
    annotate("text", x = 0, y = 0, label = "GO enrichment skipped\nInstall clusterProfiler and org.At.tair.db to enable this panel.",
             family = figure_font, size = 4) +
    theme_void(base_family = figure_font) +
    labs(title = "Figure 4 Step 2D  GO terms for intermediate-specific gene sets")
}

# E. Keyword category summary
if (nrow(go_keyword_summary) > 0) {
  p_key <- ggplot(go_keyword_summary,
                  aes(x = gene_set, y = n_terms, fill = keyword_category)) +
    geom_col(width = 0.75) +
    labs(
      title = "Figure 4 Step 2E  GO keyword categories",
      x = "gene set",
      y = "number of GO terms",
      fill = "keyword category"
    ) +
    base_theme(base_size = 7.0) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
} else {
  p_key <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No GO keyword summary available.",
             family = figure_font, size = 4) +
    theme_void(base_family = figure_font) +
    labs(title = "Figure 4 Step 2E  GO keyword categories")
}

# F. Dotplot of top intermediate genes across pseudotime
gene_order_dot <- top_gene_dotplot |>
  group_by(gene_set, feature) |>
  summarise(max_score = max(mean_expression, na.rm = TRUE), .groups = "drop") |>
  arrange(gene_set, desc(max_score)) |>
  pull(feature) |>
  unique()

p_dot <- top_gene_dotplot |>
  mutate(
    feature = factor(feature, levels = rev(gene_order_dot)),
    pseudotime_bin = factor(pseudotime_bin, levels = pseudotime_bins),
    gene_set = factor(gene_set, levels = unique(gene_sets$gene_set))
  ) |>
  ggplot(aes(x = pseudotime_bin, y = feature, size = pct_expressing, color = scaled_mean_expression)) +
  geom_point(alpha = 0.92) +
  facet_grid(gene_set ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(range = c(0.2, 4.2), limits = c(0, NA)) +
  scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(
    title = "Figure 4 Step 2F  Top intermediate genes across pseudotime",
    x = "pseudotime bins",
    y = NULL,
    size = "% expressing",
    color = "scaled mean\nexpression"
  ) +
  base_theme(base_size = 7.0) +
  theme(strip.text.y = element_text(angle = 0, face = "bold"))

# Composite
manifest <- list()
manifest[[1]] <- save_plot(p_score, "Fig4_step2A_intermediate_specific_scores", 6.4, 3.4)
manifest[[2]] <- save_plot(p_heat, "Fig4_step2B_top_intermediate_gene_heatmap", 6.4, 8.0)
manifest[[3]] <- save_plot(p_umap, "Fig4_step2C_intermediate_program_scores_umap", 7.2, 5.6)
manifest[[4]] <- save_plot(p_go, "Fig4_step2D_GO_intermediate_gene_sets", 8.0, 5.2)
manifest[[5]] <- save_plot(p_key, "Fig4_step2E_GO_keyword_categories", 8.0, 4.2)
manifest[[6]] <- save_plot(p_dot, "Fig4_step2F_top_intermediate_gene_dotplot", 7.2, 8.0)

fig4_step2_composite <- (p_score | p_heat) / (p_umap | p_go) / (p_key | p_dot) +
  plot_layout(heights = c(1.0, 1.05, 1.15)) +
  plot_annotation(
    title = "Figure 4 Step 2 v2. Intermediate-specific molecular programs in the C19-to-C10 corridor",
    theme = theme(plot.title = element_text(face = "bold", size = 12, family = figure_font))
  )

manifest[[7]] <- save_plot(fig4_step2_composite, "Figure4_step2_intermediate_specific_programs_v2_filter_fix_diagnostic", 14.0, 17.0)

# -------------------------------------------------------------------------
# Save source tables
# -------------------------------------------------------------------------

message2("Saving source tables...")

write.csv(score_df,
          file.path(out_table_dir, "Fig4_step2_all_genes_intermediate_specific_scores.csv"),
          row.names = FALSE)

write.csv(gene_sets,
          file.path(out_table_dir, "Fig4_step2_intermediate_specific_gene_sets.csv"),
          row.names = FALSE)

write.csv(gene_set_summary,
          file.path(out_table_dir, "Fig4_step2_intermediate_gene_set_summary.csv"),
          row.names = FALSE)

write.csv(go_all,
          file.path(out_table_dir, "Fig4_step2_GO_enrichment_gene_sets.csv"),
          row.names = FALSE)

write.csv(go_filtered,
          file.path(out_table_dir, "Fig4_step2_GO_enrichment_non_broad_terms.csv"),
          row.names = FALSE)

write.csv(go_status,
          file.path(out_table_dir, "Fig4_step2_GO_gene_set_status.csv"),
          row.names = FALSE)

write.csv(go_keyword_summary,
          file.path(out_table_dir, "Fig4_step2_GO_keyword_summary.csv"),
          row.names = FALSE)

write.csv(program_score_cells,
          file.path(out_table_dir, "Fig4_step2_program_scores_per_cell.csv"),
          row.names = FALSE)

write.csv(program_score_summary,
          file.path(out_table_dir, "Fig4_step2_program_scores_by_bin_and_cluster.csv"),
          row.names = FALSE)

write.csv(top_gene_dotplot,
          file.path(out_table_dir, "Fig4_step2_top_intermediate_gene_dotplot_source.csv"),
          row.names = FALSE)

write.csv(bind_rows(manifest),
          file.path(out_table_dir, "Fig4_step2_figure_manifest.csv"),
          row.names = FALSE)

run_summary <- data.frame(
  item = c(
    "input_seurat_object",
    "input_corridor_cells",
    "corridor_space",
    "n_corridor_cells",
    "n_genes_screened",
    "gene_sets_tested",
    "top_genes_per_set",
    "GO_enrichment",
    "guardrail"
  ),
  value = c(
    rds_path,
    cell_score_path,
    corridor_space_use,
    nrow(corridor_cells),
    length(features_use),
    paste(unique(gene_sets$gene_set), collapse = "; "),
    top_genes_per_set,
    ifelse(nrow(go_all) > 0, "completed", "skipped because optional packages were unavailable or no terms passed thresholds"),
    "No reclustering; no curated genes used to define intermediate-specific programs."
  )
)

write.csv(run_summary,
          file.path(out_table_dir, "Fig4_step2_run_summary.csv"),
          row.names = FALSE)

message2("Done.")
message2("Main diagnostic figure:")
message2("  ", file.path(out_fig_dir, "Figure4_step2_intermediate_specific_programs_v2_filter_fix_diagnostic.pdf"))
message2("Key tables:")
message2("  ", file.path(out_table_dir, "Fig4_step2_intermediate_specific_gene_sets.csv"))
message2("  ", file.path(out_table_dir, "Fig4_step2_GO_enrichment_gene_sets.csv"))
message2("  ", file.path(out_table_dir, "Fig4_step2_GO_keyword_summary.csv"))
