#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 86_figure4_step1_dynamic_corridor_programs_v2_intermediate_focus.R
#
# Figure 4 Step 1 v2: intermediate-focused dynamic molecular programs along the Figure 3 core
# transition corridor.
#
# Goal:
#   Identify gene modules, GO terms, C7/C16 intermediate programs, and
#   late C10-side founder/surface-remodeling programs along the existing
#   C19 -> C7/C16 -> C10 corridor.
#
# Inputs:
#   - Seurat object:
#       data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds
#   - Figure 3 Step 2 cell scores:
#       outputs/tables/Figure3_transition_corridor_step2_v2/Fig3_step2_cell_scores_all_spaces.csv
#
# Analysis design:
#   1. Use the existing Figure 3 core corridor cells only.
#   2. Use the existing pseudotime bins B1-B10.
#   3. Do NOT recluster.
#   4. Do NOT use curated marker genes to define modules.
#   5. Identify dynamic genes across pseudotime bins using all expressed genes.
#   6. Cluster dynamic genes into modules.
#   7. Perform GO enrichment per module if clusterProfiler/org.At.tair.db are available.
#   8. Overlay curated genes only post hoc.
#
# Outputs:
#   outputs/figures/manuscript_figures/Figure4_step1_dynamic_corridor_programs/
#   outputs/tables/Figure4_step1_dynamic_corridor_programs/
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

# v2 uses balanced peak-bin selection so B3-B7 intermediate programs are not
# overwhelmed by strong early/late modules.
top_dynamic_genes <- 1800
top_genes_per_peak_bin <- 180
n_modules_requested <- 10
intermediate_bins <- paste0("B", 3:7)
min_cells_expressed_fraction <- 0.01
min_cells_expressed_absolute <- 20
min_average_expression <- 0.02

# Use core corridor only.
corridor_space_use <- "core"
pseudotime_bins <- paste0("B", 1:10)
core_clusters <- c("C19", "C7", "C16", "C10")

out_fig_dir <- file.path("outputs", "figures", "manuscript_figures", "Figure4_step1_dynamic_corridor_programs_v2_intermediate_focus")
out_table_dir <- file.path("outputs", "tables", "Figure4_step1_dynamic_corridor_programs_v2_intermediate_focus")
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

feature_meta_safe <- function(obj, assay = DefaultAssay(obj)) {
  out <- tryCatch(obj[[assay]]@meta.features, error = function(e) data.frame())
  if (nrow(out) > 0) out$feature_rowname <- rownames(out)
  out
}

find_feature_for_gene <- function(display_symbol, tair = NA_character_, aliases = "", features, feature_meta = data.frame()) {
  alias_vec <- unique(c(display_symbol, tair, unlist(strsplit(aliases, ";", fixed = TRUE))))
  alias_vec <- alias_vec[!is.na(alias_vec) & nzchar(alias_vec)]

  norm_features <- normalize_feature(features)
  norm_aliases <- normalize_feature(alias_vec)

  exact_idx <- which(norm_features %in% norm_aliases)
  if (length(exact_idx) > 0) {
    return(list(
      feature_used = features[exact_idx[1]],
      match_type = "feature_rowname_exact_or_suffix_normalized",
      matched_alias = alias_vec[match(norm_features[exact_idx[1]], norm_aliases)]
    ))
  }

  if (nrow(feature_meta) > 0) {
    candidate_cols <- intersect(
      c("gene", "gene_name", "symbol", "external_gene_name", "gene_symbol", "tair", "TAIR", "annotation"),
      colnames(feature_meta)
    )
    for (cc in candidate_cols) {
      vals <- feature_meta[[cc]]
      idx <- which(normalize_feature(vals) %in% norm_aliases)
      if (length(idx) > 0) {
        return(list(
          feature_used = feature_meta$feature_rowname[idx[1]],
          match_type = paste0("meta_feature_", cc),
          matched_alias = as.character(vals[idx[1]])
        ))
      }
    }
  }

  list(feature_used = NA_character_, match_type = "not_found", matched_alias = NA_character_)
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

# -------------------------------------------------------------------------
# Read inputs
# -------------------------------------------------------------------------

rds_path <- find_first_existing(rds_candidates, "Seurat object")
cell_score_path <- find_first_existing(corridor_cell_score_candidates, "Figure 3 Step 2 cell score table")

message2("Reading Seurat object: ", rds_path)
obj <- readRDS(rds_path)
assay <- DefaultAssay(obj)
expr <- get_data_matrix(obj, assay = assay)
features <- rownames(expr)
feat_meta <- feature_meta_safe(obj, assay = assay)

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
    cluster_display = factor(as.character(cluster_display), levels = core_clusters)
  ) |>
  filter(!is.na(pseudotime_bin), !is.na(cluster_display), cell %in% colnames(expr))

if (nrow(corridor_cells) == 0) {
  stop("No core corridor cells found after filtering.", call. = FALSE)
}

message2("Core corridor cells: ", nrow(corridor_cells))
message2("Core corridor clusters: ", paste(table(corridor_cells$cluster_display), collapse = ", "))

# Match cell order to expression matrix.
cells_use <- corridor_cells$cell
expr_sub <- expr[, cells_use, drop = FALSE]
corridor_cells <- corridor_cells[match(colnames(expr_sub), corridor_cells$cell), ]

# -------------------------------------------------------------------------
# Compute average expression per pseudotime bin for all expressed genes
# -------------------------------------------------------------------------

message2("Computing pseudobulk average expression per pseudotime bin...")

bin_factor <- factor(corridor_cells$pseudotime_bin, levels = pseudotime_bins)
bin_design <- Matrix::sparse.model.matrix(~ 0 + bin_factor)
colnames(bin_design) <- gsub("^bin_factor", "", colnames(bin_design))
bin_design <- bin_design[, pseudotime_bins, drop = FALSE]

bin_counts <- Matrix::colSums(bin_design)
bin_sum_expr <- expr_sub %*% bin_design
bin_avg_expr <- sweep(as.matrix(bin_sum_expr), 2, as.numeric(bin_counts), "/")
bin_avg_expr[, bin_counts == 0] <- NA_real_
colnames(bin_avg_expr) <- pseudotime_bins

min_cells_expressed <- max(min_cells_expressed_absolute, ceiling(ncol(expr_sub) * min_cells_expressed_fraction))
expressed_cells <- Matrix::rowSums(expr_sub > 0)
max_avg <- apply(bin_avg_expr, 1, max, na.rm = TRUE)
keep_gene <- expressed_cells >= min_cells_expressed & max_avg >= min_average_expression & is.finite(max_avg)

bin_avg_keep <- bin_avg_expr[keep_gene, , drop = FALSE]

message2("Expressed genes retained for dynamic screen: ", nrow(bin_avg_keep))

# -------------------------------------------------------------------------
# Identify dynamic genes and cluster into modules
# -------------------------------------------------------------------------

message2("Selecting dynamic genes with balanced peak-bin sampling...")

bin_z <- row_zscore(bin_avg_keep)
gene_sd <- apply(bin_avg_keep, 1, sd, na.rm = TRUE)
gene_range <- apply(bin_avg_keep, 1, function(x) max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
dynamic_score <- gene_sd * gene_range

gene_peak_bin <- apply(bin_z, 1, function(x) {
  if (all(is.na(x))) return(NA_character_)
  pseudotime_bins[which.max(x)]
})
gene_peak_z <- apply(bin_z, 1, function(x) {
  if (all(is.na(x))) return(NA_real_)
  max(x, na.rm = TRUE)
})

dynamic_df <- data.frame(
  feature = rownames(bin_avg_keep),
  expressed_cells = expressed_cells[rownames(bin_avg_keep)],
  max_avg_expression = max_avg[rownames(bin_avg_keep)],
  sd_bin_avg_expression = gene_sd,
  range_bin_avg_expression = gene_range,
  dynamic_score = dynamic_score,
  peak_bin = gene_peak_bin,
  peak_z = gene_peak_z,
  stringsAsFactors = FALSE
) |>
  filter(!is.na(peak_bin), is.finite(dynamic_score)) |>
  mutate(
    peak_bin = factor(peak_bin, levels = pseudotime_bins),
    peak_phase = dplyr::case_when(
      as.character(peak_bin) %in% c("B1", "B2") ~ "early",
      as.character(peak_bin) %in% intermediate_bins ~ "intermediate_B3_B7",
      TRUE ~ "late"
    )
  ) |>
  arrange(desc(dynamic_score))

# Balanced selection: take top genes within each peak bin, then cap globally.
dynamic_features_balanced <- dynamic_df |>
  group_by(peak_bin) |>
  slice_max(order_by = dynamic_score, n = top_genes_per_peak_bin, with_ties = FALSE) |>
  ungroup() |>
  arrange(desc(dynamic_score))

# If fewer than requested, add globally dynamic genes not yet selected.
if (nrow(dynamic_features_balanced) < min(top_dynamic_genes, nrow(dynamic_df))) {
  add_features <- dynamic_df |>
    filter(!feature %in% dynamic_features_balanced$feature) |>
    slice_head(n = min(top_dynamic_genes, nrow(dynamic_df)) - nrow(dynamic_features_balanced))
  dynamic_features_balanced <- bind_rows(dynamic_features_balanced, add_features)
}

dynamic_features <- dynamic_features_balanced |>
  arrange(peak_bin, desc(dynamic_score)) |>
  pull(feature) |>
  unique()

dynamic_mat <- bin_z[dynamic_features, , drop = FALSE]

n_modules <- min(n_modules_requested, max(2, floor(nrow(dynamic_mat) / 30)))
message2("Clustering ", nrow(dynamic_mat), " balanced dynamic genes into ", n_modules, " modules...")

km <- kmeans(dynamic_mat, centers = n_modules, nstart = 50, iter.max = 100)
module_raw <- paste0("raw", km$cluster)

gene_module_df <- data.frame(
  feature = rownames(dynamic_mat),
  raw_module = module_raw,
  stringsAsFactors = FALSE
)

# Order modules by peak pseudotime bin.
module_profile_raw <- as.data.frame(dynamic_mat) |>
  rownames_to_column("feature") |>
  left_join(gene_module_df, by = "feature") |>
  pivot_longer(cols = all_of(pseudotime_bins), names_to = "pseudotime_bin", values_to = "z") |>
  group_by(raw_module, pseudotime_bin) |>
  summarise(module_mean_z = mean(z, na.rm = TRUE), .groups = "drop") |>
  mutate(pseudotime_bin = factor(pseudotime_bin, levels = pseudotime_bins))

module_order <- module_profile_raw |>
  group_by(raw_module) |>
  slice_max(order_by = module_mean_z, n = 1, with_ties = FALSE) |>
  ungroup() |>
  mutate(peak_bin_index = match(as.character(pseudotime_bin), pseudotime_bins)) |>
  arrange(peak_bin_index, raw_module) |>
  pull(raw_module)

module_map <- setNames(paste0("M", seq_along(module_order)), module_order)

gene_module_df <- gene_module_df |>
  mutate(module = module_map[raw_module]) |>
  select(feature, module, raw_module) |>
  left_join(dynamic_df, by = "feature")

module_levels <- paste0("M", seq_along(module_order))
gene_module_df$module <- factor(gene_module_df$module, levels = module_levels)

module_profile <- as.data.frame(dynamic_mat) |>
  rownames_to_column("feature") |>
  left_join(gene_module_df[, c("feature", "module")], by = "feature") |>
  pivot_longer(cols = all_of(pseudotime_bins), names_to = "pseudotime_bin", values_to = "z") |>
  group_by(module, pseudotime_bin) |>
  summarise(module_mean_z = mean(z, na.rm = TRUE), .groups = "drop") |>
  mutate(
    module = factor(module, levels = module_levels),
    pseudotime_bin = factor(pseudotime_bin, levels = pseudotime_bins),
    bin_phase = dplyr::case_when(
      as.character(pseudotime_bin) %in% c("B1", "B2") ~ "early",
      as.character(pseudotime_bin) %in% intermediate_bins ~ "intermediate_B3_B7",
      TRUE ~ "late"
    )
  )

module_peak_summary <- module_profile |>
  group_by(module) |>
  slice_max(order_by = module_mean_z, n = 1, with_ties = FALSE) |>
  ungroup() |>
  transmute(
    module,
    module_peak_bin = as.character(pseudotime_bin),
    module_peak_phase = bin_phase,
    module_peak_mean_z = module_mean_z
  )

gene_module_df <- gene_module_df |>
  left_join(module_peak_summary, by = "module")

# Order genes within modules by peak bin and dynamic score.
gene_peak <- as.data.frame(dynamic_mat) |>
  rownames_to_column("feature") |>
  pivot_longer(cols = all_of(pseudotime_bins), names_to = "pseudotime_bin", values_to = "z") |>
  group_by(feature) |>
  slice_max(order_by = z, n = 1, with_ties = FALSE) |>
  ungroup() |>
  mutate(peak_bin_index = match(pseudotime_bin, pseudotime_bins)) |>
  select(feature, peak_bin = pseudotime_bin, peak_bin_index)

gene_module_df <- gene_module_df |>
  left_join(gene_peak, by = "feature") |>
  arrange(module, peak_bin_index, desc(dynamic_score))

gene_order_heatmap <- gene_module_df$feature

heatmap_df <- as.data.frame(dynamic_mat[gene_order_heatmap, , drop = FALSE]) |>
  rownames_to_column("feature") |>
  mutate(feature = factor(feature, levels = gene_order_heatmap)) |>
  pivot_longer(cols = all_of(pseudotime_bins), names_to = "pseudotime_bin", values_to = "z") |>
  left_join(gene_module_df[, c("feature", "module")], by = "feature") |>
  mutate(
    pseudotime_bin = factor(pseudotime_bin, levels = pseudotime_bins),
    module = factor(module, levels = module_levels)
  )

# -------------------------------------------------------------------------
# Module scores per cell and summaries
# -------------------------------------------------------------------------

message2("Computing module scores per cell...")

module_score_cells <- corridor_cells[, c("cell", "cluster_display", "pseudotime_bin", "corridor_UMAP_1", "corridor_UMAP_2")]
for (m in module_levels) {
  genes_m <- gene_module_df$feature[gene_module_df$module == m]
  genes_m <- intersect(genes_m, rownames(expr_sub))
  if (length(genes_m) == 0) {
    module_score_cells[[paste0(m, "_score")]] <- NA_real_
  } else {
    module_score_cells[[paste0(m, "_score")]] <- Matrix::colMeans(expr_sub[genes_m, , drop = FALSE])
  }
}

module_score_long <- module_score_cells |>
  pivot_longer(cols = ends_with("_score"), names_to = "module", values_to = "score") |>
  mutate(
    module = gsub("_score$", "", module),
    module = factor(module, levels = module_levels),
    pseudotime_bin = factor(pseudotime_bin, levels = pseudotime_bins),
    cluster_display = factor(cluster_display, levels = core_clusters)
  )

module_score_summary <- module_score_long |>
  group_by(module, pseudotime_bin, cluster_display) |>
  summarise(
    mean_score = mean(score, na.rm = TRUE),
    median_score = median(score, na.rm = TRUE),
    n_cells = n(),
    .groups = "drop"
  )

module_score_bin <- module_score_long |>
  group_by(module, pseudotime_bin) |>
  summarise(mean_score = mean(score, na.rm = TRUE), n_cells = n(), .groups = "drop") |>
  group_by(module) |>
  mutate(scaled_mean_score = as.numeric(scale(mean_score))) |>
  ungroup() |>
  mutate(
    scaled_mean_score = ifelse(is.nan(scaled_mean_score), 0, scaled_mean_score),
    module = factor(module, levels = module_levels),
    pseudotime_bin = factor(pseudotime_bin, levels = pseudotime_bins)
  )

# -------------------------------------------------------------------------
# GO enrichment per module, optional
# -------------------------------------------------------------------------

message2("Running optional GO enrichment if packages are available...")

go_all <- data.frame()
if (requireNamespace("clusterProfiler", quietly = TRUE) &&
    requireNamespace("org.At.tair.db", quietly = TRUE) &&
    requireNamespace("AnnotationDbi", quietly = TRUE)) {

  OrgDb <- org.At.tair.db::org.At.tair.db
  keytypes_available <- AnnotationDbi::keytypes(OrgDb)
  keytype_use <- if ("TAIR" %in% keytypes_available) "TAIR" else if ("ENSEMBL" %in% keytypes_available) "ENSEMBL" else keytypes_available[1]

  universe_ids <- normalize_feature(rownames(bin_avg_keep))
  universe_ids <- unique(gsub("\\.\\d+$", "", universe_ids))

  for (m in module_levels) {
    ids <- gene_module_df$feature[gene_module_df$module == m]
    ids <- unique(gsub("\\.\\d+$", "", normalize_feature(ids)))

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
        mutate(module = m, keytype = keytype_use)
      go_all <- bind_rows(go_all, go_df)
    }
  }
} else {
  message2("GO enrichment skipped: clusterProfiler/org.At.tair.db/AnnotationDbi not all available.")
}

# -------------------------------------------------------------------------
# Curated post-hoc gene progression
# -------------------------------------------------------------------------

# Primary curated panel remains the same 8-gene framework used in Figures 1-3.
# Surface/lipid genes are saved separately as an optional follow-up table/figure
# and are not included in the Step 1 main diagnostic panel.
curated_panel <- tibble::tribble(
  ~category, ~display_symbol, ~tair, ~aliases,
  "Root / regeneration competence", "WOX5", "AT3G11260", "WOX5;AT3G11260",
  "Root / regeneration competence", "PLT1", "AT3G20840", "PLT1;PLETHORA1;AIL3;AT3G20840",
  "Root / regeneration competence", "SCR",  "AT3G54220", "SCR;SCARECROW;AT3G54220",
  "Shoot-founder / acquisition", "CUC2", "AT5G53950", "CUC2;CUP-SHAPED COTYLEDON2;AT5G53950",
  "Shoot-founder / acquisition", "ESR2", "AT1G24590", "ESR2;DRNL;DORNROSCHEN-LIKE;AT1G24590",
  "SAM initiation", "WUS", "AT2G17950", "WUS;WUSCHEL;AT2G17950",
  "SAM initiation", "STM", "AT1G62360", "STM;SHOOTMERISTLESS;SHOOTMERISTEMLESS;AT1G62360",
  "SAM initiation", "CLV3", "AT2G27250", "CLV3;CLAVATA3;AT2G27250"
)

surface_lipid_panel <- tibble::tribble(
  ~category, ~display_symbol, ~tair, ~aliases,
  "Surface / lipid remodeling", "ATML1", "AT4G21750", "ATML1;ARABIDOPSIS THALIANA MERISTEM L1;AT4G21750",
  "Surface / lipid remodeling", "PDF2", "AT4G04890", "PDF2;PROTODERMAL FACTOR2;AT4G04890",
  "Surface / lipid remodeling", "FAR2", "AT3G11980", "FAR2;FATTY ACYL-COA REDUCTASE2;AT3G11980",
  "Surface / lipid remodeling", "LACS1", "AT2G47240", "LACS1;LONG-CHAIN ACYL-COA SYNTHETASE1;AT2G47240",
  "Surface / lipid remodeling", "ABCG12", "AT1G15520", "ABCG12;CER5;WBC12;AT1G15520"
)

feature_mapping_curated <- curated_panel |>
  rowwise() |>
  mutate(
    tmp = list(find_feature_for_gene(display_symbol, tair, aliases, features, feat_meta)),
    feature_used = tmp$feature_used,
    match_type = tmp$match_type,
    matched_alias = tmp$matched_alias,
    available = !is.na(feature_used)
  ) |>
  ungroup() |>
  select(-tmp)

curated_rows <- list()
k <- 1
for (i in seq_len(nrow(feature_mapping_curated))) {
  g <- feature_mapping_curated[i, ]
  for (b in pseudotime_bins) {
    cells_b <- which(corridor_cells$pseudotime_bin == b)
    if (!g$available || length(cells_b) == 0) {
      curated_rows[[k]] <- data.frame(
        category = g$category,
        display_symbol = g$display_symbol,
        feature_used = ifelse(g$available, g$feature_used, NA_character_),
        pseudotime_bin = b,
        n_cells = length(cells_b),
        mean_expression = NA_real_,
        pct_expressing = NA_real_,
        stringsAsFactors = FALSE
      )
    } else {
      vals <- as.numeric(expr_sub[g$feature_used, cells_b, drop = TRUE])
      curated_rows[[k]] <- data.frame(
        category = g$category,
        display_symbol = g$display_symbol,
        feature_used = g$feature_used,
        pseudotime_bin = b,
        n_cells = length(cells_b),
        mean_expression = mean(vals, na.rm = TRUE),
        pct_expressing = mean(vals > 0, na.rm = TRUE) * 100,
        stringsAsFactors = FALSE
      )
    }
    k <- k + 1
  }
}

curated_progression <- bind_rows(curated_rows) |>
  group_by(display_symbol) |>
  mutate(scaled_mean_expression = as.numeric(scale(mean_expression))) |>
  ungroup() |>
  mutate(scaled_mean_expression = ifelse(is.nan(scaled_mean_expression), 0, scaled_mean_expression))

# Optional surface/lipid follow-up progression saved separately.
feature_mapping_surface <- surface_lipid_panel |>
  rowwise() |>
  mutate(
    tmp = list(find_feature_for_gene(display_symbol, tair, aliases, features, feat_meta)),
    feature_used = tmp$feature_used,
    match_type = tmp$match_type,
    matched_alias = tmp$matched_alias,
    available = !is.na(feature_used)
  ) |>
  ungroup() |>
  select(-tmp)

surface_rows <- list()
k <- 1
for (i in seq_len(nrow(feature_mapping_surface))) {
  g <- feature_mapping_surface[i, ]
  for (b in pseudotime_bins) {
    cells_b <- which(corridor_cells$pseudotime_bin == b)
    if (!g$available || length(cells_b) == 0) {
      surface_rows[[k]] <- data.frame(
        category = g$category,
        display_symbol = g$display_symbol,
        feature_used = ifelse(g$available, g$feature_used, NA_character_),
        pseudotime_bin = b,
        n_cells = length(cells_b),
        mean_expression = NA_real_,
        pct_expressing = NA_real_,
        stringsAsFactors = FALSE
      )
    } else {
      vals <- as.numeric(expr_sub[g$feature_used, cells_b, drop = TRUE])
      surface_rows[[k]] <- data.frame(
        category = g$category,
        display_symbol = g$display_symbol,
        feature_used = g$feature_used,
        pseudotime_bin = b,
        n_cells = length(cells_b),
        mean_expression = mean(vals, na.rm = TRUE),
        pct_expressing = mean(vals > 0, na.rm = TRUE) * 100,
        stringsAsFactors = FALSE
      )
    }
    k <- k + 1
  }
}
surface_lipid_progression <- bind_rows(surface_rows) |>
  group_by(display_symbol) |>
  mutate(scaled_mean_expression = as.numeric(scale(mean_expression))) |>
  ungroup() |>
  mutate(scaled_mean_expression = ifelse(is.nan(scaled_mean_expression), 0, scaled_mean_expression))


# -------------------------------------------------------------------------
# Figures
# -------------------------------------------------------------------------

message2("Generating diagnostic figures...")

# A. Dynamic gene module heatmap
p_heat <- ggplot(heatmap_df, aes(x = pseudotime_bin, y = feature, fill = z)) +
  geom_raster() +
  facet_grid(module ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0,
                       limits = c(-2.5, 2.5), oob = scales::squish) +
  labs(
    title = "Figure 4 Step 1A  Dynamic gene modules along the C19-to-C10 corridor",
    x = "pseudotime bins from C19_s0 to C10 side",
    y = NULL,
    fill = "row z-score"
  ) +
  base_theme(base_size = 7.2) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

# B. Module profile lines
intermediate_shade <- data.frame(
  xmin = 2.5,
  xmax = 7.5,
  ymin = -Inf,
  ymax = Inf
)

p_lines <- ggplot(module_profile, aes(x = pseudotime_bin, y = module_mean_z, group = module, color = module)) +
  annotate("rect", xmin = 2.5, xmax = 7.5, ymin = -Inf, ymax = Inf,
           fill = "grey90", alpha = 0.45) +
  geom_hline(yintercept = 0, color = "grey85", linewidth = 0.25) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  labs(
    title = "Figure 4 Step 1B  Module activity profiles",
    x = "pseudotime bins from C19_s0 to C10 side",
    y = "mean module z-score",
    color = "module"
  ) +
  base_theme()

# C. Module activity by cluster and bin
module_cluster_summary <- module_score_summary |>
  group_by(module, cluster_display) |>
  summarise(mean_score = mean(mean_score, na.rm = TRUE), .groups = "drop") |>
  group_by(module) |>
  mutate(scaled_score = as.numeric(scale(mean_score))) |>
  ungroup() |>
  mutate(scaled_score = ifelse(is.nan(scaled_score), 0, scaled_score))

p_cluster <- ggplot(module_cluster_summary,
                    aes(x = cluster_display, y = module, fill = scaled_score)) +
  geom_tile(color = "white", linewidth = 0.2) +
  scale_fill_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(
    title = "Figure 4 Step 1C  Module activity by corridor cluster",
    x = "cluster",
    y = "module",
    fill = "scaled\nscore"
  ) +
  base_theme()

# D. Module scores on corridor UMAP for top selected modules
# Show all modules as facets; useful diagnostic.
module_score_umap <- module_score_long |>
  mutate(module = factor(module, levels = module_levels))

p_umap <- ggplot(module_score_umap,
                 aes(x = corridor_UMAP_1, y = corridor_UMAP_2, color = score)) +
  geom_point(size = 0.08, alpha = 0.85) +
  facet_wrap(~module, ncol = 3) +
  scale_color_viridis_c(option = "magma") +
  coord_equal() +
  labs(
    title = "Figure 4 Step 1D  Module scores projected on the focused corridor",
    x = "corridor UMAP_1",
    y = "corridor UMAP_2",
    color = "score"
  ) +
  base_theme(base_size = 7.0)

# E. GO dotplot if available. Modules without significant GO terms are kept
# in a status table instead of silently disappearing.
go_module_status <- tibble(module = factor(module_levels, levels = module_levels)) |>
  left_join(module_peak_summary, by = "module") |>
  mutate(
    n_module_genes = as.integer(table(gene_module_df$module)[as.character(module)]),
    n_module_genes = ifelse(is.na(n_module_genes), 0L, n_module_genes)
  )

if (nrow(go_all) > 0) {
  go_term_counts <- go_all |>
    count(module, name = "n_GO_terms")
  go_module_status <- go_module_status |>
    left_join(go_term_counts, by = "module") |>
    mutate(n_GO_terms = ifelse(is.na(n_GO_terms), 0L, n_GO_terms))

  go_top <- go_all |>
    group_by(module) |>
    arrange(p.adjust, .by_group = TRUE) |>
    slice_head(n = 5) |>
    ungroup() |>
    mutate(
      Description = stringr::str_trunc(Description, 55),
      Description = factor(Description, levels = rev(unique(Description))),
      module = factor(module, levels = module_levels),
      neg_log10_padj = -log10(p.adjust)
    )

  p_go <- ggplot(go_top,
                 aes(x = module, y = Description, size = Count, color = neg_log10_padj)) +
    geom_point(alpha = 0.9) +
    scale_color_viridis_c(option = "plasma") +
    labs(
      title = "Figure 4 Step 1E  GO enrichment of dynamic modules",
      subtitle = "Modules with no significant terms are reported in the source table",
      x = "module",
      y = NULL,
      color = "-log10\nFDR",
      size = "genes"
    ) +
    base_theme(base_size = 7.0)
} else {
  go_module_status <- go_module_status |>
    mutate(n_GO_terms = 0L)

  p_go <- ggplot() +
    annotate("text", x = 0, y = 0, label = "GO enrichment skipped\nInstall clusterProfiler and org.At.tair.db to enable this panel.",
             family = figure_font, size = 4) +
    theme_void(base_family = figure_font) +
    labs(title = "Figure 4 Step 1E  GO enrichment of dynamic modules")
}

# G. Intermediate-focused GO terms for B3-B7 modules.
intermediate_modules <- module_peak_summary |>
  filter(module_peak_bin %in% intermediate_bins) |>
  pull(module) |>
  as.character()

if (nrow(go_all) > 0 && length(intermediate_modules) > 0) {
  go_intermediate_top <- go_all |>
    filter(module %in% intermediate_modules) |>
    group_by(module) |>
    arrange(p.adjust, .by_group = TRUE) |>
    slice_head(n = 5) |>
    ungroup() |>
    mutate(
      Description = stringr::str_trunc(Description, 55),
      Description = factor(Description, levels = rev(unique(Description))),
      module = factor(module, levels = module_levels),
      neg_log10_padj = -log10(p.adjust)
    )

  if (nrow(go_intermediate_top) > 0) {
    p_go_intermediate <- ggplot(go_intermediate_top,
                                aes(x = module, y = Description, size = Count, color = neg_log10_padj)) +
      geom_point(alpha = 0.9) +
      scale_color_viridis_c(option = "plasma") +
      labs(
        title = "Figure 4 Step 1G  Intermediate-module GO terms",
        subtitle = paste0("Modules peaking in B3-B7: ", paste(intermediate_modules, collapse = ", ")),
        x = "intermediate module",
        y = NULL,
        color = "-log10\nFDR",
        size = "genes"
      ) +
      base_theme(base_size = 7.0)
  } else {
    p_go_intermediate <- ggplot() +
      annotate("text", x = 0, y = 0,
               label = paste0("Intermediate modules: ", paste(intermediate_modules, collapse = ", "),
                              "\nNo significant GO terms passed thresholds."),
               family = figure_font, size = 4) +
      theme_void(base_family = figure_font) +
      labs(title = "Figure 4 Step 1G  Intermediate-module GO terms")
  }
} else {
  p_go_intermediate <- ggplot() +
    annotate("text", x = 0, y = 0,
             label = "No GO terms available for B3-B7 intermediate modules.",
             family = figure_font, size = 4) +
    theme_void(base_family = figure_font) +
    labs(title = "Figure 4 Step 1G  Intermediate-module GO terms")
}

# F. Curated gene progression
curated_levels <- c("Root / regeneration competence", "Shoot-founder / acquisition",
                    "SAM initiation")
curated_gene_levels <- rev(curated_panel$display_symbol)

curated_plot_df <- curated_progression |>
  mutate(
    category = factor(category, levels = curated_levels),
    display_symbol = factor(display_symbol, levels = curated_gene_levels),
    pseudotime_bin = factor(pseudotime_bin, levels = pseudotime_bins)
  )

p_curated <- ggplot(curated_plot_df,
                    aes(x = pseudotime_bin, y = display_symbol,
                        size = pct_expressing, color = scaled_mean_expression)) +
  geom_point(alpha = 0.92) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(range = c(0.2, 4.5), limits = c(0, NA)) +
  scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(
    title = "Figure 4 Step 1F  8-gene post-hoc marker progression",
    x = "pseudotime bins from C19_s0 to C10 side",
    y = NULL,
    size = "% expressing",
    color = "scaled mean\nexpression"
  ) +
  base_theme(base_size = 7.2) +
  theme(strip.text.y = element_text(angle = 0, face = "bold"))

surface_plot_df <- surface_lipid_progression |>
  mutate(
    category = factor(category, levels = "Surface / lipid remodeling"),
    display_symbol = factor(display_symbol, levels = rev(surface_lipid_panel$display_symbol)),
    pseudotime_bin = factor(pseudotime_bin, levels = pseudotime_bins)
  )

p_surface_optional <- ggplot(surface_plot_df,
                             aes(x = pseudotime_bin, y = display_symbol,
                                 size = pct_expressing, color = scaled_mean_expression)) +
  geom_point(alpha = 0.92) +
  scale_size_continuous(range = c(0.2, 4.5), limits = c(0, NA)) +
  scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(
    title = "Optional follow-up: surface/lipid marker progression",
    x = "pseudotime bins from C19_s0 to C10 side",
    y = NULL,
    size = "% expressing",
    color = "scaled mean\nexpression"
  ) +
  base_theme(base_size = 7.2)

# Save plots
manifest <- list()
manifest[[1]] <- save_plot(p_heat, "Fig4_step1A_dynamic_gene_module_heatmap", 6.5, 8.5)
manifest[[2]] <- save_plot(p_lines, "Fig4_step1B_module_activity_profiles", 6.2, 3.4)
manifest[[3]] <- save_plot(p_cluster, "Fig4_step1C_module_activity_by_cluster", 4.6, 3.4)
manifest[[4]] <- save_plot(p_umap, "Fig4_step1D_module_scores_corridor_umap", 7.2, 5.6)
manifest[[5]] <- save_plot(p_go, "Fig4_step1E_GO_enrichment_dotplot", 7.2, 4.8)
manifest[[6]] <- save_plot(p_curated, "Fig4_step1F_8gene_marker_progression", 6.5, 5.2)
manifest[[7]] <- save_plot(p_go_intermediate, "Fig4_step1G_intermediate_module_GO_terms", 7.2, 4.8)
manifest[[8]] <- save_plot(p_surface_optional, "Fig4_step1_optional_surface_lipid_marker_progression", 5.8, 3.8)

fig4_step1_composite <- (p_heat | (p_lines / p_cluster)) / (p_umap | p_go) / (p_curated | p_go_intermediate) +
  plot_layout(heights = c(1.25, 0.9, 0.85)) +
  plot_annotation(
    title = "Figure 4 Step 1 v2. Intermediate-focused dynamic molecular programs along the C19-to-C10 transition corridor",
    theme = theme(plot.title = element_text(face = "bold", size = 12, family = figure_font))
  )

manifest[[9]] <- save_plot(fig4_step1_composite, "Figure4_step1_v2_intermediate_focus_diagnostic", 13.5, 16.0)

# -------------------------------------------------------------------------
# Save tables
# -------------------------------------------------------------------------

message2("Saving source tables...")

write.csv(dynamic_df,
          file.path(out_table_dir, "Fig4_step1_all_expressed_genes_dynamic_scores.csv"),
          row.names = FALSE)

write.csv(gene_module_df,
          file.path(out_table_dir, "Fig4_step1_dynamic_gene_modules.csv"),
          row.names = FALSE)

write.csv(module_profile,
          file.path(out_table_dir, "Fig4_step1_module_profiles_by_pseudotime_bin.csv"),
          row.names = FALSE)

write.csv(module_score_cells,
          file.path(out_table_dir, "Fig4_step1_module_scores_per_cell.csv"),
          row.names = FALSE)

write.csv(module_score_summary,
          file.path(out_table_dir, "Fig4_step1_module_scores_by_bin_and_cluster.csv"),
          row.names = FALSE)

write.csv(module_cluster_summary,
          file.path(out_table_dir, "Fig4_step1_module_scores_by_cluster.csv"),
          row.names = FALSE)

write.csv(go_all,
          file.path(out_table_dir, "Fig4_step1_GO_enrichment_by_module.csv"),
          row.names = FALSE)

write.csv(go_module_status,
          file.path(out_table_dir, "Fig4_step1_GO_module_status.csv"),
          row.names = FALSE)

write.csv(
  if (exists("go_intermediate_top")) go_intermediate_top else data.frame(),
  file.path(out_table_dir, "Fig4_step1_intermediate_module_GO_terms.csv"),
  row.names = FALSE
)

write.csv(feature_mapping_curated,
          file.path(out_table_dir, "Fig4_step1_curated_gene_feature_mapping.csv"),
          row.names = FALSE)

write.csv(curated_progression,
          file.path(out_table_dir, "Fig4_step1_8gene_marker_progression.csv"),
          row.names = FALSE)

write.csv(feature_mapping_surface,
          file.path(out_table_dir, "Fig4_step1_optional_surface_lipid_feature_mapping.csv"),
          row.names = FALSE)

write.csv(surface_lipid_progression,
          file.path(out_table_dir, "Fig4_step1_optional_surface_lipid_marker_progression.csv"),
          row.names = FALSE)

write.csv(bind_rows(manifest),
          file.path(out_table_dir, "Fig4_step1_figure_manifest.csv"),
          row.names = FALSE)

run_summary <- data.frame(
  item = c(
    "input_seurat_object",
    "input_corridor_cells",
    "corridor_space",
    "n_corridor_cells",
    "n_expressed_genes_screened",
    "n_dynamic_genes_selected",
    "n_modules",
    "top_dynamic_genes",
    "top_genes_per_peak_bin",
    "intermediate_bins",
    "module_definition",
    "GO_enrichment",
    "guardrail"
  ),
  value = c(
    rds_path,
    cell_score_path,
    corridor_space_use,
    nrow(corridor_cells),
    nrow(bin_avg_keep),
    length(dynamic_features),
    length(module_levels),
    top_dynamic_genes,
    top_genes_per_peak_bin,
    paste(intermediate_bins, collapse = ", "),
    "k-means clustering of row-z-scored pseudobulk expression across B1-B10 after balanced peak-bin gene selection",
    ifelse(nrow(go_all) > 0, "completed", "skipped because optional packages were unavailable or no terms passed thresholds"),
    "No reclustering; 8-gene markers are post-hoc overlays only; surface/lipid genes are saved only as optional follow-up."
  )
)

write.csv(run_summary,
          file.path(out_table_dir, "Fig4_step1_run_summary.csv"),
          row.names = FALSE)

message2("Done.")
message2("Main diagnostic figure:")
message2("  ", file.path(out_fig_dir, "Figure4_step1_v2_intermediate_focus_diagnostic.pdf"))
message2("Key tables:")
message2("  ", file.path(out_table_dir, "Fig4_step1_dynamic_gene_modules.csv"))
message2("  ", file.path(out_table_dir, "Fig4_step1_GO_enrichment_by_module.csv"))
message2("  ", file.path(out_table_dir, "Fig4_step1_8gene_marker_progression.csv"))
