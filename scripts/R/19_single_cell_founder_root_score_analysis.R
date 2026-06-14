#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(AnnotationDbi)
  library(org.At.tair.db)
})

input_rds <- "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"
out_tab <- "outputs/tables"
out_fig <- "outputs/figures"
out_proc <- "data/processed"

dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_proc, recursive = TRUE, showWarnings = FALSE)

message("Reading object: ", input_rds)
obj <- readRDS(input_rds)

DefaultAssay(obj) <- "SCT"
Idents(obj) <- "seurat_clusters"

if (!"timepoint" %in% colnames(obj@meta.data)) {
  obj$timepoint <- obj@meta.data$origin
}
if (!"sample_id" %in% colnames(obj@meta.data)) {
  obj$sample_id <- obj@meta.data$orig.ident
}

# ------------------------------------------------------------------
# V3.0 single-cell root-competence vs shoot-founder scoring
# ATML1 and MYB31 deliberately excluded.
# ------------------------------------------------------------------

gene_panel <- data.frame(
  symbol = c(
    # Root-primordium-like competence score
    "WOX11", "WOX5",
    "LBD16", "LBD17", "LBD29",
    "PLT1", "PLT2", "PLT3", "PLT5", "PLT7",
    "SCR", "SHR",

    # Shoot-founder-like score
    "WUS", "STM", "CLV3",
    "CUC1", "CUC2", "CUC3",
    "ESR1", "DRN", "ARR12",

    # Optional context scores
    "ARR1", "ARR10",
    "WOX13", "ARR16", "ARR5", "ARR7", "TCP3", "TCP4"
  ),
  module = c(
    rep("root_competence", 12),
    rep("shoot_founder", 9),
    rep("cytokinin_context", 2),
    rep("negative_context", 6)
  ),
  stringsAsFactors = FALSE
) |>
  dplyr::distinct(symbol, .keep_all = TRUE)

write.csv(gene_panel,
          file.path(out_tab, "v3_0_score_gene_panel.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 1. Map symbols to feature names
# ------------------------------------------------------------------
symbol_to_tair <- function(symbols) {
  AnnotationDbi::mapIds(
    x = org.At.tair.db,
    keys = symbols,
    keytype = "SYMBOL",
    column = "TAIR",
    multiVals = "first"
  )
}

mapped_tair <- symbol_to_tair(gene_panel$symbol)

map_df <- data.frame(
  symbol = names(mapped_tair),
  tair = unname(mapped_tair),
  stringsAsFactors = FALSE
)

gene_table <- gene_panel |>
  dplyr::left_join(map_df, by = "symbol")

features <- rownames(obj)

gene_table <- gene_table |>
  dplyr::mutate(
    available_by_symbol = symbol %in% features,
    available_by_tair = tair %in% features,
    feature_used = dplyr::case_when(
      available_by_symbol ~ symbol,
      available_by_tair ~ tair,
      TRUE ~ NA_character_
    ),
    available = !is.na(feature_used)
  )

write.csv(gene_table,
          file.path(out_tab, "v3_0_score_gene_mapping.csv"),
          row.names = FALSE)

available_genes <- gene_table |>
  dplyr::filter(available) |>
  dplyr::distinct(symbol, module, feature_used, .keep_all = TRUE)

missing_genes <- gene_table |>
  dplyr::filter(!available) |>
  dplyr::distinct(symbol, module, tair)

write.csv(available_genes,
          file.path(out_tab, "v3_0_score_genes_available.csv"),
          row.names = FALSE)

write.csv(missing_genes,
          file.path(out_tab, "v3_0_score_genes_missing.csv"),
          row.names = FALSE)

message("Available genes: ", nrow(available_genes))
message("Missing genes: ", nrow(missing_genes))

# ------------------------------------------------------------------
# 2. Compute single-cell scores
# ------------------------------------------------------------------
expr_mat <- GetAssayData(obj, assay = "SCT", layer = "data")

score_module <- function(module_name) {
  genes <- available_genes |>
    dplyr::filter(module == module_name) |>
    dplyr::pull(feature_used) |>
    unique()
  genes <- genes[genes %in% rownames(expr_mat)]

  if (length(genes) == 0) {
    return(rep(NA_real_, ncol(expr_mat)))
  }

  colMeans(as.matrix(expr_mat[genes, , drop = FALSE]))
}

root_score <- score_module("root_competence")
founder_score <- score_module("shoot_founder")
cytokinin_score <- score_module("cytokinin_context")
negative_score <- score_module("negative_context")

zscore <- function(x) {
  as.numeric(scale(x))
}

obj$root_competence_score <- root_score
obj$shoot_founder_score <- founder_score
obj$cytokinin_context_score <- cytokinin_score
obj$negative_context_score <- negative_score

obj$root_competence_z <- zscore(root_score)
obj$shoot_founder_z <- zscore(founder_score)
obj$cytokinin_context_z <- zscore(cytokinin_score)
obj$negative_context_z <- zscore(negative_score)

obj$root_to_shoot_switch_score <- obj$shoot_founder_z - obj$root_competence_z
obj$net_founder_score <- obj$shoot_founder_z - obj$negative_context_z

# Founder-high definitions
founder_q95 <- quantile(obj$shoot_founder_score, 0.95, na.rm = TRUE)
founder_q99 <- quantile(obj$shoot_founder_score, 0.99, na.rm = TRUE)
switch_q95 <- quantile(obj$root_to_shoot_switch_score, 0.95, na.rm = TRUE)

obj$founder_top5pct <- obj$shoot_founder_score >= founder_q95
obj$founder_top1pct <- obj$shoot_founder_score >= founder_q99
obj$switch_top5pct <- obj$root_to_shoot_switch_score >= switch_q95
obj$founder_high_switch_positive <- obj$founder_top5pct & obj$root_to_shoot_switch_score > 0

# Save object with scores
saveRDS(obj, file.path(out_proc, "AT_Shoot_rege_with_V3_founder_scores.rds"))

# ------------------------------------------------------------------
# 3. Export single-cell score table
# ------------------------------------------------------------------
score_df <- obj@meta.data |>
  dplyr::mutate(
    cell = rownames(obj@meta.data),
    cluster = paste0("cl", as.character(seurat_clusters))
  ) |>
  dplyr::select(
    cell, cluster, timepoint, sample_id,
    celltype, celltype_v2,
    root_competence_score, shoot_founder_score,
    cytokinin_context_score, negative_context_score,
    root_competence_z, shoot_founder_z,
    cytokinin_context_z, negative_context_z,
    root_to_shoot_switch_score, net_founder_score,
    founder_top5pct, founder_top1pct,
    switch_top5pct, founder_high_switch_positive
  )

write.csv(score_df,
          file.path(out_tab, "v3_0_single_cell_founder_root_scores.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 4. Summary by cluster, timepoint, sample
# ------------------------------------------------------------------
summary_by_cluster <- score_df |>
  dplyr::group_by(cluster) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    mean_root_competence = mean(root_competence_score, na.rm = TRUE),
    mean_shoot_founder = mean(shoot_founder_score, na.rm = TRUE),
    mean_switch_score = mean(root_to_shoot_switch_score, na.rm = TRUE),
    mean_net_founder = mean(net_founder_score, na.rm = TRUE),
    pct_founder_top5pct = mean(founder_top5pct, na.rm = TRUE) * 100,
    pct_founder_top1pct = mean(founder_top1pct, na.rm = TRUE) * 100,
    pct_switch_top5pct = mean(switch_top5pct, na.rm = TRUE) * 100,
    pct_founder_high_switch_positive = mean(founder_high_switch_positive, na.rm = TRUE) * 100,
    .groups = "drop"
  ) |>
  dplyr::arrange(desc(pct_founder_high_switch_positive), desc(mean_shoot_founder))

write.csv(summary_by_cluster,
          file.path(out_tab, "v3_0_score_summary_by_cluster.csv"),
          row.names = FALSE)

summary_by_timepoint <- score_df |>
  dplyr::group_by(timepoint) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    mean_root_competence = mean(root_competence_score, na.rm = TRUE),
    mean_shoot_founder = mean(shoot_founder_score, na.rm = TRUE),
    mean_switch_score = mean(root_to_shoot_switch_score, na.rm = TRUE),
    pct_founder_top5pct = mean(founder_top5pct, na.rm = TRUE) * 100,
    pct_founder_top1pct = mean(founder_top1pct, na.rm = TRUE) * 100,
    pct_founder_high_switch_positive = mean(founder_high_switch_positive, na.rm = TRUE) * 100,
    .groups = "drop"
  )

write.csv(summary_by_timepoint,
          file.path(out_tab, "v3_0_score_summary_by_timepoint.csv"),
          row.names = FALSE)

summary_by_sample <- score_df |>
  dplyr::group_by(sample_id, timepoint) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    mean_root_competence = mean(root_competence_score, na.rm = TRUE),
    mean_shoot_founder = mean(shoot_founder_score, na.rm = TRUE),
    mean_switch_score = mean(root_to_shoot_switch_score, na.rm = TRUE),
    pct_founder_top5pct = mean(founder_top5pct, na.rm = TRUE) * 100,
    pct_founder_high_switch_positive = mean(founder_high_switch_positive, na.rm = TRUE) * 100,
    .groups = "drop"
  )

write.csv(summary_by_sample,
          file.path(out_tab, "v3_0_score_summary_by_sample.csv"),
          row.names = FALSE)

# Export founder-high cells
founder_high_cells <- score_df |>
  dplyr::filter(founder_high_switch_positive)

write.csv(founder_high_cells,
          file.path(out_tab, "v3_0_founder_high_switch_positive_cells.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 5. Average expression of score genes by top clusters
# ------------------------------------------------------------------
top_clusters <- summary_by_cluster |>
  dplyr::slice_head(n = 12) |>
  dplyr::pull(cluster)

top_cluster_ids <- gsub("^cl", "", top_clusters)

obj_top <- subset(obj, idents = top_cluster_ids)
Idents(obj_top) <- "seurat_clusters"

avg <- AverageExpression(
  obj_top,
  assays = "SCT",
  features = unique(available_genes$feature_used),
  group.by = "seurat_clusters",
  layer = "data",
  return.seurat = FALSE
)$SCT

colnames(avg) <- gsub("^g", "", colnames(avg))
colnames(avg) <- paste0("cl", colnames(avg))

feature_to_symbol <- available_genes |>
  dplyr::select(feature_used, symbol, module) |>
  dplyr::distinct()

avg_df <- as.data.frame(avg)
avg_df$feature_used <- rownames(avg_df)
avg_df <- avg_df |>
  dplyr::left_join(feature_to_symbol, by = "feature_used") |>
  dplyr::relocate(symbol, module, feature_used)

write.csv(avg_df,
          file.path(out_tab, "v3_0_score_gene_expression_top_clusters.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 6. Figures
# ------------------------------------------------------------------
# Scatter root vs founder scores
p_scatter <- ggplot(score_df, aes(x = root_competence_z, y = shoot_founder_z, color = cluster)) +
  geom_point(size = 0.25, alpha = 0.35) +
  theme_bw(base_size = 12) +
  labs(title = "Single-cell root competence vs shoot founder scores",
       x = "Root competence z-score",
       y = "Shoot founder z-score",
       color = "Cluster") +
  theme(legend.position = "none")

ggsave(file.path(out_fig, "v3_0_root_vs_founder_score_scatter.pdf"),
       p_scatter, width = 7, height = 6)

# Ranked clusters
p_rank <- summary_by_cluster |>
  dplyr::mutate(cluster = factor(cluster, levels = rev(cluster))) |>
  ggplot(aes(x = cluster, y = pct_founder_high_switch_positive)) +
  geom_col() +
  coord_flip() +
  theme_bw(base_size = 12) +
  labs(title = "Founder-high / switch-positive cells by cluster",
       x = "Cluster",
       y = "% cells")

ggsave(file.path(out_fig, "v3_0_founder_high_switch_positive_by_cluster.pdf"),
       p_rank, width = 7, height = 8)

# Timecourse
p_time <- ggplot(summary_by_timepoint, aes(x = timepoint, y = pct_founder_high_switch_positive, group = 1)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  theme_bw(base_size = 12) +
  labs(title = "Founder-high / switch-positive cells over time",
       x = "Timepoint",
       y = "% cells")

ggsave(file.path(out_fig, "v3_0_founder_high_switch_positive_over_time.pdf"),
       p_time, width = 7, height = 5)

# UMAP score feature plots
pdf(file.path(out_fig, "v3_0_score_featureplots_umap.pdf"), width = 12, height = 8)
print(
  FeaturePlot(
    obj,
    features = c("root_competence_score", "shoot_founder_score",
                 "root_to_shoot_switch_score", "net_founder_score"),
    reduction = "umap",
    ncol = 2
  )
)
dev.off()

# UMAP status
pdf(file.path(out_fig, "v3_0_founder_high_switch_status_umap.pdf"), width = 7, height = 6)
print(
  DimPlot(obj, reduction = "umap", group.by = "founder_high_switch_positive") +
    ggtitle("Founder-high / switch-positive cells")
)
dev.off()

# Heatmap of score gene expression in top clusters
mat <- as.matrix(avg)
mat_z <- t(scale(t(mat)))
mat_z[is.na(mat_z)] <- 0

symbol_labels <- feature_to_symbol$symbol[match(rownames(mat_z), feature_to_symbol$feature_used)]
rownames(mat_z) <- ifelse(is.na(symbol_labels), rownames(mat_z), symbol_labels)

row_anno <- feature_to_symbol |>
  dplyr::filter(feature_used %in% rownames(avg)) |>
  dplyr::distinct(feature_used, symbol, module)

rownames(row_anno) <- row_anno$symbol
row_anno <- row_anno[rownames(mat_z), "module", drop = FALSE]

pdf(file.path(out_fig, "v3_0_score_gene_heatmap_top_clusters.pdf"),
    width = 10, height = max(7, nrow(mat_z) * 0.25))
pheatmap(
  mat_z,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_row = row_anno,
  main = "Score gene expression in top founder-like clusters"
)
dev.off()

message("Done.")
message("Main outputs:")
message("  outputs/tables/v3_0_single_cell_founder_root_scores.csv")
message("  outputs/tables/v3_0_score_summary_by_cluster.csv")
message("  outputs/tables/v3_0_score_summary_by_timepoint.csv")
message("  outputs/tables/v3_0_founder_high_switch_positive_cells.csv")
message("Figures:")
message("  outputs/figures/v3_0_root_vs_founder_score_scatter.pdf")
message("  outputs/figures/v3_0_founder_high_switch_positive_by_cluster.pdf")
message("  outputs/figures/v3_0_founder_high_switch_positive_over_time.pdf")
message("  outputs/figures/v3_0_score_featureplots_umap.pdf")
