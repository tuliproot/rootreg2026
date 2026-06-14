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

dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

message("Reading object: ", input_rds)
obj <- readRDS(input_rds)

DefaultAssay(obj) <- "SCT"
Idents(obj) <- "seurat_clusters"

if (!"timepoint" %in% colnames(obj@meta.data)) {
  obj$timepoint <- obj@meta.data$origin
}

# ------------------------------------------------------------
# 1. Curated shoot-identity / shoot-commitment search panel
#    ATML1 and MYB31 deliberately excluded.
# ------------------------------------------------------------
shoot_panel <- data.frame(
  symbol = c(
    # SAM / shoot identity
    "WUS", "STM", "CLV3", "CLV1", "CLV2",
    "CUC1", "CUC2", "CUC3",
    "REV", "PHB", "PHV", "KAN1", "KAN2",

    # Cytokinin-to-WUS / shoot regeneration
    "ARR1", "ARR10", "ARR12",
    "ESR1", "DRN", "ESR2",

    # Organ boundary / early shoot patterning
    "LAS", "RAX1", "RAX2", "RAX3",
    "AS1", "AS2",

    # Negative/repressive context
    "WOX13", "ARR16", "ARR5", "ARR7", "TCP3", "TCP4"
  ),
  group = c(
    rep("SAM_identity", 13),
    rep("shoot_regeneration_activation", 6),
    rep("boundary_axillary_patterning", 6),
    rep("negative_regulators", 6)
  ),
  stringsAsFactors = FALSE
) |>
  dplyr::distinct(symbol, .keep_all = TRUE)

write.csv(shoot_panel,
          file.path(out_tab, "v2_4_shoot_identity_search_gene_panel.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# 2. Map symbols to feature names
# ------------------------------------------------------------
symbol_to_tair <- function(symbols) {
  AnnotationDbi::mapIds(
    x = org.At.tair.db,
    keys = symbols,
    keytype = "SYMBOL",
    column = "TAIR",
    multiVals = "first"
  )
}

mapped_tair <- symbol_to_tair(shoot_panel$symbol)

map_df <- data.frame(
  symbol = names(mapped_tair),
  tair = unname(mapped_tair),
  stringsAsFactors = FALSE
)

gene_table <- shoot_panel |>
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
          file.path(out_tab, "v2_4_shoot_identity_gene_mapping.csv"),
          row.names = FALSE)

available_genes <- gene_table |>
  dplyr::filter(available) |>
  dplyr::distinct(symbol, group, feature_used, .keep_all = TRUE)

missing_genes <- gene_table |>
  dplyr::filter(!available) |>
  dplyr::distinct(symbol, group, tair)

write.csv(available_genes,
          file.path(out_tab, "v2_4_shoot_identity_genes_available.csv"),
          row.names = FALSE)

write.csv(missing_genes,
          file.path(out_tab, "v2_4_shoot_identity_genes_missing.csv"),
          row.names = FALSE)

message("Available shoot genes: ", nrow(available_genes))
message("Missing shoot genes: ", nrow(missing_genes))

if (nrow(available_genes) == 0) {
  stop("No shoot-identity genes found in object.")
}

features_use <- unique(available_genes$feature_used)

# ------------------------------------------------------------
# 3. Average expression across all clusters
# ------------------------------------------------------------
avg <- AverageExpression(
  obj,
  assays = "SCT",
  features = features_use,
  group.by = "seurat_clusters",
  slot = "data",
  return.seurat = FALSE
)$SCT

colnames(avg) <- gsub("^g", "", colnames(avg))
cluster_order <- sort(as.numeric(colnames(avg)))
avg <- avg[, as.character(cluster_order), drop = FALSE]
colnames(avg) <- paste0("cl", colnames(avg))

feature_to_symbol <- available_genes |>
  dplyr::select(feature_used, symbol, group) |>
  dplyr::distinct()

avg_df <- as.data.frame(avg)
avg_df$feature_used <- rownames(avg_df)
avg_df <- avg_df |>
  dplyr::left_join(feature_to_symbol, by = "feature_used") |>
  dplyr::relocate(symbol, group, feature_used)

write.csv(avg_df,
          file.path(out_tab, "v2_4_shoot_identity_expression_all_clusters.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# 4. Percent expressing cells per cluster
# ------------------------------------------------------------
expr_mat <- GetAssayData(obj, assay = "SCT", layer = "data")
expr_mat <- expr_mat[features_use, , drop = FALSE]

meta <- obj@meta.data
meta$cluster <- paste0("cl", as.character(meta$seurat_clusters))

pct_list <- list()
for (f in features_use) {
  vals <- expr_mat[f, ]
  df <- data.frame(
    expression = as.numeric(vals),
    cluster = meta$cluster,
    stringsAsFactors = FALSE
  )
  pct <- df |>
    dplyr::group_by(cluster) |>
    dplyr::summarise(
      pct_expressing = mean(expression > 0) * 100,
      mean_expression = mean(expression),
      .groups = "drop"
    )
  pct$feature_used <- f
  pct_list[[f]] <- pct
}

pct_df <- dplyr::bind_rows(pct_list) |>
  dplyr::left_join(feature_to_symbol, by = "feature_used") |>
  dplyr::relocate(symbol, group, feature_used)

write.csv(pct_df,
          file.path(out_tab, "v2_4_shoot_identity_percent_expressing_all_clusters.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# 5. Cluster-level shoot scores
# ------------------------------------------------------------
expr_long <- avg_df |>
  tidyr::pivot_longer(cols = starts_with("cl"), names_to = "cluster", values_to = "expression")

group_score <- expr_long |>
  dplyr::group_by(group, cluster) |>
  dplyr::summarise(mean_expression = mean(expression, na.rm = TRUE), .groups = "drop")

write.csv(group_score,
          file.path(out_tab, "v2_4_shoot_identity_group_score_all_clusters.csv"),
          row.names = FALSE)

score_wide <- group_score |>
  tidyr::pivot_wider(names_from = group, values_from = mean_expression, values_fill = 0)

if (!"SAM_identity" %in% colnames(score_wide)) {
  score_wide$SAM_identity <- 0
}
if (!"shoot_regeneration_activation" %in% colnames(score_wide)) {
  score_wide$shoot_regeneration_activation <- 0
}
if (!"negative_regulators" %in% colnames(score_wide)) {
  score_wide$negative_regulators <- 0
}

score_wide <- score_wide |>
  dplyr::mutate(
    shoot_identity_score = SAM_identity + shoot_regeneration_activation,
    net_shoot_score = SAM_identity + shoot_regeneration_activation - negative_regulators
  ) |>
  dplyr::arrange(dplyr::desc(net_shoot_score))

write.csv(score_wide,
          file.path(out_tab, "v2_4_shoot_identity_score_ranked_clusters.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# 6. Timepoint composition of top shoot-score clusters
# ------------------------------------------------------------
top_clusters <- head(score_wide$cluster, 10)

top_cluster_time <- obj@meta.data |>
  dplyr::mutate(cluster = paste0("cl", as.character(seurat_clusters))) |>
  dplyr::filter(cluster %in% top_clusters) |>
  dplyr::count(cluster, timepoint, name = "n") |>
  dplyr::group_by(cluster) |>
  dplyr::mutate(proportion_within_cluster = n / sum(n)) |>
  dplyr::ungroup()

write.csv(top_cluster_time,
          file.path(out_tab, "v2_4_top_shoot_score_cluster_timepoint_composition.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# 7. Heatmaps and plots
# ------------------------------------------------------------
mat <- as.matrix(avg)
mat_z <- t(scale(t(mat)))
mat_z[is.na(mat_z)] <- 0

symbol_labels <- feature_to_symbol$symbol[match(rownames(mat_z), feature_to_symbol$feature_used)]
rownames(mat_z) <- ifelse(is.na(symbol_labels), rownames(mat_z), symbol_labels)

row_anno <- feature_to_symbol |>
  dplyr::filter(feature_used %in% rownames(avg)) |>
  dplyr::distinct(feature_used, symbol, group)
rownames(row_anno) <- row_anno$symbol
row_anno <- row_anno[rownames(mat_z), "group", drop = FALSE]

pdf(file.path(out_fig, "v2_4_shoot_identity_gene_heatmap_all_clusters.pdf"),
    width = 12, height = max(7, length(features_use) * 0.25))
pheatmap(
  mat_z,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_row = row_anno,
  main = "Shoot identity / commitment genes across all clusters"
)
dev.off()

# ordered heatmap by cluster number
pdf(file.path(out_fig, "v2_4_shoot_identity_gene_heatmap_all_clusters_ordered.pdf"),
    width = 12, height = max(7, length(features_use) * 0.25))
pheatmap(
  mat_z,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_row = row_anno,
  main = "Shoot identity / commitment genes across all clusters"
)
dev.off()

p_rank <- score_wide |>
  dplyr::mutate(cluster = factor(cluster, levels = rev(cluster))) |>
  ggplot(aes(x = cluster, y = net_shoot_score)) +
  geom_col() +
  coord_flip() +
  theme_bw(base_size = 12) +
  labs(title = "Ranked clusters by net shoot identity score",
       x = "Cluster",
       y = "Net shoot score")

ggsave(file.path(out_fig, "v2_4_net_shoot_identity_score_ranked_clusters.pdf"),
       p_rank, width = 7, height = 8)

p_group <- group_score |>
  ggplot(aes(x = cluster, y = mean_expression, color = group, group = group)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.8) +
  theme_bw(base_size = 12) +
  labs(title = "Shoot-identity gene-group scores across all clusters",
       x = "Cluster", y = "Mean SCT expression") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_fig, "v2_4_shoot_identity_group_scores_all_clusters.pdf"),
       p_group, width = 10, height = 5)

# DotPlot
pdf(file.path(out_fig, "v2_4_shoot_identity_gene_dotplot_all_clusters.pdf"),
    width = max(12, length(features_use) * 0.35), height = 7)
print(
  DotPlot(obj, features = features_use, group.by = "seurat_clusters") +
    RotatedAxis() +
    ggtitle("Shoot identity / commitment gene expression across all clusters",
            subtitle = "ATML1 and MYB31 excluded")
)
dev.off()

message("Done.")
message("Main outputs:")
message("  outputs/tables/v2_4_shoot_identity_expression_all_clusters.csv")
message("  outputs/tables/v2_4_shoot_identity_percent_expressing_all_clusters.csv")
message("  outputs/tables/v2_4_shoot_identity_score_ranked_clusters.csv")
message("  outputs/tables/v2_4_top_shoot_score_cluster_timepoint_composition.csv")
message("Figures:")
message("  outputs/figures/v2_4_shoot_identity_gene_heatmap_all_clusters.pdf")
message("  outputs/figures/v2_4_net_shoot_identity_score_ranked_clusters.pdf")
