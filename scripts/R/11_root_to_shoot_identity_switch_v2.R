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

# ------------------------------------------------------------------
# V2.3 Root-to-shoot identity switch gene panel
# ATML1 and MYB31 deliberately excluded.
# ------------------------------------------------------------------

gene_panel <- data.frame(
  symbol = c(
    # Root-primordium / callus competence module
    "WOX11", "LBD16", "LBD17", "LBD29",
    "PLT1", "PLT2", "PLT3", "PLT5", "PLT7",
    "WOX5", "SCR", "SHR",
    "PIN1", "PIN2", "PIN3", "PIN4", "PIN7",
    "AUX1", "LAX3", "IAA14", "IAA28", "ARF7", "ARF19",
    "WOX13",

    # Shoot regeneration / SAM commitment module
    "WUS", "CLV3", "STM", "CUC1", "CUC2",
    "ARR1", "ARR10", "ARR12",
    "ESR1", "DRN",

    # Negative cytokinin / regeneration repressors
    "ARR5", "ARR7", "ARR16",
    "TCP3", "TCP4",

    # Chromatin / epigenetic modulators
    "ATXR2", "MET1", "SUVH4", "KYP", "JMJ14", "HAC1", "HAG1", "HEN1"
  ),
  group = c(
    rep("root_primordium_competence", 24),
    rep("shoot_regeneration_commitment", 10),
    rep("negative_regulators", 5),
    rep("chromatin_epigenetic", 8)
  ),
  stringsAsFactors = FALSE
) |>
  dplyr::distinct(symbol, .keep_all = TRUE)

write.csv(gene_panel,
          file.path(out_tab, "v2_3_root_to_shoot_switch_gene_panel.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# Map SYMBOL -> TAIR using org.At.tair.db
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

symbol_to_genename <- function(symbols) {
  AnnotationDbi::mapIds(
    x = org.At.tair.db,
    keys = symbols,
    keytype = "SYMBOL",
    column = "GENENAME",
    multiVals = "first"
  )
}

mapped_tair <- symbol_to_tair(gene_panel$symbol)
mapped_name <- symbol_to_genename(gene_panel$symbol)

map_df <- data.frame(
  symbol = names(mapped_tair),
  tair = unname(mapped_tair),
  genename = unname(mapped_name),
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
          file.path(out_tab, "v2_3_root_to_shoot_gene_mapping.csv"),
          row.names = FALSE)

available_genes <- gene_table |>
  dplyr::filter(available) |>
  dplyr::distinct(symbol, group, feature_used, .keep_all = TRUE)

missing_genes <- gene_table |>
  dplyr::filter(!available) |>
  dplyr::distinct(symbol, group, tair)

write.csv(available_genes,
          file.path(out_tab, "v2_3_root_to_shoot_genes_available.csv"),
          row.names = FALSE)

write.csv(missing_genes,
          file.path(out_tab, "v2_3_root_to_shoot_genes_missing.csv"),
          row.names = FALSE)

message("Available genes: ", nrow(available_genes))
message("Missing genes: ", nrow(missing_genes))

if (nrow(available_genes) == 0) {
  stop("No genes from the root-to-shoot panel were found in the object.")
}

# ------------------------------------------------------------------
# Expression across candidate backbone
# ------------------------------------------------------------------
backbone_clusters <- c("4", "0", "3", "2", "1", "5")
backbone_labels <- paste0("cl", backbone_clusters)

obj_backbone <- subset(obj, idents = backbone_clusters)
Idents(obj_backbone) <- "seurat_clusters"

features_use <- unique(available_genes$feature_used)

avg <- AverageExpression(
  obj_backbone,
  assays = "SCT",
  features = features_use,
  group.by = "seurat_clusters",
  slot = "data",
  return.seurat = FALSE
)$SCT

# Handle Seurat v5 g-prefix.
colnames(avg) <- gsub("^g", "", colnames(avg))
avg <- avg[, backbone_clusters[backbone_clusters %in% colnames(avg)], drop = FALSE]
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
          file.path(out_tab, "v2_3_root_to_shoot_gene_expression_backbone.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# Percent expressing cells per cluster
# ------------------------------------------------------------------
expr_mat <- GetAssayData(obj_backbone, assay = "SCT", layer = "data")
expr_mat <- expr_mat[features_use, , drop = FALSE]

meta <- obj_backbone@meta.data
meta$cluster <- paste0("cl", as.character(meta$seurat_clusters))

pct_list <- list()
for (f in features_use) {
  vals <- expr_mat[f, ]
  df <- data.frame(
    cell = colnames(obj_backbone),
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
          file.path(out_tab, "v2_3_root_to_shoot_percent_expressing_backbone.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# Heatmap
# ------------------------------------------------------------------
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

pdf(file.path(out_fig, "v2_3_root_to_shoot_switch_gene_heatmap.pdf"),
    width = 7, height = max(7, length(features_use) * 0.25))
pheatmap(
  mat_z,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_row = row_anno,
  main = "Root-to-shoot identity switch genes along candidate backbone"
)
dev.off()

# ------------------------------------------------------------------
# Group-level scores and switch index
# ------------------------------------------------------------------
expr_long <- avg_df |>
  tidyr::pivot_longer(cols = starts_with("cl"), names_to = "cluster", values_to = "expression")

group_score <- expr_long |>
  dplyr::group_by(group, cluster) |>
  dplyr::summarise(mean_expression = mean(expression, na.rm = TRUE), .groups = "drop")

write.csv(group_score,
          file.path(out_tab, "v2_3_root_to_shoot_group_score_backbone.csv"),
          row.names = FALSE)

score_wide <- group_score |>
  tidyr::pivot_wider(names_from = group, values_from = mean_expression, values_fill = 0)

# Compute a simple switch index: shoot commitment minus root-primordium competence.
if (!"root_primordium_competence" %in% colnames(score_wide)) {
  score_wide$root_primordium_competence <- 0
}
if (!"shoot_regeneration_commitment" %in% colnames(score_wide)) {
  score_wide$shoot_regeneration_commitment <- 0
}

score_wide <- score_wide |>
  dplyr::mutate(
    root_to_shoot_switch_index = shoot_regeneration_commitment - root_primordium_competence,
    cluster = factor(cluster, levels = backbone_labels)
  ) |>
  dplyr::arrange(cluster)

write.csv(score_wide,
          file.path(out_tab, "v2_3_root_to_shoot_switch_index.csv"),
          row.names = FALSE)

p_score <- ggplot(group_score, aes(x = factor(cluster, levels = backbone_labels),
                                   y = mean_expression,
                                   group = group,
                                   color = group)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  theme_bw(base_size = 12) +
  labs(title = "Root-to-shoot gene group scores across candidate backbone",
       x = "Backbone cluster",
       y = "Mean SCT expression")

ggsave(file.path(out_fig, "v2_3_root_to_shoot_group_score_backbone.pdf"),
       p_score, width = 9, height = 5)

p_switch <- ggplot(score_wide, aes(x = cluster, y = root_to_shoot_switch_index, group = 1)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  theme_bw(base_size = 12) +
  labs(title = "Root-to-shoot switch index",
       subtitle = "shoot_regeneration_commitment score minus root_primordium_competence score",
       x = "Backbone cluster",
       y = "Switch index")

ggsave(file.path(out_fig, "v2_3_root_to_shoot_switch_index.pdf"),
       p_switch, width = 7, height = 5)

# ------------------------------------------------------------------
# DotPlot
# ------------------------------------------------------------------
pdf(file.path(out_fig, "v2_3_root_to_shoot_gene_dotplot_backbone.pdf"),
    width = max(10, length(features_use) * 0.28), height = 6)
print(
  DotPlot(obj_backbone, features = features_use, group.by = "seurat_clusters") +
    RotatedAxis() +
    ggtitle("Root-to-shoot identity switch genes across candidate backbone",
            subtitle = "ATML1 and MYB31 excluded")
)
dev.off()

message("Done.")
message("Main outputs:")
message("  outputs/tables/v2_3_root_to_shoot_gene_expression_backbone.csv")
message("  outputs/tables/v2_3_root_to_shoot_percent_expressing_backbone.csv")
message("  outputs/tables/v2_3_root_to_shoot_group_score_backbone.csv")
message("  outputs/tables/v2_3_root_to_shoot_switch_index.csv")
message("Figures:")
message("  outputs/figures/v2_3_root_to_shoot_switch_gene_heatmap.pdf")
message("  outputs/figures/v2_3_root_to_shoot_group_score_backbone.pdf")
message("  outputs/figures/v2_3_root_to_shoot_switch_index.pdf")
