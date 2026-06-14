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

# ------------------------------------------------------------------
# V2.5 focused comparison:
# competence / transition / late shoot candidate branch
# ATML1 and MYB31 deliberately excluded.
# ------------------------------------------------------------------

focus_clusters <- c("4", "0", "3", "2", "17", "10", "11", "21", "5")
focus_labels <- paste0("cl", focus_clusters)

gene_panel <- data.frame(
  symbol = c(
    # root/callus competence
    "WOX11", "LBD16", "LBD17", "LBD29",
    "PLT1", "PLT2", "PLT3", "PLT5", "PLT7",
    "WOX5", "SCR", "SHR",

    # cytokinin / regeneration activation
    "ARR1", "ARR10", "ARR12",
    "ESR1", "DRN", "ESR2",

    # shoot meristem / commitment
    "WUS", "STM", "CLV3", "CLV1", "CLV2",
    "CUC1", "CUC2", "CUC3",

    # boundary / axillary / shoot patterning
    "LAS", "RAX1", "RAX2", "RAX3",
    "AS1", "AS2", "REV", "PHB", "PHV",

    # negative / repressors
    "WOX13", "ARR16", "ARR5", "ARR7", "TCP3", "TCP4",

    # epigenetic/chromatin modulators
    "ATXR2", "MET1", "SUVH4", "KYP", "JMJ14", "HAC1", "HAG1", "HEN1"
  ),
  group = c(
    rep("root_callus_competence", 12),
    rep("cytokinin_regeneration_activation", 6),
    rep("shoot_meristem_commitment", 8),
    rep("shoot_patterning", 9),
    rep("negative_regulators", 6),
    rep("chromatin_epigenetic", 8)
  ),
  stringsAsFactors = FALSE
) |>
  dplyr::distinct(symbol, .keep_all = TRUE)

write.csv(gene_panel,
          file.path(out_tab, "v2_5_late_shoot_candidate_gene_panel.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# Map symbols to features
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
          file.path(out_tab, "v2_5_late_shoot_candidate_gene_mapping.csv"),
          row.names = FALSE)

available_genes <- gene_table |>
  dplyr::filter(available) |>
  dplyr::distinct(symbol, group, feature_used, .keep_all = TRUE)

missing_genes <- gene_table |>
  dplyr::filter(!available) |>
  dplyr::distinct(symbol, group, tair)

write.csv(available_genes,
          file.path(out_tab, "v2_5_late_shoot_candidate_genes_available.csv"),
          row.names = FALSE)

write.csv(missing_genes,
          file.path(out_tab, "v2_5_late_shoot_candidate_genes_missing.csv"),
          row.names = FALSE)

message("Available genes: ", nrow(available_genes))
message("Missing genes: ", nrow(missing_genes))

features_use <- unique(available_genes$feature_used)

# ------------------------------------------------------------------
# Subset candidate branch
# ------------------------------------------------------------------
obj_focus <- subset(obj, idents = focus_clusters)
Idents(obj_focus) <- "seurat_clusters"

# ------------------------------------------------------------------
# Average expression across focus clusters
# ------------------------------------------------------------------
avg <- AverageExpression(
  obj_focus,
  assays = "SCT",
  features = features_use,
  group.by = "seurat_clusters",
  slot = "data",
  return.seurat = FALSE
)$SCT

colnames(avg) <- gsub("^g", "", colnames(avg))
avg <- avg[, focus_clusters[focus_clusters %in% colnames(avg)], drop = FALSE]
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
          file.path(out_tab, "v2_5_late_shoot_candidate_gene_expression.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# Percent expressing per focus cluster
# ------------------------------------------------------------------
expr_mat <- GetAssayData(obj_focus, assay = "SCT", layer = "data")
expr_mat <- expr_mat[features_use, , drop = FALSE]

meta <- obj_focus@meta.data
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
          file.path(out_tab, "v2_5_late_shoot_candidate_percent_expressing.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# Group scores
# ------------------------------------------------------------------
expr_long <- avg_df |>
  tidyr::pivot_longer(cols = starts_with("cl"), names_to = "cluster", values_to = "expression")

group_score <- expr_long |>
  dplyr::group_by(group, cluster) |>
  dplyr::summarise(mean_expression = mean(expression, na.rm = TRUE), .groups = "drop")

write.csv(group_score,
          file.path(out_tab, "v2_5_late_shoot_candidate_group_score.csv"),
          row.names = FALSE)

score_wide <- group_score |>
  tidyr::pivot_wider(names_from = group, values_from = mean_expression, values_fill = 0)

for (col in c("root_callus_competence", "cytokinin_regeneration_activation",
              "shoot_meristem_commitment", "shoot_patterning",
              "negative_regulators", "chromatin_epigenetic")) {
  if (!col %in% colnames(score_wide)) score_wide[[col]] <- 0
}

score_wide <- score_wide |>
  dplyr::mutate(
    shoot_commitment_score = shoot_meristem_commitment + shoot_patterning,
    competence_score = root_callus_competence + cytokinin_regeneration_activation,
    transition_index = shoot_commitment_score - competence_score,
    net_shoot_score = shoot_commitment_score - negative_regulators
  )

score_wide$cluster <- factor(score_wide$cluster, levels = focus_labels)
score_wide <- score_wide |>
  dplyr::arrange(cluster)

write.csv(score_wide,
          file.path(out_tab, "v2_5_late_shoot_candidate_scores.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# Timepoint composition of focus clusters
# ------------------------------------------------------------------
time_comp <- obj@meta.data |>
  dplyr::mutate(cluster = paste0("cl", as.character(seurat_clusters))) |>
  dplyr::filter(cluster %in% focus_labels) |>
  dplyr::count(cluster, timepoint, name = "n") |>
  dplyr::group_by(cluster) |>
  dplyr::mutate(proportion_within_cluster = n / sum(n)) |>
  dplyr::ungroup()

write.csv(time_comp,
          file.path(out_tab, "v2_5_late_shoot_candidate_timepoint_composition.csv"),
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

pdf(file.path(out_fig, "v2_5_late_shoot_candidate_gene_heatmap.pdf"),
    width = 8, height = max(7, length(features_use) * 0.25))
pheatmap(
  mat_z,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_row = row_anno,
  main = "Late shoot-candidate branch gene expression"
)
dev.off()

# ------------------------------------------------------------------
# Plots
# ------------------------------------------------------------------
p_score <- ggplot(group_score, aes(x = factor(cluster, levels = focus_labels),
                                   y = mean_expression,
                                   group = group,
                                   color = group)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  theme_bw(base_size = 12) +
  labs(title = "Gene group scores across competence-to-late-shoot candidates",
       x = "Cluster",
       y = "Mean SCT expression") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(file.path(out_fig, "v2_5_late_shoot_candidate_group_scores.pdf"),
       p_score, width = 10, height = 5)

p_transition <- ggplot(score_wide, aes(x = cluster, y = transition_index, group = 1)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  theme_bw(base_size = 12) +
  labs(title = "Transition index across candidate shoot branch",
       subtitle = "shoot commitment score minus competence score",
       x = "Cluster",
       y = "Transition index")

ggsave(file.path(out_fig, "v2_5_late_shoot_candidate_transition_index.pdf"),
       p_transition, width = 8, height = 5)

p_time <- ggplot(time_comp, aes(x = timepoint, y = proportion_within_cluster,
                                group = cluster, color = cluster)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_bw(base_size = 12) +
  labs(title = "Timepoint composition of candidate shoot branch clusters",
       x = "Timepoint",
       y = "Proportion within cluster")

ggsave(file.path(out_fig, "v2_5_late_shoot_candidate_timepoint_composition.pdf"),
       p_time, width = 8, height = 5)

# DotPlot
pdf(file.path(out_fig, "v2_5_late_shoot_candidate_dotplot.pdf"),
    width = max(11, length(features_use) * 0.3), height = 6)
print(
  DotPlot(obj_focus, features = features_use, group.by = "seurat_clusters") +
    RotatedAxis() +
    ggtitle("Focused candidate shoot branch gene expression",
            subtitle = "cl4/cl0/cl3/cl2/cl17/cl10/cl11/cl21/cl5; ATML1 and MYB31 excluded")
)
dev.off()

message("Done.")
message("Main outputs:")
message("  outputs/tables/v2_5_late_shoot_candidate_gene_expression.csv")
message("  outputs/tables/v2_5_late_shoot_candidate_scores.csv")
message("  outputs/tables/v2_5_late_shoot_candidate_timepoint_composition.csv")
message("Figures:")
message("  outputs/figures/v2_5_late_shoot_candidate_gene_heatmap.pdf")
message("  outputs/figures/v2_5_late_shoot_candidate_group_scores.pdf")
message("  outputs/figures/v2_5_late_shoot_candidate_transition_index.pdf")
