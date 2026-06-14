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
if (!"sample_id" %in% colnames(obj@meta.data)) {
  obj$sample_id <- obj@meta.data$orig.ident
}

# ------------------------------------------------------------
# V2.6 focused shoot founder / SAM initiation validation
# ATML1 and MYB31 deliberately excluded.
# ------------------------------------------------------------

focus_clusters <- c("0", "3", "2", "17", "10", "11", "21", "5")
focus_labels <- paste0("cl", focus_clusters)

gene_panel <- data.frame(
  symbol = c(
    # competence / upstream regeneration
    "WOX11", "LBD16", "LBD29", "PLT1", "PLT2", "PLT7",
    "ARR1", "ARR10", "ARR12",
    # candidate shoot identity / SAM initiation
    "WUS", "STM", "CLV3", "CLV1", "CLV2", "CUC1", "CUC2", "CUC3",
    # shoot regeneration activation
    "ESR1", "DRN", "ESR2",
    # repressors / context
    "WOX13", "ARR16", "ARR5", "ARR7", "TCP3", "TCP4"
  ),
  group = c(
    rep("competence_upstream", 9),
    rep("SAM_initiation", 8),
    rep("shoot_regeneration_activation", 3),
    rep("negative_regulators", 6)
  ),
  stringsAsFactors = FALSE
) |>
  dplyr::distinct(symbol, .keep_all = TRUE)

write.csv(gene_panel,
          file.path(out_tab, "v2_6_shoot_founder_validation_gene_panel.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# Map SYMBOL to features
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
          file.path(out_tab, "v2_6_shoot_founder_gene_mapping.csv"),
          row.names = FALSE)

available_genes <- gene_table |>
  dplyr::filter(available) |>
  dplyr::distinct(symbol, group, feature_used, .keep_all = TRUE)

missing_genes <- gene_table |>
  dplyr::filter(!available) |>
  dplyr::distinct(symbol, group, tair)

write.csv(available_genes,
          file.path(out_tab, "v2_6_shoot_founder_genes_available.csv"),
          row.names = FALSE)

write.csv(missing_genes,
          file.path(out_tab, "v2_6_shoot_founder_genes_missing.csv"),
          row.names = FALSE)

message("Available genes: ", nrow(available_genes))
message("Missing genes: ", nrow(missing_genes))

features_use <- unique(available_genes$feature_used)

# ------------------------------------------------------------
# Subset focus clusters
# ------------------------------------------------------------
obj_focus <- subset(obj, idents = focus_clusters)
Idents(obj_focus) <- "seurat_clusters"

# ------------------------------------------------------------
# Average expression
# ------------------------------------------------------------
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
          file.path(out_tab, "v2_6_shoot_founder_gene_expression_focus_clusters.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# Percent expressing and co-expression
# ------------------------------------------------------------
expr_mat <- GetAssayData(obj_focus, assay = "SCT", layer = "data")
expr_mat <- expr_mat[features_use, , drop = FALSE]

meta <- obj_focus@meta.data
meta$cluster <- paste0("cl", as.character(meta$seurat_clusters))
meta$cell <- rownames(meta)

# per-gene percent expressing
pct_list <- list()
for (f in features_use) {
  vals <- expr_mat[f, ]
  df <- data.frame(
    expression = as.numeric(vals),
    cluster = meta$cluster,
    timepoint = meta$timepoint,
    sample_id = meta$sample_id,
    stringsAsFactors = FALSE
  )
  pct_cluster <- df |>
    dplyr::group_by(cluster) |>
    dplyr::summarise(
      pct_expressing = mean(expression > 0) * 100,
      mean_expression = mean(expression),
      .groups = "drop"
    )
  pct_cluster$feature_used <- f
  pct_list[[f]] <- pct_cluster
}

pct_df <- dplyr::bind_rows(pct_list) |>
  dplyr::left_join(feature_to_symbol, by = "feature_used") |>
  dplyr::relocate(symbol, group, feature_used)

write.csv(pct_df,
          file.path(out_tab, "v2_6_shoot_founder_percent_expressing_focus_clusters.csv"),
          row.names = FALSE)

# helper to get expression by gene symbol
get_expr_by_symbol <- function(symbol) {
  feat <- feature_to_symbol$feature_used[match(symbol, feature_to_symbol$symbol)]
  if (is.na(feat) || !(feat %in% rownames(expr_mat))) {
    return(rep(NA_real_, ncol(expr_mat)))
  }
  as.numeric(expr_mat[feat, ])
}

co_df <- meta |>
  dplyr::select(cell, cluster, timepoint, sample_id)

for (sym in c("WUS", "STM", "CLV3", "CUC1", "CUC2", "ARR12", "PLT7", "WOX11", "WOX13", "ESR1", "DRN")) {
  co_df[[sym]] <- get_expr_by_symbol(sym)
  co_df[[paste0(sym, "_pos")]] <- !is.na(co_df[[sym]]) & co_df[[sym]] > 0
}

# co-expression combinations
combos <- list(
  WUS_STM = c("WUS_pos", "STM_pos"),
  WUS_CLV3 = c("WUS_pos", "CLV3_pos"),
  WUS_CUC2 = c("WUS_pos", "CUC2_pos"),
  STM_CUC2 = c("STM_pos", "CUC2_pos"),
  WUS_STM_CLV3 = c("WUS_pos", "STM_pos", "CLV3_pos"),
  WUS_STM_CUC2 = c("WUS_pos", "STM_pos", "CUC2_pos"),
  ARR12_PLT7_WOX11 = c("ARR12_pos", "PLT7_pos", "WOX11_pos"),
  WUS_STM_CUC2_low_WOX11 = c("WUS_pos", "STM_pos", "CUC2_pos")
)

for (nm in names(combos)) {
  cols <- combos[[nm]]
  if (all(cols %in% colnames(co_df))) {
    co_df[[nm]] <- apply(co_df[, cols, drop = FALSE], 1, all)
  }
}

# Special context: WUS/STM/CUC2 positive but WOX11 negative
if (all(c("WUS_pos", "STM_pos", "CUC2_pos", "WOX11_pos") %in% colnames(co_df))) {
  co_df$WUS_STM_CUC2_WOX11neg <- co_df$WUS_pos & co_df$STM_pos & co_df$CUC2_pos & !co_df$WOX11_pos
}

write.csv(co_df,
          file.path(out_tab, "v2_6_shoot_founder_cell_level_expression_flags.csv"),
          row.names = FALSE)

co_cols <- grep("WUS_|STM_|ARR12_|WUS_STM|WUS_CLV3|WUS_CUC2|STM_CUC2|WOX11neg", colnames(co_df), value = TRUE)

co_summary <- list()
binary_cols <- names(co_df)[sapply(co_df, is.logical)]
for (flag in binary_cols) {
  tmp <- co_df |>
    dplyr::group_by(cluster) |>
    dplyr::summarise(
      pct_positive = mean(.data[[flag]]) * 100,
      n_positive = sum(.data[[flag]]),
      n_cells = dplyr::n(),
      .groups = "drop"
    )
  tmp$flag <- flag
  co_summary[[flag]] <- tmp
}

co_summary_df <- dplyr::bind_rows(co_summary) |>
  dplyr::relocate(flag)

write.csv(co_summary_df,
          file.path(out_tab, "v2_6_shoot_founder_coexpression_summary_by_cluster.csv"),
          row.names = FALSE)

# Timepoint distribution of WUS-positive and WUS/STM/CUC2-positive cells
important_flags <- intersect(c("WUS_pos", "STM_pos", "CLV3_pos", "CUC2_pos",
                               "WUS_STM", "WUS_STM_CUC2", "WUS_STM_CUC2_WOX11neg"),
                             colnames(co_df))
tp_summary <- list()
for (flag in important_flags) {
  tmp <- co_df |>
    dplyr::filter(.data[[flag]]) |>
    dplyr::count(cluster, timepoint, name = "n") |>
    dplyr::group_by(cluster) |>
    dplyr::mutate(proportion_within_positive_cluster = n / sum(n)) |>
    dplyr::ungroup()
  tmp$flag <- flag
  tp_summary[[flag]] <- tmp
}
if (length(tp_summary) > 0) {
  write.csv(dplyr::bind_rows(tp_summary),
            file.path(out_tab, "v2_6_shoot_founder_positive_cell_timepoint_summary.csv"),
            row.names = FALSE)
}

# ------------------------------------------------------------
# Plots
# ------------------------------------------------------------
# Heatmap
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

pdf(file.path(out_fig, "v2_6_shoot_founder_gene_heatmap_focus_clusters.pdf"),
    width = 8, height = max(7, length(features_use) * 0.27))
pheatmap(
  mat_z,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_row = row_anno,
  main = "Shoot founder / SAM initiation genes in focus clusters"
)
dev.off()

# Coexpression flag plot
plot_flags <- co_summary_df |>
  dplyr::filter(flag %in% c("WUS_pos", "STM_pos", "CLV3_pos", "CUC2_pos",
                            "WUS_STM", "WUS_STM_CUC2", "WUS_STM_CUC2_WOX11neg"))

if (nrow(plot_flags) > 0) {
  p_co <- ggplot(plot_flags, aes(x = factor(cluster, levels = focus_labels),
                                 y = pct_positive,
                                 color = flag,
                                 group = flag)) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    theme_bw(base_size = 12) +
    labs(title = "Shoot founder marker positivity and co-expression",
         x = "Focus cluster",
         y = "Percent positive cells") +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  ggsave(file.path(out_fig, "v2_6_shoot_founder_coexpression_percentages.pdf"),
         p_co, width = 10, height = 5)
}

# DotPlot
pdf(file.path(out_fig, "v2_6_shoot_founder_gene_dotplot_focus_clusters.pdf"),
    width = max(10, length(features_use) * 0.33), height = 6)
print(
  DotPlot(obj_focus, features = features_use, group.by = "seurat_clusters") +
    RotatedAxis() +
    ggtitle("Shoot founder / SAM initiation gene expression",
            subtitle = "Focused clusters; ATML1 and MYB31 excluded")
)
dev.off()

# FeaturePlot for key genes if available
key_syms <- c("WUS", "STM", "CLV3", "CUC1", "CUC2", "ARR12", "PLT7", "WOX11", "WOX13")
key_feats <- feature_to_symbol$feature_used[match(key_syms, feature_to_symbol$symbol)]
key_feats <- key_feats[!is.na(key_feats)]

if (length(key_feats) > 0) {
  pdf(file.path(out_fig, "v2_6_shoot_founder_key_featureplots.pdf"),
      width = 12, height = 10)
  print(FeaturePlot(obj, features = key_feats, reduction = "umap", ncol = 3))
  dev.off()
}

message("Done.")
message("Main outputs:")
message("  outputs/tables/v2_6_shoot_founder_gene_expression_focus_clusters.csv")
message("  outputs/tables/v2_6_shoot_founder_percent_expressing_focus_clusters.csv")
message("  outputs/tables/v2_6_shoot_founder_coexpression_summary_by_cluster.csv")
message("  outputs/tables/v2_6_shoot_founder_positive_cell_timepoint_summary.csv")
message("Figures:")
message("  outputs/figures/v2_6_shoot_founder_gene_heatmap_focus_clusters.pdf")
message("  outputs/figures/v2_6_shoot_founder_coexpression_percentages.pdf")
message("  outputs/figures/v2_6_shoot_founder_key_featureplots.pdf")
