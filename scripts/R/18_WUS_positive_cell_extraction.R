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
# V2.9 WUS-positive cell extraction across the full dataset
# ATML1 and MYB31 deliberately excluded.
# ------------------------------------------------------------------

gene_panel <- data.frame(
  symbol = c(
    # SAM / shoot founder
    "WUS", "STM", "CLV3", "CLV1", "CLV2",
    "CUC1", "CUC2", "CUC3",

    # regeneration activation / cytokinin
    "ARR1", "ARR10", "ARR12", "ESR1", "DRN", "ESR2",

    # root/callus competence context
    "WOX11", "WOX5", "LBD16", "LBD29",
    "PLT1", "PLT2", "PLT3", "PLT5", "PLT7",

    # negative/repressive context
    "WOX13", "ARR16", "ARR5", "ARR7", "TCP3", "TCP4",

    # shoot patterning / late context
    "REV", "PHB", "PHV", "LAS", "RAX1", "AS1", "AS2"
  ),
  group = c(
    rep("SAM_shoot_founder", 8),
    rep("cytokinin_regeneration", 6),
    rep("root_callus_competence", 9),
    rep("negative_regulators", 6),
    rep("shoot_patterning", 7)
  ),
  stringsAsFactors = FALSE
) |>
  dplyr::distinct(symbol, .keep_all = TRUE)

write.csv(gene_panel,
          file.path(out_tab, "v2_9_WUS_positive_gene_panel.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 1. Map symbols to TAIR/features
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
          file.path(out_tab, "v2_9_WUS_positive_gene_mapping.csv"),
          row.names = FALSE)

available_genes <- gene_table |>
  dplyr::filter(available) |>
  dplyr::distinct(symbol, group, feature_used, .keep_all = TRUE)

write.csv(available_genes,
          file.path(out_tab, "v2_9_WUS_positive_genes_available.csv"),
          row.names = FALSE)

if (!"WUS" %in% available_genes$symbol) {
  stop("WUS was not found in the object. Check feature naming.")
}

feature_to_symbol <- available_genes |>
  dplyr::select(feature_used, symbol, group) |>
  dplyr::distinct()

features_use <- unique(available_genes$feature_used)

# ------------------------------------------------------------------
# 2. Extract expression and define WUS-positive cells
# ------------------------------------------------------------------
expr_mat <- GetAssayData(obj, assay = "SCT", layer = "data")
expr_mat <- expr_mat[features_use, , drop = FALSE]

get_expr_by_symbol <- function(symbol) {
  feat <- feature_to_symbol$feature_used[match(symbol, feature_to_symbol$symbol)]
  if (is.na(feat) || !(feat %in% rownames(expr_mat))) {
    return(rep(NA_real_, ncol(expr_mat)))
  }
  as.numeric(expr_mat[feat, ])
}

meta <- obj@meta.data
meta$cell <- rownames(meta)
meta$cluster <- paste0("cl", as.character(meta$seurat_clusters))

cell_df <- meta |>
  dplyr::select(cell, cluster, timepoint, sample_id, celltype, celltype_v2)

for (sym in available_genes$symbol) {
  cell_df[[sym]] <- get_expr_by_symbol(sym)
  cell_df[[paste0(sym, "_pos")]] <- !is.na(cell_df[[sym]]) & cell_df[[sym]] > 0
}

# Define WUS-positive.
cell_df$WUS_positive <- cell_df$WUS_pos

# Useful co-expression flags.
flag_defs <- list(
  WUS_STM = c("WUS_pos", "STM_pos"),
  WUS_CLV3 = c("WUS_pos", "CLV3_pos"),
  WUS_CUC1 = c("WUS_pos", "CUC1_pos"),
  WUS_CUC2 = c("WUS_pos", "CUC2_pos"),
  WUS_CUC3 = c("WUS_pos", "CUC3_pos"),
  WUS_STM_CLV3 = c("WUS_pos", "STM_pos", "CLV3_pos"),
  WUS_STM_CUC2 = c("WUS_pos", "STM_pos", "CUC2_pos"),
  WUS_CUC2_CLV3 = c("WUS_pos", "CUC2_pos", "CLV3_pos"),
  WUS_ARR12 = c("WUS_pos", "ARR12_pos"),
  WUS_PLT7 = c("WUS_pos", "PLT7_pos"),
  WUS_WOX11 = c("WUS_pos", "WOX11_pos"),
  WUS_WOX5 = c("WUS_pos", "WOX5_pos"),
  WUS_WOX13 = c("WUS_pos", "WOX13_pos")
)

for (nm in names(flag_defs)) {
  cols <- flag_defs[[nm]]
  if (all(cols %in% colnames(cell_df))) {
    cell_df[[nm]] <- apply(cell_df[, cols, drop = FALSE], 1, all)
  }
}

# WUS/STM/CUC2 positive but WOX11 negative = more SAM-like, less root-competence-like.
if (all(c("WUS_pos", "STM_pos", "CUC2_pos", "WOX11_pos") %in% colnames(cell_df))) {
  cell_df$WUS_STM_CUC2_WOX11neg <- cell_df$WUS_pos & cell_df$STM_pos & cell_df$CUC2_pos & !cell_df$WOX11_pos
}

# Save full cell-level flags. Can be large but useful.
write.csv(cell_df,
          file.path(out_tab, "v2_9_cell_level_WUS_and_marker_flags.csv"),
          row.names = FALSE)

wus_cells <- cell_df |>
  dplyr::filter(WUS_positive)

write.csv(wus_cells,
          file.path(out_tab, "v2_9_WUS_positive_cells.csv"),
          row.names = FALSE)

message("Total WUS-positive cells: ", nrow(wus_cells), " / ", nrow(cell_df),
        " (", round(nrow(wus_cells) / nrow(cell_df) * 100, 3), "%)")

# ------------------------------------------------------------------
# 3. Distribution of WUS-positive cells across clusters/timepoints/samples
# ------------------------------------------------------------------
wus_cluster <- cell_df |>
  dplyr::group_by(cluster) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_WUS_positive = sum(WUS_positive, na.rm = TRUE),
    pct_WUS_positive = n_WUS_positive / n_cells * 100,
    mean_WUS_expression = mean(WUS, na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::arrange(desc(pct_WUS_positive), desc(mean_WUS_expression))

write.csv(wus_cluster,
          file.path(out_tab, "v2_9_WUS_positive_summary_by_cluster.csv"),
          row.names = FALSE)

wus_time <- cell_df |>
  dplyr::group_by(timepoint) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_WUS_positive = sum(WUS_positive, na.rm = TRUE),
    pct_WUS_positive = n_WUS_positive / n_cells * 100,
    mean_WUS_expression = mean(WUS, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(wus_time,
          file.path(out_tab, "v2_9_WUS_positive_summary_by_timepoint.csv"),
          row.names = FALSE)

wus_cluster_time <- cell_df |>
  dplyr::group_by(cluster, timepoint) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_WUS_positive = sum(WUS_positive, na.rm = TRUE),
    pct_WUS_positive = n_WUS_positive / n_cells * 100,
    .groups = "drop"
  ) |>
  dplyr::arrange(desc(pct_WUS_positive))

write.csv(wus_cluster_time,
          file.path(out_tab, "v2_9_WUS_positive_summary_by_cluster_timepoint.csv"),
          row.names = FALSE)

wus_sample <- cell_df |>
  dplyr::group_by(sample_id, timepoint) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_WUS_positive = sum(WUS_positive, na.rm = TRUE),
    pct_WUS_positive = n_WUS_positive / n_cells * 100,
    .groups = "drop"
  )

write.csv(wus_sample,
          file.path(out_tab, "v2_9_WUS_positive_summary_by_sample.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 4. Co-expression summaries
# ------------------------------------------------------------------
binary_cols <- names(cell_df)[sapply(cell_df, is.logical)]
co_summary <- list()

for (flag in binary_cols) {
  tmp <- cell_df |>
    dplyr::group_by(cluster) |>
    dplyr::summarise(
      n_cells = dplyr::n(),
      n_positive = sum(.data[[flag]], na.rm = TRUE),
      pct_positive = n_positive / n_cells * 100,
      .groups = "drop"
    )
  tmp$flag <- flag
  co_summary[[flag]] <- tmp
}

co_summary_df <- dplyr::bind_rows(co_summary) |>
  dplyr::relocate(flag) |>
  dplyr::arrange(flag, desc(pct_positive))

write.csv(co_summary_df,
          file.path(out_tab, "v2_9_marker_coexpression_summary_by_cluster.csv"),
          row.names = FALSE)

# WUS-positive cell composition by co-expression.
wus_co_summary <- data.frame(
  flag = binary_cols,
  n_positive_among_WUS_cells = sapply(binary_cols, function(f) sum(wus_cells[[f]], na.rm = TRUE)),
  pct_positive_among_WUS_cells = sapply(binary_cols, function(f) mean(wus_cells[[f]], na.rm = TRUE) * 100),
  stringsAsFactors = FALSE
) |>
  dplyr::arrange(desc(pct_positive_among_WUS_cells))

write.csv(wus_co_summary,
          file.path(out_tab, "v2_9_marker_coexpression_among_WUS_positive_cells.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 5. Average expression of available genes in WUS+ vs WUS- cells
# ------------------------------------------------------------------
obj$WUS_status <- ifelse(cell_df$WUS_positive[match(colnames(obj), cell_df$cell)],
                         "WUS_positive", "WUS_negative")

Idents(obj) <- "WUS_status"

# Marker test if enough WUS+ cells.
n_wus <- sum(obj$WUS_status == "WUS_positive", na.rm = TRUE)
if (n_wus >= 20) {
  wus_markers <- FindMarkers(
    obj,
    ident.1 = "WUS_positive",
    ident.2 = "WUS_negative",
    only.pos = TRUE,
    min.pct = 0.05,
    logfc.threshold = 0.10
  )
  wus_markers$gene <- rownames(wus_markers)
  wus_markers <- wus_markers |>
    dplyr::arrange(desc(avg_log2FC))

  write.csv(wus_markers,
            file.path(out_tab, "v2_9_WUS_positive_markers_vs_WUS_negative.csv"),
            row.names = FALSE)

  write.csv(head(wus_markers, 100),
            file.path(out_tab, "v2_9_WUS_positive_top100_markers.csv"),
            row.names = FALSE)
} else {
  message("Too few WUS-positive cells for robust WUS+ marker test.")
}

# ------------------------------------------------------------------
# 6. Figures
# ------------------------------------------------------------------
p_cluster <- wus_cluster |>
  dplyr::mutate(cluster = factor(cluster, levels = rev(cluster))) |>
  ggplot(aes(x = cluster, y = pct_WUS_positive)) +
  geom_col() +
  coord_flip() +
  theme_bw(base_size = 12) +
  labs(title = "Percent WUS-positive cells by cluster",
       x = "Cluster",
       y = "% WUS-positive")

ggsave(file.path(out_fig, "v2_9_WUS_positive_percent_by_cluster.pdf"),
       p_cluster, width = 7, height = 8)

p_time <- ggplot(wus_time, aes(x = timepoint, y = pct_WUS_positive, group = 1)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  theme_bw(base_size = 12) +
  labs(title = "Percent WUS-positive cells over time",
       x = "Timepoint",
       y = "% WUS-positive")

ggsave(file.path(out_fig, "v2_9_WUS_positive_percent_by_timepoint.pdf"),
       p_time, width = 7, height = 5)

# Heatmap of selected co-expression flags across clusters.
selected_flags <- intersect(
  c("WUS_pos", "STM_pos", "CLV3_pos", "CUC1_pos", "CUC2_pos", "CUC3_pos",
    "WUS_STM", "WUS_CLV3", "WUS_CUC2", "WUS_STM_CUC2",
    "WUS_ARR12", "WUS_PLT7", "WUS_WOX11", "WUS_WOX5", "WUS_WOX13"),
  unique(co_summary_df$flag)
)

co_mat_df <- co_summary_df |>
  dplyr::filter(flag %in% selected_flags) |>
  dplyr::select(flag, cluster, pct_positive) |>
  tidyr::pivot_wider(names_from = cluster, values_from = pct_positive, values_fill = 0)

if (nrow(co_mat_df) > 0) {
  co_mat <- as.matrix(co_mat_df[, -1, drop = FALSE])
  rownames(co_mat) <- co_mat_df$flag

  pdf(file.path(out_fig, "v2_9_WUS_marker_coexpression_heatmap_by_cluster.pdf"),
      width = 11, height = 7)
  pheatmap(
    co_mat,
    cluster_rows = FALSE,
    cluster_cols = TRUE,
    main = "Marker positivity / co-expression percentage by cluster"
  )
  dev.off()
}

# UMAP feature plots
key_feats <- feature_to_symbol$feature_used[match(c("WUS", "STM", "CLV3", "CUC1", "CUC2", "CUC3", "ARR12", "PLT7", "WOX11", "WOX5", "WOX13"),
                                                  feature_to_symbol$symbol)]
key_feats <- key_feats[!is.na(key_feats)]

if (length(key_feats) > 0) {
  pdf(file.path(out_fig, "v2_9_key_marker_featureplots_full_umap.pdf"),
      width = 12, height = 10)
  print(FeaturePlot(obj, features = key_feats, reduction = "umap", ncol = 3))
  dev.off()
}

# WUS_status UMAP
pdf(file.path(out_fig, "v2_9_WUS_status_umap.pdf"), width = 7, height = 6)
print(DimPlot(obj, reduction = "umap", group.by = "WUS_status") +
        ggtitle("WUS-positive cells across full UMAP"))
dev.off()

# Save object with WUS_status
saveRDS(obj, file.path(out_proc, "AT_Shoot_rege_with_WUS_status_v2_9.rds"))

message("Done.")
message("Main outputs:")
message("  outputs/tables/v2_9_WUS_positive_cells.csv")
message("  outputs/tables/v2_9_WUS_positive_summary_by_cluster.csv")
message("  outputs/tables/v2_9_WUS_positive_summary_by_timepoint.csv")
message("  outputs/tables/v2_9_marker_coexpression_summary_by_cluster.csv")
message("  outputs/tables/v2_9_marker_coexpression_among_WUS_positive_cells.csv")
message("  outputs/tables/v2_9_WUS_positive_markers_vs_WUS_negative.csv")
message("Figures:")
message("  outputs/figures/v2_9_WUS_positive_percent_by_cluster.pdf")
message("  outputs/figures/v2_9_WUS_marker_coexpression_heatmap_by_cluster.pdf")
message("  outputs/figures/v2_9_WUS_status_umap.pdf")
