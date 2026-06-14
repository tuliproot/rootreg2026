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
# V2.7 cl10 substructure and shoot founder subpopulation analysis
# ATML1 and MYB31 deliberately excluded.
# ------------------------------------------------------------------

target_cluster <- "10"
obj_cl10 <- subset(obj, idents = target_cluster)

message("cl10 cells: ", ncol(obj_cl10))

# ------------------------------------------------------------------
# 1. Re-run local dimensional reduction and subclustering inside cl10
# ------------------------------------------------------------------

DefaultAssay(obj_cl10) <- "SCT"

features_use_pca <- VariableFeatures(obj_cl10)
if (length(features_use_pca) < 500) {
  features_use_pca <- VariableFeatures(obj)
}
features_use_pca <- features_use_pca[features_use_pca %in% rownames(obj_cl10)]
features_use_pca <- head(features_use_pca, 3000)

message("Using ", length(features_use_pca), " variable features for local PCA.")

obj_cl10 <- RunPCA(obj_cl10, features = features_use_pca, verbose = FALSE)
obj_cl10 <- FindNeighbors(obj_cl10, dims = 1:30, verbose = FALSE)

# Multiple resolutions for exploration
for (res in c(0.2, 0.4, 0.6, 0.8)) {
  obj_cl10 <- FindClusters(obj_cl10, resolution = res, verbose = FALSE)
}

# Use resolution 0.4 as default local subcluster label
default_res_col <- "SCT_snn_res.0.4"
if (!default_res_col %in% colnames(obj_cl10@meta.data)) {
  # Fallback to whichever resolution column was created
  res_cols <- grep("snn_res", colnames(obj_cl10@meta.data), value = TRUE)
  default_res_col <- res_cols[length(res_cols)]
}
obj_cl10$cl10_subcluster <- paste0("cl10_s", obj_cl10@meta.data[[default_res_col]])

obj_cl10 <- RunUMAP(obj_cl10, dims = 1:30, reduction.name = "umap_cl10", reduction.key = "cl10UMAP_", verbose = FALSE)

saveRDS(obj_cl10,
        file.path(out_proc, "AT_Shoot_rege_cl10_subclustered_v2_7.rds"))

# Export subcluster sizes and time composition
sub_size <- obj_cl10@meta.data |>
  dplyr::count(cl10_subcluster, name = "n_cells") |>
  dplyr::arrange(desc(n_cells))

write.csv(sub_size,
          file.path(out_tab, "v2_7_cl10_subcluster_sizes.csv"),
          row.names = FALSE)

sub_time <- obj_cl10@meta.data |>
  dplyr::count(cl10_subcluster, timepoint, name = "n") |>
  dplyr::group_by(cl10_subcluster) |>
  dplyr::mutate(proportion_within_subcluster = n / sum(n)) |>
  dplyr::ungroup()

write.csv(sub_time,
          file.path(out_tab, "v2_7_cl10_subcluster_timepoint_composition.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 2. Curated gene panel for local cl10 interpretation
# ------------------------------------------------------------------

gene_panel <- data.frame(
  symbol = c(
    # upstream competence / root-primordium-like
    "WOX11", "LBD16", "LBD29", "WOX5",
    "PLT1", "PLT2", "PLT3", "PLT5", "PLT7",
    "ARR1", "ARR10", "ARR12",

    # shoot founder / SAM initiation
    "WUS", "STM", "CLV3", "CLV1", "CLV2",
    "CUC1", "CUC2", "CUC3",
    "ESR1", "DRN", "ESR2",

    # negative / repressors
    "WOX13", "ARR16", "ARR5", "ARR7", "TCP3", "TCP4",

    # maturation / photosynthesis controls
    "RBCS1A", "CAB1", "CAB2"
  ),
  group = c(
    rep("root_primordium_competence", 12),
    rep("SAM_initiation", 11),
    rep("negative_regulators", 6),
    rep("photosynthetic_maturation", 3)
  ),
  stringsAsFactors = FALSE
) |>
  dplyr::distinct(symbol, .keep_all = TRUE)

write.csv(gene_panel,
          file.path(out_tab, "v2_7_cl10_subcluster_gene_panel.csv"),
          row.names = FALSE)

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

features_all <- rownames(obj_cl10)

gene_table <- gene_table |>
  dplyr::mutate(
    available_by_symbol = symbol %in% features_all,
    available_by_tair = tair %in% features_all,
    feature_used = dplyr::case_when(
      available_by_symbol ~ symbol,
      available_by_tair ~ tair,
      TRUE ~ NA_character_
    ),
    available = !is.na(feature_used)
  )

write.csv(gene_table,
          file.path(out_tab, "v2_7_cl10_subcluster_gene_mapping.csv"),
          row.names = FALSE)

available_genes <- gene_table |>
  dplyr::filter(available) |>
  dplyr::distinct(symbol, group, feature_used, .keep_all = TRUE)

missing_genes <- gene_table |>
  dplyr::filter(!available) |>
  dplyr::distinct(symbol, group, tair)

write.csv(available_genes,
          file.path(out_tab, "v2_7_cl10_subcluster_genes_available.csv"),
          row.names = FALSE)

write.csv(missing_genes,
          file.path(out_tab, "v2_7_cl10_subcluster_genes_missing.csv"),
          row.names = FALSE)

message("Available genes: ", nrow(available_genes))
message("Missing genes: ", nrow(missing_genes))

features_panel <- unique(available_genes$feature_used)

# ------------------------------------------------------------------
# 3. Average expression by cl10 subcluster
# ------------------------------------------------------------------

Idents(obj_cl10) <- "cl10_subcluster"

avg <- AverageExpression(
  obj_cl10,
  assays = "SCT",
  features = features_panel,
  group.by = "cl10_subcluster",
  layer = "data",
  return.seurat = FALSE
)$SCT

feature_to_symbol <- available_genes |>
  dplyr::select(feature_used, symbol, group) |>
  dplyr::distinct()

avg_df <- as.data.frame(avg)
avg_df$feature_used <- rownames(avg_df)
avg_df <- avg_df |>
  dplyr::left_join(feature_to_symbol, by = "feature_used") |>
  dplyr::relocate(symbol, group, feature_used)

write.csv(avg_df,
          file.path(out_tab, "v2_7_cl10_subcluster_gene_expression.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 4. Percent expressing and co-expression flags
# ------------------------------------------------------------------

expr_mat <- GetAssayData(obj_cl10, assay = "SCT", layer = "data")
expr_mat <- expr_mat[features_panel, , drop = FALSE]

meta <- obj_cl10@meta.data
meta$cell <- rownames(meta)

pct_list <- list()
for (f in features_panel) {
  vals <- expr_mat[f, ]
  df <- data.frame(
    expression = as.numeric(vals),
    cl10_subcluster = meta$cl10_subcluster,
    timepoint = meta$timepoint,
    sample_id = meta$sample_id,
    stringsAsFactors = FALSE
  )
  pct <- df |>
    dplyr::group_by(cl10_subcluster) |>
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
          file.path(out_tab, "v2_7_cl10_subcluster_percent_expressing.csv"),
          row.names = FALSE)

get_expr_by_symbol <- function(symbol) {
  feat <- feature_to_symbol$feature_used[match(symbol, feature_to_symbol$symbol)]
  if (is.na(feat) || !(feat %in% rownames(expr_mat))) {
    return(rep(NA_real_, ncol(expr_mat)))
  }
  as.numeric(expr_mat[feat, ])
}

co_df <- meta |>
  dplyr::select(cell, cl10_subcluster, timepoint, sample_id)

key_syms <- c("WUS", "STM", "CLV3", "CUC1", "CUC2", "ARR12", "PLT7", "WOX11", "WOX5", "WOX13", "ESR1", "DRN")
for (sym in key_syms) {
  co_df[[sym]] <- get_expr_by_symbol(sym)
  co_df[[paste0(sym, "_pos")]] <- !is.na(co_df[[sym]]) & co_df[[sym]] > 0
}

# Co-expression flags
flag_defs <- list(
  WUS_STM = c("WUS_pos", "STM_pos"),
  WUS_CLV3 = c("WUS_pos", "CLV3_pos"),
  WUS_CUC2 = c("WUS_pos", "CUC2_pos"),
  STM_CUC2 = c("STM_pos", "CUC2_pos"),
  WUS_STM_CUC2 = c("WUS_pos", "STM_pos", "CUC2_pos"),
  WUS_STM_CLV3 = c("WUS_pos", "STM_pos", "CLV3_pos"),
  ARR12_PLT7_WOX11 = c("ARR12_pos", "PLT7_pos", "WOX11_pos"),
  WOX11_WOX5_PLT7 = c("WOX11_pos", "WOX5_pos", "PLT7_pos")
)

for (nm in names(flag_defs)) {
  cols <- flag_defs[[nm]]
  if (all(cols %in% colnames(co_df))) {
    co_df[[nm]] <- apply(co_df[, cols, drop = FALSE], 1, all)
  }
}

if (all(c("WUS_pos", "STM_pos", "CUC2_pos", "WOX11_pos") %in% colnames(co_df))) {
  co_df$WUS_STM_CUC2_WOX11neg <- co_df$WUS_pos & co_df$STM_pos & co_df$CUC2_pos & !co_df$WOX11_pos
}

write.csv(co_df,
          file.path(out_tab, "v2_7_cl10_cell_level_expression_flags.csv"),
          row.names = FALSE)

binary_cols <- names(co_df)[sapply(co_df, is.logical)]
co_summary <- list()
for (flag in binary_cols) {
  tmp <- co_df |>
    dplyr::group_by(cl10_subcluster) |>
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
          file.path(out_tab, "v2_7_cl10_coexpression_summary_by_subcluster.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 5. WUS-positive versus WUS-negative comparison inside cl10
# ------------------------------------------------------------------

if ("WUS_pos" %in% colnames(co_df)) {
  obj_cl10$WUS_status <- ifelse(co_df$WUS_pos[match(colnames(obj_cl10), co_df$cell)],
                                "WUS_positive", "WUS_negative")
  Idents(obj_cl10) <- "WUS_status"

  n_wus_pos <- sum(obj_cl10$WUS_status == "WUS_positive", na.rm = TRUE)
  message("WUS-positive cl10 cells: ", n_wus_pos)

  if (n_wus_pos >= 10) {
    wus_markers <- FindMarkers(
      obj_cl10,
      ident.1 = "WUS_positive",
      ident.2 = "WUS_negative",
      only.pos = TRUE,
      min.pct = 0.05,
      logfc.threshold = 0.1
    )
    wus_markers$gene <- rownames(wus_markers)
    wus_markers <- wus_markers |>
      dplyr::arrange(desc(avg_log2FC))

    write.csv(wus_markers,
              file.path(out_tab, "v2_7_cl10_WUS_positive_markers.csv"),
              row.names = FALSE)
  } else {
    message("Too few WUS-positive cells for reliable WUS+ vs WUS- marker test.")
  }
}

# ------------------------------------------------------------------
# 6. Figures
# ------------------------------------------------------------------

# UMAP local
pdf(file.path(out_fig, "v2_7_cl10_local_umap_subclusters.pdf"), width = 7, height = 6)
print(DimPlot(obj_cl10, reduction = "umap_cl10", group.by = "cl10_subcluster", label = TRUE) +
        ggtitle("cl10 local subclusters"))
dev.off()

pdf(file.path(out_fig, "v2_7_cl10_local_umap_timepoint.pdf"), width = 7, height = 6)
print(DimPlot(obj_cl10, reduction = "umap_cl10", group.by = "timepoint") +
        ggtitle("cl10 local UMAP by timepoint"))
dev.off()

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

pdf(file.path(out_fig, "v2_7_cl10_subcluster_gene_heatmap.pdf"),
    width = 8, height = max(7, length(features_panel) * 0.3))
pheatmap(
  mat_z,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_row = row_anno,
  main = "cl10 subcluster gene expression"
)
dev.off()

# coexpression plot
plot_flags <- co_summary_df |>
  dplyr::filter(flag %in% c("WUS_pos", "STM_pos", "CLV3_pos", "CUC2_pos",
                            "WUS_STM", "WUS_STM_CUC2",
                            "ARR12_PLT7_WOX11", "WOX11_WOX5_PLT7"))

if (nrow(plot_flags) > 0) {
  p_co <- ggplot(plot_flags, aes(x = cl10_subcluster,
                                 y = pct_positive,
                                 color = flag,
                                 group = flag)) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    theme_bw(base_size = 12) +
    labs(title = "cl10 subcluster marker positivity and co-expression",
         x = "cl10 subcluster",
         y = "Percent positive cells") +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  ggsave(file.path(out_fig, "v2_7_cl10_coexpression_percentages.pdf"),
         p_co, width = 10, height = 5)
}

# FeaturePlots local for key genes
key_feats <- feature_to_symbol$feature_used[match(key_syms, feature_to_symbol$symbol)]
key_feats <- key_feats[!is.na(key_feats)]

if (length(key_feats) > 0) {
  pdf(file.path(out_fig, "v2_7_cl10_local_featureplots_key_genes.pdf"),
      width = 12, height = 10)
  print(FeaturePlot(obj_cl10, features = key_feats, reduction = "umap_cl10", ncol = 3))
  dev.off()
}

# DotPlot
pdf(file.path(out_fig, "v2_7_cl10_subcluster_gene_dotplot.pdf"),
    width = max(10, length(features_panel) * 0.33), height = 6)
print(
  DotPlot(obj_cl10, features = features_panel, group.by = "cl10_subcluster") +
    RotatedAxis() +
    ggtitle("cl10 subcluster expression of competence and SAM-initiation genes",
            subtitle = "WOX5 included; ATML1 and MYB31 excluded")
)
dev.off()

message("Done.")
message("Main outputs:")
message("  outputs/tables/v2_7_cl10_subcluster_sizes.csv")
message("  outputs/tables/v2_7_cl10_subcluster_gene_expression.csv")
message("  outputs/tables/v2_7_cl10_subcluster_percent_expressing.csv")
message("  outputs/tables/v2_7_cl10_coexpression_summary_by_subcluster.csv")
message("  outputs/tables/v2_7_cl10_WUS_positive_markers.csv (if enough WUS+ cells)")
message("Figures:")
message("  outputs/figures/v2_7_cl10_local_umap_subclusters.pdf")
message("  outputs/figures/v2_7_cl10_subcluster_gene_heatmap.pdf")
message("  outputs/figures/v2_7_cl10_coexpression_percentages.pdf")
message("  outputs/figures/v2_7_cl10_local_featureplots_key_genes.pdf")
