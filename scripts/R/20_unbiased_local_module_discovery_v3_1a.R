#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(Matrix)
  library(clusterProfiler)
  library(org.At.tair.db)
  library(AnnotationDbi)
})

# ------------------------------------------------------------------
# V3.1a Unbiased local module discovery
#
# Principle:
#   - Use a biologically relevant cell neighborhood:
#       cl4, cl0, cl3, cl2, cl17, cl10, cl11, cl21, cl5
#   - Within this neighborhood, discover gene modules without using
#     predefined marker genes.
#   - No ATML1, MYB31, VLCFA, WUS, STM, cell-cycle genes, or other
#     hypothesis genes are used for module discovery.
#   - Post-hoc annotation is exported separately.
# ------------------------------------------------------------------

input_rds_v3 <- "data/processed/AT_Shoot_rege_with_V3_founder_scores.rds"
input_rds_base <- "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"
input_rds <- if (file.exists(input_rds_v3)) input_rds_v3 else input_rds_base

cl10_sub_rds <- "data/processed/AT_Shoot_rege_cl10_subclustered_v2_7.rds"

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

# Add cl10 subcluster labels if available.
obj$cl10_subcluster <- NA_character_

if (file.exists(cl10_sub_rds)) {
  message("Adding cl10 subcluster labels from: ", cl10_sub_rds)
  cl10_obj <- readRDS(cl10_sub_rds)
  if ("cl10_subcluster" %in% colnames(cl10_obj@meta.data)) {
    common_cells <- intersect(colnames(obj), colnames(cl10_obj))
    obj$cl10_subcluster[match(common_cells, colnames(obj))] <-
      cl10_obj$cl10_subcluster[match(common_cells, colnames(cl10_obj))]
  }
}

# ------------------------------------------------------------------
# 1. Select local transition/founder neighborhood
# ------------------------------------------------------------------
focus_clusters <- c("4", "0", "3", "2", "17", "10", "11", "21", "5")
focus_labels <- paste0("cl", focus_clusters)

obj_focus <- subset(obj, idents = focus_clusters)
DefaultAssay(obj_focus) <- "SCT"
Idents(obj_focus) <- "seurat_clusters"

obj_focus$global_cluster <- paste0("cl", as.character(obj_focus$seurat_clusters))

message("Focused cells: ", ncol(obj_focus))
message("Focused clusters: ", paste(focus_labels, collapse = ", "))

# ------------------------------------------------------------------
# 2. Local re-embedding and unsupervised reclustering
# ------------------------------------------------------------------
features_pca <- VariableFeatures(obj_focus)
if (length(features_pca) < 1000) {
  features_pca <- VariableFeatures(obj)
}
features_pca <- features_pca[features_pca %in% rownames(obj_focus)]
features_pca <- head(features_pca, 3000)

message("Using ", length(features_pca), " variable features for local PCA.")

obj_focus <- RunPCA(obj_focus, features = features_pca, verbose = FALSE)
obj_focus <- FindNeighbors(obj_focus, dims = 1:30, verbose = FALSE)

for (res in c(0.2, 0.4, 0.6, 0.8)) {
  obj_focus <- FindClusters(obj_focus, resolution = res, verbose = FALSE)
}

local_res_col <- "SCT_snn_res.0.6"
if (!local_res_col %in% colnames(obj_focus@meta.data)) {
  res_cols <- grep("snn_res", colnames(obj_focus@meta.data), value = TRUE)
  local_res_col <- res_cols[length(res_cols)]
}

obj_focus$local_module_cluster <- paste0("L", obj_focus@meta.data[[local_res_col]])

obj_focus <- RunUMAP(
  obj_focus,
  dims = 1:30,
  reduction.name = "umap_local_v3_1a",
  reduction.key = "localUMAP_",
  verbose = FALSE
)

saveRDS(obj_focus,
        file.path(out_proc, "AT_Shoot_rege_V3_1a_local_module_neighborhood.rds"))

# Local cluster composition
local_cluster_summary <- obj_focus@meta.data |>
  dplyr::count(local_module_cluster, global_cluster, timepoint, name = "n") |>
  dplyr::group_by(local_module_cluster) |>
  dplyr::mutate(proportion_within_local_cluster = n / sum(n)) |>
  dplyr::ungroup()

write.csv(local_cluster_summary,
          file.path(out_tab, "v3_1a_local_cluster_composition.csv"),
          row.names = FALSE)

local_cluster_sizes <- obj_focus@meta.data |>
  dplyr::count(local_module_cluster, name = "n_cells") |>
  dplyr::arrange(desc(n_cells))

write.csv(local_cluster_sizes,
          file.path(out_tab, "v3_1a_local_cluster_sizes.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 3. Unbiased pseudobulk expression by local module cluster
# ------------------------------------------------------------------
# Use highly variable genes only; no marker list.
hvg <- features_pca
hvg <- hvg[hvg %in% rownames(obj_focus)]

avg <- AverageExpression(
  obj_focus,
  assays = "SCT",
  features = hvg,
  group.by = "local_module_cluster",
  layer = "data",
  return.seurat = FALSE
)$SCT

write.csv(as.data.frame(avg),
          file.path(out_tab, "v3_1a_local_cluster_pseudobulk_expression_HVG.csv"))

# Z-score genes across local clusters.
mat <- as.matrix(avg)
mat_z <- t(scale(t(mat)))
mat_z[is.na(mat_z)] <- 0

# Select top dynamic genes across local clusters.
gene_dynamic_range <- apply(mat_z, 1, function(x) max(x) - min(x))
n_dynamic <- min(1500, length(gene_dynamic_range))
dynamic_genes <- names(sort(gene_dynamic_range, decreasing = TRUE))[seq_len(n_dynamic)]

dyn_mat <- mat_z[dynamic_genes, , drop = FALSE]

write.csv(data.frame(
  gene = dynamic_genes,
  dynamic_range = gene_dynamic_range[dynamic_genes],
  stringsAsFactors = FALSE
), file.path(out_tab, "v3_1a_top_dynamic_genes_unbiased.csv"),
row.names = FALSE)

# ------------------------------------------------------------------
# 4. Unbiased gene-module discovery by k-means
# ------------------------------------------------------------------
set.seed(42)

# Use k = 10 as default; enough to separate broad dynamic programs.
k_modules <- 10
km <- kmeans(dyn_mat, centers = k_modules, nstart = 50)

module_df <- data.frame(
  gene = rownames(dyn_mat),
  module = paste0("U", km$cluster),
  dynamic_range = gene_dynamic_range[rownames(dyn_mat)],
  stringsAsFactors = FALSE
)

write.csv(module_df,
          file.path(out_tab, "v3_1a_unbiased_local_module_gene_membership.csv"),
          row.names = FALSE)

# Module profiles across local clusters.
module_profile <- dyn_mat |>
  as.data.frame() |>
  dplyr::mutate(gene = rownames(dyn_mat)) |>
  dplyr::left_join(module_df[, c("gene", "module")], by = "gene") |>
  tidyr::pivot_longer(
    cols = -c(gene, module),
    names_to = "local_module_cluster",
    values_to = "zscore"
  ) |>
  dplyr::group_by(module, local_module_cluster) |>
  dplyr::summarise(
    mean_zscore = mean(zscore),
    .groups = "drop"
  )

write.csv(module_profile,
          file.path(out_tab, "v3_1a_unbiased_local_module_profile_by_local_cluster.csv"),
          row.names = FALSE)

# Peak local cluster and top genes per module.
module_peak <- module_profile |>
  dplyr::group_by(module) |>
  dplyr::slice_max(order_by = mean_zscore, n = 1, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::rename(peak_local_cluster = local_module_cluster,
                peak_mean_zscore = mean_zscore)

module_top_genes <- module_df |>
  dplyr::group_by(module) |>
  dplyr::arrange(desc(dynamic_range), .by_group = TRUE) |>
  dplyr::slice_head(n = 100) |>
  dplyr::ungroup()

write.csv(module_top_genes,
          file.path(out_tab, "v3_1a_unbiased_local_module_top100_genes.csv"),
          row.names = FALSE)

module_summary <- module_df |>
  dplyr::count(module, name = "n_genes") |>
  dplyr::left_join(module_peak, by = "module")

write.csv(module_summary,
          file.path(out_tab, "v3_1a_unbiased_local_module_summary.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 5. Module scores per single cell
# ------------------------------------------------------------------
expr_mat <- GetAssayData(obj_focus, assay = "SCT", layer = "data")

for (m in sort(unique(module_df$module))) {
  genes <- module_df$gene[module_df$module == m]
  genes <- genes[genes %in% rownames(expr_mat)]
  if (length(genes) > 0) {
    obj_focus[[paste0("module_", m, "_score")]] <- Matrix::colMeans(expr_mat[genes, , drop = FALSE])
  }
}

module_score_cols <- grep("^module_U.*_score$", colnames(obj_focus@meta.data), value = TRUE)

score_export <- obj_focus@meta.data |>
  dplyr::mutate(
    cell = rownames(obj_focus@meta.data),
    global_cluster = paste0("cl", as.character(seurat_clusters))
  ) |>
  dplyr::select(
    cell, global_cluster, local_module_cluster, timepoint, sample_id,
    cl10_subcluster,
    dplyr::any_of(c("root_competence_score", "shoot_founder_score",
                    "root_to_shoot_switch_score", "founder_high_switch_positive")),
    dplyr::all_of(module_score_cols)
  )

write.csv(score_export,
          file.path(out_tab, "v3_1a_single_cell_unbiased_module_scores.csv"),
          row.names = FALSE)

# Summary of modules by global cluster and founder-high cells.
module_score_long <- score_export |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(module_score_cols),
    names_to = "module_score",
    values_to = "score"
  ) |>
  dplyr::mutate(
    module = gsub("^module_|_score$", "", module_score)
  )

module_by_global_cluster <- module_score_long |>
  dplyr::group_by(module, global_cluster) |>
  dplyr::summarise(
    mean_score = mean(score, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(module_by_global_cluster,
          file.path(out_tab, "v3_1a_module_scores_by_global_cluster.csv"),
          row.names = FALSE)

if ("founder_high_switch_positive" %in% colnames(score_export)) {
  module_by_founder_status <- module_score_long |>
    dplyr::group_by(module, founder_high_switch_positive) |>
    dplyr::summarise(
      mean_score = mean(score, na.rm = TRUE),
      .groups = "drop"
    )

  write.csv(module_by_founder_status,
            file.path(out_tab, "v3_1a_module_scores_by_founder_high_status.csv"),
            row.names = FALSE)
}

if ("cl10_subcluster" %in% colnames(score_export)) {
  module_by_cl10_sub <- module_score_long |>
    dplyr::filter(!is.na(cl10_subcluster)) |>
    dplyr::group_by(module, cl10_subcluster) |>
    dplyr::summarise(
      mean_score = mean(score, na.rm = TRUE),
      .groups = "drop"
    )

  write.csv(module_by_cl10_sub,
            file.path(out_tab, "v3_1a_module_scores_by_cl10_subcluster.csv"),
            row.names = FALSE)
}

saveRDS(obj_focus,
        file.path(out_proc, "AT_Shoot_rege_V3_1a_local_modules_scored.rds"))

# ------------------------------------------------------------------
# 6. GO enrichment per unbiased module
# ------------------------------------------------------------------
# This is post-hoc interpretation, not module discovery.
go_all <- list()

for (m in sort(unique(module_df$module))) {
  genes <- module_top_genes |>
    dplyr::filter(module == m) |>
    dplyr::pull(gene) |>
    unique()

  ego <- tryCatch({
    enrichGO(
      gene = genes,
      OrgDb = org.At.tair.db,
      keyType = "TAIR",
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.2,
      qvalueCutoff = 0.2,
      readable = FALSE
    )
  }, error = function(e) NULL)

  if (!is.null(ego)) {
    go_df <- as.data.frame(ego)
    if (nrow(go_df) > 0) {
      go_df$module <- m
      go_all[[m]] <- go_df
    }
  }
}

if (length(go_all) > 0) {
  go_combined <- dplyr::bind_rows(go_all)
  write.csv(go_combined,
            file.path(out_tab, "v3_1a_unbiased_local_module_GO_BP.csv"),
            row.names = FALSE)

  go_top <- go_combined |>
    dplyr::group_by(module) |>
    dplyr::arrange(p.adjust, .by_group = TRUE) |>
    dplyr::slice_head(n = 10) |>
    dplyr::ungroup()

  write.csv(go_top,
            file.path(out_tab, "v3_1a_unbiased_local_module_GO_BP_top10.csv"),
            row.names = FALSE)
} else {
  message("No significant GO BP terms detected at the selected cutoff.")
}

# ------------------------------------------------------------------
# 7. Post-hoc gene-name annotation
# ------------------------------------------------------------------
# Map top module genes to SYMBOL/GENENAME for interpretation.
top_tair <- unique(module_top_genes$gene)

symbol_map <- AnnotationDbi::mapIds(
  org.At.tair.db,
  keys = top_tair,
  keytype = "TAIR",
  column = "SYMBOL",
  multiVals = "first"
)

genename_map <- AnnotationDbi::mapIds(
  org.At.tair.db,
  keys = top_tair,
  keytype = "TAIR",
  column = "GENENAME",
  multiVals = "first"
)

module_top_genes_annotated <- module_top_genes |>
  dplyr::mutate(
    SYMBOL = unname(symbol_map[gene]),
    GENENAME = unname(genename_map[gene])
  )

write.csv(module_top_genes_annotated,
          file.path(out_tab, "v3_1a_unbiased_local_module_top100_genes_annotated.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 8. Figures
# ------------------------------------------------------------------
# Local UMAP plots
pdf(file.path(out_fig, "v3_1a_local_umap_by_global_cluster.pdf"), width = 7, height = 6)
print(DimPlot(obj_focus, reduction = "umap_local_v3_1a", group.by = "global_cluster", label = TRUE) +
        ggtitle("V3.1a local neighborhood UMAP by global cluster"))
dev.off()

pdf(file.path(out_fig, "v3_1a_local_umap_by_local_cluster.pdf"), width = 7, height = 6)
print(DimPlot(obj_focus, reduction = "umap_local_v3_1a", group.by = "local_module_cluster", label = TRUE) +
        ggtitle("V3.1a local neighborhood UMAP by unbiased local cluster"))
dev.off()

pdf(file.path(out_fig, "v3_1a_local_umap_by_timepoint.pdf"), width = 7, height = 6)
print(DimPlot(obj_focus, reduction = "umap_local_v3_1a", group.by = "timepoint") +
        ggtitle("V3.1a local neighborhood UMAP by timepoint"))
dev.off()

if ("founder_high_switch_positive" %in% colnames(obj_focus@meta.data)) {
  pdf(file.path(out_fig, "v3_1a_local_umap_by_founder_high_status.pdf"), width = 7, height = 6)
  print(DimPlot(obj_focus, reduction = "umap_local_v3_1a", group.by = "founder_high_switch_positive") +
          ggtitle("Founder-high / switch-positive cells in local neighborhood"))
  dev.off()
}

# Module heatmap
ord <- order(km$cluster)
pdf(file.path(out_fig, "v3_1a_unbiased_local_module_gene_heatmap.pdf"), width = 8, height = 12)
pheatmap(
  dyn_mat[ord, , drop = FALSE],
  cluster_rows = FALSE,
  cluster_cols = TRUE,
  show_rownames = FALSE,
  main = "Unbiased local gene modules across local clusters"
)
dev.off()

# Module profile plot
p_profile <- ggplot(module_profile,
                    aes(x = local_module_cluster,
                        y = mean_zscore,
                        group = module,
                        color = module)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  theme_bw(base_size = 12) +
  labs(title = "Unbiased local module profiles",
       x = "Local module cluster",
       y = "Mean z-score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_fig, "v3_1a_unbiased_local_module_profiles.pdf"),
       p_profile, width = 10, height = 5)

# Module scores by global cluster heatmap
module_global_wide <- module_by_global_cluster |>
  tidyr::pivot_wider(names_from = global_cluster, values_from = mean_score, values_fill = 0)

module_global_mat <- as.matrix(module_global_wide[, -1, drop = FALSE])
rownames(module_global_mat) <- module_global_wide$module

module_global_z <- t(scale(t(module_global_mat)))
module_global_z[is.na(module_global_z)] <- 0

pdf(file.path(out_fig, "v3_1a_module_scores_by_global_cluster_heatmap.pdf"), width = 10, height = 6)
pheatmap(
  module_global_z,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "Unbiased module scores by global cluster"
)
dev.off()

# Module scores feature plots
if (length(module_score_cols) > 0) {
  score_features <- head(module_score_cols, 10)
  pdf(file.path(out_fig, "v3_1a_unbiased_module_score_featureplots.pdf"), width = 12, height = 10)
  print(FeaturePlot(obj_focus, features = score_features, reduction = "umap_local_v3_1a", ncol = 3))
  dev.off()
}

message("Done.")
message("Main outputs:")
message("  outputs/tables/v3_1a_unbiased_local_module_gene_membership.csv")
message("  outputs/tables/v3_1a_unbiased_local_module_summary.csv")
message("  outputs/tables/v3_1a_unbiased_local_module_top100_genes_annotated.csv")
message("  outputs/tables/v3_1a_unbiased_local_module_GO_BP.csv")
message("  outputs/tables/v3_1a_module_scores_by_global_cluster.csv")
message("  outputs/tables/v3_1a_module_scores_by_founder_high_status.csv")
message("  outputs/tables/v3_1a_module_scores_by_cl10_subcluster.csv")
message("Figures:")
message("  outputs/figures/v3_1a_local_umap_by_global_cluster.pdf")
message("  outputs/figures/v3_1a_unbiased_local_module_gene_heatmap.pdf")
message("  outputs/figures/v3_1a_module_scores_by_global_cluster_heatmap.pdf")
