#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(Matrix)
  library(ggrepel)
})

input_rds <- "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"
dynamic_csv <- "outputs/tables/dynamic_cluster_classification.csv"

out_tab <- "outputs/tables"
out_fig <- "outputs/figures"
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

message("Reading object: ", input_rds)
obj <- readRDS(input_rds)

dyn <- read.csv(dynamic_csv, stringsAsFactors = FALSE)
dyn$seurat_cluster <- as.character(dyn$seurat_cluster)
dyn$cluster <- paste0("cl", dyn$seurat_cluster)

DefaultAssay(obj) <- "SCT"
var_genes <- VariableFeatures(obj)
if (length(var_genes) > 3000) {
  var_genes <- var_genes[1:3000]
}
message("Using ", length(var_genes), " variable genes.")

Idents(obj) <- "seurat_clusters"

avg <- AverageExpression(
  obj,
  assays = "SCT",
  features = var_genes,
  group.by = "seurat_clusters",
  slot = "data",
  return.seurat = FALSE
)$SCT

# Seurat v5 changes numeric groups to valid names, e.g. 0 -> g0.
raw_cols <- colnames(avg)
cluster_ids <- gsub("^g", "", raw_cols)
cluster_labels <- paste0("cl", cluster_ids)

# Save mapping for reproducibility.
mapping <- data.frame(
  avg_colname = raw_cols,
  seurat_cluster = cluster_ids,
  cluster = cluster_labels,
  stringsAsFactors = FALSE
)
write.csv(mapping, file.path(out_tab, "v1_4_average_expression_cluster_name_mapping.csv"), row.names = FALSE)

write.csv(as.data.frame(avg), file.path(out_tab, "v1_4_cluster_pseudobulk_expression.csv"))

# ------------------------------------------
# 1. Cluster-level pseudobulk PCA
# ------------------------------------------
mat <- t(scale(t(as.matrix(avg))))
mat[is.na(mat)] <- 0

pca <- prcomp(t(mat), center = TRUE, scale. = FALSE)
pca_df <- as.data.frame(pca$x[, 1:5])
pca_df$avg_colname <- rownames(pca_df)

pca_df <- pca_df %>%
  left_join(mapping, by = "avg_colname") %>%
  left_join(dyn, by = c("cluster", "seurat_cluster"))

write.csv(pca_df, file.path(out_tab, "v1_4_cluster_pseudobulk_pca.csv"), row.names = FALSE)

var_explained <- data.frame(
  PC = paste0("PC", seq_along(pca$sdev)),
  variance_explained = (pca$sdev^2) / sum(pca$sdev^2)
)
write.csv(var_explained, file.path(out_tab, "v1_4_pseudobulk_pca_variance.csv"), row.names = FALSE)

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = peak_timepoint, size = peak_proportion, label = cluster)) +
  geom_point(alpha = 0.9) +
  ggrepel::geom_text_repel(size = 3, max.overlaps = 100) +
  theme_bw(base_size = 12) +
  labs(title = "Cluster-level pseudobulk PCA",
       subtitle = "Unbiased PCA using variable genes; no marker genes used",
       x = paste0("PC1 (", round(var_explained$variance_explained[1] * 100, 1), "%)"),
       y = paste0("PC2 (", round(var_explained$variance_explained[2] * 100, 1), "%)"),
       color = "Peak timepoint",
       size = "Peak proportion")

ggsave(file.path(out_fig, "v1_4_cluster_pseudobulk_pca.pdf"), p_pca, width = 8, height = 6)

# ------------------------------------------
# 2. Backbone dynamic gene modules
# ------------------------------------------
backbone_cl <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5")
backbone_map <- mapping %>% filter(cluster %in% backbone_cl)
backbone_map$cluster <- factor(backbone_map$cluster, levels = backbone_cl)
backbone_map <- backbone_map %>% arrange(cluster)

message("Backbone clusters found: ", paste(backbone_map$cluster, collapse = " -> "))
message("Backbone avg columns: ", paste(backbone_map$avg_colname, collapse = " -> "))

if (nrow(backbone_map) < 3) {
  stop("Fewer than 3 backbone clusters found in AverageExpression columns. Check mapping file.")
}

backbone_mat <- mat[, backbone_map$avg_colname, drop = FALSE]
colnames(backbone_mat) <- as.character(backbone_map$cluster)

gene_range <- apply(backbone_mat, 1, function(x) max(x) - min(x))
top_dynamic_genes <- names(sort(gene_range, decreasing = TRUE))[1:min(500, length(gene_range))]

dyn_mat <- backbone_mat[top_dynamic_genes, , drop = FALSE]

set.seed(42)
k <- 6
km <- kmeans(dyn_mat, centers = k, nstart = 50)

module_df <- data.frame(
  gene = rownames(dyn_mat),
  module = paste0("M", km$cluster),
  dynamic_range = gene_range[rownames(dyn_mat)],
  stringsAsFactors = FALSE
)
write.csv(module_df, file.path(out_tab, "v1_4_backbone_dynamic_gene_modules.csv"), row.names = FALSE)

module_summary <- dyn_mat %>%
  as.data.frame() %>%
  mutate(gene = rownames(dyn_mat)) %>%
  left_join(module_df[, c("gene", "module")], by = "gene") %>%
  pivot_longer(cols = all_of(backbone_cl), names_to = "backbone_state", values_to = "zscore") %>%
  group_by(module, backbone_state) %>%
  summarise(mean_zscore = mean(zscore), .groups = "drop")

module_summary$backbone_state <- factor(module_summary$backbone_state, levels = backbone_cl)
write.csv(module_summary, file.path(out_tab, "v1_4_backbone_module_summary.csv"), row.names = FALSE)

ord <- order(km$cluster)
pdf(file.path(out_fig, "v1_4_backbone_dynamic_gene_heatmap.pdf"), width = 6, height = 10)
pheatmap(dyn_mat[ord, , drop = FALSE],
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         show_rownames = FALSE,
         main = "Top dynamic genes along candidate backbone")
dev.off()

p_mod <- ggplot(module_summary, aes(x = backbone_state,
                                    y = mean_zscore,
                                    group = module,
                                    color = module)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  theme_bw(base_size = 12) +
  labs(title = "Unbiased gene module dynamics along candidate backbone",
       subtitle = "Backbone: cl4 → cl0 → cl3 → cl2 → cl1 → cl5",
       x = "Backbone state",
       y = "Mean z-score") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(file.path(out_fig, "v1_4_backbone_module_trends.pdf"), p_mod, width = 8, height = 5)

message("Done.")
message("Main outputs:")
message("  outputs/tables/v1_4_average_expression_cluster_name_mapping.csv")
message("  outputs/tables/v1_4_cluster_pseudobulk_pca.csv")
message("  outputs/tables/v1_4_backbone_dynamic_gene_modules.csv")
message("  outputs/tables/v1_4_backbone_module_summary.csv")
message("Figures:")
message("  outputs/figures/v1_4_cluster_pseudobulk_pca.pdf")
message("  outputs/figures/v1_4_backbone_dynamic_gene_heatmap.pdf")
message("  outputs/figures/v1_4_backbone_module_trends.pdf")
