#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(pheatmap)
})

input_rds <- "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"
out_tab <- "outputs/tables"
out_fig <- "outputs/figures"

dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

message("Reading object: ", input_rds)
obj <- readRDS(input_rds)

if (!"timepoint" %in% colnames(obj@meta.data)) {
  obj$timepoint <- obj@meta.data$origin
}
if (!"sample_id" %in% colnames(obj@meta.data)) {
  obj$sample_id <- obj@meta.data$orig.ident
}

DefaultAssay(obj) <- "SCT"
Idents(obj) <- "seurat_clusters"

# ------------------------------------------------------------
# 1. cl0 vs all other clusters marker analysis
# ------------------------------------------------------------
message("Finding cl0 markers vs all other cells...")

cl0_markers <- FindMarkers(
  obj,
  ident.1 = "0",
  ident.2 = NULL,
  only.pos = TRUE,
  min.pct = 0.10,
  logfc.threshold = 0.25
)

cl0_markers$gene <- rownames(cl0_markers)
cl0_markers <- cl0_markers %>%
  arrange(desc(avg_log2FC))

write.csv(cl0_markers,
          file.path(out_tab, "v2_1_cl0_markers_vs_all.csv"),
          row.names = FALSE)

write.csv(head(cl0_markers, 100),
          file.path(out_tab, "v2_1_cl0_top100_markers.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# 2. cl0 abundance by timepoint and sample
# ------------------------------------------------------------
meta <- obj@meta.data %>%
  mutate(
    is_cl0 = as.character(seurat_clusters) == "0",
    seurat_clusters = as.character(seurat_clusters)
  )

cl0_time <- meta %>%
  count(timepoint, is_cl0, name = "n") %>%
  group_by(timepoint) %>%
  mutate(proportion = n / sum(n)) %>%
  ungroup()

write.csv(cl0_time,
          file.path(out_tab, "v2_1_cl0_timepoint_abundance.csv"),
          row.names = FALSE)

cl0_sample <- meta %>%
  count(sample_id, timepoint, is_cl0, name = "n") %>%
  group_by(sample_id) %>%
  mutate(proportion = n / sum(n)) %>%
  ungroup()

write.csv(cl0_sample,
          file.path(out_tab, "v2_1_cl0_sample_abundance.csv"),
          row.names = FALSE)

p_time <- cl0_time %>%
  filter(is_cl0) %>%
  ggplot(aes(x = timepoint, y = proportion, group = 1)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_bw(base_size = 12) +
  labs(title = "cl0 abundance over time",
       x = "Timepoint", y = "Proportion of cells")

ggsave(file.path(out_fig, "v2_1_cl0_abundance_over_time.pdf"),
       p_time, width = 7, height = 5)

p_sample <- cl0_sample %>%
  filter(is_cl0) %>%
  ggplot(aes(x = sample_id, y = proportion, fill = timepoint)) +
  geom_col(width = 0.75) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_bw(base_size = 11) +
  labs(title = "cl0 abundance by replicate",
       x = "Sample / replicate", y = "Proportion of cells") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_fig, "v2_1_cl0_abundance_by_replicate.pdf"),
       p_sample, width = 10, height = 5)

# ------------------------------------------------------------
# 3. Marker gene panels for interpretation
# ------------------------------------------------------------
candidate_genes <- c(
  # shoot meristem / shoot identity
  "WUS", "STM", "CLV3", "CUC1", "CUC2", "ATML1", "MYB31",
  # root / pluripotency / regeneration candidates
  "WOX5", "PLT1", "PLT2", "SCR", "SHR", "LBD16", "LBD29",
  # hormone and wound/regeneration
  "WIND1", "WIND2", "WIND3", "ESR1", "ESR2",
  "ARF5", "ARF7", "ARF19", "IAA14", "IAA28", "YUC1", "YUC4", "TAA1",
  # cell cycle / proliferation
  "CYCB1;1", "CYCB1;2", "CYCA2;1", "CDKB1;1", "CDKB2;1",
  # redox / stress examples
  "ZAT10", "ZAT12", "APX1", "CAT2"
)

available <- candidate_genes[candidate_genes %in% rownames(obj)]
missing <- setdiff(candidate_genes, available)

write.csv(data.frame(gene = available),
          file.path(out_tab, "v2_1_cl0_candidate_genes_available.csv"),
          row.names = FALSE)
write.csv(data.frame(gene = missing),
          file.path(out_tab, "v2_1_cl0_candidate_genes_missing.csv"),
          row.names = FALSE)

if (length(available) > 0) {
  # DotPlot across backbone clusters plus cl0 neighbors.
  clusters_of_interest <- c("4", "0", "3", "2", "1", "5")
  obj_sub <- subset(obj, idents = clusters_of_interest)
  Idents(obj_sub) <- "seurat_clusters"

  pdf(file.path(out_fig, "v2_1_cl0_candidate_marker_dotplot_backbone.pdf"),
      width = max(8, length(available) * 0.35), height = 5)
  print(DotPlot(obj_sub, features = available) +
          RotatedAxis() +
          ggtitle("Candidate marker expression across backbone clusters"))
  dev.off()

  # FeaturePlots for available genes, limit to first 24 to avoid huge PDF.
  genes_to_plot <- head(available, 24)
  pdf(file.path(out_fig, "v2_1_cl0_candidate_marker_featureplots.pdf"),
      width = 12, height = 10)
  print(FeaturePlot(obj, features = genes_to_plot, reduction = "umap", ncol = 4))
  dev.off()
}

# ------------------------------------------------------------
# 4. Expression of cl0 top markers along backbone
# ------------------------------------------------------------
top_cl0 <- head(cl0_markers$gene, 30)
backbone_clusters <- c("4", "0", "3", "2", "1", "5")

avg <- AverageExpression(
  subset(obj, idents = backbone_clusters),
  assays = "SCT",
  features = top_cl0,
  group.by = "seurat_clusters",
  slot = "data",
  return.seurat = FALSE
)$SCT

# Handle Seurat g-prefix.
colnames(avg) <- gsub("^g", "", colnames(avg))
avg <- avg[, backbone_clusters[backbone_clusters %in% colnames(avg)], drop = FALSE]
colnames(avg) <- paste0("cl", colnames(avg))

mat <- t(scale(t(as.matrix(avg))))
mat[is.na(mat)] <- 0

pdf(file.path(out_fig, "v2_1_cl0_top30_marker_heatmap_backbone.pdf"),
    width = 6, height = 8)
pheatmap(mat,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         main = "cl0 top markers across candidate backbone")
dev.off()

write.csv(as.data.frame(avg),
          file.path(out_tab, "v2_1_cl0_top30_marker_expression_backbone.csv"))

message("Done.")
message("Main outputs:")
message("  outputs/tables/v2_1_cl0_markers_vs_all.csv")
message("  outputs/tables/v2_1_cl0_top100_markers.csv")
message("  outputs/tables/v2_1_cl0_timepoint_abundance.csv")
message("  outputs/figures/v2_1_cl0_abundance_over_time.pdf")
message("  outputs/figures/v2_1_cl0_candidate_marker_dotplot_backbone.pdf")
message("  outputs/figures/v2_1_cl0_top30_marker_heatmap_backbone.pdf")
