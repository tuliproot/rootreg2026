#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(patchwork)
})

input_file <- "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed.rds"
out_fig <- "outputs/figures"
out_tab <- "outputs/tables"

dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)

message("Reading object: ", input_file)
obj <- readRDS(input_file)

# -----------------------------
# 1. Define timepoint and sample
# -----------------------------
obj$timepoint <- obj@meta.data$origin
obj$sample_id <- obj@meta.data$orig.ident

time_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
obj$timepoint <- factor(obj$timepoint, levels = time_order[time_order %in% unique(obj$timepoint)])

# -----------------------------
# 2. Metadata audit
# -----------------------------
metadata_columns <- data.frame(
  column = colnames(obj@meta.data),
  class = sapply(obj@meta.data, function(x) class(x)[1]),
  n_unique = sapply(obj@meta.data, function(x) length(unique(x)))
)
write.csv(metadata_columns, file.path(out_tab, "metadata_columns.csv"), row.names = FALSE)

write.csv(as.data.frame(table(obj$timepoint)),
          file.path(out_tab, "cell_count_by_timepoint.csv"),
          row.names = FALSE)

write.csv(as.data.frame(table(obj$sample_id)),
          file.path(out_tab, "cell_count_by_sample.csv"),
          row.names = FALSE)

# -----------------------------
# 3. Cluster x timepoint summary
# -----------------------------
cluster_time <- obj@meta.data %>%
  count(timepoint, seurat_clusters, name = "n") %>%
  group_by(timepoint) %>%
  mutate(proportion = n / sum(n)) %>%
  ungroup()

write.csv(cluster_time,
          file.path(out_tab, "cluster_timepoint_summary.csv"),
          row.names = FALSE)

cluster_time_wide <- cluster_time %>%
  select(timepoint, seurat_clusters, proportion) %>%
  pivot_wider(names_from = timepoint, values_from = proportion, values_fill = 0)

write.csv(cluster_time_wide,
          file.path(out_tab, "cluster_timepoint_proportion_wide.csv"),
          row.names = FALSE)

# -----------------------------
# 4. Celltype x timepoint summary
# -----------------------------
if ("celltype" %in% colnames(obj@meta.data)) {
  celltype_time <- obj@meta.data %>%
    count(timepoint, celltype, name = "n") %>%
    group_by(timepoint) %>%
    mutate(proportion = n / sum(n)) %>%
    ungroup()

  write.csv(celltype_time,
            file.path(out_tab, "celltype_timepoint_summary.csv"),
            row.names = FALSE)

  celltype_time_wide <- celltype_time %>%
    select(timepoint, celltype, proportion) %>%
    pivot_wider(names_from = timepoint, values_from = proportion, values_fill = 0)

  write.csv(celltype_time_wide,
            file.path(out_tab, "celltype_timepoint_proportion_wide.csv"),
            row.names = FALSE)
}

# -----------------------------
# 5. UMAP plots
# -----------------------------
pdf(file.path(out_fig, "umap_by_timepoint.pdf"), width = 8, height = 6)
print(DimPlot(obj, reduction = "umap", group.by = "timepoint", pt.size = 0.2) +
        ggtitle("UMAP by timepoint"))
dev.off()

pdf(file.path(out_fig, "umap_by_sample.pdf"), width = 9, height = 6)
print(DimPlot(obj, reduction = "umap", group.by = "sample_id", pt.size = 0.2) +
        ggtitle("UMAP by sample / replicate"))
dev.off()

pdf(file.path(out_fig, "umap_by_cluster.pdf"), width = 8, height = 6)
print(DimPlot(obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE, pt.size = 0.2) +
        ggtitle("UMAP by Seurat cluster"))
dev.off()

if ("celltype" %in% colnames(obj@meta.data)) {
  pdf(file.path(out_fig, "umap_by_celltype.pdf"), width = 10, height = 7)
  print(DimPlot(obj, reduction = "umap", group.by = "celltype", label = TRUE, repel = TRUE, pt.size = 0.2) +
          ggtitle("UMAP by existing celltype annotation"))
  dev.off()
}

# -----------------------------
# 6. Composition plots
# -----------------------------
p_cluster_stack <- ggplot(cluster_time, aes(x = timepoint, y = proportion, fill = seurat_clusters)) +
  geom_bar(stat = "identity", width = 0.75) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_bw(base_size = 12) +
  labs(title = "Cluster composition over time",
       x = "Timepoint", y = "Proportion", fill = "Cluster") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(file.path(out_fig, "cluster_timepoint_composition_stacked.pdf"),
       p_cluster_stack, width = 9, height = 6)

p_cluster_line <- ggplot(cluster_time, aes(x = timepoint, y = proportion,
                                           color = seurat_clusters,
                                           group = seurat_clusters)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.8) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_bw(base_size = 12) +
  labs(title = "Cluster abundance dynamics",
       x = "Timepoint", y = "Proportion", color = "Cluster") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(file.path(out_fig, "cluster_timepoint_composition_line.pdf"),
       p_cluster_line, width = 10, height = 6)

if (exists("celltype_time")) {
  p_celltype_stack <- ggplot(celltype_time, aes(x = timepoint, y = proportion, fill = celltype)) +
    geom_bar(stat = "identity", width = 0.75) +
    scale_y_continuous(labels = scales::percent_format()) +
    theme_bw(base_size = 12) +
    labs(title = "Celltype composition over time",
         x = "Timepoint", y = "Proportion", fill = "Celltype") +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  ggsave(file.path(out_fig, "celltype_timepoint_composition_stacked.pdf"),
         p_celltype_stack, width = 10, height = 7)

  p_celltype_line <- ggplot(celltype_time, aes(x = timepoint, y = proportion,
                                               color = celltype,
                                               group = celltype)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    scale_y_continuous(labels = scales::percent_format()) +
    theme_bw(base_size = 12) +
    labs(title = "Celltype abundance dynamics",
         x = "Timepoint", y = "Proportion", color = "Celltype") +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  ggsave(file.path(out_fig, "celltype_timepoint_composition_line.pdf"),
         p_celltype_line, width = 11, height = 7)
}

# -----------------------------
# 7. Save updated object
# -----------------------------
saveRDS(obj, "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds")

message("Done. Outputs written to:")
message("  ", out_tab)
message("  ", out_fig)
