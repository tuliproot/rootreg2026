#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript scripts/R/reanalyse_rds.R data/raw/input.rds")
}

input_file <- args[1]
output_dir <- "outputs"
fig_dir <- file.path(output_dir, "figures")
table_dir <- file.path(output_dir, "tables")
processed_dir <- "data/processed"

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)

message("Reading: ", input_file)
obj <- readRDS(input_file)
print(obj)

DefaultAssay(obj) <- DefaultAssay(obj)

obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 3000)
obj <- ScaleData(obj)
obj <- RunPCA(obj)
obj <- FindNeighbors(obj, dims = 1:30)
obj <- FindClusters(obj, resolution = 0.8)
obj <- RunUMAP(obj, dims = 1:30)

markers <- FindAllMarkers(
  obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(markers, file.path(table_dir, "marker_genes_by_cluster.csv"), row.names = FALSE)

cluster_summary <- as.data.frame(table(Idents(obj)))
colnames(cluster_summary) <- c("cluster", "n_cells")
write.csv(cluster_summary, file.path(table_dir, "cluster_summary.csv"), row.names = FALSE)

pdf(file.path(fig_dir, "umap_clusters.pdf"), width = 7, height = 6)
print(DimPlot(obj, reduction = "umap", label = TRUE))
dev.off()

out_file <- file.path(processed_dir, paste0(tools::file_path_sans_ext(basename(input_file)), "_reanalysed.rds"))
saveRDS(obj, out_file)

message("Done.")
message("Processed object: ", out_file)
message("Markers: ", file.path(table_dir, "marker_genes_by_cluster.csv"))
message("Figures: ", fig_dir)
