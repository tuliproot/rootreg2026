#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(clusterProfiler)
  library(org.At.tair.db)
})

input_rds <- "data/processed/AT_Shoot_rege_cl10_subclustered_v2_7.rds"
out_tab <- "outputs/tables"
out_fig <- "outputs/figures"

dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

message("Reading cl10 subclustered object: ", input_rds)
obj <- readRDS(input_rds)

DefaultAssay(obj) <- "SCT"

if (!"cl10_subcluster" %in% colnames(obj@meta.data)) {
  stop("cl10_subcluster column not found. Please run V2.7 first.")
}

# ------------------------------------------------------------
# V2.8 cl10_s2 transcriptional program analysis
# Goal: identify what makes cl10_s2 distinct from cl10_s0/s1.
# ------------------------------------------------------------

obj$cl10_s2_status <- ifelse(obj$cl10_subcluster == "cl10_s2", "cl10_s2", "other_cl10")
Idents(obj) <- "cl10_s2_status"

message("Cell counts:")
print(table(obj$cl10_s2_status))

# ------------------------------------------------------------
# 1. Differential expression: cl10_s2 vs other cl10 cells
# ------------------------------------------------------------

markers <- FindMarkers(
  obj,
  ident.1 = "cl10_s2",
  ident.2 = "other_cl10",
  only.pos = TRUE,
  min.pct = 0.05,
  logfc.threshold = 0.10
)

markers$gene <- rownames(markers)
markers <- markers |>
  dplyr::arrange(desc(avg_log2FC))

write.csv(markers,
          file.path(out_tab, "v2_8_cl10_s2_markers_vs_other_cl10.csv"),
          row.names = FALSE)

write.csv(head(markers, 100),
          file.path(out_tab, "v2_8_cl10_s2_top100_markers.csv"),
          row.names = FALSE)

write.csv(head(markers, 50),
          file.path(out_tab, "v2_8_cl10_s2_top50_markers.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# 2. GO enrichment of cl10_s2 top genes
# ------------------------------------------------------------

top_for_go <- markers |>
  dplyr::filter(!is.na(p_val_adj)) |>
  dplyr::filter(p_val_adj < 0.1 | avg_log2FC > 0.25) |>
  dplyr::slice_head(n = 300)

if (nrow(top_for_go) < 10) {
  top_for_go <- markers |> dplyr::slice_head(n = min(300, nrow(markers)))
}

genes_for_go <- unique(top_for_go$gene)

run_go <- function(ont_type) {
  tryCatch({
    enrichGO(
      gene = genes_for_go,
      OrgDb = org.At.tair.db,
      keyType = "TAIR",
      ont = ont_type,
      pAdjustMethod = "BH",
      pvalueCutoff = 0.2,
      qvalueCutoff = 0.2,
      readable = FALSE
    )
  }, error = function(e) {
    message("GO failed for ", ont_type, ": ", e$message)
    NULL
  })
}

go_bp <- run_go("BP")
go_mf <- run_go("MF")
go_cc <- run_go("CC")

if (!is.null(go_bp) && nrow(as.data.frame(go_bp)) > 0) {
  write.csv(as.data.frame(go_bp),
            file.path(out_tab, "v2_8_cl10_s2_GO_BP.csv"),
            row.names = FALSE)
}

if (!is.null(go_mf) && nrow(as.data.frame(go_mf)) > 0) {
  write.csv(as.data.frame(go_mf),
            file.path(out_tab, "v2_8_cl10_s2_GO_MF.csv"),
            row.names = FALSE)
}

if (!is.null(go_cc) && nrow(as.data.frame(go_cc)) > 0) {
  write.csv(as.data.frame(go_cc),
            file.path(out_tab, "v2_8_cl10_s2_GO_CC.csv"),
            row.names = FALSE)
}

# ------------------------------------------------------------
# 3. Curated category flags for cl10_s2 markers
# ------------------------------------------------------------

annotate_gene <- function(gene) {
  g <- toupper(gene)

  is_chloroplast <- grepl("^ATCG", g)
  is_mitochondrial <- grepl("^ATMG", g)
  is_cell_cycle <- grepl("CYCB|CYCA|CYCD|CDKB|CDKA|MCM|PCNA|CDC|HISTONE|HTR|HTA|HTB|BUB|MAD|KNOLLE", g)
  is_auxin <- grepl("IAA|ARF|YUC|TAA|AUX|PIN|LAX|GH3|SAUR", g)
  is_cytokinin <- grepl("ARR|AHK|AHP|LOG|CKX|IPT", g)
  is_shoot <- grepl("WUS|STM|CLV|CUC|REV|PHB|PHV|KAN|LAS|RAX|AS1|AS2", g)
  is_root_comp <- grepl("WOX11|WOX5|PLT|LBD|SCR|SHR", g)
  is_stress <- grepl("HSP|GST|WRKY|NAC|ERF|JAZ|MYC|ZAT|APX|CAT|PRX|PEROX|RD|DREB", g)
  is_cell_wall <- grepl("EXP|XTH|CESA|CSL|PME|PMEI|AGP|EXT|LTP|COBL|PECTIN", g)

  cats <- c()
  if (is_chloroplast) cats <- c(cats, "chloroplast")
  if (is_mitochondrial) cats <- c(cats, "mitochondrial")
  if (is_cell_cycle) cats <- c(cats, "cell_cycle")
  if (is_auxin) cats <- c(cats, "auxin")
  if (is_cytokinin) cats <- c(cats, "cytokinin")
  if (is_shoot) cats <- c(cats, "shoot_identity_candidate")
  if (is_root_comp) cats <- c(cats, "root_competence_candidate")
  if (is_stress) cats <- c(cats, "stress")
  if (is_cell_wall) cats <- c(cats, "cell_wall")

  if (length(cats) == 0) cats <- "unclassified"
  paste(cats, collapse = ";")
}

markers$annotation_flags <- sapply(markers$gene, annotate_gene)

write.csv(markers,
          file.path(out_tab, "v2_8_cl10_s2_markers_annotated.csv"),
          row.names = FALSE)

flag_summary <- markers |>
  dplyr::slice_head(n = 100) |>
  dplyr::select(gene, annotation_flags, avg_log2FC, p_val_adj) |>
  tidyr::separate_rows(annotation_flags, sep = ";") |>
  dplyr::count(annotation_flags, name = "n_top100_genes") |>
  dplyr::arrange(desc(n_top100_genes))

write.csv(flag_summary,
          file.path(out_tab, "v2_8_cl10_s2_top100_marker_flag_summary.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# 4. Top marker heatmap
# ------------------------------------------------------------

top_genes <- head(markers$gene, 40)
top_genes <- top_genes[top_genes %in% rownames(obj)]

avg <- AverageExpression(
  obj,
  assays = "SCT",
  features = top_genes,
  group.by = "cl10_subcluster",
  layer = "data",
  return.seurat = FALSE
)$SCT

mat <- as.matrix(avg)
mat_z <- t(scale(t(mat)))
mat_z[is.na(mat_z)] <- 0

pdf(file.path(out_fig, "v2_8_cl10_s2_top40_marker_heatmap.pdf"),
    width = 6.5, height = 9)
pheatmap(
  mat_z,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  main = "cl10_s2 top markers across cl10 subclusters"
)
dev.off()

# ------------------------------------------------------------
# 5. Volcano-like plot
# ------------------------------------------------------------

plot_df <- markers |>
  dplyr::mutate(
    neg_log10_padj = -log10(p_val_adj + 1e-300),
    label = ifelse(dplyr::row_number() <= 15, gene, NA)
  )

p_volcano <- ggplot(plot_df, aes(x = avg_log2FC, y = neg_log10_padj)) +
  geom_point(alpha = 0.55, size = 1) +
  ggrepel::geom_text_repel(aes(label = label), size = 3, max.overlaps = 50) +
  theme_bw(base_size = 12) +
  labs(title = "cl10_s2 vs other cl10 cells",
       x = "Average log2 fold change",
       y = "-log10 adjusted p-value")

ggsave(file.path(out_fig, "v2_8_cl10_s2_marker_volcano.pdf"),
       p_volcano, width = 7, height = 5)

# ------------------------------------------------------------
# 6. UMAP visualization of cl10_s2 markers
# ------------------------------------------------------------

if ("umap_cl10" %in% names(obj@reductions)) {
  pdf(file.path(out_fig, "v2_8_cl10_local_umap_s2_status.pdf"), width = 7, height = 6)
  print(DimPlot(obj, reduction = "umap_cl10", group.by = "cl10_s2_status") +
          ggtitle("cl10_s2 vs other cl10 cells"))
  dev.off()

  key_plot_genes <- unique(c("WUS", "STM", "CLV3", "CUC2", "CUC3", "ARR12", "PLT7", "WOX11", head(top_genes, 6)))
  key_plot_genes <- key_plot_genes[key_plot_genes %in% rownames(obj)]

  if (length(key_plot_genes) > 0) {
    pdf(file.path(out_fig, "v2_8_cl10_s2_key_featureplots.pdf"),
        width = 12, height = 10)
    print(FeaturePlot(obj, features = key_plot_genes, reduction = "umap_cl10", ncol = 3))
    dev.off()
  }
}

message("Done.")
message("Main outputs:")
message("  outputs/tables/v2_8_cl10_s2_markers_vs_other_cl10.csv")
message("  outputs/tables/v2_8_cl10_s2_top100_markers.csv")
message("  outputs/tables/v2_8_cl10_s2_GO_BP.csv")
message("  outputs/tables/v2_8_cl10_s2_markers_annotated.csv")
message("Figures:")
message("  outputs/figures/v2_8_cl10_s2_top40_marker_heatmap.pdf")
message("  outputs/figures/v2_8_cl10_s2_marker_volcano.pdf")
message("  outputs/figures/v2_8_cl10_local_umap_s2_status.pdf")
