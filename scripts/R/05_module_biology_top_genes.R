#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
})

input_rds <- "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"
module_file <- "outputs/tables/v1_4_backbone_dynamic_gene_modules.csv"
expr_file <- "outputs/tables/v1_4_cluster_pseudobulk_expression.csv"

out_tab <- "outputs/tables"
out_fig <- "outputs/figures"
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

message("Reading module table: ", module_file)
modules <- read.csv(module_file, stringsAsFactors = FALSE)

message("Reading pseudobulk expression: ", expr_file)
expr <- read.csv(expr_file, row.names = 1, check.names = FALSE)

# Seurat v5 AverageExpression columns are usually g0, g1, ...
# Define backbone mapping.
backbone <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5")
backbone_cols <- paste0("g", gsub("^cl", "", backbone))
backbone_cols <- backbone_cols[backbone_cols %in% colnames(expr)]
backbone_labels <- paste0("cl", gsub("^g", "", backbone_cols))

if (length(backbone_cols) < 3) {
  stop("Could not find enough backbone columns in pseudobulk expression.")
}

expr_backbone <- expr[, backbone_cols, drop = FALSE]
colnames(expr_backbone) <- backbone_labels

# Scale genes along backbone
expr_z <- t(scale(t(as.matrix(expr_backbone))))
expr_z[is.na(expr_z)] <- 0

# Keep only genes from V1.4 modules
common_genes <- intersect(modules$gene, rownames(expr_z))
expr_z <- expr_z[common_genes, , drop = FALSE]
modules <- modules %>% filter(gene %in% common_genes)

# ----------------------------------------
# 1. Compute module-specific top genes
# ----------------------------------------
top_gene_list <- list()
module_stats <- list()

for (m in sort(unique(modules$module))) {
  genes_m <- modules$gene[modules$module == m]
  mat_m <- expr_z[genes_m, , drop = FALSE]

  # module peak state by mean z-score
  mean_profile <- colMeans(mat_m)
  peak_state <- names(which.max(mean_profile))

  # gene score = expression at module peak - mean expression at other states
  other_states <- setdiff(colnames(mat_m), peak_state)
  score <- mat_m[, peak_state] - rowMeans(mat_m[, other_states, drop = FALSE])

  gene_df <- data.frame(
    module = m,
    gene = rownames(mat_m),
    peak_state = peak_state,
    peak_score = as.numeric(score),
    dynamic_range = apply(mat_m, 1, function(x) max(x) - min(x)),
    stringsAsFactors = FALSE
  ) %>%
    arrange(desc(peak_score), desc(dynamic_range))

  top_gene_list[[m]] <- gene_df
  module_stats[[m]] <- data.frame(
    module = m,
    n_genes = nrow(gene_df),
    peak_state = peak_state,
    mean_peak_zscore = mean_profile[peak_state],
    stringsAsFactors = FALSE
  )
}

top_genes_all <- bind_rows(top_gene_list)
module_summary <- bind_rows(module_stats)

write.csv(top_genes_all,
          file.path(out_tab, "v1_5_module_top_genes_all.csv"),
          row.names = FALSE)

write.csv(module_summary,
          file.path(out_tab, "v1_5_module_summary.csv"),
          row.names = FALSE)

# Export top 50 genes per module as separate CSV and one combined table
top50 <- top_genes_all %>%
  group_by(module) %>%
  slice_max(order_by = peak_score, n = 50, with_ties = FALSE) %>%
  ungroup()

write.csv(top50,
          file.path(out_tab, "v1_5_module_top50_genes.csv"),
          row.names = FALSE)

for (m in sort(unique(top50$module))) {
  write.csv(top50 %>% filter(module == m),
            file.path(out_tab, paste0("v1_5_", m, "_top50_genes.csv")),
            row.names = FALSE)
}

# ----------------------------------------
# 2. Plot module top genes heatmap
# ----------------------------------------
top_n_per_module <- 25
top25 <- top_genes_all %>%
  group_by(module) %>%
  slice_max(order_by = peak_score, n = top_n_per_module, with_ties = FALSE) %>%
  ungroup()

mat_top <- expr_z[top25$gene, , drop = FALSE]
row_anno <- data.frame(module = top25$module)
rownames(row_anno) <- top25$gene

ord <- order(top25$module)
pdf(file.path(out_fig, "v1_5_module_top25_gene_heatmap.pdf"), width = 7, height = 12)
pheatmap(mat_top[ord, , drop = FALSE],
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         annotation_row = row_anno[ord, , drop = FALSE],
         show_rownames = TRUE,
         fontsize_row = 5,
         main = "Top dynamic genes per module along candidate backbone")
dev.off()

# ----------------------------------------
# 3. Module peak-state summary plot
# ----------------------------------------
p <- ggplot(module_summary, aes(x = module, y = mean_peak_zscore, fill = peak_state)) +
  geom_col(width = 0.75) +
  theme_bw(base_size = 12) +
  labs(title = "Module peak states along candidate backbone",
       subtitle = "Unbiased modules from V1.4; top genes exported for GO/manual annotation",
       x = "Module",
       y = "Mean z-score at peak state",
       fill = "Peak state")

ggsave(file.path(out_fig, "v1_5_module_peak_state_summary.pdf"), p, width = 7, height = 5)

# ----------------------------------------
# 4. Optional Arabidopsis GO enrichment if packages are available
# ----------------------------------------
if (requireNamespace("clusterProfiler", quietly = TRUE) &&
    requireNamespace("org.At.tair.db", quietly = TRUE)) {

  suppressPackageStartupMessages({
    library(clusterProfiler)
    library(org.At.tair.db)
  })

  go_all <- list()
  for (m in sort(unique(top50$module))) {
    genes <- unique(top50$gene[top50$module == m])

    ego <- tryCatch({
      enrichGO(
        gene = genes,
        OrgDb = org.At.tair.db,
        keyType = "TAIR",
        ont = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff = 0.1,
        qvalueCutoff = 0.2,
        readable = FALSE
      )
    }, error = function(e) NULL)

    if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
      go_df <- as.data.frame(ego)
      go_df$module <- m
      go_all[[m]] <- go_df

      write.csv(go_df,
                file.path(out_tab, paste0("v1_5_", m, "_GO_BP_enrichment.csv")),
                row.names = FALSE)
    }
  }

  if (length(go_all) > 0) {
    go_combined <- bind_rows(go_all)
    write.csv(go_combined,
              file.path(out_tab, "v1_5_module_GO_BP_enrichment_combined.csv"),
              row.names = FALSE)
  }

} else {
  message("clusterProfiler/org.At.tair.db not installed. Skipping GO enrichment.")
  message("You can install later with BiocManager::install(c('clusterProfiler','org.At.tair.db')).")
}

message("Done.")
message("Main outputs:")
message("  outputs/tables/v1_5_module_summary.csv")
message("  outputs/tables/v1_5_module_top_genes_all.csv")
message("  outputs/tables/v1_5_module_top50_genes.csv")
message("  outputs/figures/v1_5_module_top25_gene_heatmap.pdf")
message("  outputs/figures/v1_5_module_peak_state_summary.pdf")
