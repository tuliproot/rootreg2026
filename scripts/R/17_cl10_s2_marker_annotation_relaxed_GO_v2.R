#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(clusterProfiler)
  library(org.At.tair.db)
  library(AnnotationDbi)
})

marker_file <- "outputs/tables/v2_8_cl10_s2_markers_vs_other_cl10.csv"
out_tab <- "outputs/tables"
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)

markers <- read.csv(marker_file, stringsAsFactors = FALSE)

# ------------------------------------------------------------
# 1. Add SYMBOL and GENENAME to cl10_s2 markers
# ------------------------------------------------------------
tair_ids <- unique(markers$gene)

symbol_map <- AnnotationDbi::mapIds(
  org.At.tair.db,
  keys = tair_ids,
  keytype = "TAIR",
  column = "SYMBOL",
  multiVals = "first"
)

genename_map <- AnnotationDbi::mapIds(
  org.At.tair.db,
  keys = tair_ids,
  keytype = "TAIR",
  column = "GENENAME",
  multiVals = "first"
)

markers_annotated <- markers |>
  dplyr::mutate(
    SYMBOL = unname(symbol_map[gene]),
    GENENAME = unname(genename_map[gene])
  )

write.csv(markers_annotated,
          file.path(out_tab, "v2_8b_cl10_s2_markers_with_gene_names.csv"),
          row.names = FALSE)

write.csv(utils::head(markers_annotated, 100),
          file.path(out_tab, "v2_8b_cl10_s2_top100_markers_with_gene_names.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# 2. Diagnostic GO with relaxed cutoff
# ------------------------------------------------------------
# This does not imply formal significance; it is for interpretation only.
markers_ordered <- markers |>
  dplyr::filter(!is.na(gene)) |>
  dplyr::arrange(desc(avg_log2FC))

n_go <- min(300, nrow(markers_ordered))
genes_for_go <- unique(markers_ordered$gene[seq_len(n_go)])

run_go_relaxed <- function(ont_type) {
  tryCatch({
    enrichGO(
      gene = genes_for_go,
      OrgDb = org.At.tair.db,
      keyType = "TAIR",
      ont = ont_type,
      pAdjustMethod = "BH",
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      readable = FALSE
    )
  }, error = function(e) {
    message("GO failed for ", ont_type, ": ", e$message)
    NULL
  })
}

for (ont in c("BP", "MF", "CC")) {
  ego <- run_go_relaxed(ont)
  if (!is.null(ego)) {
    go_df <- as.data.frame(ego)
    if (nrow(go_df) > 0) {
      go_df <- go_df |>
        dplyr::arrange(p.adjust)
      write.csv(go_df,
                file.path(out_tab, paste0("v2_8b_cl10_s2_GO_", ont, "_relaxed.csv")),
                row.names = FALSE)
      write.csv(utils::head(go_df, 30),
                file.path(out_tab, paste0("v2_8b_cl10_s2_GO_", ont, "_top30_relaxed.csv")),
                row.names = FALSE)
    }
  }
}

# ------------------------------------------------------------
# 3. Report why formal GO may fail
# ------------------------------------------------------------
summary_df <- data.frame(
  n_total_markers = nrow(markers),
  n_used_for_relaxed_GO = length(genes_for_go),
  n_padj_lt_0_05 = sum(markers$p_val_adj < 0.05, na.rm = TRUE),
  median_pct_cl10_s2 = median(markers$pct.1, na.rm = TRUE),
  max_pct_cl10_s2 = max(markers$pct.1, na.rm = TRUE),
  median_pct_other_cl10 = median(markers$pct.2, na.rm = TRUE),
  median_log2FC = median(markers$avg_log2FC, na.rm = TRUE)
)

write.csv(summary_df,
          file.path(out_tab, "v2_8b_cl10_s2_marker_summary_stats.csv"),
          row.names = FALSE)

message("Done.")
message("Main outputs:")
message("  outputs/tables/v2_8b_cl10_s2_top100_markers_with_gene_names.csv")
message("  outputs/tables/v2_8b_cl10_s2_GO_BP_relaxed.csv")
message("  outputs/tables/v2_8b_cl10_s2_GO_BP_top30_relaxed.csv")
message("  outputs/tables/v2_8b_cl10_s2_marker_summary_stats.csv")
