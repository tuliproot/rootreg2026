#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(Matrix)
  library(AnnotationDbi)
  library(org.At.tair.db)
  library(clusterProfiler)
})

# ------------------------------------------------------------------
# V3.4 Branch-specific marker and GO analysis
#
# Goal:
#   Identify marker genes and GO terms that distinguish:
#     1. cl10_s2 founder-like cells
#     2. founder branch late states
#     3. XTH9/mechanical-shell-like branch terminal states
#
# Principles:
#   - Branch definitions come from V3.3 trajectory analysis.
#   - Marker discovery is post-trajectory and does not feed back into
#     clustering, UMAP, graph construction, or pseudotime.
#   - XTH9 is interpreted as a candidate surrounding-shell/mechanical marker,
#     not as a shoot progenitor marker.
# ------------------------------------------------------------------

set.seed(123)

# ------------------------------------------------------------------
# Inputs
# ------------------------------------------------------------------

full_rds_candidates <- c(
  "data/processed/AT_Shoot_rege_with_shell_mechanical_scores_v3_1d.rds",
  "data/processed/AT_Shoot_rege_with_V3_founder_scores.rds",
  "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"
)

full_rds <- full_rds_candidates[file.exists(full_rds_candidates)][1]

founder_branch_rds <- "data/processed/AT_Shoot_rege_V3_3_founder_branch_trajectory.rds"
shell_branch_rds <- "data/processed/AT_Shoot_rege_V3_3_shell_branch_trajectory.rds"

founder_cell_metadata_file <- "outputs/tables/v3_3_founder_branch_cell_metadata.csv"
shell_cell_metadata_file <- "outputs/tables/v3_3_shell_branch_cell_metadata.csv"

out_tab <- "outputs/tables"
out_fig <- "outputs/figures"
out_proc <- "data/processed"

dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_proc, recursive = TRUE, showWarnings = FALSE)

if (is.na(full_rds) || !file.exists(full_rds)) {
  stop("Could not find a full Seurat object.")
}
if (!file.exists(founder_branch_rds)) {
  stop("Missing founder branch RDS: ", founder_branch_rds)
}
if (!file.exists(shell_branch_rds)) {
  stop("Missing shell branch RDS: ", shell_branch_rds)
}

message("Reading full object: ", full_rds)
obj_full <- readRDS(full_rds)
DefaultAssay(obj_full) <- "SCT"

message("Reading founder branch object: ", founder_branch_rds)
obj_founder <- readRDS(founder_branch_rds)
DefaultAssay(obj_founder) <- "SCT"

message("Reading shell branch object: ", shell_branch_rds)
obj_shell <- readRDS(shell_branch_rds)
DefaultAssay(obj_shell) <- "SCT"

if (!"global_cluster" %in% colnames(obj_full@meta.data)) {
  obj_full$global_cluster <- paste0("cl", as.character(obj_full$seurat_clusters))
}
if (!"global_cluster" %in% colnames(obj_founder@meta.data)) {
  obj_founder$global_cluster <- paste0("cl", as.character(obj_founder$seurat_clusters))
}
if (!"global_cluster" %in% colnames(obj_shell@meta.data)) {
  obj_shell$global_cluster <- paste0("cl", as.character(obj_shell$seurat_clusters))
}

if (!"timepoint" %in% colnames(obj_full@meta.data)) {
  obj_full$timepoint <- obj_full@meta.data$origin
}
if (!"timepoint" %in% colnames(obj_founder@meta.data)) {
  obj_founder$timepoint <- obj_founder@meta.data$origin
}
if (!"timepoint" %in% colnames(obj_shell@meta.data)) {
  obj_shell$timepoint <- obj_shell@meta.data$origin
}

# ------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------

get_assay_data <- function(object, assay = "SCT") {
  tryCatch(
    GetAssayData(object, assay = assay, layer = "data"),
    error = function(e) GetAssayData(object, assay = assay, slot = "data")
  )
}

sanitize_name <- function(x) {
  gsub("[^A-Za-z0-9_]+", "_", x)
}

annotate_marker_genes <- function(df) {
  if (nrow(df) == 0) return(df)

  genes <- unique(df$gene)
  tair_like <- genes[grepl("^AT[0-9CM]G", genes, ignore.case = TRUE)]
  symbol_like <- setdiff(genes, tair_like)

  ann_tair <- data.frame()
  ann_symbol <- data.frame()

  if (length(tair_like) > 0) {
    symbol_from_tair <- tryCatch(
      suppressMessages(AnnotationDbi::mapIds(
        org.At.tair.db,
        keys = tair_like,
        keytype = "TAIR",
        column = "SYMBOL",
        multiVals = "first"
      )),
      error = function(e) setNames(rep(NA_character_, length(tair_like)), tair_like)
    )

    genename_from_tair <- tryCatch(
      suppressMessages(AnnotationDbi::mapIds(
        org.At.tair.db,
        keys = tair_like,
        keytype = "TAIR",
        column = "GENENAME",
        multiVals = "first"
      )),
      error = function(e) setNames(rep(NA_character_, length(tair_like)), tair_like)
    )

    ann_tair <- data.frame(
      gene = tair_like,
      TAIR = tair_like,
      SYMBOL = unname(symbol_from_tair[tair_like]),
      GENENAME = unname(genename_from_tair[tair_like]),
      stringsAsFactors = FALSE
    )
  }

  if (length(symbol_like) > 0) {
    tair_from_symbol <- tryCatch(
      suppressMessages(AnnotationDbi::mapIds(
        org.At.tair.db,
        keys = symbol_like,
        keytype = "SYMBOL",
        column = "TAIR",
        multiVals = "first"
      )),
      error = function(e) setNames(rep(NA_character_, length(symbol_like)), symbol_like)
    )

    genename_from_symbol <- tryCatch(
      suppressMessages(AnnotationDbi::mapIds(
        org.At.tair.db,
        keys = symbol_like,
        keytype = "SYMBOL",
        column = "GENENAME",
        multiVals = "first"
      )),
      error = function(e) setNames(rep(NA_character_, length(symbol_like)), symbol_like)
    )

    ann_symbol <- data.frame(
      gene = symbol_like,
      TAIR = unname(tair_from_symbol[symbol_like]),
      SYMBOL = symbol_like,
      GENENAME = unname(genename_from_symbol[symbol_like]),
      stringsAsFactors = FALSE
    )
  }

  ann <- dplyr::bind_rows(ann_tair, ann_symbol) |>
    dplyr::mutate(
      SYMBOL = dplyr::if_else(is.na(SYMBOL) | SYMBOL == "", gene, SYMBOL)
    ) |>
    dplyr::distinct(gene, .keep_all = TRUE)

  df |>
    dplyr::left_join(ann, by = "gene")
}

run_marker_comparison <- function(object,
                                  comparison_name,
                                  group_col,
                                  ident_1,
                                  ident_2,
                                  assay = "SCT",
                                  min_pct = 0.05,
                                  logfc_threshold = 0.25,
                                  max_cells_per_ident = 2000) {

  message("Running marker comparison: ", comparison_name)
  md <- object@meta.data

  if (!group_col %in% colnames(md)) {
    warning("Skipping ", comparison_name, ": missing group column ", group_col)
    return(data.frame())
  }

  cells_use <- rownames(md)[md[[group_col]] %in% c(ident_1, ident_2)]
  cells_use <- cells_use[!is.na(cells_use)]

  if (length(cells_use) < 20) {
    warning("Skipping ", comparison_name, ": too few cells.")
    return(data.frame())
  }

  tab <- table(md[cells_use, group_col])
  if (!all(c(ident_1, ident_2) %in% names(tab))) {
    warning("Skipping ", comparison_name, ": one group absent.")
    return(data.frame())
  }
  if (any(tab[c(ident_1, ident_2)] < 5)) {
    warning("Skipping ", comparison_name, ": one group has <5 cells.")
    return(data.frame())
  }

  obj_sub <- subset(object, cells = cells_use)
  Idents(obj_sub) <- group_col

  markers <- tryCatch(
    FindMarkers(
      obj_sub,
      ident.1 = ident_1,
      ident.2 = ident_2,
      assay = assay,
      test.use = "wilcox",
      min.pct = min_pct,
      logfc.threshold = logfc_threshold,
      only.pos = TRUE,
      max.cells.per.ident = max_cells_per_ident,
      random.seed = 123
    ),
    error = function(e) {
      warning("FindMarkers failed for ", comparison_name, ": ", conditionMessage(e))
      return(data.frame())
    }
  )

  if (nrow(markers) == 0) {
    return(data.frame())
  }

  markers$gene <- rownames(markers)
  markers$comparison <- comparison_name
  markers$positive_in <- ident_1
  markers$negative_reference <- ident_2
  markers$n_ident_1 <- as.integer(tab[ident_1])
  markers$n_ident_2 <- as.integer(tab[ident_2])

  markers |>
    dplyr::relocate(comparison, positive_in, negative_reference, gene)
}

run_go_for_markers <- function(markers_df,
                               comparison_col = "comparison",
                               p_adj_cutoff = 0.05,
                               logfc_col = "avg_log2FC",
                               min_genes = 10) {

  if (nrow(markers_df) == 0 || !"TAIR" %in% colnames(markers_df)) {
    return(list(BP = data.frame(), MF = data.frame(), CC = data.frame()))
  }

  go_results <- list(BP = list(), MF = list(), CC = list())

  comparisons <- unique(markers_df[[comparison_col]])

  for (cmp in comparisons) {
    genes <- markers_df |>
      dplyr::filter(.data[[comparison_col]] == cmp,
                    !is.na(TAIR),
                    p_val_adj <= p_adj_cutoff,
                    .data[[logfc_col]] > 0) |>
      dplyr::pull(TAIR) |>
      unique()

    if (length(genes) < min_genes) {
      next
    }

    for (ont in c("BP", "MF", "CC")) {
      ego <- tryCatch(
        enrichGO(
          gene = genes,
          OrgDb = org.At.tair.db,
          keyType = "TAIR",
          ont = ont,
          pAdjustMethod = "BH",
          pvalueCutoff = 0.05,
          qvalueCutoff = 0.30,
          readable = TRUE
        ),
        error = function(e) NULL
      )

      if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
        ego_df <- as.data.frame(ego)
        ego_df$comparison <- cmp
        ego_df$n_marker_genes_used <- length(genes)
        go_results[[ont]][[cmp]] <- ego_df
      }
    }
  }

  lapply(go_results, dplyr::bind_rows)
}

make_signature_scores <- function(object,
                                  markers_df,
                                  top_n = 50,
                                  p_adj_cutoff = 0.05,
                                  logfc_cutoff = 0.25) {

  if (nrow(markers_df) == 0) {
    return(list(object = object, score_summary_cluster = data.frame(),
                score_summary_cluster_timepoint = data.frame(),
                signature_gene_table = data.frame()))
  }

  expr <- get_assay_data(object, assay = "SCT")

  sig_tbl <- markers_df |>
    dplyr::filter(p_val_adj <= p_adj_cutoff, avg_log2FC >= logfc_cutoff) |>
    dplyr::group_by(comparison) |>
    dplyr::arrange(p_val_adj, dplyr::desc(avg_log2FC), .by_group = TRUE) |>
    dplyr::slice_head(n = top_n) |>
    dplyr::ungroup() |>
    dplyr::mutate(signature_name = paste0("sig_", sanitize_name(comparison)))

  if (nrow(sig_tbl) == 0) {
    return(list(object = object, score_summary_cluster = data.frame(),
                score_summary_cluster_timepoint = data.frame(),
                signature_gene_table = data.frame()))
  }

  for (sig in unique(sig_tbl$signature_name)) {
    genes <- sig_tbl$gene[sig_tbl$signature_name == sig]
    genes <- intersect(genes, rownames(expr))

    score_col <- paste0(sig, "_score")

    if (length(genes) >= 3) {
      object@meta.data[[score_col]] <- Matrix::colMeans(expr[genes, , drop = FALSE])
    } else {
      object@meta.data[[score_col]] <- NA_real_
    }
  }

  score_cols <- grep("^sig_.*_score$", colnames(object@meta.data), value = TRUE)

  md <- object@meta.data
  md$cell <- rownames(md)
  if (!"global_cluster" %in% colnames(md)) {
    md$global_cluster <- paste0("cl", as.character(md$seurat_clusters))
  }

  score_long <- md |>
    dplyr::select(cell, global_cluster, timepoint, dplyr::all_of(score_cols)) |>
    tidyr::pivot_longer(
      cols = dplyr::all_of(score_cols),
      names_to = "signature",
      values_to = "score"
    )

  score_summary_cluster <- score_long |>
    dplyr::group_by(signature, global_cluster) |>
    dplyr::summarise(
      mean_score = mean(score, na.rm = TRUE),
      median_score = median(score, na.rm = TRUE),
      n_cells = dplyr::n(),
      .groups = "drop"
    )

  score_summary_cluster_timepoint <- score_long |>
    dplyr::group_by(signature, global_cluster, timepoint) |>
    dplyr::summarise(
      mean_score = mean(score, na.rm = TRUE),
      median_score = median(score, na.rm = TRUE),
      n_cells = dplyr::n(),
      .groups = "drop"
    )

  list(
    object = object,
    score_summary_cluster = score_summary_cluster,
    score_summary_cluster_timepoint = score_summary_cluster_timepoint,
    signature_gene_table = sig_tbl
  )
}

# ------------------------------------------------------------------
# 1. Define branch comparison groups
# ------------------------------------------------------------------

# Founder branch groups
if (!"founder_pseudotime" %in% colnames(obj_founder@meta.data)) {
  stop("Founder branch object lacks founder_pseudotime. Rerun V3.3.")
}

obj_founder$founder_phase_v3_4 <- dplyr::case_when(
  is.na(obj_founder$founder_pseudotime) ~ NA_character_,
  obj_founder$founder_pseudotime <= 0.33 ~ "founder_early",
  obj_founder$founder_pseudotime <= 0.66 ~ "founder_mid",
  TRUE ~ "founder_late"
)

obj_founder$founder_core_v3_4 <- dplyr::case_when(
  !is.na(obj_founder$cl10_subcluster) & obj_founder$cl10_subcluster == "cl10_s2" ~ "cl10_s2",
  !is.na(obj_founder$cl10_subcluster) & obj_founder$cl10_subcluster %in% c("cl10_s0", "cl10_s1") ~ "cl10_s0_s1",
  obj_founder$founder_phase_v3_4 == "founder_early" ~ "founder_early",
  TRUE ~ "other_founder_branch"
)

# Shell branch groups
if (!"shell_pseudotime" %in% colnames(obj_shell@meta.data)) {
  stop("Shell branch object lacks shell_pseudotime. Rerun V3.3.")
}

obj_shell$shell_phase_v3_4 <- dplyr::case_when(
  is.na(obj_shell$shell_pseudotime) ~ NA_character_,
  obj_shell$shell_pseudotime <= 0.33 ~ "shell_early",
  obj_shell$shell_pseudotime <= 0.66 ~ "shell_mid",
  TRUE ~ "shell_late"
)

obj_shell$shell_core_v3_4 <- dplyr::case_when(
  obj_shell$seurat_clusters %in% c("19", "20", "23") ~ "shell_terminal_clusters",
  obj_shell$shell_phase_v3_4 == "shell_early" ~ "shell_early",
  TRUE ~ "other_shell_branch"
)

# Cross-branch groups in full object.
obj_full$branch_compare_v3_4 <- NA_character_

founder_cells <- colnames(obj_founder)
shell_cells <- colnames(obj_shell)

founder_core_cells <- colnames(obj_founder)[obj_founder$founder_core_v3_4 == "cl10_s2"]
shell_terminal_cells <- colnames(obj_shell)[obj_shell$shell_core_v3_4 == "shell_terminal_clusters"]

obj_full$branch_compare_v3_4[match(founder_core_cells, colnames(obj_full))] <- "cl10_s2_founder_core"
obj_full$branch_compare_v3_4[match(shell_terminal_cells, colnames(obj_full))] <- "shell_terminal_clusters"

# Save group composition.
group_comp <- dplyr::bind_rows(
  obj_founder@meta.data |>
    dplyr::count(founder_core_v3_4, founder_phase_v3_4, global_cluster, timepoint, name = "n_cells") |>
    dplyr::mutate(context = "founder_branch"),
  obj_shell@meta.data |>
    dplyr::count(shell_core_v3_4, shell_phase_v3_4, global_cluster, timepoint, name = "n_cells") |>
    dplyr::mutate(context = "shell_branch") |>
    dplyr::rename(founder_core_v3_4 = shell_core_v3_4,
                  founder_phase_v3_4 = shell_phase_v3_4)
)

write.csv(group_comp,
          file.path(out_tab, "v3_4_branch_marker_group_composition.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 2. Marker comparisons
# ------------------------------------------------------------------

marker_tables <- list()

marker_tables[["founder_cl10s2_vs_cl10s0s1"]] <- run_marker_comparison(
  object = obj_founder,
  comparison_name = "founder_cl10s2_vs_cl10s0s1",
  group_col = "founder_core_v3_4",
  ident_1 = "cl10_s2",
  ident_2 = "cl10_s0_s1"
)

marker_tables[["founder_cl10s2_vs_early"]] <- run_marker_comparison(
  object = obj_founder,
  comparison_name = "founder_cl10s2_vs_founder_early",
  group_col = "founder_core_v3_4",
  ident_1 = "cl10_s2",
  ident_2 = "founder_early"
)

marker_tables[["founder_late_vs_early"]] <- run_marker_comparison(
  object = obj_founder,
  comparison_name = "founder_late_vs_founder_early",
  group_col = "founder_phase_v3_4",
  ident_1 = "founder_late",
  ident_2 = "founder_early"
)

marker_tables[["shell_terminal_vs_early"]] <- run_marker_comparison(
  object = obj_shell,
  comparison_name = "shell_terminal_clusters_vs_shell_early",
  group_col = "shell_core_v3_4",
  ident_1 = "shell_terminal_clusters",
  ident_2 = "shell_early"
)

marker_tables[["shell_late_vs_early"]] <- run_marker_comparison(
  object = obj_shell,
  comparison_name = "shell_late_vs_shell_early",
  group_col = "shell_phase_v3_4",
  ident_1 = "shell_late",
  ident_2 = "shell_early"
)

marker_tables[["founder_vs_shell"]] <- run_marker_comparison(
  object = obj_full,
  comparison_name = "cl10s2_founder_core_vs_shell_terminal",
  group_col = "branch_compare_v3_4",
  ident_1 = "cl10_s2_founder_core",
  ident_2 = "shell_terminal_clusters"
)

marker_tables[["shell_vs_founder"]] <- run_marker_comparison(
  object = obj_full,
  comparison_name = "shell_terminal_vs_cl10s2_founder_core",
  group_col = "branch_compare_v3_4",
  ident_1 = "shell_terminal_clusters",
  ident_2 = "cl10_s2_founder_core"
)

markers_all <- dplyr::bind_rows(marker_tables)

if (nrow(markers_all) == 0) {
  stop("No marker genes were detected. Check group sizes and inputs.")
}

markers_all <- annotate_marker_genes(markers_all)

write.csv(markers_all,
          file.path(out_tab, "v3_4_branch_specific_marker_genes_all.csv"),
          row.names = FALSE)

markers_sig <- markers_all |>
  dplyr::filter(p_val_adj <= 0.05, avg_log2FC >= 0.25)

write.csv(markers_sig,
          file.path(out_tab, "v3_4_branch_specific_marker_genes_significant.csv"),
          row.names = FALSE)

marker_summary <- markers_all |>
  dplyr::group_by(comparison, positive_in, negative_reference) |>
  dplyr::summarise(
    n_markers_total = dplyr::n(),
    n_markers_adj05_logfc025 = sum(p_val_adj <= 0.05 & avg_log2FC >= 0.25, na.rm = TRUE),
    top_genes = paste(head(SYMBOL[order(p_val_adj, -avg_log2FC)], 20), collapse = ";"),
    top_tair = paste(head(gene[order(p_val_adj, -avg_log2FC)], 20), collapse = ";"),
    .groups = "drop"
  )

write.csv(marker_summary,
          file.path(out_tab, "v3_4_branch_specific_marker_summary.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 3. GO enrichment
# ------------------------------------------------------------------

go_res <- run_go_for_markers(markers_all)

if (nrow(go_res$BP) > 0) {
  write.csv(go_res$BP,
            file.path(out_tab, "v3_4_GO_BP_branch_marker_comparisons.csv"),
            row.names = FALSE)
  write.csv(go_res$BP |>
              dplyr::group_by(comparison) |>
              dplyr::slice_min(order_by = p.adjust, n = 15, with_ties = FALSE) |>
              dplyr::ungroup(),
            file.path(out_tab, "v3_4_GO_BP_top15_branch_marker_comparisons.csv"),
            row.names = FALSE)
} else {
  write.csv(data.frame(),
            file.path(out_tab, "v3_4_GO_BP_branch_marker_comparisons.csv"),
            row.names = FALSE)
}

if (nrow(go_res$MF) > 0) {
  write.csv(go_res$MF,
            file.path(out_tab, "v3_4_GO_MF_branch_marker_comparisons.csv"),
            row.names = FALSE)
} else {
  write.csv(data.frame(),
            file.path(out_tab, "v3_4_GO_MF_branch_marker_comparisons.csv"),
            row.names = FALSE)
}

if (nrow(go_res$CC) > 0) {
  write.csv(go_res$CC,
            file.path(out_tab, "v3_4_GO_CC_branch_marker_comparisons.csv"),
            row.names = FALSE)
} else {
  write.csv(data.frame(),
            file.path(out_tab, "v3_4_GO_CC_branch_marker_comparisons.csv"),
            row.names = FALSE)
}

# ------------------------------------------------------------------
# 4. Signature scores across full object
# ------------------------------------------------------------------

sig_res <- make_signature_scores(
  object = obj_full,
  markers_df = markers_all,
  top_n = 50,
  p_adj_cutoff = 0.05,
  logfc_cutoff = 0.25
)

obj_full_scored <- sig_res$object

write.csv(sig_res$signature_gene_table,
          file.path(out_tab, "v3_4_branch_signature_top50_genes.csv"),
          row.names = FALSE)

write.csv(sig_res$score_summary_cluster,
          file.path(out_tab, "v3_4_branch_signature_scores_by_cluster.csv"),
          row.names = FALSE)

write.csv(sig_res$score_summary_cluster_timepoint,
          file.path(out_tab, "v3_4_branch_signature_scores_by_cluster_timepoint.csv"),
          row.names = FALSE)

saveRDS(obj_full_scored,
        file.path(out_proc, "AT_Shoot_rege_V3_4_branch_signature_scored.rds"))

# ------------------------------------------------------------------
# 5. Figures
# ------------------------------------------------------------------

# Marker count barplot
p_count <- marker_summary |>
  ggplot(aes(x = comparison, y = n_markers_adj05_logfc025)) +
  geom_col() +
  theme_bw(base_size = 12) +
  labs(title = "V3.4 branch-specific marker counts",
       subtitle = "p_adj <= 0.05 and avg_log2FC >= 0.25",
       x = "Comparison",
       y = "Number of significant positive markers") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_fig, "v3_4_branch_marker_counts.pdf"),
       p_count, width = 11, height = 5)

# Signature score heatmap by cluster
if (nrow(sig_res$score_summary_cluster) > 0) {
  score_mat_df <- sig_res$score_summary_cluster |>
    dplyr::select(signature, global_cluster, mean_score) |>
    tidyr::pivot_wider(names_from = global_cluster, values_from = mean_score, values_fill = 0)

  mat <- as.data.frame(score_mat_df)
  rownames(mat) <- mat$signature
  mat$signature <- NULL
  mat <- as.matrix(mat)
  mat_z <- t(scale(t(mat)))
  mat_z[is.na(mat_z)] <- 0

  pdf(file.path(out_fig, "v3_4_branch_signature_scores_by_cluster_heatmap.pdf"),
      width = 12, height = max(5, nrow(mat_z) * 0.5))
  pheatmap(mat_z,
           cluster_rows = TRUE,
           cluster_cols = TRUE,
           main = "V3.4 branch signature scores across global clusters")
  dev.off()
}

# GO BP dotplot-like figure
if (nrow(go_res$BP) > 0) {
  go_plot_df <- go_res$BP |>
    dplyr::group_by(comparison) |>
    dplyr::slice_min(order_by = p.adjust, n = 8, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      Description = factor(Description, levels = rev(unique(Description))),
      neg_log10_padj = -log10(p.adjust)
    )

  p_go <- ggplot(go_plot_df,
                 aes(x = comparison, y = Description,
                     size = Count, color = neg_log10_padj)) +
    geom_point() +
    theme_bw(base_size = 11) +
    labs(title = "V3.4 GO BP enrichment of branch marker genes",
         x = "Comparison",
         y = "GO biological process",
         color = "-log10(adj. p)",
         size = "Gene count") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  ggsave(file.path(out_fig, "v3_4_GO_BP_branch_marker_dotplot.pdf"),
         p_go, width = 12, height = max(6, length(unique(go_plot_df$Description)) * 0.25))
}

# Top marker heatmap on selected cells/groups
top_marker_genes <- markers_all |>
  dplyr::filter(p_val_adj <= 0.05, avg_log2FC >= 0.25) |>
  dplyr::group_by(comparison) |>
  dplyr::arrange(p_val_adj, dplyr::desc(avg_log2FC), .by_group = TRUE) |>
  dplyr::slice_head(n = 10) |>
  dplyr::ungroup() |>
  dplyr::pull(gene) |>
  unique()

top_marker_genes <- intersect(top_marker_genes, rownames(obj_full_scored))

if (length(top_marker_genes) >= 5) {
  expr_full <- get_assay_data(obj_full_scored, assay = "SCT")

  plot_groups <- data.frame(
    cell = colnames(obj_full_scored),
    group = dplyr::case_when(
      colnames(obj_full_scored) %in% founder_core_cells ~ "cl10_s2_founder_core",
      colnames(obj_full_scored) %in% shell_terminal_cells ~ "shell_terminal_clusters",
      obj_full_scored$seurat_clusters %in% c("4") ~ "cl4_early",
      obj_full_scored$seurat_clusters %in% c("0") ~ "cl0_competence",
      obj_full_scored$seurat_clusters %in% c("10") ~ "cl10_other",
      obj_full_scored$seurat_clusters %in% c("19", "20", "23") ~ "shell_clusters",
      TRUE ~ NA_character_
    ),
    stringsAsFactors = FALSE
  ) |>
    dplyr::filter(!is.na(group))

  avg_list <- list()
  for (grp in unique(plot_groups$group)) {
    cells <- plot_groups$cell[plot_groups$group == grp]
    cells <- intersect(cells, colnames(expr_full))
    avg_list[[grp]] <- Matrix::rowMeans(expr_full[top_marker_genes, cells, drop = FALSE])
  }

  avg_mat <- do.call(cbind, avg_list)
  avg_z <- t(scale(t(avg_mat)))
  avg_z[is.na(avg_z)] <- 0

  gene_symbols <- annotate_marker_genes(data.frame(gene = rownames(avg_z))) |>
    dplyr::mutate(label = dplyr::if_else(!is.na(SYMBOL), SYMBOL, gene))
  rownames(avg_z) <- gene_symbols$label[match(rownames(avg_z), gene_symbols$gene)]

  pdf(file.path(out_fig, "v3_4_top_branch_marker_heatmap_selected_groups.pdf"),
      width = 9, height = max(8, nrow(avg_z) * 0.15))
  pheatmap(avg_z,
           cluster_rows = TRUE,
           cluster_cols = TRUE,
           show_rownames = TRUE,
           fontsize_row = 6,
           main = "Top branch-specific markers across selected groups")
  dev.off()
}

message("Done.")
message("Main outputs:")
message("  outputs/tables/v3_4_branch_specific_marker_genes_all.csv")
message("  outputs/tables/v3_4_branch_specific_marker_genes_significant.csv")
message("  outputs/tables/v3_4_branch_specific_marker_summary.csv")
message("  outputs/tables/v3_4_GO_BP_branch_marker_comparisons.csv")
message("  outputs/tables/v3_4_GO_BP_top15_branch_marker_comparisons.csv")
message("  outputs/tables/v3_4_branch_signature_scores_by_cluster.csv")
message("  outputs/tables/v3_4_branch_signature_scores_by_cluster_timepoint.csv")
message("  outputs/tables/v3_4_branch_signature_top50_genes.csv")
message("Figures:")
message("  outputs/figures/v3_4_branch_marker_counts.pdf")
message("  outputs/figures/v3_4_branch_signature_scores_by_cluster_heatmap.pdf")
message("  outputs/figures/v3_4_GO_BP_branch_marker_dotplot.pdf")
message("  outputs/figures/v3_4_top_branch_marker_heatmap_selected_groups.pdf")
