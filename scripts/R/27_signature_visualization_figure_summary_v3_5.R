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
})

# ------------------------------------------------------------------
# V3.5 Figure-ready branch signature visualization and compact summary
# Fixed/audited version: scalar summarise(), safe annotation joins, explicit checks, plot guards.
#
# Goal:
#   Produce clean figure-ready tables and PDFs from V3.3/V3.4 results.
#
# This script does NOT perform new clustering, module discovery, trajectory
# construction, or marker discovery. It only visualizes:
#   1. cl10_s2 founder-like signature
#   2. XTH9/mechanical-shell-like branch signature
#   3. key genes: XTH9, PDF2, FAR2, ABCG12, ATML1, WUS, CUC2, etc.
#   4. branch signature separation across clusters and timepoints
# ------------------------------------------------------------------

set.seed(123)

# ------------------------------------------------------------------
# Inputs
# ------------------------------------------------------------------

scored_rds <- "data/processed/AT_Shoot_rege_V3_4_branch_signature_scored.rds"
fallback_rds_candidates <- c(
  "data/processed/AT_Shoot_rege_with_shell_mechanical_scores_v3_1d.rds",
  "data/processed/AT_Shoot_rege_with_V3_founder_scores.rds",
  "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"
)

cl10_sub_rds <- "data/processed/AT_Shoot_rege_cl10_subclustered_v2_7.rds"

signature_top50_file <- "outputs/tables/v3_4_branch_signature_top50_genes.csv"
signature_scores_cluster_file <- "outputs/tables/v3_4_branch_signature_scores_by_cluster.csv"
signature_scores_cluster_timepoint_file <- "outputs/tables/v3_4_branch_signature_scores_by_cluster_timepoint.csv"
marker_summary_file <- "outputs/tables/v3_4_branch_specific_marker_summary.csv"
go_bp_top15_file <- "outputs/tables/v3_4_GO_BP_top15_branch_marker_comparisons.csv"
v33_branch_cluster_summary_file <- "outputs/tables/v3_3_branch_cluster_summary_comparison.csv"
v33_founder_cl10_file <- "outputs/tables/v3_3_founder_branch_cl10_subcluster_summary.csv"

out_tab <- "outputs/tables"
out_fig <- "outputs/figures"
out_proc <- "data/processed"

dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_proc, recursive = TRUE, showWarnings = FALSE)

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

cluster_order_default <- c(
  "cl4", "cl0", "cl3", "cl2", "cl17", "cl10", "cl11", "cl21", "cl5",
  "cl19", "cl20", "cl23", "cl7",
  paste0("cl", 1:30)
) |>
  unique()

map_symbol_to_feature <- function(symbols, object) {
  symbols <- unique(symbols)

  mapped_tair <- tryCatch(
    suppressMessages(AnnotationDbi::mapIds(
      x = org.At.tair.db,
      keys = symbols,
      keytype = "SYMBOL",
      column = "TAIR",
      multiVals = "first"
    )),
    error = function(e) setNames(rep(NA_character_, length(symbols)), symbols)
  )

  manual_map <- data.frame(
    symbol = c(
      "ATML1", "MYB31", "XTH9",
      "WUS", "STM", "CLV3", "CUC1", "CUC2", "CUC3",
      "WOX11", "WOX5", "PLT7", "ARR12",
      "LACS1", "LACS2", "FAR2", "FDH",
      "PDF2", "ALE2", "ACR4", "ABCG11", "ABCG12"
    ),
    tair_manual = c(
      "AT4G21750", "AT1G74650", "AT4G03210",
      "AT2G17950", "AT1G62360", "AT2G27250", "AT3G15170", "AT5G53950", "AT1G76420",
      "AT3G03660", "AT3G11260", "AT5G65510", "AT2G25180",
      "AT2G47240", "AT1G49430", "AT3G11980", "AT2G26250",
      "AT4G04890", "AT1G62340", "AT3G59420", "AT1G17840", "AT1G51500"
    ),
    stringsAsFactors = FALSE
  )

  df <- data.frame(
    symbol = names(mapped_tair),
    tair = unname(mapped_tair),
    stringsAsFactors = FALSE
  ) |>
    dplyr::left_join(manual_map, by = "symbol") |>
    dplyr::mutate(
      tair_final = dplyr::if_else(!is.na(tair), tair, tair_manual)
    )

  features <- rownames(object)

  df |>
    dplyr::mutate(
      feature_used = dplyr::case_when(
        symbol %in% features ~ symbol,
        tair_final %in% features ~ tair_final,
        TRUE ~ NA_character_
      ),
      available = !is.na(feature_used)
    )
}

annotate_genes <- function(genes) {
  genes <- unique(genes)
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

  dplyr::bind_rows(ann_tair, ann_symbol) |>
    dplyr::mutate(
      SYMBOL = dplyr::if_else(is.na(SYMBOL) | SYMBOL == "", gene, SYMBOL)
    ) |>
    dplyr::distinct(gene, .keep_all = TRUE)
}

is_plot_safe <- function(vals) {
  vals <- suppressWarnings(as.numeric(vals))
  vals <- vals[is.finite(vals)]
  length(vals) > 1 && length(unique(vals)) > 1
}

plot_safe_umap_pdf <- function(object, features, reduction, output_pdf,
                               point_size = 0.18) {
  if (!reduction %in% names(object@reductions)) {
    message("Skipping UMAP plot; missing reduction: ", reduction)
    return(invisible(NULL))
  }

  emb <- as.data.frame(Embeddings(object, reduction = reduction))
  colnames(emb)[1:2] <- c("UMAP_1", "UMAP_2")
  emb$cell <- rownames(emb)

  expr <- get_assay_data(object, assay = DefaultAssay(object))

  pdf(output_pdf, width = 6, height = 5)
  n_plotted <- 0

  for (f in features) {
    if (f %in% rownames(object)) {
      vals <- as.numeric(expr[f, ])
      title <- f
    } else if (f %in% colnames(object@meta.data)) {
      vals <- suppressWarnings(as.numeric(object@meta.data[[f]]))
      title <- f
    } else {
      next
    }

    if (!is_plot_safe(vals)) next

    df <- emb
    df$value <- vals[match(df$cell, colnames(object))]
    df <- df[is.finite(df$value), , drop = FALSE]
    if (nrow(df) < 2) next

    q <- stats::quantile(df$value, c(0.01, 0.99), na.rm = TRUE)
    df$value_plot <- pmin(pmax(df$value, q[1]), q[2])

    p <- ggplot(df, aes(UMAP_1, UMAP_2, color = value_plot)) +
      geom_point(size = point_size) +
      theme_void(base_size = 11) +
      scale_color_viridis_c(option = "magma", na.value = "grey90") +
      labs(title = title, color = "value")

    print(p)
    n_plotted <- n_plotted + 1
  }

  dev.off()

  if (n_plotted == 0) {
    message("No safe features plotted for: ", output_pdf)
  }
}

# ------------------------------------------------------------------
# Read object
# ------------------------------------------------------------------

if (file.exists(scored_rds)) {
  message("Reading V3.4 scored object: ", scored_rds)
  obj <- readRDS(scored_rds)
} else {
  fallback_rds <- fallback_rds_candidates[file.exists(fallback_rds_candidates)][1]
  if (is.na(fallback_rds)) stop("Could not find a usable Seurat object.")
  message("Reading fallback object: ", fallback_rds)
  obj <- readRDS(fallback_rds)
}

DefaultAssay(obj) <- "SCT"
Idents(obj) <- "seurat_clusters"

if (!"timepoint" %in% colnames(obj@meta.data)) {
  obj$timepoint <- obj@meta.data$origin
}
if (!"sample_id" %in% colnames(obj@meta.data)) {
  obj$sample_id <- obj@meta.data$orig.ident
}
if (!"global_cluster" %in% colnames(obj@meta.data)) {
  obj$global_cluster <- paste0("cl", as.character(obj$seurat_clusters))
}

if (!"cl10_subcluster" %in% colnames(obj@meta.data)) {
  obj$cl10_subcluster <- NA_character_
}
if (file.exists(cl10_sub_rds)) {
  message("Adding cl10 subcluster labels from: ", cl10_sub_rds)
  cl10_obj <- readRDS(cl10_sub_rds)
  if ("cl10_subcluster" %in% colnames(cl10_obj@meta.data)) {
    common <- intersect(colnames(obj), colnames(cl10_obj))
    obj$cl10_subcluster[match(common, colnames(obj))] <-
      cl10_obj$cl10_subcluster[match(common, colnames(cl10_obj))]
  }
}

# ------------------------------------------------------------------
# Read and, if needed, compute branch signature scores
# ------------------------------------------------------------------

if (!file.exists(signature_top50_file)) {
  stop("Missing V3.4 signature top50 genes file: ", signature_top50_file)
}

sig_genes <- read.csv(signature_top50_file, stringsAsFactors = FALSE)

if (!all(c("gene", "signature_name") %in% colnames(sig_genes))) {
  stop("Signature top50 file must contain columns gene and signature_name.")
}

expr <- get_assay_data(obj, assay = "SCT")

for (sig in unique(sig_genes$signature_name)) {
  score_col <- paste0(sig, "_score")
  if (!score_col %in% colnames(obj@meta.data)) {
    genes <- sig_genes$gene[sig_genes$signature_name == sig]
    genes <- intersect(genes, rownames(expr))
    if (length(genes) >= 3) {
      obj@meta.data[[score_col]] <- Matrix::colMeans(expr[genes, , drop = FALSE])
    } else {
      obj@meta.data[[score_col]] <- NA_real_
    }
  }
}

signature_cols <- grep("^sig_.*_score$", colnames(obj@meta.data), value = TRUE)

if (length(signature_cols) == 0) {
  stop("No V3.4 branch signature score columns were found or created. Check v3_4_branch_signature_top50_genes.csv.")
}

signature_label_table <- data.frame(
  signature = signature_cols,
  comparison = gsub("^sig_|_score$", "", signature_cols),
  label = gsub("^sig_|_score$", "", signature_cols),
  stringsAsFactors = FALSE
) |>
  dplyr::mutate(
    label = dplyr::case_when(
      grepl("cl10s2_founder_core_vs_shell_terminal", signature) ~ "cl10_s2 founder vs shell signature",
      grepl("shell_terminal_vs_cl10s2_founder_core", signature) ~ "XTH9/shell vs cl10_s2 signature",
      grepl("founder_cl10s2_vs_cl10s0s1", signature) ~ "cl10_s2 vs other cl10 signature",
      grepl("founder_cl10s2_vs_founder_early", signature) ~ "cl10_s2 vs early founder branch signature",
      grepl("shell_terminal_clusters_vs_shell_early", signature) ~ "shell terminal vs early shell signature",
      grepl("shell_late_vs_shell_early", signature) ~ "late shell branch signature",
      grepl("founder_late_vs_founder_early", signature) ~ "late founder branch signature",
      TRUE ~ label
    )
  )

write.csv(signature_label_table,
          file.path(out_tab, "v3_5_signature_label_table.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# Add key gene expression metadata
# ------------------------------------------------------------------

key_gene_panels <- list(
  founder_shoot = c("WUS", "CUC2", "CUC3", "ARR12"),
  root_competence = c("WOX11", "WOX5", "PLT7"),
  shell_epidermal = c("XTH9", "ATML1", "PDF2", "FDH", "ALE2", "ACR4"),
  lipid_cuticle = c("LACS1", "FAR2", "ABCG11", "ABCG12"),
  MYB31 = c("MYB31")
)

key_symbols <- unique(unlist(key_gene_panels))
key_map <- map_symbol_to_feature(key_symbols, obj)

write.csv(key_map,
          file.path(out_tab, "v3_5_key_gene_feature_mapping.csv"),
          row.names = FALSE)

for (i in seq_len(nrow(key_map))) {
  sym <- key_map$symbol[i]
  feat <- key_map$feature_used[i]

  if (!is.na(feat) && feat %in% rownames(expr)) {
    obj@meta.data[[paste0(sym, "_expr")]] <- as.numeric(expr[feat, ])
    obj@meta.data[[paste0(sym, "_pos")]] <- as.numeric(expr[feat, ]) > 0
  }
}

# ------------------------------------------------------------------
# Cluster-level summaries
# ------------------------------------------------------------------

meta <- obj@meta.data
meta$cell <- rownames(meta)
meta$global_cluster <- factor(meta$global_cluster,
                              levels = intersect(cluster_order_default, unique(meta$global_cluster)))

# Signature scores by cluster and timepoint
sig_score_long <- meta |>
  dplyr::select(cell, global_cluster, timepoint, dplyr::all_of(signature_cols)) |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(signature_cols),
    names_to = "signature",
    values_to = "score"
  ) |>
  dplyr::left_join(signature_label_table, by = "signature")

sig_cluster_summary <- sig_score_long |>
  dplyr::group_by(signature, label, global_cluster) |>
  dplyr::summarise(
    mean_score = mean(score, na.rm = TRUE),
    median_score = median(score, na.rm = TRUE),
    n_cells = dplyr::n(),
    .groups = "drop"
  ) |>
  dplyr::arrange(label, global_cluster)

write.csv(sig_cluster_summary,
          file.path(out_tab, "v3_5_signature_scores_by_cluster.csv"),
          row.names = FALSE)

sig_cluster_timepoint_summary <- sig_score_long |>
  dplyr::group_by(signature, label, global_cluster, timepoint) |>
  dplyr::summarise(
    mean_score = mean(score, na.rm = TRUE),
    median_score = median(score, na.rm = TRUE),
    n_cells = dplyr::n(),
    .groups = "drop"
  ) |>
  dplyr::arrange(label, global_cluster, timepoint)

write.csv(sig_cluster_timepoint_summary,
          file.path(out_tab, "v3_5_signature_scores_by_cluster_timepoint.csv"),
          row.names = FALSE)

# Key gene expression by cluster
key_expr_cols <- paste0(key_symbols, "_expr")
key_expr_cols <- intersect(key_expr_cols, colnames(meta))

gene_long <- meta |>
  dplyr::select(cell, global_cluster, timepoint, cl10_subcluster, dplyr::all_of(key_expr_cols)) |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(key_expr_cols),
    names_to = "gene_expr",
    values_to = "expression"
  ) |>
  dplyr::mutate(symbol = sub("_expr$", "", gene_expr))

gene_cluster_summary <- gene_long |>
  dplyr::group_by(symbol, global_cluster) |>
  dplyr::summarise(
    mean_expression = mean(expression, na.rm = TRUE),
    pct_expressing = mean(expression > 0, na.rm = TRUE) * 100,
    n_cells = dplyr::n(),
    .groups = "drop"
  )

write.csv(gene_cluster_summary,
          file.path(out_tab, "v3_5_key_gene_expression_by_cluster.csv"),
          row.names = FALSE)

gene_cl10_summary <- gene_long |>
  dplyr::filter(!is.na(cl10_subcluster)) |>
  dplyr::group_by(symbol, cl10_subcluster) |>
  dplyr::summarise(
    mean_expression = mean(expression, na.rm = TRUE),
    pct_expressing = mean(expression > 0, na.rm = TRUE) * 100,
    n_cells = dplyr::n(),
    .groups = "drop"
  )

write.csv(gene_cl10_summary,
          file.path(out_tab, "v3_5_key_gene_expression_by_cl10_subcluster.csv"),
          row.names = FALSE)

# Signature scores by cl10 subcluster
sig_cl10_summary <- sig_score_long |>
  dplyr::left_join(meta |> dplyr::select(cell, cl10_subcluster), by = "cell") |>
  dplyr::filter(!is.na(cl10_subcluster)) |>
  dplyr::group_by(signature, label, cl10_subcluster) |>
  dplyr::summarise(
    mean_score = mean(score, na.rm = TRUE),
    median_score = median(score, na.rm = TRUE),
    n_cells = dplyr::n(),
    .groups = "drop"
  )

write.csv(sig_cl10_summary,
          file.path(out_tab, "v3_5_signature_scores_by_cl10_subcluster.csv"),
          row.names = FALSE)

# Selected group summary
selected_group <- dplyr::case_when(
  !is.na(meta$cl10_subcluster) & meta$cl10_subcluster == "cl10_s2" ~ "cl10_s2_founder_like",
  !is.na(meta$cl10_subcluster) & meta$cl10_subcluster %in% c("cl10_s0", "cl10_s1") ~ "cl10_s0_s1_other_cl10",
  meta$global_cluster %in% c("cl19", "cl20", "cl23") ~ "XTH9_shell_terminal_clusters",
  meta$global_cluster %in% c("cl4") ~ "cl4_early_callus",
  meta$global_cluster %in% c("cl0") ~ "cl0_competence",
  meta$global_cluster %in% c("cl2") ~ "cl2_mechanical_transition",
  TRUE ~ NA_character_
)

meta$selected_group_v3_5 <- selected_group
obj$selected_group_v3_5 <- selected_group

selected_cells <- meta |>
  dplyr::filter(!is.na(selected_group_v3_5)) |>
  dplyr::pull(cell)

if (length(selected_cells) == 0) {
  stop("No selected cells were found for V3.5 group summary. Check cl10_subcluster and global_cluster labels.")
}

selected_score_summary <- meta |>
  dplyr::filter(cell %in% selected_cells) |>
  dplyr::select(cell, selected_group_v3_5, dplyr::all_of(signature_cols), dplyr::all_of(key_expr_cols)) |>
  tidyr::pivot_longer(
    cols = c(dplyr::all_of(signature_cols), dplyr::all_of(key_expr_cols)),
    names_to = "feature",
    values_to = "value"
  ) |>
  dplyr::group_by(selected_group_v3_5, feature) |>
  dplyr::summarise(
    mean_value = mean(value, na.rm = TRUE),
    median_value = median(value, na.rm = TRUE),
    pct_positive = {
      feature_name <- dplyr::first(feature)
      if (grepl("_expr$", feature_name)) {
        mean(value > 0, na.rm = TRUE) * 100
      } else {
        NA_real_
      }
    },
    n_cells = dplyr::n(),
    .groups = "drop"
  )

write.csv(selected_score_summary,
          file.path(out_tab, "v3_5_selected_group_signature_gene_summary.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# Compact biological summary table
# ------------------------------------------------------------------

get_top_cluster <- function(summary_df, pattern) {
  tmp <- summary_df |>
    dplyr::filter(grepl(pattern, signature)) |>
    dplyr::arrange(desc(mean_score))
  if (nrow(tmp) == 0) return(NA_character_)
  paste0(as.character(tmp$global_cluster[1]), " (mean=", signif(tmp$mean_score[1], 3), ")")
}

get_gene_top_cluster <- function(summary_df, symbol) {
  tmp <- summary_df |>
    dplyr::filter(.data$symbol == !!symbol) |>
    dplyr::arrange(desc(pct_expressing))
  if (nrow(tmp) == 0) return(NA_character_)
  paste0(as.character(tmp$global_cluster[1]), " (pct=", signif(tmp$pct_expressing[1], 3), "%)")
}

model_summary <- data.frame(
  item = c(
    "cl10_s2 founder signature peak",
    "XTH9/shell signature peak",
    "XTH9 highest cluster",
    "PDF2 highest cluster",
    "FAR2 highest cluster",
    "ABCG12 highest cluster",
    "WUS highest cluster",
    "ATML1 highest cluster",
    "Recommended interpretation"
  ),
  result = c(
    get_top_cluster(sig_cluster_summary, "cl10s2_founder_core_vs_shell_terminal"),
    get_top_cluster(sig_cluster_summary, "shell_terminal_vs_cl10s2_founder_core"),
    get_gene_top_cluster(gene_cluster_summary, "XTH9"),
    get_gene_top_cluster(gene_cluster_summary, "PDF2"),
    get_gene_top_cluster(gene_cluster_summary, "FAR2"),
    get_gene_top_cluster(gene_cluster_summary, "ABCG12"),
    get_gene_top_cluster(gene_cluster_summary, "WUS"),
    get_gene_top_cluster(gene_cluster_summary, "ATML1"),
    "Separate cl10_s2 founder-like/surface-remodeling state from XTH9-high mechanical-shell-like branch"
  ),
  stringsAsFactors = FALSE
)

write.csv(model_summary,
          file.path(out_tab, "v3_5_compact_biological_summary.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# Top genes and GO summary tables for figure annotation
# ------------------------------------------------------------------

sig_top_genes_figure <- sig_genes |>
  dplyr::group_by(signature_name, comparison) |>
  dplyr::arrange(p_val_adj, dplyr::desc(avg_log2FC), .by_group = TRUE) |>
  dplyr::slice_head(n = 15) |>
  dplyr::ungroup()

gene_ann <- annotate_genes(sig_top_genes_figure$gene)

# Re-annotate figure top genes cleanly.
# v3_4_branch_signature_top50_genes.csv may already contain TAIR/SYMBOL/GENENAME
# columns. Remove old annotation columns before joining new annotation to avoid
# SYMBOL.x / SYMBOL.y suffix conflicts.
sig_top_genes_figure <- sig_top_genes_figure |>
  dplyr::select(-dplyr::any_of(c("TAIR", "SYMBOL", "GENENAME", "display_gene"))) |>
  dplyr::left_join(gene_ann, by = "gene") |>
  dplyr::mutate(
    display_gene = dplyr::if_else(
      !is.na(.data$SYMBOL) & .data$SYMBOL != "",
      .data$SYMBOL,
      .data$gene
    )
  )

if (!all(c("gene", "SYMBOL", "display_gene") %in% colnames(sig_top_genes_figure))) {
  stop("Top-gene annotation failed: expected columns gene, SYMBOL and display_gene are not all present.")
}

write.csv(sig_top_genes_figure,
          file.path(out_tab, "v3_5_figure_top15_signature_genes.csv"),
          row.names = FALSE)

if (file.exists(go_bp_top15_file)) {
  go_bp <- read.csv(go_bp_top15_file, stringsAsFactors = FALSE)
  go_compact <- go_bp |>
    dplyr::group_by(comparison) |>
    dplyr::arrange(p.adjust, .by_group = TRUE) |>
    dplyr::slice_head(n = 5) |>
    dplyr::ungroup() |>
    dplyr::select(comparison, ID, Description, p.adjust, Count, GeneRatio)

  write.csv(go_compact,
            file.path(out_tab, "v3_5_figure_top5_GO_BP_terms.csv"),
            row.names = FALSE)
}

# ------------------------------------------------------------------
# Figures
# ------------------------------------------------------------------

# 1. Signature score heatmap by cluster
sig_plot <- sig_cluster_summary |>
  dplyr::mutate(global_cluster = as.character(global_cluster)) |>
  dplyr::select(label, global_cluster, mean_score) |>
  tidyr::pivot_wider(names_from = global_cluster, values_from = mean_score, values_fill = 0)

if (nrow(sig_plot) > 0) {
  mat <- as.data.frame(sig_plot)
  rownames(mat) <- mat$label
  mat$label <- NULL

  ordered_cols <- intersect(cluster_order_default, colnames(mat))
  mat <- mat[, ordered_cols, drop = FALSE]
  mat <- as.matrix(mat)

  mat_z <- t(scale(t(mat)))
  mat_z[is.na(mat_z)] <- 0

  pdf(file.path(out_fig, "v3_5_signature_scores_by_cluster_heatmap.pdf"),
      width = 12, height = max(5, nrow(mat_z) * 0.45))
  pheatmap(
    mat_z,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    main = "V3.5 branch signature scores across clusters"
  )
  dev.off()
}

# 2. Key gene percent-expressing heatmap by cluster
gene_pct <- gene_cluster_summary |>
  dplyr::mutate(global_cluster = as.character(global_cluster)) |>
  dplyr::select(symbol, global_cluster, pct_expressing) |>
  tidyr::pivot_wider(names_from = global_cluster, values_from = pct_expressing, values_fill = 0)

if (nrow(gene_pct) > 0) {
  mat <- as.data.frame(gene_pct)
  rownames(mat) <- mat$symbol
  mat$symbol <- NULL
  ordered_cols <- intersect(cluster_order_default, colnames(mat))
  mat <- mat[, ordered_cols, drop = FALSE]
  mat <- as.matrix(mat)

  pdf(file.path(out_fig, "v3_5_key_gene_pct_expressing_by_cluster_heatmap.pdf"),
      width = 12, height = max(5, nrow(mat) * 0.35))
  pheatmap(
    mat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    main = "V3.5 key gene percent expressing across clusters"
  )
  dev.off()
}

# 3. Key gene expression by cl10 subcluster
if (nrow(gene_cl10_summary) > 0) {
  p_cl10_gene <- gene_cl10_summary |>
    ggplot(aes(x = cl10_subcluster, y = pct_expressing, fill = symbol)) +
    geom_col(position = "dodge") +
    theme_bw(base_size = 12) +
    labs(title = "V3.5 key gene positivity across cl10 subclusters",
         x = "cl10 subcluster",
         y = "% expressing",
         fill = "Gene") +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  ggsave(file.path(out_fig, "v3_5_key_gene_pct_expressing_by_cl10_subcluster.pdf"),
         p_cl10_gene, width = 11, height = 5)
}

# 4. Signature scores by selected group
sel_sig <- selected_score_summary |>
  dplyr::filter(feature %in% signature_cols) |>
  dplyr::left_join(signature_label_table |> dplyr::select(signature, label),
                   by = c("feature" = "signature"))

if (nrow(sel_sig) > 0) {
  p_sel_sig <- ggplot(sel_sig,
                      aes(x = selected_group_v3_5, y = mean_value, fill = label)) +
    geom_col(position = "dodge") +
    theme_bw(base_size = 11) +
    labs(title = "V3.5 branch signatures in selected biological groups",
         x = "Selected group",
         y = "Mean signature score",
         fill = "Signature") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  ggsave(file.path(out_fig, "v3_5_signature_scores_selected_groups.pdf"),
         p_sel_sig, width = 13, height = 5.5)
}

# 5. UMAP overlays
reduction_use <- if ("umap" %in% names(obj@reductions)) "umap" else names(obj@reductions)[1]

selected_signature_umap <- signature_cols[
  grepl("cl10s2_founder_core_vs_shell_terminal|shell_terminal_vs_cl10s2_founder_core|founder_cl10s2_vs_cl10s0s1|shell_terminal_clusters_vs_shell_early",
        signature_cols)
]

plot_safe_umap_pdf(
  object = obj,
  features = selected_signature_umap,
  reduction = reduction_use,
  output_pdf = file.path(out_fig, "v3_5_umap_branch_signature_overlays.pdf")
)

# Key gene features use feature names, not SYMBOLs.
key_feature_umap <- key_map |>
  dplyr::filter(available, symbol %in% c("XTH9", "WUS", "ATML1", "PDF2", "FAR2", "ABCG12", "CUC2", "MYB31")) |>
  dplyr::pull(feature_used) |>
  unique()

plot_safe_umap_pdf(
  object = obj,
  features = key_feature_umap,
  reduction = reduction_use,
  output_pdf = file.path(out_fig, "v3_5_umap_key_gene_overlays.pdf")
)

# 6. UMAP group overview
if (reduction_use %in% names(obj@reductions)) {
  emb <- as.data.frame(Embeddings(obj, reduction = reduction_use))
  colnames(emb)[1:2] <- c("UMAP_1", "UMAP_2")
  emb$cell <- rownames(emb)
  emb <- emb |>
    dplyr::left_join(meta |> dplyr::select(cell, global_cluster, timepoint, selected_group_v3_5),
                     by = "cell")

  pdf(file.path(out_fig, "v3_5_umap_group_overview.pdf"), width = 7, height = 6)
  print(
    ggplot(emb, aes(UMAP_1, UMAP_2, color = global_cluster)) +
      geom_point(size = 0.15) +
      theme_void(base_size = 11) +
      labs(title = "Global clusters", color = "cluster")
  )
  print(
    ggplot(emb, aes(UMAP_1, UMAP_2, color = selected_group_v3_5)) +
      geom_point(size = 0.15) +
      theme_void(base_size = 11) +
      labs(title = "Selected groups for V3.5 summary", color = "group")
  )
  dev.off()
}

saveRDS(obj, file.path(out_proc, "AT_Shoot_rege_V3_5_figure_ready_scored.rds"))

message("Done.")
message("Main outputs:")
message("  outputs/tables/v3_5_compact_biological_summary.csv")
message("  outputs/tables/v3_5_signature_scores_by_cluster.csv")
message("  outputs/tables/v3_5_signature_scores_by_cl10_subcluster.csv")
message("  outputs/tables/v3_5_key_gene_expression_by_cluster.csv")
message("  outputs/tables/v3_5_key_gene_expression_by_cl10_subcluster.csv")
message("  outputs/tables/v3_5_selected_group_signature_gene_summary.csv")
message("  outputs/tables/v3_5_figure_top15_signature_genes.csv")
message("  outputs/tables/v3_5_figure_top5_GO_BP_terms.csv")
message("Figures:")
message("  outputs/figures/v3_5_signature_scores_by_cluster_heatmap.pdf")
message("  outputs/figures/v3_5_key_gene_pct_expressing_by_cluster_heatmap.pdf")
message("  outputs/figures/v3_5_key_gene_pct_expressing_by_cl10_subcluster.pdf")
message("  outputs/figures/v3_5_signature_scores_selected_groups.pdf")
message("  outputs/figures/v3_5_umap_branch_signature_overlays.pdf")
message("  outputs/figures/v3_5_umap_key_gene_overlays.pdf")
message("  outputs/figures/v3_5_umap_group_overview.pdf")
