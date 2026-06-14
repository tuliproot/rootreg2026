#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(AnnotationDbi)
  library(org.At.tair.db)
})

# ------------------------------------------------------------------
# V3.1c Post-hoc sparse-expression validation
#
# Goal:
#   - Test whether ATML1, MYB31, and lipid/VLCFA-related genes are absent,
#     sparse, or concentrated in specific transition/founder states.
#   - This is explicitly post-hoc validation. These genes were not used to
#     discover V3.1a modules.
#
# Inputs expected from previous steps:
#   - V3 founder/root score object
#   - V3.1a local module-scored object if available
#   - cl10 subcluster labels if available
# ------------------------------------------------------------------

input_v3 <- "data/processed/AT_Shoot_rege_with_V3_founder_scores.rds"
input_base <- "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"
input_rds <- if (file.exists(input_v3)) input_v3 else input_base

local_module_rds <- "data/processed/AT_Shoot_rege_V3_1a_local_modules_scored.rds"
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
    common <- intersect(colnames(obj), colnames(cl10_obj))
    obj$cl10_subcluster[match(common, colnames(obj))] <-
      cl10_obj$cl10_subcluster[match(common, colnames(cl10_obj))]
  }
}

# Add local module scores from V3.1a if available.
if (file.exists(local_module_rds)) {
  message("Adding V3.1a local module scores from: ", local_module_rds)
  local_obj <- readRDS(local_module_rds)
  module_cols <- grep("^module_U.*_score$", colnames(local_obj@meta.data), value = TRUE)

  common <- intersect(colnames(obj), colnames(local_obj))
  for (mc in module_cols) {
    obj@meta.data[[mc]] <- NA_real_
    obj@meta.data[[mc]][match(common, colnames(obj))] <-
      local_obj@meta.data[[mc]][match(common, colnames(local_obj))]
  }

  if ("local_module_cluster" %in% colnames(local_obj@meta.data)) {
    obj$local_module_cluster <- NA_character_
    obj$local_module_cluster[match(common, colnames(obj))] <-
      local_obj$local_module_cluster[match(common, colnames(local_obj))]
  }
}

# ------------------------------------------------------------------
# 1. Post-hoc gene panel
# ------------------------------------------------------------------

gene_panel <- data.frame(
  symbol = c(
    # Main hypothesis-associated candidates, post hoc only
    "ATML1", "MYB31",

    # VLCFA elongation / cuticle / lipid genes
    "KCS1", "KCS2", "KCS3", "KCS4", "KCS5", "KCS6", "KCS7", "KCS8", "KCS9",
    "KCS10", "KCS11", "KCS12", "KCS13", "KCS14", "KCS15", "KCS16", "KCS17",
    "KCS18", "KCS19", "KCS20",
    "CUT1", "CER6", "CER1", "CER2", "CER3", "CER4", "CER5", "CER10",
    "KCR1", "PAS2", "ECR", "HCD1",
    "LACS1", "LACS2", "LACS4", "LACS9",
    "ACBP1", "ACBP2", "ACBP3", "ACBP4", "ACBP5", "ACBP6",
    "FDH", "WSD1", "FAR1", "FAR2", "FAR3", "MAH1",

    # Controls / context
    "WUS", "STM", "CLV3", "CUC1", "CUC2", "CUC3",
    "WOX11", "WOX5", "PLT7", "ARR12",
    "LACS1", "FAR2"
  ),
  category = c(
    rep("ATML1_MYB31", 2),
    rep("VLCFA_lipid_cuticle", 48),
    rep("shoot_founder_context", 6),
    rep("root_competence_context", 4),
    rep("V3_1b_lipid_hits", 2)
  ),
  stringsAsFactors = FALSE
) |>
  dplyr::distinct(symbol, .keep_all = TRUE)

# Manual aliases / TAIR fallback
manual_map <- data.frame(
  symbol = c(
    "ATML1", "MYB31",
    "CUT1", "CER6", "CER10", "PAS2", "ECR", "HCD1", "FDH",
    "KCS1", "KCS2", "KCS6", "KCS10",
    "LACS1", "LACS2", "KCR1", "FAR2",
    "WUS", "STM", "CLV3", "CUC1", "CUC2",
    "WOX11", "WOX5", "PLT7", "ARR12"
  ),
  tair_manual = c(
    "AT4G21750", "AT1G74650",
    "AT1G68530", "AT1G68530", "AT3G55360", "AT5G10480", "AT3G55360", "AT5G10480", "AT2G26250",
    "AT1G01120", "AT1G04220", "AT1G68530", "AT2G26250",
    "AT2G47240", "AT1G49430", "AT1G67730", "AT3G11980",
    "AT2G17950", "AT1G62360", "AT2G27250", "AT3G15170", "AT5G53950",
    "AT3G03660", "AT3G11260", "AT5G65510", "AT2G25180"
  ),
  stringsAsFactors = FALSE
)

write.csv(gene_panel,
          file.path(out_tab, "v3_1c_posthoc_sparse_expression_gene_panel.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 2. Map symbols to TAIR/features
# ------------------------------------------------------------------

symbol_to_tair <- function(symbols) {
  AnnotationDbi::mapIds(
    x = org.At.tair.db,
    keys = symbols,
    keytype = "SYMBOL",
    column = "TAIR",
    multiVals = "first"
  )
}

mapped_tair <- symbol_to_tair(gene_panel$symbol)

map_df <- data.frame(
  symbol = names(mapped_tair),
  tair = unname(mapped_tair),
  stringsAsFactors = FALSE
)

gene_table <- gene_panel |>
  dplyr::left_join(map_df, by = "symbol") |>
  dplyr::left_join(manual_map, by = "symbol") |>
  dplyr::mutate(
    tair_final = dplyr::if_else(!is.na(tair), tair, tair_manual)
  )

features <- rownames(obj)

gene_table <- gene_table |>
  dplyr::mutate(
    available_by_symbol = symbol %in% features,
    available_by_tair = tair_final %in% features,
    feature_used = dplyr::case_when(
      available_by_symbol ~ symbol,
      available_by_tair ~ tair_final,
      TRUE ~ NA_character_
    ),
    available = !is.na(feature_used)
  )

write.csv(gene_table,
          file.path(out_tab, "v3_1c_posthoc_sparse_expression_gene_mapping.csv"),
          row.names = FALSE)

available_genes <- gene_table |>
  dplyr::filter(available) |>
  dplyr::distinct(symbol, category, feature_used, .keep_all = TRUE)

missing_genes <- gene_table |>
  dplyr::filter(!available) |>
  dplyr::distinct(symbol, category, tair_final)

write.csv(available_genes,
          file.path(out_tab, "v3_1c_posthoc_sparse_expression_genes_available.csv"),
          row.names = FALSE)

write.csv(missing_genes,
          file.path(out_tab, "v3_1c_posthoc_sparse_expression_genes_missing.csv"),
          row.names = FALSE)

message("Available post-hoc genes: ", nrow(available_genes))
message("Missing post-hoc genes: ", nrow(missing_genes))

if (nrow(available_genes) == 0) {
  stop("No post-hoc candidate genes were found in the object.")
}

feature_to_symbol <- available_genes |>
  dplyr::select(feature_used, symbol, category) |>
  dplyr::distinct()

features_use <- unique(available_genes$feature_used)

# ------------------------------------------------------------------
# 3. Cell-level expression flags
# ------------------------------------------------------------------

expr_mat <- GetAssayData(obj, assay = "SCT", layer = "data")
expr_mat <- expr_mat[features_use, , drop = FALSE]

meta <- obj@meta.data
meta$cell <- rownames(meta)
meta$cluster <- paste0("cl", as.character(meta$seurat_clusters))

cell_df <- meta |>
  dplyr::select(
    cell, cluster, timepoint, sample_id,
    dplyr::any_of(c("celltype", "celltype_v2", "cl10_subcluster",
                    "local_module_cluster",
                    "root_competence_score", "shoot_founder_score",
                    "root_to_shoot_switch_score", "founder_high_switch_positive")),
    dplyr::matches("^module_U.*_score$")
  )

get_expr_by_symbol <- function(symbol) {
  feat <- feature_to_symbol$feature_used[match(symbol, feature_to_symbol$symbol)]
  if (is.na(feat) || !(feat %in% rownames(expr_mat))) {
    return(rep(NA_real_, ncol(expr_mat)))
  }
  as.numeric(expr_mat[feat, ])
}

for (sym in unique(available_genes$symbol)) {
  cell_df[[sym]] <- get_expr_by_symbol(sym)
  cell_df[[paste0(sym, "_pos")]] <- !is.na(cell_df[[sym]]) & cell_df[[sym]] > 0
}

write.csv(cell_df,
          file.path(out_tab, "v3_1c_cell_level_posthoc_candidate_expression_flags.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 4. Expression summaries by cluster, cl10 subcluster, founder status
# ------------------------------------------------------------------

expr_long <- cell_df |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(unique(available_genes$symbol)),
    names_to = "symbol",
    values_to = "expression"
  ) |>
  dplyr::left_join(available_genes |> dplyr::select(symbol, category), by = "symbol")

summary_by_cluster <- expr_long |>
  dplyr::group_by(symbol, category, cluster) |>
  dplyr::summarise(
    mean_expression = mean(expression, na.rm = TRUE),
    pct_expressing = mean(expression > 0, na.rm = TRUE) * 100,
    n_cells = dplyr::n(),
    .groups = "drop"
  )

write.csv(summary_by_cluster,
          file.path(out_tab, "v3_1c_posthoc_candidate_expression_by_cluster.csv"),
          row.names = FALSE)

if ("cl10_subcluster" %in% colnames(cell_df)) {
  summary_by_cl10 <- expr_long |>
    dplyr::filter(!is.na(cl10_subcluster)) |>
    dplyr::group_by(symbol, category, cl10_subcluster) |>
    dplyr::summarise(
      mean_expression = mean(expression, na.rm = TRUE),
      pct_expressing = mean(expression > 0, na.rm = TRUE) * 100,
      n_cells = dplyr::n(),
      .groups = "drop"
    )

  write.csv(summary_by_cl10,
            file.path(out_tab, "v3_1c_posthoc_candidate_expression_by_cl10_subcluster.csv"),
            row.names = FALSE)
}

if ("founder_high_switch_positive" %in% colnames(cell_df)) {
  summary_by_founder <- expr_long |>
    dplyr::group_by(symbol, category, founder_high_switch_positive) |>
    dplyr::summarise(
      mean_expression = mean(expression, na.rm = TRUE),
      pct_expressing = mean(expression > 0, na.rm = TRUE) * 100,
      n_cells = dplyr::n(),
      .groups = "drop"
    )

  write.csv(summary_by_founder,
            file.path(out_tab, "v3_1c_posthoc_candidate_expression_by_founder_status.csv"),
            row.names = FALSE)

  # Fold enrichment in founder-high cells.
  founder_wide <- summary_by_founder |>
    dplyr::select(symbol, category, founder_high_switch_positive, mean_expression, pct_expressing) |>
    tidyr::pivot_wider(
      names_from = founder_high_switch_positive,
      values_from = c(mean_expression, pct_expressing),
      values_fill = 0
    )

  # Robust column names may be TRUE/FALSE
  write.csv(founder_wide,
            file.path(out_tab, "v3_1c_posthoc_candidate_founder_status_wide.csv"),
            row.names = FALSE)
}

if ("local_module_cluster" %in% colnames(cell_df)) {
  summary_by_local <- expr_long |>
    dplyr::filter(!is.na(local_module_cluster)) |>
    dplyr::group_by(symbol, category, local_module_cluster) |>
    dplyr::summarise(
      mean_expression = mean(expression, na.rm = TRUE),
      pct_expressing = mean(expression > 0, na.rm = TRUE) * 100,
      n_cells = dplyr::n(),
      .groups = "drop"
    )

  write.csv(summary_by_local,
            file.path(out_tab, "v3_1c_posthoc_candidate_expression_by_local_cluster.csv"),
            row.names = FALSE)
}

# ------------------------------------------------------------------
# 5. Category-level scores
# ------------------------------------------------------------------

category_scores <- expr_long |>
  dplyr::group_by(category, cell) |>
  dplyr::summarise(
    category_score = mean(expression, na.rm = TRUE),
    .groups = "drop"
  ) |>
  tidyr::pivot_wider(names_from = category, values_from = category_score, values_fill = 0)

category_scores <- category_scores |>
  dplyr::left_join(cell_df |> dplyr::select(cell, cluster, timepoint, sample_id,
                                            dplyr::any_of(c("cl10_subcluster",
                                                            "local_module_cluster",
                                                            "founder_high_switch_positive"))),
                   by = "cell")

write.csv(category_scores,
          file.path(out_tab, "v3_1c_posthoc_candidate_category_scores_single_cell.csv"),
          row.names = FALSE)

category_by_cluster <- category_scores |>
  tidyr::pivot_longer(
    cols = setdiff(colnames(category_scores),
                   c("cell", "cluster", "timepoint", "sample_id",
                     "cl10_subcluster", "local_module_cluster", "founder_high_switch_positive")),
    names_to = "category",
    values_to = "score"
  ) |>
  dplyr::group_by(category, cluster) |>
  dplyr::summarise(
    mean_score = mean(score, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(category_by_cluster,
          file.path(out_tab, "v3_1c_posthoc_candidate_category_scores_by_cluster.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 6. Overlap with U2/U3/U7/U9 module-high cells if module scores exist
# ------------------------------------------------------------------

module_score_cols <- grep("^module_U.*_score$", colnames(cell_df), value = TRUE)

if (length(module_score_cols) > 0) {
  module_high_summary <- list()

  for (mc in module_score_cols) {
    q90 <- quantile(cell_df[[mc]], 0.90, na.rm = TRUE)
    high_col <- paste0(mc, "_top10pct")
    cell_df[[high_col]] <- cell_df[[mc]] >= q90

    tmp <- expr_long |>
      dplyr::left_join(cell_df |> dplyr::select(cell, all_of(high_col)), by = "cell") |>
      dplyr::group_by(symbol, category, .data[[high_col]]) |>
      dplyr::summarise(
        mean_expression = mean(expression, na.rm = TRUE),
        pct_expressing = mean(expression > 0, na.rm = TRUE) * 100,
        .groups = "drop"
      )
    tmp$module_score <- mc
    names(tmp)[names(tmp) == high_col] <- "module_high"
    module_high_summary[[mc]] <- tmp
  }

  module_high_df <- dplyr::bind_rows(module_high_summary)

  write.csv(module_high_df,
            file.path(out_tab, "v3_1c_posthoc_candidate_expression_by_module_high_status.csv"),
            row.names = FALSE)
}

# ------------------------------------------------------------------
# 7. Key co-expression summaries
# ------------------------------------------------------------------

flag_pairs <- list(
  ATML1_MYB31 = c("ATML1_pos", "MYB31_pos"),
  ATML1_LACS1 = c("ATML1_pos", "LACS1_pos"),
  ATML1_FAR2 = c("ATML1_pos", "FAR2_pos"),
  MYB31_LACS1 = c("MYB31_pos", "LACS1_pos"),
  MYB31_FAR2 = c("MYB31_pos", "FAR2_pos"),
  WUS_ATML1 = c("WUS_pos", "ATML1_pos"),
  WUS_MYB31 = c("WUS_pos", "MYB31_pos"),
  WUS_LACS1 = c("WUS_pos", "LACS1_pos"),
  WUS_FAR2 = c("WUS_pos", "FAR2_pos"),
  WUS_CUC2 = c("WUS_pos", "CUC2_pos"),
  WOX11_WOX5_PLT7 = c("WOX11_pos", "WOX5_pos", "PLT7_pos")
)

for (nm in names(flag_pairs)) {
  cols <- flag_pairs[[nm]]
  if (all(cols %in% colnames(cell_df))) {
    cell_df[[nm]] <- apply(cell_df[, cols, drop = FALSE], 1, all)
  }
}

binary_cols <- names(cell_df)[sapply(cell_df, is.logical)]

co_summary <- list()
for (flag in binary_cols) {
  tmp <- cell_df |>
    dplyr::group_by(cluster) |>
    dplyr::summarise(
      n_cells = dplyr::n(),
      n_positive = sum(.data[[flag]], na.rm = TRUE),
      pct_positive = n_positive / n_cells * 100,
      .groups = "drop"
    )
  tmp$flag <- flag
  co_summary[[flag]] <- tmp
}

co_summary_df <- dplyr::bind_rows(co_summary) |>
  dplyr::relocate(flag)

write.csv(co_summary_df,
          file.path(out_tab, "v3_1c_posthoc_candidate_coexpression_by_cluster.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 8. Figures
# ------------------------------------------------------------------

# Candidate gene heatmap by cluster
cluster_mat_df <- summary_by_cluster |>
  dplyr::select(symbol, category, cluster, mean_expression) |>
  tidyr::pivot_wider(names_from = cluster, values_from = mean_expression, values_fill = 0)

mat <- as.data.frame(cluster_mat_df)
rownames(mat) <- mat$symbol
category_anno <- data.frame(category = mat$category)
rownames(category_anno) <- rownames(mat)
mat$symbol <- NULL
mat$category <- NULL
mat <- as.matrix(mat)

mat_z <- t(scale(t(mat)))
mat_z[is.na(mat_z)] <- 0

pdf(file.path(out_fig, "v3_1c_posthoc_candidate_gene_heatmap_by_cluster.pdf"),
    width = 12, height = max(8, nrow(mat_z) * 0.18))
pheatmap(
  mat_z,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_row = category_anno,
  show_rownames = TRUE,
  fontsize_row = 6,
  main = "Post-hoc candidate expression across global clusters"
)
dev.off()

# Category scores by cluster
p_cat <- ggplot(category_by_cluster,
                aes(x = cluster, y = mean_score, color = category, group = category)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  theme_bw(base_size = 12) +
  labs(title = "Post-hoc candidate category scores by cluster",
       subtitle = "Genes were not used for module discovery",
       x = "Cluster",
       y = "Mean expression score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_fig, "v3_1c_posthoc_candidate_category_scores_by_cluster.pdf"),
       p_cat, width = 10, height = 5)

# cl10 subcluster heatmap if available
if (exists("summary_by_cl10")) {
  cl10_mat_df <- summary_by_cl10 |>
    dplyr::select(symbol, category, cl10_subcluster, mean_expression) |>
    tidyr::pivot_wider(names_from = cl10_subcluster, values_from = mean_expression, values_fill = 0)

  if (nrow(cl10_mat_df) > 0) {
    mat2 <- as.data.frame(cl10_mat_df)
    rownames(mat2) <- mat2$symbol
    anno2 <- data.frame(category = mat2$category)
    rownames(anno2) <- rownames(mat2)
    mat2$symbol <- NULL
    mat2$category <- NULL
    mat2 <- as.matrix(mat2)

    mat2_z <- t(scale(t(mat2)))
    mat2_z[is.na(mat2_z)] <- 0

    pdf(file.path(out_fig, "v3_1c_posthoc_candidate_gene_heatmap_by_cl10_subcluster.pdf"),
        width = 7, height = max(8, nrow(mat2_z) * 0.18))
    pheatmap(
      mat2_z,
      cluster_rows = TRUE,
      cluster_cols = FALSE,
      annotation_row = anno2,
      show_rownames = TRUE,
      fontsize_row = 6,
      main = "Post-hoc candidate expression across cl10 subclusters"
    )
    dev.off()
  }
}

# Co-expression heatmap for selected flags
selected_flags <- c(
  "ATML1_pos", "MYB31_pos", "LACS1_pos", "FAR2_pos",
  "ATML1_MYB31", "ATML1_LACS1", "ATML1_FAR2",
  "MYB31_LACS1", "MYB31_FAR2",
  "WUS_ATML1", "WUS_MYB31", "WUS_LACS1", "WUS_FAR2",
  "WUS_CUC2", "WOX11_WOX5_PLT7"
)

co_selected <- co_summary_df |>
  dplyr::filter(flag %in% selected_flags) |>
  dplyr::select(flag, cluster, pct_positive) |>
  tidyr::pivot_wider(names_from = cluster, values_from = pct_positive, values_fill = 0)

if (nrow(co_selected) > 0) {
  co_mat <- as.data.frame(co_selected)
  rownames(co_mat) <- co_mat$flag
  co_mat$flag <- NULL
  co_mat <- as.matrix(co_mat)

  pdf(file.path(out_fig, "v3_1c_posthoc_candidate_coexpression_heatmap_by_cluster.pdf"),
      width = 12, height = 6)
  pheatmap(
    co_mat,
    cluster_rows = FALSE,
    cluster_cols = TRUE,
    main = "Post-hoc candidate positivity / co-expression by cluster"
  )
  dev.off()
}

message("Done.")
message("Main outputs:")
message("  outputs/tables/v3_1c_posthoc_candidate_expression_by_cluster.csv")
message("  outputs/tables/v3_1c_posthoc_candidate_expression_by_cl10_subcluster.csv")
message("  outputs/tables/v3_1c_posthoc_candidate_expression_by_founder_status.csv")
message("  outputs/tables/v3_1c_posthoc_candidate_expression_by_module_high_status.csv")
message("  outputs/tables/v3_1c_posthoc_candidate_category_scores_by_cluster.csv")
message("  outputs/tables/v3_1c_posthoc_candidate_coexpression_by_cluster.csv")
message("Figures:")
message("  outputs/figures/v3_1c_posthoc_candidate_gene_heatmap_by_cluster.pdf")
message("  outputs/figures/v3_1c_posthoc_candidate_gene_heatmap_by_cl10_subcluster.pdf")
message("  outputs/figures/v3_1c_posthoc_candidate_category_scores_by_cluster.pdf")
