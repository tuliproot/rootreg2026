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
# V3.1d Post-hoc epidermal / mechanical-shell candidate analysis
#
# Principle:
#   - This is post-hoc validation only.
#   - These genes are NOT used to define modules, clusters, or trajectory.
#   - The aim is to test whether epidermal/protodermal, cuticle/lipid,
#     and cell-wall/mechanical genes, including XTH9, are associated with:
#       (1) cl10/cl10_s2 founder-like compartment
#       (2) U2/U3/U7-high unbiased local modules
#       (3) founder-high / switch-positive cells
#       (4) possible shell-like states adjacent to shoot-founder-like cells
#
# Important caveat:
#   scRNA-seq cannot prove a spatial shell. This script identifies candidate
#   shell-like transcriptional programs; spatial validation is required.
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

# Add V3.1a module scores if available.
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
# 1. Post-hoc shell/epidermal/mechanical gene panel
# ------------------------------------------------------------------

epidermal_identity_genes <- c(
  "ATML1", "PDF2", "HDG1", "HDG2", "HDG11",
  "ACR4", "ALE2", "FDH"
)

cuticle_lipid_surface_genes <- c(
  "LACS1", "LACS2", "LACS4", "LACS9",
  "FAR2", "FAR3", "WSD1",
  "CER1", "CER2", "CER3", "CER4", "CER5", "CER6", "CER10",
  "KCS1", "KCS2", "KCS6", "KCS10", "KCR1", "PAS2", "ECR", "HCD1",
  "LTPG1", "LTPG2", "ABCG11", "ABCG12"
)

cell_wall_mechanical_genes <- c(
  "XTH9", "XTH4", "XTH17", "XTH18", "XTH19", "XTH20",
  "XTH21", "XTH22", "XTH23", "XTH24", "XTH26", "XTH27",
  "EXPA1", "EXPA8", "EXPA10", "EXPA15",
  "PME3", "PME31", "PMEI1", "PMEI2",
  "CESA1", "CESA3", "CESA6", "COBL4"
)

shoot_founder_reference_genes <- c(
  "WUS", "STM", "CLV3", "CUC1", "CUC2", "CUC3",
  "ESR1", "DRN", "ARR12"
)

root_competence_reference_genes <- c(
  "WOX11", "WOX5", "PLT7", "LBD16", "LBD29"
)

myb31_posthoc_genes <- c("MYB31")

gene_panel <- dplyr::bind_rows(
  data.frame(symbol = epidermal_identity_genes, category = "epidermal_identity", stringsAsFactors = FALSE),
  data.frame(symbol = cuticle_lipid_surface_genes, category = "cuticle_lipid_surface", stringsAsFactors = FALSE),
  data.frame(symbol = cell_wall_mechanical_genes, category = "cell_wall_mechanical", stringsAsFactors = FALSE),
  data.frame(symbol = shoot_founder_reference_genes, category = "shoot_founder_reference", stringsAsFactors = FALSE),
  data.frame(symbol = root_competence_reference_genes, category = "root_competence_reference", stringsAsFactors = FALSE),
  data.frame(symbol = myb31_posthoc_genes, category = "MYB31_posthoc", stringsAsFactors = FALSE)
) |>
  dplyr::distinct(symbol, .keep_all = TRUE)

manual_map <- data.frame(
  symbol = c(
    "ATML1", "MYB31", "FDH",
    "LACS1", "LACS2", "KCR1", "CUT1", "CER6", "CER10", "PAS2", "ECR", "HCD1",
    "KCS1", "KCS2", "KCS6", "KCS10",
    "WUS", "STM", "CLV3", "CUC1", "CUC2", "WOX11", "WOX5", "PLT7", "ARR12"
  ),
  tair_manual = c(
    "AT4G21750", "AT1G74650", "AT2G26250",
    "AT2G47240", "AT1G49430", "AT1G67730", "AT1G68530", "AT1G68530", "AT3G55360", "AT5G10480", "AT3G55360", "AT5G10480",
    "AT1G01120", "AT1G04220", "AT1G68530", "AT2G26250",
    "AT2G17950", "AT1G62360", "AT2G27250", "AT3G15170", "AT5G53950", "AT3G03660", "AT3G11260", "AT5G65510", "AT2G25180"
  ),
  stringsAsFactors = FALSE
)

write.csv(gene_panel,
          file.path(out_tab, "v3_1d_epidermal_mechanical_shell_gene_panel.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 2. Map gene symbols to TAIR/features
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
          file.path(out_tab, "v3_1d_epidermal_mechanical_shell_gene_mapping.csv"),
          row.names = FALSE)

available_genes <- gene_table |>
  dplyr::filter(available) |>
  dplyr::distinct(symbol, category, feature_used, .keep_all = TRUE)

missing_genes <- gene_table |>
  dplyr::filter(!available) |>
  dplyr::distinct(symbol, category, tair_final)

write.csv(available_genes,
          file.path(out_tab, "v3_1d_epidermal_mechanical_shell_genes_available.csv"),
          row.names = FALSE)

write.csv(missing_genes,
          file.path(out_tab, "v3_1d_epidermal_mechanical_shell_genes_missing.csv"),
          row.names = FALSE)

message("Available post-hoc shell/mechanical genes: ", nrow(available_genes))
message("Missing genes: ", nrow(missing_genes))

if (nrow(available_genes) == 0) {
  stop("No genes from the shell/mechanical panel found in object features.")
}

feature_to_symbol <- available_genes |>
  dplyr::select(feature_used, symbol, category) |>
  dplyr::distinct()

features_use <- unique(available_genes$feature_used)

# ------------------------------------------------------------------
# 3. Cell-level expression and category scores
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
          file.path(out_tab, "v3_1d_cell_level_shell_mechanical_expression_flags.csv"),
          row.names = FALSE)

# Long expression table
expr_long <- cell_df |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(unique(available_genes$symbol)),
    names_to = "symbol",
    values_to = "expression"
  ) |>
  dplyr::left_join(available_genes |> dplyr::select(symbol, category), by = "symbol")

# Category scores per cell
category_scores <- expr_long |>
  dplyr::group_by(cell, category) |>
  dplyr::summarise(
    category_score = mean(expression, na.rm = TRUE),
    .groups = "drop"
  ) |>
  tidyr::pivot_wider(names_from = category, values_from = category_score, values_fill = 0) |>
  dplyr::left_join(
    cell_df |> dplyr::select(cell, cluster, timepoint, sample_id,
                             dplyr::any_of(c("cl10_subcluster",
                                             "local_module_cluster",
                                             "founder_high_switch_positive"))),
    by = "cell"
  )

# Define shell-like candidate score:
# epidermal + cell wall + lipid/surface, independent of shoot-founder reference.
for (col in c("epidermal_identity", "cuticle_lipid_surface", "cell_wall_mechanical")) {
  if (!col %in% colnames(category_scores)) {
    category_scores[[col]] <- 0
  }
}

category_scores <- category_scores |>
  dplyr::mutate(
    shell_mechanical_score =
      scale(epidermal_identity)[, 1] +
      scale(cuticle_lipid_surface)[, 1] +
      scale(cell_wall_mechanical)[, 1]
  )

shell_q90 <- quantile(category_scores$shell_mechanical_score, 0.90, na.rm = TRUE)
shell_q95 <- quantile(category_scores$shell_mechanical_score, 0.95, na.rm = TRUE)

category_scores <- category_scores |>
  dplyr::mutate(
    shell_mechanical_top10pct = shell_mechanical_score >= shell_q90,
    shell_mechanical_top5pct = shell_mechanical_score >= shell_q95
  )

write.csv(category_scores,
          file.path(out_tab, "v3_1d_shell_mechanical_category_scores_single_cell.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 4. Summary by global cluster, cl10 subcluster, local cluster, founder status
# ------------------------------------------------------------------

summary_by_cluster <- expr_long |>
  dplyr::group_by(symbol, category, cluster) |>
  dplyr::summarise(
    mean_expression = mean(expression, na.rm = TRUE),
    pct_expressing = mean(expression > 0, na.rm = TRUE) * 100,
    n_cells = dplyr::n(),
    .groups = "drop"
  )

write.csv(summary_by_cluster,
          file.path(out_tab, "v3_1d_shell_mechanical_gene_expression_by_cluster.csv"),
          row.names = FALSE)

summary_category_by_cluster <- category_scores |>
  tidyr::pivot_longer(
    cols = c("epidermal_identity", "cuticle_lipid_surface", "cell_wall_mechanical",
             "shoot_founder_reference", "root_competence_reference", "MYB31_posthoc",
             "shell_mechanical_score"),
    names_to = "category_score_name",
    values_to = "score"
  ) |>
  dplyr::group_by(category_score_name, cluster) |>
  dplyr::summarise(
    mean_score = mean(score, na.rm = TRUE),
    pct_top10_shell = mean(shell_mechanical_top10pct, na.rm = TRUE) * 100,
    pct_top5_shell = mean(shell_mechanical_top5pct, na.rm = TRUE) * 100,
    .groups = "drop"
  )

write.csv(summary_category_by_cluster,
          file.path(out_tab, "v3_1d_shell_mechanical_category_scores_by_cluster.csv"),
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
            file.path(out_tab, "v3_1d_shell_mechanical_gene_expression_by_cl10_subcluster.csv"),
            row.names = FALSE)

  summary_category_by_cl10 <- category_scores |>
    dplyr::filter(!is.na(cl10_subcluster)) |>
    tidyr::pivot_longer(
      cols = c("epidermal_identity", "cuticle_lipid_surface", "cell_wall_mechanical",
               "shoot_founder_reference", "root_competence_reference", "MYB31_posthoc",
               "shell_mechanical_score"),
      names_to = "category_score_name",
      values_to = "score"
    ) |>
    dplyr::group_by(category_score_name, cl10_subcluster) |>
    dplyr::summarise(
      mean_score = mean(score, na.rm = TRUE),
      pct_top10_shell = mean(shell_mechanical_top10pct, na.rm = TRUE) * 100,
      pct_top5_shell = mean(shell_mechanical_top5pct, na.rm = TRUE) * 100,
      .groups = "drop"
    )

  write.csv(summary_category_by_cl10,
            file.path(out_tab, "v3_1d_shell_mechanical_category_scores_by_cl10_subcluster.csv"),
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
            file.path(out_tab, "v3_1d_shell_mechanical_gene_expression_by_founder_status.csv"),
            row.names = FALSE)

  category_by_founder <- category_scores |>
    dplyr::group_by(founder_high_switch_positive) |>
    dplyr::summarise(
      mean_epidermal_identity = mean(epidermal_identity, na.rm = TRUE),
      mean_cuticle_lipid_surface = mean(cuticle_lipid_surface, na.rm = TRUE),
      mean_cell_wall_mechanical = mean(cell_wall_mechanical, na.rm = TRUE),
      mean_shell_mechanical_score = mean(shell_mechanical_score, na.rm = TRUE),
      pct_top10_shell = mean(shell_mechanical_top10pct, na.rm = TRUE) * 100,
      pct_top5_shell = mean(shell_mechanical_top5pct, na.rm = TRUE) * 100,
      .groups = "drop"
    )

  write.csv(category_by_founder,
            file.path(out_tab, "v3_1d_shell_mechanical_category_scores_by_founder_status.csv"),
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
            file.path(out_tab, "v3_1d_shell_mechanical_gene_expression_by_local_cluster.csv"),
            row.names = FALSE)

  category_by_local <- category_scores |>
    dplyr::filter(!is.na(local_module_cluster)) |>
    tidyr::pivot_longer(
      cols = c("epidermal_identity", "cuticle_lipid_surface", "cell_wall_mechanical",
               "shoot_founder_reference", "root_competence_reference", "MYB31_posthoc",
               "shell_mechanical_score"),
      names_to = "category_score_name",
      values_to = "score"
    ) |>
    dplyr::group_by(category_score_name, local_module_cluster) |>
    dplyr::summarise(
      mean_score = mean(score, na.rm = TRUE),
      pct_top10_shell = mean(shell_mechanical_top10pct, na.rm = TRUE) * 100,
      pct_top5_shell = mean(shell_mechanical_top5pct, na.rm = TRUE) * 100,
      .groups = "drop"
    )

  write.csv(category_by_local,
            file.path(out_tab, "v3_1d_shell_mechanical_category_scores_by_local_cluster.csv"),
            row.names = FALSE)
}

# ------------------------------------------------------------------
# 5. Co-expression checks
# ------------------------------------------------------------------

flag_pairs <- list(
  XTH9_ATML1 = c("XTH9_pos", "ATML1_pos"),
  XTH9_WUS = c("XTH9_pos", "WUS_pos"),
  XTH9_CUC2 = c("XTH9_pos", "CUC2_pos"),
  XTH9_LACS1 = c("XTH9_pos", "LACS1_pos"),
  XTH9_FAR2 = c("XTH9_pos", "FAR2_pos"),
  ATML1_LACS1 = c("ATML1_pos", "LACS1_pos"),
  ATML1_FAR2 = c("ATML1_pos", "FAR2_pos"),
  ATML1_MYB31 = c("ATML1_pos", "MYB31_pos"),
  WUS_ATML1 = c("WUS_pos", "ATML1_pos"),
  WUS_XTH9 = c("WUS_pos", "XTH9_pos"),
  WUS_LACS1 = c("WUS_pos", "LACS1_pos"),
  WUS_FAR2 = c("WUS_pos", "FAR2_pos")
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
          file.path(out_tab, "v3_1d_shell_mechanical_coexpression_by_cluster.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 6. Candidate shell-like cells
# ------------------------------------------------------------------

shell_cells <- category_scores |>
  dplyr::filter(shell_mechanical_top5pct)

write.csv(shell_cells,
          file.path(out_tab, "v3_1d_shell_mechanical_top5pct_cells.csv"),
          row.names = FALSE)

shell_composition <- shell_cells |>
  dplyr::count(cluster, timepoint, name = "n") |>
  dplyr::group_by(cluster) |>
  dplyr::mutate(proportion_within_cluster_shell = n / sum(n)) |>
  dplyr::ungroup()

write.csv(shell_composition,
          file.path(out_tab, "v3_1d_shell_mechanical_top5pct_cell_composition.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 7. Figures
# ------------------------------------------------------------------

# Heatmap by cluster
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

pdf(file.path(out_fig, "v3_1d_shell_mechanical_gene_heatmap_by_cluster.pdf"),
    width = 12, height = max(8, nrow(mat_z) * 0.18))
pheatmap(
  mat_z,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_row = category_anno,
  show_rownames = TRUE,
  fontsize_row = 6,
  main = "Epidermal / mechanical / shell candidate genes by global cluster"
)
dev.off()

# Category scores by cluster
p_cat <- ggplot(summary_category_by_cluster,
                aes(x = cluster, y = mean_score,
                    color = category_score_name,
                    group = category_score_name)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  theme_bw(base_size = 12) +
  labs(title = "Epidermal / mechanical / shell category scores by cluster",
       subtitle = "Post-hoc validation; scRNA-seq cannot prove spatial shell",
       x = "Cluster",
       y = "Mean score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_fig, "v3_1d_shell_mechanical_category_scores_by_cluster.pdf"),
       p_cat, width = 11, height = 5)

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

    pdf(file.path(out_fig, "v3_1d_shell_mechanical_gene_heatmap_by_cl10_subcluster.pdf"),
        width = 7, height = max(8, nrow(mat2_z) * 0.18))
    pheatmap(
      mat2_z,
      cluster_rows = TRUE,
      cluster_cols = FALSE,
      annotation_row = anno2,
      show_rownames = TRUE,
      fontsize_row = 6,
      main = "Epidermal / mechanical / shell candidates by cl10 subcluster"
    )
    dev.off()
  }
}

# Feature plots for key genes/scores
key_genes <- c("ATML1", "MYB31", "XTH9", "LACS1", "FAR2", "WUS", "CUC2")
key_features <- available_genes$feature_used[match(key_genes, available_genes$symbol)]
key_features <- key_features[!is.na(key_features)]

# Add shell score to Seurat object for plotting
obj$shell_mechanical_score <- category_scores$shell_mechanical_score[match(colnames(obj), category_scores$cell)]
obj$shell_mechanical_top5pct <- category_scores$shell_mechanical_top5pct[match(colnames(obj), category_scores$cell)]

pdf(file.path(out_fig, "v3_1d_key_gene_featureplots_full_umap.pdf"),
    width = 12, height = 10)
plot_features <- unique(c(key_features, "shell_mechanical_score"))
plot_features <- plot_features[plot_features %in% c(rownames(obj), colnames(obj@meta.data))]
print(FeaturePlot(obj, features = plot_features, reduction = "umap", ncol = 3))
dev.off()

pdf(file.path(out_fig, "v3_1d_shell_mechanical_top5pct_umap.pdf"),
    width = 7, height = 6)
print(DimPlot(obj, reduction = "umap", group.by = "shell_mechanical_top5pct") +
        ggtitle("Candidate shell/mechanical-high cells"))
dev.off()

# Co-expression heatmap
selected_flags <- c(
  "XTH9_pos", "ATML1_pos", "MYB31_pos", "LACS1_pos", "FAR2_pos",
  "XTH9_ATML1", "XTH9_WUS", "XTH9_CUC2", "XTH9_LACS1", "XTH9_FAR2",
  "ATML1_LACS1", "ATML1_FAR2", "ATML1_MYB31",
  "WUS_ATML1", "WUS_XTH9", "WUS_LACS1", "WUS_FAR2"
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

  pdf(file.path(out_fig, "v3_1d_shell_mechanical_coexpression_heatmap_by_cluster.pdf"),
      width = 12, height = 7)
  pheatmap(
    co_mat,
    cluster_rows = FALSE,
    cluster_cols = TRUE,
    main = "Shell/mechanical candidate positivity and co-expression by cluster"
  )
  dev.off()
}

saveRDS(obj, file.path(out_proc, "AT_Shoot_rege_with_shell_mechanical_scores_v3_1d.rds"))

message("Done.")
message("Main outputs:")
message("  outputs/tables/v3_1d_shell_mechanical_gene_expression_by_cluster.csv")
message("  outputs/tables/v3_1d_shell_mechanical_gene_expression_by_cl10_subcluster.csv")
message("  outputs/tables/v3_1d_shell_mechanical_category_scores_by_cluster.csv")
message("  outputs/tables/v3_1d_shell_mechanical_category_scores_by_cl10_subcluster.csv")
message("  outputs/tables/v3_1d_shell_mechanical_coexpression_by_cluster.csv")
message("  outputs/tables/v3_1d_shell_mechanical_top5pct_cells.csv")
message("Figures:")
message("  outputs/figures/v3_1d_shell_mechanical_gene_heatmap_by_cluster.pdf")
message("  outputs/figures/v3_1d_shell_mechanical_gene_heatmap_by_cl10_subcluster.pdf")
message("  outputs/figures/v3_1d_key_gene_featureplots_full_umap.pdf")
message("  outputs/figures/v3_1d_shell_mechanical_top5pct_umap.pdf")
