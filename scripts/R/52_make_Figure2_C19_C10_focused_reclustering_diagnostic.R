#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 52_make_Figure2_C19_C10_focused_reclustering_diagnostic.R
#
# Purpose:
#   Build a Figure 2 diagnostic framework consistent with Figure 1 style.
#
# Logic:
#   Figure 1 highlighted C19 and C10 as off-dominant transition-relevant
#   clusters. C19 appeared spatially split in the global atlas, suggesting
#   that off-dominant clusters may contain internal substates. Here we perform
#   focused reclustering of BOTH C19 and C10 and evaluate whether local
#   substates differ by:
#     1) time window
#     2) atlas context
#     3) molecular state using the same transparent 8-gene framework as Fig. 1
#
# Important interpretation:
#   - C19_s* and C10_s* are focused local subclusters.
#   - C19_g1/C19_g2, if shown, are only global-UMAP spatial regions used to
#     annotate the original visual split of C19; they are NOT reclustering
#     results.
#   - No ATML1/PDF2/FAR2/LACS1/ABCG12 markers are used in this Figure 2
#     diagnostic. Those remain outside this transition-state framework.
#
# Outputs:
#   outputs/figures/manuscript_figures/Figure2_focused_reclustering_diagnostic/
#     Fig2A_C19_focused_reclustering.pdf/png
#     Fig2B_C19_time_context_marker_summary.pdf/png
#     Fig2C_C10_focused_reclustering.pdf/png
#     Fig2D_C10_time_context_marker_summary.pdf/png
#     Fig2E_global_mapping_C19_C10_substates.pdf/png
#     Figure2_focused_reclustering_diagnostic_overview.pdf/png
#
#   outputs/tables/Figure2_focused_reclustering_diagnostic_source_data.xlsx
#   or CSV fallback under:
#   outputs/tables/Figure2_focused_reclustering_diagnostic_source_data_csv/
# -------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(patchwork)
})

set.seed(123)

# -------------------------------------------------------------------------
# User options
# -------------------------------------------------------------------------

png_dpi <- 600

clusters_to_recluster <- c("cl19", "cl10")
contrast_cluster <- "cl19"
candidate_cluster <- "cl10"
dominant_backbone_clusters <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5")

timepoint_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
timepoint_labels <- c("D4", "D6", "D8", "D10", "D14", "D16")
names(timepoint_labels) <- timepoint_order

# Focused reclustering parameters. Resolution 0.2 gave 3 C19 subclusters
# in the previous diagnostic and is kept for consistency.
local_nfeatures <- 2000
local_npcs <- 20
local_dims <- 1:15
local_k.param <- 20
local_resolutions <- c(0.1, 0.2, 0.4)
primary_resolution <- 0.2

# C19 global split: diagnostic annotation only, not a reclustering result.
c19_global_umap_k <- 2

out_fig_dir <- file.path("outputs", "figures", "manuscript_figures", "Figure2_focused_reclustering_diagnostic")
out_table_dir <- file.path("outputs", "tables")
out_csv_dir <- file.path(out_table_dir, "Figure2_focused_reclustering_diagnostic_source_data_csv")
dir.create(out_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_csv_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# Input files
# -------------------------------------------------------------------------

rds_candidates <- c(
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"),
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed.rds"),
  file.path("data", "raw", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014.rds")
)

# -------------------------------------------------------------------------
# Marker framework: same 8-gene transparent panel as Figure 1 v12
# -------------------------------------------------------------------------

marker_panel <- tibble::tribble(
  ~stage_group, ~stage_order, ~gene_order, ~display_symbol, ~tair,       ~aliases,                                  ~interpretation,
  "Root/regeneration competence", 1, 1, "WOX5", "AT3G11260", "WOX5;AT3G11260",                            "root/regeneration competence context",
  "Root/regeneration competence", 1, 2, "PLT1", "AT3G20840", "PLT1;PLETHORA1;AIL3;AT3G20840",             "root/regeneration competence context",
  "Root/regeneration competence", 1, 3, "SCR",  "AT3G54220", "SCR;SCARECROW;AT3G54220",                   "SCR-high root-competence marker",
  "Shoot-founder / acquisition",  2, 4, "CUC2", "AT5G53950", "CUC2;CUP-SHAPED COTYLEDON2;AT5G53950",     "shoot-boundary / acquisition marker",
  "Shoot-founder / acquisition",  2, 5, "ESR2", "AT1G24590", "ESR2;DRNL;DORNROSCHEN-LIKE;AT1G24590",      "shoot acquisition / regeneration marker",
  "SAM initiation",               3, 6, "WUS",  "AT2G17950", "WUS;WUSCHEL;AT2G17950",                     "SAM-initiation clue",
  "SAM initiation",               3, 7, "STM",  "AT1G62360", "STM;SHOOTMERISTLESS;SHOOTMERISTEMLESS;AT1G62360", "SAM initiation / maintenance marker",
  "SAM initiation",               3, 8, "CLV3", "AT2G27250", "CLV3;CLAVATA3;AT2G27250",                   "nascent/established SAM central-zone marker"
)

gene_levels <- unique(as.character(marker_panel$display_symbol))
stage_levels <- unique(as.character(marker_panel$stage_group))

# -------------------------------------------------------------------------
# Helper functions
# -------------------------------------------------------------------------

message2 <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

find_first_existing <- function(paths, label = "file") {
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0) {
    stop("Could not find ", label, ". Tried:\n  ", paste(paths, collapse = "\n  "), call. = FALSE)
  }
  hit[[1]]
}

display_cluster <- function(x) {
  gsub("^cl", "C", as.character(x))
}

cluster_number <- function(x) {
  suppressWarnings(as.integer(gsub("^cl", "", as.character(x))))
}

natural_cluster_order <- function(x) {
  x <- unique(as.character(x))
  x[order(cluster_number(x))]
}

normalize_feature <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.\\d+$", "", x)
  toupper(x)
}

get_data_matrix <- function(obj, assay = DefaultAssay(obj)) {
  tryCatch(
    GetAssayData(obj, assay = assay, layer = "data"),
    error = function(e) GetAssayData(obj, assay = assay, slot = "data")
  )
}

feature_meta_safe <- function(obj, assay = DefaultAssay(obj)) {
  out <- tryCatch(obj[[assay]]@meta.features, error = function(e) data.frame())
  if (nrow(out) > 0) out$feature_rowname <- rownames(out)
  out
}

find_feature_for_gene <- function(display_symbol, tair, aliases, features, feature_meta = data.frame()) {
  alias_vec <- unique(c(display_symbol, tair, unlist(strsplit(aliases, ";", fixed = TRUE))))
  alias_vec <- alias_vec[!is.na(alias_vec) & nzchar(alias_vec)]

  norm_features <- normalize_feature(features)
  norm_aliases <- normalize_feature(alias_vec)

  exact_idx <- which(norm_features %in% norm_aliases)
  if (length(exact_idx) > 0) {
    return(list(
      feature_used = features[exact_idx[1]],
      match_type = "feature_rowname_exact_or_suffix_normalized",
      matched_alias = alias_vec[match(norm_features[exact_idx[1]], norm_aliases)]
    ))
  }

  if (nrow(feature_meta) > 0) {
    candidate_cols <- intersect(
      c("gene", "gene_name", "symbol", "external_gene_name", "gene_symbol", "tair", "TAIR", "annotation"),
      colnames(feature_meta)
    )
    for (cc in candidate_cols) {
      vals <- feature_meta[[cc]]
      idx <- which(normalize_feature(vals) %in% norm_aliases)
      if (length(idx) > 0) {
        return(list(
          feature_used = feature_meta$feature_rowname[idx[1]],
          match_type = paste0("meta_feature_", cc),
          matched_alias = as.character(vals[idx[1]])
        ))
      }
    }
  }

  partial_idx <- which(vapply(norm_aliases, function(a) any(grepl(a, norm_features, fixed = TRUE)), logical(1)))
  if (length(partial_idx) > 0) {
    a <- norm_aliases[partial_idx[1]]
    idx <- which(grepl(a, norm_features, fixed = TRUE))[1]
    return(list(
      feature_used = features[idx],
      match_type = "feature_rowname_partial",
      matched_alias = alias_vec[partial_idx[1]]
    ))
  }

  list(feature_used = NA_character_, match_type = "not_found", matched_alias = NA_character_)
}

safe_mean <- function(x) {
  if (length(x) == 0) return(NA_real_)
  mean(x, na.rm = TRUE)
}

safe_pct <- function(x) {
  if (length(x) == 0) return(NA_real_)
  mean(x > 0, na.rm = TRUE) * 100
}

make_time_palette <- function() {
  c(
    "D4-root"  = "#253494",
    "D6-root"  = "#2C7FB8",
    "D8-root"  = "#41B6C4",
    "D10-root" = "#7FCDBB",
    "D14-root" = "#FDBB84",
    "D16-root" = "#E31A1C"
  )
}

base_theme <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1),
      plot.subtitle = element_text(size = base_size - 1, color = "grey35"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 2),
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text = element_text(face = "bold", size = base_size - 1)
    )
}

save_plot <- function(plot, stem, width, height) {
  pdf_path <- file.path(out_fig_dir, paste0(stem, ".pdf"))
  png_path <- file.path(out_fig_dir, paste0(stem, ".png"))
  ggsave(pdf_path, plot, width = width, height = height, units = "in", device = cairo_pdf)
  ggsave(png_path, plot, width = width, height = height, units = "in", dpi = png_dpi)
  invisible(data.frame(file = stem, pdf = pdf_path, png = png_path))
}

write_source_workbook <- function(sheets, xlsx_path, csv_dir) {
  dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)

  for (nm in names(sheets)) {
    write.csv(sheets[[nm]], file.path(csv_dir, paste0(nm, ".csv")), row.names = FALSE)
  }

  if (requireNamespace("openxlsx", quietly = TRUE)) {
    wb <- openxlsx::createWorkbook()
    header_style <- openxlsx::createStyle(
      fontColour = "#FFFFFF",
      fgFill = "#0F766E",
      textDecoration = "bold",
      halign = "center"
    )
    for (nm in names(sheets)) {
      openxlsx::addWorksheet(wb, nm)
      openxlsx::writeData(wb, nm, sheets[[nm]])
      openxlsx::freezePane(wb, nm, firstRow = TRUE)
      if (ncol(sheets[[nm]]) > 0) {
        openxlsx::addStyle(wb, nm, header_style, rows = 1,
                           cols = seq_len(ncol(sheets[[nm]])), gridExpand = TRUE)
        openxlsx::setColWidths(wb, nm, cols = seq_len(ncol(sheets[[nm]])), widths = "auto")
      }
    }
    openxlsx::saveWorkbook(wb, xlsx_path, overwrite = TRUE)
    message2("Wrote source-data workbook: ", xlsx_path)
  } else {
    message2("Package openxlsx not available. Wrote CSV source sheets to: ", csv_dir)
  }
}

# -------------------------------------------------------------------------
# Load object and prepare global metadata
# -------------------------------------------------------------------------

rds_path <- find_first_existing(rds_candidates, label = "processed Seurat RDS")
message2("Reading Seurat object: ", rds_path)
obj <- readRDS(rds_path)

assay <- DefaultAssay(obj)
expr <- get_data_matrix(obj, assay = assay)
features <- rownames(expr)
feat_meta <- feature_meta_safe(obj, assay = assay)

meta <- obj@meta.data
meta$cell <- rownames(meta)

cluster_col <- dplyr::case_when(
  "seurat_clusters" %in% colnames(meta) ~ "seurat_clusters",
  "SCT_snn_res.1.2" %in% colnames(meta) ~ "SCT_snn_res.1.2",
  "SCT_snn_res.0.8" %in% colnames(meta) ~ "SCT_snn_res.0.8",
  TRUE ~ NA_character_
)
if (is.na(cluster_col)) {
  stop("Could not find cluster column. Expected seurat_clusters or SCT_snn_res.*", call. = FALSE)
}

time_col <- dplyr::case_when(
  "timepoint" %in% colnames(meta) ~ "timepoint",
  "origin" %in% colnames(meta) ~ "origin",
  "date" %in% colnames(meta) ~ "date",
  TRUE ~ NA_character_
)
if (is.na(time_col)) {
  stop("Could not find timepoint column. Expected timepoint, origin or date.", call. = FALSE)
}

umap_reduction <- dplyr::case_when(
  "umap" %in% names(obj@reductions) ~ "umap",
  "UMAP" %in% names(obj@reductions) ~ "UMAP",
  TRUE ~ NA_character_
)
if (is.na(umap_reduction)) {
  stop("No UMAP reduction found in object.", call. = FALSE)
}

umap_mat <- Embeddings(obj, reduction = umap_reduction)[, 1:2, drop = FALSE]
colnames(umap_mat) <- c("UMAP_1", "UMAP_2")

global_df <- meta |>
  mutate(
    cluster_raw = as.character(.data[[cluster_col]]),
    cluster = ifelse(grepl("^cl", cluster_raw), cluster_raw, paste0("cl", cluster_raw)),
    cluster = as.character(cluster),
    cluster_display = display_cluster(cluster),
    timepoint_raw = as.character(.data[[time_col]]),
    timepoint = dplyr::case_when(
      timepoint_raw %in% timepoint_order ~ timepoint_raw,
      grepl("^D[0-9]+", timepoint_raw) ~ paste0(sub("^(D[0-9]+).*", "\\1", timepoint_raw), "-root"),
      TRUE ~ timepoint_raw
    ),
    timepoint = factor(timepoint, levels = timepoint_order),
    timepoint_display = dplyr::recode(as.character(timepoint), !!!as.list(timepoint_labels))
  ) |>
  bind_cols(as.data.frame(umap_mat)[rownames(meta), , drop = FALSE]) |>
  filter(!is.na(cluster), !is.na(timepoint), !is.na(UMAP_1), !is.na(UMAP_2))

cluster_levels <- natural_cluster_order(global_df$cluster)
missing_clusters <- setdiff(clusters_to_recluster, cluster_levels)
if (length(missing_clusters) > 0) {
  stop("Missing target clusters: ", paste(missing_clusters, collapse = ", "),
       ". Available clusters: ", paste(cluster_levels, collapse = ", "),
       call. = FALSE)
}

# -------------------------------------------------------------------------
# Feature mapping
# -------------------------------------------------------------------------

feature_mapping <- marker_panel |>
  rowwise() |>
  mutate(
    tmp = list(find_feature_for_gene(display_symbol, tair, aliases, features, feat_meta)),
    feature_used = tmp$feature_used,
    match_type = tmp$match_type,
    matched_alias = tmp$matched_alias,
    available = !is.na(feature_used)
  ) |>
  ungroup() |>
  select(-tmp)

if (any(!feature_mapping$available)) {
  warning("Some 8-gene panel genes were not found: ",
          paste(feature_mapping$display_symbol[!feature_mapping$available], collapse = ", "))
}

# -------------------------------------------------------------------------
# Focused reclustering function
# -------------------------------------------------------------------------

focused_recluster <- function(target_cluster, prefix) {
  target_cells <- global_df$cell[global_df$cluster == target_cluster]
  message2(prefix, " cells: ", length(target_cells))

  obj_sub <- subset(obj, cells = target_cells)
  DefaultAssay(obj_sub) <- assay

  obj_sub <- FindVariableFeatures(obj_sub, nfeatures = local_nfeatures, verbose = FALSE)
  obj_sub <- ScaleData(obj_sub, features = VariableFeatures(obj_sub), verbose = FALSE)
  obj_sub <- RunPCA(obj_sub, features = VariableFeatures(obj_sub), npcs = local_npcs, verbose = FALSE)
  obj_sub <- FindNeighbors(obj_sub, dims = local_dims, k.param = local_k.param, verbose = FALSE)

  for (res in local_resolutions) {
    obj_sub <- FindClusters(
      obj_sub,
      resolution = res,
      algorithm = 1,
      verbose = FALSE
    )
  }

  primary_res_col <- paste0(assay, "_snn_res.", primary_resolution)
  if (!primary_res_col %in% colnames(obj_sub@meta.data)) {
    possible_res <- grep("snn_res", colnames(obj_sub@meta.data), value = TRUE)
    primary_res_col <- possible_res[length(possible_res)]
  }

  obj_sub <- RunUMAP(obj_sub, dims = local_dims, reduction = "pca", verbose = FALSE)

  local_umap <- Embeddings(obj_sub, reduction = "umap")[, 1:2, drop = FALSE]
  colnames(local_umap) <- c("local_UMAP_1", "local_UMAP_2")

  local_meta <- data.frame(
    cell = rownames(obj_sub@meta.data),
    parent_cluster = target_cluster,
    parent_display = display_cluster(target_cluster),
    local_cluster_raw = as.character(obj_sub@meta.data[[primary_res_col]]),
    local_cluster = paste0(display_cluster(target_cluster), "_s", as.character(obj_sub@meta.data[[primary_res_col]])),
    stringsAsFactors = FALSE
  ) |>
    bind_cols(as.data.frame(local_umap)[rownames(obj_sub@meta.data), , drop = FALSE]) |>
    left_join(
      global_df[, c("cell", "cluster", "cluster_display", "timepoint", "timepoint_display", "UMAP_1", "UMAP_2")],
      by = "cell"
    )

  list(obj = obj_sub, meta = local_meta, primary_res_col = primary_res_col)
}

message2("Focused reclustering C19...")
rec_c19 <- focused_recluster(contrast_cluster, "C19")
message2("Focused reclustering C10...")
rec_c10 <- focused_recluster(candidate_cluster, "C10")

local_meta_all <- bind_rows(rec_c19$meta, rec_c10$meta)

# -------------------------------------------------------------------------
# C19 global spatial region annotation only
# -------------------------------------------------------------------------

c19_global_region <- rec_c19$meta

km <- kmeans(c19_global_region[, c("UMAP_1", "UMAP_2")], centers = c19_global_umap_k, nstart = 100)
c19_global_region$c19_global_region_raw <- paste0("C19_graw", km$cluster)

c19_region_order <- c19_global_region |>
  group_by(c19_global_region_raw) |>
  summarise(median_UMAP_1 = median(UMAP_1), .groups = "drop") |>
  arrange(median_UMAP_1) |>
  mutate(c19_global_region = paste0("C19_g", row_number()))

c19_global_region <- c19_global_region |>
  left_join(c19_region_order, by = "c19_global_region_raw")

rec_c19$meta <- rec_c19$meta |>
  left_join(c19_global_region[, c("cell", "c19_global_region")], by = "cell")

local_meta_all <- bind_rows(rec_c19$meta, rec_c10$meta)

# -------------------------------------------------------------------------
# Atlas context: nearest global centroid
# -------------------------------------------------------------------------

# For each local subcluster cell, find nearest global context centroid.
# For C19, context includes dominant backbone and C10. For C10, context includes
# dominant backbone and C19. This is only a global-atlas context summary, not
# a lineage inference.
context_centroids <- global_df |>
  filter(cluster %in% c(dominant_backbone_clusters, contrast_cluster, candidate_cluster)) |>
  group_by(cluster, cluster_display) |>
  summarise(
    centroid_UMAP_1 = median(UMAP_1, na.rm = TRUE),
    centroid_UMAP_2 = median(UMAP_2, na.rm = TRUE),
    n_cells = n(),
    .groups = "drop"
  )

nearest_context_rows <- list()
for (i in seq_len(nrow(local_meta_all))) {
  this_parent <- local_meta_all$parent_cluster[i]
  allowed_context <- if (this_parent == contrast_cluster) {
    c(dominant_backbone_clusters, candidate_cluster)
  } else {
    c(dominant_backbone_clusters, contrast_cluster)
  }

  d <- context_centroids |>
    filter(cluster %in% allowed_context) |>
    mutate(distance = sqrt((local_meta_all$UMAP_1[i] - centroid_UMAP_1)^2 +
                             (local_meta_all$UMAP_2[i] - centroid_UMAP_2)^2)) |>
    arrange(distance) |>
    slice(1)

  nearest_context_rows[[i]] <- data.frame(
    cell = local_meta_all$cell[i],
    parent_cluster = this_parent,
    local_cluster = local_meta_all$local_cluster[i],
    nearest_context_cluster = d$cluster,
    nearest_context_display = d$cluster_display,
    nearest_context_distance = d$distance,
    stringsAsFactors = FALSE
  )
}
nearest_context <- bind_rows(nearest_context_rows)

local_meta_all <- local_meta_all |>
  left_join(nearest_context, by = c("cell", "parent_cluster", "local_cluster"))

nearest_context_summary <- nearest_context |>
  count(parent_cluster, local_cluster, nearest_context_cluster, nearest_context_display, name = "n_cells") |>
  group_by(parent_cluster, local_cluster) |>
  mutate(pct_cells = n_cells / sum(n_cells) * 100) |>
  ungroup() |>
  arrange(parent_cluster, local_cluster, desc(pct_cells))

# -------------------------------------------------------------------------
# Expression summaries for local subclusters
# -------------------------------------------------------------------------

cell_index <- setNames(seq_len(ncol(expr)), colnames(expr))
local_expr_meta <- local_meta_all |>
  filter(cell %in% colnames(expr)) |>
  mutate(cell_index = cell_index[cell])

compute_gene_group_summary <- function(group_df, group_col, panel_mapping) {
  groups <- unique(group_df[[group_col]])
  rows <- list()
  k <- 1

  for (i in seq_len(nrow(panel_mapping))) {
    gene <- panel_mapping[i, ]

    if (!gene$available) {
      for (gp in groups) {
        n_gp <- sum(group_df[[group_col]] == gp)
        rows[[k]] <- data.frame(
          stage_group = gene$stage_group,
          stage_order = gene$stage_order,
          gene_order = gene$gene_order,
          display_symbol = gene$display_symbol,
          tair = gene$tair,
          feature_used = NA_character_,
          group = gp,
          n_cells = n_gp,
          mean_expression = NA_real_,
          pct_expressing = NA_real_,
          stringsAsFactors = FALSE
        )
        k <- k + 1
      }
      next
    }

    v_all <- as.numeric(expr[gene$feature_used, group_df$cell_index, drop = TRUE])

    for (gp in groups) {
      idx <- which(group_df[[group_col]] == gp)
      vals <- v_all[idx]
      rows[[k]] <- data.frame(
        stage_group = gene$stage_group,
        stage_order = gene$stage_order,
        gene_order = gene$gene_order,
        display_symbol = gene$display_symbol,
        tair = gene$tair,
        feature_used = gene$feature_used,
        group = gp,
        n_cells = length(idx),
        mean_expression = safe_mean(vals),
        pct_expressing = safe_pct(vals),
        stringsAsFactors = FALSE
      )
      k <- k + 1
    }
  }

  bind_rows(rows)
}

marker_summary_all <- compute_gene_group_summary(local_expr_meta, "local_cluster", feature_mapping) |>
  left_join(local_meta_all |>
              distinct(local_cluster, parent_cluster, parent_display),
            by = c("group" = "local_cluster")) |>
  group_by(display_symbol) |>
  mutate(
    scaled_mean_expression = as.numeric(scale(mean_expression)),
    scaled_mean_expression = ifelse(is.nan(scaled_mean_expression), 0, scaled_mean_expression)
  ) |>
  ungroup()

marker_summary_c19 <- marker_summary_all |>
  filter(parent_cluster == contrast_cluster)

marker_summary_c10 <- marker_summary_all |>
  filter(parent_cluster == candidate_cluster)

# Stage-level scores for local subclusters.
stage_score_rows <- list()
ss <- 1
for (sg in stage_levels) {
  genes_sg <- feature_mapping |>
    filter(stage_group == sg, available) |>
    pull(feature_used)

  if (length(genes_sg) == 0) next

  mat_sg <- expr[genes_sg, local_expr_meta$cell_index, drop = FALSE]
  if (length(genes_sg) == 1) {
    score_vec <- as.numeric(mat_sg)
  } else {
    score_vec <- Matrix::colMeans(mat_sg)
  }

  for (lc in unique(local_expr_meta$local_cluster)) {
    idx <- which(local_expr_meta$local_cluster == lc)
    stage_score_rows[[ss]] <- data.frame(
      local_cluster = lc,
      parent_cluster = local_expr_meta$parent_cluster[idx[1]],
      parent_display = local_expr_meta$parent_display[idx[1]],
      stage_group = sg,
      n_cells = length(idx),
      mean_stage_score = safe_mean(score_vec[idx]),
      pct_stage_score_positive = safe_pct(score_vec[idx]),
      n_genes_available = length(genes_sg),
      genes_available = paste(feature_mapping$display_symbol[feature_mapping$stage_group == sg & feature_mapping$available], collapse = ", "),
      stringsAsFactors = FALSE
    )
    ss <- ss + 1
  }
}
stage_scores <- bind_rows(stage_score_rows)

# Timepoint composition for local subclusters.
local_timepoint_summary <- local_meta_all |>
  count(parent_cluster, parent_display, local_cluster, timepoint, timepoint_display, name = "n_cells") |>
  group_by(parent_cluster, local_cluster) |>
  mutate(pct_within_local_cluster = n_cells / sum(n_cells) * 100) |>
  ungroup()

local_subcluster_sizes <- local_meta_all |>
  count(parent_cluster, parent_display, local_cluster, name = "n_cells") |>
  group_by(parent_cluster) |>
  mutate(pct_within_parent = n_cells / sum(n_cells) * 100) |>
  ungroup()

# C19 local cluster vs global spatial region annotation.
c19_local_vs_global_region <- rec_c19$meta |>
  count(local_cluster, c19_global_region, name = "n_cells") |>
  group_by(local_cluster) |>
  mutate(pct_within_local_cluster = n_cells / sum(n_cells) * 100) |>
  ungroup()

# -------------------------------------------------------------------------
# Differential markers between local subclusters, diagnostic only
# -------------------------------------------------------------------------

find_local_markers <- function(rec, parent_name) {
  Idents(rec$obj) <- factor(rec$meta$local_cluster[match(colnames(rec$obj), rec$meta$cell)])
  lv <- levels(Idents(rec$obj))

  if (length(lv) < 2) {
    return(data.frame(parent_cluster = parent_name, feature = character(), error = "fewer than two local clusters"))
  }

  out <- tryCatch(
    FindAllMarkers(
      rec$obj,
      assay = assay,
      slot = "data",
      test.use = "wilcox",
      logfc.threshold = 0.10,
      min.pct = 0.05,
      only.pos = TRUE,
      verbose = FALSE
    ) |>
      mutate(parent_cluster = parent_name) |>
      arrange(cluster, p_val_adj, desc(avg_log2FC)),
    error = function(e) {
      warning("FindAllMarkers failed for ", parent_name, ": ", conditionMessage(e))
      data.frame(parent_cluster = parent_name, feature = character(), error = conditionMessage(e))
    }
  )

  out
}

message2("Finding local markers for C19 and C10...")
local_markers_c19 <- find_local_markers(rec_c19, contrast_cluster)
local_markers_c10 <- find_local_markers(rec_c10, candidate_cluster)
local_markers_all <- bind_rows(local_markers_c19, local_markers_c10)

# -------------------------------------------------------------------------
# Plotting
# -------------------------------------------------------------------------

time_palette <- make_time_palette()
manifest <- list()

local_cluster_palette <- c(
  "C19_s0" = "#E78AC3",
  "C19_s1" = "#66C2A5",
  "C19_s2" = "#8DA0CB",
  "C19_s3" = "#A6D854",
  "C19_s4" = "#FFD92F",
  "C10_s0" = "#1B9E77",
  "C10_s1" = "#D95F02",
  "C10_s2" = "#7570B3",
  "C10_s3" = "#E7298A",
  "C10_s4" = "#66A61E"
)

context_palette <- c(
  "C4" = "#6A3D9A",
  "C0" = "#E76F51",
  "C3" = "#4F7FF0",
  "C2" = "#21A600",
  "C1" = "#B3A100",
  "C5" = "#CC79A7",
  "C19" = "grey45",
  "C10" = "#009E73"
)

plot_local_triptych <- function(meta_df, title_prefix, include_global_region = FALSE) {
  p1 <- ggplot(meta_df, aes(local_UMAP_1, local_UMAP_2, color = local_cluster)) +
    geom_point(size = 0.22, alpha = 0.92) +
    scale_color_manual(values = local_cluster_palette, na.value = "grey50") +
    labs(
      title = paste0(title_prefix, " focused reclustering"),
      subtitle = "local subclusters",
      x = "local UMAP_1",
      y = "local UMAP_2",
      color = "local cluster"
    ) +
    base_theme()

  p2 <- ggplot(meta_df, aes(local_UMAP_1, local_UMAP_2, color = timepoint)) +
    geom_point(size = 0.22, alpha = 0.92) +
    scale_color_manual(values = time_palette, labels = timepoint_labels, drop = FALSE) +
    labs(
      title = paste0(title_prefix, " local UMAP by time"),
      subtitle = NULL,
      x = "local UMAP_1",
      y = "local UMAP_2",
      color = "time"
    ) +
    base_theme()

  if (include_global_region) {
    p3 <- ggplot(meta_df, aes(local_UMAP_1, local_UMAP_2, color = c19_global_region)) +
      geom_point(size = 0.22, alpha = 0.92) +
      scale_color_manual(values = c("C19_g1" = "grey65", "C19_g2" = "grey35"), na.value = "grey80") +
      labs(
        title = "Global spatial region overlay",
        subtitle = "C19_g1/g2 annotate global UMAP regions only",
        x = "local UMAP_1",
        y = "local UMAP_2",
        color = "global region"
      ) +
      base_theme()
  } else {
    p3 <- ggplot(meta_df, aes(local_UMAP_1, local_UMAP_2, color = nearest_context_display)) +
      geom_point(size = 0.22, alpha = 0.92) +
      scale_color_manual(values = context_palette, na.value = "grey75") +
      labs(
        title = paste0(title_prefix, " local UMAP by atlas context"),
        subtitle = "nearest global centroid context",
        x = "local UMAP_1",
        y = "local UMAP_2",
        color = "nearest context"
      ) +
      base_theme()
  }

  p1 + p2 + p3 + plot_layout(ncol = 3)
}

# A. C19 focused reclustering
pA <- plot_local_triptych(rec_c19$meta |> left_join(nearest_context, by = c("cell", "parent_cluster", "local_cluster")),
                          "C19", include_global_region = TRUE)
manifest[[length(manifest) + 1]] <- save_plot(pA, "Fig2A_C19_focused_reclustering", 13.0, 4.2)

# B. C19 time/context/marker summary
c19_time <- local_timepoint_summary |>
  filter(parent_cluster == contrast_cluster) |>
  mutate(
    timepoint_display = factor(timepoint_display, levels = timepoint_labels),
    timepoint = factor(timepoint, levels = timepoint_order)
  )

pB1 <- ggplot(c19_time,
              aes(x = timepoint_display, y = pct_within_local_cluster, fill = timepoint)) +
  geom_col(width = 0.76) +
  facet_wrap(~local_cluster, nrow = 1) +
  scale_fill_manual(values = time_palette, guide = "none") +
  labs(
    title = "C19 subcluster time windows",
    x = "time point",
    y = "% within subcluster"
  ) +
  base_theme(base_size = 8.5)

c19_context <- nearest_context_summary |>
  filter(parent_cluster == contrast_cluster) |>
  mutate(nearest_context_display = factor(nearest_context_display,
                                          levels = display_cluster(c(dominant_backbone_clusters, candidate_cluster))))

pB2 <- ggplot(c19_context,
              aes(x = local_cluster, y = pct_cells, fill = nearest_context_display)) +
  geom_col(width = 0.76) +
  scale_fill_manual(values = context_palette, na.value = "grey75") +
  labs(
    title = "C19 subcluster atlas context",
    x = "local subcluster",
    y = "% cells",
    fill = "nearest context"
  ) +
  base_theme(base_size = 8.5) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

plot_marker_dot <- function(marker_df, title_text) {
  marker_df |>
    filter(!is.na(mean_expression)) |>
    mutate(
      display_symbol = factor(display_symbol, levels = rev(unique(.env$gene_levels))),
      stage_group = factor(stage_group, levels = unique(.env$stage_levels))
    ) |>
    ggplot(aes(x = group, y = display_symbol, size = pct_expressing, color = scaled_mean_expression)) +
    geom_point(alpha = 0.9) +
    facet_grid(stage_group ~ ., scales = "free_y", space = "free_y") +
    scale_size_continuous(range = c(0.3, 5.2), limits = c(0, NA)) +
    scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
    labs(
      title = title_text,
      x = "local subcluster",
      y = NULL,
      size = "% expressing",
      color = "scaled mean\nexpression"
    ) +
    base_theme(base_size = 8.5) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text.y = element_text(angle = 0, face = "bold")
    )
}

pB3 <- plot_marker_dot(marker_summary_c19, "C19 subcluster molecular states")

pB <- (pB1 + pB2) / pB3 + plot_layout(heights = c(0.82, 1.18))
manifest[[length(manifest) + 1]] <- save_plot(pB, "Fig2B_C19_time_context_marker_summary", 9.8, 7.3)

# C. C10 focused reclustering
pC <- plot_local_triptych(rec_c10$meta |> left_join(nearest_context, by = c("cell", "parent_cluster", "local_cluster")),
                          "C10", include_global_region = FALSE)
manifest[[length(manifest) + 1]] <- save_plot(pC, "Fig2C_C10_focused_reclustering", 13.0, 4.2)

# D. C10 time/context/marker summary
c10_time <- local_timepoint_summary |>
  filter(parent_cluster == candidate_cluster) |>
  mutate(
    timepoint_display = factor(timepoint_display, levels = timepoint_labels),
    timepoint = factor(timepoint, levels = timepoint_order)
  )

pD1 <- ggplot(c10_time,
              aes(x = timepoint_display, y = pct_within_local_cluster, fill = timepoint)) +
  geom_col(width = 0.76) +
  facet_wrap(~local_cluster, nrow = 1) +
  scale_fill_manual(values = time_palette, guide = "none") +
  labs(
    title = "C10 subcluster time windows",
    x = "time point",
    y = "% within subcluster"
  ) +
  base_theme(base_size = 8.5)

c10_context <- nearest_context_summary |>
  filter(parent_cluster == candidate_cluster) |>
  mutate(nearest_context_display = factor(nearest_context_display,
                                          levels = display_cluster(c(dominant_backbone_clusters, contrast_cluster))))

pD2 <- ggplot(c10_context,
              aes(x = local_cluster, y = pct_cells, fill = nearest_context_display)) +
  geom_col(width = 0.76) +
  scale_fill_manual(values = context_palette, na.value = "grey75") +
  labs(
    title = "C10 subcluster atlas context",
    x = "local subcluster",
    y = "% cells",
    fill = "nearest context"
  ) +
  base_theme(base_size = 8.5) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

pD3 <- plot_marker_dot(marker_summary_c10, "C10 subcluster molecular states")

pD <- (pD1 + pD2) / pD3 + plot_layout(heights = c(0.82, 1.18))
manifest[[length(manifest) + 1]] <- save_plot(pD, "Fig2D_C10_time_context_marker_summary", 9.8, 7.3)

# E. Map local substates back to global atlas
global_background <- global_df |>
  filter(!cluster %in% clusters_to_recluster)

pE_c19 <- ggplot() +
  geom_point(data = global_background, aes(UMAP_1, UMAP_2), color = "grey86", size = 0.035, alpha = 0.35) +
  geom_point(data = rec_c19$meta, aes(UMAP_1, UMAP_2, color = local_cluster), size = 0.12, alpha = 0.92) +
  scale_color_manual(values = local_cluster_palette, na.value = "grey50") +
  labs(
    title = "C19 local substates in global atlas",
    x = "UMAP_1", y = "UMAP_2", color = "C19 subcluster"
  ) +
  base_theme(base_size = 8.5)

pE_c10 <- ggplot() +
  geom_point(data = global_background, aes(UMAP_1, UMAP_2), color = "grey86", size = 0.035, alpha = 0.35) +
  geom_point(data = rec_c10$meta, aes(UMAP_1, UMAP_2, color = local_cluster), size = 0.12, alpha = 0.92) +
  scale_color_manual(values = local_cluster_palette, na.value = "grey50") +
  labs(
    title = "C10 local substates in global atlas",
    x = "UMAP_1", y = "UMAP_2", color = "C10 subcluster"
  ) +
  base_theme(base_size = 8.5)

pE <- pE_c19 + pE_c10 + plot_layout(ncol = 2)
manifest[[length(manifest) + 1]] <- save_plot(pE, "Fig2E_global_mapping_C19_C10_substates", 9.8, 4.2)

# Combined overview layout
overview <- (pA / pB / pC / pD / pE) +
  plot_layout(heights = c(0.88, 1.46, 0.88, 1.46, 0.95)) +
  plot_annotation(
    title = "Figure 2 diagnostic. Focused reclustering resolves substates within off-dominant transition-relevant clusters",
    theme = theme(plot.title = element_text(face = "bold", size = 14))
  )

manifest[[length(manifest) + 1]] <- save_plot(overview, "Figure2_focused_reclustering_diagnostic_overview", 13.5, 22.0)

# -------------------------------------------------------------------------
# Decision summary
# -------------------------------------------------------------------------

peak_time_by_subcluster <- local_timepoint_summary |>
  group_by(parent_cluster, parent_display, local_cluster) |>
  slice_max(order_by = pct_within_local_cluster, n = 1, with_ties = FALSE) |>
  ungroup() |>
  transmute(parent_cluster, parent_display, local_cluster,
            peak_timepoint = timepoint_display,
            peak_pct = pct_within_local_cluster)

dominant_context_by_subcluster <- nearest_context_summary |>
  group_by(parent_cluster, local_cluster) |>
  slice_max(order_by = pct_cells, n = 1, with_ties = FALSE) |>
  ungroup() |>
  transmute(parent_cluster, local_cluster,
            dominant_nearest_context = nearest_context_display,
            dominant_nearest_context_pct = pct_cells)

stage_score_wide <- stage_scores |>
  select(parent_cluster, parent_display, local_cluster, stage_group, mean_stage_score) |>
  tidyr::pivot_wider(names_from = stage_group, values_from = mean_stage_score)

subcluster_interpretation <- local_subcluster_sizes |>
  left_join(peak_time_by_subcluster, by = c("parent_cluster", "parent_display", "local_cluster")) |>
  left_join(dominant_context_by_subcluster, by = c("parent_cluster", "local_cluster")) |>
  left_join(stage_score_wide, by = c("parent_cluster", "parent_display", "local_cluster")) |>
  arrange(parent_cluster, local_cluster)

decision_summary <- tibble::tibble(
  question = c(
    "What is treated as a focused reclustering result?",
    "What is the role of C19_g1/C19_g2?",
    "Does the script test time-window differences?",
    "Does the script test atlas-context differences?",
    "Does the script test molecular-state differences?",
    "What should be considered for main Figure 2?"
  ),
  answer = c(
    "C19_s* and C10_s* are the focused local subclusters from graph-based reclustering.",
    "C19_g1/C19_g2 are only diagnostic global-UMAP spatial annotations for the visual split of C19; they are not reclustering results.",
    "Yes. Inspect local_timepoint_summary and panels Fig2B/Fig2D time-window subplots.",
    "Yes. Inspect nearest_context_summary and panels Fig2B/Fig2D atlas-context subplots.",
    "Yes. Inspect marker_summary_all and the 8-gene dotplots for C19 and C10 subclusters.",
    "A compact main Figure 2 can include focused reclustering UMAPs, subcluster time composition, 8-gene dotplots, and global mapping for key substates."
  )
)

# -------------------------------------------------------------------------
# Source data workbook / CSV fallback
# -------------------------------------------------------------------------

manifest_df <- bind_rows(manifest)

readme <- tibble::tibble(
  item = c(
    "purpose",
    "input_object",
    "assay",
    "global_cluster_column",
    "timepoint_column",
    "clusters_reclustered",
    "dominant_backbone_clusters",
    "local_reclustering_resolution",
    "marker_panel",
    "excluded_markers",
    "interpretation_caution"
  ),
  value = c(
    "Diagnostic framework for Figure 2 focused reclustering of C19 and C10.",
    rds_path,
    assay,
    cluster_col,
    time_col,
    paste(display_cluster(clusters_to_recluster), collapse = ", "),
    paste(display_cluster(dominant_backbone_clusters), collapse = ", "),
    as.character(primary_resolution),
    paste(marker_panel$display_symbol, collapse = ", "),
    "ATML1, PDF2, FAR2, LACS1 and ABCG12 are intentionally excluded from this transition-state diagnostic.",
    "Focused reclustering is exploratory and should be interpreted together with timepoint composition, atlas context and marker programs. UMAP proximity alone should not be interpreted as lineage."
  )
)

source_sheets <- list(
  README = readme,
  Local_subcluster_cells = local_meta_all,
  Local_subcluster_sizes = local_subcluster_sizes,
  Local_timepoint_summary = local_timepoint_summary,
  Nearest_context_summary = nearest_context_summary,
  Marker_summary_all = marker_summary_all,
  Marker_summary_C19 = marker_summary_c19,
  Marker_summary_C10 = marker_summary_c10,
  Stage_scores = stage_scores,
  C19_local_vs_global_region = c19_local_vs_global_region,
  Local_markers_all = local_markers_all,
  Feature_mapping = feature_mapping,
  Subcluster_interpretation = subcluster_interpretation,
  Decision_summary = decision_summary,
  Figure_manifest = manifest_df
)

write_source_workbook(
  sheets = source_sheets,
  xlsx_path = file.path(out_table_dir, "Figure2_focused_reclustering_diagnostic_source_data.xlsx"),
  csv_dir = out_csv_dir
)

message2("Done.")
message2("Main diagnostic plots:")
message2("  ", file.path(out_fig_dir, "Fig2A_C19_focused_reclustering.pdf"))
message2("  ", file.path(out_fig_dir, "Fig2B_C19_time_context_marker_summary.pdf"))
message2("  ", file.path(out_fig_dir, "Fig2C_C10_focused_reclustering.pdf"))
message2("  ", file.path(out_fig_dir, "Fig2D_C10_time_context_marker_summary.pdf"))
message2("  ", file.path(out_fig_dir, "Fig2E_global_mapping_C19_C10_substates.pdf"))
message2("  ", file.path(out_fig_dir, "Figure2_focused_reclustering_diagnostic_overview.pdf"))
message2("Source data:")
message2("  ", file.path(out_table_dir, "Figure2_focused_reclustering_diagnostic_source_data.xlsx"))
message2("  ", out_csv_dir)
