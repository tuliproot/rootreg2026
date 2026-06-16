#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 53_test_C10_resolution_oldlabel_reconciliation.R
#
# Purpose:
#   Reconcile why the current Figure 2 diagnostic resolved C10 into two
#   local subclusters, whereas previous analyses referred to three C10
#   substates, including a rare cl10_s2-like subset.
#
# Questions:
#   1. Does C10 split into 2, 3, or more subclusters across a resolution grid?
#   2. At which resolution does a 3-cluster solution first appear?
#   3. If old C10 labels are available in metadata or previous cell-metadata
#      tables, where does the old cl10_s2-like subset map in the new
#      multi-resolution clustering?
#   4. Is the possible third C10 cluster stable, rare, time-structured, and
#      distinguishable using the same 8-gene transition-state framework as
#      Figure 1/2?
#
# Important:
#   - This is diagnostic. It does not redefine the global atlas.
#   - Old labels, if found, are used only for reconciliation.
#   - ATML1/PDF2/FAR2/LACS1/ABCG12 are not used here; this diagnostic uses
#     the same 8 genes as Figure 1/2.
#
# Outputs:
#   outputs/figures/manuscript_figures/C10_resolution_reconciliation/
#     C10_local_umap_time_context.pdf/png
#     C10_resolution_cluster_count.pdf/png
#     C10_resolution_umap_grid.pdf/png
#     C10_selected_resolution_summary.pdf/png
#     C10_selected_resolution_marker_dotplot_8gene.pdf/png
#     C10_old_label_umap.pdf/png                 if old labels found
#     C10_old_label_overlap_heatmap.pdf/png      if old labels found
#
#   outputs/tables/C10_resolution_reconciliation_source_data.xlsx
#   or CSV fallback under:
#   outputs/tables/C10_resolution_reconciliation_source_data_csv/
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

target_cluster <- "cl10"
contrast_cluster <- "cl19"
dominant_backbone_clusters <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5")
atlas_context_clusters <- c(dominant_backbone_clusters, contrast_cluster)

timepoint_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
timepoint_labels <- c("D4", "D6", "D8", "D10", "D14", "D16")
names(timepoint_labels) <- timepoint_order

# Multi-resolution grid. Include the current Figure 2 resolution 0.2 and
# higher values to test whether the rare third subcluster reappears.
resolution_grid <- c(0.05, 0.10, 0.20, 0.30, 0.40, 0.60, 0.80, 1.00, 1.20)

current_fig2_resolution <- 0.20

# Local C10 workflow parameters.
local_nfeatures <- 2000
local_npcs <- 20
local_dims <- 1:15
local_k.param <- 20

out_fig_dir <- file.path("outputs", "figures", "manuscript_figures", "C10_resolution_reconciliation")
out_table_dir <- file.path("outputs", "tables")
out_csv_dir <- file.path(out_table_dir, "C10_resolution_reconciliation_source_data_csv")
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

# Optional old branch/subcluster metadata files. These are only used if they
# contain cell-level metadata and recognizable old C10 labels.
old_label_file_candidates <- c(
  file.path("outputs", "tables", "v3_3_founder_branch_cell_metadata.csv"),
  file.path("outputs", "tables", "v3_3_founder_branch_cl10_subcluster_summary.csv"),
  file.path("outputs", "tables", "v2_7_cl10_subcluster_sizes.csv"),
  "v3_3_founder_branch_cell_metadata.csv",
  "v3_3_founder_branch_cl10_subcluster_summary.csv",
  "v2_7_cl10_subcluster_sizes.csv"
)

# -------------------------------------------------------------------------
# Marker framework: same 8-gene transition-state panel as Figure 1/2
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

find_existing_optional <- function(paths) {
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0) return(character())
  hit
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

detect_old_label_in_metadata <- function(meta_df, cells) {
  candidate_cols <- colnames(meta_df)

  # Prefer columns whose names indicate old/local/subcluster labels.
  name_priority <- grepl("cl10|c10|subcluster|sub_cluster|local|branch|terminal|founder", candidate_cols, ignore.case = TRUE)
  candidate_cols <- c(candidate_cols[name_priority], candidate_cols[!name_priority])
  candidate_cols <- unique(candidate_cols)

  for (cc in candidate_cols) {
    vals <- as.character(meta_df[cells, cc, drop = TRUE])
    vals_non_na <- vals[!is.na(vals)]

    if (length(vals_non_na) == 0) next

    # Strong evidence: values contain cl10_s or C10_s.
    if (any(grepl("cl10[_-]?s|C10[_-]?s", vals_non_na, ignore.case = TRUE))) {
      return(list(
        source = "Seurat_metadata",
        column = cc,
        labels = vals,
        reason = "values_contain_cl10_s_or_C10_s"
      ))
    }

    # Weaker evidence: column name says C10/subcluster and has 2-5 distinct labels.
    if (grepl("cl10|c10", cc, ignore.case = TRUE) &&
        grepl("subcluster|sub_cluster|local|branch|terminal|founder", cc, ignore.case = TRUE)) {
      nlev <- length(unique(vals_non_na))
      if (nlev >= 2 && nlev <= 8) {
        return(list(
          source = "Seurat_metadata",
          column = cc,
          labels = vals,
          reason = "column_name_suggests_C10_subcluster"
        ))
      }
    }
  }

  NULL
}

detect_old_label_from_files <- function(paths, cells) {
  existing <- find_existing_optional(paths)
  if (length(existing) == 0) return(NULL)

  for (fp in existing) {
    df <- tryCatch(read.csv(fp, stringsAsFactors = FALSE), error = function(e) NULL)
    if (is.null(df) || nrow(df) == 0) next

    # Candidate cell columns.
    cell_cols <- intersect(c("cell", "barcode", "cell_id", "Cell", "cells", "rownames", "X"), colnames(df))
    if (length(cell_cols) == 0) {
      # Try any column with substantial overlap with C10 cell names.
      overlaps <- vapply(colnames(df), function(cc) sum(as.character(df[[cc]]) %in% cells), numeric(1))
      if (max(overlaps, na.rm = TRUE) > 10) {
        cell_cols <- names(which.max(overlaps))
      }
    }
    if (length(cell_cols) == 0) next

    cell_col <- cell_cols[1]
    df$.__cell__ <- as.character(df[[cell_col]])

    # Label columns.
    label_cols <- colnames(df)[grepl("cl10|c10|subcluster|sub_cluster|local|branch|terminal|founder", colnames(df), ignore.case = TRUE)]
    label_cols <- setdiff(label_cols, cell_col)

    for (lc in label_cols) {
      vals <- as.character(df[[lc]])
      overlap_vals <- vals[df$.__cell__ %in% cells]
      overlap_vals <- overlap_vals[!is.na(overlap_vals)]
      if (length(overlap_vals) == 0) next

      if (any(grepl("cl10[_-]?s|C10[_-]?s", overlap_vals, ignore.case = TRUE)) ||
          (length(unique(overlap_vals)) >= 2 && length(unique(overlap_vals)) <= 8)) {
        merged <- data.frame(cell = cells, stringsAsFactors = FALSE) |>
          left_join(df[, c(".__cell__", lc)], by = c("cell" = ".__cell__"))
        return(list(
          source = fp,
          column = lc,
          labels = as.character(merged[[lc]]),
          reason = "external_file_cell_level_label"
        ))
      }
    }
  }

  NULL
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

if (!target_cluster %in% global_df$cluster) {
  stop("Target cluster ", target_cluster, " not found.", call. = FALSE)
}

target_cells <- global_df$cell[global_df$cluster == target_cluster]
message2("C10 cells: ", length(target_cells))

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
# Focused C10 multi-resolution reclustering
# -------------------------------------------------------------------------

message2("Subsetting and multi-resolution reclustering C10...")
obj_c10 <- subset(obj, cells = target_cells)
DefaultAssay(obj_c10) <- assay

obj_c10 <- FindVariableFeatures(obj_c10, nfeatures = 2000, verbose = FALSE)
obj_c10 <- ScaleData(obj_c10, features = VariableFeatures(obj_c10), verbose = FALSE)
obj_c10 <- RunPCA(obj_c10, features = VariableFeatures(obj_c10), npcs = local_npcs, verbose = FALSE)
obj_c10 <- FindNeighbors(obj_c10, dims = local_dims, k.param = local_k.param, verbose = FALSE)

for (res in resolution_grid) {
  obj_c10 <- FindClusters(
    obj_c10,
    resolution = res,
    algorithm = 1,
    verbose = FALSE
  )
}

obj_c10 <- RunUMAP(obj_c10, dims = local_dims, reduction = "pca", verbose = FALSE)

local_umap <- Embeddings(obj_c10, reduction = "umap")[, 1:2, drop = FALSE]
colnames(local_umap) <- c("local_UMAP_1", "local_UMAP_2")

# Identify clustering columns created by FindClusters.
resolution_to_col <- data.frame(
  resolution = resolution_grid,
  expected_col = paste0(assay, "_snn_res.", resolution_grid),
  stringsAsFactors = FALSE
)

available_cols <- colnames(obj_c10@meta.data)
resolution_to_col$cluster_col <- vapply(resolution_grid, function(res) {
  # Column names can be formatted as 0.1 or 0.10 depending on Seurat.
  pattern <- paste0("snn_res\\.", gsub("\\.", "\\\\.", as.character(res)), "$")
  hit <- grep(pattern, available_cols, value = TRUE)
  if (length(hit) == 0) {
    pattern2 <- paste0("snn_res\\.", format(res, trim = TRUE, scientific = FALSE), "$")
    hit <- grep(pattern2, available_cols, value = TRUE)
  }
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}, character(1))

if (any(is.na(resolution_to_col$cluster_col))) {
  stop("Could not find clustering columns for resolutions: ",
       paste(resolution_to_col$resolution[is.na(resolution_to_col$cluster_col)], collapse = ", "),
       call. = FALSE)
}

local_meta <- data.frame(
  cell = rownames(obj_c10@meta.data),
  stringsAsFactors = FALSE
) |>
  bind_cols(as.data.frame(local_umap)[rownames(obj_c10@meta.data), , drop = FALSE]) |>
  left_join(
    global_df[, c("cell", "cluster", "cluster_display", "timepoint", "timepoint_display", "UMAP_1", "UMAP_2")],
    by = "cell"
  )

# Add labels for every resolution.
for (i in seq_len(nrow(resolution_to_col))) {
  res <- resolution_to_col$resolution[i]
  col <- resolution_to_col$cluster_col[i]
  new_col <- paste0("res_", gsub("\\.", "_", as.character(res)))
  local_meta[[new_col]] <- paste0("C10_r", res, "_s", as.character(obj_c10@meta.data[[col]]))
}

# Current Figure 2 resolution.
current_res_col <- paste0("res_", gsub("\\.", "_", as.character(current_fig2_resolution)))
if (!current_res_col %in% colnames(local_meta)) {
  current_res_col <- paste0("res_", gsub("\\.", "_", format(current_fig2_resolution, trim = TRUE, scientific = FALSE)))
}

# -------------------------------------------------------------------------
# Atlas context
# -------------------------------------------------------------------------

context_centroids <- global_df |>
  filter(cluster %in% atlas_context_clusters) |>
  group_by(cluster, cluster_display) |>
  summarise(
    centroid_UMAP_1 = median(UMAP_1, na.rm = TRUE),
    centroid_UMAP_2 = median(UMAP_2, na.rm = TRUE),
    n_cells = n(),
    .groups = "drop"
  )

nearest_context_rows <- list()
for (i in seq_len(nrow(local_meta))) {
  d <- context_centroids |>
    mutate(distance = sqrt((local_meta$UMAP_1[i] - centroid_UMAP_1)^2 +
                             (local_meta$UMAP_2[i] - centroid_UMAP_2)^2)) |>
    arrange(distance) |>
    slice(1)
  nearest_context_rows[[i]] <- data.frame(
    cell = local_meta$cell[i],
    nearest_context_cluster = d$cluster,
    nearest_context_display = d$cluster_display,
    nearest_context_distance = d$distance,
    stringsAsFactors = FALSE
  )
}
nearest_context <- bind_rows(nearest_context_rows)

local_meta <- local_meta |>
  left_join(nearest_context, by = "cell")

# -------------------------------------------------------------------------
# Old-label detection and reconciliation
# -------------------------------------------------------------------------

old_label_detected <- detect_old_label_in_metadata(meta, target_cells)

if (is.null(old_label_detected)) {
  old_label_detected <- detect_old_label_from_files(old_label_file_candidates, target_cells)
}

if (!is.null(old_label_detected)) {
  local_meta$old_C10_label <- as.character(old_label_detected$labels[match(local_meta$cell, target_cells)])
  old_label_info <- data.frame(
    old_label_found = TRUE,
    source = old_label_detected$source,
    column = old_label_detected$column,
    reason = old_label_detected$reason,
    stringsAsFactors = FALSE
  )
  message2("Old C10 labels found from ", old_label_detected$source, " column ", old_label_detected$column)
} else {
  local_meta$old_C10_label <- NA_character_
  old_label_info <- data.frame(
    old_label_found = FALSE,
    source = NA_character_,
    column = NA_character_,
    reason = "No cell-level old C10 labels detected in Seurat metadata or optional files.",
    stringsAsFactors = FALSE
  )
  message2("No old C10 labels detected. Multi-resolution diagnostics will still be generated.")
}

# Convert local_meta into long format across resolutions.
resolution_long <- local_meta |>
  select(cell, timepoint, timepoint_display, nearest_context_cluster, nearest_context_display,
         old_C10_label, starts_with("res_")) |>
  tidyr::pivot_longer(
    cols = starts_with("res_"),
    names_to = "resolution_label",
    values_to = "local_cluster"
  ) |>
  mutate(
    resolution = as.numeric(gsub("_", ".", sub("^res_", "", resolution_label))),
    resolution = factor(resolution, levels = resolution_grid)
  )

resolution_summary <- resolution_long |>
  count(resolution, local_cluster, name = "n_cells") |>
  group_by(resolution) |>
  summarise(
    n_clusters = n(),
    min_cluster_size = min(n_cells),
    max_cluster_size = max(n_cells),
    median_cluster_size = median(n_cells),
    cluster_sizes = paste(local_cluster, n_cells, sep = ":", collapse = "; "),
    .groups = "drop"
  ) |>
  mutate(
    resolution_numeric = as.numeric(as.character(resolution)),
    has_three_clusters = n_clusters == 3
  )

selected_resolution <- resolution_summary |>
  filter(n_clusters == 3) |>
  arrange(resolution_numeric) |>
  slice(1) |>
  pull(resolution_numeric)

if (length(selected_resolution) == 0) {
  selected_resolution <- resolution_summary |>
    mutate(distance_to_three = abs(n_clusters - 3)) |>
    arrange(distance_to_three, resolution_numeric) |>
    slice(1) |>
    pull(resolution_numeric)
}

selected_res_col <- paste0("res_", gsub("\\.", "_", as.character(selected_resolution)))
if (!selected_res_col %in% colnames(local_meta)) {
  stop("Selected resolution column not found: ", selected_res_col, call. = FALSE)
}
local_meta$selected_resolution_cluster <- local_meta[[selected_res_col]]

cluster_sizes_by_resolution <- resolution_long |>
  count(resolution, local_cluster, name = "n_cells") |>
  group_by(resolution) |>
  mutate(pct_cells = n_cells / sum(n_cells) * 100) |>
  ungroup()

selected_timepoint_summary <- local_meta |>
  count(selected_resolution_cluster, timepoint, timepoint_display, name = "n_cells") |>
  group_by(selected_resolution_cluster) |>
  mutate(pct_within_cluster = n_cells / sum(n_cells) * 100) |>
  ungroup()

selected_context_summary <- local_meta |>
  count(selected_resolution_cluster, nearest_context_cluster, nearest_context_display, name = "n_cells") |>
  group_by(selected_resolution_cluster) |>
  mutate(pct_cells = n_cells / sum(n_cells) * 100) |>
  ungroup()

# Old-label overlap if old labels found.
if (old_label_info$old_label_found[1]) {
  old_label_overlap_by_resolution <- resolution_long |>
    filter(!is.na(old_C10_label)) |>
    count(resolution, local_cluster, old_C10_label, name = "n_cells") |>
    group_by(resolution, local_cluster) |>
    mutate(pct_of_new_cluster = n_cells / sum(n_cells) * 100) |>
    ungroup() |>
    group_by(resolution, old_C10_label) |>
    mutate(pct_of_old_label = n_cells / sum(n_cells) * 100) |>
    ungroup()

  # Try to identify old cl10_s2-like label.
  old_labels <- unique(na.omit(local_meta$old_C10_label))
  old_s2_candidates <- old_labels[grepl("s2|_2$|\\.2$|terminal|target", old_labels, ignore.case = TRUE)]
  if (length(old_s2_candidates) == 0 && length(old_labels) >= 3) {
    # If labels are plain 0/1/2, use the one containing 2 or the rarest old label.
    old_s2_candidates <- old_labels[grepl("2", old_labels)]
  }
  if (length(old_s2_candidates) == 0 && length(old_labels) > 0) {
    old_counts <- table(local_meta$old_C10_label)
    old_s2_candidates <- names(which.min(old_counts))
  }
  old_s2_label <- old_s2_candidates[1]

  old_s2_capture_summary <- old_label_overlap_by_resolution |>
    filter(old_C10_label == old_s2_label) |>
    group_by(resolution) |>
    slice_max(order_by = pct_of_old_label, n = 1, with_ties = FALSE) |>
    ungroup() |>
    arrange(resolution) |>
    mutate(old_s2_label = old_s2_label)

  old_label_selected_overlap <- old_label_overlap_by_resolution |>
    filter(as.numeric(as.character(resolution)) == selected_resolution)
} else {
  old_label_overlap_by_resolution <- data.frame()
  old_s2_capture_summary <- data.frame()
  old_label_selected_overlap <- data.frame()
  old_s2_label <- NA_character_
}

# -------------------------------------------------------------------------
# Marker summaries for selected and all-resolution clusters
# -------------------------------------------------------------------------

cell_index <- setNames(seq_len(ncol(expr)), colnames(expr))
expr_meta <- local_meta |>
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

selected_marker_summary <- compute_gene_group_summary(expr_meta, "selected_resolution_cluster", feature_mapping) |>
  mutate(selected_resolution = selected_resolution) |>
  group_by(display_symbol) |>
  mutate(
    scaled_mean_expression = as.numeric(scale(mean_expression)),
    scaled_mean_expression = ifelse(is.nan(scaled_mean_expression), 0, scaled_mean_expression)
  ) |>
  ungroup()

# All-resolution marker summary can be large but useful.
all_resolution_marker_rows <- list()
rr <- 1
for (res in resolution_grid) {
  res_col <- paste0("res_", gsub("\\.", "_", as.character(res)))
  tmp_meta <- expr_meta |>
    mutate(group = .data[[res_col]])
  all_resolution_marker_rows[[rr]] <- compute_gene_group_summary(tmp_meta, "group", feature_mapping) |>
    mutate(resolution = res)
  rr <- rr + 1
}
all_resolution_marker_summary <- bind_rows(all_resolution_marker_rows)

# Stage scores selected resolution.
stage_score_rows <- list()
ss <- 1
for (sg in stage_levels) {
  genes_sg <- feature_mapping |>
    filter(stage_group == sg, available) |>
    pull(feature_used)

  if (length(genes_sg) == 0) next

  mat_sg <- expr[genes_sg, expr_meta$cell_index, drop = FALSE]
  if (length(genes_sg) == 1) {
    score_vec <- as.numeric(mat_sg)
  } else {
    score_vec <- Matrix::colMeans(mat_sg)
  }

  for (lc in unique(expr_meta$selected_resolution_cluster)) {
    idx <- which(expr_meta$selected_resolution_cluster == lc)
    stage_score_rows[[ss]] <- data.frame(
      selected_resolution = selected_resolution,
      local_cluster = lc,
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
selected_stage_scores <- bind_rows(stage_score_rows)

# -------------------------------------------------------------------------
# Plots
# -------------------------------------------------------------------------

time_palette <- make_time_palette()
manifest <- list()

# Consistent palette for up to 12 local clusters.
local_palette <- c(
  "#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02",
  "#A6761D", "#666666", "#1F78B4", "#B2DF8A", "#FB9A99", "#FDBF6F"
)

context_palette <- c(
  "C4" = "#6A3D9A",
  "C0" = "#E76F51",
  "C3" = "#4F7FF0",
  "C2" = "#21A600",
  "C1" = "#B3A100",
  "C5" = "#CC79A7",
  "C19" = "grey45"
)

# Base local UMAP by time/context.
p_time <- ggplot(local_meta, aes(local_UMAP_1, local_UMAP_2, color = timepoint)) +
  geom_point(size = 0.18, alpha = 0.9) +
  scale_color_manual(values = time_palette, labels = timepoint_labels, drop = FALSE) +
  labs(title = "C10 local UMAP by time", x = "local UMAP_1", y = "local UMAP_2", color = "time") +
  base_theme()

p_context <- ggplot(local_meta, aes(local_UMAP_1, local_UMAP_2, color = nearest_context_display)) +
  geom_point(size = 0.18, alpha = 0.9) +
  scale_color_manual(values = context_palette, na.value = "grey75") +
  labs(title = "C10 local UMAP by atlas context", x = "local UMAP_1", y = "local UMAP_2", color = "nearest context") +
  base_theme()

manifest[[length(manifest) + 1]] <- save_plot(p_time + p_context, "C10_local_umap_time_context", 8.8, 4.0)

# Cluster count vs resolution.
p_count <- ggplot(resolution_summary,
                  aes(x = resolution_numeric, y = n_clusters)) +
  geom_line(linewidth = 0.5, color = "grey35") +
  geom_point(size = 2.3, color = "#009E73") +
  geom_vline(xintercept = current_fig2_resolution, linetype = "dashed", color = "grey45") +
  geom_vline(xintercept = selected_resolution, linetype = "dotted", color = "#D95F02") +
  scale_x_continuous(breaks = resolution_grid) +
  labs(
    title = "C10 cluster number across resolution grid",
    subtitle = paste0("Dashed = current Figure 2 resolution ", current_fig2_resolution,
                      "; dotted = selected diagnostic resolution ", selected_resolution),
    x = "FindClusters resolution",
    y = "number of C10 local clusters"
  ) +
  base_theme()
manifest[[length(manifest) + 1]] <- save_plot(p_count, "C10_resolution_cluster_count", 6.2, 3.6)

# UMAP grid for all resolutions.
umap_grid_plots <- list()
for (res in resolution_grid) {
  res_col <- paste0("res_", gsub("\\.", "_", as.character(res)))
  df <- local_meta |>
    mutate(this_cluster = .data[[res_col]])
  cluster_levels_res <- sort(unique(df$this_cluster))
  pal <- setNames(local_palette[seq_along(cluster_levels_res)], cluster_levels_res)

  umap_grid_plots[[as.character(res)]] <- ggplot(df, aes(local_UMAP_1, local_UMAP_2, color = this_cluster)) +
    geom_point(size = 0.14, alpha = 0.90) +
    scale_color_manual(values = pal, guide = "none") +
    labs(title = paste0("res ", res), x = NULL, y = NULL) +
    theme_classic(base_size = 7) +
    theme(
      plot.title = element_text(face = "bold", size = 8),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.line = element_line(linewidth = 0.25)
    )
}
p_grid <- wrap_plots(umap_grid_plots, ncol = 3) +
  plot_annotation(title = "C10 local UMAP across clustering resolutions",
                  theme = theme(plot.title = element_text(face = "bold", size = 12)))
manifest[[length(manifest) + 1]] <- save_plot(p_grid, "C10_resolution_umap_grid", 8.0, 8.5)

# Selected resolution summary.
selected_levels <- sort(unique(local_meta$selected_resolution_cluster))
selected_pal <- setNames(local_palette[seq_along(selected_levels)], selected_levels)

p_sel_umap <- ggplot(local_meta,
                     aes(local_UMAP_1, local_UMAP_2, color = selected_resolution_cluster)) +
  geom_point(size = 0.18, alpha = 0.9) +
  scale_color_manual(values = selected_pal, na.value = "grey50") +
  labs(
    title = paste0("Selected C10 partition at resolution ", selected_resolution),
    x = "local UMAP_1", y = "local UMAP_2", color = "local cluster"
  ) +
  base_theme(base_size = 8.5)

p_sel_time <- ggplot(selected_timepoint_summary,
                     aes(x = timepoint_display, y = pct_within_cluster, fill = timepoint)) +
  geom_col(width = 0.76) +
  facet_wrap(~selected_resolution_cluster, nrow = 1) +
  scale_fill_manual(values = time_palette, guide = "none") +
  labs(title = "Timepoint composition", x = "time point", y = "% within cluster") +
  base_theme(base_size = 8.5)

p_sel_context <- ggplot(selected_context_summary,
                        aes(x = selected_resolution_cluster, y = pct_cells, fill = nearest_context_display)) +
  geom_col(width = 0.76) +
  scale_fill_manual(values = context_palette, na.value = "grey75") +
  labs(title = "Atlas context", x = "local cluster", y = "% cells", fill = "nearest context") +
  base_theme(base_size = 8.5) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p_selected <- p_sel_umap / (p_sel_time + p_sel_context) + plot_layout(heights = c(1.0, 1.0))
manifest[[length(manifest) + 1]] <- save_plot(p_selected, "C10_selected_resolution_summary", 9.5, 7.2)

# 8-gene dotplot at selected resolution.
plot_marker <- selected_marker_summary |>
  filter(!is.na(mean_expression)) |>
  mutate(
    display_symbol = factor(display_symbol, levels = rev(unique(.env$gene_levels))),
    stage_group = factor(stage_group, levels = unique(.env$stage_levels)),
    group = factor(group, levels = selected_levels)
  )

p_marker <- ggplot(plot_marker,
                   aes(x = group, y = display_symbol,
                       size = pct_expressing,
                       color = scaled_mean_expression)) +
  geom_point(alpha = 0.9) +
  facet_grid(stage_group ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(range = c(0.3, 5.2), limits = c(0, NA)) +
  scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(
    title = paste0("8-gene marker framework at C10 resolution ", selected_resolution),
    x = "local cluster",
    y = NULL,
    size = "% expressing",
    color = "scaled mean\nexpression"
  ) +
  base_theme(base_size = 8.5) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text.y = element_text(angle = 0, face = "bold")
  )
manifest[[length(manifest) + 1]] <- save_plot(p_marker, "C10_selected_resolution_marker_dotplot_8gene", 5.6, 4.6)

# Old label plots if available.
if (old_label_info$old_label_found[1]) {
  old_levels <- sort(unique(na.omit(local_meta$old_C10_label)))
  old_pal <- setNames(local_palette[seq_along(old_levels)], old_levels)

  p_old <- ggplot(local_meta,
                  aes(local_UMAP_1, local_UMAP_2, color = old_C10_label)) +
    geom_point(size = 0.18, alpha = 0.9) +
    scale_color_manual(values = old_pal, na.value = "grey80") +
    labs(
      title = "Old C10 labels on current local UMAP",
      subtitle = paste0("source: ", old_label_info$source[1], " / ", old_label_info$column[1]),
      x = "local UMAP_1", y = "local UMAP_2", color = "old label"
    ) +
    base_theme()
  manifest[[length(manifest) + 1]] <- save_plot(p_old, "C10_old_label_umap", 5.2, 4.0)

  heat_df <- old_label_selected_overlap |>
    mutate(
      local_cluster = factor(local_cluster, levels = selected_levels),
      old_C10_label = factor(old_C10_label, levels = old_levels)
    )

  p_heat <- ggplot(heat_df,
                   aes(x = local_cluster, y = old_C10_label, fill = pct_of_old_label)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = n_cells), size = 3) +
    scale_fill_gradient(low = "white", high = "#009E73") +
    labs(
      title = paste0("Old C10 labels versus selected resolution ", selected_resolution),
      subtitle = "Numbers show cell counts; fill shows % of each old label",
      x = "current local cluster",
      y = "old C10 label",
      fill = "% old label"
    ) +
    base_theme()
  manifest[[length(manifest) + 1]] <- save_plot(p_heat, "C10_old_label_overlap_heatmap", 5.2, 3.8)
}

# -------------------------------------------------------------------------
# Decision summary
# -------------------------------------------------------------------------

three_cluster_resolutions <- resolution_summary |>
  filter(n_clusters == 3) |>
  pull(resolution_numeric)

selected_cluster_summary <- cluster_sizes_by_resolution |>
  filter(as.numeric(as.character(resolution)) == selected_resolution) |>
  arrange(desc(n_cells))

stage_score_wide <- selected_stage_scores |>
  select(local_cluster, stage_group, mean_stage_score) |>
  tidyr::pivot_wider(names_from = stage_group, values_from = mean_stage_score)

selected_interpretation <- selected_cluster_summary |>
  rename(local_cluster = local_cluster) |>
  left_join(selected_timepoint_summary |>
              group_by(selected_resolution_cluster) |>
              slice_max(order_by = pct_within_cluster, n = 1, with_ties = FALSE) |>
              ungroup() |>
              transmute(local_cluster = selected_resolution_cluster,
                        peak_timepoint = timepoint_display,
                        peak_timepoint_pct = pct_within_cluster),
            by = "local_cluster") |>
  left_join(selected_context_summary |>
              group_by(selected_resolution_cluster) |>
              slice_max(order_by = pct_cells, n = 1, with_ties = FALSE) |>
              ungroup() |>
              transmute(local_cluster = selected_resolution_cluster,
                        dominant_nearest_context = nearest_context_display,
                        dominant_nearest_context_pct = pct_cells),
            by = "local_cluster") |>
  left_join(stage_score_wide, by = "local_cluster")

decision_summary <- tibble::tibble(
  question = c(
    "Why did the current Figure 2 diagnostic show two C10 subclusters?",
    "Does a three-cluster C10 solution appear across the resolution grid?",
    "Which resolution was selected for detailed diagnostic plots?",
    "Were old C10 labels found?",
    "How should this be interpreted before changing Figure 2?"
  ),
  answer = c(
    paste0("At the current Figure 2 resolution ", current_fig2_resolution,
           ", C10 is partitioned into ",
           resolution_summary$n_clusters[which.min(abs(resolution_summary$resolution_numeric - current_fig2_resolution))],
           " major local communities."),
    ifelse(length(three_cluster_resolutions) > 0,
           paste0("Yes: ", paste(three_cluster_resolutions, collapse = ", ")),
           "No exact 3-cluster solution in the tested grid."),
    as.character(selected_resolution),
    ifelse(old_label_info$old_label_found[1],
           paste0("Yes: ", old_label_info$source[1], " / ", old_label_info$column[1]),
           "No old cell-level C10 labels were detected automatically."),
    "Do not state that C10 contains only two substates until the resolution grid and old-label reconciliation are reviewed. Use 'at the displayed resolution' language."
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
    "target_cluster",
    "current_figure2_resolution",
    "tested_resolutions",
    "selected_resolution",
    "old_label_source",
    "marker_panel",
    "interpretation_caution"
  ),
  value = c(
    "Diagnostic reconciliation of current two-subcluster C10 result against possible earlier three-subcluster labels.",
    rds_path,
    assay,
    cluster_col,
    time_col,
    display_cluster(target_cluster),
    as.character(current_fig2_resolution),
    paste(resolution_grid, collapse = ", "),
    as.character(selected_resolution),
    ifelse(old_label_info$old_label_found[1],
           paste0(old_label_info$source[1], " / ", old_label_info$column[1]),
           "not detected"),
    paste(marker_panel$display_symbol, collapse = ", "),
    "Resolution-dependent clustering should be interpreted together with timepoint composition, atlas context, marker programs and any available old-label reconciliation."
  )
)

source_sheets <- list(
  README = readme,
  Resolution_to_column = resolution_to_col,
  Local_cells_all_resolutions = local_meta,
  Resolution_summary = resolution_summary,
  Cluster_sizes_by_resolution = cluster_sizes_by_resolution,
  Selected_resolution_timepoints = selected_timepoint_summary,
  Selected_resolution_context = selected_context_summary,
  Selected_marker_summary = selected_marker_summary,
  Selected_stage_scores = selected_stage_scores,
  Selected_interpretation = selected_interpretation,
  Old_label_info = old_label_info,
  Old_label_overlap_by_resolution = old_label_overlap_by_resolution,
  Old_s2_capture_summary = old_s2_capture_summary,
  Old_label_selected_overlap = old_label_selected_overlap,
  All_resolution_marker_summary = all_resolution_marker_summary,
  Feature_mapping = feature_mapping,
  Decision_summary = decision_summary,
  Figure_manifest = manifest_df
)

write_source_workbook(
  sheets = source_sheets,
  xlsx_path = file.path(out_table_dir, "C10_resolution_reconciliation_source_data.xlsx"),
  csv_dir = out_csv_dir
)

message2("Done.")
message2("Selected resolution for detailed diagnostic: ", selected_resolution)
message2("Main diagnostic plots:")
message2("  ", file.path(out_fig_dir, "C10_local_umap_time_context.pdf"))
message2("  ", file.path(out_fig_dir, "C10_resolution_cluster_count.pdf"))
message2("  ", file.path(out_fig_dir, "C10_resolution_umap_grid.pdf"))
message2("  ", file.path(out_fig_dir, "C10_selected_resolution_summary.pdf"))
message2("  ", file.path(out_fig_dir, "C10_selected_resolution_marker_dotplot_8gene.pdf"))
if (old_label_info$old_label_found[1]) {
  message2("  ", file.path(out_fig_dir, "C10_old_label_umap.pdf"))
  message2("  ", file.path(out_fig_dir, "C10_old_label_overlap_heatmap.pdf"))
}
message2("Source data:")
message2("  ", file.path(out_table_dir, "C10_resolution_reconciliation_source_data.xlsx"))
message2("  ", out_csv_dir)
