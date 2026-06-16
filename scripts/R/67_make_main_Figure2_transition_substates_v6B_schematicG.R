#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 55_make_main_Figure2_transition_substates_v6B_schematicG_global_mapping_v2.R
#
# Purpose:
#   Generate a main Figure 2 candidate in the same visual language as Figure 1.
#
# Main Figure 2 logic:
#   Figure 1 highlighted C19 and C10 as off-dominant transition-relevant
#   clusters. Figure 2 maps focused-reclustering-derived local substates back
#   to the global atlas, then summarizes each set of substates by:
#     1) time window
#     2) atlas context
#     3) molecular state using the same 8-gene transition framework
#
# Key design choices:
#   - Main figure uses GLOBAL UMAP coordinates, matching Figure 1.
#   - Focused local UMAPs are not shown in the main figure; they are saved as
#     supporting panels.
#   - C19 is reclustered at resolution 0.2, yielding local substates C19_s*.
#   - C10 is reclustered at resolution 0.3, the first 3-subcluster solution
#     from the resolution reconciliation analysis, yielding C10_s*.
#   - No ATML1/PDF2/FAR2/LACS1/ABCG12 markers are used here.
#
# Outputs:
#   outputs/figures/manuscript_figures/Figure2_transition_substates_v6B_schematicG/
#     Figure2_transition_substates_v6B_schematicG_global_mapping.pdf/png
#     Fig2A_C19_substates_global_atlas.pdf/png
#     Fig2B_C19_time_context_summary.pdf/png
#     Fig2D_C10_substates_global_atlas.pdf/png
#     Fig2E_C10_time_context_summary.pdf/png
#     Fig2G_progression_schematic.pdf/png
#     Supporting_C19_local_reclustering_umap.pdf/png
#     Supporting_C10_local_reclustering_umap.pdf/png
#
#   outputs/tables/Figure2_transition_substates_v6B_schematicG_source_data.xlsx
#   or CSV fallback:
#   outputs/tables/Figure2_transition_substates_v6B_schematicG_source_data_csv/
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

contrast_cluster <- "cl19"
candidate_cluster <- "cl10"
dominant_backbone_clusters <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5")
clusters_to_recluster <- c(contrast_cluster, candidate_cluster)

timepoint_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
timepoint_labels <- c("D4", "D6", "D8", "D10", "D14", "D16")
names(timepoint_labels) <- timepoint_order

# Focused reclustering parameters
local_nfeatures <- 2000
local_npcs <- 20
local_dims <- 1:15
local_k.param <- 20

# Main figure selected resolutions
resolution_by_cluster <- c("cl19" = 0.20, "cl10" = 0.30)

# -------------------------------------------------------------------------
# Unified manuscript plotting specification shared with Figure 1.
# -------------------------------------------------------------------------
figure_font <- "Arial"

global_umap_panel_width <- 4.35
global_umap_panel_height <- 4.35
dotplot_panel_width <- 4.35
dotplot_panel_height <- 4.35
summary_panel_width <- 6.2
summary_panel_height <- 3.35

point_size_global_bg <- 0.050
point_alpha_global_bg <- 0.42
point_size_global_highlight <- 0.28
point_alpha_global_highlight <- 0.94
legend_point_size_global <- 2.8

panel_base_size <- 7.6
panel_title_size <- 8.6
axis_title_size <- 7.2
axis_text_size <- 6.3
legend_title_size <- 6.6
legend_text_size <- 6.1
strip_text_size <- 5.7

umap_x_breaks <- c(-5, 0, 5)
umap_y_breaks <- c(-4, 0, 4, 8)
legend_key_size <- unit(3.8, "pt")
legend_spacing_y <- unit(1.1, "pt")
legend_box_spacing <- unit(1.5, "pt")

out_fig_dir <- file.path("outputs", "figures", "manuscript_figures", "Figure2_transition_substates_v6B_schematicG")
out_table_dir <- file.path("outputs", "tables")
out_csv_dir <- file.path(out_table_dir, "Figure2_transition_substates_v6B_schematicG_source_data_csv")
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
# Marker framework: same 8-gene panel as Figure 1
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

base_theme <- function(base_size = panel_base_size) {
  theme_classic(base_size = base_size, base_family = figure_font) +
    theme(
      plot.title = element_text(face = "bold", size = panel_title_size),
      plot.subtitle = element_text(size = axis_text_size, color = "grey35"),
      axis.title = element_text(size = axis_title_size),
      axis.text = element_text(size = axis_text_size),
      legend.title = element_text(size = legend_title_size),
      legend.text = element_text(size = legend_text_size),
      legend.key.size = legend_key_size,
      legend.spacing.y = legend_spacing_y,
      legend.box.spacing = legend_box_spacing,
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text = element_text(face = "bold", size = strip_text_size),
      plot.margin = margin(4, 4, 4, 4)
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

global_xlim <- range(global_df$UMAP_1, na.rm = TRUE)
global_ylim <- range(global_df$UMAP_2, na.rm = TRUE)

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

focused_recluster <- function(target_cluster, resolution, prefix) {
  target_cells <- global_df$cell[global_df$cluster == target_cluster]
  message2(prefix, " cells: ", length(target_cells), "; resolution = ", resolution)

  obj_sub <- subset(obj, cells = target_cells)
  DefaultAssay(obj_sub) <- assay

  obj_sub <- FindVariableFeatures(obj_sub, nfeatures = local_nfeatures, verbose = FALSE)
  obj_sub <- ScaleData(obj_sub, features = VariableFeatures(obj_sub), verbose = FALSE)
  obj_sub <- RunPCA(obj_sub, features = VariableFeatures(obj_sub), npcs = local_npcs, verbose = FALSE)
  obj_sub <- FindNeighbors(obj_sub, dims = local_dims, k.param = local_k.param, verbose = FALSE)
  obj_sub <- FindClusters(
    obj_sub,
    resolution = resolution,
    algorithm = 1,
    verbose = FALSE
  )
  obj_sub <- RunUMAP(obj_sub, dims = local_dims, reduction = "pca", verbose = FALSE)

  # Find the cluster column created by FindClusters.
  res_pattern <- paste0("snn_res\\.", gsub("\\.", "\\\\.", as.character(resolution)), "$")
  cluster_cols <- grep(res_pattern, colnames(obj_sub@meta.data), value = TRUE)
  if (length(cluster_cols) == 0) {
    # Fallback: take the newest snn_res column.
    cluster_cols <- grep("snn_res", colnames(obj_sub@meta.data), value = TRUE)
    cluster_col_local <- cluster_cols[length(cluster_cols)]
  } else {
    cluster_col_local <- cluster_cols[1]
  }

  local_umap <- Embeddings(obj_sub, reduction = "umap")[, 1:2, drop = FALSE]
  colnames(local_umap) <- c("local_UMAP_1", "local_UMAP_2")

  local_meta <- data.frame(
    cell = rownames(obj_sub@meta.data),
    parent_cluster = target_cluster,
    parent_display = display_cluster(target_cluster),
    reclustering_resolution = resolution,
    local_cluster_raw = as.character(obj_sub@meta.data[[cluster_col_local]]),
    local_cluster = paste0(display_cluster(target_cluster), "_s", as.character(obj_sub@meta.data[[cluster_col_local]])),
    stringsAsFactors = FALSE
  ) |>
    bind_cols(as.data.frame(local_umap)[rownames(obj_sub@meta.data), , drop = FALSE]) |>
    left_join(
      global_df[, c("cell", "cluster", "cluster_display", "timepoint", "timepoint_display", "UMAP_1", "UMAP_2")],
      by = "cell"
    )

  list(obj = obj_sub, meta = local_meta, cluster_col = cluster_col_local)
}

message2("Focused reclustering C19 and C10...")
rec_c19 <- focused_recluster(contrast_cluster, resolution_by_cluster[[contrast_cluster]], "C19")
rec_c10 <- focused_recluster(candidate_cluster, resolution_by_cluster[[candidate_cluster]], "C10")

# v5 display-label convention:
# Local graph-clustering numeric labels are arbitrary. For manuscript readability,
# display labels are reordered to reflect temporal/contextual progression while
# retaining original graph labels in local_cluster_original.
#
# C19:
#   old C19_s1 -> display C19_s0  early D6 / C0-adjacent
#   old C19_s0 -> display C19_s1  intermediate D8 / C3-adjacent
#   old C19_s2 -> display C19_s2  later D10 / C2-adjacent
#
# C10:
#   old C10_s2 -> display C10_s0  earlier/more acquisition-biased, C1-adjacent
#   old C10_s1 -> display C10_s1  intermediate, C1-adjacent
#   old C10_s0 -> display C10_s2  very-late C5-adjacent
rec_c19$meta <- rec_c19$meta |>
  mutate(
    local_cluster_original = local_cluster,
    local_cluster = dplyr::case_when(
      local_cluster_original == "C19_s1" ~ "C19_s0",
      local_cluster_original == "C19_s0" ~ "C19_s1",
      TRUE ~ local_cluster_original
    )
  )

rec_c10$meta <- rec_c10$meta |>
  mutate(
    local_cluster_original = local_cluster,
    local_cluster = dplyr::case_when(
      local_cluster_original == "C10_s2" ~ "C10_s0",
      local_cluster_original == "C10_s1" ~ "C10_s1",
      local_cluster_original == "C10_s0" ~ "C10_s2",
      TRUE ~ local_cluster_original
    )
  )

local_meta_all <- bind_rows(rec_c19$meta, rec_c10$meta)

# -------------------------------------------------------------------------
# Atlas context
# -------------------------------------------------------------------------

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

rec_c19$meta <- local_meta_all |> filter(parent_cluster == contrast_cluster)
rec_c10$meta <- local_meta_all |> filter(parent_cluster == candidate_cluster)

nearest_context_summary <- nearest_context |>
  count(parent_cluster, local_cluster, nearest_context_cluster, nearest_context_display, name = "n_cells") |>
  group_by(parent_cluster, local_cluster) |>
  mutate(pct_cells = n_cells / sum(n_cells) * 100) |>
  ungroup() |>
  arrange(parent_cluster, local_cluster, desc(pct_cells))

# -------------------------------------------------------------------------
# Expression summaries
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
              distinct(local_cluster, parent_cluster, parent_display, reclustering_resolution),
            by = c("group" = "local_cluster")) |>
  group_by(display_symbol) |>
  mutate(
    scaled_mean_expression = as.numeric(scale(mean_expression)),
    scaled_mean_expression = ifelse(is.nan(scaled_mean_expression), 0, scaled_mean_expression)
  ) |>
  ungroup()

marker_summary_c19 <- marker_summary_all |> filter(parent_cluster == contrast_cluster)
marker_summary_c10 <- marker_summary_all |> filter(parent_cluster == candidate_cluster)

# Timepoint composition
local_timepoint_summary <- local_meta_all |>
  count(parent_cluster, parent_display, local_cluster, timepoint, timepoint_display, name = "n_cells") |>
  group_by(parent_cluster, local_cluster) |>
  mutate(pct_within_local_cluster = n_cells / sum(n_cells) * 100) |>
  ungroup()

# Local subcluster sizes
local_subcluster_sizes <- local_meta_all |>
  count(parent_cluster, parent_display, reclustering_resolution, local_cluster, name = "n_cells") |>
  group_by(parent_cluster) |>
  mutate(pct_within_parent = n_cells / sum(n_cells) * 100) |>
  ungroup()

# Stage-level scores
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

# Subcluster interpretation source table
peak_time_by_subcluster <- local_timepoint_summary |>
  group_by(parent_cluster, parent_display, local_cluster) |>
  slice_max(order_by = pct_within_local_cluster, n = 1, with_ties = FALSE) |>
  ungroup() |>
  transmute(parent_cluster, parent_display, local_cluster,
            peak_timepoint = timepoint_display,
            peak_timepoint_pct = pct_within_local_cluster)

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

# -------------------------------------------------------------------------
# Figure palettes
# -------------------------------------------------------------------------

time_palette <- make_time_palette()

c19_palette <- c(
  "C19_s0" = "#66C2A5",
  "C19_s1" = "#E78AC3",
  "C19_s2" = "#8DA0CB",
  "C19_s3" = "#A6D854",
  "C19_s4" = "#FFD92F"
)

c10_palette <- c(
  "C10_s0" = "#7570B3",
  "C10_s1" = "#D95F02",
  "C10_s2" = "#1B9E77",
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

# -------------------------------------------------------------------------
# Plotting helpers
# -------------------------------------------------------------------------

global_background <- global_df |>
  filter(!cluster %in% clusters_to_recluster)

plot_global_mapping <- function(meta_df, palette, title_text, legend_title) {
  ggplot() +
    geom_point(
      data = global_background,
      aes(UMAP_1, UMAP_2),
      color = "grey86",
      size = point_size_global_bg,
      alpha = point_alpha_global_bg
    ) +
    geom_point(
      data = meta_df,
      aes(UMAP_1, UMAP_2, color = local_cluster),
      size = point_size_global_highlight,
      alpha = point_alpha_global_highlight
    ) +
    scale_color_manual(
      values = palette,
      na.value = "grey50",
      guide = guide_legend(override.aes = list(size = legend_point_size_global, alpha = 1))
    ) +
    scale_x_continuous(breaks = umap_x_breaks) +
    scale_y_continuous(breaks = umap_y_breaks) +
    coord_equal(xlim = global_xlim, ylim = global_ylim, expand = FALSE) +
    labs(
      title = title_text,
      x = "UMAP_1",
      y = "UMAP_2",
      color = legend_title
    ) +
    base_theme() +
    theme(
      legend.position = "right",
      legend.justification = c(0, 0.5),
      legend.box.just = "left",
      legend.box.spacing = unit(0.35, "mm"),
      legend.spacing.y = unit(0.55, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      plot.margin = margin(4, 1, 4, 4)
    )
}

plot_time_composition <- function(parent_cluster, title_text) {
  df <- local_timepoint_summary |>
    filter(parent_cluster == .env$parent_cluster) |>
    mutate(
      timepoint = factor(timepoint, levels = timepoint_order),
      timepoint_display = factor(timepoint_display, levels = timepoint_labels)
    )

  ggplot(df, aes(x = local_cluster, y = pct_within_local_cluster, fill = timepoint)) +
    geom_col(width = 0.76) +
    scale_fill_manual(
      values = time_palette,
      labels = timepoint_labels,
      drop = FALSE,
      guide = guide_legend(override.aes = list(alpha = 1))
    ) +
    labs(
      title = title_text,
      x = "local subcluster",
      y = "% within subcluster",
      fill = "time"
    ) +
    base_theme(base_size = panel_base_size - 0.2) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

plot_context_composition <- function(parent_cluster, title_text, context_levels) {
  df <- nearest_context_summary |>
    filter(parent_cluster == .env$parent_cluster) |>
    mutate(nearest_context_display = factor(nearest_context_display, levels = context_levels))

  ggplot(df, aes(x = local_cluster, y = pct_cells, fill = nearest_context_display)) +
    geom_col(width = 0.76) +
    scale_fill_manual(values = context_palette, na.value = "grey75", drop = FALSE) +
    labs(
      title = title_text,
      x = "local subcluster",
      y = "% cells",
      fill = "nearest context"
    ) +
    base_theme(base_size = panel_base_size - 0.2) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

plot_marker_dot <- function(marker_df, title_text) {
  marker_df |>
    filter(!is.na(mean_expression)) |>
    mutate(
      display_symbol = factor(display_symbol, levels = rev(unique(.env$gene_levels))),
      stage_group = factor(stage_group, levels = unique(.env$stage_levels)),
      stage_group_display = dplyr::case_when(
        stage_group == "Root/regeneration competence" ~ "Root /\nregeneration\ncompetence",
        stage_group == "Shoot-founder / acquisition" ~ "Shoot-founder /\nacquisition",
        stage_group == "SAM initiation" ~ "SAM\ninitiation",
        TRUE ~ as.character(stage_group)
      ),
      stage_group_display = factor(stage_group_display,
                                   levels = c("Root /\nregeneration\ncompetence",
                                              "Shoot-founder /\nacquisition",
                                              "SAM\ninitiation")),
      group = factor(group, levels = sort(unique(group)))
    ) |>
    ggplot(aes(x = group, y = display_symbol,
               size = pct_expressing,
               color = scaled_mean_expression)) +
    geom_point(alpha = 0.9) +
    facet_grid(stage_group_display ~ ., scales = "free_y", space = "free_y") +
    scale_size_continuous(range = c(0.25, 5.0), limits = c(0, NA)) +
    scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
    labs(
      title = title_text,
      x = "local subcluster",
      y = NULL,
      size = "% expressing",
      color = "scaled mean\nexpression"
    ) +
    base_theme(base_size = panel_base_size - 0.2) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text.y.right = element_text(angle = 0, face = "bold",
                                        size = strip_text_size,
                                        lineheight = 0.86,
                                        hjust = 0.5, vjust = 0.5),
      legend.box = "vertical"
    )
}

# -------------------------------------------------------------------------
# Main panels
# -------------------------------------------------------------------------

manifest <- list()

# A. C19 global mapping
pA <- plot_global_mapping(
  rec_c19$meta,
  c19_palette,
  "A  C19 substates in the global atlas",
  "C19 subcluster"
)
manifest[[length(manifest) + 1]] <- save_plot(pA, "Fig2A_C19_substates_global_atlas", global_umap_panel_width, global_umap_panel_height)

# B. C19 time and atlas context
pB_time <- plot_time_composition(contrast_cluster, "C19 substate time windows")
pB_context <- plot_context_composition(
  contrast_cluster,
  "C19 substate atlas context",
  context_levels = display_cluster(c(dominant_backbone_clusters, candidate_cluster))
)
pB <- wrap_plots(
  A = pB_time,
  B = pB_context,
  design = "AB",
  widths = c(1.05, 1)
) +
  plot_annotation(title = "B  C19 substate time and atlas context",
                  theme = theme(plot.title = element_text(face = "bold", size = panel_base_size + 1)))
manifest[[length(manifest) + 1]] <- save_plot(pB, "Fig2B_C19_time_context_summary", summary_panel_width, summary_panel_height)

# C. C19 molecular states
pC <- plot_marker_dot(marker_summary_c19, "C  C19 substate molecular states")
manifest[[length(manifest) + 1]] <- save_plot(pC, "Fig2C_C19_marker_dotplot_8gene", dotplot_panel_width, dotplot_panel_height)

# D. C10 global mapping
pD <- plot_global_mapping(
  rec_c10$meta,
  c10_palette,
  "D  C10 substates in the global atlas",
  "C10 subcluster"
)
manifest[[length(manifest) + 1]] <- save_plot(pD, "Fig2D_C10_substates_global_atlas", global_umap_panel_width, global_umap_panel_height)

# E. C10 time and atlas context
pE_time <- plot_time_composition(candidate_cluster, "C10 substate time windows")
pE_context <- plot_context_composition(
  candidate_cluster,
  "C10 substate atlas context",
  context_levels = display_cluster(c(dominant_backbone_clusters, contrast_cluster))
)
pE <- wrap_plots(
  A = pE_time,
  B = pE_context,
  design = "AB",
  widths = c(1.05, 1)
) +
  plot_annotation(title = "E  C10 substate time and atlas context",
                  theme = theme(plot.title = element_text(face = "bold", size = panel_base_size + 1)))
manifest[[length(manifest) + 1]] <- save_plot(pE, "Fig2E_C10_time_context_summary", summary_panel_width, summary_panel_height)

# F. C10 molecular states
pF <- plot_marker_dot(marker_summary_c10, "F  C10 substate molecular states")
manifest[[length(manifest) + 1]] <- save_plot(pF, "Fig2F_C10_marker_dotplot_8gene", dotplot_panel_width, dotplot_panel_height)

# G. Compact progression schematic
# -------------------------------------------------------------------------
# A schematic is easier to read in the main figure than a stacked temporal
# dominance barplot. It summarizes the display-label ordering, earliest
# prominent context, and the key interpretive caution.

substate_time_dominance <- local_meta_all |>
  count(parent_cluster, parent_display, timepoint, timepoint_display, local_cluster, name = "n_cells") |>
  group_by(parent_cluster, timepoint, timepoint_display) |>
  mutate(
    pct_within_parent_timepoint = n_cells / sum(n_cells) * 100,
    total_parent_timepoint_cells = sum(n_cells)
  ) |>
  ungroup() |>
  mutate(
    parent_label = dplyr::case_when(
      parent_cluster == contrast_cluster ~ "C19 competence-side substates",
      parent_cluster == candidate_cluster ~ "C10 late shoot/SAM-associated substates",
      TRUE ~ parent_display
    ),
    timepoint = factor(timepoint, levels = timepoint_order),
    timepoint_display = factor(timepoint_display, levels = timepoint_labels)
  )

schematic_nodes <- subcluster_interpretation |>
  mutate(
    row_label = dplyr::case_when(
      parent_cluster == contrast_cluster ~ "C19 competence-side substates",
      parent_cluster == candidate_cluster ~ "C10 late shoot/SAM-associated substates",
      TRUE ~ parent_display
    ),
    display_note = dplyr::case_when(
      local_cluster == "C19_s0" ~ "early competence\nD6 / near C0",
      local_cluster == "C19_s1" ~ "intermediate\nD8 / near C3",
      local_cluster == "C19_s2" ~ "later transition\nD10 / near C2",
      local_cluster == "C10_s0" ~ "earliest C10-biased\nnear C1",
      local_cluster == "C10_s1" ~ "intermediate C10\nnear C1",
      local_cluster == "C10_s2" ~ "very-late C10\nnear C5",
      TRUE ~ paste0("peak ", peak_timepoint, "\nnear ", dominant_nearest_context)
    ),
    x = dplyr::case_when(
      local_cluster %in% c("C19_s0", "C10_s0") ~ 1,
      local_cluster %in% c("C19_s1", "C10_s1") ~ 2,
      local_cluster %in% c("C19_s2", "C10_s2") ~ 3,
      TRUE ~ NA_real_
    ),
    y = dplyr::case_when(
      parent_cluster == contrast_cluster ~ 2,
      parent_cluster == candidate_cluster ~ 1,
      TRUE ~ 0
    )
  )

schematic_palette <- c(c19_palette, c10_palette)

pG <- ggplot() +
  annotate("segment", x = 0.75, xend = 3.25, y = 2, yend = 2,
           color = "grey60", linewidth = 0.35,
           arrow = arrow(length = unit(0.12, "cm"))) +
  annotate("segment", x = 0.75, xend = 3.25, y = 1, yend = 1,
           color = "grey60", linewidth = 0.35,
           arrow = arrow(length = unit(0.12, "cm"))) +
  annotate("segment", x = 3.05, xend = 1.15, y = 1.78, yend = 1.22,
           color = "grey55", linewidth = 0.30, linetype = "dashed",
           arrow = arrow(length = unit(0.12, "cm"))) +
  geom_point(data = schematic_nodes,
             aes(x = x, y = y, fill = local_cluster),
             shape = 21, size = 6.6, color = "grey30", stroke = 0.35) +
  scale_fill_manual(values = schematic_palette, guide = "none") +
  geom_text(data = schematic_nodes,
            aes(x = x, y = y - 0.18, label = paste0(local_cluster, "\n", display_note)),
            size = 2.55, lineheight = 0.88, vjust = 1, family = figure_font) +
  annotate("text", x = 0.55, y = 2.32, label = "C19 competence-side substates",
           hjust = 0, fontface = "bold", size = 3.0, family = figure_font) +
  annotate("text", x = 0.55, y = 1.32, label = "C10 late shoot/SAM-associated substates",
           hjust = 0, fontface = "bold", size = 3.0, family = figure_font) +
  annotate("text", x = 3.42, y = 1.50,
           label = "transition framework,\nnot direct lineage",
           hjust = 0, size = 2.6, color = "grey35", family = figure_font) +
  coord_cartesian(xlim = c(0.45, 4.2), ylim = c(0.35, 2.50), clip = "off") +
  labs(title = "G  Working model of focused transition substates",
       x = NULL, y = NULL) +
  theme_void(base_size = panel_base_size, base_family = figure_font) +
  theme(plot.title = element_text(face = "bold", size = panel_title_size, hjust = 0))

manifest[[length(manifest) + 1]] <- save_plot(pG, "Fig2G_progression_schematic", 7.0, 3.2)

# Composite main figure: A-C are C19 block, D-F are C10 block, G is conceptual.
fig2_main <- wrap_plots(
  A = pA,
  B = pB,
  C = pC,
  D = pD,
  E = pE,
  F = pF,
  G = pG,
  design = "
ABC
DEF
GGG
",
  widths = c(1.0, 1.42, 1.02),
  heights = c(1.0, 1.0, 0.62)
) +
  plot_annotation(
    title = "Figure 2. Focused reclustering resolves substates within off-dominant transition-relevant clusters",
    theme = theme(plot.title = element_text(face = "bold", size = 11, family = figure_font))
  )

manifest[[length(manifest) + 1]] <- save_plot(fig2_main,
                                              "Figure2_transition_substates_v6B_schematicG_global_mapping",
                                              15.0, 12.0)

# -------------------------------------------------------------------------
# Supporting local reclustering UMAPs
# -------------------------------------------------------------------------
# -------------------------------------------------------------------------
# Supporting local reclustering UMAPs
# -------------------------------------------------------------------------

plot_local_triptych <- function(meta_df, title_prefix, palette) {
  p1 <- ggplot(meta_df, aes(local_UMAP_1, local_UMAP_2, color = local_cluster)) +
    geom_point(size = 0.20, alpha = 0.92) +
    scale_color_manual(values = palette, na.value = "grey50") +
    labs(title = paste0(title_prefix, " focused reclustering"),
         subtitle = "local subclusters",
         x = "local UMAP_1", y = "local UMAP_2", color = "local cluster") +
    base_theme()

  p2 <- ggplot(meta_df, aes(local_UMAP_1, local_UMAP_2, color = timepoint)) +
    geom_point(size = 0.20, alpha = 0.92) +
    scale_color_manual(values = time_palette, labels = timepoint_labels, drop = FALSE) +
    labs(title = paste0(title_prefix, " local UMAP by time"),
         x = "local UMAP_1", y = "local UMAP_2", color = "time") +
    base_theme()

  p3 <- ggplot(meta_df, aes(local_UMAP_1, local_UMAP_2, color = nearest_context_display)) +
    geom_point(size = 0.20, alpha = 0.92) +
    scale_color_manual(values = context_palette, na.value = "grey75") +
    labs(title = paste0(title_prefix, " local UMAP by atlas context"),
         subtitle = "nearest global centroid context",
         x = "local UMAP_1", y = "local UMAP_2", color = "nearest context") +
    base_theme()

  wrap_plots(
    A = p1,
    B = p2,
    C = p3,
    design = "ABC",
    widths = c(1, 1, 1)
  )
}

support_c19 <- plot_local_triptych(rec_c19$meta, "C19", c19_palette)
support_c10 <- plot_local_triptych(rec_c10$meta, "C10", c10_palette)
manifest[[length(manifest) + 1]] <- save_plot(support_c19, "Supporting_C19_local_reclustering_umap", 13.0, 4.2)
manifest[[length(manifest) + 1]] <- save_plot(support_c10, "Supporting_C10_local_reclustering_umap", 13.0, 4.2)

# -------------------------------------------------------------------------
# Source data workbook
# -------------------------------------------------------------------------

manifest_df <- bind_rows(manifest)

readme <- tibble::tibble(
  item = c(
    "figure",
    "purpose",
    "input_object",
    "assay",
    "global_cluster_column",
    "timepoint_column",
    "C19_resolution",
    "C10_resolution",
    "dominant_backbone_clusters",
    "marker_panel",
    "excluded_markers",
    "interpretation_caution",
    "v2_fix",
    "v3_polish"
  ),
  value = c(
    "Figure 2 transition substates",
    "Main Figure 2 candidate using global mapping of focused-reclustering-derived C19 and C10 substates.",
    rds_path,
    assay,
    cluster_col,
    time_col,
    as.character(resolution_by_cluster[[contrast_cluster]]),
    as.character(resolution_by_cluster[[candidate_cluster]]),
    paste(display_cluster(dominant_backbone_clusters), collapse = ", "),
    paste(marker_panel$display_symbol, collapse = ", "),
    "ATML1, PDF2, FAR2, LACS1 and ABCG12 are intentionally excluded from this figure version.",
    "Focused reclustering is used to refine off-dominant clusters and should not be interpreted as redefinition of the global atlas or as direct lineage.",
    "Patchwork layouts for B/D/main/supporting panels use explicit design strings to avoid wrap_dims layout scoping errors.",
    "v3 uses A-G panel mapping, larger global highlight points and legend keys, Figure-1-like UMAP axis breaks, and stacked time-composition bars."
  )
)

concept_definition <- tibble::tibble(
  term = c(
    "C19 substates",
    "C10 substates",
    "atlas context",
    "8-gene molecular state",
    "global mapping",
    "working model"
  ),
  definition = c(
    "Local substates obtained by C19-focused graph-based reclustering at resolution 0.2.",
    "Local substates obtained by C10-focused graph-based reclustering at resolution 0.3, the first three-subcluster solution in the resolution-grid diagnostic.",
    "Nearest global centroid among dominant backbone clusters and the opposite off-dominant cluster.",
    "Percentage expressing and scaled mean expression for WOX5, PLT1, SCR, CUC2, ESR2, WUS, STM and CLV3.",
    "Local substates displayed on the original global atlas UMAP coordinates used in Figure 1.",
    "A conceptual transition framework summarizing time/context/molecular ordering; not a direct lineage claim."
  ),
  caution = c(
    "C19_s* labels are local subclusters, not a direct lineage order.",
    "C10_s* labels depend on selected focused-reclustering resolution.",
    "UMAP/centroid context is descriptive and should not be overinterpreted as trajectory.",
    "Sparse marker expression should be interpreted cautiously.",
    "Global UMAP is used for visualization and atlas-context continuity.",
    "Dashed transition arrows are conceptual, not lineage proof."
  )
)

c19_label_map <- tibble::tibble(
  parent_cluster = "cl19",
  old_local_cluster = c("C19_s1", "C19_s0", "C19_s2"),
  new_display_cluster = c("C19_s0", "C19_s1", "C19_s2"),
  rationale = c(
    "early D6/C0-adjacent state; relabelled to S0 for temporal/context ordering",
    "intermediate D8/C3-adjacent state; relabelled to S1 for temporal/context ordering",
    "later D10/C2-adjacent state; label retained"
  )
)

c10_label_map <- tibble::tibble(
  parent_cluster = "cl10",
  old_local_cluster = c("C10_s2", "C10_s1", "C10_s0"),
  new_display_cluster = c("C10_s0", "C10_s1", "C10_s2"),
  rationale = c(
    "earlier/more acquisition-biased C1-adjacent state; relabelled to S0",
    "intermediate C1-adjacent state; label retained",
    "very-late C5-adjacent state; relabelled to S2"
  )
)

source_sheets <- list(
  README = readme,
  Concept_definition = concept_definition,
  C19_label_map = c19_label_map,
  C10_label_map = c10_label_map,
  Temporal_dominance = substate_time_dominance,
  Local_subcluster_cells = local_meta_all,
  Local_subcluster_sizes = local_subcluster_sizes,
  Local_timepoint_summary = local_timepoint_summary,
  Nearest_context_summary = nearest_context_summary,
  Marker_summary_all = marker_summary_all,
  Marker_summary_C19 = marker_summary_c19,
  Marker_summary_C10 = marker_summary_c10,
  Stage_scores = stage_scores,
  Subcluster_interpretation = subcluster_interpretation,
  Feature_mapping = feature_mapping,
  Figure_manifest = manifest_df
)

write_source_workbook(
  sheets = source_sheets,
  xlsx_path = file.path(out_table_dir, "Figure2_transition_substates_v6B_schematicG_source_data.xlsx"),
  csv_dir = out_csv_dir
)

message2("Done.")
message2("Main figure:")
message2("  ", file.path(out_fig_dir, "Figure2_transition_substates_v6B_schematicG_global_mapping.pdf"))
message2("Individual panels:")
message2("  ", file.path(out_fig_dir, "Fig2A_C19_substates_global_atlas.pdf"))
message2("  ", file.path(out_fig_dir, "Fig2B_C19_time_context_summary.pdf"))
message2("  ", file.path(out_fig_dir, "Fig2D_C10_substates_global_atlas.pdf"))
message2("  ", file.path(out_fig_dir, "Fig2E_C10_time_context_summary.pdf"))
message2("  ", file.path(out_fig_dir, "Fig2G_progression_schematic.pdf"))
message2("Supporting panels:")
message2("  ", file.path(out_fig_dir, "Supporting_C19_local_reclustering_umap.pdf"))
message2("  ", file.path(out_fig_dir, "Supporting_C10_local_reclustering_umap.pdf"))
message2("Source data:")
message2("  ", file.path(out_table_dir, "Figure2_transition_substates_v6B_schematicG_source_data.xlsx"))
message2("  ", out_csv_dir)
