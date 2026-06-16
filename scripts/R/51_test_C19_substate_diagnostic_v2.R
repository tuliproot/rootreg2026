#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 51_test_C19_substate_diagnostic_v2.R
#
# Purpose:
#   Diagnose whether C19 contains two biologically meaningful substates,
#   as suggested by its split appearance on the global UMAP:
#     - an earlier C19 region between C4/C0-D4/D6 and C2/C3-D8/D10
#     - a later C19 region between C2/C3-D8/D10 and C1/C5-D14/D16
#
# Main questions:
#   1. Does C19 split into two reproducible spatial/local substates?
#   2. Do the putative C19 substates show different timepoint composition?
#   3. Do they differ in root/regeneration-competence, shoot-acquisition,
#      and SAM-initiation marker programs?
#   4. Which dominant population-level clusters are each C19 substate closest
#      to in the global UMAP space?
#   5. Is either C19 substate closer to C10-like shoot/SAM programs?
#
# Outputs:
#   outputs/figures/manuscript_figures/C19_substate_diagnostic/
#     - C19_global_umap_highlight_timepoint_v2.pdf/png
#     - C19_global_umap_k2_segments_v2.pdf/png
#     - C19_local_reclustering_umap_v2.pdf/png
#     - C19_k2_timepoint_composition_v2.pdf/png
#     - C19_k2_marker_dotplot_8gene_v2.pdf/png
#     - C19_k2_nearest_dominant_context_v2.pdf/png
#     - C19_C10_transition_marker_dotplot_v2.pdf/png
#
#   outputs/tables/C19_substate_diagnostic_source_data_v2.xlsx
#   and CSV fallback sheets under:
#   outputs/tables/C19_substate_diagnostic_source_data_v2_csv/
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

target_cluster <- "cl19"
candidate_cluster <- "cl10"
dominant_backbone_clusters <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5")
context_clusters <- c(dominant_backbone_clusters, candidate_cluster)

timepoint_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
timepoint_labels <- c("D4", "D6", "D8", "D10", "D14", "D16")
names(timepoint_labels) <- timepoint_order

# Local reclustering parameters for C19.
local_nfeatures <- 2000
local_npcs <- 20
local_dims <- 1:15
local_k.param <- 20
local_resolutions <- c(0.1, 0.2, 0.4)
primary_resolution <- 0.2

# UMAP k-means split uses global UMAP coordinates only; this tests the visual
# observation directly without using marker genes.
global_umap_k <- 2

out_fig_dir <- file.path("outputs", "figures", "manuscript_figures", "C19_substate_diagnostic")
out_table_dir <- file.path("outputs", "tables")
out_csv_dir <- file.path(out_table_dir, "C19_substate_diagnostic_source_data_v2_csv")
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
# Marker framework
# -------------------------------------------------------------------------

marker_panel <- tibble::tribble(
  ~stage_group, ~stage_order, ~gene_order, ~display_symbol, ~tair,       ~aliases,                                  ~interpretation,
  "Root/regeneration competence", 1, 1, "WOX5", "AT3G11260", "WOX5;AT3G11260",                            "root/regeneration competence context",
  "Root/regeneration competence", 1, 2, "PLT1", "AT3G20840", "PLT1;PLETHORA1;AIL3;AT3G20840",             "root/regeneration competence context",
  "Root/regeneration competence", 1, 3, "SCR",  "AT3G54220", "SCR;SCARECROW;AT3G54220",                   "SCR-high root-competence marker",
  "Shoot-founder / acquisition",  2, 4, "CUC2", "AT5G53950", "CUC2;CUP-SHAPED COTYLEDON2;AT5G53950",     "shoot-boundary / acquisition marker",
  "Shoot-founder / acquisition",  2, 5, "ESR2", "AT1G24590", "ESR2;DRNL;DORNROSCHEN-LIKE;AT1G24590",      "shoot acquisition / regeneration marker",
  "SAM initiation",               3, 6, "WUS",  "AT2G17950", "WUS;WUSCHEL;AT2G17950",                     "SAM-initiation clue",
  "SAM initiation",               3, 7, "STM",  "AT1G62360", "STM;SHOOTMERISTEMLESS;AT1G62360",           "SAM initiation / maintenance marker",
  "SAM initiation",               3, 8, "CLV3", "AT2G27250", "CLV3;CLAVATA3;AT2G27250",                   "nascent/established SAM central-zone marker"
)

gene_levels <- unique(as.character(marker_panel$display_symbol))
stage_levels <- unique(as.character(marker_panel$stage_group))

# Additional marker candidates useful for interpreting C19 heterogeneity.
# These will be mapped if present, but missing genes will simply be recorded.
extended_marker_panel <- tibble::tribble(
  ~stage_group, ~stage_order, ~gene_order, ~display_symbol, ~tair,       ~aliases,                                    ~interpretation,
  "Figure1_8gene", 1, 1, "WOX5", "AT3G11260", "WOX5;AT3G11260", "Figure 1 root/regeneration competence marker",
  "Figure1_8gene", 1, 2, "PLT1", "AT3G20840", "PLT1;PLETHORA1;AIL3;AT3G20840", "Figure 1 root/regeneration competence marker",
  "Figure1_8gene", 1, 3, "SCR",  "AT3G54220", "SCR;SCARECROW;AT3G54220", "Figure 1 root/regeneration competence marker",
  "Figure1_8gene", 1, 4, "CUC2", "AT5G53950", "CUC2;CUP-SHAPED COTYLEDON2;AT5G53950", "Figure 1 shoot-acquisition marker",
  "Figure1_8gene", 1, 5, "ESR2", "AT1G24590", "ESR2;DRNL;DORNROSCHEN-LIKE;AT1G24590", "Figure 1 shoot-acquisition marker",
  "Figure1_8gene", 1, 6, "WUS",  "AT2G17950", "WUS;WUSCHEL;AT2G17950", "Figure 1 SAM-initiation marker",
  "Figure1_8gene", 1, 7, "STM",  "AT1G62360", "STM;SHOOTMERISTEMLESS;AT1G62360", "Figure 1 SAM-initiation marker",
  "Figure1_8gene", 1, 8, "CLV3", "AT2G27250", "CLV3;CLAVATA3;AT2G27250", "Figure 1 SAM-initiation marker",
  "C10_followup", 2, 9, "ATML1", "AT4G21750", "ATML1;ARABIDOPSIS THALIANA MERISTEM LAYER 1;AT4G21750", "epidermal/surface-associated C10 follow-up marker",
  "C10_followup", 2, 10, "PDF2", "AT4G04890", "PDF2;PROTODERMAL FACTOR2;AT4G04890", "epidermal/surface-associated C10 follow-up marker",
  "C10_followup", 2, 11, "FAR2", "AT3G44550", "FAR2;FATTY ACYL-COA REDUCTASE2;AT3G44550", "VLCFA/lipid-associated C10 follow-up marker",
  "C10_followup", 2, 12, "LACS1", "AT2G47240", "LACS1;LONG-CHAIN ACYL-COA SYNTHETASE1;AT2G47240", "VLCFA/lipid-associated C10 follow-up marker",
  "C10_followup", 2, 13, "ABCG12", "AT1G15520", "ABCG12;CER5;AT1G15520", "cuticle/lipid transporter C10 follow-up marker"
)

extended_gene_levels <- unique(as.character(extended_marker_panel$display_symbol))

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

# -------------------------------------------------------------------------
# Load object and prepare metadata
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

plot_df <- meta |>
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

cluster_levels <- natural_cluster_order(plot_df$cluster)
if (!target_cluster %in% cluster_levels) {
  stop("Target cluster ", target_cluster, " not found. Available clusters: ",
       paste(cluster_levels, collapse = ", "), call. = FALSE)
}

target_cells <- plot_df$cell[plot_df$cluster == target_cluster]
message2("C19 cells: ", length(target_cells))

# -------------------------------------------------------------------------
# Feature mapping
# -------------------------------------------------------------------------

map_panel <- function(panel_df) {
  panel_df |>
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
}

feature_mapping <- map_panel(marker_panel)
extended_feature_mapping <- map_panel(extended_marker_panel)

if (any(!feature_mapping$available)) {
  warning("Some 8-gene panel genes were not found: ",
          paste(feature_mapping$display_symbol[!feature_mapping$available], collapse = ", "))
}

# -------------------------------------------------------------------------
# C19 global UMAP k=2 segmentation
# -------------------------------------------------------------------------

c19_df <- plot_df |>
  filter(cluster == target_cluster)

km <- kmeans(c19_df[, c("UMAP_1", "UMAP_2")], centers = global_umap_k, nstart = 100)
c19_df$c19_global_k2_raw <- paste0("C19_k", km$cluster)

# Order k2 segments by their median global UMAP_1 position.
k2_order <- c19_df |>
  group_by(c19_global_k2_raw) |>
  summarise(median_UMAP_1 = median(UMAP_1), median_UMAP_2 = median(UMAP_2), .groups = "drop") |>
  arrange(median_UMAP_1) |>
  mutate(c19_global_k2 = paste0("C19_g", row_number()))

c19_df <- c19_df |>
  left_join(k2_order[, c("c19_global_k2_raw", "c19_global_k2")], by = "c19_global_k2_raw") |>
  mutate(
    c19_global_k2 = factor(c19_global_k2, levels = k2_order$c19_global_k2),
    c19_global_k2_label = as.character(c19_global_k2)
  )

# Add k2 labels back to full plot_df.
plot_df <- plot_df |>
  left_join(c19_df[, c("cell", "c19_global_k2_label")], by = "cell")

# -------------------------------------------------------------------------
# Nearest dominant-cluster context in global UMAP space
# -------------------------------------------------------------------------

centroids <- plot_df |>
  filter(cluster %in% context_clusters) |>
  group_by(cluster, cluster_display) |>
  summarise(
    centroid_UMAP_1 = median(UMAP_1, na.rm = TRUE),
    centroid_UMAP_2 = median(UMAP_2, na.rm = TRUE),
    n_cells = n(),
    .groups = "drop"
  )

nearest_context_rows <- list()
for (i in seq_len(nrow(c19_df))) {
  d <- centroids |>
    mutate(distance = sqrt((c19_df$UMAP_1[i] - centroid_UMAP_1)^2 +
                             (c19_df$UMAP_2[i] - centroid_UMAP_2)^2)) |>
    arrange(distance) |>
    slice(1)
  nearest_context_rows[[i]] <- data.frame(
    cell = c19_df$cell[i],
    c19_global_k2 = as.character(c19_df$c19_global_k2[i]),
    nearest_context_cluster = d$cluster,
    nearest_context_display = d$cluster_display,
    nearest_context_distance = d$distance,
    stringsAsFactors = FALSE
  )
}
nearest_context <- bind_rows(nearest_context_rows)

c19_df <- c19_df |>
  left_join(nearest_context, by = c("cell", "c19_global_k2"))

nearest_context_summary <- nearest_context |>
  count(c19_global_k2, nearest_context_cluster, nearest_context_display, name = "n_cells") |>
  group_by(c19_global_k2) |>
  mutate(pct_cells = n_cells / sum(n_cells) * 100) |>
  ungroup() |>
  arrange(c19_global_k2, desc(pct_cells))

# -------------------------------------------------------------------------
# Local C19 reclustering
# -------------------------------------------------------------------------

message2("Subsetting and reclustering C19...")
obj_c19 <- subset(obj, cells = target_cells)

# Use a conservative local workflow. This is diagnostic only and does not
# redefine the global atlas.
DefaultAssay(obj_c19) <- assay
obj_c19 <- FindVariableFeatures(obj_c19, nfeatures = local_nfeatures, verbose = FALSE)
obj_c19 <- ScaleData(obj_c19, features = VariableFeatures(obj_c19), verbose = FALSE)
obj_c19 <- RunPCA(obj_c19, features = VariableFeatures(obj_c19), npcs = local_npcs, verbose = FALSE)
obj_c19 <- FindNeighbors(obj_c19, dims = local_dims, k.param = local_k.param, verbose = FALSE)

for (res in local_resolutions) {
  obj_c19 <- FindClusters(
    obj_c19,
    resolution = res,
    algorithm = 1,
    verbose = FALSE
  )
}

primary_res_col <- paste0(assay, "_snn_res.", primary_resolution)
if (!primary_res_col %in% colnames(obj_c19@meta.data)) {
  possible_res <- grep("snn_res", colnames(obj_c19@meta.data), value = TRUE)
  primary_res_col <- possible_res[length(possible_res)]
}

obj_c19 <- RunUMAP(obj_c19, dims = local_dims, reduction = "pca", verbose = FALSE)

local_umap <- Embeddings(obj_c19, reduction = "umap")[, 1:2, drop = FALSE]
colnames(local_umap) <- c("local_UMAP_1", "local_UMAP_2")

# Build a clean local metadata table. The original Seurat metadata can already
# contain columns named timepoint/UMAP_1/UMAP_2; if we join C19 annotations onto
# those without removing duplicates, dplyr will create timepoint.x/timepoint.y
# and later count(timepoint) will fail. Keep only local-clustering fields here,
# then join the standardized timepoint/UMAP annotations from c19_df.
local_meta <- data.frame(
  cell = rownames(obj_c19@meta.data),
  c19_local_cluster_raw = as.character(obj_c19@meta.data[[primary_res_col]]),
  c19_local_cluster = paste0("C19_s", as.character(obj_c19@meta.data[[primary_res_col]])),
  stringsAsFactors = FALSE
) |>
  bind_cols(as.data.frame(local_umap)[rownames(obj_c19@meta.data), , drop = FALSE]) |>
  left_join(
    c19_df[, c("cell", "c19_global_k2_label", "timepoint", "timepoint_display", "UMAP_1", "UMAP_2")],
    by = "cell"
  )

# Defensive check: these columns are required by downstream summaries.
required_local_cols <- c("cell", "c19_local_cluster", "c19_global_k2_label",
                         "timepoint", "timepoint_display", "UMAP_1", "UMAP_2")
missing_local_cols <- setdiff(required_local_cols, colnames(local_meta))
if (length(missing_local_cols) > 0) {
  stop("local_meta is missing required columns: ",
       paste(missing_local_cols, collapse = ", "),
       call. = FALSE)
}

plot_df <- plot_df |>
  left_join(local_meta[, c("cell", "c19_local_cluster")], by = "cell")

# -------------------------------------------------------------------------
# Expression summaries
# -------------------------------------------------------------------------

cell_index <- setNames(seq_len(ncol(expr)), colnames(expr))
plot_meta_for_expr <- plot_df |>
  filter(cell %in% colnames(expr)) |>
  mutate(
    cell_index = cell_index[cell],
    cluster = as.character(cluster),
    cluster_display = display_cluster(cluster)
  )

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

# C19 k2 groups.
c19_expr_meta_k2 <- plot_meta_for_expr |>
  filter(cluster == target_cluster, !is.na(c19_global_k2_label)) |>
  mutate(group = c19_global_k2_label)

c19_k2_marker_summary <- compute_gene_group_summary(c19_expr_meta_k2, "group", feature_mapping) |>
  group_by(display_symbol) |>
  mutate(
    scaled_mean_expression = as.numeric(scale(mean_expression)),
    scaled_mean_expression = ifelse(is.nan(scaled_mean_expression), 0, scaled_mean_expression)
  ) |>
  ungroup()

# C19 local clusters.
c19_expr_meta_local <- plot_meta_for_expr |>
  filter(cluster == target_cluster, !is.na(c19_local_cluster)) |>
  mutate(group = c19_local_cluster)

c19_local_marker_summary <- compute_gene_group_summary(c19_expr_meta_local, "group", feature_mapping) |>
  group_by(display_symbol) |>
  mutate(
    scaled_mean_expression = as.numeric(scale(mean_expression)),
    scaled_mean_expression = ifelse(is.nan(scaled_mean_expression), 0, scaled_mean_expression)
  ) |>
  ungroup()

# Direct C19 k2 + C10 comparison using extended markers.
transition_compare_meta <- plot_meta_for_expr |>
  mutate(group = dplyr::case_when(
    cluster == target_cluster & !is.na(c19_global_k2_label) ~ c19_global_k2_label,
    cluster == candidate_cluster ~ "C10",
    TRUE ~ NA_character_
  )) |>
  filter(!is.na(group))

transition_marker_summary <- compute_gene_group_summary(
  transition_compare_meta,
  "group",
  extended_feature_mapping
) |>
  group_by(display_symbol) |>
  mutate(
    scaled_mean_expression = as.numeric(scale(mean_expression)),
    scaled_mean_expression = ifelse(is.nan(scaled_mean_expression), 0, scaled_mean_expression)
  ) |>
  ungroup()

# Stage-level scores for C19 k2 groups.
stage_score_rows <- list()
ss <- 1
for (sg in stage_levels) {
  genes_sg <- feature_mapping |>
    filter(stage_group == sg, available) |>
    pull(feature_used)

  if (length(genes_sg) == 0) next

  mat_sg <- expr[genes_sg, c19_expr_meta_k2$cell_index, drop = FALSE]
  if (length(genes_sg) == 1) {
    score_vec <- as.numeric(mat_sg)
  } else {
    score_vec <- Matrix::colMeans(mat_sg)
  }

  for (gp in unique(c19_expr_meta_k2$group)) {
    idx <- which(c19_expr_meta_k2$group == gp)
    stage_score_rows[[ss]] <- data.frame(
      stage_group = sg,
      group = gp,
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
c19_k2_stage_scores <- bind_rows(stage_score_rows)

# Timepoint composition.
c19_k2_timepoint_summary <- c19_df |>
  count(c19_global_k2, timepoint, timepoint_display, name = "n_cells") |>
  complete(c19_global_k2, timepoint = factor(timepoint_order, levels = timepoint_order),
           fill = list(n_cells = 0)) |>
  mutate(timepoint_display = dplyr::recode(as.character(timepoint), !!!as.list(timepoint_labels))) |>
  group_by(c19_global_k2) |>
  mutate(pct_within_segment = n_cells / sum(n_cells) * 100) |>
  ungroup()

c19_local_timepoint_summary <- local_meta |>
  count(c19_local_cluster, timepoint, timepoint_display, name = "n_cells") |>
  group_by(c19_local_cluster) |>
  mutate(pct_within_local_cluster = n_cells / sum(n_cells) * 100) |>
  ungroup()

# Local cluster vs global k2 agreement.
c19_local_vs_global_k2 <- local_meta |>
  count(c19_local_cluster, c19_global_k2_label, name = "n_cells") |>
  group_by(c19_local_cluster) |>
  mutate(pct_within_local_cluster = n_cells / sum(n_cells) * 100) |>
  ungroup()

# Markers between global k2 segments within C19.
message2("Finding C19 k2 differential markers...")
Idents(obj_c19) <- factor(c19_df$c19_global_k2_label[match(colnames(obj_c19), c19_df$cell)])
k2_levels <- levels(Idents(obj_c19))
if (length(k2_levels) == 2) {
  c19_k2_markers <- tryCatch(
    FindMarkers(
      obj_c19,
      ident.1 = k2_levels[1],
      ident.2 = k2_levels[2],
      assay = assay,
      slot = "data",
      test.use = "wilcox",
      logfc.threshold = 0.10,
      min.pct = 0.05,
      verbose = FALSE
    ) |>
      tibble::rownames_to_column("feature") |>
      arrange(p_val_adj, desc(abs(avg_log2FC))),
    error = function(e) {
      warning("FindMarkers failed: ", conditionMessage(e))
      data.frame(feature = character(), error = conditionMessage(e))
    }
  )
} else {
  c19_k2_markers <- data.frame(feature = character(), error = "Not exactly two k2 levels")
}

# -------------------------------------------------------------------------
# Plots
# -------------------------------------------------------------------------

time_palette <- make_time_palette()
manifest <- list()

# 1. C19 highlighted by timepoint on global UMAP.
p_global_time <- ggplot() +
  geom_point(data = filter(plot_df, cluster != target_cluster),
             aes(UMAP_1, UMAP_2),
             color = "grey86", size = 0.035, alpha = 0.35) +
  geom_point(data = c19_df,
             aes(UMAP_1, UMAP_2, color = timepoint),
             size = 0.10, alpha = 0.92) +
  scale_color_manual(values = time_palette, labels = timepoint_labels, drop = FALSE) +
  labs(
    title = "C19 in the global atlas by time point",
    subtitle = "Diagnostic view of the visually split C19 distribution",
    x = "UMAP_1", y = "UMAP_2", color = "time"
  ) +
  base_theme()
manifest[[length(manifest) + 1]] <- save_plot(p_global_time, "C19_global_umap_highlight_timepoint_v2", 5.4, 4.4)

# 2. C19 global k2 split.
p_global_k2 <- ggplot() +
  geom_point(data = filter(plot_df, cluster != target_cluster),
             aes(UMAP_1, UMAP_2),
             color = "grey86", size = 0.035, alpha = 0.35) +
  geom_point(data = c19_df,
             aes(UMAP_1, UMAP_2, color = c19_global_k2),
             size = 0.12, alpha = 0.92) +
  labs(
    title = "C19 global UMAP split",
    subtitle = "K-means split of C19 cells using global UMAP coordinates only",
    x = "UMAP_1", y = "UMAP_2", color = "C19 segment"
  ) +
  scale_color_manual(values = c("C19_g1" = "#7F7F7F", "C19_g2" = "#4D4D4D")) +
  base_theme()
manifest[[length(manifest) + 1]] <- save_plot(p_global_k2, "C19_global_umap_k2_segments_v2", 5.4, 4.4)

# 3. Local C19 reclustering UMAP.
p_local_cluster <- ggplot(local_meta,
                          aes(local_UMAP_1, local_UMAP_2, color = c19_local_cluster)) +
  geom_point(size = 0.18, alpha = 0.9) +
  labs(
    title = "C19 local reclustering",
    subtitle = paste0("Local clustering at resolution ", primary_resolution, " after C19 subsetting"),
    x = "local UMAP_1", y = "local UMAP_2", color = "local cluster"
  ) +
  base_theme()

p_local_time <- ggplot(local_meta,
                       aes(local_UMAP_1, local_UMAP_2, color = timepoint)) +
  geom_point(size = 0.18, alpha = 0.9) +
  scale_color_manual(values = time_palette, labels = timepoint_labels, drop = FALSE) +
  labs(
    title = "C19 local UMAP by time point",
    subtitle = NULL,
    x = "local UMAP_1", y = "local UMAP_2", color = "time"
  ) +
  base_theme()

p_local_k2 <- ggplot(local_meta,
                     aes(local_UMAP_1, local_UMAP_2, color = c19_global_k2_label)) +
  geom_point(size = 0.18, alpha = 0.9) +
  labs(
    title = "C19 local UMAP by global split",
    subtitle = NULL,
    x = "local UMAP_1", y = "local UMAP_2", color = "global split"
  ) +
  scale_color_manual(values = c("C19_g1" = "#7F7F7F", "C19_g2" = "#4D4D4D")) +
  base_theme()

p_local_combined <- p_local_cluster + p_local_time + p_local_k2 + plot_layout(ncol = 3)
manifest[[length(manifest) + 1]] <- save_plot(p_local_combined, "C19_local_reclustering_umap_v2", 13.0, 4.1)

# 4. Timepoint composition by global k2 segment.
p_k2_time <- ggplot(c19_k2_timepoint_summary,
                    aes(x = timepoint_display, y = pct_within_segment, fill = timepoint)) +
  geom_col(width = 0.76) +
  facet_wrap(~c19_global_k2, nrow = 1) +
  scale_fill_manual(values = time_palette, guide = "none") +
  labs(
    title = "C19 segment timepoint composition",
    subtitle = "Tests whether visually separated C19 regions correspond to different SIM windows",
    x = "time point",
    y = "% of cells within C19 segment"
  ) +
  base_theme()
manifest[[length(manifest) + 1]] <- save_plot(p_k2_time, "C19_k2_timepoint_composition_v2", 6.6, 3.6)

# 5. 8-gene dotplot for C19 k2 segments.
plot_k2_dot <- c19_k2_marker_summary |>
  filter(!is.na(mean_expression)) |>
  mutate(
    display_symbol = factor(display_symbol, levels = rev(unique(.env$gene_levels))),
    stage_group = factor(stage_group, levels = unique(.env$stage_levels)),
    group = factor(group, levels = unique(c19_expr_meta_k2$group))
  )

p_k2_dot <- ggplot(plot_k2_dot,
                   aes(x = group, y = display_symbol,
                       size = pct_expressing,
                       color = scaled_mean_expression)) +
  geom_point(alpha = 0.9) +
  facet_grid(stage_group ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(range = c(0.4, 6.0), limits = c(0, NA)) +
  scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(
    title = "8-gene marker framework across C19 segments",
    subtitle = "Dot size = % expressing; color = scaled mean expression",
    x = "C19 global segment",
    y = NULL,
    size = "% expressing",
    color = "scaled mean\nexpression"
  ) +
  base_theme() +
  theme(strip.text.y = element_text(angle = 0, face = "bold"))
manifest[[length(manifest) + 1]] <- save_plot(p_k2_dot, "C19_k2_marker_dotplot_8gene_v2", 5.6, 4.4)

# 6. Nearest dominant cluster context.
context_levels <- display_cluster(c(dominant_backbone_clusters, candidate_cluster))
nearest_context_summary <- nearest_context_summary |>
  mutate(nearest_context_display = factor(nearest_context_display, levels = context_levels))

p_context <- ggplot(nearest_context_summary,
                    aes(x = c19_global_k2, y = pct_cells, fill = nearest_context_display)) +
  geom_col(width = 0.78) +
  labs(
    title = "Nearest dominant-cluster context for C19 segments",
    subtitle = "Nearest centroid in global UMAP space among dominant clusters and C10",
    x = "C19 global segment",
    y = "% of cells",
    fill = "nearest context"
  ) +
  base_theme()
manifest[[length(manifest) + 1]] <- save_plot(p_context, "C19_k2_nearest_dominant_context_v2", 5.8, 3.8)

# 7. C19 k2 + C10 transition marker dotplot.
plot_transition_dot <- transition_marker_summary |>
  filter(!is.na(mean_expression)) |>
  mutate(
    display_symbol = factor(display_symbol, levels = rev(unique(.env$extended_gene_levels))),
    group = factor(group, levels = c(unique(c19_expr_meta_k2$group), "C10")),
    stage_group = factor(stage_group, levels = unique(extended_marker_panel$stage_group))
  )

p_transition_dot <- ggplot(plot_transition_dot,
                           aes(x = group, y = display_symbol,
                               size = pct_expressing,
                               color = scaled_mean_expression)) +
  geom_point(alpha = 0.9) +
  facet_grid(stage_group ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(range = c(0.3, 6.0), limits = c(0, NA)) +
  scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(
    title = "C19 segment and C10 transition-marker comparison",
    subtitle = "Checks whether either C19 segment approaches C10-like marker programs",
    x = "state",
    y = NULL,
    size = "% expressing",
    color = "scaled mean\nexpression"
  ) +
  base_theme() +
  theme(strip.text.y = element_text(angle = 0, face = "bold"))
manifest[[length(manifest) + 1]] <- save_plot(p_transition_dot, "C19_C10_transition_marker_dotplot_v2", 6.2, 5.8)

# -------------------------------------------------------------------------
# Decision summary
# -------------------------------------------------------------------------

# Determine qualitative relationship to time windows and marker programs.
k2_time_peak <- c19_k2_timepoint_summary |>
  group_by(c19_global_k2) |>
  slice_max(order_by = pct_within_segment, n = 1, with_ties = FALSE) |>
  ungroup() |>
  transmute(c19_global_k2, peak_timepoint = timepoint_display, peak_pct = pct_within_segment)

k2_root_score <- c19_k2_stage_scores |>
  filter(stage_group == "Root/regeneration competence") |>
  select(group, root_competence_score = mean_stage_score)

k2_shoot_score <- c19_k2_stage_scores |>
  filter(stage_group == "Shoot-founder / acquisition") |>
  select(group, shoot_acquisition_score = mean_stage_score)

k2_sam_score <- c19_k2_stage_scores |>
  filter(stage_group == "SAM initiation") |>
  select(group, sam_initiation_score = mean_stage_score)

k2_stage_summary <- k2_root_score |>
  full_join(k2_shoot_score, by = "group") |>
  full_join(k2_sam_score, by = "group") |>
  left_join(k2_time_peak, by = c("group" = "c19_global_k2"))

decision_summary <- tibble::tibble(
  question = c(
    "Does C19 show two spatially separated global UMAP segments?",
    "Do C19 segments have different timepoint composition?",
    "Which segment is more root/regeneration-competence-like?",
    "Does either C19 segment show a C10-like SAM-initiation program?",
    "Recommended use"
  ),
  answer = c(
    paste0("The script forced a k=2 split on C19 global UMAP coordinates; inspect C19_global_umap_k2_segments and local reclustering agreement."),
    paste(k2_time_peak$c19_global_k2, k2_time_peak$peak_timepoint, sprintf("(%.1f%%)", k2_time_peak$peak_pct), collapse = "; "),
    {
      if (nrow(k2_stage_summary) > 0 && any(!is.na(k2_stage_summary$root_competence_score))) {
        k2_stage_summary$group[which.max(k2_stage_summary$root_competence_score)]
      } else {
        "not determined"
      }
    },
    {
      if (nrow(k2_stage_summary) > 0 && any(!is.na(k2_stage_summary$sam_initiation_score))) {
        paste0("Highest SAM-initiation stage score in ", k2_stage_summary$group[which.max(k2_stage_summary$sam_initiation_score)],
               "; compare with C10 in C19_C10_transition_marker_dotplot.")
      } else {
        "not determined"
      }
    },
    "Use C19 substate analysis as a diagnostic first. Include in the main figure only if the split is stable, time-structured and biologically interpretable; otherwise keep as Extended/Supplementary."
  )
)

# -------------------------------------------------------------------------
# Source data workbook / CSV fallback
# -------------------------------------------------------------------------

readme <- tibble::tibble(
  item = c(
    "purpose",
    "input_object",
    "assay",
    "global_cluster_column",
    "timepoint_column",
    "target_cluster",
    "candidate_cluster",
    "dominant_backbone_clusters",
    "global_umap_k",
    "local_reclustering_resolution",
    "interpretation_caution",
    "v2_fix"
  ),
  value = c(
    "Diagnostic test of whether C19 contains distinct substates that frame cell-state transition.",
    rds_path,
    assay,
    cluster_col,
    time_col,
    display_cluster(target_cluster),
    display_cluster(candidate_cluster),
    paste(display_cluster(dominant_backbone_clusters), collapse = ", "),
    as.character(global_umap_k),
    as.character(primary_resolution),
    "This analysis is exploratory. C19 k=2 segmentation uses global UMAP coordinates and should be interpreted together with local reclustering, timepoint composition and marker programs.",
    "local_meta is now built from clean local-clustering fields before joining standardized timepoint annotations, avoiding timepoint.x/timepoint.y duplication."
  )
)

manifest_df <- bind_rows(manifest)

source_sheets <- list(
  README = readme,
  C19_global_k2_cells = c19_df,
  C19_local_cluster_cells = local_meta,
  C19_k2_timepoint_summary = c19_k2_timepoint_summary,
  C19_local_timepoint_summary = c19_local_timepoint_summary,
  C19_local_vs_global_k2 = c19_local_vs_global_k2,
  C19_k2_marker_summary = c19_k2_marker_summary,
  C19_local_marker_summary = c19_local_marker_summary,
  C19_k2_stage_scores = c19_k2_stage_scores,
  C19_k2_nearest_context = nearest_context_summary,
  C19_C10_marker_comparison = transition_marker_summary,
  C19_k2_markers = c19_k2_markers,
  Feature_mapping_8gene = feature_mapping,
  Feature_mapping_extended = extended_feature_mapping,
  Decision_summary = decision_summary,
  Figure_manifest = manifest_df
)

write_source_workbook(
  sheets = source_sheets,
  xlsx_path = file.path(out_table_dir, "C19_substate_diagnostic_source_data_v2.xlsx"),
  csv_dir = out_csv_dir
)

message2("Done.")
message2("Main diagnostic plots:")
message2("  ", file.path(out_fig_dir, "C19_global_umap_highlight_timepoint_v2.pdf"))
message2("  ", file.path(out_fig_dir, "C19_global_umap_k2_segments_v2.pdf"))
message2("  ", file.path(out_fig_dir, "C19_local_reclustering_umap_v2.pdf"))
message2("  ", file.path(out_fig_dir, "C19_k2_timepoint_composition_v2.pdf"))
message2("  ", file.path(out_fig_dir, "C19_k2_marker_dotplot_8gene_v2.pdf"))
message2("  ", file.path(out_fig_dir, "C19_k2_nearest_dominant_context_v2.pdf"))
message2("  ", file.path(out_fig_dir, "C19_C10_transition_marker_dotplot_v2.pdf"))
message2("Source data:")
message2("  ", file.path(out_table_dir, "C19_substate_diagnostic_source_data_v2.xlsx"))
message2("  ", out_csv_dir)
