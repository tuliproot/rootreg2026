#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 68_screen_transition_corridor_all25.R
#
# Purpose:
#   Figure 3 Step 1: all-25-cluster transition-corridor screening.
#
# Core question:
#   Which global clusters, if any, lie close to a transition corridor from an
#   early C19 competence-side substate toward C10 shoot/SAM-associated substates?
#
# Design principles:
#   1. Screen all global clusters first; do not preselect dominant clusters.
#   2. Use C19_s0 as the default start anchor.
#   3. Test two terminal anchors:
#        - C10_s0: earlier / more acquisition-biased C10 substate
#        - C10_s2: very-late C5-adjacent C10 substate
#   4. Candidate markers are not used for feature selection, PCA, UMAP, graph
#      construction, clustering, or corridor definition.
#   5. Candidate markers are only used in optional post-hoc summaries.
#
# Outputs:
#   outputs/tables/Figure3_transition_corridor_step1_all25/
#   outputs/figures/manuscript_figures/Figure3_transition_corridor_step1_all25/
#
# Main outputs:
#   - Fig3_step1_all25_cluster_corridor_summary.csv
#   - Fig3_step1_top_candidate_clusters.csv
#   - Fig3_step1_cell_corridor_scores.csv
#   - Fig3_step1_global_umap_corridor_score_C10s0.pdf/png
#   - Fig3_step1_global_umap_corridor_score_C10s2.pdf/png
#   - Fig3_step1_cluster_screen_scatter_C10s0.pdf/png
#   - Fig3_step1_cluster_screen_scatter_C10s2.pdf/png
#   - Fig3_step1_cluster_time_context_heatmap.pdf/png
# -------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(patchwork)
  library(igraph)
})

set.seed(123)

# -------------------------------------------------------------------------
# User options
# -------------------------------------------------------------------------

png_dpi <- 600
figure_font <- "Arial"

# Anchors and local relabeling follow Figure 2 v6A.
start_parent_cluster <- "cl19"
end_parent_cluster <- "cl10"

# C19/C10 focused reclustering resolutions from Figure 2.
resolution_by_cluster <- c("cl19" = 0.20, "cl10" = 0.30)

# Local reclustering parameters matching Figure 2.
local_nfeatures <- 2000
local_npcs <- 20
local_dims <- 1:15
local_k.param <- 20

# Global graph used for all-25 screening.
global_graph_dims <- 1:20
global_graph_k <- 30
global_graph_name <- c("fig3_corridor_nn", "fig3_corridor_snn")

timepoint_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
timepoint_labels <- c("D4", "D6", "D8", "D10", "D14", "D16")
timepoint_days <- c(4, 6, 8, 10, 14, 16)
names(timepoint_labels) <- timepoint_order
names(timepoint_days) <- timepoint_order

# Optional all-cluster candidate selection threshold for reporting.
top_corridor_fraction <- 0.10

out_fig_dir <- file.path("outputs", "figures", "manuscript_figures", "Figure3_transition_corridor_step1_all25")
out_table_dir <- file.path("outputs", "tables", "Figure3_transition_corridor_step1_all25")
dir.create(out_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# Input files
# -------------------------------------------------------------------------

rds_candidates <- c(
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"),
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed.rds"),
  file.path("data", "raw", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014.rds")
)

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

base_theme <- function(base_size = 7.6) {
  theme_classic(base_size = base_size, base_family = figure_font) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1),
      plot.subtitle = element_text(size = base_size - 0.8, color = "grey35"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1),
      legend.title = element_text(size = base_size - 0.8),
      legend.text = element_text(size = base_size - 1.2),
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text = element_text(face = "bold", size = base_size - 0.8),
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

safe_scale01 <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (!is.finite(rng[1]) || !is.finite(rng[2]) || rng[1] == rng[2]) {
    return(rep(NA_real_, length(x)))
  }
  (x - rng[1]) / (rng[2] - rng[1])
}

# Multi-source shortest graph distance to a group of anchor cells.
# Uses a zero-cost super-root connected to all anchor cells, then computes
# distances from that super-root to all original cells.
multi_source_graph_distance <- function(g, anchor_cells, prefix = "anchor") {
  anchor_cells <- intersect(anchor_cells, V(g)$name)
  if (length(anchor_cells) == 0) {
    stop("No anchor cells found in graph for ", prefix, call. = FALSE)
  }

  super_name <- paste0("__", prefix, "_super_root__")
  while (super_name %in% V(g)$name) {
    super_name <- paste0(super_name, "_")
  }

  g2 <- add_vertices(g, 1, name = super_name)
  edge_vec <- as.vector(rbind(rep(super_name, length(anchor_cells)), anchor_cells))
  g2 <- add_edges(g2, edge_vec)

  # Existing graph edge weights are SNN similarities. Convert to costs.
  # Newly added edges have NA weights; set their costs to zero.
  w <- E(g2)$weight
  cost <- ifelse(is.na(w), 0, 1 / (w + 1e-6))
  E(g2)$cost <- cost

  d <- distances(g2, v = super_name, to = V(g)$name, weights = E(g2)$cost)
  out <- as.numeric(d[1, ])
  names(out) <- V(g)$name
  out
}

focused_recluster <- function(obj, global_df, target_cluster, resolution, assay) {
  target_cells <- global_df$cell[global_df$cluster == target_cluster]
  message2(display_cluster(target_cluster), " cells: ", length(target_cells), "; resolution = ", resolution)

  obj_sub <- subset(obj, cells = target_cells)
  DefaultAssay(obj_sub) <- assay

  obj_sub <- FindVariableFeatures(obj_sub, nfeatures = local_nfeatures, verbose = FALSE)
  obj_sub <- ScaleData(obj_sub, features = VariableFeatures(obj_sub), verbose = FALSE)
  obj_sub <- RunPCA(obj_sub, features = VariableFeatures(obj_sub), npcs = local_npcs, verbose = FALSE)
  obj_sub <- FindNeighbors(obj_sub, dims = local_dims, k.param = local_k.param, verbose = FALSE)
  obj_sub <- FindClusters(obj_sub, resolution = resolution, algorithm = 1, verbose = FALSE)

  res_pattern <- paste0("snn_res\\.", gsub("\\.", "\\\\.", as.character(resolution)), "$")
  local_cluster_col <- grep(res_pattern, colnames(obj_sub@meta.data), value = TRUE)
  if (length(local_cluster_col) == 0) {
    local_cluster_col <- tail(grep("snn_res", colnames(obj_sub@meta.data), value = TRUE), 1)
  } else {
    local_cluster_col <- local_cluster_col[1]
  }

  local_meta <- data.frame(
    cell = rownames(obj_sub@meta.data),
    parent_cluster = target_cluster,
    parent_display = display_cluster(target_cluster),
    local_cluster_original = paste0(display_cluster(target_cluster), "_s", as.character(obj_sub@meta.data[[local_cluster_col]])),
    stringsAsFactors = FALSE
  ) |>
    mutate(
      local_cluster = local_cluster_original
    ) |>
    left_join(
      global_df[, c("cell", "cluster", "cluster_display", "timepoint", "timepoint_display", "timepoint_day", "UMAP_1", "UMAP_2")],
      by = "cell"
    )

  local_meta
}

# -------------------------------------------------------------------------
# Load object
# -------------------------------------------------------------------------

rds_path <- find_first_existing(rds_candidates, label = "processed Seurat RDS")
message2("Reading Seurat object: ", rds_path)
obj <- readRDS(rds_path)

assay <- DefaultAssay(obj)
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

if (!"pca" %in% names(obj@reductions)) {
  message2("No PCA reduction found. Computing PCA on variable features for graph screening.")
  obj <- FindVariableFeatures(obj, nfeatures = 3000, verbose = FALSE)
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = max(global_graph_dims), verbose = FALSE)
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
    timepoint_display = dplyr::recode(as.character(timepoint), !!!as.list(timepoint_labels)),
    timepoint_day = unname(timepoint_days[as.character(timepoint)])
  ) |>
  bind_cols(as.data.frame(umap_mat)[rownames(meta), , drop = FALSE]) |>
  filter(!is.na(cluster), !is.na(timepoint), !is.na(UMAP_1), !is.na(UMAP_2))

cluster_levels <- natural_cluster_order(global_df$cluster)
message2("Global clusters screened: ", length(cluster_levels), " (", paste(display_cluster(cluster_levels), collapse = ", "), ")")

if (!all(c(start_parent_cluster, end_parent_cluster) %in% global_df$cluster)) {
  stop("Start/end parent clusters not found in global clusters.", call. = FALSE)
}

# -------------------------------------------------------------------------
# Recreate C19/C10 substates used as anchors
# -------------------------------------------------------------------------

message2("Recomputing focused C19/C10 substates for anchors...")
local_c19 <- focused_recluster(obj, global_df, start_parent_cluster, resolution_by_cluster[[start_parent_cluster]], assay)
local_c10 <- focused_recluster(obj, global_df, end_parent_cluster, resolution_by_cluster[[end_parent_cluster]], assay)

# Display relabeling from Figure 2 v6A.
local_c19 <- local_c19 |>
  mutate(
    local_cluster = dplyr::case_when(
      local_cluster_original == "C19_s1" ~ "C19_s0",
      local_cluster_original == "C19_s0" ~ "C19_s1",
      TRUE ~ local_cluster_original
    )
  )

local_c10 <- local_c10 |>
  mutate(
    local_cluster = dplyr::case_when(
      local_cluster_original == "C10_s2" ~ "C10_s0",
      local_cluster_original == "C10_s1" ~ "C10_s1",
      local_cluster_original == "C10_s0" ~ "C10_s2",
      TRUE ~ local_cluster_original
    )
  )

local_anchor_meta <- bind_rows(local_c19, local_c10) |>
  select(cell, parent_cluster, parent_display, local_cluster_original, local_cluster)

global_df <- global_df |>
  left_join(local_anchor_meta, by = "cell") |>
  mutate(
    anchor_role = dplyr::case_when(
      local_cluster == "C19_s0" ~ "start_C19_s0",
      local_cluster == "C10_s0" ~ "end_C10_s0",
      local_cluster == "C10_s2" ~ "end_C10_s2",
      TRUE ~ NA_character_
    )
  )

start_cells <- global_df$cell[global_df$anchor_role == "start_C19_s0"]
end_c10s0_cells <- global_df$cell[global_df$anchor_role == "end_C10_s0"]
end_c10s2_cells <- global_df$cell[global_df$anchor_role == "end_C10_s2"]

message2("Anchor sizes: C19_s0=", length(start_cells),
         "; C10_s0=", length(end_c10s0_cells),
         "; C10_s2=", length(end_c10s2_cells))

# -------------------------------------------------------------------------
# Global all-cell graph for screening
# -------------------------------------------------------------------------

message2("Constructing global screening SNN graph...")
obj <- FindNeighbors(
  obj,
  reduction = "pca",
  dims = global_graph_dims,
  k.param = global_graph_k,
  graph.name = global_graph_name,
  verbose = FALSE
)

snn_name <- global_graph_name[2]
if (!snn_name %in% names(obj@graphs)) {
  available_graphs <- names(obj@graphs)
  stop("Expected graph ", snn_name, " not found. Available graphs: ", paste(available_graphs, collapse = ", "), call. = FALSE)
}

adj <- obj@graphs[[snn_name]]
# Keep only cells present in global_df and in the same order.
cells <- global_df$cell
adj <- adj[cells, cells]

message2("Converting SNN graph to igraph...")
g <- graph_from_adjacency_matrix(adj, mode = "undirected", weighted = TRUE, diag = FALSE)
V(g)$name <- rownames(adj)

# Remove isolated vertices if any, but keep track in the distance output.
isolated <- V(g)$name[degree(g) == 0]
if (length(isolated) > 0) {
  warning("Isolated vertices in graph: ", length(isolated))
}

# -------------------------------------------------------------------------
# Distances to anchors
# -------------------------------------------------------------------------

message2("Computing multi-source graph distances...")
dist_start <- multi_source_graph_distance(g, start_cells, "C19_s0")
dist_c10s0 <- multi_source_graph_distance(g, end_c10s0_cells, "C10_s0")
dist_c10s2 <- multi_source_graph_distance(g, end_c10s2_cells, "C10_s2")

cell_scores <- global_df |>
  mutate(
    dist_to_C19_s0 = dist_start[cell],
    dist_to_C10_s0 = dist_c10s0[cell],
    dist_to_C10_s2 = dist_c10s2[cell],
    corridor_score_C10_s0 = dist_to_C19_s0 + dist_to_C10_s0,
    corridor_score_C10_s2 = dist_to_C19_s0 + dist_to_C10_s2,
    bias_start_vs_C10_s0 = dist_to_C19_s0 - dist_to_C10_s0,
    bias_start_vs_C10_s2 = dist_to_C19_s0 - dist_to_C10_s2
  ) |>
  mutate(
    corridor_score_C10_s0_scaled = safe_scale01(corridor_score_C10_s0),
    corridor_score_C10_s2_scaled = safe_scale01(corridor_score_C10_s2),
    near_corridor_C10_s0_top10 = corridor_score_C10_s0 <= quantile(corridor_score_C10_s0, probs = top_corridor_fraction, na.rm = TRUE),
    near_corridor_C10_s2_top10 = corridor_score_C10_s2 <= quantile(corridor_score_C10_s2, probs = top_corridor_fraction, na.rm = TRUE)
  )

# -------------------------------------------------------------------------
# Cluster-level all-25 screen
# -------------------------------------------------------------------------

cluster_time_summary <- global_df |>
  count(cluster, cluster_display, timepoint, timepoint_display, name = "n_cells_time") |>
  group_by(cluster) |>
  mutate(pct_cluster_time = n_cells_time / sum(n_cells_time) * 100) |>
  ungroup()

dominant_time <- cluster_time_summary |>
  group_by(cluster, cluster_display) |>
  slice_max(order_by = pct_cluster_time, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(cluster, cluster_display, dominant_timepoint = timepoint_display, dominant_timepoint_pct = pct_cluster_time)

cluster_summary <- cell_scores |>
  group_by(cluster, cluster_display) |>
  summarise(
    n_cells = n(),
    pct_all_cells = n() / nrow(cell_scores) * 100,
    mean_timepoint_day = mean(timepoint_day, na.rm = TRUE),
    median_dist_to_C19_s0 = median(dist_to_C19_s0, na.rm = TRUE),
    median_dist_to_C10_s0 = median(dist_to_C10_s0, na.rm = TRUE),
    median_dist_to_C10_s2 = median(dist_to_C10_s2, na.rm = TRUE),
    median_corridor_score_C10_s0 = median(corridor_score_C10_s0, na.rm = TRUE),
    median_corridor_score_C10_s2 = median(corridor_score_C10_s2, na.rm = TRUE),
    pct_near_corridor_C10_s0_top10 = mean(near_corridor_C10_s0_top10, na.rm = TRUE) * 100,
    pct_near_corridor_C10_s2_top10 = mean(near_corridor_C10_s2_top10, na.rm = TRUE) * 100,
    .groups = "drop"
  ) |>
  left_join(dominant_time, by = c("cluster", "cluster_display")) |>
  mutate(
    rank_corridor_C10_s0 = rank(median_corridor_score_C10_s0, ties.method = "min"),
    rank_corridor_C10_s2 = rank(median_corridor_score_C10_s2, ties.method = "min"),
    rank_near_corridor_C10_s0 = rank(-pct_near_corridor_C10_s0_top10, ties.method = "min"),
    rank_near_corridor_C10_s2 = rank(-pct_near_corridor_C10_s2_top10, ties.method = "min"),
    combined_rank_C10_s0 = rank_corridor_C10_s0 + rank_near_corridor_C10_s0,
    combined_rank_C10_s2 = rank_corridor_C10_s2 + rank_near_corridor_C10_s2
  ) |>
  arrange(combined_rank_C10_s0, combined_rank_C10_s2)

top_candidates <- cluster_summary |>
  mutate(
    selected_by_C10_s0 = combined_rank_C10_s0 <= quantile(combined_rank_C10_s0, 0.25, na.rm = TRUE),
    selected_by_C10_s2 = combined_rank_C10_s2 <= quantile(combined_rank_C10_s2, 0.25, na.rm = TRUE),
    selected_by_any = selected_by_C10_s0 | selected_by_C10_s2
  ) |>
  filter(selected_by_any) |>
  arrange(combined_rank_C10_s0, combined_rank_C10_s2)

anchor_summary <- local_anchor_meta |>
  count(parent_cluster, parent_display, local_cluster_original, local_cluster, name = "n_cells") |>
  arrange(parent_cluster, local_cluster)

# -------------------------------------------------------------------------
# Plots
# -------------------------------------------------------------------------

time_palette <- make_time_palette()
global_xlim <- range(global_df$UMAP_1, na.rm = TRUE)
global_ylim <- range(global_df$UMAP_2, na.rm = TRUE)

p_umap_s0 <- ggplot(cell_scores, aes(UMAP_1, UMAP_2, color = corridor_score_C10_s0_scaled)) +
  geom_point(size = 0.035, alpha = 0.70) +
  scale_color_viridis_c(option = "magma", direction = -1, na.value = "grey85") +
  coord_equal(xlim = global_xlim, ylim = global_ylim, expand = FALSE) +
  labs(
    title = "All-cell corridor score: C19_s0 to C10_s0",
    x = "UMAP_1", y = "UMAP_2", color = "scaled\nscore"
  ) +
  base_theme()

p_umap_s2 <- ggplot(cell_scores, aes(UMAP_1, UMAP_2, color = corridor_score_C10_s2_scaled)) +
  geom_point(size = 0.035, alpha = 0.70) +
  scale_color_viridis_c(option = "magma", direction = -1, na.value = "grey85") +
  coord_equal(xlim = global_xlim, ylim = global_ylim, expand = FALSE) +
  labs(
    title = "All-cell corridor score: C19_s0 to C10_s2",
    x = "UMAP_1", y = "UMAP_2", color = "scaled\nscore"
  ) +
  base_theme()

save_plot(p_umap_s0, "Fig3_step1_global_umap_corridor_score_C10s0", 5.2, 4.4)
save_plot(p_umap_s2, "Fig3_step1_global_umap_corridor_score_C10s2", 5.2, 4.4)

p_scatter_s0 <- ggplot(cluster_summary,
                       aes(x = median_corridor_score_C10_s0,
                           y = pct_near_corridor_C10_s0_top10,
                           size = pct_all_cells,
                           color = mean_timepoint_day,
                           label = cluster_display)) +
  geom_point(alpha = 0.85) +
  ggrepel::geom_text_repel(size = 2.6, max.overlaps = 50, segment.color = "grey80") +
  scale_color_viridis_c(option = "plasma") +
  labs(
    title = "All-25 cluster screen toward C10_s0",
    x = "median graph corridor score",
    y = "% cells in top 10% corridor",
    size = "% all cells",
    color = "mean day"
  ) +
  base_theme()

p_scatter_s2 <- ggplot(cluster_summary,
                       aes(x = median_corridor_score_C10_s2,
                           y = pct_near_corridor_C10_s2_top10,
                           size = pct_all_cells,
                           color = mean_timepoint_day,
                           label = cluster_display)) +
  geom_point(alpha = 0.85) +
  ggrepel::geom_text_repel(size = 2.6, max.overlaps = 50, segment.color = "grey80") +
  scale_color_viridis_c(option = "plasma") +
  labs(
    title = "All-25 cluster screen toward C10_s2",
    x = "median graph corridor score",
    y = "% cells in top 10% corridor",
    size = "% all cells",
    color = "mean day"
  ) +
  base_theme()

save_plot(p_scatter_s0, "Fig3_step1_cluster_screen_scatter_C10s0", 5.6, 4.2)
save_plot(p_scatter_s2, "Fig3_step1_cluster_screen_scatter_C10s2", 5.6, 4.2)

p_time <- cluster_time_summary |>
  mutate(
    cluster_display = factor(cluster_display, levels = rev(display_cluster(cluster_levels))),
    timepoint_display = factor(timepoint_display, levels = timepoint_labels)
  ) |>
  ggplot(aes(x = timepoint_display, y = cluster_display, fill = pct_cluster_time)) +
  geom_tile(color = "white", linewidth = 0.20) +
  scale_fill_gradient(low = "grey96", high = "#313695") +
  labs(
    title = "All-cluster timepoint composition",
    x = "time point",
    y = "global cluster",
    fill = "% within\ncluster"
  ) +
  base_theme()

save_plot(p_time, "Fig3_step1_cluster_time_context_heatmap", 5.0, 6.0)

# -------------------------------------------------------------------------
# Save tables
# -------------------------------------------------------------------------

write.csv(cell_scores,
          file.path(out_table_dir, "Fig3_step1_cell_corridor_scores.csv"),
          row.names = FALSE)
write.csv(cluster_summary,
          file.path(out_table_dir, "Fig3_step1_all25_cluster_corridor_summary.csv"),
          row.names = FALSE)
write.csv(top_candidates,
          file.path(out_table_dir, "Fig3_step1_top_candidate_clusters.csv"),
          row.names = FALSE)
write.csv(cluster_time_summary,
          file.path(out_table_dir, "Fig3_step1_cluster_timepoint_summary.csv"),
          row.names = FALSE)
write.csv(anchor_summary,
          file.path(out_table_dir, "Fig3_step1_anchor_summary.csv"),
          row.names = FALSE)

run_summary <- data.frame(
  item = c(
    "input_object", "global_cluster_column", "timepoint_column",
    "n_global_clusters_screened", "start_anchor", "end_anchor_primary",
    "end_anchor_sensitivity", "global_graph_dims", "global_graph_k",
    "corridor_selection_note"
  ),
  value = c(
    rds_path, cluster_col, time_col,
    length(cluster_levels), "C19_s0", "C10_s0", "C10_s2",
    paste(global_graph_dims, collapse = ", "), global_graph_k,
    "All global clusters are screened first; candidate corridor clusters are selected by graph/geometric/time metrics, not by marker expression."
  )
)

write.csv(run_summary,
          file.path(out_table_dir, "Fig3_step1_run_summary.csv"),
          row.names = FALSE)

message2("Done.")
message2("Main tables:")
message2("  ", file.path(out_table_dir, "Fig3_step1_all25_cluster_corridor_summary.csv"))
message2("  ", file.path(out_table_dir, "Fig3_step1_top_candidate_clusters.csv"))
message2("  ", file.path(out_table_dir, "Fig3_step1_cell_corridor_scores.csv"))
message2("Main figures:")
message2("  ", file.path(out_fig_dir, "Fig3_step1_global_umap_corridor_score_C10s0.pdf"))
message2("  ", file.path(out_fig_dir, "Fig3_step1_global_umap_corridor_score_C10s2.pdf"))
message2("  ", file.path(out_fig_dir, "Fig3_step1_cluster_screen_scatter_C10s0.pdf"))
message2("  ", file.path(out_fig_dir, "Fig3_step1_cluster_screen_scatter_C10s2.pdf"))
