#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 70_focused_transition_corridor_step2_v2_timepoint_fix.R
#
# Figure 3 Step 2: focused transition-corridor analysis.
#
# Rationale:
#   Step 1 screened all 25 global clusters and prioritized a small set of
#   corridor-associated clusters, rather than assuming that dominant backbone
#   clusters form the shoot-founder route. Step 2 constructs focused local
#   manifolds using these data-selected candidate corridor clusters and asks:
#
#   1. Do the selected clusters form a coherent local transition manifold?
#   2. How are global clusters and timepoints distributed along graph distance
#      from C19_s0?
#   3. Do terminal biases toward C10_s0 and C10_s2 separate different ends of
#      the corridor?
#   4. How do the 8 transition-state markers change along corridor pseudotime?
#
# Main analysis spaces:
#   core:
#     C19, C16, C7, C10
#   sensitivity:
#     C19, C16, C7, C10, C20, C11, C8, C1, C5
#
# Anchors:
#   start      = C19_s0
#   terminal 1 = C10_s0
#   terminal 2 = C10_s2
#
# Guardrail:
#   Candidate markers are not used for feature selection, PCA, UMAP, graph
#   construction, clustering, or pseudotime. They are only used post hoc for
#   marker progression summaries.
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

analysis_spaces <- list(
  core = c("cl19", "cl16", "cl7", "cl10"),
  sensitivity = c("cl19", "cl16", "cl7", "cl10", "cl20", "cl11", "cl8", "cl1", "cl5")
)

start_parent_cluster <- "cl19"
end_parent_cluster <- "cl10"

resolution_by_cluster <- c("cl19" = 0.20, "cl10" = 0.30)

# Anchor reclustering parameters, matching Figure 2.
anchor_nfeatures <- 2000
anchor_npcs <- 20
anchor_dims <- 1:15
anchor_k.param <- 20

# Corridor focused manifold parameters.
corridor_nfeatures <- 3000
corridor_npcs <- 30
corridor_dims <- 1:20
corridor_k.param <- 30
corridor_resolution <- 0.30

n_pseudotime_bins <- 10

timepoint_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
timepoint_labels <- c("D4", "D6", "D8", "D10", "D14", "D16")
timepoint_days <- c(4, 6, 8, 10, 14, 16)
names(timepoint_labels) <- timepoint_order
names(timepoint_days) <- timepoint_order

out_fig_dir <- file.path("outputs", "figures", "manuscript_figures", "Figure3_transition_corridor_step2_v2")
out_table_dir <- file.path("outputs", "tables", "Figure3_transition_corridor_step2_v2")
dir.create(out_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# Input
# -------------------------------------------------------------------------

rds_candidates <- c(
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"),
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed.rds"),
  file.path("data", "raw", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014.rds")
)

# -------------------------------------------------------------------------
# Marker framework: same 8-gene transition-state panel as Figures 1/2
# -------------------------------------------------------------------------

marker_panel <- tibble::tribble(
  ~stage_group, ~stage_order, ~gene_order, ~display_symbol, ~tair,       ~aliases,                                  ~interpretation,
  "Root / regeneration competence", 1, 1, "WOX5", "AT3G11260", "WOX5;AT3G11260",                            "root/regeneration competence context",
  "Root / regeneration competence", 1, 2, "PLT1", "AT3G20840", "PLT1;PLETHORA1;AIL3;AT3G20840",             "root/regeneration competence context",
  "Root / regeneration competence", 1, 3, "SCR",  "AT3G54220", "SCR;SCARECROW;AT3G54220",                   "SCR-high root-competence marker",
  "Shoot-founder / acquisition",    2, 4, "CUC2", "AT5G53950", "CUC2;CUP-SHAPED COTYLEDON2;AT5G53950",     "shoot-boundary / acquisition marker",
  "Shoot-founder / acquisition",    2, 5, "ESR2", "AT1G24590", "ESR2;DRNL;DORNROSCHEN-LIKE;AT1G24590",      "shoot acquisition / regeneration marker",
  "SAM initiation",                 3, 6, "WUS",  "AT2G17950", "WUS;WUSCHEL;AT2G17950",                     "SAM-initiation clue",
  "SAM initiation",                 3, 7, "STM",  "AT1G62360", "STM;SHOOTMERISTLESS;SHOOTMERISTEMLESS;AT1G62360", "SAM initiation / maintenance marker",
  "SAM initiation",                 3, 8, "CLV3", "AT2G27250", "CLV3;CLAVATA3;AT2G27250",                   "nascent/established SAM central-zone marker"
)

gene_levels <- unique(marker_panel$display_symbol)
stage_levels <- unique(marker_panel$stage_group)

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

  list(feature_used = NA_character_, match_type = "not_found", matched_alias = NA_character_)
}

safe_scale01 <- function(x) {
  x2 <- x
  x2[!is.finite(x2)] <- NA_real_
  rng <- range(x2, na.rm = TRUE)
  if (!is.finite(rng[1]) || !is.finite(rng[2]) || rng[1] == rng[2]) {
    return(rep(NA_real_, length(x)))
  }
  (x2 - rng[1]) / (rng[2] - rng[1])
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

multi_source_graph_distance <- function(g, anchor_cells, prefix = "anchor") {
  anchor_cells <- intersect(anchor_cells, V(g)$name)
  if (length(anchor_cells) == 0) {
    stop("No anchor cells found in graph for ", prefix, call. = FALSE)
  }

  super_name <- paste0("__", prefix, "_super_root__")
  while (super_name %in% V(g)$name) super_name <- paste0(super_name, "_")

  g2 <- add_vertices(g, 1, name = super_name)
  edge_vec <- as.vector(rbind(rep(super_name, length(anchor_cells)), anchor_cells))
  g2 <- add_edges(g2, edge_vec)

  w <- E(g2)$weight
  E(g2)$cost <- ifelse(is.na(w), 0, 1 / (w + 1e-6))

  d <- distances(g2, v = super_name, to = V(g)$name, weights = E(g2)$cost)
  out <- as.numeric(d[1, ])
  names(out) <- V(g)$name
  out
}

# -------------------------------------------------------------------------
# Load object and metadata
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
if (is.na(cluster_col)) stop("Could not find cluster column.", call. = FALSE)

time_col <- dplyr::case_when(
  "timepoint" %in% colnames(meta) ~ "timepoint",
  "origin" %in% colnames(meta) ~ "origin",
  "date" %in% colnames(meta) ~ "date",
  TRUE ~ NA_character_
)
if (is.na(time_col)) stop("Could not find timepoint column.", call. = FALSE)

umap_reduction <- dplyr::case_when(
  "umap" %in% names(obj@reductions) ~ "umap",
  "UMAP" %in% names(obj@reductions) ~ "UMAP",
  TRUE ~ NA_character_
)
if (is.na(umap_reduction)) stop("No UMAP reduction found.", call. = FALSE)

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

# -------------------------------------------------------------------------
# Feature mapping for post-hoc marker progression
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

# -------------------------------------------------------------------------
# Anchor labels from focused C19/C10 reclustering
# -------------------------------------------------------------------------

focused_anchor_labels <- function(target_cluster, resolution) {
  target_cells <- global_df$cell[global_df$cluster == target_cluster]
  obj_sub <- subset(obj, cells = target_cells)
  DefaultAssay(obj_sub) <- assay
  obj_sub <- FindVariableFeatures(obj_sub, nfeatures = anchor_nfeatures, verbose = FALSE)
  obj_sub <- ScaleData(obj_sub, features = VariableFeatures(obj_sub), verbose = FALSE)
  obj_sub <- RunPCA(obj_sub, features = VariableFeatures(obj_sub), npcs = anchor_npcs, verbose = FALSE)
  obj_sub <- FindNeighbors(obj_sub, dims = anchor_dims, k.param = anchor_k.param, verbose = FALSE)
  obj_sub <- FindClusters(obj_sub, resolution = resolution, algorithm = 1, verbose = FALSE)

  res_pattern <- paste0("snn_res\\.", gsub("\\.", "\\\\.", as.character(resolution)), "$")
  local_cluster_col <- grep(res_pattern, colnames(obj_sub@meta.data), value = TRUE)
  if (length(local_cluster_col) == 0) {
    local_cluster_col <- tail(grep("snn_res", colnames(obj_sub@meta.data), value = TRUE), 1)
  } else {
    local_cluster_col <- local_cluster_col[1]
  }

  data.frame(
    cell = rownames(obj_sub@meta.data),
    parent_cluster = target_cluster,
    parent_display = display_cluster(target_cluster),
    local_cluster_original = paste0(display_cluster(target_cluster), "_s", as.character(obj_sub@meta.data[[local_cluster_col]])),
    stringsAsFactors = FALSE
  ) |>
    mutate(
      local_cluster = dplyr::case_when(
        parent_cluster == "cl19" & local_cluster_original == "C19_s1" ~ "C19_s0",
        parent_cluster == "cl19" & local_cluster_original == "C19_s0" ~ "C19_s1",
        parent_cluster == "cl10" & local_cluster_original == "C10_s2" ~ "C10_s0",
        parent_cluster == "cl10" & local_cluster_original == "C10_s1" ~ "C10_s1",
        parent_cluster == "cl10" & local_cluster_original == "C10_s0" ~ "C10_s2",
        TRUE ~ local_cluster_original
      )
    )
}

message2("Computing anchor labels...")
anchor_meta <- bind_rows(
  focused_anchor_labels("cl19", resolution_by_cluster[["cl19"]]),
  focused_anchor_labels("cl10", resolution_by_cluster[["cl10"]])
)

# -------------------------------------------------------------------------
# Main analysis function
# -------------------------------------------------------------------------

run_corridor_space <- function(space_name, clusters_in_space) {
  message2("Running corridor space: ", space_name, " (", paste(display_cluster(clusters_in_space), collapse = ", "), ")")

  cells_space <- global_df$cell[global_df$cluster %in% clusters_in_space]
  obj_space <- subset(obj, cells = cells_space)
  DefaultAssay(obj_space) <- assay

  obj_space <- FindVariableFeatures(obj_space, nfeatures = corridor_nfeatures, verbose = FALSE)
  obj_space <- ScaleData(obj_space, features = VariableFeatures(obj_space), verbose = FALSE)
  obj_space <- RunPCA(obj_space, features = VariableFeatures(obj_space), npcs = corridor_npcs, verbose = FALSE)
  obj_space <- FindNeighbors(obj_space, dims = corridor_dims, k.param = corridor_k.param,
                             graph.name = c(paste0(space_name, "_nn"), paste0(space_name, "_snn")),
                             verbose = FALSE)
  obj_space <- FindClusters(obj_space, resolution = corridor_resolution, algorithm = 1, verbose = FALSE)
  obj_space <- RunUMAP(obj_space, dims = corridor_dims, reduction = "pca", verbose = FALSE)

  local_umap <- Embeddings(obj_space, reduction = "umap")[, 1:2, drop = FALSE]
  colnames(local_umap) <- c("corridor_UMAP_1", "corridor_UMAP_2")

  # Identify corridor-local cluster column.
  corr_col <- tail(grep("snn_res", colnames(obj_space@meta.data), value = TRUE), 1)

  # Build a clean corridor metadata table. Do not start from the full
  # obj_space@meta.data, because it can already contain timepoint/cluster columns;
  # joining standardized global_df onto those would create timepoint.x/timepoint.y
  # and downstream count(timepoint) calls would fail.
  meta_space <- data.frame(
    cell = rownames(obj_space@meta.data),
    corridor_space = space_name,
    corridor_local_cluster = paste0(space_name, "_s", as.character(obj_space@meta.data[[corr_col]])),
    stringsAsFactors = FALSE
  ) |>
    bind_cols(as.data.frame(local_umap)[rownames(obj_space@meta.data), , drop = FALSE]) |>
    left_join(global_df[, c("cell", "cluster", "cluster_display", "timepoint", "timepoint_display", "timepoint_day", "UMAP_1", "UMAP_2")],
              by = "cell") |>
    left_join(anchor_meta[, c("cell", "parent_cluster", "local_cluster_original", "local_cluster")],
              by = "cell") |>
    mutate(
      anchor_role = dplyr::case_when(
        local_cluster == "C19_s0" ~ "start_C19_s0",
        local_cluster == "C10_s0" ~ "end_C10_s0",
        local_cluster == "C10_s2" ~ "end_C10_s2",
        TRUE ~ NA_character_
      )
    )

  required_meta_cols <- c(
    "cell", "corridor_space", "corridor_local_cluster",
    "cluster", "cluster_display", "timepoint", "timepoint_display", "timepoint_day",
    "UMAP_1", "UMAP_2", "corridor_UMAP_1", "corridor_UMAP_2"
  )
  missing_meta_cols <- setdiff(required_meta_cols, colnames(meta_space))
  if (length(missing_meta_cols) > 0) {
    stop("meta_space is missing required columns: ",
         paste(missing_meta_cols, collapse = ", "),
         call. = FALSE)
  }

  # Graph distances
  adj <- obj_space@graphs[[paste0(space_name, "_snn")]]
  adj <- adj[meta_space$cell, meta_space$cell]
  g <- graph_from_adjacency_matrix(adj, mode = "undirected", weighted = TRUE, diag = FALSE)
  V(g)$name <- rownames(adj)

  start_cells <- meta_space$cell[meta_space$anchor_role == "start_C19_s0"]
  end_s0_cells <- meta_space$cell[meta_space$anchor_role == "end_C10_s0"]
  end_s2_cells <- meta_space$cell[meta_space$anchor_role == "end_C10_s2"]

  if (length(start_cells) == 0 || length(end_s0_cells) == 0 || length(end_s2_cells) == 0) {
    stop("Missing anchors in ", space_name, ". Check selected clusters and relabeling.", call. = FALSE)
  }

  dist_start <- multi_source_graph_distance(g, start_cells, paste0(space_name, "_C19s0"))
  dist_s0 <- multi_source_graph_distance(g, end_s0_cells, paste0(space_name, "_C10s0"))
  dist_s2 <- multi_source_graph_distance(g, end_s2_cells, paste0(space_name, "_C10s2"))

  meta_space <- meta_space |>
    mutate(
      dist_to_C19_s0 = dist_start[cell],
      dist_to_C10_s0 = dist_s0[cell],
      dist_to_C10_s2 = dist_s2[cell],
      pseudotime_from_C19_s0 = safe_scale01(dist_to_C19_s0),
      corridor_score_C10_s0 = dist_to_C19_s0 + dist_to_C10_s0,
      corridor_score_C10_s2 = dist_to_C19_s0 + dist_to_C10_s2,
      terminal_bias_C10s0_minus_C10s2 = dist_to_C10_s0 - dist_to_C10_s2,
      terminal_preference = dplyr::case_when(
        terminal_bias_C10s0_minus_C10s2 < 0 ~ "closer_to_C10_s0",
        terminal_bias_C10s0_minus_C10s2 > 0 ~ "closer_to_C10_s2",
        TRUE ~ "equal"
      ),
      pseudotime_bin = cut(pseudotime_from_C19_s0,
                           breaks = seq(0, 1, length.out = n_pseudotime_bins + 1),
                           include.lowest = TRUE,
                           labels = paste0("B", seq_len(n_pseudotime_bins)))
    )

  # Cluster-level summary
  cluster_summary <- meta_space |>
    group_by(corridor_space, cluster, cluster_display) |>
    summarise(
      n_cells = n(),
      pct_space_cells = n() / nrow(meta_space) * 100,
      mean_pseudotime = mean(pseudotime_from_C19_s0, na.rm = TRUE),
      median_pseudotime = median(pseudotime_from_C19_s0, na.rm = TRUE),
      mean_dist_to_C19_s0 = mean(dist_to_C19_s0, na.rm = TRUE),
      mean_dist_to_C10_s0 = mean(dist_to_C10_s0, na.rm = TRUE),
      mean_dist_to_C10_s2 = mean(dist_to_C10_s2, na.rm = TRUE),
      pct_closer_to_C10_s0 = mean(terminal_preference == "closer_to_C10_s0", na.rm = TRUE) * 100,
      pct_closer_to_C10_s2 = mean(terminal_preference == "closer_to_C10_s2", na.rm = TRUE) * 100,
      .groups = "drop"
    ) |>
    arrange(mean_pseudotime)

  bin_cluster <- meta_space |>
    filter(!is.na(pseudotime_bin)) |>
    count(corridor_space, pseudotime_bin, cluster, cluster_display, name = "n_cells") |>
    group_by(corridor_space, pseudotime_bin) |>
    mutate(pct_bin = n_cells / sum(n_cells) * 100) |>
    ungroup()

  bin_time <- meta_space |>
    filter(!is.na(pseudotime_bin)) |>
    count(corridor_space, pseudotime_bin, timepoint, timepoint_display, name = "n_cells") |>
    group_by(corridor_space, pseudotime_bin) |>
    mutate(pct_bin = n_cells / sum(n_cells) * 100) |>
    ungroup()

  # Marker progression by pseudotime bin
  cell_index <- setNames(seq_len(ncol(expr)), colnames(expr))
  expr_meta <- meta_space |>
    filter(!is.na(pseudotime_bin), cell %in% colnames(expr)) |>
    mutate(cell_index = cell_index[cell])

  marker_rows <- list()
  k <- 1
  for (i in seq_len(nrow(feature_mapping))) {
    gene <- feature_mapping[i, ]
    for (bin in levels(meta_space$pseudotime_bin)) {
      idx <- which(expr_meta$pseudotime_bin == bin)
      if (!gene$available || length(idx) == 0) {
        marker_rows[[k]] <- data.frame(
          corridor_space = space_name,
          pseudotime_bin = bin,
          stage_group = gene$stage_group,
          stage_order = gene$stage_order,
          gene_order = gene$gene_order,
          display_symbol = gene$display_symbol,
          feature_used = ifelse(gene$available, gene$feature_used, NA_character_),
          n_cells = length(idx),
          mean_expression = NA_real_,
          pct_expressing = NA_real_,
          stringsAsFactors = FALSE
        )
      } else {
        vals <- as.numeric(expr[gene$feature_used, expr_meta$cell_index[idx], drop = TRUE])
        marker_rows[[k]] <- data.frame(
          corridor_space = space_name,
          pseudotime_bin = bin,
          stage_group = gene$stage_group,
          stage_order = gene$stage_order,
          gene_order = gene$gene_order,
          display_symbol = gene$display_symbol,
          feature_used = gene$feature_used,
          n_cells = length(idx),
          mean_expression = safe_mean(vals),
          pct_expressing = safe_pct(vals),
          stringsAsFactors = FALSE
        )
      }
      k <- k + 1
    }
  }

  marker_progression <- bind_rows(marker_rows) |>
    group_by(display_symbol) |>
    mutate(
      scaled_mean_expression = as.numeric(scale(mean_expression)),
      scaled_mean_expression = ifelse(is.nan(scaled_mean_expression), 0, scaled_mean_expression)
    ) |>
    ungroup()

  # Plots
  cluster_palette <- setNames(scales::hue_pal()(length(unique(meta_space$cluster_display))),
                              sort(unique(meta_space$cluster_display)))
  time_palette <- make_time_palette()

  p1 <- ggplot(meta_space, aes(corridor_UMAP_1, corridor_UMAP_2, color = cluster_display)) +
    geom_point(size = 0.10, alpha = 0.85) +
    scale_color_manual(values = cluster_palette) +
    coord_equal() +
    labs(title = paste0("Step 2 ", space_name, ": focused corridor by global cluster"),
         x = "corridor UMAP_1", y = "corridor UMAP_2", color = "cluster") +
    base_theme()

  p2 <- ggplot(meta_space, aes(corridor_UMAP_1, corridor_UMAP_2, color = pseudotime_from_C19_s0)) +
    geom_point(size = 0.10, alpha = 0.85) +
    scale_color_viridis_c(option = "magma", na.value = "grey85") +
    coord_equal() +
    labs(title = paste0("Graph distance from C19_s0 (", space_name, ")"),
         x = "corridor UMAP_1", y = "corridor UMAP_2", color = "scaled\ndistance") +
    base_theme()

  p3 <- ggplot(meta_space, aes(corridor_UMAP_1, corridor_UMAP_2, color = terminal_preference)) +
    geom_point(size = 0.10, alpha = 0.85) +
    scale_color_manual(values = c(closer_to_C10_s0 = "#7570B3",
                                  closer_to_C10_s2 = "#1B9E77",
                                  equal = "grey70")) +
    coord_equal() +
    labs(title = paste0("Terminal preference (", space_name, ")"),
         x = "corridor UMAP_1", y = "corridor UMAP_2", color = "preference") +
    base_theme()

  p4 <- bin_cluster |>
    mutate(pseudotime_bin = factor(pseudotime_bin, levels = paste0("B", seq_len(n_pseudotime_bins)))) |>
    ggplot(aes(x = pseudotime_bin, y = pct_bin, fill = cluster_display)) +
    geom_col(width = 0.78) +
    scale_fill_manual(values = cluster_palette) +
    labs(title = paste0("Cluster composition along pseudotime (", space_name, ")"),
         x = "pseudotime bin from C19_s0", y = "% cells per bin", fill = "cluster") +
    base_theme()

  p5 <- bin_time |>
    mutate(pseudotime_bin = factor(pseudotime_bin, levels = paste0("B", seq_len(n_pseudotime_bins))),
           timepoint = factor(timepoint, levels = timepoint_order)) |>
    ggplot(aes(x = pseudotime_bin, y = pct_bin, fill = timepoint)) +
    geom_col(width = 0.78) +
    scale_fill_manual(values = time_palette, labels = timepoint_labels, drop = FALSE) +
    labs(title = paste0("Time composition along pseudotime (", space_name, ")"),
         x = "pseudotime bin from C19_s0", y = "% cells per bin", fill = "time") +
    base_theme()

  marker_plot_df <- marker_progression |>
    filter(!is.na(mean_expression)) |>
    mutate(
      pseudotime_bin = factor(pseudotime_bin, levels = paste0("B", seq_len(n_pseudotime_bins))),
      display_symbol = factor(display_symbol, levels = rev(gene_levels)),
      stage_group = factor(stage_group, levels = stage_levels)
    )

  p6 <- ggplot(marker_plot_df,
               aes(x = pseudotime_bin, y = display_symbol,
                   size = pct_expressing,
                   color = scaled_mean_expression)) +
    geom_point(alpha = 0.92) +
    facet_grid(stage_group ~ ., scales = "free_y", space = "free_y") +
    scale_size_continuous(range = c(0.3, 4.8), limits = c(0, NA)) +
    scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
    labs(title = paste0("8-gene progression along pseudotime (", space_name, ")"),
         x = "pseudotime bin from C19_s0", y = NULL,
         size = "% expressing", color = "scaled mean\nexpression") +
    base_theme() +
    theme(strip.text.y = element_text(angle = 0, face = "bold"))

  save_plot(p1, paste0("Fig3_step2_", space_name, "_local_umap_by_cluster"), 5.2, 4.4)
  save_plot(p2, paste0("Fig3_step2_", space_name, "_local_umap_pseudotime_from_C19s0"), 5.2, 4.4)
  save_plot(p3, paste0("Fig3_step2_", space_name, "_local_umap_terminal_preference"), 5.2, 4.4)
  save_plot(p4, paste0("Fig3_step2_", space_name, "_cluster_composition_pseudotime_bins"), 6.2, 3.8)
  save_plot(p5, paste0("Fig3_step2_", space_name, "_time_composition_pseudotime_bins"), 6.2, 3.8)
  save_plot(p6, paste0("Fig3_step2_", space_name, "_8gene_marker_progression"), 6.2, 5.0)

  composite <- (p1 + p2 + p3) / (p4 + p5) / p6 +
    plot_layout(heights = c(1.0, 0.82, 1.15)) +
    plot_annotation(title = paste0("Figure 3 Step 2 diagnostic: ", space_name, " transition corridor"),
                    theme = theme(plot.title = element_text(face = "bold", size = 11, family = figure_font)))
  save_plot(composite, paste0("Fig3_step2_", space_name, "_diagnostic_composite"), 14.5, 12.0)

  list(
    cells = meta_space,
    cluster_summary = cluster_summary,
    bin_cluster = bin_cluster,
    bin_time = bin_time,
    marker_progression = marker_progression
  )
}

# -------------------------------------------------------------------------
# Run spaces
# -------------------------------------------------------------------------

results <- list()
for (nm in names(analysis_spaces)) {
  results[[nm]] <- run_corridor_space(nm, analysis_spaces[[nm]])
}

# -------------------------------------------------------------------------
# Save tables
# -------------------------------------------------------------------------

all_cells <- bind_rows(lapply(results, `[[`, "cells"))
all_cluster_summary <- bind_rows(lapply(results, `[[`, "cluster_summary"))
all_bin_cluster <- bind_rows(lapply(results, `[[`, "bin_cluster"))
all_bin_time <- bind_rows(lapply(results, `[[`, "bin_time"))
all_marker_progression <- bind_rows(lapply(results, `[[`, "marker_progression"))

write.csv(all_cells, file.path(out_table_dir, "Fig3_step2_cell_scores_all_spaces.csv"), row.names = FALSE)
write.csv(all_cluster_summary, file.path(out_table_dir, "Fig3_step2_cluster_summary_all_spaces.csv"), row.names = FALSE)
write.csv(all_bin_cluster, file.path(out_table_dir, "Fig3_step2_cluster_composition_by_pseudotime_bin.csv"), row.names = FALSE)
write.csv(all_bin_time, file.path(out_table_dir, "Fig3_step2_time_composition_by_pseudotime_bin.csv"), row.names = FALSE)
write.csv(all_marker_progression, file.path(out_table_dir, "Fig3_step2_8gene_marker_progression.csv"), row.names = FALSE)

run_summary <- data.frame(
  item = c(
    "input_object", "core_clusters", "sensitivity_clusters",
    "start_anchor", "terminal_anchor_1", "terminal_anchor_2",
    "corridor_resolution", "corridor_dims", "corridor_k",
    "guardrail", "v2_fix"
  ),
  value = c(
    rds_path,
    paste(display_cluster(analysis_spaces$core), collapse = ", "),
    paste(display_cluster(analysis_spaces$sensitivity), collapse = ", "),
    "C19_s0", "C10_s0", "C10_s2",
    corridor_resolution, paste(corridor_dims, collapse = ", "), corridor_k.param,
    "Candidate genes are not used for feature selection, PCA, UMAP, graph construction, clustering, or pseudotime; markers are post-hoc only.",
    "v2 builds meta_space from clean cell/local-cluster fields before joining standardized timepoint metadata, avoiding timepoint.x/timepoint.y suffix issues."
  )
)
write.csv(run_summary, file.path(out_table_dir, "Fig3_step2_run_summary.csv"), row.names = FALSE)

message2("Done.")
message2("Main tables:")
message2("  ", file.path(out_table_dir, "Fig3_step2_cluster_summary_all_spaces.csv"))
message2("  ", file.path(out_table_dir, "Fig3_step2_cell_scores_all_spaces.csv"))
message2("  ", file.path(out_table_dir, "Fig3_step2_8gene_marker_progression.csv"))
message2("Main figures:")
message2("  ", file.path(out_fig_dir, "Fig3_step2_core_diagnostic_composite.pdf"))
message2("  ", file.path(out_fig_dir, "Fig3_step2_sensitivity_diagnostic_composite.pdf"))
