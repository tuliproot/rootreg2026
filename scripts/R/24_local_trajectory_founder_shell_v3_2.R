#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(Matrix)
  library(igraph)
  library(AnnotationDbi)
  library(org.At.tair.db)
})


`%||%` <- function(a, b) {
  if (!is.null(a)) a else b
}

sanitize_numeric <- function(x) {
  if (!is.numeric(x)) return(x)
  x[!is.finite(x)] <- NA_real_
  x
}

is_plot_safe <- function(object, feature) {
  if (feature %in% rownames(object)) {
    vals <- tryCatch(
      as.numeric(GetAssayData(object, assay = DefaultAssay(object), layer = "data")[feature, ]),
      error = function(e) tryCatch(
        as.numeric(GetAssayData(object, assay = DefaultAssay(object), slot = "data")[feature, ]),
        error = function(e2) rep(NA_real_, ncol(object))
      )
    )
  } else if (feature %in% colnames(object@meta.data)) {
    vals <- object@meta.data[[feature]]
  } else {
    return(FALSE)
  }
  vals <- suppressWarnings(as.numeric(vals))
  vals <- vals[is.finite(vals)]
  length(vals) > 1 && length(unique(vals)) > 1
}


get_feature_values <- function(object, feature) {
  if (feature %in% rownames(object)) {
    vals <- tryCatch(
      as.numeric(GetAssayData(object, assay = DefaultAssay(object), layer = "data")[feature, ]),
      error = function(e) tryCatch(
        as.numeric(GetAssayData(object, assay = DefaultAssay(object), slot = "data")[feature, ]),
        error = function(e2) rep(NA_real_, ncol(object))
      )
    )
  } else if (feature %in% colnames(object@meta.data)) {
    vals <- suppressWarnings(as.numeric(object@meta.data[[feature]]))
  } else {
    vals <- rep(NA_real_, ncol(object))
  }
  vals[!is.finite(vals)] <- NA_real_
  vals
}

plot_umap_continuous_safe <- function(object, features, reduction, output_pdf, point_size = 0.2) {
  features <- features[vapply(features, function(f) is_plot_safe(object, f), logical(1))]
  if (length(features) == 0) {
    message("Skipping ", output_pdf, ": no safe features to plot.")
    return(invisible(NULL))
  }

  emb <- as.data.frame(Embeddings(object, reduction = reduction))
  colnames(emb)[1:2] <- c("UMAP_1", "UMAP_2")
  emb$cell <- rownames(emb)

  plot_list <- list()
  for (f in features) {
    df <- emb
    df$value <- get_feature_values(object, f)
    df <- df[is.finite(df$value), , drop = FALSE]
    if (nrow(df) < 2 || length(unique(df$value)) < 2) next

    # Cap extreme values for plotting only.
    q <- stats::quantile(df$value, c(0.01, 0.99), na.rm = TRUE)
    df$value_plot <- pmin(pmax(df$value, q[1]), q[2])

    p <- ggplot(df, aes(x = UMAP_1, y = UMAP_2, color = value_plot)) +
      geom_point(size = point_size) +
      theme_void(base_size = 11) +
      labs(title = f, color = "value") +
      scale_color_viridis_c(option = "magma", na.value = "grey90")
    plot_list[[f]] <- p
  }

  if (length(plot_list) == 0) {
    message("Skipping ", output_pdf, ": no finite/non-constant values after filtering.")
    return(invisible(NULL))
  }

  pdf(output_pdf, width = 6, height = 5)
  for (p in plot_list) {
    print(p)
  }
  dev.off()
}


# ------------------------------------------------------------------
# V3.2 Local trajectory analysis of founder-like and shell-like states
#
# Main goal:
#   Test whether the early root/callus-competence states connect toward:
#     (1) cl10_s2 / founder-like / U2-U3-U7-high states
#     (2) XTH9-high / epidermal-mechanical shell-like states
#
# Important principles:
#   - Candidate genes such as WUS, ATML1, MYB31, XTH9, LACS1 and FAR2 are
#     NOT used to construct PCA/UMAP/graph trajectory.
#   - They are only overlaid after the trajectory is built.
#   - scRNA-seq cannot prove a spatial shell. XTH9-high cells are interpreted
#     as candidate shell-like / mechanical-conflict cells requiring spatial
#     validation.
# ------------------------------------------------------------------

set.seed(123)

# ------------------------------------------------------------------
# Plot switches
# ------------------------------------------------------------------
# The trajectory, graph distances, pseudotime tables and summaries are generated
# regardless of these plotting switches. These only control post-hoc QC plots.
make_umap_qc_plots <- TRUE
make_score_overlay_plots <- TRUE
make_key_gene_overlay_plots <- TRUE
make_pseudotime_curve_plots <- TRUE

# Use safe ggplot-based overlays instead of Seurat FeaturePlot, because graph
# distances can contain non-finite values in disconnected components.
use_safe_umap_overlay <- TRUE

input_full_v31d <- "data/processed/AT_Shoot_rege_with_shell_mechanical_scores_v3_1d.rds"
input_v3 <- "data/processed/AT_Shoot_rege_with_V3_founder_scores.rds"
input_base <- "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"

input_rds <- if (file.exists(input_full_v31d)) {
  input_full_v31d
} else if (file.exists(input_v3)) {
  input_v3
} else {
  input_base
}

cl10_sub_rds <- "data/processed/AT_Shoot_rege_cl10_subclustered_v2_7.rds"
module_membership_file <- "outputs/tables/v3_1a_unbiased_local_module_gene_membership.csv"
shell_score_file <- "outputs/tables/v3_1d_shell_mechanical_category_scores_single_cell.csv"

out_tab <- "outputs/tables"
out_fig <- "outputs/figures"
out_proc <- "data/processed"

dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_proc, recursive = TRUE, showWarnings = FALSE)

message("Reading full object: ", input_rds)
obj_full <- readRDS(input_rds)

DefaultAssay(obj_full) <- "SCT"
Idents(obj_full) <- "seurat_clusters"

if (!"timepoint" %in% colnames(obj_full@meta.data)) {
  obj_full$timepoint <- obj_full@meta.data$origin
}
if (!"sample_id" %in% colnames(obj_full@meta.data)) {
  obj_full$sample_id <- obj_full@meta.data$orig.ident
}

# Add cl10 subcluster labels if needed/available.
if (!"cl10_subcluster" %in% colnames(obj_full@meta.data)) {
  obj_full$cl10_subcluster <- NA_character_
}
if (file.exists(cl10_sub_rds)) {
  message("Adding cl10 subcluster labels from: ", cl10_sub_rds)
  cl10_obj <- readRDS(cl10_sub_rds)
  if ("cl10_subcluster" %in% colnames(cl10_obj@meta.data)) {
    common <- intersect(colnames(obj_full), colnames(cl10_obj))
    obj_full$cl10_subcluster[match(common, colnames(obj_full))] <-
      cl10_obj$cl10_subcluster[match(common, colnames(cl10_obj))]
  }
}

# Add shell mechanical score if the score table exists and metadata lacks it.
if (file.exists(shell_score_file)) {
  shell_scores <- read.csv(shell_score_file, stringsAsFactors = FALSE)
  if ("cell" %in% colnames(shell_scores)) {
    common <- intersect(colnames(obj_full), shell_scores$cell)
    score_cols <- intersect(
      c("epidermal_identity", "cuticle_lipid_surface", "cell_wall_mechanical",
        "shoot_founder_reference", "root_competence_reference",
        "shell_mechanical_score", "shell_mechanical_top10pct",
        "shell_mechanical_top5pct"),
      colnames(shell_scores)
    )
    for (sc in score_cols) {
      obj_full@meta.data[[sc]] <- obj_full@meta.data[[sc]] %||% NA
      obj_full@meta.data[[sc]][match(common, colnames(obj_full))] <-
        shell_scores[[sc]][match(common, shell_scores$cell)]
    }
  }
}

# ------------------------------------------------------------------
# 1. Expanded local neighborhood
# ------------------------------------------------------------------
# Main founder path: cl4, cl0, cl3, cl2, cl17, cl10, cl11, cl21, cl5
# XTH9/shell candidates from V3.1d: cl23, cl19, cl20, cl7 plus cl2/cl0
focus_clusters <- c("4", "0", "3", "2", "17", "10", "11", "21", "5",
                    "19", "20", "23", "7")

message("Subsetting expanded local trajectory neighborhood: ",
        paste0("cl", focus_clusters, collapse = ", "))

obj <- subset(obj_full, subset = seurat_clusters %in% focus_clusters)

obj$global_cluster <- paste0("cl", as.character(obj$seurat_clusters))

# ------------------------------------------------------------------
# 2. Helper functions for gene mapping and expression overlay
# ------------------------------------------------------------------


get_assay_data <- function(object, assay = "SCT") {
  tryCatch(
    GetAssayData(object, assay = assay, layer = "data"),
    error = function(e) GetAssayData(object, assay = assay, slot = "data")
  )
}

map_symbol_to_feature <- function(symbols, object) {
  symbols <- unique(symbols)

  mapped_tair <- AnnotationDbi::mapIds(
    x = org.At.tair.db,
    keys = symbols,
    keytype = "SYMBOL",
    column = "TAIR",
    multiVals = "first"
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

  df <- data.frame(symbol = names(mapped_tair),
                   tair = unname(mapped_tair),
                   stringsAsFactors = FALSE) |>
    dplyr::left_join(manual_map, by = "symbol") |>
    dplyr::mutate(tair_final = dplyr::if_else(!is.na(tair), tair, tair_manual))

  features <- rownames(object)

  df <- df |>
    dplyr::mutate(
      feature_used = dplyr::case_when(
        symbol %in% features ~ symbol,
        tair_final %in% features ~ tair_final,
        TRUE ~ NA_character_
      ),
      available = !is.na(feature_used)
    )

  df
}

# Curated post-hoc marker panels for QC overlays.
# These genes are NOT used for PCA/UMAP/graph construction.
founder_shoot_symbols <- c("WUS", "CUC2", "CUC3", "ARR12")
root_competence_symbols <- c("WOX11", "WOX5", "PLT7")
shell_epidermal_symbols <- c("XTH9", "ATML1", "PDF2", "FDH", "ALE2", "ACR4")
lipid_cuticle_symbols <- c("LACS1", "FAR2", "ABCG11", "ABCG12")
myb31_symbols <- c("MYB31")

key_symbols <- unique(c(
  founder_shoot_symbols,
  root_competence_symbols,
  shell_epidermal_symbols,
  lipid_cuticle_symbols,
  myb31_symbols
))

key_map <- map_symbol_to_feature(key_symbols, obj)
write.csv(key_map,
          file.path(out_tab, "v3_2_key_gene_feature_mapping.csv"),
          row.names = FALSE)

expr <- get_assay_data(obj, assay = "SCT")

for (i in seq_len(nrow(key_map))) {
  sym <- key_map$symbol[i]
  feat <- key_map$feature_used[i]
  if (!is.na(feat) && feat %in% rownames(expr)) {
    obj@meta.data[[paste0(sym, "_expr")]] <- as.numeric(expr[feat, ])
    obj@meta.data[[paste0(sym, "_pos")]] <- as.numeric(expr[feat, ]) > 0
  }
}

# ------------------------------------------------------------------
# 3. Recompute unbiased local module scores from V3.1a modules
# ------------------------------------------------------------------
if (file.exists(module_membership_file)) {
  message("Scoring V3.1a unbiased modules on expanded local neighborhood.")
  module_membership <- read.csv(module_membership_file, stringsAsFactors = FALSE)

  if (all(c("gene", "module") %in% colnames(module_membership))) {
    for (m in sort(unique(module_membership$module))) {
      genes_m <- module_membership$gene[module_membership$module == m]
      genes_m <- intersect(genes_m, rownames(expr))
      score_name <- paste0("module_", m, "_score")
      if (length(genes_m) >= 5) {
        obj@meta.data[[score_name]] <- Matrix::colMeans(expr[genes_m, , drop = FALSE])
      } else {
        obj@meta.data[[score_name]] <- NA_real_
      }
    }
  }
}

# ------------------------------------------------------------------
# 4. Build local PCA/UMAP/graph without candidate genes
# ------------------------------------------------------------------

candidate_exclude_symbols <- c(
  key_symbols,
  "STM", "CLV3", "CUC1", "ESR1", "DRN",
  "LACS2", "LACS4", "LACS9", "FAR3", "WSD1",
  "CER1", "CER2", "CER3", "CER4", "CER5", "CER6", "CER10",
  "KCS1", "KCS2", "KCS6", "KCS10", "KCR1", "PAS2", "ECR", "HCD1",
  "XTH4", "XTH17", "XTH18", "XTH19", "XTH20",
  "XTH21", "XTH22", "XTH23", "XTH24", "XTH26", "XTH27",
  "EXPA1", "EXPA8", "EXPA10", "EXPA15",
  "PME3", "PME31", "PMEI1", "PMEI2"
)

exclude_map <- map_symbol_to_feature(candidate_exclude_symbols, obj)
exclude_features <- unique(na.omit(c(exclude_map$symbol,
                                     exclude_map$tair_final,
                                     exclude_map$feature_used)))

features_pca <- VariableFeatures(obj)
if (length(features_pca) < 1000) {
  message("VariableFeatures are limited; using existing object variable features or all features fallback.")
  features_pca <- rownames(obj)
}

features_pca <- setdiff(features_pca, exclude_features)
features_pca <- intersect(features_pca, rownames(obj))
features_pca <- head(features_pca, 3000)

message("Number of PCA features after excluding post-hoc candidates: ",
        length(features_pca))

obj <- ScaleData(obj, features = features_pca, verbose = FALSE)
obj <- RunPCA(obj, features = features_pca, npcs = 30,
              reduction.name = "pca_v3_2", verbose = FALSE)
obj <- RunUMAP(obj, reduction = "pca_v3_2", dims = 1:30,
               reduction.name = "umap_v3_2",
               reduction.key = "UMAPV32_", verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "pca_v3_2", dims = 1:30,
                     graph.name = c("v3_2_nn", "v3_2_snn"),
                     verbose = FALSE)
obj <- FindClusters(obj, graph.name = "v3_2_snn",
                    resolution = 0.4,
                    cluster.name = "v3_2_local_cluster",
                    verbose = FALSE)

# ------------------------------------------------------------------
# 5. Graph pseudotime from early callus/root-competence state
# ------------------------------------------------------------------

snn <- obj@graphs[["v3_2_snn"]]
diag(snn) <- 0

g <- igraph::graph_from_adjacency_matrix(
  snn,
  mode = "undirected",
  weighted = TRUE,
  diag = FALSE
)

# Use inverse SNN weight as graph distance.
E(g)$distance <- 1 / (E(g)$weight + 1e-6)

all_cells <- colnames(obj)
vertex_names <- V(g)$name

sample_cells <- function(cells, max_n = 150) {
  cells <- intersect(cells, vertex_names)
  if (length(cells) > max_n) {
    sample(cells, max_n)
  } else {
    cells
  }
}

meta <- obj@meta.data
meta$cell <- rownames(meta)

root_cells <- rownames(meta)[
  meta$seurat_clusters %in% c("4") |
    (!is.na(meta$timepoint) & meta$timepoint %in% c("D4-root", "D4", "d4"))
]

# Prefer cl4 D4 cells if available.
root_cells_strict <- rownames(meta)[
  meta$seurat_clusters %in% c("4") &
    (!is.na(meta$timepoint) & meta$timepoint %in% c("D4-root", "D4", "d4"))
]
if (length(root_cells_strict) >= 20) {
  root_cells <- root_cells_strict
}

root_cells <- sample_cells(root_cells, max_n = 150)

if (length(root_cells) < 5) {
  stop("Too few root cells for pseudotime. Check cl4/D4 labels.")
}

# Founder-like terminal cells.
target_progenitor <- character(0)

if ("cl10_subcluster" %in% colnames(meta)) {
  target_progenitor <- c(
    target_progenitor,
    rownames(meta)[!is.na(meta$cl10_subcluster) & meta$cl10_subcluster == "cl10_s2"]
  )
}

if ("shoot_founder_score" %in% colnames(meta)) {
  q_founder <- quantile(meta$shoot_founder_score, 0.90, na.rm = TRUE)
  target_progenitor <- c(target_progenitor,
                         rownames(meta)[meta$shoot_founder_score >= q_founder])
}

# Add sparse marker context, but only for defining terminal overlay, not graph construction.
for (flag in c("WUS_pos", "ATML1_pos", "LACS1_pos", "FAR2_pos")) {
  if (flag %in% colnames(meta)) {
    target_progenitor <- c(target_progenitor, rownames(meta)[meta[[flag]] %in% TRUE])
  }
}

target_progenitor <- unique(target_progenitor)
target_progenitor <- sample_cells(target_progenitor, max_n = 150)

# Shell-like terminal cells.
target_shell <- character(0)

if ("shell_mechanical_top5pct" %in% colnames(meta)) {
  target_shell <- c(target_shell, rownames(meta)[meta$shell_mechanical_top5pct %in% TRUE])
}
if ("XTH9_pos" %in% colnames(meta)) {
  target_shell <- c(target_shell, rownames(meta)[meta$XTH9_pos %in% TRUE])
}
# Also allow high-XTH9 clusters as shell candidate neighborhoods.
target_shell <- c(target_shell, rownames(meta)[meta$seurat_clusters %in% c("23", "19", "20")])

target_shell <- unique(target_shell)
target_shell <- sample_cells(target_shell, max_n = 150)

if (length(target_progenitor) < 5) {
  warning("Few progenitor-like target cells were detected.")
}
if (length(target_shell) < 5) {
  warning("Few shell-like target cells were detected.")
}

min_graph_dist <- function(graph, from_cells, to_cells_all) {
  from_cells <- intersect(from_cells, V(graph)$name)
  to_cells_all <- intersect(to_cells_all, V(graph)$name)

  if (length(from_cells) == 0 || length(to_cells_all) == 0) {
    return(rep(NA_real_, length(to_cells_all)))
  }

  dmat <- igraph::distances(
    graph,
    v = from_cells,
    to = to_cells_all,
    weights = E(graph)$distance
  )

  apply(dmat, 2, min, na.rm = TRUE)
}

message("Computing graph distances from root/progenitor/shell target cells.")

dist_root <- min_graph_dist(g, root_cells, all_cells)
dist_progenitor <- min_graph_dist(g, target_progenitor, all_cells)
dist_shell <- min_graph_dist(g, target_shell, all_cells)

names(dist_root) <- all_cells
names(dist_progenitor) <- all_cells
names(dist_shell) <- all_cells

# Normalize pseudotime among finite values.
pt <- dist_root
finite_pt <- is.finite(pt)
pt_norm <- rep(NA_real_, length(pt))
names(pt_norm) <- names(pt)

if (sum(finite_pt) > 10) {
  pt_norm[finite_pt] <-
    (pt[finite_pt] - min(pt[finite_pt], na.rm = TRUE)) /
    (max(pt[finite_pt], na.rm = TRUE) - min(pt[finite_pt], na.rm = TRUE))
}

obj$pseudotime_root_v3_2 <- sanitize_numeric(pt_norm[colnames(obj)])
obj$dist_to_progenitor_v3_2 <- sanitize_numeric(dist_progenitor[colnames(obj)])
obj$dist_to_shell_v3_2 <- sanitize_numeric(dist_shell[colnames(obj)])
obj$terminal_bias_v3_2 <- sanitize_numeric(obj$dist_to_shell_v3_2 - obj$dist_to_progenitor_v3_2)
# Positive terminal_bias means closer to progenitor than shell.

# Create capped versions for plotting only, because raw graph distances can have
# very long tails or disconnected components.
cap_numeric <- function(x, q = 0.99) {
  x <- sanitize_numeric(x)
  if (sum(is.finite(x)) < 2) return(x)
  cap <- as.numeric(stats::quantile(x, q, na.rm = TRUE))
  x[x > cap] <- cap
  x
}

obj$dist_to_progenitor_v3_2_plot <- cap_numeric(obj$dist_to_progenitor_v3_2)
obj$dist_to_shell_v3_2_plot <- cap_numeric(obj$dist_to_shell_v3_2)
obj$terminal_bias_v3_2_plot <- cap_numeric(obj$terminal_bias_v3_2)

obj$target_progenitor_v3_2 <- colnames(obj) %in% target_progenitor
obj$target_shell_v3_2 <- colnames(obj) %in% target_shell
obj$root_seed_v3_2 <- colnames(obj) %in% root_cells

# ------------------------------------------------------------------
# 6. Summaries along pseudotime
# ------------------------------------------------------------------

traj_meta <- obj@meta.data
traj_meta$cell <- rownames(traj_meta)
traj_meta$global_cluster <- paste0("cl", as.character(traj_meta$seurat_clusters))

score_cols <- grep(
  "^(module_U.*_score|root_competence_score|shoot_founder_score|root_to_shoot_switch_score|shell_mechanical_score|epidermal_identity|cuticle_lipid_surface|cell_wall_mechanical)$",
  colnames(traj_meta),
  value = TRUE
)

gene_expr_cols <- grep("_(expr)$", colnames(traj_meta), value = TRUE)

traj_out_cols <- c(
  "cell", "global_cluster", "timepoint", "sample_id",
  "v3_2_local_cluster", "pseudotime_root_v3_2",
  "dist_to_progenitor_v3_2", "dist_to_shell_v3_2",
  "terminal_bias_v3_2", "target_progenitor_v3_2", "target_shell_v3_2",
  "root_seed_v3_2",
  "cl10_subcluster", "founder_high_switch_positive",
  score_cols, gene_expr_cols
)

traj_out_cols <- intersect(traj_out_cols, colnames(traj_meta))

write.csv(traj_meta[, traj_out_cols, drop = FALSE],
          file.path(out_tab, "v3_2_local_trajectory_cell_metadata.csv"),
          row.names = FALSE)

# Pseudotime bins
traj_meta$pt_bin <- cut(
  traj_meta$pseudotime_root_v3_2,
  breaks = seq(0, 1, length.out = 21),
  include.lowest = TRUE,
  labels = paste0("B", sprintf("%02d", 1:20))
)

score_long <- traj_meta |>
  dplyr::filter(!is.na(pt_bin)) |>
  dplyr::select(cell, pt_bin, global_cluster, dplyr::all_of(score_cols)) |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(score_cols),
    names_to = "score_name",
    values_to = "score"
  ) |>
  dplyr::group_by(pt_bin, score_name) |>
  dplyr::summarise(
    mean_score = mean(score, na.rm = TRUE),
    median_score = median(score, na.rm = TRUE),
    n_cells = dplyr::n(),
    .groups = "drop"
  )

write.csv(score_long,
          file.path(out_tab, "v3_2_pseudotime_binned_scores.csv"),
          row.names = FALSE)

gene_long <- traj_meta |>
  dplyr::filter(!is.na(pt_bin)) |>
  dplyr::select(cell, pt_bin, global_cluster, dplyr::all_of(gene_expr_cols)) |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(gene_expr_cols),
    names_to = "gene_expr",
    values_to = "expression"
  ) |>
  dplyr::mutate(symbol = sub("_expr$", "", gene_expr)) |>
  dplyr::group_by(pt_bin, symbol) |>
  dplyr::summarise(
    mean_expression = mean(expression, na.rm = TRUE),
    pct_expressing = mean(expression > 0, na.rm = TRUE) * 100,
    n_cells = dplyr::n(),
    .groups = "drop"
  )

write.csv(gene_long,
          file.path(out_tab, "v3_2_pseudotime_binned_gene_expression.csv"),
          row.names = FALSE)

cluster_summary <- traj_meta |>
  dplyr::group_by(global_cluster, timepoint) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    mean_pseudotime = mean(pseudotime_root_v3_2, na.rm = TRUE),
    median_pseudotime = median(pseudotime_root_v3_2, na.rm = TRUE),
    mean_dist_to_progenitor = mean(dist_to_progenitor_v3_2, na.rm = TRUE),
    mean_dist_to_shell = mean(dist_to_shell_v3_2, na.rm = TRUE),
    mean_terminal_bias = mean(terminal_bias_v3_2, na.rm = TRUE),
    pct_target_progenitor = mean(target_progenitor_v3_2, na.rm = TRUE) * 100,
    pct_target_shell = mean(target_shell_v3_2, na.rm = TRUE) * 100,
    .groups = "drop"
  )

write.csv(cluster_summary,
          file.path(out_tab, "v3_2_pseudotime_cluster_timepoint_summary.csv"),
          row.names = FALSE)

terminal_summary <- traj_meta |>
  dplyr::group_by(global_cluster) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    mean_pseudotime = mean(pseudotime_root_v3_2, na.rm = TRUE),
    mean_dist_to_progenitor = mean(dist_to_progenitor_v3_2, na.rm = TRUE),
    mean_dist_to_shell = mean(dist_to_shell_v3_2, na.rm = TRUE),
    mean_terminal_bias = mean(terminal_bias_v3_2, na.rm = TRUE),
    pct_target_progenitor = mean(target_progenitor_v3_2, na.rm = TRUE) * 100,
    pct_target_shell = mean(target_shell_v3_2, na.rm = TRUE) * 100,
    pct_XTH9_pos = if ("XTH9_pos" %in% colnames(traj_meta)) mean(XTH9_pos, na.rm = TRUE) * 100 else NA_real_,
    pct_WUS_pos = if ("WUS_pos" %in% colnames(traj_meta)) mean(WUS_pos, na.rm = TRUE) * 100 else NA_real_,
    pct_ATML1_pos = if ("ATML1_pos" %in% colnames(traj_meta)) mean(ATML1_pos, na.rm = TRUE) * 100 else NA_real_,
    .groups = "drop"
  ) |>
  dplyr::arrange(mean_pseudotime)

write.csv(terminal_summary,
          file.path(out_tab, "v3_2_branch_terminal_distance_summary.csv"),
          row.names = FALSE)

if ("cl10_subcluster" %in% colnames(traj_meta)) {
  cl10_summary <- traj_meta |>
    dplyr::filter(!is.na(cl10_subcluster)) |>
    dplyr::group_by(cl10_subcluster) |>
    dplyr::summarise(
      n_cells = dplyr::n(),
      mean_pseudotime = mean(pseudotime_root_v3_2, na.rm = TRUE),
      mean_dist_to_progenitor = mean(dist_to_progenitor_v3_2, na.rm = TRUE),
      mean_dist_to_shell = mean(dist_to_shell_v3_2, na.rm = TRUE),
      mean_terminal_bias = mean(terminal_bias_v3_2, na.rm = TRUE),
      pct_target_progenitor = mean(target_progenitor_v3_2, na.rm = TRUE) * 100,
      pct_target_shell = mean(target_shell_v3_2, na.rm = TRUE) * 100,
      pct_XTH9_pos = if ("XTH9_pos" %in% colnames(traj_meta)) mean(XTH9_pos, na.rm = TRUE) * 100 else NA_real_,
      pct_WUS_pos = if ("WUS_pos" %in% colnames(traj_meta)) mean(WUS_pos, na.rm = TRUE) * 100 else NA_real_,
      pct_ATML1_pos = if ("ATML1_pos" %in% colnames(traj_meta)) mean(ATML1_pos, na.rm = TRUE) * 100 else NA_real_,
      .groups = "drop"
    )

  write.csv(cl10_summary,
            file.path(out_tab, "v3_2_cl10_subcluster_trajectory_summary.csv"),
            row.names = FALSE)
}

# ------------------------------------------------------------------
# 7. Figures
# ------------------------------------------------------------------

# UMAP metadata overlays
if (make_umap_qc_plots) {
  pdf(file.path(out_fig, "v3_2_local_umap_by_cluster_timepoint_targets.pdf"),
      width = 12, height = 10)
  print(DimPlot(obj, reduction = "umap_v3_2", group.by = "global_cluster",
                label = TRUE, repel = TRUE) +
          ggtitle("V3.2 expanded local trajectory neighborhood by global cluster"))
  print(DimPlot(obj, reduction = "umap_v3_2", group.by = "timepoint") +
          ggtitle("V3.2 expanded local trajectory neighborhood by timepoint"))
  print(DimPlot(obj, reduction = "umap_v3_2", group.by = "v3_2_local_cluster",
                label = TRUE, repel = TRUE) +
          ggtitle("V3.2 local graph clusters"))
  print(DimPlot(obj, reduction = "umap_v3_2", group.by = "target_progenitor_v3_2") +
          ggtitle("V3.2 progenitor-like target cells"))
  print(DimPlot(obj, reduction = "umap_v3_2", group.by = "target_shell_v3_2") +
          ggtitle("V3.2 XTH9/shell-like target cells"))
  dev.off()
}

# FeaturePlot for pseudotime and distances
feature_meta <- c(
  "pseudotime_root_v3_2", "terminal_bias_v3_2_plot",
  "dist_to_progenitor_v3_2_plot", "dist_to_shell_v3_2_plot",
  "root_competence_score", "shoot_founder_score",
  "shell_mechanical_score",
  "module_U2_score", "module_U3_score", "module_U7_score",
  "module_U5_score", "module_U6_score"
)
feature_meta <- intersect(feature_meta, colnames(obj@meta.data))
feature_meta <- feature_meta[vapply(feature_meta, function(f) is_plot_safe(obj, f), logical(1))]

if (make_score_overlay_plots && use_safe_umap_overlay) {
  plot_umap_continuous_safe(
    object = obj,
    features = feature_meta,
    reduction = "umap_v3_2",
    output_pdf = file.path(out_fig, "v3_2_local_umap_pseudotime_scores.pdf")
  )
}

# Curated key gene overlay plots
plot_key_panel <- function(symbols, panel_name) {
  if (!make_key_gene_overlay_plots || !use_safe_umap_overlay) return(invisible(NULL))

  features_panel <- key_map |>
    dplyr::filter(available, symbol %in% symbols) |>
    dplyr::pull(feature_used) |>
    unique()

  features_panel <- intersect(features_panel, rownames(obj))
  features_panel <- features_panel[vapply(features_panel, function(f) is_plot_safe(obj, f), logical(1))]

  plot_umap_continuous_safe(
    object = obj,
    features = features_panel,
    reduction = "umap_v3_2",
    output_pdf = file.path(out_fig, paste0("v3_2_local_umap_", panel_name, "_gene_expression.pdf"))
  )
}

plot_key_panel(founder_shoot_symbols, "founder_shoot")
plot_key_panel(root_competence_symbols, "root_competence")
plot_key_panel(shell_epidermal_symbols, "shell_epidermal")
plot_key_panel(lipid_cuticle_symbols, "lipid_cuticle")
plot_key_panel(myb31_symbols, "MYB31")

# Pseudotime score curves
if (make_pseudotime_curve_plots && nrow(score_long) > 0) {
  keep_scores <- c(
    "root_competence_score", "shoot_founder_score", "root_to_shoot_switch_score",
    "shell_mechanical_score", "epidermal_identity", "cuticle_lipid_surface",
    "cell_wall_mechanical", "module_U2_score", "module_U3_score", "module_U7_score",
    "module_U5_score", "module_U6_score"
  )
  plot_scores <- score_long |>
    dplyr::filter(score_name %in% keep_scores) |>
    dplyr::mutate(pt_bin_num = as.numeric(sub("^B", "", pt_bin)))

  p_scores <- ggplot(plot_scores,
                     aes(x = pt_bin_num, y = mean_score,
                         color = score_name, group = score_name)) +
    geom_line(linewidth = 1) +
    geom_point(size = 1.5) +
    theme_bw(base_size = 12) +
    labs(title = "V3.2 module and state scores along graph pseudotime",
         subtitle = "Trajectory built without post-hoc candidate genes",
         x = "Pseudotime bin",
         y = "Mean score",
         color = "Score") +
    theme(legend.position = "right")

  ggsave(file.path(out_fig, "v3_2_scores_along_pseudotime.pdf"),
         p_scores, width = 12, height = 6)
}

# Key genes along pseudotime
if (make_pseudotime_curve_plots && nrow(gene_long) > 0) {
  keep_genes <- c("XTH9", "WUS", "ATML1", "MYB31", "LACS1", "FAR2",
                  "CUC2", "CUC3", "PDF2", "FDH", "ALE2", "ACR4",
                  "ABCG11", "ABCG12", "WOX11", "WOX5", "PLT7", "ARR12")

  plot_genes <- gene_long |>
    dplyr::filter(symbol %in% keep_genes) |>
    dplyr::mutate(pt_bin_num = as.numeric(sub("^B", "", pt_bin)))

  p_genes <- ggplot(plot_genes,
                    aes(x = pt_bin_num, y = pct_expressing,
                        color = symbol, group = symbol)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.3) +
    theme_bw(base_size = 12) +
    labs(title = "V3.2 candidate gene positivity along graph pseudotime",
         subtitle = "Expression overlay only; not used for trajectory construction",
         x = "Pseudotime bin",
         y = "% expressing",
         color = "Gene") +
    theme(legend.position = "right")

  ggsave(file.path(out_fig, "v3_2_key_gene_positivity_along_pseudotime.pdf"),
         p_genes, width = 12, height = 6)
}

# Heatmap of selected scores along pseudotime
if (exists("plot_scores") && nrow(plot_scores) > 0) {
  heat_df <- plot_scores |>
    dplyr::select(score_name, pt_bin_num, mean_score) |>
    tidyr::pivot_wider(names_from = pt_bin_num, values_from = mean_score, values_fill = 0)

  mat <- as.data.frame(heat_df)
  rownames(mat) <- mat$score_name
  mat$score_name <- NULL
  mat <- as.matrix(mat)
  mat_z <- t(scale(t(mat)))
  mat_z[is.na(mat_z)] <- 0

  pdf(file.path(out_fig, "v3_2_score_heatmap_along_pseudotime.pdf"),
      width = 10, height = 6)
  pheatmap(mat_z,
           cluster_rows = TRUE,
           cluster_cols = FALSE,
           main = "V3.2 state/module scores along pseudotime")
  dev.off()
}

saveRDS(obj, file.path(out_proc, "AT_Shoot_rege_V3_2_local_trajectory_founder_shell.rds"))

message("Done.")
message("Main outputs:")
message("  outputs/tables/v3_2_local_trajectory_cell_metadata.csv")
message("  outputs/tables/v3_2_pseudotime_binned_scores.csv")
message("  outputs/tables/v3_2_pseudotime_binned_gene_expression.csv")
message("  outputs/tables/v3_2_branch_terminal_distance_summary.csv")
message("  outputs/tables/v3_2_cl10_subcluster_trajectory_summary.csv")
message("Figures:")
message("  outputs/figures/v3_2_local_umap_by_cluster_timepoint_targets.pdf")
message("  outputs/figures/v3_2_local_umap_pseudotime_scores.pdf")
message("  outputs/figures/v3_2_local_umap_founder_shoot_gene_expression.pdf")
message("  outputs/figures/v3_2_local_umap_root_competence_gene_expression.pdf")
message("  outputs/figures/v3_2_local_umap_shell_epidermal_gene_expression.pdf")
message("  outputs/figures/v3_2_local_umap_lipid_cuticle_gene_expression.pdf")
message("  outputs/figures/v3_2_scores_along_pseudotime.pdf")
message("  outputs/figures/v3_2_key_gene_positivity_along_pseudotime.pdf")
