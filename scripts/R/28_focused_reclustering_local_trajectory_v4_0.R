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

# ------------------------------------------------------------------
# V4.0 Focused reclustering and local trajectory reconstruction
#
# Purpose:
#   Rebuild local manifolds from shortlisted regeneration-relevant clusters.
#   Candidate genes are excluded from PCA/UMAP/clustering/graph construction
#   and are overlaid only after the local geometry is built.
#
# Analyses:
#   founder_core          cl4, cl0, cl3, cl10, cl17, cl11, cl21, cl5
#   founder_with_cl2      founder_core plus cl2 sensitivity analysis
#   shell_core            cl4, cl0, cl19, cl20, cl23, cl7, cl2
#   combined_bifurcation  union of founder and shell shortlisted clusters
# ------------------------------------------------------------------

set.seed(123)

# --------------------------- user switches ---------------------------
run_founder_core <- TRUE
run_founder_with_cl2 <- TRUE
run_shell_core <- TRUE
run_combined_bifurcation <- TRUE

make_umap_qc_plots <- TRUE
make_overlay_plots <- TRUE
make_pseudotime_curve_plots <- TRUE
make_heatmaps <- TRUE

# Local marker detection is optional and slow; keep FALSE first.
run_local_cluster_markers <- FALSE

# --------------------------- inputs ---------------------------
input_candidates <- c(
  "data/processed/AT_Shoot_rege_V3_5_figure_ready_scored.rds",
  "data/processed/AT_Shoot_rege_V3_4_branch_signature_scored.rds",
  "data/processed/AT_Shoot_rege_with_shell_mechanical_scores_v3_1d.rds",
  "data/processed/AT_Shoot_rege_with_V3_founder_scores.rds",
  "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"
)
input_rds <- input_candidates[file.exists(input_candidates)][1]

cl10_sub_rds <- "data/processed/AT_Shoot_rege_cl10_subclustered_v2_7.rds"
signature_top50_file <- "outputs/tables/v3_4_branch_signature_top50_genes.csv"
module_membership_file <- "outputs/tables/v3_1a_unbiased_local_module_gene_membership.csv"
shell_score_file <- "outputs/tables/v3_1d_shell_mechanical_category_scores_single_cell.csv"

out_tab <- "outputs/tables"
out_fig <- "outputs/figures"
out_proc <- "data/processed"

dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_proc, recursive = TRUE, showWarnings = FALSE)

# --------------------------- helpers ---------------------------
sanitize_numeric <- function(x) {
  if (!is.numeric(x)) return(x)
  x[!is.finite(x)] <- NA_real_
  x
}

cap_numeric <- function(x, q = 0.99) {
  x <- sanitize_numeric(x)
  if (sum(is.finite(x)) < 2) return(x)
  cap <- as.numeric(stats::quantile(x, q, na.rm = TRUE))
  x[x > cap] <- cap
  x
}

normalize_01 <- function(x) {
  x <- sanitize_numeric(x)
  ok <- is.finite(x)
  out <- rep(NA_real_, length(x))
  names(out) <- names(x)
  if (sum(ok) > 10 && max(x[ok], na.rm = TRUE) > min(x[ok], na.rm = TRUE)) {
    out[ok] <- (x[ok] - min(x[ok], na.rm = TRUE)) /
      (max(x[ok], na.rm = TRUE) - min(x[ok], na.rm = TRUE))
  }
  out
}

get_assay_data <- function(object, assay = "SCT") {
  tryCatch(
    GetAssayData(object, assay = assay, layer = "data"),
    error = function(e) GetAssayData(object, assay = assay, slot = "data")
  )
}

sample_cells <- function(cells, universe, max_n = 150) {
  cells <- intersect(cells, universe)
  if (length(cells) > max_n) sample(cells, max_n) else cells
}

min_graph_dist <- function(graph, from_cells, to_cells_all) {
  from_cells <- intersect(from_cells, V(graph)$name)
  to_cells_all <- intersect(to_cells_all, V(graph)$name)

  if (length(from_cells) == 0 || length(to_cells_all) == 0) {
    out <- rep(NA_real_, length(to_cells_all))
    names(out) <- to_cells_all
    return(out)
  }

  dmat <- igraph::distances(
    graph,
    v = from_cells,
    to = to_cells_all,
    weights = E(graph)$distance
  )

  out <- apply(dmat, 2, min, na.rm = TRUE)
  out[!is.finite(out)] <- NA_real_
  out
}

make_reduction_key <- function(branch_name, suffix) {
  key <- gsub("[^A-Za-z0-9]", "", toupper(branch_name))
  paste0(key, suffix, "_")
}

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
      "ATML1", "PDF2", "MYB31", "XTH9",
      "WUS", "STM", "CLV3", "CUC1", "CUC2", "CUC3",
      "WOX11", "WOX5", "PLT1", "PLT2", "PLT3", "PLT5", "PLT7",
      "ARR1", "ARR10", "ARR12",
      "LACS1", "LACS2", "LACS4", "LACS9",
      "FAR2", "FAR3", "FDH",
      "ABCG11", "ABCG12",
      "ALE2", "ACR4"
    ),
    tair_manual = c(
      "AT4G21750", "AT4G04890", "AT1G74650", "AT4G03210",
      "AT2G17950", "AT1G62360", "AT2G27250", "AT3G15170", "AT5G53950", "AT1G76420",
      "AT3G03660", "AT3G11260", "AT3G20840", "AT1G51190", "AT5G10510", "AT5G57390", "AT5G65510",
      "AT3G16857", "AT4G31920", "AT2G25180",
      "AT2G47240", "AT1G49430", "AT4G23850", "AT1G77590",
      "AT3G11980", "AT1G08650", "AT2G26250",
      "AT1G17840", "AT1G51500",
      "AT1G62340", "AT3G59420"
    ),
    stringsAsFactors = FALSE
  )

  df <- data.frame(
    symbol = names(mapped_tair),
    tair = unname(mapped_tair),
    stringsAsFactors = FALSE
  ) |>
    dplyr::left_join(manual_map, by = "symbol") |>
    dplyr::mutate(tair_final = dplyr::if_else(!is.na(tair), tair, tair_manual))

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

is_plot_safe <- function(vals) {
  vals <- suppressWarnings(as.numeric(vals))
  vals <- vals[is.finite(vals)]
  length(vals) > 1 && length(unique(vals)) > 1
}

plot_safe_umap_pdf <- function(object, features, reduction, output_pdf,
                               point_size = 0.18) {
  if (!reduction %in% names(object@reductions)) {
    message("Skipping overlay plot; missing reduction: ", reduction)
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

# --------------------------- read object ---------------------------
if (is.na(input_rds) || !file.exists(input_rds)) stop("Could not find input object.")

message("Reading object: ", input_rds)
obj_full <- readRDS(input_rds)
DefaultAssay(obj_full) <- "SCT"
Idents(obj_full) <- "seurat_clusters"

if (!"timepoint" %in% colnames(obj_full@meta.data)) obj_full$timepoint <- obj_full@meta.data$origin
if (!"sample_id" %in% colnames(obj_full@meta.data)) obj_full$sample_id <- obj_full@meta.data$orig.ident
if (!"global_cluster" %in% colnames(obj_full@meta.data)) obj_full$global_cluster <- paste0("cl", as.character(obj_full$seurat_clusters))

if (!"cl10_subcluster" %in% colnames(obj_full@meta.data)) obj_full$cl10_subcluster <- NA_character_
if (file.exists(cl10_sub_rds)) {
  message("Adding cl10 subcluster labels from: ", cl10_sub_rds)
  cl10_obj <- readRDS(cl10_sub_rds)
  if ("cl10_subcluster" %in% colnames(cl10_obj@meta.data)) {
    common <- intersect(colnames(obj_full), colnames(cl10_obj))
    obj_full$cl10_subcluster[match(common, colnames(obj_full))] <-
      cl10_obj$cl10_subcluster[match(common, colnames(cl10_obj))]
  }
}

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
      if (!sc %in% colnames(obj_full@meta.data)) obj_full@meta.data[[sc]] <- NA
      obj_full@meta.data[[sc]][match(common, colnames(obj_full))] <-
        shell_scores[[sc]][match(common, shell_scores$cell)]
    }
  }
}

# --------------------------- exclude candidate genes from geometry ---------------------------
founder_shoot_symbols <- c("WUS", "STM", "CLV3", "CUC1", "CUC2", "CUC3", "ESR1", "DRN", "ARR12")
root_competence_symbols <- c("WOX11", "WOX5", "PLT1", "PLT2", "PLT3", "PLT5", "PLT7", "ARR1", "ARR10", "ARR12")
shell_epidermal_symbols <- c("XTH9", "ATML1", "PDF2", "FDH", "ALE2", "ACR4")
lipid_cuticle_symbols <- c(
  "LACS1", "LACS2", "LACS4", "LACS9", "FAR2", "FAR3", "ABCG11", "ABCG12",
  "CER1", "CER2", "CER3", "CER4", "CER5", "CER6", "CER10",
  "KCS1", "KCS2", "KCS6", "KCS10", "KCR1", "PAS2", "ECR", "HCD1"
)
mechanical_symbols <- c(
  "XTH4", "XTH9", "XTH17", "XTH18", "XTH19", "XTH20",
  "XTH21", "XTH22", "XTH23", "XTH24", "XTH26", "XTH27",
  "EXPA1", "EXPA8", "EXPA10", "EXPA15",
  "PME3", "PME31", "PMEI1", "PMEI2"
)

candidate_exclude_symbols <- unique(c(
  founder_shoot_symbols,
  root_competence_symbols,
  shell_epidermal_symbols,
  lipid_cuticle_symbols,
  mechanical_symbols,
  "MYB31", "ATML1", "PDF2"
))

exclude_map <- map_symbol_to_feature(candidate_exclude_symbols, obj_full)
exclude_features <- unique(na.omit(c(exclude_map$symbol, exclude_map$tair_final, exclude_map$feature_used)))
exclude_features <- intersect(exclude_features, rownames(obj_full))

write.csv(exclude_map,
          file.path(out_tab, "v4_0_candidate_gene_exclusion_mapping.csv"),
          row.names = FALSE)
message("Candidate features excluded from PCA/UMAP/clustering: ", length(exclude_features))

# --------------------------- key gene and signature overlays ---------------------------
key_symbols <- unique(c(
  founder_shoot_symbols,
  root_competence_symbols,
  shell_epidermal_symbols,
  c("LACS1", "FAR2", "ABCG11", "ABCG12", "MYB31")
))
key_map <- map_symbol_to_feature(key_symbols, obj_full)
write.csv(key_map, file.path(out_tab, "v4_0_key_gene_feature_mapping.csv"), row.names = FALSE)

expr_full <- get_assay_data(obj_full, assay = "SCT")
for (i in seq_len(nrow(key_map))) {
  sym <- key_map$symbol[i]
  feat <- key_map$feature_used[i]
  if (!is.na(feat) && feat %in% rownames(expr_full)) {
    obj_full@meta.data[[paste0(sym, "_expr")]] <- as.numeric(expr_full[feat, ])
    obj_full@meta.data[[paste0(sym, "_pos")]] <- as.numeric(expr_full[feat, ]) > 0
  }
}

if (file.exists(signature_top50_file)) {
  sig_genes <- read.csv(signature_top50_file, stringsAsFactors = FALSE)
  if (all(c("gene", "signature_name") %in% colnames(sig_genes))) {
    for (sig in unique(sig_genes$signature_name)) {
      score_col <- paste0(sig, "_score")
      if (!score_col %in% colnames(obj_full@meta.data)) {
        genes <- sig_genes$gene[sig_genes$signature_name == sig]
        genes <- intersect(genes, rownames(expr_full))
        if (length(genes) >= 3) {
          obj_full@meta.data[[score_col]] <- Matrix::colMeans(expr_full[genes, , drop = FALSE])
        } else {
          obj_full@meta.data[[score_col]] <- NA_real_
        }
      }
    }
  }
}

# --------------------------- local analysis function ---------------------------
run_focused_reclustering <- function(obj_full, branch_name, branch_clusters,
                                     terminal_mode = c("founder", "shell", "combined"),
                                     root_clusters = c("4"),
                                     exclude_features = character(0),
                                     clustering_resolutions = c(0.2, 0.4, 0.6, 0.8),
                                     default_resolution = 0.4) {

  terminal_mode <- match.arg(terminal_mode)
  message("------------------------------------------------------------")
  message("Running V4.0 branch: ", branch_name)
  message("Clusters: ", paste0("cl", branch_clusters, collapse = ", "))

  obj <- subset(obj_full, subset = as.character(seurat_clusters) %in% branch_clusters)
  DefaultAssay(obj) <- "SCT"
  obj$global_cluster <- paste0("cl", as.character(obj$seurat_clusters))
  expr <- get_assay_data(obj, assay = "SCT")

  if (file.exists(module_membership_file)) {
    module_membership <- read.csv(module_membership_file, stringsAsFactors = FALSE)
    if (all(c("gene", "module") %in% colnames(module_membership))) {
      for (m in sort(unique(module_membership$module))) {
        score_name <- paste0("module_", m, "_score")
        genes_m <- module_membership$gene[module_membership$module == m]
        genes_m <- intersect(genes_m, rownames(expr))
        if (length(genes_m) >= 5) obj@meta.data[[score_name]] <- Matrix::colMeans(expr[genes_m, , drop = FALSE]) else obj@meta.data[[score_name]] <- NA_real_
      }
    }
  }

  # Local HVG selection, then candidate exclusion.
  obj <- FindVariableFeatures(obj, assay = "SCT", nfeatures = 3000, verbose = FALSE)
  features_pca <- VariableFeatures(obj)
  if (length(features_pca) < 1000) features_pca <- rownames(obj)
  features_pca <- setdiff(features_pca, exclude_features)
  features_pca <- intersect(features_pca, rownames(obj))
  features_pca <- head(features_pca, 3000)

  if (length(features_pca) < 500) warning("Branch ", branch_name, " has fewer than 500 PCA features after exclusion.")

  write.csv(data.frame(feature = features_pca),
            file.path(out_tab, paste0("v4_0_", branch_name, "_PCA_features_candidate_excluded.csv")),
            row.names = FALSE)

  message("PCA features after excluding candidate genes: ", length(features_pca))

  pca_name <- paste0("pca_v4_", branch_name)
  umap_name <- paste0("umap_v4_", branch_name)
  nn_name <- paste0("v4_", branch_name, "_nn")
  snn_name <- paste0("v4_", branch_name, "_snn")

  obj <- ScaleData(obj, features = features_pca, verbose = FALSE)
  obj <- RunPCA(obj, features = features_pca, npcs = 30,
                reduction.name = pca_name,
                reduction.key = make_reduction_key(branch_name, "PC"),
                verbose = FALSE)
  obj <- RunUMAP(obj, reduction = pca_name, dims = 1:30,
                 reduction.name = umap_name,
                 reduction.key = make_reduction_key(branch_name, "UMAP"),
                 verbose = FALSE)
  obj <- FindNeighbors(obj, reduction = pca_name, dims = 1:30,
                       graph.name = c(nn_name, snn_name),
                       verbose = FALSE)

  cluster_cols <- character(0)
  for (res in clustering_resolutions) {
    res_tag <- gsub("\\.", "_", as.character(res))
    cluster_col <- paste0("v4_0_", branch_name, "_cluster_res", res_tag)
    obj <- FindClusters(obj, graph.name = snn_name, resolution = res,
                        cluster.name = cluster_col, verbose = FALSE)
    cluster_cols <- c(cluster_cols, cluster_col)
  }

  default_col <- paste0("v4_0_", branch_name, "_cluster_res", gsub("\\.", "_", as.character(default_resolution)))
  if (!default_col %in% colnames(obj@meta.data)) default_col <- cluster_cols[1]
  obj$v4_0_local_cluster <- obj@meta.data[[default_col]]

  snn <- obj@graphs[[snn_name]]
  diag(snn) <- 0
  g <- igraph::graph_from_adjacency_matrix(snn, mode = "undirected", weighted = TRUE, diag = FALSE)
  E(g)$distance <- 1 / (E(g)$weight + 1e-6)

  all_cells <- colnames(obj)
  meta <- obj@meta.data
  meta$cell <- rownames(meta)

  root_cells <- rownames(meta)[as.character(meta$seurat_clusters) %in% root_clusters]
  root_cells_strict <- rownames(meta)[
    as.character(meta$seurat_clusters) %in% root_clusters &
      (!is.na(meta$timepoint) & meta$timepoint %in% c("D4-root", "D4", "d4"))
  ]
  if (length(root_cells_strict) >= 20) root_cells <- root_cells_strict
  root_cells <- sample_cells(root_cells, V(g)$name, max_n = 150)
  if (length(root_cells) < 5) warning("Too few root seed cells in ", branch_name, ".")

  founder_terminal_cells <- character(0)
  shell_terminal_cells <- character(0)

  if ("cl10_subcluster" %in% colnames(meta)) {
    founder_terminal_cells <- c(
      founder_terminal_cells,
      rownames(meta)[!is.na(meta$cl10_subcluster) & meta$cl10_subcluster == "cl10_s2"]
    )
  }
  if (length(founder_terminal_cells) < 20 && "shoot_founder_score" %in% colnames(meta)) {
    q_founder <- quantile(meta$shoot_founder_score, 0.90, na.rm = TRUE)
    founder_terminal_cells <- c(founder_terminal_cells, rownames(meta)[meta$shoot_founder_score >= q_founder])
  }
  if (length(founder_terminal_cells) < 20) {
    founder_terminal_cells <- c(founder_terminal_cells, rownames(meta)[as.character(meta$seurat_clusters) %in% c("10")])
  }

  shell_terminal_cells <- c(shell_terminal_cells, rownames(meta)[as.character(meta$seurat_clusters) %in% c("19", "20", "23")])
  if ("shell_mechanical_top5pct" %in% colnames(meta)) shell_terminal_cells <- c(shell_terminal_cells, rownames(meta)[meta$shell_mechanical_top5pct %in% TRUE])
  if ("XTH9_pos" %in% colnames(meta)) shell_terminal_cells <- c(shell_terminal_cells, rownames(meta)[meta$XTH9_pos %in% TRUE])

  founder_terminal_cells <- sample_cells(unique(founder_terminal_cells), V(g)$name, max_n = 150)
  shell_terminal_cells <- sample_cells(unique(shell_terminal_cells), V(g)$name, max_n = 150)

  target_cells <- switch(
    terminal_mode,
    founder = founder_terminal_cells,
    shell = shell_terminal_cells,
    combined = unique(c(founder_terminal_cells, shell_terminal_cells))
  )
  target_cells <- sample_cells(target_cells, V(g)$name, max_n = 150)

  message("Root seed cells: ", length(root_cells))
  message("Founder terminal target cells: ", length(founder_terminal_cells))
  message("Shell terminal target cells: ", length(shell_terminal_cells))
  message("Mode-specific terminal target cells: ", length(target_cells))

  dist_root <- min_graph_dist(g, root_cells, all_cells)
  dist_target <- min_graph_dist(g, target_cells, all_cells)
  dist_founder <- min_graph_dist(g, founder_terminal_cells, all_cells)
  dist_shell <- min_graph_dist(g, shell_terminal_cells, all_cells)

  names(dist_root) <- all_cells
  names(dist_target) <- all_cells
  names(dist_founder) <- all_cells
  names(dist_shell) <- all_cells

  obj$v4_0_root_pseudotime <- normalize_01(dist_root[colnames(obj)])
  obj$v4_0_dist_to_target <- sanitize_numeric(dist_target[colnames(obj)])
  obj$v4_0_dist_to_founder_terminal <- sanitize_numeric(dist_founder[colnames(obj)])
  obj$v4_0_dist_to_shell_terminal <- sanitize_numeric(dist_shell[colnames(obj)])
  obj$v4_0_terminal_bias_shell_minus_founder <- sanitize_numeric(obj$v4_0_dist_to_shell_terminal - obj$v4_0_dist_to_founder_terminal)

  obj$v4_0_dist_to_target_plot <- cap_numeric(obj$v4_0_dist_to_target)
  obj$v4_0_dist_to_founder_terminal_plot <- cap_numeric(obj$v4_0_dist_to_founder_terminal)
  obj$v4_0_dist_to_shell_terminal_plot <- cap_numeric(obj$v4_0_dist_to_shell_terminal)
  obj$v4_0_terminal_bias_shell_minus_founder_plot <- cap_numeric(obj$v4_0_terminal_bias_shell_minus_founder)

  obj$v4_0_root_seed <- colnames(obj) %in% root_cells
  obj$v4_0_founder_terminal_target <- colnames(obj) %in% founder_terminal_cells
  obj$v4_0_shell_terminal_target <- colnames(obj) %in% shell_terminal_cells
  obj$v4_0_mode_terminal_target <- colnames(obj) %in% target_cells

  # --------------------------- tables ---------------------------
  md <- obj@meta.data
  md$cell <- rownames(md)
  md$global_cluster <- paste0("cl", as.character(md$seurat_clusters))

  score_cols <- grep(
    "^(module_U.*_score|sig_.*_score|root_competence_score|shoot_founder_score|root_to_shoot_switch_score|shell_mechanical_score|epidermal_identity|cuticle_lipid_surface|cell_wall_mechanical)$",
    colnames(md), value = TRUE
  )
  gene_expr_cols <- grep("_(expr)$", colnames(md), value = TRUE)

  out_cols <- c(
    "cell", "global_cluster", "timepoint", "sample_id", "cl10_subcluster",
    "v4_0_local_cluster", cluster_cols,
    "v4_0_root_pseudotime",
    "v4_0_dist_to_target",
    "v4_0_dist_to_founder_terminal",
    "v4_0_dist_to_shell_terminal",
    "v4_0_terminal_bias_shell_minus_founder",
    "v4_0_root_seed",
    "v4_0_founder_terminal_target",
    "v4_0_shell_terminal_target",
    "v4_0_mode_terminal_target",
    score_cols, gene_expr_cols
  )
  out_cols <- intersect(out_cols, colnames(md))

  write.csv(md[, out_cols, drop = FALSE],
            file.path(out_tab, paste0("v4_0_", branch_name, "_cell_metadata.csv")),
            row.names = FALSE)

  cluster_composition <- md |>
    dplyr::count(v4_0_local_cluster, global_cluster, timepoint, cl10_subcluster, name = "n_cells") |>
    dplyr::group_by(v4_0_local_cluster) |>
    dplyr::mutate(proportion_within_local_cluster = n_cells / sum(n_cells)) |>
    dplyr::ungroup()

  write.csv(cluster_composition,
            file.path(out_tab, paste0("v4_0_", branch_name, "_local_cluster_composition.csv")),
            row.names = FALSE)

  cluster_summary <- md |>
    dplyr::group_by(v4_0_local_cluster) |>
    dplyr::summarise(
      n_cells = dplyr::n(),
      dominant_global_cluster = names(which.max(table(global_cluster))),
      dominant_timepoint = names(which.max(table(timepoint))),
      mean_pseudotime = mean(v4_0_root_pseudotime, na.rm = TRUE),
      median_pseudotime = median(v4_0_root_pseudotime, na.rm = TRUE),
      mean_dist_to_target = mean(v4_0_dist_to_target, na.rm = TRUE),
      mean_dist_to_founder_terminal = mean(v4_0_dist_to_founder_terminal, na.rm = TRUE),
      mean_dist_to_shell_terminal = mean(v4_0_dist_to_shell_terminal, na.rm = TRUE),
      mean_terminal_bias_shell_minus_founder = mean(v4_0_terminal_bias_shell_minus_founder, na.rm = TRUE),
      pct_founder_terminal_target = mean(v4_0_founder_terminal_target, na.rm = TRUE) * 100,
      pct_shell_terminal_target = mean(v4_0_shell_terminal_target, na.rm = TRUE) * 100,
      pct_XTH9_pos = if ("XTH9_pos" %in% colnames(md)) mean(XTH9_pos, na.rm = TRUE) * 100 else NA_real_,
      pct_WUS_pos = if ("WUS_pos" %in% colnames(md)) mean(WUS_pos, na.rm = TRUE) * 100 else NA_real_,
      pct_ATML1_pos = if ("ATML1_pos" %in% colnames(md)) mean(ATML1_pos, na.rm = TRUE) * 100 else NA_real_,
      .groups = "drop"
    ) |>
    dplyr::arrange(mean_pseudotime)

  write.csv(cluster_summary,
            file.path(out_tab, paste0("v4_0_", branch_name, "_local_cluster_summary.csv")),
            row.names = FALSE)

  global_cluster_summary <- md |>
    dplyr::group_by(global_cluster, timepoint) |>
    dplyr::summarise(
      n_cells = dplyr::n(),
      mean_pseudotime = mean(v4_0_root_pseudotime, na.rm = TRUE),
      median_pseudotime = median(v4_0_root_pseudotime, na.rm = TRUE),
      mean_dist_to_founder_terminal = mean(v4_0_dist_to_founder_terminal, na.rm = TRUE),
      mean_dist_to_shell_terminal = mean(v4_0_dist_to_shell_terminal, na.rm = TRUE),
      mean_terminal_bias_shell_minus_founder = mean(v4_0_terminal_bias_shell_minus_founder, na.rm = TRUE),
      pct_XTH9_pos = if ("XTH9_pos" %in% colnames(md)) mean(XTH9_pos, na.rm = TRUE) * 100 else NA_real_,
      pct_WUS_pos = if ("WUS_pos" %in% colnames(md)) mean(WUS_pos, na.rm = TRUE) * 100 else NA_real_,
      pct_ATML1_pos = if ("ATML1_pos" %in% colnames(md)) mean(ATML1_pos, na.rm = TRUE) * 100 else NA_real_,
      .groups = "drop"
    )

  write.csv(global_cluster_summary,
            file.path(out_tab, paste0("v4_0_", branch_name, "_global_cluster_timepoint_summary.csv")),
            row.names = FALSE)

  if ("cl10_subcluster" %in% colnames(md)) {
    cl10_summary <- md |>
      dplyr::filter(!is.na(cl10_subcluster)) |>
      dplyr::group_by(cl10_subcluster) |>
      dplyr::summarise(
        n_cells = dplyr::n(),
        mean_pseudotime = mean(v4_0_root_pseudotime, na.rm = TRUE),
        median_pseudotime = median(v4_0_root_pseudotime, na.rm = TRUE),
        mean_dist_to_founder_terminal = mean(v4_0_dist_to_founder_terminal, na.rm = TRUE),
        mean_dist_to_shell_terminal = mean(v4_0_dist_to_shell_terminal, na.rm = TRUE),
        mean_terminal_bias_shell_minus_founder = mean(v4_0_terminal_bias_shell_minus_founder, na.rm = TRUE),
        pct_XTH9_pos = if ("XTH9_pos" %in% colnames(md)) mean(XTH9_pos, na.rm = TRUE) * 100 else NA_real_,
        pct_WUS_pos = if ("WUS_pos" %in% colnames(md)) mean(WUS_pos, na.rm = TRUE) * 100 else NA_real_,
        pct_ATML1_pos = if ("ATML1_pos" %in% colnames(md)) mean(ATML1_pos, na.rm = TRUE) * 100 else NA_real_,
        .groups = "drop"
      )

    write.csv(cl10_summary,
              file.path(out_tab, paste0("v4_0_", branch_name, "_cl10_subcluster_summary.csv")),
              row.names = FALSE)
  }

  md$pt_bin <- cut(md$v4_0_root_pseudotime, breaks = seq(0, 1, length.out = 21),
                   include.lowest = TRUE, labels = paste0("B", sprintf("%02d", 1:20)))

  if (length(score_cols) > 0) {
    score_long <- md |>
      dplyr::filter(!is.na(pt_bin)) |>
      dplyr::select(cell, pt_bin, global_cluster, dplyr::all_of(score_cols)) |>
      tidyr::pivot_longer(cols = dplyr::all_of(score_cols), names_to = "score_name", values_to = "score") |>
      dplyr::group_by(pt_bin, score_name) |>
      dplyr::summarise(mean_score = mean(score, na.rm = TRUE),
                       median_score = median(score, na.rm = TRUE),
                       n_cells = dplyr::n(), .groups = "drop")
    write.csv(score_long,
              file.path(out_tab, paste0("v4_0_", branch_name, "_pseudotime_binned_scores.csv")),
              row.names = FALSE)
  } else {
    score_long <- data.frame()
  }

  if (length(gene_expr_cols) > 0) {
    gene_long <- md |>
      dplyr::filter(!is.na(pt_bin)) |>
      dplyr::select(cell, pt_bin, global_cluster, dplyr::all_of(gene_expr_cols)) |>
      tidyr::pivot_longer(cols = dplyr::all_of(gene_expr_cols), names_to = "gene_expr", values_to = "expression") |>
      dplyr::mutate(symbol = sub("_expr$", "", gene_expr)) |>
      dplyr::group_by(pt_bin, symbol) |>
      dplyr::summarise(mean_expression = mean(expression, na.rm = TRUE),
                       pct_expressing = mean(expression > 0, na.rm = TRUE) * 100,
                       n_cells = dplyr::n(), .groups = "drop")
    write.csv(gene_long,
              file.path(out_tab, paste0("v4_0_", branch_name, "_pseudotime_binned_gene_expression.csv")),
              row.names = FALSE)
  } else {
    gene_long <- data.frame()
  }

  if (run_local_cluster_markers) {
    Idents(obj) <- "v4_0_local_cluster"
    local_markers <- tryCatch(
      FindAllMarkers(obj, assay = "SCT", only.pos = TRUE, min.pct = 0.05,
                     logfc.threshold = 0.25, test.use = "wilcox",
                     max.cells.per.ident = 2000, random.seed = 123),
      error = function(e) {
        warning("Local marker detection failed for ", branch_name, ": ", conditionMessage(e))
        data.frame()
      }
    )
    write.csv(local_markers,
              file.path(out_tab, paste0("v4_0_", branch_name, "_local_cluster_markers.csv")),
              row.names = FALSE)
  }

  # --------------------------- figures ---------------------------
  if (make_umap_qc_plots) {
    pdf(file.path(out_fig, paste0("v4_0_", branch_name, "_local_umap_qc.pdf")), width = 7, height = 6)
    print(DimPlot(obj, reduction = umap_name, group.by = "global_cluster", label = TRUE, repel = TRUE) +
            ggtitle(paste0("V4.0 ", branch_name, " local UMAP by original cluster")))
    print(DimPlot(obj, reduction = umap_name, group.by = "timepoint") +
            ggtitle(paste0("V4.0 ", branch_name, " local UMAP by timepoint")))
    print(DimPlot(obj, reduction = umap_name, group.by = "v4_0_local_cluster", label = TRUE, repel = TRUE) +
            ggtitle(paste0("V4.0 ", branch_name, " reclustered local states")))
    print(DimPlot(obj, reduction = umap_name, group.by = "v4_0_founder_terminal_target") +
            ggtitle(paste0("V4.0 ", branch_name, " founder terminal target cells")))
    print(DimPlot(obj, reduction = umap_name, group.by = "v4_0_shell_terminal_target") +
            ggtitle(paste0("V4.0 ", branch_name, " shell terminal target cells")))
    dev.off()
  }

  overlay_features <- c(
    "v4_0_root_pseudotime",
    "v4_0_dist_to_target_plot",
    "v4_0_dist_to_founder_terminal_plot",
    "v4_0_dist_to_shell_terminal_plot",
    "v4_0_terminal_bias_shell_minus_founder_plot",
    "root_competence_score", "shoot_founder_score", "root_to_shoot_switch_score",
    "shell_mechanical_score", "epidermal_identity", "cuticle_lipid_surface", "cell_wall_mechanical",
    "module_U2_score", "module_U3_score", "module_U7_score", "module_U5_score", "module_U6_score",
    grep("^sig_.*_score$", colnames(obj@meta.data), value = TRUE)
  )
  overlay_features <- intersect(overlay_features, colnames(obj@meta.data))

  if (make_overlay_plots) {
    plot_safe_umap_pdf(obj, overlay_features, umap_name,
                       file.path(out_fig, paste0("v4_0_", branch_name, "_local_umap_score_overlays.pdf")))

    key_features <- key_map |>
      dplyr::filter(available, symbol %in% c("WUS", "CUC2", "CUC3", "ARR12", "ATML1", "PDF2",
                                             "XTH9", "LACS1", "FAR2", "ABCG11", "ABCG12",
                                             "WOX11", "WOX5", "PLT7", "MYB31")) |>
      dplyr::pull(feature_used) |>
      unique()
    key_features <- intersect(key_features, rownames(obj))

    plot_safe_umap_pdf(obj, key_features, umap_name,
                       file.path(out_fig, paste0("v4_0_", branch_name, "_local_umap_key_gene_overlays.pdf")))
  }

  if (make_pseudotime_curve_plots && nrow(score_long) > 0) {
    keep_scores <- c(
      "root_competence_score", "shoot_founder_score", "root_to_shoot_switch_score",
      "shell_mechanical_score", "epidermal_identity", "cuticle_lipid_surface", "cell_wall_mechanical",
      "module_U2_score", "module_U3_score", "module_U7_score", "module_U5_score", "module_U6_score",
      grep("cl10s2_founder_core_vs_shell_terminal|shell_terminal_vs_cl10s2_founder_core|founder_cl10s2_vs_cl10s0s1",
           unique(score_long$score_name), value = TRUE)
    )

    plot_scores <- score_long |>
      dplyr::filter(score_name %in% keep_scores) |>
      dplyr::mutate(pt_bin_num = as.numeric(sub("^B", "", pt_bin)))

    if (nrow(plot_scores) > 0) {
      p_scores <- ggplot(plot_scores, aes(x = pt_bin_num, y = mean_score,
                                           color = score_name, group = score_name)) +
        geom_line(linewidth = 0.9) +
        geom_point(size = 1.2) +
        theme_bw(base_size = 11) +
        labs(title = paste0("V4.0 ", branch_name, " score dynamics along graph pseudotime"),
             x = "Pseudotime bin", y = "Mean score", color = "Score") +
        theme(legend.position = "right")

      ggsave(file.path(out_fig, paste0("v4_0_", branch_name, "_score_dynamics_along_pseudotime.pdf")),
             p_scores, width = 12, height = 6)
    }
  }

  if (make_pseudotime_curve_plots && nrow(gene_long) > 0) {
    keep_genes <- c("WUS", "CUC2", "CUC3", "ARR12", "ATML1", "PDF2",
                    "XTH9", "LACS1", "FAR2", "ABCG11", "ABCG12",
                    "WOX11", "WOX5", "PLT7", "MYB31")

    plot_genes <- gene_long |>
      dplyr::filter(symbol %in% keep_genes) |>
      dplyr::mutate(pt_bin_num = as.numeric(sub("^B", "", pt_bin)))

    if (nrow(plot_genes) > 0) {
      p_genes <- ggplot(plot_genes, aes(x = pt_bin_num, y = pct_expressing,
                                         color = symbol, group = symbol)) +
        geom_line(linewidth = 0.9) +
        geom_point(size = 1.2) +
        theme_bw(base_size = 11) +
        labs(title = paste0("V4.0 ", branch_name, " candidate gene positivity along graph pseudotime"),
             x = "Pseudotime bin", y = "% expressing", color = "Gene") +
        theme(legend.position = "right")

      ggsave(file.path(out_fig, paste0("v4_0_", branch_name, "_gene_positivity_along_pseudotime.pdf")),
             p_genes, width = 12, height = 6)
    }
  }

  if (make_heatmaps && nrow(score_long) > 0) {
    keep_scores <- c("root_competence_score", "shoot_founder_score", "root_to_shoot_switch_score",
                     "shell_mechanical_score", "epidermal_identity", "cuticle_lipid_surface",
                     "cell_wall_mechanical", "module_U2_score", "module_U3_score", "module_U7_score",
                     "module_U5_score", "module_U6_score")

    heat_df <- score_long |>
      dplyr::filter(score_name %in% keep_scores) |>
      dplyr::mutate(pt_bin_num = as.numeric(sub("^B", "", pt_bin))) |>
      dplyr::select(score_name, pt_bin_num, mean_score) |>
      tidyr::pivot_wider(names_from = pt_bin_num, values_from = mean_score, values_fill = 0)

    if (nrow(heat_df) > 1) {
      mat <- as.data.frame(heat_df)
      rownames(mat) <- mat$score_name
      mat$score_name <- NULL
      mat <- as.matrix(mat)
      mat_z <- t(scale(t(mat)))
      mat_z[is.na(mat_z)] <- 0

      pdf(file.path(out_fig, paste0("v4_0_", branch_name, "_score_heatmap_along_pseudotime.pdf")),
          width = 10, height = 6)
      pheatmap(mat_z, cluster_rows = TRUE, cluster_cols = FALSE,
               main = paste0("V4.0 ", branch_name, " score dynamics"))
      dev.off()
    }
  }

  saveRDS(obj, file.path(out_proc, paste0("AT_Shoot_rege_V4_0_", branch_name, "_focused_reclustered.rds")))

  list(
    branch_name = branch_name,
    object = obj,
    cluster_summary = cluster_summary,
    global_cluster_summary = global_cluster_summary
  )
}

# --------------------------- run analyses ---------------------------
results <- list()

if (run_founder_core) {
  results[["founder_core"]] <- run_focused_reclustering(
    obj_full = obj_full,
    branch_name = "founder_core",
    branch_clusters = c("4", "0", "3", "10", "17", "11", "21", "5"),
    terminal_mode = "founder",
    root_clusters = c("4"),
    exclude_features = exclude_features
  )
}

if (run_founder_with_cl2) {
  results[["founder_with_cl2"]] <- run_focused_reclustering(
    obj_full = obj_full,
    branch_name = "founder_with_cl2",
    branch_clusters = c("4", "0", "3", "10", "17", "11", "21", "5", "2"),
    terminal_mode = "founder",
    root_clusters = c("4"),
    exclude_features = exclude_features
  )
}

if (run_shell_core) {
  results[["shell_core"]] <- run_focused_reclustering(
    obj_full = obj_full,
    branch_name = "shell_core",
    branch_clusters = c("4", "0", "19", "20", "23", "7", "2"),
    terminal_mode = "shell",
    root_clusters = c("4"),
    exclude_features = exclude_features
  )
}

if (run_combined_bifurcation) {
  results[["combined_bifurcation"]] <- run_focused_reclustering(
    obj_full = obj_full,
    branch_name = "combined_bifurcation",
    branch_clusters = c("4", "0", "3", "10", "17", "11", "21", "5", "19", "20", "23", "7", "2"),
    terminal_mode = "combined",
    root_clusters = c("4"),
    exclude_features = exclude_features
  )
}

# --------------------------- cross-analysis summaries ---------------------------
run_summary <- dplyr::bind_rows(lapply(names(results), function(nm) {
  obj <- results[[nm]]$object
  data.frame(
    branch_name = nm,
    n_cells = ncol(obj),
    n_features = nrow(obj),
    n_local_clusters = length(unique(obj$v4_0_local_cluster)),
    clusters_included = paste(sort(unique(paste0("cl", as.character(obj$seurat_clusters)))), collapse = ";"),
    pct_pseudotime_available = mean(!is.na(obj$v4_0_root_pseudotime)) * 100,
    stringsAsFactors = FALSE
  )
}))

write.csv(run_summary, file.path(out_tab, "v4_0_run_summary.csv"), row.names = FALSE)

cross_cluster_summary <- dplyr::bind_rows(lapply(names(results), function(nm) {
  results[[nm]]$global_cluster_summary |>
    dplyr::mutate(branch_name = nm)
}))
write.csv(cross_cluster_summary, file.path(out_tab, "v4_0_cross_branch_global_cluster_summary.csv"), row.names = FALSE)

cross_local_summary <- dplyr::bind_rows(lapply(names(results), function(nm) {
  results[[nm]]$cluster_summary |>
    dplyr::mutate(branch_name = nm)
}))
write.csv(cross_local_summary, file.path(out_tab, "v4_0_cross_branch_local_cluster_summary.csv"), row.names = FALSE)

message("Done.")
message("Main outputs:")
message("  outputs/tables/v4_0_run_summary.csv")
message("  outputs/tables/v4_0_cross_branch_global_cluster_summary.csv")
message("  outputs/tables/v4_0_cross_branch_local_cluster_summary.csv")
message("  outputs/tables/v4_0_founder_core_local_cluster_summary.csv")
message("  outputs/tables/v4_0_founder_with_cl2_local_cluster_summary.csv")
message("  outputs/tables/v4_0_shell_core_local_cluster_summary.csv")
message("  outputs/tables/v4_0_combined_bifurcation_local_cluster_summary.csv")
message("Figures:")
message("  outputs/figures/v4_0_*_local_umap_qc.pdf")
message("  outputs/figures/v4_0_*_local_umap_score_overlays.pdf")
message("  outputs/figures/v4_0_*_local_umap_key_gene_overlays.pdf")
message("  outputs/figures/v4_0_*_score_dynamics_along_pseudotime.pdf")
message("  outputs/figures/v4_0_*_gene_positivity_along_pseudotime.pdf")
