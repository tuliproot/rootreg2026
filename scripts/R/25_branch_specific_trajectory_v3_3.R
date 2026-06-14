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
# V3.3 Branch-specific trajectory analysis
#
# Goal:
#   Analyze the founder-like branch and XTH9/mechanical-shell-like branch
#   separately, rather than forcing both into a single pseudotime axis.
#
# Principles:
#   - PCA/UMAP/graph construction excludes post-hoc candidate genes.
#   - WUS, ATML1, MYB31, XTH9, LACS1, FAR2, epidermal genes and lipid genes
#     are only overlaid after trajectory construction.
#   - The XTH9/mechanical branch is a candidate transcriptional shell-like
#     state. scRNA-seq alone cannot prove spatial shell geometry.
# ------------------------------------------------------------------

set.seed(123)

# ------------------------------------------------------------------
# Plot switches
# ------------------------------------------------------------------
make_umap_qc_plots <- TRUE
make_score_curve_plots <- TRUE
make_gene_curve_plots <- TRUE
make_heatmaps <- TRUE

# ------------------------------------------------------------------
# Inputs
# ------------------------------------------------------------------
input_v32 <- "data/processed/AT_Shoot_rege_V3_2_local_trajectory_founder_shell.rds"
input_v31d <- "data/processed/AT_Shoot_rege_with_shell_mechanical_scores_v3_1d.rds"
input_v3 <- "data/processed/AT_Shoot_rege_with_V3_founder_scores.rds"
input_base <- "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"

input_rds <- if (file.exists(input_v32)) {
  input_v32
} else if (file.exists(input_v31d)) {
  input_v31d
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

# ------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------

`%||%` <- function(a, b) {
  if (!is.null(a)) a else b
}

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

is_plot_safe <- function(df, value_col) {
  if (!value_col %in% colnames(df)) return(FALSE)
  vals <- suppressWarnings(as.numeric(df[[value_col]]))
  vals <- vals[is.finite(vals)]
  length(vals) > 1 && length(unique(vals)) > 1
}

plot_umap_continuous_safe_df <- function(df, value_cols, x_col, y_col, output_pdf,
                                         point_size = 0.2) {
  value_cols <- value_cols[vapply(value_cols, function(v) is_plot_safe(df, v), logical(1))]
  if (length(value_cols) == 0) {
    message("Skipping ", output_pdf, ": no safe continuous variables to plot.")
    return(invisible(NULL))
  }

  pdf(output_pdf, width = 6, height = 5)
  for (v in value_cols) {
    pdat <- df
    pdat$value <- suppressWarnings(as.numeric(pdat[[v]]))
    pdat <- pdat[is.finite(pdat$value), , drop = FALSE]
    if (nrow(pdat) < 2 || length(unique(pdat$value)) < 2) next
    q <- stats::quantile(pdat$value, c(0.01, 0.99), na.rm = TRUE)
    pdat$value_plot <- pmin(pmax(pdat$value, q[1]), q[2])

    p <- ggplot(pdat, aes(x = .data[[x_col]], y = .data[[y_col]], color = value_plot)) +
      geom_point(size = point_size) +
      theme_void(base_size = 11) +
      labs(title = v, color = "value") +
      scale_color_viridis_c(option = "magma", na.value = "grey90")
    print(p)
  }
  dev.off()
}

sample_cells <- function(cells, universe, max_n = 150) {
  cells <- intersect(cells, universe)
  if (length(cells) > max_n) {
    sample(cells, max_n)
  } else {
    cells
  }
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

# ------------------------------------------------------------------
# Read object and add metadata if missing
# ------------------------------------------------------------------

message("Reading object: ", input_rds)
obj_full <- readRDS(input_rds)
DefaultAssay(obj_full) <- "SCT"
Idents(obj_full) <- "seurat_clusters"

if (!"timepoint" %in% colnames(obj_full@meta.data)) {
  obj_full$timepoint <- obj_full@meta.data$origin
}
if (!"sample_id" %in% colnames(obj_full@meta.data)) {
  obj_full$sample_id <- obj_full@meta.data$orig.ident
}
if (!"global_cluster" %in% colnames(obj_full@meta.data)) {
  obj_full$global_cluster <- paste0("cl", as.character(obj_full$seurat_clusters))
}

# Add cl10 subcluster labels if available and missing/incomplete.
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

# Add shell scores if available.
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
      if (!sc %in% colnames(obj_full@meta.data)) {
        obj_full@meta.data[[sc]] <- NA
      }
      obj_full@meta.data[[sc]][match(common, colnames(obj_full))] <-
        shell_scores[[sc]][match(common, shell_scores$cell)]
    }
  }
}

# Key post-hoc genes for overlay.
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

# Broad exclusion list for trajectory construction.
candidate_exclude_symbols <- unique(c(
  key_symbols,
  "STM", "CLV3", "CUC1", "ESR1", "DRN",
  "LACS2", "LACS4", "LACS9", "FAR3", "WSD1",
  "CER1", "CER2", "CER3", "CER4", "CER5", "CER6", "CER10",
  "KCS1", "KCS2", "KCS6", "KCS10", "KCR1", "PAS2", "ECR", "HCD1",
  "XTH4", "XTH17", "XTH18", "XTH19", "XTH20",
  "XTH21", "XTH22", "XTH23", "XTH24", "XTH26", "XTH27",
  "EXPA1", "EXPA8", "EXPA10", "EXPA15",
  "PME3", "PME31", "PMEI1", "PMEI2"
))

key_map_full <- map_symbol_to_feature(key_symbols, obj_full)
write.csv(key_map_full,
          file.path(out_tab, "v3_3_key_gene_feature_mapping.csv"),
          row.names = FALSE)

exclude_map_full <- map_symbol_to_feature(candidate_exclude_symbols, obj_full)
exclude_features_full <- unique(na.omit(c(exclude_map_full$symbol,
                                          exclude_map_full$tair_final,
                                          exclude_map_full$feature_used)))

# Add key expression metadata to the full object, if not already present.
expr_full <- get_assay_data(obj_full, assay = "SCT")
for (i in seq_len(nrow(key_map_full))) {
  sym <- key_map_full$symbol[i]
  feat <- key_map_full$feature_used[i]
  if (!is.na(feat) && feat %in% rownames(expr_full)) {
    obj_full@meta.data[[paste0(sym, "_expr")]] <- as.numeric(expr_full[feat, ])
    obj_full@meta.data[[paste0(sym, "_pos")]] <- as.numeric(expr_full[feat, ]) > 0
  }
}

# ------------------------------------------------------------------
# Function to run one branch
# ------------------------------------------------------------------

run_branch <- function(obj_full,
                       branch_name,
                       branch_clusters,
                       root_clusters = c("4"),
                       terminal_mode = c("founder", "shell"),
                       exclude_features = character(0)) {

  terminal_mode <- match.arg(terminal_mode)

  message("------------------------------------------------------------")
  message("Running branch: ", branch_name)
  message("Clusters: ", paste0("cl", branch_clusters, collapse = ", "))

  obj <- subset(obj_full, subset = seurat_clusters %in% branch_clusters)
  obj$global_cluster <- paste0("cl", as.character(obj$seurat_clusters))

  expr <- get_assay_data(obj, assay = "SCT")

  # Score V3.1a modules on this branch if membership table is available.
  if (file.exists(module_membership_file)) {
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

  # Build graph without candidate genes.
  features_pca <- VariableFeatures(obj)
  if (length(features_pca) < 1000) {
    features_pca <- rownames(obj)
  }

  features_pca <- setdiff(features_pca, exclude_features)
  features_pca <- intersect(features_pca, rownames(obj))
  features_pca <- head(features_pca, 3000)

  message("PCA features after excluding candidate genes: ", length(features_pca))

  obj <- ScaleData(obj, features = features_pca, verbose = FALSE)
  obj <- RunPCA(obj,
                features = features_pca,
                npcs = 30,
                reduction.name = paste0("pca_", branch_name),
                reduction.key = paste0("PCA", toupper(branch_name), "_"),
                verbose = FALSE)

  obj <- RunUMAP(obj,
                 reduction = paste0("pca_", branch_name),
                 dims = 1:30,
                 reduction.name = paste0("umap_", branch_name),
                 reduction.key = paste0("UMAP", toupper(branch_name), "_"),
                 verbose = FALSE)

  obj <- FindNeighbors(obj,
                       reduction = paste0("pca_", branch_name),
                       dims = 1:30,
                       graph.name = c(paste0(branch_name, "_nn"),
                                      paste0(branch_name, "_snn")),
                       verbose = FALSE)

  obj <- FindClusters(obj,
                      graph.name = paste0(branch_name, "_snn"),
                      resolution = 0.4,
                      cluster.name = paste0(branch_name, "_local_cluster"),
                      verbose = FALSE)

  # Build SNN graph.
  snn <- obj@graphs[[paste0(branch_name, "_snn")]]
  diag(snn) <- 0

  g <- igraph::graph_from_adjacency_matrix(
    snn,
    mode = "undirected",
    weighted = TRUE,
    diag = FALSE
  )

  E(g)$distance <- 1 / (E(g)$weight + 1e-6)

  all_cells <- colnames(obj)
  meta <- obj@meta.data
  meta$cell <- rownames(meta)

  # Root seeds: prefer cl4 and D4 if available.
  root_cells <- rownames(meta)[meta$seurat_clusters %in% root_clusters]
  root_cells_strict <- rownames(meta)[
    meta$seurat_clusters %in% root_clusters &
      (!is.na(meta$timepoint) & meta$timepoint %in% c("D4-root", "D4", "d4"))
  ]
  if (length(root_cells_strict) >= 20) {
    root_cells <- root_cells_strict
  }
  root_cells <- sample_cells(root_cells, V(g)$name, max_n = 150)

  if (length(root_cells) < 5) {
    warning("Too few root seed cells in branch ", branch_name)
  }

  # Terminal targets are for branch-distance interpretation only.
  target_cells <- character(0)

  if (terminal_mode == "founder") {
    if ("cl10_subcluster" %in% colnames(meta)) {
      target_cells <- c(
        target_cells,
        rownames(meta)[!is.na(meta$cl10_subcluster) & meta$cl10_subcluster == "cl10_s2"]
      )
    }

    # If cl10_s2 is too small/missing, use cl10 plus high founder score as backup.
    if (length(target_cells) < 20 && "shoot_founder_score" %in% colnames(meta)) {
      q_founder <- quantile(meta$shoot_founder_score, 0.90, na.rm = TRUE)
      target_cells <- c(target_cells, rownames(meta)[meta$shoot_founder_score >= q_founder])
    }
    if (length(target_cells) < 20) {
      target_cells <- c(target_cells, rownames(meta)[meta$seurat_clusters %in% c("10")])
    }
  }

  if (terminal_mode == "shell") {
    # Strong shell/mechanical candidate regions from V3.2/V3.1d.
    target_cells <- c(target_cells, rownames(meta)[meta$seurat_clusters %in% c("19", "20", "23")])

    # Add cell-level shell score or XTH9-positive cells as auxiliary targets.
    if ("shell_mechanical_top5pct" %in% colnames(meta)) {
      target_cells <- c(target_cells, rownames(meta)[meta$shell_mechanical_top5pct %in% TRUE])
    }
    if ("XTH9_pos" %in% colnames(meta)) {
      target_cells <- c(target_cells, rownames(meta)[meta$XTH9_pos %in% TRUE])
    }
  }

  target_cells <- unique(target_cells)
  target_cells <- sample_cells(target_cells, V(g)$name, max_n = 150)

  if (length(target_cells) < 5) {
    warning("Too few terminal target cells in branch ", branch_name)
  }

  message("Root seed cells: ", length(root_cells))
  message("Terminal target cells: ", length(target_cells))

  dist_root <- min_graph_dist(g, root_cells, all_cells)
  dist_terminal <- min_graph_dist(g, target_cells, all_cells)

  names(dist_root) <- all_cells
  names(dist_terminal) <- all_cells

  obj[[paste0(branch_name, "_pseudotime")]] <- normalize_01(dist_root[colnames(obj)])
  obj[[paste0(branch_name, "_dist_to_terminal")]] <- sanitize_numeric(dist_terminal[colnames(obj)])
  obj[[paste0(branch_name, "_dist_to_terminal_plot")]] <- cap_numeric(obj@meta.data[[paste0(branch_name, "_dist_to_terminal")]])
  obj[[paste0(branch_name, "_root_seed")]] <- colnames(obj) %in% root_cells
  obj[[paste0(branch_name, "_terminal_target")]] <- colnames(obj) %in% target_cells

  # Branch metadata output.
  branch_meta <- obj@meta.data
  branch_meta$cell <- rownames(branch_meta)
  branch_meta$global_cluster <- paste0("cl", as.character(branch_meta$seurat_clusters))

  score_cols <- grep(
    "^(module_U.*_score|root_competence_score|shoot_founder_score|root_to_shoot_switch_score|shell_mechanical_score|epidermal_identity|cuticle_lipid_surface|cell_wall_mechanical)$",
    colnames(branch_meta),
    value = TRUE
  )

  gene_expr_cols <- grep("_(expr)$", colnames(branch_meta), value = TRUE)

  out_cols <- c(
    "cell", "global_cluster", "timepoint", "sample_id",
    paste0(branch_name, "_local_cluster"),
    paste0(branch_name, "_pseudotime"),
    paste0(branch_name, "_dist_to_terminal"),
    paste0(branch_name, "_root_seed"),
    paste0(branch_name, "_terminal_target"),
    "cl10_subcluster", "founder_high_switch_positive",
    score_cols, gene_expr_cols
  )
  out_cols <- intersect(out_cols, colnames(branch_meta))

  write.csv(branch_meta[, out_cols, drop = FALSE],
            file.path(out_tab, paste0("v3_3_", branch_name, "_branch_cell_metadata.csv")),
            row.names = FALSE)

  # Pseudotime bins.
  pt_col <- paste0(branch_name, "_pseudotime")
  branch_meta$pt_bin <- cut(
    branch_meta[[pt_col]],
    breaks = seq(0, 1, length.out = 21),
    include.lowest = TRUE,
    labels = paste0("B", sprintf("%02d", 1:20))
  )

  score_long <- branch_meta |>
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
            file.path(out_tab, paste0("v3_3_", branch_name, "_branch_pseudotime_binned_scores.csv")),
            row.names = FALSE)

  gene_long <- branch_meta |>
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
            file.path(out_tab, paste0("v3_3_", branch_name, "_branch_pseudotime_binned_gene_expression.csv")),
            row.names = FALSE)

  cluster_summary <- branch_meta |>
    dplyr::group_by(global_cluster, timepoint) |>
    dplyr::summarise(
      n_cells = dplyr::n(),
      mean_pseudotime = mean(.data[[pt_col]], na.rm = TRUE),
      median_pseudotime = median(.data[[pt_col]], na.rm = TRUE),
      mean_dist_to_terminal = mean(.data[[paste0(branch_name, "_dist_to_terminal")]], na.rm = TRUE),
      pct_terminal_target = mean(.data[[paste0(branch_name, "_terminal_target")]], na.rm = TRUE) * 100,
      pct_root_seed = mean(.data[[paste0(branch_name, "_root_seed")]], na.rm = TRUE) * 100,
      pct_XTH9_pos = if ("XTH9_pos" %in% colnames(branch_meta)) mean(XTH9_pos, na.rm = TRUE) * 100 else NA_real_,
      pct_WUS_pos = if ("WUS_pos" %in% colnames(branch_meta)) mean(WUS_pos, na.rm = TRUE) * 100 else NA_real_,
      pct_ATML1_pos = if ("ATML1_pos" %in% colnames(branch_meta)) mean(ATML1_pos, na.rm = TRUE) * 100 else NA_real_,
      .groups = "drop"
    )

  write.csv(cluster_summary,
            file.path(out_tab, paste0("v3_3_", branch_name, "_branch_cluster_timepoint_summary.csv")),
            row.names = FALSE)

  cluster_only_summary <- branch_meta |>
    dplyr::group_by(global_cluster) |>
    dplyr::summarise(
      n_cells = dplyr::n(),
      mean_pseudotime = mean(.data[[pt_col]], na.rm = TRUE),
      median_pseudotime = median(.data[[pt_col]], na.rm = TRUE),
      mean_dist_to_terminal = mean(.data[[paste0(branch_name, "_dist_to_terminal")]], na.rm = TRUE),
      pct_terminal_target = mean(.data[[paste0(branch_name, "_terminal_target")]], na.rm = TRUE) * 100,
      pct_XTH9_pos = if ("XTH9_pos" %in% colnames(branch_meta)) mean(XTH9_pos, na.rm = TRUE) * 100 else NA_real_,
      pct_WUS_pos = if ("WUS_pos" %in% colnames(branch_meta)) mean(WUS_pos, na.rm = TRUE) * 100 else NA_real_,
      pct_ATML1_pos = if ("ATML1_pos" %in% colnames(branch_meta)) mean(ATML1_pos, na.rm = TRUE) * 100 else NA_real_,
      .groups = "drop"
    ) |>
    dplyr::arrange(mean_pseudotime)

  write.csv(cluster_only_summary,
            file.path(out_tab, paste0("v3_3_", branch_name, "_branch_cluster_summary.csv")),
            row.names = FALSE)

  # cl10 subcluster summary for founder branch.
  if ("cl10_subcluster" %in% colnames(branch_meta)) {
    cl10_summary <- branch_meta |>
      dplyr::filter(!is.na(cl10_subcluster)) |>
      dplyr::group_by(cl10_subcluster) |>
      dplyr::summarise(
        n_cells = dplyr::n(),
        mean_pseudotime = mean(.data[[pt_col]], na.rm = TRUE),
        median_pseudotime = median(.data[[pt_col]], na.rm = TRUE),
        mean_dist_to_terminal = mean(.data[[paste0(branch_name, "_dist_to_terminal")]], na.rm = TRUE),
        pct_terminal_target = mean(.data[[paste0(branch_name, "_terminal_target")]], na.rm = TRUE) * 100,
        pct_XTH9_pos = if ("XTH9_pos" %in% colnames(branch_meta)) mean(XTH9_pos, na.rm = TRUE) * 100 else NA_real_,
        pct_WUS_pos = if ("WUS_pos" %in% colnames(branch_meta)) mean(WUS_pos, na.rm = TRUE) * 100 else NA_real_,
        pct_ATML1_pos = if ("ATML1_pos" %in% colnames(branch_meta)) mean(ATML1_pos, na.rm = TRUE) * 100 else NA_real_,
        .groups = "drop"
      )

    write.csv(cl10_summary,
              file.path(out_tab, paste0("v3_3_", branch_name, "_branch_cl10_subcluster_summary.csv")),
              row.names = FALSE)
  }

  # Early/mid/late bin comparison.
  branch_meta$pt_phase <- dplyr::case_when(
    is.na(branch_meta[[pt_col]]) ~ NA_character_,
    branch_meta[[pt_col]] <= 0.33 ~ "early",
    branch_meta[[pt_col]] <= 0.66 ~ "mid",
    TRUE ~ "late"
  )

  phase_scores <- branch_meta |>
    dplyr::filter(!is.na(pt_phase)) |>
    dplyr::select(cell, pt_phase, dplyr::all_of(score_cols)) |>
    tidyr::pivot_longer(
      cols = dplyr::all_of(score_cols),
      names_to = "score_name",
      values_to = "score"
    ) |>
    dplyr::group_by(pt_phase, score_name) |>
    dplyr::summarise(mean_score = mean(score, na.rm = TRUE),
                     .groups = "drop") |>
    dplyr::mutate(branch = branch_name)

  write.csv(phase_scores,
            file.path(out_tab, paste0("v3_3_", branch_name, "_branch_phase_scores.csv")),
            row.names = FALSE)

  # Figures
  emb <- as.data.frame(Embeddings(obj, reduction = paste0("umap_", branch_name)))
  colnames(emb)[1:2] <- c("UMAP_1", "UMAP_2")
  emb$cell <- rownames(emb)

  plot_meta <- branch_meta
  plot_meta$cell <- rownames(plot_meta)
  plot_df <- emb |>
    dplyr::left_join(plot_meta, by = "cell")

  if (make_umap_qc_plots) {
    pdf(file.path(out_fig, paste0("v3_3_", branch_name, "_branch_umap_qc.pdf")),
        width = 7, height = 6)

    print(
      ggplot(plot_df, aes(UMAP_1, UMAP_2, color = global_cluster)) +
        geom_point(size = 0.25) +
        theme_void(base_size = 11) +
        labs(title = paste0("V3.3 ", branch_name, " branch by global cluster"),
             color = "cluster")
    )

    print(
      ggplot(plot_df, aes(UMAP_1, UMAP_2, color = timepoint)) +
        geom_point(size = 0.25) +
        theme_void(base_size = 11) +
        labs(title = paste0("V3.3 ", branch_name, " branch by timepoint"),
             color = "timepoint")
    )

    print(
      ggplot(plot_df, aes(UMAP_1, UMAP_2, color = .data[[pt_col]])) +
        geom_point(size = 0.25) +
        theme_void(base_size = 11) +
        scale_color_viridis_c(option = "magma", na.value = "grey90") +
        labs(title = paste0("V3.3 ", branch_name, " branch pseudotime"),
             color = "pseudotime")
    )

    print(
      ggplot(plot_df, aes(UMAP_1, UMAP_2, color = .data[[paste0(branch_name, "_terminal_target")]])) +
        geom_point(size = 0.25) +
        theme_void(base_size = 11) +
        labs(title = paste0("V3.3 ", branch_name, " branch terminal target cells"),
             color = "target")
    )

    dev.off()
  }

  overlay_cols <- c(
    pt_col,
    paste0(branch_name, "_dist_to_terminal_plot"),
    "root_competence_score", "shoot_founder_score",
    "root_to_shoot_switch_score", "shell_mechanical_score",
    "epidermal_identity", "cuticle_lipid_surface", "cell_wall_mechanical",
    "module_U2_score", "module_U3_score", "module_U7_score",
    "module_U5_score", "module_U6_score",
    paste0(founder_shoot_symbols, "_expr"),
    paste0(root_competence_symbols, "_expr"),
    paste0(shell_epidermal_symbols, "_expr"),
    paste0(lipid_cuticle_symbols, "_expr"),
    paste0(myb31_symbols, "_expr")
  )
  overlay_cols <- intersect(overlay_cols, colnames(plot_df))

  plot_umap_continuous_safe_df(
    df = plot_df,
    value_cols = overlay_cols,
    x_col = "UMAP_1",
    y_col = "UMAP_2",
    output_pdf = file.path(out_fig, paste0("v3_3_", branch_name, "_branch_safe_umap_overlays.pdf"))
  )

  if (make_score_curve_plots && nrow(score_long) > 0) {
    keep_scores <- c(
      "root_competence_score", "shoot_founder_score", "root_to_shoot_switch_score",
      "shell_mechanical_score", "epidermal_identity", "cuticle_lipid_surface",
      "cell_wall_mechanical", "module_U2_score", "module_U3_score", "module_U7_score",
      "module_U5_score", "module_U6_score"
    )

    plot_scores <- score_long |>
      dplyr::filter(score_name %in% keep_scores) |>
      dplyr::mutate(pt_bin_num = as.numeric(sub("^B", "", pt_bin)))

    if (nrow(plot_scores) > 0) {
      p_scores <- ggplot(plot_scores,
                         aes(x = pt_bin_num, y = mean_score,
                             color = score_name, group = score_name)) +
        geom_line(linewidth = 1) +
        geom_point(size = 1.4) +
        theme_bw(base_size = 12) +
        labs(title = paste0("V3.3 ", branch_name, " branch scores along pseudotime"),
             x = "Pseudotime bin",
             y = "Mean score",
             color = "Score")

      ggsave(file.path(out_fig, paste0("v3_3_", branch_name, "_branch_scores_along_pseudotime.pdf")),
             p_scores, width = 12, height = 6)
    }
  }

  if (make_gene_curve_plots && nrow(gene_long) > 0) {
    keep_genes <- key_symbols

    plot_genes <- gene_long |>
      dplyr::filter(symbol %in% keep_genes) |>
      dplyr::mutate(pt_bin_num = as.numeric(sub("^B", "", pt_bin)))

    if (nrow(plot_genes) > 0) {
      p_genes <- ggplot(plot_genes,
                        aes(x = pt_bin_num, y = pct_expressing,
                            color = symbol, group = symbol)) +
        geom_line(linewidth = 0.9) +
        geom_point(size = 1.3) +
        theme_bw(base_size = 12) +
        labs(title = paste0("V3.3 ", branch_name, " branch gene positivity along pseudotime"),
             x = "Pseudotime bin",
             y = "% expressing",
             color = "Gene")

      ggsave(file.path(out_fig, paste0("v3_3_", branch_name, "_branch_key_gene_positivity_along_pseudotime.pdf")),
             p_genes, width = 12, height = 6)
    }
  }

  if (make_heatmaps && nrow(score_long) > 0) {
    keep_scores <- c(
      "root_competence_score", "shoot_founder_score", "root_to_shoot_switch_score",
      "shell_mechanical_score", "epidermal_identity", "cuticle_lipid_surface",
      "cell_wall_mechanical", "module_U2_score", "module_U3_score", "module_U7_score",
      "module_U5_score", "module_U6_score"
    )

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

      pdf(file.path(out_fig, paste0("v3_3_", branch_name, "_branch_score_heatmap_along_pseudotime.pdf")),
          width = 10, height = 6)
      pheatmap(mat_z,
               cluster_rows = TRUE,
               cluster_cols = FALSE,
               main = paste0("V3.3 ", branch_name, " branch score dynamics"))
      dev.off()
    }
  }

  saveRDS(obj, file.path(out_proc, paste0("AT_Shoot_rege_V3_3_", branch_name, "_branch_trajectory.rds")))

  list(
    object = obj,
    cluster_summary = cluster_only_summary,
    phase_scores = phase_scores,
    score_long = score_long,
    gene_long = gene_long
  )
}

# ------------------------------------------------------------------
# Run founder and shell branches
# ------------------------------------------------------------------

founder_branch_clusters <- c("4", "0", "3", "2", "17", "10", "11", "21", "5")
shell_branch_clusters <- c("4", "0", "2", "7", "19", "20", "23")

founder_res <- run_branch(
  obj_full = obj_full,
  branch_name = "founder",
  branch_clusters = founder_branch_clusters,
  root_clusters = c("4"),
  terminal_mode = "founder",
  exclude_features = exclude_features_full
)

shell_res <- run_branch(
  obj_full = obj_full,
  branch_name = "shell",
  branch_clusters = shell_branch_clusters,
  root_clusters = c("4"),
  terminal_mode = "shell",
  exclude_features = exclude_features_full
)

# ------------------------------------------------------------------
# Cross-branch comparison
# ------------------------------------------------------------------

founder_phase <- founder_res$phase_scores |>
  dplyr::mutate(branch = "founder")

shell_phase <- shell_res$phase_scores |>
  dplyr::mutate(branch = "shell")

phase_comparison <- dplyr::bind_rows(founder_phase, shell_phase)

write.csv(phase_comparison,
          file.path(out_tab, "v3_3_branch_phase_score_comparison.csv"),
          row.names = FALSE)

# Late-vs-early delta for each branch and score.
branch_delta <- phase_comparison |>
  tidyr::pivot_wider(names_from = pt_phase, values_from = mean_score) |>
  dplyr::mutate(
    late_minus_early = late - early,
    mid_minus_early = mid - early
  ) |>
  dplyr::arrange(branch, desc(late_minus_early))

write.csv(branch_delta,
          file.path(out_tab, "v3_3_branch_score_deltas_late_vs_early.csv"),
          row.names = FALSE)

# Compact cluster-level comparison.
founder_cluster <- founder_res$cluster_summary |>
  dplyr::mutate(branch = "founder")

shell_cluster <- shell_res$cluster_summary |>
  dplyr::mutate(branch = "shell")

branch_cluster_comparison <- dplyr::bind_rows(founder_cluster, shell_cluster)

write.csv(branch_cluster_comparison,
          file.path(out_tab, "v3_3_branch_cluster_summary_comparison.csv"),
          row.names = FALSE)

message("Done.")
message("Main outputs:")
message("  outputs/tables/v3_3_founder_branch_cluster_summary.csv")
message("  outputs/tables/v3_3_shell_branch_cluster_summary.csv")
message("  outputs/tables/v3_3_founder_branch_pseudotime_binned_scores.csv")
message("  outputs/tables/v3_3_shell_branch_pseudotime_binned_scores.csv")
message("  outputs/tables/v3_3_founder_branch_pseudotime_binned_gene_expression.csv")
message("  outputs/tables/v3_3_shell_branch_pseudotime_binned_gene_expression.csv")
message("  outputs/tables/v3_3_founder_branch_cl10_subcluster_summary.csv")
message("  outputs/tables/v3_3_branch_phase_score_comparison.csv")
message("  outputs/tables/v3_3_branch_score_deltas_late_vs_early.csv")
message("Figures:")
message("  outputs/figures/v3_3_founder_branch_umap_qc.pdf")
message("  outputs/figures/v3_3_shell_branch_umap_qc.pdf")
message("  outputs/figures/v3_3_founder_branch_scores_along_pseudotime.pdf")
message("  outputs/figures/v3_3_shell_branch_scores_along_pseudotime.pdf")
