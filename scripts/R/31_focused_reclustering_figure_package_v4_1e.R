#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(Matrix)
  library(grid)
})

# ------------------------------------------------------------------
# V4.1e Figure-quality UMAP package for focused reclustering
# Patch version: keep V4.1e highlight improvements but restore correct cluster color mapping; display C0/C4 labels without breaking cl-based palettes.
#
# Purpose:
#   Generate clean, publication-style UMAP panels from V4.0 focused
#   reclustering objects.
#
# This script does NOT perform new clustering, pseudotime inference, marker
# discovery, or module discovery. It only visualizes existing V4.0 results.
#
# Main analyses:
#   1. founder_core
#   2. shell_core
#   3. combined_bifurcation
#
# Supplementary sensitivity:
#   founder_with_cl2
#
# Key interpretation:
#   - founder_core: cl10/cl10_s2 founder-like compartment
#   - shell_core: XTH9/mechanical-shell-like compartment
#   - combined_bifurcation: separation between founder/late-shoot side and
#     XTH9/mechanical-side states
# ------------------------------------------------------------------

set.seed(123)

# ------------------------------------------------------------------
# User options
# ------------------------------------------------------------------

make_individual_panels <- TRUE
make_composite_panels <- TRUE
make_supplementary_founder_with_cl2 <- TRUE

point_size <- 0.13
point_alpha <- 0.88
label_size <- 3.2
png_dpi <- 400

# Larger legend symbols make cluster/color keys readable in composite figures.
legend_point_size <- 3.8
legend_text_size <- 9.5
legend_title_size <- 10.5
legend_key_cm <- 0.48

# Additional emphasis settings
highlight_background_size <- 0.11
highlight_true_size <- 0.42
positive_overlay_size <- 0.22
xth9_positive_threshold <- 0.05

# ------------------------------------------------------------------
# Inputs
# ------------------------------------------------------------------

branch_files <- c(
  founder_core = "data/processed/AT_Shoot_rege_V4_0_founder_core_focused_reclustered.rds",
  shell_core = "data/processed/AT_Shoot_rege_V4_0_shell_core_focused_reclustered.rds",
  combined_bifurcation = "data/processed/AT_Shoot_rege_V4_0_combined_bifurcation_focused_reclustered.rds",
  founder_with_cl2 = "data/processed/AT_Shoot_rege_V4_0_founder_with_cl2_focused_reclustered.rds"
)

out_tab <- "outputs/tables"
out_fig <- "outputs/figures/v4_1e"

dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------
# Plot settings
# ------------------------------------------------------------------

# Curated label whitelist avoids clutter while retaining biologically important
# clusters in main panels. Individual full-label panels can still be edited later.
cluster_label_whitelist <- list(
  founder_core = c("cl4", "cl0", "cl3", "cl10", "cl17", "cl11", "cl21", "cl5"),
  shell_core = c("cl4", "cl0", "cl19", "cl20", "cl23", "cl7", "cl2"),
  combined_bifurcation = c("cl4", "cl0", "cl3", "cl10", "cl17", "cl11", "cl21", "cl5",
                           "cl19", "cl20", "cl23", "cl7", "cl2"),
  founder_with_cl2 = c("cl4", "cl0", "cl3", "cl10", "cl17", "cl11", "cl21", "cl5", "cl2")
)

cluster_order <- c(
  "cl4", "cl0", "cl3", "cl10", "cl17", "cl11", "cl21", "cl5",
  "cl19", "cl20", "cl23", "cl7", "cl2",
  paste0("cl", 1:30)
) |>
  unique()

cluster_palette <- c(
  cl4  = "#6A3D9A",
  cl0  = "#E76F51",
  cl3  = "#4F86F7",
  cl10 = "#C49A00",
  cl17 = "#009E73",
  cl11 = "#7A9A01",
  cl21 = "#00A6A6",
  cl5  = "#CC79A7",
  cl19 = "#A6761D",
  cl20 = "#56B4E9",
  cl23 = "#007C91",
  cl7  = "#D81B60",
  cl2  = "#39B600"
)

timepoint_palette <- c(
  "D4-root"  = "#D73027",
  "D6-root"  = "#D98E04",
  "D8-root"  = "#1A9850",
  "D10-root" = "#00BFC4",
  "D14-root" = "#619CFF",
  "D16-root" = "#F564E3"
)

# Coarse-state colors use a color-blind-friendly semantic palette.
coarse_palette <- c(
  "early_competence_cl4_cl0" = "#0072B2",
  "transition_cl3" = "#56B4E9",
  "founder_late_shoot_side" = "#009E73",
  "XTH9_mechanical_side" = "#D55E00",
  "other" = "grey70"
)

binary_palette <- c(
  "FALSE" = "grey85",
  "TRUE" = "#009E73"
)

# ------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------

get_assay_data <- function(object, assay = "SCT") {
  tryCatch(
    GetAssayData(object, assay = assay, layer = "data"),
    error = function(e) GetAssayData(object, assay = assay, slot = "data")
  )
}

safe_numeric <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x[!is.finite(x)] <- NA_real_
  x
}

cap_for_plot <- function(x, probs = c(0.01, 0.99)) {
  x <- safe_numeric(x)
  ok <- is.finite(x)
  if (sum(ok) < 2) return(x)
  qs <- stats::quantile(x[ok], probs = probs, na.rm = TRUE)
  x[x < qs[1]] <- qs[1]
  x[x > qs[2]] <- qs[2]
  x
}

has_signal <- function(x) {
  x <- safe_numeric(x)
  x <- x[is.finite(x)]
  length(x) > 2 && length(unique(x)) > 1
}

find_umap_reduction <- function(obj, branch_name) {
  preferred <- paste0("umap_v4_", branch_name)
  if (preferred %in% names(obj@reductions)) return(preferred)

  candidates <- names(obj@reductions)[grepl("umap", names(obj@reductions), ignore.case = TRUE)]
  if (length(candidates) > 0) return(candidates[1])

  stop("No UMAP reduction found for branch: ", branch_name)
}

make_umap_df <- function(obj, branch_name) {
  red <- find_umap_reduction(obj, branch_name)
  emb <- as.data.frame(Embeddings(obj, reduction = red))
  colnames(emb)[1:2] <- c("UMAP_1", "UMAP_2")
  emb$cell <- rownames(emb)

  md <- obj@meta.data
  md$cell <- rownames(md)

  if (!"global_cluster" %in% colnames(md)) {
    md$global_cluster <- paste0("cl", as.character(md$seurat_clusters))
  }
  if (!"timepoint" %in% colnames(md) && "origin" %in% colnames(md)) {
    md$timepoint <- md$origin
  }
  if (!"v4_0_local_cluster" %in% colnames(md)) {
    md$v4_0_local_cluster <- NA_character_
  }

  df <- emb |>
    dplyr::left_join(md, by = "cell")

  df$global_cluster <- factor(as.character(df$global_cluster),
                              levels = intersect(cluster_order, unique(as.character(df$global_cluster))))

  df$global_cluster_display <- gsub("^cl", "C", as.character(df$global_cluster))
  df$global_cluster_display <- factor(
    df$global_cluster_display,
    levels = gsub("^cl", "C", intersect(cluster_order, unique(as.character(df$global_cluster))))
  )

  df$coarse_state <- dplyr::case_when(
    as.character(df$global_cluster) %in% c("cl4", "cl0") ~ "early_competence_cl4_cl0",
    as.character(df$global_cluster) %in% c("cl3") ~ "transition_cl3",
    as.character(df$global_cluster) %in% c("cl10", "cl17", "cl11", "cl21", "cl5") ~ "founder_late_shoot_side",
    as.character(df$global_cluster) %in% c("cl19", "cl20", "cl23", "cl7", "cl2") ~ "XTH9_mechanical_side",
    TRUE ~ "other"
  )
  df$coarse_state <- factor(df$coarse_state, levels = names(coarse_palette))

  df
}


extract_reduction_provenance <- function(obj, branch_name) {
  red <- find_umap_reduction(obj, branch_name)
  red_obj <- obj@reductions[[red]]

  data.frame(
    branch = branch_name,
    n_cells = ncol(obj),
    n_features = nrow(obj),
    reductions_available = paste(names(obj@reductions), collapse = ";"),
    umap_reduction_used = red,
    umap_key = tryCatch(red_obj@key, error = function(e) NA_character_),
    umap_dimensions = tryCatch(ncol(Embeddings(obj, reduction = red)), error = function(e) NA_integer_),
    commands_recorded = paste(names(obj@commands), collapse = ";"),
    default_assay = DefaultAssay(obj),
    seurat_version = as.character(utils::packageVersion("Seurat")),
    ggplot2_version = as.character(utils::packageVersion("ggplot2")),
    note = "V4.1e only visualizes existing V4.0 reductions; see V4.0 script for PCA/neighbor/UMAP construction.",
    stringsAsFactors = FALSE
  )
}


cluster_centroids <- function(df,
                              group_col = "global_cluster",
                              label_whitelist = NULL,
                              use_display_label = TRUE) {
  out <- df |>
    dplyr::filter(!is.na(.data[[group_col]])) |>
    dplyr::group_by(.data[[group_col]]) |>
    dplyr::summarise(
      UMAP_1 = median(UMAP_1, na.rm = TRUE),
      UMAP_2 = median(UMAP_2, na.rm = TRUE),
      n = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::filter(n >= 20) |>
    dplyr::rename(label_internal = !!group_col) |>
    dplyr::mutate(label_internal = as.character(label_internal))

  # Use scalar base-R if/else, not dplyr::if_else().
  # group_col is a single string, while label_internal is a vector.
  if (use_display_label && group_col == "global_cluster") {
    out$label <- gsub("^cl", "C", out$label_internal)
  } else {
    out$label <- out$label_internal
  }

  if (!is.null(label_whitelist)) {
    out <- out |>
      dplyr::filter(label_internal %in% label_whitelist | label %in% label_whitelist)
  }

  out
}

base_umap_theme <- function() {
  theme_classic(base_size = 11) +
    theme(
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 8),
      legend.title = element_text(size = legend_title_size),
      legend.text = element_text(size = legend_text_size),
      legend.key.height = grid::unit(legend_key_cm, "cm"),
      legend.key.width = grid::unit(legend_key_cm, "cm"),
      plot.title = element_text(size = 12, face = "bold"),
      plot.subtitle = element_text(size = 9, color = "grey30")
    )
}

plot_umap_discrete <- function(df, group_col, title, subtitle = NULL,
                               palette = NULL, label_clusters = TRUE,
                               legend_title = NULL,
                               label_whitelist = NULL) {
  p <- ggplot(df, aes(x = UMAP_1, y = UMAP_2, color = .data[[group_col]])) +
    geom_point(size = point_size, alpha = point_alpha) +
    base_umap_theme() +
    labs(title = title, subtitle = subtitle, color = legend_title %||% group_col)

  if (!is.null(palette)) {
    if (group_col == "global_cluster") {
      p <- p + scale_color_manual(
        values = palette,
        na.value = "grey85",
        labels = function(x) gsub("^cl", "C", x)
      )
    } else {
      p <- p + scale_color_manual(values = palette, na.value = "grey85")
    }
  }

  p <- p +
    guides(
      color = guide_legend(
        override.aes = list(size = legend_point_size, alpha = 1)
      )
    )

  if (label_clusters && group_col == "global_cluster") {
    cent <- cluster_centroids(df, group_col, label_whitelist = label_whitelist)
    p <- p +
      geom_text(
        data = cent,
        aes(x = UMAP_1, y = UMAP_2, label = label),
        inherit.aes = FALSE,
        size = label_size,
        color = "black",
        fontface = "bold"
      )
  }

  p
}

plot_umap_continuous <- function(df, value_col, title, subtitle = NULL,
                                 legend_title = "value",
                                 option = "magma") {
  if (!value_col %in% colnames(df)) return(NULL)

  vals <- safe_numeric(df[[value_col]])
  if (!has_signal(vals)) return(NULL)

  pdat <- df
  pdat$value_plot <- cap_for_plot(vals)

  ggplot(pdat, aes(x = UMAP_1, y = UMAP_2, color = value_plot)) +
    geom_point(size = point_size, alpha = point_alpha) +
    scale_color_viridis_c(option = option, na.value = "grey85") +
    base_umap_theme() +
    labs(title = title, subtitle = subtitle, color = legend_title)
}

plot_umap_continuous_with_positive_overlay <- function(
  df, value_col, title, subtitle = NULL,
  legend_title = "value", option = "magma",
  positive_threshold = 0, positive_size = positive_overlay_size
) {
  if (!value_col %in% colnames(df)) return(NULL)

  vals <- safe_numeric(df[[value_col]])
  if (!has_signal(vals)) return(NULL)

  pdat <- df
  pdat$value_plot <- cap_for_plot(vals)
  pdat$is_positive <- is.finite(vals) & vals > positive_threshold

  ggplot(pdat, aes(x = UMAP_1, y = UMAP_2, color = value_plot)) +
    geom_point(size = point_size, alpha = point_alpha) +
    geom_point(
      data = subset(pdat, is_positive),
      aes(x = UMAP_1, y = UMAP_2, color = value_plot),
      inherit.aes = FALSE,
      size = positive_size,
      alpha = 0.98
    ) +
    scale_color_viridis_c(option = option, na.value = "grey85") +
    base_umap_theme() +
    labs(title = title, subtitle = subtitle, color = legend_title)
}

plot_umap_highlight <- function(df, flag_col, title, subtitle = NULL,
                                true_color = "#009E73",
                                legend_title = NULL) {
  if (!flag_col %in% colnames(df)) return(NULL)

  flag <- as.character(df[[flag_col]])
  flag[is.na(flag)] <- "FALSE"
  flag <- ifelse(flag %in% c("TRUE", "True", "true", "1"), "TRUE", "FALSE")
  pdat <- df
  pdat$flag <- factor(flag, levels = c("FALSE", "TRUE"))

  ggplot(pdat, aes(x = UMAP_1, y = UMAP_2, color = flag)) +
    geom_point(alpha = 0, size = 0.01) +
    geom_point(
      data = subset(pdat, flag == "FALSE"),
      aes(x = UMAP_1, y = UMAP_2),
      inherit.aes = FALSE,
      color = "grey85",
      size = highlight_background_size,
      alpha = 0.75
    ) +
    geom_point(
      data = subset(pdat, flag == "TRUE"),
      aes(x = UMAP_1, y = UMAP_2),
      inherit.aes = FALSE,
      color = true_color,
      size = highlight_true_size,
      alpha = 0.98
    ) +
    scale_color_manual(values = c("FALSE" = "grey85", "TRUE" = true_color)) +
    guides(color = guide_legend(override.aes = list(size = legend_point_size, alpha = 1))) +
    base_umap_theme() +
    labs(title = title, subtitle = subtitle, color = legend_title %||% flag_col)
}

save_plot_both <- function(plot, file_stem, width = 5.5, height = 4.8) {
  if (is.null(plot)) return(NULL)

  pdf_path <- file.path(out_fig, paste0(file_stem, ".pdf"))
  png_path <- file.path(out_fig, paste0(file_stem, ".png"))

  ggsave(pdf_path, plot, width = width, height = height, units = "in")
  ggsave(png_path, plot, width = width, height = height, units = "in", dpi = png_dpi)

  data.frame(
    file_stem = file_stem,
    pdf = pdf_path,
    png = png_path,
    stringsAsFactors = FALSE
  )
}

`%||%` <- function(x, y) if (is.null(x)) y else x

find_score_col <- function(df, pattern) {
  hits <- grep(pattern, colnames(df), value = TRUE)
  if (length(hits) == 0) return(NA_character_)
  hits[1]
}

make_composite_if_available <- function(plot_list, file_stem, width = 11, height = 8) {
  plot_list <- plot_list[!vapply(plot_list, is.null, logical(1))]
  if (length(plot_list) == 0) return(NULL)

  if (!requireNamespace("patchwork", quietly = TRUE)) {
    message("patchwork is not installed; skipping composite: ", file_stem)
    return(NULL)
  }

  composed <- patchwork::wrap_plots(plot_list, ncol = 2)

  pdf_path <- file.path(out_fig, paste0(file_stem, ".pdf"))
  png_path <- file.path(out_fig, paste0(file_stem, ".png"))

  ggsave(pdf_path, composed, width = width, height = height, units = "in")
  ggsave(png_path, composed, width = width, height = height, units = "in", dpi = png_dpi)

  data.frame(
    file_stem = file_stem,
    pdf = pdf_path,
    png = png_path,
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------------
# Read branch objects
# ------------------------------------------------------------------

available_branches <- names(branch_files)[file.exists(branch_files)]

if (length(available_branches) == 0) {
  stop("No V4.0 focused reclustered RDS files were found.")
}

objects <- list()
umap_dfs <- list()
reduction_provenance <- list()

for (bn in available_branches) {
  message("Reading branch object: ", bn, " <- ", branch_files[[bn]])
  obj <- readRDS(branch_files[[bn]])
  DefaultAssay(obj) <- "SCT"
  objects[[bn]] <- obj
  umap_dfs[[bn]] <- make_umap_df(obj, bn)
  reduction_provenance[[bn]] <- extract_reduction_provenance(obj, bn)
}

reduction_provenance_df <- dplyr::bind_rows(reduction_provenance)
write.csv(
  reduction_provenance_df,
  file.path(out_tab, "v4_1e_reduction_provenance.csv"),
  row.names = FALSE
)

plotting_parameters <- data.frame(
  parameter = c("point_size", "point_alpha", "label_size", "png_dpi",
                "legend_point_size", "legend_text_size", "legend_title_size",
                "legend_key_cm", "highlight_background_size", "highlight_true_size",
                "positive_overlay_size", "xth9_positive_threshold",
                "continuous_scale_capping", "cluster_label_strategy",
                "cluster_display_label_style", "main_coarse_palette", "script_role"),
  value = c(as.character(point_size), as.character(point_alpha),
            as.character(label_size), as.character(png_dpi),
            as.character(legend_point_size), as.character(legend_text_size),
            as.character(legend_title_size), as.character(legend_key_cm),
            as.character(highlight_background_size), as.character(highlight_true_size),
            as.character(positive_overlay_size), as.character(xth9_positive_threshold),
            "1st and 99th percentiles for visualization only",
            "curated whitelist of biologically important clusters",
            "legend and cluster text labels display C0/C4... while colors and internal metadata retain cl0/cl4...",
            paste(names(coarse_palette), coarse_palette, sep = "=", collapse = ";"),
            "visualization only; no new clustering, trajectory, or marker discovery"),
  stringsAsFactors = FALSE
)
write.csv(
  plotting_parameters,
  file.path(out_tab, "v4_1e_plotting_parameters.csv"),
  row.names = FALSE
)

methods_note <- c(
  "V4.1e focused UMAP visualization methods note",
  "",
  "This script visualizes focused V4.0 reclustering objects only. It does not perform new clustering, trajectory inference, marker discovery, or module discovery.",
  "UMAP coordinates are read from the V4.0 Seurat objects and reused as fixed manifolds for post-hoc overlays.",
  "Candidate-gene and signature overlays are used only for interpretation. They were not used by V4.1e to define the manifold.",
  "Continuous overlays are capped at the 1st and 99th percentiles for visualization only; the underlying values are not modified.",
  "Cluster labels are shown using a curated whitelist to reduce label clutter while retaining biologically important clusters.",
  "For manuscript Methods, cite the V4.0 script for the upstream PCA, neighbor graph, clustering, and UMAP construction parameters."
)
methods_note <- c(methods_note, "", "V4.1e change: WUS UMAP was not used in the main composites because WUS is sparse and visually weak on continuous UMAP overlays. Main composites instead show cl10_s2 cell highlights, while WUS remains available as an individual overlay and should be shown as a cl10-subcluster dot/bar plot.", "Legend color points were enlarged for readability in composite figures.", "V4.1e additionally uses more distinct cluster colors, emphasizes cl10_s2 TRUE cells with larger highlight points, overlays XTH9-positive cells with slightly larger points, and displays cluster labels as C0/C4... rather than cl0/cl4... in figure panels.")
writeLines(methods_note, file.path(out_tab, "v4_1e_methods_note.txt"))

# ------------------------------------------------------------------
# Generate individual panels
# ------------------------------------------------------------------

manifest <- list()

for (bn in available_branches) {
  if (bn == "founder_with_cl2" && !make_supplementary_founder_with_cl2) next

  df <- umap_dfs[[bn]]

  prefix <- paste0("v4_1e_", bn)

  founder_sig <- find_score_col(df, "cl10s2_founder_core_vs_shell_terminal.*score")
  shell_sig <- find_score_col(df, "shell_terminal_vs_cl10s2_founder_core.*score")
  cl10s2_sig <- find_score_col(df, "founder_cl10s2_vs_cl10s0s1.*score")

  p_cluster <- plot_umap_discrete(
    df,
    group_col = "global_cluster",
    title = paste0("V4.1e ", bn, ": original clusters"),
    subtitle = "Focused reclustering UMAP",
    palette = cluster_palette,
    label_clusters = TRUE,
    legend_title = "cluster",
    label_whitelist = cluster_label_whitelist[[bn]]
  )

  p_time <- plot_umap_discrete(
    df,
    group_col = "timepoint",
    title = paste0("V4.1e ", bn, ": timepoints"),
    subtitle = "Focused reclustering UMAP",
    palette = timepoint_palette,
    label_clusters = FALSE,
    legend_title = "timepoint"
  )

  p_local <- plot_umap_discrete(
    df,
    group_col = "v4_0_local_cluster",
    title = paste0("V4.1e ", bn, ": local reclustered states"),
    subtitle = "Resolution 0.4 local clusters",
    palette = NULL,
    label_clusters = FALSE,
    legend_title = "local cluster"
  )

  p_coarse <- plot_umap_discrete(
    df,
    group_col = "coarse_state",
    title = paste0("V4.1e ", bn, ": coarse biological state"),
    subtitle = "Founder-side vs XTH9/mechanical-side grouping",
    palette = coarse_palette,
    label_clusters = FALSE,
    legend_title = "state"
  )

  p_pt <- plot_umap_continuous(
    df,
    value_col = "v4_0_root_pseudotime",
    title = paste0("V4.1e ", bn, ": graph pseudotime"),
    subtitle = "Rooted from cl4/D4-like cells",
    legend_title = "pseudotime",
    option = "magma"
  )

  p_bias <- plot_umap_continuous(
    df,
    value_col = "v4_0_terminal_bias_shell_minus_founder_plot",
    title = paste0("V4.1e ", bn, ": terminal bias"),
    subtitle = "Positive values are closer to founder than shell",
    legend_title = "shell - founder",
    option = "viridis"
  )

  p_founder_sig <- if (!is.na(founder_sig)) {
    plot_umap_continuous(
      df,
      value_col = founder_sig,
      title = paste0("V4.1e ", bn, ": cl10_s2 founder signature"),
      subtitle = "V3.4 signature overlay only",
      legend_title = "score",
      option = "mako"
    )
  } else NULL

  p_shell_sig <- if (!is.na(shell_sig)) {
    plot_umap_continuous(
      df,
      value_col = shell_sig,
      title = paste0("V4.1e ", bn, ": XTH9/shell signature"),
      subtitle = "V3.4 signature overlay only",
      legend_title = "score",
      option = "rocket"
    )
  } else NULL

  p_cl10s2_sig <- if (!is.na(cl10s2_sig)) {
    plot_umap_continuous(
      df,
      value_col = cl10s2_sig,
      title = paste0("V4.1e ", bn, ": cl10_s2 vs other cl10 signature"),
      subtitle = "V3.4 signature overlay only",
      legend_title = "score",
      option = "mako"
    )
  } else NULL

  # Key individual gene overlays using metadata *_expr columns.
  gene_plot <- function(symbol, option = "magma") {
    col <- paste0(symbol, "_expr")
    plot_umap_continuous(
      df,
      value_col = col,
      title = paste0("V4.1e ", bn, ": ", symbol),
      subtitle = "Post-hoc gene-expression overlay",
      legend_title = "expr",
      option = option
    )
  }

  p_wus <- gene_plot("WUS", option = "mako")
  p_atml1 <- gene_plot("ATML1", option = "mako")
  p_pdf2 <- gene_plot("PDF2", option = "mako")
  p_xth9 <- plot_umap_continuous_with_positive_overlay(
    df,
    value_col = "XTH9_expr",
    title = paste0("V4.1e ", bn, ": XTH9"),
    subtitle = "Post-hoc gene-expression overlay with larger XTH9-positive dots",
    legend_title = "expr",
    option = "rocket",
    positive_threshold = xth9_positive_threshold,
    positive_size = positive_overlay_size
  )
  p_far2 <- gene_plot("FAR2", option = "mako")
  p_lacs1 <- gene_plot("LACS1", option = "mako")
  p_abcg12 <- gene_plot("ABCG12", option = "mako")

  p_cl10s2_highlight <- plot_umap_highlight(
    df,
    flag_col = "cl10_subcluster",
    title = paste0("V4.1e ", bn, ": cl10_s2 cells"),
    subtitle = "Shown only where cl10 subcluster labels are available",
    true_color = "#008B8B",
    legend_title = "cl10_s2"
  )

  # Override cl10_s2 flag if cl10_subcluster is categorical.
  if ("cl10_subcluster" %in% colnames(df)) {
    tmp <- df
    tmp$cl10_s2_flag <- tmp$cl10_subcluster == "cl10_s2"
    p_cl10s2_highlight <- plot_umap_highlight(
      tmp,
      flag_col = "cl10_s2_flag",
      title = paste0("V4.1e ", bn, ": cl10_s2 cells"),
      subtitle = "Rare founder-like subcluster",
      true_color = "#008B8B",
      legend_title = "cl10_s2"
    )
  }

  panels <- list(
    cluster = p_cluster,
    timepoint = p_time,
    local_cluster = p_local,
    coarse_state = p_coarse,
    pseudotime = p_pt,
    terminal_bias = p_bias,
    founder_signature = p_founder_sig,
    shell_signature = p_shell_sig,
    cl10s2_signature = p_cl10s2_sig,
    cl10s2_highlight = p_cl10s2_highlight,
    WUS = p_wus,
    ATML1 = p_atml1,
    PDF2 = p_pdf2,
    XTH9 = p_xth9,
    FAR2 = p_far2,
    LACS1 = p_lacs1,
    ABCG12 = p_abcg12
  )

  if (make_individual_panels) {
    for (nm in names(panels)) {
      out <- save_plot_both(
        panels[[nm]],
        file_stem = paste0(prefix, "_", nm),
        width = 5.5,
        height = 4.8
      )
      if (!is.null(out)) manifest[[length(manifest) + 1]] <- out
    }
  }

  if (make_composite_panels) {
    main_list <- list(p_cluster, p_time, p_coarse, p_pt, p_founder_sig, p_shell_sig)
    out <- make_composite_if_available(
      main_list,
      file_stem = paste0(prefix, "_main_composite"),
      width = 11,
      height = 13
    )
    if (!is.null(out)) manifest[[length(manifest) + 1]] <- out

    gene_list <- list(p_wus, p_atml1, p_pdf2, p_xth9, p_far2, p_lacs1, p_abcg12, p_cl10s2_highlight)
    out <- make_composite_if_available(
      gene_list,
      file_stem = paste0(prefix, "_key_gene_composite"),
      width = 11,
      height = 13
    )
    if (!is.null(out)) manifest[[length(manifest) + 1]] <- out
  }
}

# ------------------------------------------------------------------
# Dedicated main figure candidates
# ------------------------------------------------------------------

if ("combined_bifurcation" %in% available_branches && make_composite_panels) {
  df <- umap_dfs[["combined_bifurcation"]]

  founder_sig <- find_score_col(df, "cl10s2_founder_core_vs_shell_terminal.*score")
  shell_sig <- find_score_col(df, "shell_terminal_vs_cl10s2_founder_core.*score")

  pA <- plot_umap_discrete(
    df, "global_cluster",
    title = "A  Combined focused UMAP",
    subtitle = "Original global clusters",
    palette = cluster_palette,
    label_clusters = TRUE,
    legend_title = "cluster",
    label_whitelist = cluster_label_whitelist[["combined_bifurcation"]]
  )

  pB <- plot_umap_discrete(
    df, "coarse_state",
    title = "B  Founder-side vs mechanical-side compartments",
    subtitle = "Coarse state grouping from V4.0",
    palette = coarse_palette,
    label_clusters = FALSE,
    legend_title = "state"
  )

  pC <- if (!is.na(founder_sig)) {
    plot_umap_continuous(
      df, founder_sig,
      title = "C  cl10_s2 founder signature",
      subtitle = "Highest on founder/late-shoot side",
      legend_title = "score",
      option = "mako"
    )
  } else NULL

  pD <- if (!is.na(shell_sig)) {
    plot_umap_continuous(
      df, shell_sig,
      title = "D  XTH9/shell signature",
      subtitle = "Highest on mechanical-shell side",
      legend_title = "score",
      option = "rocket"
    )
  } else NULL

  pE <- plot_umap_continuous_with_positive_overlay(
    df, "XTH9_expr",
    title = "E  XTH9 expression",
    subtitle = "Mechanical-shell candidate marker; XTH9-positive cells are shown slightly larger",
    legend_title = "expr",
    option = "rocket",
    positive_threshold = xth9_positive_threshold,
    positive_size = positive_overlay_size
  )

  # WUS is very sparse and visually weak on UMAP.
  # Use cl10_s2 highlight as the main panel; WUS remains available as an
  # individual overlay and is better shown as a dot/bar plot by cl10 subcluster.
  df_cl10 <- df
  if ("cl10_subcluster" %in% colnames(df_cl10)) {
    df_cl10$cl10_s2_flag <- df_cl10$cl10_subcluster == "cl10_s2"
  } else {
    df_cl10$cl10_s2_flag <- FALSE
  }

  pF <- plot_umap_highlight(
    df_cl10,
    flag_col = "cl10_s2_flag",
    title = "F  cl10_s2 founder-like cells",
    subtitle = "Rare founder-like subcluster",
    true_color = "#009E73",
    legend_title = "cl10_s2"
  )

  out <- make_composite_if_available(
    list(pA, pB, pC, pD, pE, pF),
    file_stem = "v4_1e_MAIN_combined_bifurcation_six_panel",
    width = 12,
    height = 13
  )
  if (!is.null(out)) manifest[[length(manifest) + 1]] <- out
}

if ("founder_core" %in% available_branches && "shell_core" %in% available_branches && make_composite_panels) {
  df_f <- umap_dfs[["founder_core"]]
  df_s <- umap_dfs[["shell_core"]]

  founder_sig <- find_score_col(df_f, "cl10s2_founder_core_vs_shell_terminal.*score")
  shell_sig <- find_score_col(df_s, "shell_terminal_vs_cl10s2_founder_core.*score")

  p1 <- plot_umap_discrete(
    df_f, "global_cluster",
    title = "A  Founder-focused local manifold",
    subtitle = "cl2 excluded from main founder analysis",
    palette = cluster_palette,
    label_clusters = TRUE,
    legend_title = "cluster",
    label_whitelist = cluster_label_whitelist[["founder_core"]]
  )

  p2 <- if (!is.na(founder_sig)) {
    plot_umap_continuous(
      df_f, founder_sig,
      title = "B  cl10_s2 founder signature",
      subtitle = "Post-hoc overlay",
      legend_title = "score",
      option = "mako"
    )
  } else NULL

  df_f_cl10 <- df_f
  if ("cl10_subcluster" %in% colnames(df_f_cl10)) {
    df_f_cl10$cl10_s2_flag <- df_f_cl10$cl10_subcluster == "cl10_s2"
  } else {
    df_f_cl10$cl10_s2_flag <- FALSE
  }

  p3 <- plot_umap_highlight(
    df_f_cl10,
    flag_col = "cl10_s2_flag",
    title = "C  cl10_s2 in founder-focused manifold",
    subtitle = "Rare founder-like subcluster; WUS is shown in individual overlays",
    true_color = "#009E73",
    legend_title = "cl10_s2"
  )

  p4 <- plot_umap_discrete(
    df_s, "global_cluster",
    title = "D  Shell-focused local manifold",
    subtitle = "XTH9/mechanical-side analysis space",
    palette = cluster_palette,
    label_clusters = TRUE,
    legend_title = "cluster",
    label_whitelist = cluster_label_whitelist[["shell_core"]]
  )

  p5 <- if (!is.na(shell_sig)) {
    plot_umap_continuous(
      df_s, shell_sig,
      title = "E  XTH9/shell signature",
      subtitle = "Post-hoc overlay",
      legend_title = "score",
      option = "rocket"
    )
  } else NULL

  p6 <- plot_umap_continuous_with_positive_overlay(
    df_s, "XTH9_expr",
    title = "F  XTH9 in shell-focused manifold",
    subtitle = "Mechanical-shell candidate marker; XTH9-positive cells are shown slightly larger",
    legend_title = "expr",
    option = "rocket",
    positive_threshold = xth9_positive_threshold,
    positive_size = positive_overlay_size
  )

  out <- make_composite_if_available(
    list(p1, p2, p3, p4, p5, p6),
    file_stem = "v4_1e_MAIN_founder_vs_shell_six_panel",
    width = 12,
    height = 13
  )
  if (!is.null(out)) manifest[[length(manifest) + 1]] <- out
}

# ------------------------------------------------------------------
# Output manifest and feature summary
# ------------------------------------------------------------------

if (length(manifest) > 0) {
  manifest_df <- dplyr::bind_rows(manifest)
} else {
  manifest_df <- data.frame()
}

write.csv(
  manifest_df,
  file.path(out_tab, "v4_1e_figure_manifest.csv"),
  row.names = FALSE
)

feature_availability <- dplyr::bind_rows(lapply(names(umap_dfs), function(bn) {
  df <- umap_dfs[[bn]]
  data.frame(
    branch = bn,
    feature = c(
      "WUS_expr", "ATML1_expr", "PDF2_expr", "XTH9_expr",
      "FAR2_expr", "LACS1_expr", "ABCG12_expr",
      grep("^sig_.*_score$", colnames(df), value = TRUE)
    ),
    available = c(
      c("WUS_expr", "ATML1_expr", "PDF2_expr", "XTH9_expr",
        "FAR2_expr", "LACS1_expr", "ABCG12_expr") %in% colnames(df),
      rep(TRUE, length(grep("^sig_.*_score$", colnames(df), value = TRUE)))
    ),
    stringsAsFactors = FALSE
  )
}))

write.csv(
  feature_availability,
  file.path(out_tab, "v4_1e_feature_availability.csv"),
  row.names = FALSE
)

message("Done.")
message("Main outputs:")
message("  outputs/tables/v4_1e_figure_manifest.csv")
message("  outputs/tables/v4_1e_feature_availability.csv")
message("Figures are in:")
message("  outputs/figures/v4_1e/")
message("Recommended main composites, if patchwork is installed:")
message("  outputs/figures/v4_1e/v4_1e_MAIN_combined_bifurcation_six_panel.pdf")
message("  outputs/figures/v4_1e/v4_1e_MAIN_founder_vs_shell_six_panel.pdf")
