#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 91_figure4_step3_slingshot_corridor_validation_mutate_fix.R
#
# Figure 4 Step 3: independent trajectory-method validation of the
# C19 -> C7/C16 -> C10 core corridor.
#
# Purpose:
#   Validate the Figure 3 graph-distance transition corridor using an
#   independent trajectory method, with Slingshot as the primary method and
#   Monocle3 as an optional sensitivity analysis if installed.
#
# Questions:
#   1. Does Slingshot support a C19-to-C10 trajectory through C7/C16?
#   2. Does Slingshot infer one lineage or multiple/branching lineages?
#   3. Does Slingshot pseudotime agree with Figure 3 graph-distance pseudotime?
#   4. How do clusters and time points distribute along Slingshot pseudotime?
#   5. Do early/intermediate/late gene programs behave consistently along an
#      independent trajectory ordering?
#
# Guardrails:
#   - No reclustering for defining the main corridor.
#   - Slingshot uses existing focused corridor UMAP and original global cluster labels.
#   - Candidate markers are not used for trajectory inference.
#   - Monocle3 is optional and used only as sensitivity analysis.
#
# Inputs:
#   outputs/tables/Figure3_transition_corridor_step2_v2/Fig3_step2_cell_scores_all_spaces.csv
#   data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds
#   optional:
#     outputs/tables/Figure4_step2_intermediate_specific_programs_v2_filter_fix/
#       Fig4_step2_intermediate_specific_gene_sets.csv
#
# Outputs:
#   outputs/figures/manuscript_figures/Figure4_step3_slingshot_corridor_validation_mutate_fix/
#   outputs/tables/Figure4_step3_slingshot_corridor_validation_mutate_fix/
# -------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
  library(patchwork)
  library(tibble)
  })

set.seed(123)

# -------------------------------------------------------------------------
# User options
# -------------------------------------------------------------------------

figure_font <- "Arial"
png_dpi <- 600

corridor_space_use <- "core"
core_clusters <- c("C19", "C7", "C16", "C10")
start_cluster <- "C19"
end_cluster <- "C10"

n_slingshot_bins <- 10
slingshot_bin_levels <- paste0("S", seq_len(n_slingshot_bins))

# Program score options
top_genes_per_program <- 120
program_sets_to_plot <- c(
  "B3_B4_enriched",
  "B5_B7_enriched",
  "B3_B7_intermediate_enriched",
  "C7_enriched",
  "C16_enriched",
  "C7_C16_intermediate_enriched",
  "C10_late_enriched"
)

out_fig_dir <- file.path("outputs", "figures", "manuscript_figures", "Figure4_step3_slingshot_corridor_validation_mutate_fix")
out_table_dir <- file.path("outputs", "tables", "Figure4_step3_slingshot_corridor_validation_mutate_fix")
dir.create(out_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table_dir, recursive = TRUE, showWarnings = FALSE)

rds_candidates <- c(
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"),
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed.rds"),
  file.path("data", "raw", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014.rds")
)

corridor_cell_score_candidates <- c(
  file.path("outputs", "tables", "Figure3_transition_corridor_step2_v2", "Fig3_step2_cell_scores_all_spaces.csv"),
  file.path("outputs", "tables", "Figure3_transition_corridor_step2", "Fig3_step2_cell_scores_all_spaces.csv"),
  file.path("outputs", "tables", "Figure3_transition_corridor_main_v11e", "Figure3_source_panels_C_D_core_corridor_cells.csv"),
  file.path("outputs", "tables", "Figure3_transition_corridor_main_v11c", "Figure3_source_panels_C_D_core_corridor_cells.csv"),
  file.path("outputs", "tables", "Figure3_transition_corridor_main_v11b", "Figure3_source_panels_C_D_core_corridor_cells.csv")
)

program_gene_set_candidates <- c(
  file.path("outputs", "tables", "Figure4_step2_intermediate_specific_programs_v2_filter_fix", "Fig4_step2_intermediate_specific_gene_sets.csv"),
  file.path("outputs", "tables", "Figure4_step2_intermediate_specific_programs", "Fig4_step2_intermediate_specific_gene_sets.csv"),
  file.path("outputs", "tables", "Figure4_step1_dynamic_corridor_programs_v2_intermediate_focus", "Fig4_step1_dynamic_gene_modules.csv")
)

# -------------------------------------------------------------------------
# Helper functions
# -------------------------------------------------------------------------

message2 <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

find_first_existing <- function(paths, label = "file", required = TRUE) {
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0) {
    if (required) {
      stop("Could not find ", label, ". Tried:\n  ", paste(paths, collapse = "\n  "), call. = FALSE)
    } else {
      return(NA_character_)
    }
  }
  hit[[1]]
}

get_data_matrix <- function(obj, assay = DefaultAssay(obj)) {
  tryCatch(
    GetAssayData(obj, assay = assay, layer = "data"),
    error = function(e) GetAssayData(obj, assay = assay, slot = "data")
  )
}

get_counts_matrix <- function(obj, assay = DefaultAssay(obj)) {
  tryCatch(
    GetAssayData(obj, assay = assay, layer = "counts"),
    error = function(e) {
      tryCatch(
        GetAssayData(obj, assay = assay, slot = "counts"),
        error = function(e2) get_data_matrix(obj, assay = assay)
      )
    }
  )
}

normalize_feature <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.\\d+$", "", x)
  toupper(x)
}

base_theme <- function(base_size = 7.6) {
  theme_classic(base_size = base_size, base_family = figure_font) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1),
      legend.title = element_text(size = base_size - 0.5, hjust = 0),
      legend.text = element_text(size = base_size - 1),
      strip.background = element_rect(fill = "grey92", color = NA),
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

safe_cor <- function(x, y, method = "spearman") {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 5) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = method))
}

make_bins_quantile <- function(x, n = 10, prefix = "S") {
  out <- rep(NA_character_, length(x))
  ok <- is.finite(x)
  if (sum(ok) == 0) return(factor(out, levels = paste0(prefix, seq_len(n))))
  ranks <- rank(x[ok], ties.method = "average")
  bin <- ceiling(ranks / max(ranks) * n)
  bin[bin < 1] <- 1
  bin[bin > n] <- n
  out[ok] <- paste0(prefix, bin)
  factor(out, levels = paste0(prefix, seq_len(n)))
}

# -------------------------------------------------------------------------
# Read inputs
# -------------------------------------------------------------------------

if (!requireNamespace("slingshot", quietly = TRUE)) {
  stop(
    "The 'slingshot' package is required for the primary analysis but is not installed.\n",
    "Install in R with BiocManager::install('slingshot') and rerun this script.",
    call. = FALSE
  )
}

rds_path <- find_first_existing(rds_candidates, "Seurat object")
cell_score_path <- find_first_existing(corridor_cell_score_candidates, "Figure 3 Step 2 cell score table")
program_gene_set_path <- find_first_existing(program_gene_set_candidates, "Figure 4 Step 2 gene set table", required = FALSE)

message2("Reading corridor cells: ", cell_score_path)
corridor_cells <- read.csv(cell_score_path, stringsAsFactors = FALSE, check.names = FALSE)

required_cols <- c("cell", "corridor_space", "cluster_display", "pseudotime_bin",
                   "corridor_UMAP_1", "corridor_UMAP_2", "pseudotime_from_C19_s0")
missing_cols <- setdiff(required_cols, colnames(corridor_cells))
if (length(missing_cols) > 0) {
  stop("Corridor cell table is missing required columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
}

corridor_cells <- corridor_cells |>
  filter(corridor_space == corridor_space_use) |>
  mutate(
    cluster_display = factor(as.character(cluster_display), levels = core_clusters),
    pseudotime_bin = factor(as.character(pseudotime_bin), levels = paste0("B", 1:10)),
    timepoint_display = if ("timepoint_display" %in% colnames(corridor_cells)) as.character(timepoint_display) else as.character(timepoint)
  ) |>
  filter(!is.na(cluster_display), !is.na(pseudotime_bin))

message2("Core corridor cells before expression matching: ", nrow(corridor_cells))

# -------------------------------------------------------------------------
# Slingshot analysis
# -------------------------------------------------------------------------

message2("Running Slingshot on existing focused corridor UMAP...")

# Run Slingshot directly on the existing focused-corridor UMAP matrix.
# This avoids requiring SingleCellExperiment to be loaded explicitly.
rd_umap <- as.matrix(corridor_cells[, c("corridor_UMAP_1", "corridor_UMAP_2")])
rownames(rd_umap) <- corridor_cells$cell

cluster_labels <- factor(as.character(corridor_cells$cluster_display), levels = core_clusters)

sds <- slingshot::slingshot(
  rd_umap,
  clusterLabels = cluster_labels,
  start.clus = start_cluster,
  end.clus = end_cluster
)

sling_pt <- as.data.frame(slingshot::slingPseudotime(sds))
colnames(sling_pt) <- paste0("slingPT_", seq_len(ncol(sling_pt)))

sling_weights <- as.data.frame(slingshot::slingCurveWeights(sds))
colnames(sling_weights) <- paste0("slingWeight_", seq_len(ncol(sling_weights)))

sling_meta <- corridor_cells |>
  bind_cols(sling_pt, sling_weights)

pt_cols <- grep("^slingPT_", colnames(sling_meta), value = TRUE)
wt_cols <- grep("^slingWeight_", colnames(sling_meta), value = TRUE)

# Primary lineage = lineage with most finite pseudotime cells.
lineage_valid_counts <- sapply(pt_cols, function(cc) sum(is.finite(sling_meta[[cc]])))
primary_pt_col <- pt_cols[which.max(lineage_valid_counts)]
primary_lineage_index <- match(primary_pt_col, pt_cols)

# Compute finite-lineage counts outside mutate to avoid using select(.) inside
# dplyr's data mask, which can fail in some R/dplyr environments.
pt_mat_for_counts <- as.matrix(sling_meta[, pt_cols, drop = FALSE])
n_finite_lineages_vec <- rowSums(is.finite(pt_mat_for_counts))

sling_meta <- sling_meta |>
  mutate(
    slingshot_pseudotime_raw = .data[[primary_pt_col]],
    slingshot_pseudotime_scaled = safe_scale01(slingshot_pseudotime_raw),
    slingshot_bin = make_bins_quantile(slingshot_pseudotime_raw, n = n_slingshot_bins, prefix = "S"),
    n_finite_lineages = n_finite_lineages_vec,
    branch_status = dplyr::case_when(
      n_finite_lineages == 0 ~ "unassigned",
      n_finite_lineages == 1 ~ "single_lineage",
      n_finite_lineages > 1 ~ "multi_lineage",
      TRUE ~ "unassigned"
    )
  )

# Branch assignment by highest curve weight if multiple lineages.
if (length(wt_cols) > 0) {
  wt_mat <- as.matrix(sling_meta[, wt_cols, drop = FALSE])
  max_idx <- apply(wt_mat, 1, function(x) if (all(!is.finite(x))) NA_integer_ else which.max(x))
  sling_meta$slingshot_branch <- ifelse(is.na(max_idx), NA_character_, paste0("lineage_", max_idx))
} else {
  sling_meta$slingshot_branch <- NA_character_
}

cor_spearman <- safe_cor(sling_meta$pseudotime_from_C19_s0, sling_meta$slingshot_pseudotime_scaled, "spearman")
cor_pearson <- safe_cor(sling_meta$pseudotime_from_C19_s0, sling_meta$slingshot_pseudotime_scaled, "pearson")

message2("Primary Slingshot lineage: ", primary_pt_col)
message2("Spearman correlation with Figure 3 graph-distance pseudotime: ", signif(cor_spearman, 3))
message2("Pearson correlation with Figure 3 graph-distance pseudotime: ", signif(cor_pearson, 3))

# Extract Slingshot curves for ggplot overlays.
curve_df_list <- list()
curves <- slingshot::slingCurves(sds)
if (length(curves) > 0) {
  for (i in seq_along(curves)) {
    crv <- curves[[i]]
    if (!is.null(crv$s)) {
      curve_df_list[[i]] <- as.data.frame(crv$s) |>
        setNames(c("corridor_UMAP_1", "corridor_UMAP_2")) |>
        mutate(lineage = paste0("lineage_", i), point_order = row_number())
    }
  }
}
curve_df <- bind_rows(curve_df_list)

# -------------------------------------------------------------------------
# Slingshot summaries and plots
# -------------------------------------------------------------------------

cluster_cols <- c(
  "C19" = "#66C2A5",
  "C7"  = "#B276F2",
  "C16" = "#7CAE00",
  "C10" = "#F17167"
)

p_sling_cluster <- ggplot(sling_meta, aes(corridor_UMAP_1, corridor_UMAP_2, color = cluster_display)) +
  geom_point(size = 0.18, alpha = 0.85) +
  {
    if (nrow(curve_df) > 0) {
      geom_path(data = curve_df, aes(corridor_UMAP_1, corridor_UMAP_2, group = lineage),
                inherit.aes = FALSE, color = "black", linewidth = 0.75)
    }
  } +
  scale_color_manual(values = cluster_cols, drop = FALSE) +
  coord_equal() +
  labs(
    title = "Figure 4 Step 3A  Slingshot lineages on the core corridor",
    subtitle = paste0("start = ", start_cluster, "; end = ", end_cluster),
    x = "corridor UMAP_1",
    y = "corridor UMAP_2",
    color = "cluster"
  ) +
  base_theme()

p_sling_pt <- ggplot(sling_meta, aes(corridor_UMAP_1, corridor_UMAP_2, color = slingshot_pseudotime_scaled)) +
  geom_point(size = 0.18, alpha = 0.9) +
  {
    if (nrow(curve_df) > 0) {
      geom_path(data = curve_df, aes(corridor_UMAP_1, corridor_UMAP_2, group = lineage),
                inherit.aes = FALSE, color = "black", linewidth = 0.65)
    }
  } +
  scale_color_viridis_c(option = "magma", na.value = "grey85") +
  coord_equal() +
  labs(
    title = "Figure 4 Step 3B  Slingshot pseudotime",
    x = "corridor UMAP_1",
    y = "corridor UMAP_2",
    color = "scaled\npseudotime"
  ) +
  base_theme()

p_compare <- ggplot(sling_meta, aes(x = pseudotime_from_C19_s0, y = slingshot_pseudotime_scaled, color = cluster_display)) +
  geom_point(size = 0.35, alpha = 0.55) +
  scale_color_manual(values = cluster_cols, drop = FALSE) +
  labs(
    title = "Figure 4 Step 3C  Graph-distance and Slingshot pseudotime agreement",
    subtitle = paste0("Spearman = ", signif(cor_spearman, 3), "; Pearson = ", signif(cor_pearson, 3)),
    x = "Figure 3 graph-distance pseudotime",
    y = "Slingshot pseudotime",
    color = "cluster"
  ) +
  base_theme()

cluster_comp <- sling_meta |>
  filter(!is.na(slingshot_bin)) |>
  count(slingshot_bin, cluster_display, name = "n_cells") |>
  group_by(slingshot_bin) |>
  mutate(pct_bin = n_cells / sum(n_cells) * 100) |>
  ungroup() |>
  complete(
    slingshot_bin = factor(slingshot_bin_levels, levels = slingshot_bin_levels),
    cluster_display = factor(core_clusters, levels = core_clusters),
    fill = list(n_cells = 0, pct_bin = 0)
  )

p_cluster_comp <- ggplot(cluster_comp, aes(x = slingshot_bin, y = pct_bin, fill = cluster_display)) +
  geom_col(width = 0.78) +
  scale_fill_manual(values = cluster_cols, drop = FALSE) +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100), expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(
    title = "Figure 4 Step 3D  Cluster composition along Slingshot pseudotime",
    x = "Slingshot pseudotime bins",
    y = "% cells per bin",
    fill = "cluster"
  ) +
  base_theme()

time_levels <- c("D4", "D6", "D8", "D10", "D14", "D16")
time_comp <- sling_meta |>
  filter(!is.na(slingshot_bin)) |>
  mutate(timepoint_display = factor(timepoint_display, levels = time_levels)) |>
  filter(!is.na(timepoint_display)) |>
  count(slingshot_bin, timepoint_display, name = "n_cells") |>
  group_by(slingshot_bin) |>
  mutate(pct_bin = n_cells / sum(n_cells) * 100) |>
  ungroup() |>
  complete(
    slingshot_bin = factor(slingshot_bin_levels, levels = slingshot_bin_levels),
    timepoint_display = factor(time_levels, levels = time_levels),
    fill = list(n_cells = 0, pct_bin = 0)
  )

time_cols <- c(
  "D4"  = "#253494",
  "D6"  = "#2C7FB8",
  "D8"  = "#41B6C4",
  "D10" = "#7FCDBB",
  "D14" = "#FDBB84",
  "D16" = "#E31A1C"
)

p_time_comp <- ggplot(time_comp, aes(x = slingshot_bin, y = pct_bin, fill = timepoint_display)) +
  geom_col(width = 0.78) +
  scale_fill_manual(values = time_cols, drop = FALSE) +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100), expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(
    title = "Figure 4 Step 3E  Time composition along Slingshot pseudotime",
    x = "Slingshot pseudotime bins",
    y = "% cells per bin",
    fill = "time"
  ) +
  base_theme()

branch_plot <- sling_meta |>
  mutate(slingshot_branch = ifelse(is.na(slingshot_branch), "unassigned", slingshot_branch))

p_branch <- ggplot(branch_plot, aes(corridor_UMAP_1, corridor_UMAP_2, color = slingshot_branch)) +
  geom_point(size = 0.18, alpha = 0.85) +
  coord_equal() +
  labs(
    title = "Figure 4 Step 3F  Slingshot branch assignment",
    x = "corridor UMAP_1",
    y = "corridor UMAP_2",
    color = "branch"
  ) +
  base_theme()

# -------------------------------------------------------------------------
# Optional program scores from Figure 4 Step 2 gene sets
# -------------------------------------------------------------------------

message2("Computing optional program scores if gene-set table is available...")

program_score_cells <- data.frame()
program_score_summary <- data.frame()
p_program <- ggplot() +
  annotate("text", x = 0, y = 0, label = "No Figure 4 Step 2 gene-set table found.\nProgram-score panel skipped.",
           family = figure_font, size = 4) +
  theme_void(base_family = figure_font) +
  labs(title = "Figure 4 Step 3G  Program activity along Slingshot pseudotime")

if (!is.na(program_gene_set_path) && file.exists(program_gene_set_path)) {
  message2("Reading program gene sets: ", program_gene_set_path)
  gene_sets <- read.csv(program_gene_set_path, stringsAsFactors = FALSE, check.names = FALSE)

  if (all(c("gene_set", "feature") %in% colnames(gene_sets))) {
    message2("Reading Seurat object for expression-based program scores: ", rds_path)
    obj <- readRDS(rds_path)
    assay <- DefaultAssay(obj)
    expr <- get_data_matrix(obj, assay = assay)

    valid_cells <- intersect(sling_meta$cell, colnames(expr))
    sling_meta_expr <- sling_meta[match(valid_cells, sling_meta$cell), ]
    expr_sub <- expr[, valid_cells, drop = FALSE]

    program_score_cells <- sling_meta_expr[, c("cell", "cluster_display", "slingshot_bin",
                                               "slingshot_pseudotime_scaled",
                                               "corridor_UMAP_1", "corridor_UMAP_2")]

    gene_sets_use <- gene_sets |>
      filter(gene_set %in% program_sets_to_plot) |>
      arrange(gene_set, desc(score))

    for (gs in unique(gene_sets_use$gene_set)) {
      genes_gs <- gene_sets_use |>
        filter(gene_set == gs) |>
        pull(feature) |>
        unique() |>
        head(top_genes_per_program)
      genes_gs <- intersect(genes_gs, rownames(expr_sub))
      col_nm <- paste0(make.names(gs), "_score")
      if (length(genes_gs) > 0) {
        program_score_cells[[col_nm]] <- Matrix::colMeans(expr_sub[genes_gs, , drop = FALSE])
      } else {
        program_score_cells[[col_nm]] <- NA_real_
      }
    }

    program_score_long <- program_score_cells |>
      pivot_longer(cols = ends_with("_score"), names_to = "program", values_to = "score") |>
      mutate(
        program = gsub("_score$", "", program),
        program = gsub("\\.", "_", program),
        slingshot_bin = factor(slingshot_bin, levels = slingshot_bin_levels)
      )

    program_score_summary <- program_score_long |>
      group_by(program, slingshot_bin) |>
      summarise(
        mean_score = mean(score, na.rm = TRUE),
        median_score = median(score, na.rm = TRUE),
        n_cells = n(),
        .groups = "drop"
      ) |>
      group_by(program) |>
      mutate(scaled_mean_score = as.numeric(scale(mean_score))) |>
      ungroup() |>
      mutate(scaled_mean_score = ifelse(is.nan(scaled_mean_score), 0, scaled_mean_score))

    p_program <- ggplot(program_score_summary,
                        aes(x = slingshot_bin, y = program, fill = scaled_mean_score)) +
      geom_tile(color = "white", linewidth = 0.25) +
      scale_fill_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
      labs(
        title = "Figure 4 Step 3G  Program activity along Slingshot pseudotime",
        x = "Slingshot pseudotime bins",
        y = "program",
        fill = "scaled\nscore"
      ) +
      base_theme(base_size = 7.0)
  }
}

# -------------------------------------------------------------------------
# Optional Monocle3 sensitivity analysis
# -------------------------------------------------------------------------

message2("Running optional Monocle3 sensitivity analysis if installed...")

monocle_cells <- data.frame()
monocle_summary <- data.frame(status = "not_run", reason = "monocle3 or SingleCellExperiment not installed")
p_monocle <- ggplot() +
  annotate("text", x = 0, y = 0, label = "Monocle3 or SingleCellExperiment not installed, or Monocle3 failed.\nSensitivity panel skipped.",
           family = figure_font, size = 4) +
  theme_void(base_family = figure_font) +
  labs(title = "Optional Monocle3 sensitivity analysis")

if (requireNamespace("monocle3", quietly = TRUE) && requireNamespace("SingleCellExperiment", quietly = TRUE)) {
  monocle_result <- tryCatch({
    obj <- if (exists("obj")) obj else readRDS(rds_path)
    assay <- DefaultAssay(obj)
    counts <- get_counts_matrix(obj, assay = assay)

    valid_cells <- intersect(sling_meta$cell, colnames(counts))
    counts_sub <- counts[, valid_cells, drop = FALSE]
    md <- sling_meta[match(valid_cells, sling_meta$cell), ]
    rownames(md) <- md$cell

    gene_md <- data.frame(gene_short_name = rownames(counts_sub), row.names = rownames(counts_sub))

    cds <- monocle3::new_cell_data_set(
      expression_data = counts_sub,
      cell_metadata = md,
      gene_metadata = gene_md
    )

    SingleCellExperiment::reducedDim(cds, "UMAP") <- as.matrix(md[, c("corridor_UMAP_1", "corridor_UMAP_2")])

    cds <- monocle3::cluster_cells(cds, reduction_method = "UMAP")
    cds <- monocle3::learn_graph(cds, use_partition = FALSE)

    root_cells <- md$cell[md$local_cluster == "C19_s0"]
    if (length(root_cells) < 5) {
      root_cells <- md$cell[md$cluster_display == "C19"]
    }

    cds <- monocle3::order_cells(cds, reduction_method = "UMAP", root_cells = root_cells)

    monocle_pt <- monocle3::pseudotime(cds)
    md$monocle3_pseudotime_raw <- as.numeric(monocle_pt[md$cell])
    md$monocle3_pseudotime_scaled <- safe_scale01(md$monocle3_pseudotime_raw)

    p <- monocle3::plot_cells(
      cds,
      color_cells_by = "pseudotime",
      label_groups_by_cluster = FALSE,
      label_leaves = FALSE,
      label_branch_points = TRUE,
      show_trajectory_graph = TRUE
    ) +
      labs(title = "Optional Monocle3 sensitivity: graph and pseudotime") +
      theme(plot.title = element_text(face = "bold", size = 10, family = figure_font))

    list(cds = cds, meta = md, plot = p, status = "completed", reason = "ok")
  }, error = function(e) {
    list(cds = NULL, meta = data.frame(), plot = NULL, status = "failed", reason = conditionMessage(e))
  })

  monocle_summary <- data.frame(status = monocle_result$status, reason = monocle_result$reason)
  if (monocle_result$status == "completed") {
    monocle_cells <- monocle_result$meta
    p_monocle <- monocle_result$plot
  } else {
    p_monocle <- ggplot() +
      annotate("text", x = 0, y = 0,
               label = paste0("Monocle3 sensitivity failed:\n", monocle_result$reason),
               family = figure_font, size = 3.5) +
      theme_void(base_family = figure_font) +
      labs(title = "Optional Monocle3 sensitivity analysis")
  }
}

# -------------------------------------------------------------------------
# Save figures
# -------------------------------------------------------------------------

message2("Saving figures...")

manifest <- list()
manifest[[1]] <- save_plot(p_sling_cluster, "Fig4_step3A_slingshot_lineages_cluster_umap", 5.8, 4.6)
manifest[[2]] <- save_plot(p_sling_pt, "Fig4_step3B_slingshot_pseudotime_umap", 5.8, 4.6)
manifest[[3]] <- save_plot(p_compare, "Fig4_step3C_graph_vs_slingshot_pseudotime", 5.2, 4.2)
manifest[[4]] <- save_plot(p_cluster_comp, "Fig4_step3D_cluster_composition_slingshot_bins", 5.8, 3.6)
manifest[[5]] <- save_plot(p_time_comp, "Fig4_step3E_time_composition_slingshot_bins", 5.8, 3.6)
manifest[[6]] <- save_plot(p_branch, "Fig4_step3F_slingshot_branch_assignment", 5.8, 4.6)
manifest[[7]] <- save_plot(p_program, "Fig4_step3G_program_activity_slingshot_bins", 6.2, 4.2)
manifest[[8]] <- save_plot(p_monocle, "Fig4_step3H_optional_monocle3_sensitivity", 5.8, 4.6)

fig4_step3_composite <- (p_sling_cluster | p_sling_pt | p_compare) /
  (p_cluster_comp | p_time_comp | p_branch) /
  (p_program | p_monocle) +
  plot_layout(heights = c(1, 0.85, 0.95)) +
  plot_annotation(
    title = "Figure 4 Step 3. Independent trajectory-method validation of the C19-to-C10 corridor",
    theme = theme(plot.title = element_text(face = "bold", size = 12, family = figure_font))
  )

manifest[[9]] <- save_plot(fig4_step3_composite, "Figure4_step3_slingshot_corridor_validation_mutate_fix_diagnostic", 16.0, 12.0)

# -------------------------------------------------------------------------
# Save tables
# -------------------------------------------------------------------------

message2("Saving source tables...")

write.csv(sling_meta,
          file.path(out_table_dir, "Fig4_step3_slingshot_cell_metadata.csv"),
          row.names = FALSE)

write.csv(curve_df,
          file.path(out_table_dir, "Fig4_step3_slingshot_curves.csv"),
          row.names = FALSE)

lineage_summary <- data.frame(
  lineage = pt_cols,
  n_finite_cells = as.integer(lineage_valid_counts),
  is_primary = pt_cols == primary_pt_col,
  stringsAsFactors = FALSE
)

write.csv(lineage_summary,
          file.path(out_table_dir, "Fig4_step3_slingshot_lineage_summary.csv"),
          row.names = FALSE)

agreement_summary <- data.frame(
  metric = c("spearman_graph_vs_slingshot", "pearson_graph_vs_slingshot", "primary_slingshot_lineage"),
  value = c(as.character(cor_spearman), as.character(cor_pearson), primary_pt_col),
  stringsAsFactors = FALSE
)

write.csv(agreement_summary,
          file.path(out_table_dir, "Fig4_step3_pseudotime_agreement_summary.csv"),
          row.names = FALSE)

write.csv(cluster_comp,
          file.path(out_table_dir, "Fig4_step3_cluster_composition_slingshot_bins.csv"),
          row.names = FALSE)

write.csv(time_comp,
          file.path(out_table_dir, "Fig4_step3_time_composition_slingshot_bins.csv"),
          row.names = FALSE)

write.csv(program_score_cells,
          file.path(out_table_dir, "Fig4_step3_program_scores_per_cell.csv"),
          row.names = FALSE)

write.csv(program_score_summary,
          file.path(out_table_dir, "Fig4_step3_program_scores_slingshot_bins.csv"),
          row.names = FALSE)

write.csv(monocle_cells,
          file.path(out_table_dir, "Fig4_step3_monocle3_cell_metadata.csv"),
          row.names = FALSE)

write.csv(monocle_summary,
          file.path(out_table_dir, "Fig4_step3_monocle3_status.csv"),
          row.names = FALSE)

write.csv(bind_rows(manifest),
          file.path(out_table_dir, "Fig4_step3_figure_manifest.csv"),
          row.names = FALSE)

run_summary <- data.frame(
  item = c(
    "input_corridor_cells",
    "input_program_gene_sets",
    "start_cluster",
    "end_cluster",
    "primary_slingshot_lineage",
    "n_slingshot_lineages",
    "spearman_graph_vs_slingshot",
    "pearson_graph_vs_slingshot",
    "monocle3_status",
    "guardrail"
  ),
  value = c(
    cell_score_path,
    ifelse(is.na(program_gene_set_path), "not_found", program_gene_set_path),
    start_cluster,
    end_cluster,
    primary_pt_col,
    length(pt_cols),
    as.character(cor_spearman),
    as.character(cor_pearson),
    monocle_summary$status[1],
    "Slingshot uses existing focused corridor UMAP and global cluster labels; no reclustering and no candidate markers for trajectory inference."
  ),
  stringsAsFactors = FALSE
)

write.csv(run_summary,
          file.path(out_table_dir, "Fig4_step3_run_summary.csv"),
          row.names = FALSE)

message2("Done.")
message2("Main diagnostic figure:")
message2("  ", file.path(out_fig_dir, "Figure4_step3_slingshot_corridor_validation_mutate_fix_diagnostic.pdf"))
message2("Key tables:")
message2("  ", file.path(out_table_dir, "Fig4_step3_slingshot_cell_metadata.csv"))
message2("  ", file.path(out_table_dir, "Fig4_step3_pseudotime_agreement_summary.csv"))
message2("  ", file.path(out_table_dir, "Fig4_step3_slingshot_lineage_summary.csv"))
