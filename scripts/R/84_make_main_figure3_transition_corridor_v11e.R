#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 84_make_main_figure3_transition_corridor_v11e_restore_precomputed_composition.R
#
# Figure 3 v11e
# Transition-corridor main figure with panel-local legends.
#
# Purpose:
#   Build an A-G Figure 3 layout:
#   A  All-cluster transition-corridor screen
#   B  Corridor-relevant clusters in the global atlas
#   C  Focused core corridor in UMAP space
#   D  Graph distance from C19_s0 along corridor
#   E  Cluster composition along pseudotime
#   F  Time composition along pseudotime
#   G  8-gene progression along pseudotime
#
# Key layout decisions:
#   - No guide collection. Each panel keeps its own right-side legend.
#   - Legends are left-aligned inside their local legend boxes.
#   - A/B, C/D and E/F are arranged as equal-width columns.
#   - G spans the full width and keeps the Figure 1D / Figure 2C/F-like
#     right-side biological-category strip.
#
# Inputs:
#   outputs/tables/Figure3_transition_corridor_step1_all25/
#   outputs/tables/Figure3_transition_corridor_step2_v2/
#
# Outputs:
#   outputs/figures/manuscript_figures/Figure3_transition_corridor_main_v11e/
#   outputs/tables/Figure3_transition_corridor_main_v11e/
# -------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(patchwork)
  library(grid)
  library(tibble)
})

set.seed(123)

message("[", format(Sys.time(), "%H:%M:%S"), "] Reading Step 1 and Step 2 corridor outputs...")

# -------------------------------------------------------------------------
# Input/output directories
# -------------------------------------------------------------------------

step1_table_dir <- file.path("outputs", "tables", "Figure3_transition_corridor_step1_all25")
step2_table_dir <- file.path("outputs", "tables", "Figure3_transition_corridor_step2_v2")

out_fig_dir <- file.path("outputs", "figures", "manuscript_figures", "Figure3_transition_corridor_main_v11e")
out_table_dir <- file.path("outputs", "tables", "Figure3_transition_corridor_main_v11e")
dir.create(out_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# Helpers
# -------------------------------------------------------------------------

find_first_existing <- function(paths, label = "file") {
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0) {
    stop("Could not find ", label, ". Tried:\n  ", paste(paths, collapse = "\n  "), call. = FALSE)
  }
  hit[[1]]
}

read_required_csv <- function(paths, label) {
  path <- find_first_existing(paths, label)
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

save_plot <- function(plot_obj, stem, width, height) {
  pdf_path <- file.path(out_fig_dir, paste0(stem, ".pdf"))
  png_path <- file.path(out_fig_dir, paste0(stem, ".png"))
  ggsave(pdf_path, plot_obj, width = width, height = height, units = "in", device = cairo_pdf, bg = "white")
  ggsave(png_path, plot_obj, width = width, height = height, units = "in", dpi = 600, bg = "white")
  invisible(data.frame(file = stem, pdf = pdf_path, png = png_path))
}

as_display_cluster <- function(x) {
  x <- as.character(x)
  ifelse(grepl("^cl", x), gsub("^cl", "C", x), x)
}

safe_complete_pct <- function(df, bin_col, group_col, bin_levels, group_levels) {
  df |>
    mutate(
      "{bin_col}" := factor(.data[[bin_col]], levels = bin_levels),
      "{group_col}" := factor(.data[[group_col]], levels = group_levels)
    ) |>
    tidyr::complete(
      !!rlang::sym(bin_col) := factor(bin_levels, levels = bin_levels),
      !!rlang::sym(group_col) := factor(group_levels, levels = group_levels),
      fill = list(n_cells = 0)
    ) |>
    group_by(.data[[bin_col]]) |>
    mutate(
      pct_bin = ifelse(sum(n_cells, na.rm = TRUE) > 0,
                       n_cells / sum(n_cells, na.rm = TRUE) * 100,
                       0)
    ) |>
    ungroup()
}

# -------------------------------------------------------------------------
# Constants and styles
# -------------------------------------------------------------------------

figure_font <- "Arial"
fig_title <- "Figure 3. A focused transition-corridor analysis identifies candidate intermediate states"

core_clusters <- c("C19", "C7", "C16", "C10")
time_levels <- c("D4", "D6", "D8", "D10", "D14", "D16")
bin_levels <- paste0("B", 1:10)

cluster_colors <- c(
  "C19" = "#66C2A5",
  "C7"  = "#B276F2",
  "C16" = "#7CAE00",
  "C10" = "#F17167"
)

time_colors <- c(
  "D4"  = "#253494",
  "D6"  = "#2C7FB8",
  "D8"  = "#41B6C4",
  "D10" = "#7FCDBB",
  "D14" = "#FDBB84",
  "D16" = "#E31A1C"
)

gene_levels <- c("WOX5", "PLT1", "SCR", "CUC2", "ESR2", "WUS", "STM", "CLV3")
gene_order <- gene_levels  # kept for backward-readable naming; do not use unqualified inside dplyr::mutate()
gene_groups <- c("Root / regeneration competence", "Shoot-founder / acquisition", "SAM initiation")
gene_group_map <- c(
  "WOX5" = "Root / regeneration competence",
  "PLT1" = "Root / regeneration competence",
  "SCR"  = "Root / regeneration competence",
  "CUC2" = "Shoot-founder / acquisition",
  "ESR2" = "Shoot-founder / acquisition",
  "WUS"  = "SAM initiation",
  "STM"  = "SAM initiation",
  "CLV3" = "SAM initiation"
)

panel_base_size <- 7.6
panel_title_size <- 8.6
axis_title_size <- 7.2
axis_text_size <- 6.3
legend_title_size <- 6.6
legend_text_size <- 6.1
strip_text_size <- 6.4
legend_point_size <- 3.0

base_theme <- function(base_size = panel_base_size) {
  theme_classic(base_size = base_size, base_family = figure_font) +
    theme(
      plot.title = element_text(face = "bold", size = panel_title_size, hjust = 0),
      plot.subtitle = element_text(size = axis_text_size, color = "grey35"),
      axis.title = element_text(size = axis_title_size),
      axis.text = element_text(size = axis_text_size),
      axis.line = element_line(linewidth = 0.35, colour = "black", lineend = "square"),
      axis.ticks = element_line(linewidth = 0.30, colour = "black"),
      legend.position = "right",
      legend.justification = c(0, 0.5),
      legend.box.just = "left",
      legend.direction = "vertical",
      legend.title = element_text(size = legend_title_size, hjust = 0),
      legend.text = element_text(size = legend_text_size),
      legend.text.align = 0,
      legend.key.size = unit(4.5, "pt"),
      legend.spacing.y = unit(1.0, "pt"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      strip.background = element_rect(fill = "grey92", color = NA),
      strip.text = element_text(face = "bold", size = strip_text_size),
      plot.margin = margin(4, 4, 4, 4)
    )
}

# -------------------------------------------------------------------------
# Read input tables
# -------------------------------------------------------------------------

step1_screen <- read_required_csv(
  file.path(step1_table_dir, "Fig3_step1_all25_cluster_corridor_summary.csv"),
  "Step 1 all-25 cluster corridor summary"
)

step1_cells <- read_required_csv(
  file.path(step1_table_dir, "Fig3_step1_cell_corridor_scores.csv"),
  "Step 1 cell corridor scores"
)

step2_cells <- read_required_csv(
  file.path(step2_table_dir, "Fig3_step2_cell_scores_all_spaces.csv"),
  "Step 2 cell scores"
)

step2_cluster_comp <- read_required_csv(
  file.path(step2_table_dir, "Fig3_step2_cluster_composition_by_pseudotime_bin.csv"),
  "Step 2 cluster composition"
)

step2_time_comp <- read_required_csv(
  file.path(step2_table_dir, "Fig3_step2_time_composition_by_pseudotime_bin.csv"),
  "Step 2 time composition"
)

step2_marker <- read_required_csv(
  file.path(step2_table_dir, "Fig3_step2_8gene_marker_progression.csv"),
  "Step 2 8-gene marker progression"
)

# -------------------------------------------------------------------------
# Standardize columns
# -------------------------------------------------------------------------

step1_screen <- step1_screen |>
  mutate(
    cluster_display = if ("cluster_display" %in% colnames(step1_screen)) cluster_display else as_display_cluster(cluster),
    is_core = cluster_display %in% core_clusters,
    is_top_candidate = cluster_display %in% c("C10", "C19", "C16", "C7", "C11", "C20", "C8", "C1", "C22", "C18"),
    color_group = dplyr::case_when(
      cluster_display %in% core_clusters ~ cluster_display,
      is_top_candidate ~ "top screen candidate",
      TRUE ~ "other"
    ),
    label = ifelse(is_core | cluster_display %in% c("C11", "C20", "C8", "C1", "C22", "C18"),
                   cluster_display, NA_character_)
  )

step1_cells <- step1_cells |>
  mutate(
    cluster_display = if ("cluster_display" %in% colnames(step1_cells)) cluster_display else as_display_cluster(cluster),
    highlight_cluster = ifelse(cluster_display %in% core_clusters, cluster_display, "background")
  )

step2_cells <- step2_cells |>
  filter(corridor_space == "core") |>
  mutate(
    cluster_display = if ("cluster_display" %in% colnames(step2_cells)) cluster_display else as_display_cluster(cluster),
    cluster_display = factor(cluster_display, levels = core_clusters),
    pseudotime_bin = factor(pseudotime_bin, levels = bin_levels)
  ) |>
  filter(as.character(cluster_display) %in% core_clusters)

# Use the Step 2 precomputed composition tables for E/F.
# These tables were generated by the Step 2 script and already contain pct_bin
# values computed within each pseudotime bin. This avoids re-counting from
# cell-level tables with possible column-name/factor mismatches on local systems.

step2_cluster_comp_complete <- step2_cluster_comp |>
  filter(corridor_space == "core") |>
  mutate(
    cluster_display = if ("cluster_display" %in% colnames(step2_cluster_comp)) {
      as.character(cluster_display)
    } else {
      as_display_cluster(cluster)
    },
    pseudotime_bin = factor(as.character(pseudotime_bin), levels = bin_levels)
  ) |>
  filter(cluster_display %in% core_clusters, !is.na(pseudotime_bin)) |>
  group_by(pseudotime_bin, cluster_display) |>
  summarise(
    n_cells = sum(n_cells, na.rm = TRUE),
    pct_bin = sum(pct_bin, na.rm = TRUE),
    .groups = "drop"
  ) |>
  tidyr::complete(
    pseudotime_bin = factor(bin_levels, levels = bin_levels),
    cluster_display = factor(core_clusters, levels = core_clusters),
    fill = list(n_cells = 0, pct_bin = 0)
  ) |>
  mutate(
    cluster_display = factor(as.character(cluster_display), levels = core_clusters),
    pct_bin = ifelse(is.na(pct_bin), 0, pct_bin)
  )

step2_time_comp_complete <- step2_time_comp |>
  filter(corridor_space == "core") |>
  mutate(
    timepoint_display = if ("timepoint_display" %in% colnames(step2_time_comp)) {
      as.character(timepoint_display)
    } else {
      as.character(timepoint)
    },
    pseudotime_bin = factor(as.character(pseudotime_bin), levels = bin_levels),
    timepoint_display = factor(timepoint_display, levels = time_levels)
  ) |>
  filter(!is.na(timepoint_display), !is.na(pseudotime_bin)) |>
  group_by(pseudotime_bin, timepoint_display) |>
  summarise(
    n_cells = sum(n_cells, na.rm = TRUE),
    pct_bin = sum(pct_bin, na.rm = TRUE),
    .groups = "drop"
  ) |>
  tidyr::complete(
    pseudotime_bin = factor(bin_levels, levels = bin_levels),
    timepoint_display = factor(time_levels, levels = time_levels),
    fill = list(n_cells = 0, pct_bin = 0)
  ) |>
  mutate(
    timepoint_display = factor(as.character(timepoint_display), levels = time_levels),
    pct_bin = ifelse(is.na(pct_bin), 0, pct_bin)
  )

panel_D_check <- step2_cluster_comp_complete |>
  group_by(pseudotime_bin) |>
  summarise(
    sum_pct_bin = sum(pct_bin, na.rm = TRUE),
    sum_n_cells = sum(n_cells, na.rm = TRUE),
    .groups = "drop"
  )

panel_E_check <- step2_time_comp_complete |>
  group_by(pseudotime_bin) |>
  summarise(
    sum_pct_bin = sum(pct_bin, na.rm = TRUE),
    sum_n_cells = sum(n_cells, na.rm = TRUE),
    .groups = "drop"
  )

if (any(panel_D_check$sum_n_cells > 0 & abs(panel_D_check$sum_pct_bin - 100) > 0.1)) {
  warning("Panel E cluster-composition bars do not sum to 100% for all non-empty bins.")
}
if (any(panel_E_check$sum_n_cells > 0 & abs(panel_E_check$sum_pct_bin - 100) > 0.1)) {
  warning("Panel F time-composition bars do not sum to 100% for all non-empty bins.")
}

# -------------------------------------------------------------------------
# Panel A
# -------------------------------------------------------------------------

x_range <- range(step1_screen$median_corridor_score_C10_s0, na.rm = TRUE)
y_range <- range(step1_screen$pct_near_corridor_C10_s0_top10, na.rm = TRUE)
x_pad <- diff(x_range) * 0.08
y_pad <- diff(y_range) * 0.08

pA <- ggplot(step1_screen,
             aes(x = median_corridor_score_C10_s0,
                 y = pct_near_corridor_C10_s0_top10)) +
  geom_point(data = filter(step1_screen, color_group == "other"),
             aes(size = pct_all_cells),
             color = "grey78", alpha = 0.65) +
  geom_point(data = filter(step1_screen, color_group == "top screen candidate"),
             aes(size = pct_all_cells, color = color_group),
             alpha = 0.95) +
  geom_point(data = filter(step1_screen, color_group %in% core_clusters),
             aes(size = pct_all_cells, color = color_group),
             alpha = 1) +
  {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      ggrepel::geom_text_repel(
        data = filter(step1_screen, !is.na(label)),
        aes(label = label),
        size = 2.7,
        max.overlaps = 60,
        min.segment.length = 0,
        segment.color = "grey75",
        family = figure_font
      )
    } else {
      geom_text(
        data = filter(step1_screen, !is.na(label)),
        aes(label = label),
        size = 2.7,
        family = figure_font,
        vjust = -0.6
      )
    }
  } +
  scale_color_manual(
    values = c(cluster_colors, "top screen candidate" = "#D95F02"),
    breaks = c(core_clusters, "top screen candidate"),
    guide = guide_legend(override.aes = list(size = legend_point_size, alpha = 1), order = 1)
  ) +
  scale_size_continuous(
    range = c(1.1, 4.2),
    breaks = c(5, 10),
    guide = guide_legend(order = 2)
  ) +
  coord_cartesian(
    xlim = c(x_range[1] - x_pad, x_range[2] + x_pad),
    ylim = c(max(0, y_range[1] - y_pad), y_range[2] + y_pad),
    clip = "off"
  ) +
  labs(
    title = "A  All-cluster transition-corridor screen",
    x = "median transition-corridor score to C10_s0",
    y = "% cluster cells in top 10% global corridor-score distribution",
    color = NULL,
    size = "% all cells"
  ) +
  base_theme()

# -------------------------------------------------------------------------
# Panel B: global atlas bridge, parent clusters only
# -------------------------------------------------------------------------

global_xlim <- range(step1_cells$UMAP_1, na.rm = TRUE)
global_ylim <- range(step1_cells$UMAP_2, na.rm = TRUE)

label_df_B <- step1_cells |>
  filter(highlight_cluster %in% core_clusters) |>
  group_by(highlight_cluster) |>
  summarise(
    UMAP_1 = median(UMAP_1, na.rm = TRUE),
    UMAP_2 = median(UMAP_2, na.rm = TRUE),
    .groups = "drop"
  )

pB <- ggplot() +
  geom_point(
    data = filter(step1_cells, highlight_cluster == "background"),
    aes(UMAP_1, UMAP_2),
    color = "grey86", size = 0.035, alpha = 0.42
  ) +
  geom_point(
    data = filter(step1_cells, highlight_cluster %in% core_clusters),
    aes(UMAP_1, UMAP_2, color = highlight_cluster),
    size = 0.12, alpha = 0.92
  ) +
  geom_text(
    data = label_df_B,
    aes(UMAP_1, UMAP_2, label = highlight_cluster),
    family = figure_font,
    fontface = "bold",
    size = 2.8
  ) +
  scale_color_manual(
    values = cluster_colors,
    breaks = core_clusters,
    guide = guide_legend(override.aes = list(size = legend_point_size, alpha = 1))
  ) +
  scale_x_continuous(breaks = c(-5, 0, 5)) +
  scale_y_continuous(breaks = c(-4, 0, 4, 8)) +
  coord_cartesian(xlim = global_xlim, ylim = global_ylim, expand = FALSE) +
  labs(
    title = "B  Corridor-relevant clusters in the global atlas",
    x = "UMAP_1", y = "UMAP_2", color = "cluster"
  ) +
  base_theme()

# -------------------------------------------------------------------------
# Panels C/D
# -------------------------------------------------------------------------

corridor_xlim <- range(step2_cells$corridor_UMAP_1, na.rm = TRUE)
corridor_ylim <- range(step2_cells$corridor_UMAP_2, na.rm = TRUE)

pC <- ggplot(step2_cells, aes(corridor_UMAP_1, corridor_UMAP_2, color = cluster_display)) +
  geom_point(size = 0.13, alpha = 0.88) +
  scale_color_manual(
    values = cluster_colors,
    breaks = core_clusters,
    guide = guide_legend(override.aes = list(size = legend_point_size, alpha = 1))
  ) +
  coord_cartesian(xlim = corridor_xlim, ylim = corridor_ylim, expand = FALSE) +
  labs(
    title = "C  Focused core corridor in UMAP space",
    x = "corridor UMAP_1", y = "corridor UMAP_2", color = "cluster"
  ) +
  base_theme()

pD <- ggplot(step2_cells, aes(corridor_UMAP_1, corridor_UMAP_2, color = pseudotime_from_C19_s0)) +
  geom_point(size = 0.13, alpha = 0.88) +
  scale_color_viridis_c(
    option = "magma",
    na.value = "grey85",
    guide = guide_colorbar(barheight = unit(18, "pt"), barwidth = unit(4.5, "pt"))
  ) +
  coord_cartesian(xlim = corridor_xlim, ylim = corridor_ylim, expand = FALSE) +
  labs(
    title = "D  Graph distance from C19_s0 along corridor",
    x = "corridor UMAP_1", y = "corridor UMAP_2",
    color = "scaled\ndistance\n0 = near C19_s0"
  ) +
  base_theme()

# -------------------------------------------------------------------------
# Panels E/F
# -------------------------------------------------------------------------

pE <- ggplot(step2_cluster_comp_complete,
             aes(x = pseudotime_bin, y = pct_bin, fill = cluster_display)) +
  geom_col(width = 0.78) +
  scale_fill_manual(
    values = cluster_colors,
    breaks = core_clusters,
    guide = guide_legend(override.aes = list(size = legend_point_size, alpha = 1))
  ) +
  scale_y_continuous(
    breaks = c(0, 25, 50, 75, 100),
    expand = expansion(mult = c(0, 0.02))
  ) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(
    title = "E  Cluster composition along pseudotime",
    x = "pseudotime bins from C19_s0 (early) to C10 side (late)",
    y = "% cells per bin",
    fill = "cluster"
  ) +
  base_theme()

pF <- ggplot(step2_time_comp_complete,
             aes(x = pseudotime_bin, y = pct_bin, fill = timepoint_display)) +
  geom_col(width = 0.78) +
  scale_fill_manual(
    values = time_colors,
    breaks = time_levels,
    guide = guide_legend(override.aes = list(size = legend_point_size, alpha = 1))
  ) +
  scale_y_continuous(
    breaks = c(0, 25, 50, 75, 100),
    expand = expansion(mult = c(0, 0.02))
  ) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(
    title = "F  Time composition along pseudotime",
    x = "pseudotime bins from C19_s0 (early) to C10 side (late)",
    y = "% cells per bin",
    fill = "time"
  ) +
  base_theme()

# -------------------------------------------------------------------------
# Panel G: 8-gene progression, Figure 1D / Figure 2-like right strips
# -------------------------------------------------------------------------

marker_core <- step2_marker |>
  filter(corridor_space == "core", !is.na(mean_expression)) |>
  mutate(
    pseudotime_bin = factor(pseudotime_bin, levels = bin_levels),
    display_symbol = factor(display_symbol, levels = rev(unique(.env$gene_levels))),
    stage_group = factor(stage_group, levels = gene_groups),
    stage_group_display = dplyr::case_when(
      stage_group == "Root / regeneration competence" ~ "Root /\nregeneration\ncompetence",
      stage_group == "Shoot-founder / acquisition" ~ "Shoot-founder /\nacquisition",
      stage_group == "SAM initiation" ~ "SAM\ninitiation",
      TRUE ~ as.character(stage_group)
    ),
    stage_group_display = factor(
      stage_group_display,
      levels = c("Root /\nregeneration\ncompetence",
                 "Shoot-founder /\nacquisition",
                 "SAM\ninitiation")
    )
  )

pG <- ggplot(marker_core,
             aes(x = pseudotime_bin,
                 y = display_symbol,
                 size = pct_expressing,
                 color = scaled_mean_expression)) +
  geom_point(alpha = 0.95) +
  facet_grid(stage_group_display ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(
    range = c(0.3, 4.8),
    limits = c(0, NA),
    guide = guide_legend(order = 2, override.aes = list(color = "black"))
  ) +
  scale_color_gradient2(
    low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0,
    guide = guide_colorbar(order = 1, barheight = unit(18, "pt"), barwidth = unit(4.5, "pt"))
  ) +
  labs(
    title = "G  8-gene progression along pseudotime",
    x = "pseudotime bins from C19_s0 (early) to C10 side (late)",
    y = NULL,
    size = "% expressing\n(within bin)",
    color = "scaled mean\nexpression\n(per gene)"
  ) +
  base_theme() +
  theme(
    strip.background = element_rect(fill = "grey92", color = NA),
    strip.text.y.right = element_text(angle = 0, face = "bold",
                                      size = strip_text_size,
                                      lineheight = 0.86,
                                      hjust = 0.5, vjust = 0.5),
    panel.spacing.y = unit(2.2, "mm"),
    legend.box = "vertical",
    legend.position = "right",
    legend.box.just = "left",
    legend.justification = c(0, 0.5)
  )

# -------------------------------------------------------------------------
# Save individual panels
# -------------------------------------------------------------------------

manifest <- list()
manifest[[1]] <- save_plot(pA, "Fig3A_all25_corridor_screen_v11e", 5.4, 4.0)
manifest[[2]] <- save_plot(pB, "Fig3B_global_atlas_corridor_clusters_v11e", 5.4, 4.0)
manifest[[3]] <- save_plot(pC, "Fig3C_core_corridor_umap_by_cluster_v11e", 5.4, 4.0)
manifest[[4]] <- save_plot(pD, "Fig3D_core_corridor_distance_from_C19s0_v11e", 5.4, 4.0)
manifest[[5]] <- save_plot(pE, "Fig3E_cluster_composition_pseudotime_v11e", 5.4, 3.4)
manifest[[6]] <- save_plot(pF, "Fig3F_time_composition_pseudotime_v11e", 5.4, 3.4)
manifest[[7]] <- save_plot(pG, "Fig3G_8gene_marker_progression_v11e", 10.8, 4.8)

# -------------------------------------------------------------------------
# Main layout: AB / CD / EF / GG, panel-local legends retained
# -------------------------------------------------------------------------

fig3_main <- wrap_plots(
  A = pA,
  B = pB,
  C = pC,
  D = pD,
  E = pE,
  F = pF,
  G = pG,
  design = "
AB
CD
EF
GG
",
  widths = c(1, 1),
  heights = c(1.0, 1.0, 0.86, 1.10)
) +
  plot_annotation(
    title = fig_title,
    theme = theme(plot.title = element_text(face = "bold", size = 11, family = figure_font))
  )

manifest[[8]] <- save_plot(fig3_main, "Figure3_transition_corridor_main_core_v11e", 13.5, 13.0)

# -------------------------------------------------------------------------
# Source data and QC
# -------------------------------------------------------------------------

write.csv(bind_rows(manifest),
          file.path(out_table_dir, "Figure3_figure_manifest_v11e.csv"),
          row.names = FALSE)

write.csv(step1_screen,
          file.path(out_table_dir, "Figure3_source_panel_A_all25_screen.csv"),
          row.names = FALSE)

write.csv(
  step1_cells |> filter(highlight_cluster %in% core_clusters),
  file.path(out_table_dir, "Figure3_source_panel_B_global_atlas_corridor_clusters.csv"),
  row.names = FALSE
)

write.csv(
  step2_cells,
  file.path(out_table_dir, "Figure3_source_panels_C_D_core_corridor_cells.csv"),
  row.names = FALSE
)

write.csv(
  step2_cluster_comp_complete,
  file.path(out_table_dir, "Figure3_source_panel_E_cluster_composition.csv"),
  row.names = FALSE
)

write.csv(
  step2_time_comp_complete,
  file.path(out_table_dir, "Figure3_source_panel_F_time_composition.csv"),
  row.names = FALSE
)

write.csv(
  marker_core,
  file.path(out_table_dir, "Figure3_source_panel_G_marker_progression.csv"),
  row.names = FALSE
)

write.csv(
  panel_D_check,
  file.path(out_table_dir, "Figure3_v11e_panel_E_cluster_composition_check.csv"),
  row.names = FALSE
)

write.csv(
  panel_E_check,
  file.path(out_table_dir, "Figure3_v11e_panel_F_time_composition_check.csv"),
  row.names = FALSE
)

run_summary <- data.frame(
  item = c(
    "main_figure_basis",
    "panel_A_source",
    "panel_B_source",
    "panels_C_D_source",
    "panels_E_F_source",
    "panel_G_source",
    "core_corridor_clusters",
    "layout",
    "legend_strategy",
    "v11e_fix",
    "interpretive_guardrail"
  ),
  value = c(
    "Step 1 all-25 screen plus Step 2 core corridor",
    "Fig3_step1_all25_cluster_corridor_summary.csv",
    "Fig3_step1_cell_corridor_scores.csv",
    "Fig3_step2_cell_scores_all_spaces.csv",
    "Fig3_step2_cluster/time composition tables",
    "Fig3_step2_8gene_marker_progression.csv",
    paste(core_clusters, collapse = ", "),
    "AB / CD / EF / GG",
    "panel-local right-side legends; no guide collection",
    "v11e fixes dplyr factor-level shadowing by using .env$gene_levels and pre-summarises composition tables before complete()",
    "Graph-distance pseudotime is a transition-corridor analysis, not lineage proof."
  )
)

write.csv(run_summary,
          file.path(out_table_dir, "Figure3_v11e_run_summary.csv"),
          row.names = FALSE)

message("[", format(Sys.time(), "%H:%M:%S"), "] Done.")
message("[", format(Sys.time(), "%H:%M:%S"), "] Main figure:")
message("[", format(Sys.time(), "%H:%M:%S"), "]   ", file.path(out_fig_dir, "Figure3_transition_corridor_main_core_v11e.pdf"))
