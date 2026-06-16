#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 80_make_main_figure3_transition_corridor_v10_run_summary_fix.R
#
# Figure 3 v8: add a global-atlas bridge panel for C19/C16/C7/C10.
#
# Inputs:
#   Step 1 all-25 screen outputs:
#     outputs/tables/Figure3_transition_corridor_step1_all25/
#   Step 2 focused corridor outputs:
#     outputs/tables/Figure3_transition_corridor_step2_v2/
#
# Scientific content is unchanged from v6:
#   - Main Figure 3 uses Step 1 all-25 screen + Step 2 core corridor.
#   - Core corridor clusters: C19, C7, C16, C10.
#   - Anchors and pseudotime definition follow Step 2 outputs.
#
# v7 fixes:
#   1. New output folders.
#   2. Larger, Figure-1-like legend/color-code dots.
#   3. Left-aligned legend blocks.
#   4. Panel A coordinate padding to avoid clipped C10/C19/C16 labels.
#   5. Complete and re-normalize D/E stacked-bar data before plotting.
#   6. Use coord_cartesian(ylim = c(0,100)) rather than scale limits.
#   7. F panel right-side stage strips in Figure 1D / Figure 2C/F style.
#   8. Save D/E composition check tables.
# -------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(patchwork)
})

set.seed(123)

# -------------------------------------------------------------------------
# User options and output paths
# -------------------------------------------------------------------------

png_dpi <- 600
figure_font <- "Arial"

out_fig_dir <- file.path("outputs", "figures", "manuscript_figures", "Figure3_transition_corridor_main_v10")
out_table_dir <- file.path("outputs", "tables", "Figure3_transition_corridor_main_v10")
dir.create(out_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table_dir, recursive = TRUE, showWarnings = FALSE)

step1_table_dir <- file.path("outputs", "tables", "Figure3_transition_corridor_step1_all25")
step2_table_dir <- file.path("outputs", "tables", "Figure3_transition_corridor_step2_v2")

# -------------------------------------------------------------------------
# Plotting specification aligned with Figures 1 and 2
# -------------------------------------------------------------------------

panel_base_size <- 7.6
panel_title_size <- 8.6
axis_title_size <- 7.2
axis_text_size <- 6.3
legend_title_size <- 6.6
legend_text_size <- 6.1
strip_text_size <- 6.4

legend_point_size_umap <- 3.2
legend_bar_key_size <- 3.2
legend_key_size_std <- unit(4.5, "pt")
legend_spacing_y_std <- unit(1.0, "pt")

timepoint_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
timepoint_labels <- c("D4", "D6", "D8", "D10", "D14", "D16")
names(timepoint_labels) <- timepoint_order

pseudotime_bins <- paste0("B", 1:10)

core_clusters <- c("C19", "C7", "C16", "C10")
sensitivity_clusters <- c("C19", "C20", "C7", "C16", "C10", "C11", "C8", "C1", "C5")

core_cluster_palette <- c(
  "C19" = "#66C2A5",
  "C7"  = "#C77CFF",
  "C16" = "#7CAE00",
  "C10" = "#F8766D"
)

time_palette <- c(
  "D4-root"  = "#253494",
  "D6-root"  = "#2C7FB8",
  "D8-root"  = "#41B6C4",
  "D10-root" = "#7FCDBB",
  "D14-root" = "#FDBB84",
  "D16-root" = "#E31A1C"
)

# -------------------------------------------------------------------------
# Helper functions
# -------------------------------------------------------------------------

message2 <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

read_required_csv <- function(path) {
  if (!file.exists(path)) stop("Missing required CSV: ", path, call. = FALSE)
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

base_theme <- function(base_size = panel_base_size) {
  theme_classic(base_size = base_size, base_family = figure_font) +
    theme(
      plot.title = element_text(face = "bold", size = panel_title_size),
      plot.subtitle = element_text(size = axis_text_size, color = "grey35"),
      axis.title = element_text(size = axis_title_size),
      axis.text = element_text(size = axis_text_size),
      legend.title = element_text(size = legend_title_size, hjust = 0),
      legend.text = element_text(size = legend_text_size),
      legend.key.size = legend_key_size_std,
      legend.spacing.y = legend_spacing_y_std,
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.box.just = "left",
      legend.justification = c(0, 0.5),
      legend.text.align = 0,
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text = element_text(face = "bold", size = strip_text_size),
      axis.line = element_line(linewidth = 0.35, colour = "black", lineend = "square"),
      axis.ticks = element_line(linewidth = 0.30, colour = "black"),
      plot.margin = margin(4, 4, 4, 4)
    )
}

legend_left_theme <- function() {
  theme(
    legend.position = "right",
    legend.box.just = "left",
    legend.justification = c(0, 0.5),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0),
    legend.text.align = 0
  )
}

save_plot <- function(plot, stem, width, height) {
  pdf_path <- file.path(out_fig_dir, paste0(stem, ".pdf"))
  png_path <- file.path(out_fig_dir, paste0(stem, ".png"))
  ggsave(pdf_path, plot, width = width, height = height, units = "in", device = cairo_pdf)
  ggsave(png_path, plot, width = width, height = height, units = "in", dpi = png_dpi)
  invisible(data.frame(file = stem, pdf = pdf_path, png = png_path))
}

check_pct_sums <- function(df, group_col, out_name) {
  check <- df |>
    group_by(.data[[group_col]]) |>
    summarise(sum_pct_bin = sum(pct_bin, na.rm = TRUE), .groups = "drop")
  write.csv(check, file.path(out_table_dir, out_name), row.names = FALSE)

  bad <- check |> filter(sum_pct_bin < 99.9 | sum_pct_bin > 100.1)
  if (nrow(bad) > 0) {
    warning("Some stacked-bar bins do not sum to ~100% in ", out_name, ": ",
            paste(bad[[group_col]], round(bad$sum_pct_bin, 3), collapse = "; "))
  }
  invisible(check)
}

# -------------------------------------------------------------------------
# Load completed Step 1/2 outputs
# -------------------------------------------------------------------------

message2("Reading Step 1 and Step 2 corridor outputs...")

step1_cluster_summary <- read_required_csv(file.path(step1_table_dir, "Fig3_step1_all25_cluster_corridor_summary.csv"))
step1_top_candidates <- read_required_csv(file.path(step1_table_dir, "Fig3_step1_top_candidate_clusters.csv"))
step1_cell_scores <- read_required_csv(file.path(step1_table_dir, "Fig3_step1_cell_corridor_scores.csv"))

step2_cells <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_cell_scores_all_spaces.csv"))
step2_cluster_summary <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_cluster_summary_all_spaces.csv"))
step2_bin_cluster <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_cluster_composition_by_pseudotime_bin.csv"))
step2_bin_time <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_time_composition_by_pseudotime_bin.csv"))
step2_marker <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_8gene_marker_progression.csv"))

step2_cells <- step2_cells |>
  mutate(
    cluster_display = factor(cluster_display, levels = unique(c(core_clusters, sensitivity_clusters))),
    pseudotime_bin = factor(pseudotime_bin, levels = pseudotime_bins),
    timepoint = factor(timepoint, levels = timepoint_order),
    timepoint_display = factor(timepoint_display, levels = timepoint_labels)
  )

step2_bin_cluster <- step2_bin_cluster |>
  mutate(
    cluster_display = factor(cluster_display, levels = unique(c(core_clusters, sensitivity_clusters))),
    pseudotime_bin = factor(pseudotime_bin, levels = pseudotime_bins)
  )

step2_bin_time <- step2_bin_time |>
  mutate(
    timepoint = factor(timepoint, levels = timepoint_order),
    timepoint_display = factor(timepoint_display, levels = timepoint_labels),
    pseudotime_bin = factor(pseudotime_bin, levels = pseudotime_bins)
  )

step1_cell_scores <- step1_cell_scores |>
  mutate(
    cluster_display = factor(as.character(cluster_display), levels = core_clusters),
    is_corridor_cluster = as.character(cluster_display) %in% core_clusters
  )

# -------------------------------------------------------------------------
# Panel A: all-25 screen
# -------------------------------------------------------------------------

step1_plot <- step1_cluster_summary |>
  mutate(
    is_core = cluster_display %in% core_clusters,
    is_top_candidate = cluster_display %in% step1_top_candidates$cluster_display,
    label_status = dplyr::case_when(
      is_core ~ "core corridor",
      is_top_candidate ~ "top screen candidate",
      TRUE ~ "other clusters"
    )
  )

a_x_range <- range(step1_plot$median_corridor_score_C10_s0, na.rm = TRUE)
a_y_range <- range(step1_plot$pct_near_corridor_C10_s0_top10, na.rm = TRUE)
a_x_pad <- diff(a_x_range) * 0.08
a_y_pad <- diff(a_y_range) * 0.10
a_xlim <- c(a_x_range[1] - a_x_pad, a_x_range[2] + a_x_pad)
a_ylim <- c(max(0, a_y_range[1] - a_y_pad), a_y_range[2] + a_y_pad)

core_screen_palette <- c(core_cluster_palette, "top screen candidate" = "#D95F02")

pA <- ggplot(step1_plot,
             aes(x = median_corridor_score_C10_s0,
                 y = pct_near_corridor_C10_s0_top10)) +
  geom_point(
    data = filter(step1_plot, !is_top_candidate & !is_core),
    aes(size = pct_all_cells),
    color = "grey78", alpha = 0.60
  ) +
  geom_point(
    data = filter(step1_plot, is_top_candidate & !is_core),
    aes(size = pct_all_cells, color = "top screen candidate"),
    alpha = 0.92
  ) +
  geom_point(
    data = filter(step1_plot, is_core),
    aes(size = pct_all_cells, color = as.character(cluster_display)),
    alpha = 0.98
  ) +
  {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      ggrepel::geom_text_repel(
        data = filter(step1_plot, is_top_candidate | is_core),
        aes(label = cluster_display),
        size = 2.7,
        max.overlaps = 60,
        min.segment.length = 0,
        box.padding = 0.28,
        point.padding = 0.18,
        segment.color = "grey75",
        seed = 123,
        family = figure_font
      )
    } else {
      geom_text(data = filter(step1_plot, is_top_candidate | is_core),
                aes(label = cluster_display),
                size = 2.7, family = figure_font)
    }
  } +
  scale_color_manual(
    values = core_screen_palette,
    breaks = c(core_clusters, "top screen candidate"),
    guide = guide_legend(override.aes = list(size = legend_point_size_umap, alpha = 1),
                         order = 1)
  ) +
  scale_size_continuous(range = c(1.1, 4.0),
                        guide = guide_legend(order = 2)) +
  coord_cartesian(xlim = a_xlim, ylim = a_ylim, clip = "off") +
  labs(
    title = "A  All-cluster transition-corridor screen",
    x = "median transition-corridor score to C10_s0",
    y = "% cluster cells in top 10% global corridor-score distribution",
    color = NULL,
    size = "% all cells"
  ) +
  base_theme() +
  legend_left_theme() +
  theme(plot.margin = margin(4, 8, 4, 4))

# -------------------------------------------------------------------------
# Panel B: global atlas bridge highlighting corridor-relevant clusters
# -------------------------------------------------------------------------

global_highlight_df <- step1_cell_scores |>
  mutate(
    cluster_display_chr = as.character(cluster_display)
  )

global_label_df <- global_highlight_df |>
  filter(is_corridor_cluster) |>
  group_by(cluster_display_chr) |>
  summarise(
    label_x = median(UMAP_1, na.rm = TRUE),
    label_y = median(UMAP_2, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(cluster_display = factor(cluster_display_chr, levels = core_clusters))

global_xlim <- range(global_highlight_df$UMAP_1, na.rm = TRUE)
global_ylim <- range(global_highlight_df$UMAP_2, na.rm = TRUE)

pB <- ggplot() +
  geom_point(
    data = filter(global_highlight_df, !is_corridor_cluster),
    aes(UMAP_1, UMAP_2),
    color = "grey86",
    size = 0.045,
    alpha = 0.42
  ) +
  geom_point(
    data = filter(global_highlight_df, is_corridor_cluster),
    aes(UMAP_1, UMAP_2, color = cluster_display),
    size = 0.19,
    alpha = 0.92
  ) +
  geom_text(
    data = global_label_df,
    aes(label_x, label_y, label = cluster_display_chr),
    family = figure_font,
    fontface = "bold",
    size = 3.0,
    color = "black"
  ) +
  scale_color_manual(
    values = core_cluster_palette,
    drop = FALSE,
    guide = guide_legend(override.aes = list(size = legend_point_size_umap, alpha = 1))
  ) +
  scale_x_continuous(breaks = c(-5, 0, 5)) +
  scale_y_continuous(breaks = c(-4, 0, 4, 8)) +
  coord_equal(xlim = global_xlim, ylim = global_ylim, expand = FALSE) +
  labs(
    title = "B  Corridor-relevant clusters in the global atlas",
    x = "UMAP_1",
    y = "UMAP_2",
    color = "cluster"
  ) +
  base_theme() +
  legend_left_theme()

# -------------------------------------------------------------------------
# Panels C and D: focused core corridor UMAPs
# -------------------------------------------------------------------------

core_cells <- step2_cells |>
  filter(corridor_space == "core") |>
  mutate(cluster_display = factor(as.character(cluster_display), levels = core_clusters))

pC <- ggplot(core_cells, aes(corridor_UMAP_1, corridor_UMAP_2, color = cluster_display)) +
  geom_point(size = 0.13, alpha = 0.88) +
  scale_color_manual(
    values = core_cluster_palette,
    drop = FALSE,
    guide = guide_legend(override.aes = list(size = legend_point_size_umap, alpha = 1))
  ) +
  coord_equal() +
  labs(
    title = "C  Focused core corridor in UMAP space",
    x = "corridor UMAP_1",
    y = "corridor UMAP_2",
    color = "cluster"
  ) +
  base_theme() +
  legend_left_theme()

pD <- ggplot(core_cells, aes(corridor_UMAP_1, corridor_UMAP_2, color = pseudotime_from_C19_s0)) +
  geom_point(size = 0.13, alpha = 0.88) +
  scale_color_viridis_c(
    option = "magma",
    na.value = "grey85",
    guide = guide_colorbar(barheight = unit(18, "pt"), barwidth = unit(4.5, "pt"))
  ) +
  coord_equal() +
  labs(
    title = "D  Graph distance from C19_s0 along corridor",
    x = "corridor UMAP_1",
    y = "corridor UMAP_2",
    color = "scaled\ndistance\n0 = near C19_s0"
  ) +
  base_theme() +
  legend_left_theme()

# -------------------------------------------------------------------------
# Panels E and F: complete, re-normalized stacked bars
# -------------------------------------------------------------------------

core_bin_cluster_complete <- step2_bin_cluster |>
  filter(corridor_space == "core") |>
  mutate(
    pseudotime_bin = factor(as.character(pseudotime_bin), levels = pseudotime_bins),
    cluster_display = factor(as.character(cluster_display), levels = core_clusters)
  ) |>
  select(corridor_space, pseudotime_bin, cluster_display, n_cells) |>
  tidyr::complete(
    corridor_space = "core",
    pseudotime_bin = factor(pseudotime_bins, levels = pseudotime_bins),
    cluster_display = factor(core_clusters, levels = core_clusters),
    fill = list(n_cells = 0)
  ) |>
  group_by(pseudotime_bin) |>
  mutate(
    total_bin_cells = sum(n_cells, na.rm = TRUE),
    pct_bin = ifelse(total_bin_cells > 0, n_cells / total_bin_cells * 100, 0)
  ) |>
  ungroup()

core_bin_time_complete <- step2_bin_time |>
  filter(corridor_space == "core") |>
  mutate(
    pseudotime_bin = factor(as.character(pseudotime_bin), levels = pseudotime_bins),
    timepoint = factor(as.character(timepoint), levels = timepoint_order)
  ) |>
  select(corridor_space, pseudotime_bin, timepoint, n_cells) |>
  tidyr::complete(
    corridor_space = "core",
    pseudotime_bin = factor(pseudotime_bins, levels = pseudotime_bins),
    timepoint = factor(timepoint_order, levels = timepoint_order),
    fill = list(n_cells = 0)
  ) |>
  group_by(pseudotime_bin) |>
  mutate(
    total_bin_cells = sum(n_cells, na.rm = TRUE),
    pct_bin = ifelse(total_bin_cells > 0, n_cells / total_bin_cells * 100, 0)
  ) |>
  ungroup()

check_D <- check_pct_sums(core_bin_cluster_complete, "pseudotime_bin", "Figure3_v10_panel_D_cluster_composition_check.csv")
check_E <- check_pct_sums(core_bin_time_complete, "pseudotime_bin", "Figure3_v10_panel_E_time_composition_check.csv")

pE <- ggplot(core_bin_cluster_complete,
             aes(x = pseudotime_bin, y = pct_bin, fill = cluster_display)) +
  geom_col(width = 0.78) +
  scale_fill_manual(
    values = core_cluster_palette,
    drop = FALSE,
    guide = guide_legend(override.aes = list(size = legend_bar_key_size, alpha = 1))
  ) +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100),
                     expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(
    title = "E  Cluster composition along pseudotime",
    x = "pseudotime bins from C19_s0 (early) to C10 side (late)",
    y = "% cells per bin",
    fill = "cluster"
  ) +
  base_theme() +
  legend_left_theme()

pF <- ggplot(core_bin_time_complete,
             aes(x = pseudotime_bin, y = pct_bin, fill = timepoint)) +
  geom_col(width = 0.78) +
  scale_fill_manual(
    values = time_palette,
    labels = timepoint_labels,
    drop = FALSE,
    guide = guide_legend(override.aes = list(size = legend_bar_key_size, alpha = 1))
  ) +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100),
                     expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(
    title = "F  Time composition along pseudotime",
    x = "pseudotime bins from C19_s0 (early) to C10 side (late)",
    y = "% cells per bin",
    fill = "time"
  ) +
  base_theme() +
  legend_left_theme()

# -------------------------------------------------------------------------
# Panel G: Figure 1D / Figure 2C/F style dotplot with right-side stage strips
# -------------------------------------------------------------------------

marker_core <- step2_marker |>
  filter(corridor_space == "core", !is.na(mean_expression)) |>
  mutate(
    pseudotime_bin = factor(pseudotime_bin, levels = pseudotime_bins),
    display_symbol = factor(display_symbol, levels = rev(c("WOX5", "PLT1", "SCR", "CUC2", "ESR2", "WUS", "STM", "CLV3"))),
    stage_group = factor(stage_group, levels = c("Root / regeneration competence",
                                                 "Shoot-founder / acquisition",
                                                 "SAM initiation")),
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
# Save panels and main figure
# -------------------------------------------------------------------------

manifest <- list()
manifest[[1]] <- save_plot(pA, "Fig3A_all25_corridor_screen_v10", 5.3, 5.2)
manifest[[2]] <- save_plot(pB, "Fig3B_global_atlas_corridor_clusters_v10", 5.3, 5.2)
manifest[[3]] <- save_plot(pC, "Fig3C_core_corridor_umap_by_cluster_v10", 5.3, 3.8)
manifest[[4]] <- save_plot(pD, "Fig3D_core_corridor_distance_from_C19s0_v10", 5.3, 3.8)
manifest[[5]] <- save_plot(pE, "Fig3E_cluster_composition_pseudotime_v10", 5.3, 3.4)
manifest[[6]] <- save_plot(pF, "Fig3F_time_composition_pseudotime_v10", 5.3, 3.4)
manifest[[7]] <- save_plot(pG, "Fig3G_8gene_marker_progression_v10", 10.5, 4.8)

# Main layout with a dedicated guide column.
# Collecting guides into a fixed right-side guide area keeps A/B, C/D and E/F
# panel columns the same width and prevents legend blocks from floating at
# inconsistent positions.
fig3_main <- wrap_plots(
  A = pA,
  B = pB,
  C = pC,
  D = pD,
  E = pE,
  F = pF,
  G = pG,
  H = guide_area(),
  design = "
ABH
CDH
EFH
GGH
",
  widths = c(1, 1, 0.24),
  heights = c(1.0, 1.0, 0.90, 1.15)
) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Figure 3. A focused transition-corridor analysis identifies candidate intermediate states",
    theme = theme(plot.title = element_text(face = "bold", size = 11, family = figure_font))
  ) &
  theme(
    legend.position = "right",
    legend.box.just = "left",
    legend.justification = c(0, 0.5),
    legend.text.align = 0,
    legend.title = element_text(hjust = 0)
  )

manifest[[8]] <- save_plot(fig3_main, "Figure3_transition_corridor_main_core_v10", 14.6, 12.3)

write.csv(bind_rows(manifest),
          file.path(out_table_dir, "Figure3_figure_manifest_v10.csv"),
          row.names = FALSE)

run_summary <- data.frame(
  item = c(
    "main_figure_basis",
    "panel_A_source",
    "panels_C_to_G_source",
    "core_corridor_clusters",
    "v7_fix", "v9_layout_fix",
    "interpretive_guardrail"
  ),
  value = c(
    "Step 1 all-25 screen plus Step 2 core corridor",
    "Fig3_step1_all25_cluster_corridor_summary.csv",
    "Figure3_transition_corridor_step2_v2 CSV outputs; panel B additionally uses Step 1 cell-level global UMAP coordinates",
    paste(core_clusters, collapse = ", "),
    "v7 fixed axis padding, legend size/alignment, D/E complete stacked-bar data, and Figure-1-style right strips in the marker panel.",
    "v9/v10 use a shared right-side guide area and the AB/CD/EF/GG layout so the two data columns remain aligned.",
    "Graph-distance pseudotime is a transition-corridor analysis, not lineage proof."
  )
)
write.csv(run_summary,
          file.path(out_table_dir, "Figure3_run_summary_v10.csv"),
          row.names = FALSE)

message2("Done.")
message2("Main figure:")
message2("  ", file.path(out_fig_dir, "Figure3_transition_corridor_main_core_v10.pdf"))
message2("Composition checks:")
message2("  ", file.path(out_table_dir, "Figure3_v10_panel_D_cluster_composition_check.csv"))
message2("  ", file.path(out_table_dir, "Figure3_v10_panel_E_time_composition_check.csv"))
