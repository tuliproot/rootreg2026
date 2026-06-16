#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 73_make_main_figure3_transition_corridor_v3_suggestions.R
#
# Figure 3 layout-standardized version
# - A at left, spanning first two rows
# - B above C on the right; together same total height as A
# - D and E on second row, same size and aligned left/right
# - F on third row, full width
# - F uses dotplot style aligned with Figure 1D and Figure 2C/F
# -------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(patchwork)
})

set.seed(123)

png_dpi <- 600
figure_font <- "Arial"

# v6 writes to a new output folder and fixes duplicate legend.title in base_theme.
out_fig_dir <- file.path("outputs", "figures", "manuscript_figures", "Figure3_transition_corridor_main_v6")
out_table_dir <- file.path("outputs", "tables", "Figure3_transition_corridor_main_v6")
dir.create(out_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table_dir, recursive = TRUE, showWarnings = FALSE)

step1_table_dir <- file.path("outputs", "tables", "Figure3_transition_corridor_step1_all25")
step2_table_dir <- file.path("outputs", "tables", "Figure3_transition_corridor_step2_v2")

panel_base_size <- 7.6
panel_title_size <- 8.6
axis_title_size <- 7.2
axis_text_size <- 6.3
legend_title_size <- 6.6
legend_text_size <- 6.1
strip_text_size <- 6.4

# Legend specifications aligned to Figure 1 UMAP panels.
legend_point_size_umap <- 3.0
legend_bar_point_size <- 3.0
legend_key_size_std <- unit(4.5, "pt")
legend_spacing_y_std <- unit(1.0, "pt")

timepoint_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
timepoint_labels <- c("D4", "D6", "D8", "D10", "D14", "D16")
names(timepoint_labels) <- timepoint_order

core_clusters <- c("C19", "C7", "C16", "C10")
sensitivity_clusters <- c("C19", "C20", "C7", "C16", "C10", "C11", "C8", "C1", "C5")

core_cluster_palette <- c(
  "C19" = "#66C2A5",
  "C7"  = "#C77CFF",
  "C16" = "#7CAE00",
  "C10" = "#F8766D"
)

sensitivity_cluster_palette <- c(
  "C19" = "#66C2A5",
  "C20" = "#00BFC4",
  "C7"  = "#C77CFF",
  "C16" = "#7CAE00",
  "C10" = "#F8766D",
  "C11" = "#B79F00",
  "C8"  = "#F564E3",
  "C1"  = "#619CFF",
  "C5"  = "#CC79A7"
)

time_palette <- c(
  "D4-root"  = "#253494",
  "D6-root"  = "#2C7FB8",
  "D8-root"  = "#41B6C4",
  "D10-root" = "#7FCDBB",
  "D14-root" = "#FDBB84",
  "D16-root" = "#E31A1C"
)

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

save_plot <- function(plot, stem, width, height) {
  pdf_path <- file.path(out_fig_dir, paste0(stem, ".pdf"))
  png_path <- file.path(out_fig_dir, paste0(stem, ".png"))
  ggsave(pdf_path, plot, width = width, height = height, units = "in", device = cairo_pdf)
  ggsave(png_path, plot, width = width, height = height, units = "in", dpi = png_dpi)
  invisible(data.frame(file = stem, pdf = pdf_path, png = png_path))
}

message2("Reading Step 1 and Step 2 corridor outputs...")
step1_cluster_summary <- read_required_csv(file.path(step1_table_dir, "Fig3_step1_all25_cluster_corridor_summary.csv"))
step1_top_candidates <- read_required_csv(file.path(step1_table_dir, "Fig3_step1_top_candidate_clusters.csv"))
step2_cells <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_cell_scores_all_spaces.csv"))
step2_cluster_summary <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_cluster_summary_all_spaces.csv"))
step2_bin_cluster <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_cluster_composition_by_pseudotime_bin.csv"))
step2_bin_time <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_time_composition_by_pseudotime_bin.csv"))
step2_marker <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_8gene_marker_progression.csv"))

step2_cells <- step2_cells |>
  mutate(
    cluster_display = factor(cluster_display, levels = unique(c(core_clusters, sensitivity_clusters))),
    pseudotime_bin = factor(pseudotime_bin, levels = paste0("B", 1:10)),
    timepoint = factor(timepoint, levels = timepoint_order),
    timepoint_display = factor(timepoint_display, levels = timepoint_labels)
  )

step2_bin_cluster <- step2_bin_cluster |>
  mutate(
    cluster_display = factor(cluster_display, levels = unique(c(core_clusters, sensitivity_clusters))),
    pseudotime_bin = factor(pseudotime_bin, levels = paste0("B", 1:10))
  )

step2_bin_time <- step2_bin_time |>
  mutate(
    timepoint = factor(timepoint, levels = timepoint_order),
    timepoint_display = factor(timepoint_display, levels = timepoint_labels),
    pseudotime_bin = factor(pseudotime_bin, levels = paste0("B", 1:10))
  )

# A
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
        segment.color = "grey75",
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
  labs(
    title = "A  All-cluster transition-corridor screen",
    x = "median transition-corridor score to C10_s0",
    y = "% cluster cells in top 10% global corridor-score distribution",
    color = NULL,
    size = "% all cells"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.00, 0.06))) +
  scale_x_continuous(expand = expansion(mult = c(0.00, 0.04))) +
  base_theme() +
  theme(
    legend.position = "right",
    legend.box.just = "left",
    legend.justification = c(0, 0.5)
  )

# B/C
core_cells <- step2_cells |> filter(corridor_space == "core") |>
  mutate(cluster_display = factor(as.character(cluster_display), levels = core_clusters))

pB <- ggplot(core_cells, aes(corridor_UMAP_1, corridor_UMAP_2, color = cluster_display)) +
  geom_point(size = 0.13, alpha = 0.88) +
  scale_color_manual(
    values = core_cluster_palette,
    drop = FALSE,
    guide = guide_legend(override.aes = list(size = legend_point_size_umap, alpha = 1))
  ) +
  coord_equal() +
  labs(title = "B  Focused core corridor in UMAP space",
       x = "corridor UMAP_1", y = "corridor UMAP_2", color = "cluster") +
  base_theme() +
  theme(
    legend.position = "right",
    legend.box.just = "left",
    legend.justification = c(0, 0.5)
  )

pC <- ggplot(core_cells, aes(corridor_UMAP_1, corridor_UMAP_2, color = pseudotime_from_C19_s0)) +
  geom_point(size = 0.13, alpha = 0.88) +
  scale_color_viridis_c(
    option = "magma",
    na.value = "grey85",
    guide = guide_colorbar(barheight = unit(18, "pt"), barwidth = unit(4.5, "pt"))
  ) +
  coord_equal() +
  labs(title = "C  Graph distance from C19_s0 along corridor",
       x = "corridor UMAP_1", y = "corridor UMAP_2", color = "scaled\ndistance\n0 = near C19_s0") +
  base_theme() +
  theme(
    legend.position = "right",
    legend.box.just = "left",
    legend.justification = c(0, 0.5)
  )

# D/E same size
core_bin_cluster <- step2_bin_cluster |>
  filter(corridor_space == "core") |>
  mutate(cluster_display = factor(as.character(cluster_display), levels = core_clusters))

pD <- ggplot(core_bin_cluster,
             aes(x = pseudotime_bin, y = pct_bin, fill = cluster_display)) +
  geom_col(width = 0.78) +
  scale_fill_manual(
    values = core_cluster_palette,
    drop = FALSE,
    guide = guide_legend(override.aes = list(size = legend_bar_point_size, alpha = 1))
  ) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(title = "D  Cluster composition along pseudotime",
       x = "pseudotime bins from C19_s0 (early) to C10 side (late)",
       y = "% cells per bin", fill = "cluster") +
  base_theme()

core_bin_time <- step2_bin_time |>
  filter(corridor_space == "core") |>
  mutate(timepoint = factor(as.character(timepoint), levels = timepoint_order))

pE <- ggplot(core_bin_time,
             aes(x = pseudotime_bin, y = pct_bin, fill = timepoint)) +
  geom_col(width = 0.78) +
  scale_fill_manual(
    values = time_palette,
    labels = timepoint_labels,
    drop = FALSE,
    guide = guide_legend(override.aes = list(size = legend_bar_point_size, alpha = 1))
  ) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(title = "E  Time composition along pseudotime",
       x = "pseudotime bins from C19_s0 (early) to C10 side (late)",
       y = "% cells per bin", fill = "time") +
  base_theme()

# F standardized like Fig1D / Fig2C/F
marker_core <- step2_marker |>
  filter(corridor_space == "core", !is.na(mean_expression)) |>
  mutate(
    pseudotime_bin = factor(pseudotime_bin, levels = paste0("B", 1:10)),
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

pF <- ggplot(marker_core,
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
  labs(title = "F  8-gene progression along pseudotime",
       x = "pseudotime bins from C19_s0 (early) to C10 side (late)", y = NULL,
       size = "% expressing\n(within bin)", color = "scaled mean\nexpression\n(per gene)") +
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

manifest <- list()
manifest[[1]] <- save_plot(pA, "Fig3A_all25_corridor_screen_v6", 4.8, 7.8)
manifest[[2]] <- save_plot(pB, "Fig3B_core_corridor_umap_by_cluster_v6", 4.8, 3.7)
manifest[[3]] <- save_plot(pC, "Fig3C_core_corridor_distance_from_C19s0_v6", 4.8, 3.7)
manifest[[4]] <- save_plot(pD, "Fig3D_cluster_composition_pseudotime_v6", 4.8, 3.4)
manifest[[5]] <- save_plot(pE, "Fig3E_time_composition_pseudotime_v6", 4.8, 3.4)
manifest[[6]] <- save_plot(pF, "Fig3F_8gene_marker_progression_v6", 10.0, 4.8)

# standardized layout
# A occupies the left of B+C. D and E occupy the next row with identical
# column width; F spans the full third row. This explicit design improves
# column alignment relative to nested patchwork compositions.
fig3_main <- wrap_plots(
  A = pA,
  B = pB,
  C = pC,
  D = pD,
  E = pE,
  F = pF,
  design = "
AB
AC
DE
FF
",
  widths = c(1, 1),
  heights = c(1.0, 1.0, 0.90, 1.15)
) +
  plot_annotation(
    title = "Figure 3. A focused transition-corridor analysis identifies candidate intermediate states",
    theme = theme(plot.title = element_text(face = "bold", size = 11, family = figure_font))
  )

manifest[[7]] <- save_plot(fig3_main, "Figure3_transition_corridor_main_core_v6_fix_duplicate_legend_title", 12.8, 12.2)

# save source files summary
write.csv(bind_rows(manifest),
          file.path(out_table_dir, "Figure3_figure_manifest_v6.csv"),
          row.names = FALSE)

message2("Done.")
message2("Main figure:")
message2("  ", file.path(out_fig_dir, "Figure3_transition_corridor_main_core_v6_fix_duplicate_legend_title.pdf"))
