#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 71_make_main_figure3_transition_corridor.R
#
# Purpose:
#   Generate the main Figure 3 candidate from completed Step 1 and Step 2
#   transition-corridor outputs.
#
# Main Figure 3 logic:
#   A. All-25 global-cluster corridor screen identifies non-dominant candidate
#      intermediates rather than simply recovering the dominant backbone.
#   B-C. Focused core corridor manifold (C19, C16, C7, C10) shows graph
#        ordering from C19_s0 toward C10 substates.
#   D-E. Cluster and time composition along graph-distance pseudotime.
#   F. 8-gene marker progression along the focused core corridor.
#
# Main figure uses:
#   - Step 1 all-25 cluster screen
#   - Step 2 core corridor
#
# Sensitivity figure uses:
#   - Step 2 sensitivity corridor
#
# This script is visualization-only. It does not perform new clustering,
# graph construction, marker discovery, or pseudotime inference.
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
# User options
# -------------------------------------------------------------------------

png_dpi <- 600
figure_font <- "Arial"

out_fig_dir <- file.path("outputs", "figures", "manuscript_figures", "Figure3_transition_corridor_main")
out_table_dir <- file.path("outputs", "tables", "Figure3_transition_corridor_main")
dir.create(out_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table_dir, recursive = TRUE, showWarnings = FALSE)

# Input directories from completed analyses.
step1_table_dir <- file.path("outputs", "tables", "Figure3_transition_corridor_step1_all25")
step2_table_dir <- file.path("outputs", "tables", "Figure3_transition_corridor_step2_v2")

# -------------------------------------------------------------------------
# Plotting specification
# -------------------------------------------------------------------------

panel_base_size <- 7.6
panel_title_size <- 8.6
axis_title_size <- 7.2
axis_text_size <- 6.3
legend_title_size <- 6.6
legend_text_size <- 6.1
strip_text_size <- 6.4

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

base_theme <- function(base_size = panel_base_size) {
  theme_classic(base_size = base_size, base_family = figure_font) +
    theme(
      plot.title = element_text(face = "bold", size = panel_title_size),
      plot.subtitle = element_text(size = axis_text_size, color = "grey35"),
      axis.title = element_text(size = axis_title_size),
      axis.text = element_text(size = axis_text_size),
      legend.title = element_text(size = legend_title_size),
      legend.text = element_text(size = legend_text_size),
      legend.key.size = unit(4.0, "pt"),
      legend.spacing.y = unit(1.0, "pt"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text = element_text(face = "bold", size = strip_text_size),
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

read_required_csv <- function(path) {
  if (!file.exists(path)) stop("Missing required CSV: ", path, call. = FALSE)
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

# -------------------------------------------------------------------------
# Load completed Step 1/2 outputs
# -------------------------------------------------------------------------

message2("Reading Step 1 and Step 2 corridor outputs...")

step1_cluster_summary <- read_required_csv(file.path(step1_table_dir, "Fig3_step1_all25_cluster_corridor_summary.csv"))
step1_top_candidates <- read_required_csv(file.path(step1_table_dir, "Fig3_step1_top_candidate_clusters.csv"))

step2_cells <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_cell_scores_all_spaces.csv"))
step2_cluster_summary <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_cluster_summary_all_spaces.csv"))
step2_bin_cluster <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_cluster_composition_by_pseudotime_bin.csv"))
step2_bin_time <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_time_composition_by_pseudotime_bin.csv"))
step2_marker <- read_required_csv(file.path(step2_table_dir, "Fig3_step2_8gene_marker_progression.csv"))

# Standardize selected ordering.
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

pA <- ggplot(step1_plot,
             aes(x = median_corridor_score_C10_s0,
                 y = pct_near_corridor_C10_s0_top10)) +
  geom_point(aes(size = pct_all_cells),
             color = "grey75", alpha = 0.70) +
  geom_point(data = filter(step1_plot, is_top_candidate),
             aes(size = pct_all_cells, color = label_status),
             alpha = 0.92) +
  geom_point(data = filter(step1_plot, is_core),
             aes(size = pct_all_cells, color = label_status),
             alpha = 0.98) +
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
      geom_text(
        data = filter(step1_plot, is_top_candidate | is_core),
        aes(label = cluster_display),
        size = 2.7,
        family = figure_font
      )
    }
  } +
  scale_color_manual(values = c("core corridor" = "#009E73",
                                "top screen candidate" = "#D95F02",
                                "other clusters" = "grey70")) +
  scale_size_continuous(range = c(1.1, 4.0)) +
  labs(
    title = "A  All-cluster transition-corridor screen",
    x = "median corridor score to C10_s0",
    y = "% cells in top 10% corridor",
    color = NULL,
    size = "% all cells"
  ) +
  base_theme() +
  theme(legend.position = "right")

# -------------------------------------------------------------------------
# Panels B/C: focused core corridor UMAPs
# -------------------------------------------------------------------------

core_cells <- step2_cells |>
  filter(corridor_space == "core") |>
  mutate(
    cluster_display = factor(as.character(cluster_display), levels = core_clusters)
  )

pB <- ggplot(core_cells, aes(corridor_UMAP_1, corridor_UMAP_2, color = cluster_display)) +
  geom_point(size = 0.13, alpha = 0.88) +
  scale_color_manual(values = core_cluster_palette, drop = FALSE) +
  coord_equal() +
  labs(
    title = "B  Focused core corridor by cluster",
    x = "corridor UMAP_1",
    y = "corridor UMAP_2",
    color = "cluster"
  ) +
  base_theme()

pC <- ggplot(core_cells, aes(corridor_UMAP_1, corridor_UMAP_2, color = pseudotime_from_C19_s0)) +
  geom_point(size = 0.13, alpha = 0.88) +
  scale_color_viridis_c(option = "magma", na.value = "grey85") +
  coord_equal() +
  labs(
    title = "C  Graph distance from C19_s0",
    x = "corridor UMAP_1",
    y = "corridor UMAP_2",
    color = "scaled\ndistance"
  ) +
  base_theme()

# -------------------------------------------------------------------------
# Panels D/E: composition along pseudotime
# -------------------------------------------------------------------------

core_bin_cluster <- step2_bin_cluster |>
  filter(corridor_space == "core") |>
  mutate(cluster_display = factor(as.character(cluster_display), levels = core_clusters))

pD <- ggplot(core_bin_cluster,
             aes(x = pseudotime_bin, y = pct_bin, fill = cluster_display)) +
  geom_col(width = 0.78) +
  scale_fill_manual(values = core_cluster_palette, drop = FALSE) +
  labs(
    title = "D  Cluster composition along pseudotime",
    x = "pseudotime bin from C19_s0",
    y = "% cells per bin",
    fill = "cluster"
  ) +
  base_theme()

core_bin_time <- step2_bin_time |>
  filter(corridor_space == "core") |>
  mutate(
    timepoint = factor(as.character(timepoint), levels = timepoint_order),
    timepoint_display = factor(as.character(timepoint_display), levels = timepoint_labels)
  )

pE <- ggplot(core_bin_time,
             aes(x = pseudotime_bin, y = pct_bin, fill = timepoint)) +
  geom_col(width = 0.78) +
  scale_fill_manual(values = time_palette, labels = timepoint_labels, drop = FALSE) +
  labs(
    title = "E  Time composition along pseudotime",
    x = "pseudotime bin from C19_s0",
    y = "% cells per bin",
    fill = "time"
  ) +
  base_theme()

# -------------------------------------------------------------------------
# Panel F: marker progression
# -------------------------------------------------------------------------

marker_core <- step2_marker |>
  filter(corridor_space == "core", !is.na(mean_expression)) |>
  mutate(
    pseudotime_bin = factor(pseudotime_bin, levels = paste0("B", 1:10)),
    display_symbol = factor(display_symbol, levels = rev(c("WOX5", "PLT1", "SCR", "CUC2", "ESR2", "WUS", "STM", "CLV3"))),
    stage_group = factor(stage_group, levels = c("Root / regeneration competence",
                                                 "Shoot-founder / acquisition",
                                                 "SAM initiation"))
  )

pF <- ggplot(marker_core,
             aes(x = pseudotime_bin,
                 y = display_symbol,
                 size = pct_expressing,
                 color = scaled_mean_expression)) +
  geom_point(alpha = 0.92) +
  facet_grid(stage_group ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(range = c(0.3, 4.8), limits = c(0, NA)) +
  scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(
    title = "F  8-gene progression along pseudotime",
    x = "pseudotime bin from C19_s0",
    y = NULL,
    size = "% expressing",
    color = "scaled mean\nexpression"
  ) +
  base_theme() +
  theme(
    strip.text.y = element_text(angle = 0, face = "bold"),
    legend.box = "vertical"
  )

# -------------------------------------------------------------------------
# Main figure layout
# -------------------------------------------------------------------------

manifest <- list()
manifest[[length(manifest) + 1]] <- save_plot(pA, "Fig3A_all25_corridor_screen", 4.8, 4.0)
manifest[[length(manifest) + 1]] <- save_plot(pB, "Fig3B_core_corridor_umap_by_cluster", 4.8, 4.0)
manifest[[length(manifest) + 1]] <- save_plot(pC, "Fig3C_core_corridor_distance_from_C19s0", 4.8, 4.0)
manifest[[length(manifest) + 1]] <- save_plot(pD, "Fig3D_cluster_composition_pseudotime", 5.4, 3.4)
manifest[[length(manifest) + 1]] <- save_plot(pE, "Fig3E_time_composition_pseudotime", 5.4, 3.4)
manifest[[length(manifest) + 1]] <- save_plot(pF, "Fig3F_8gene_marker_progression", 8.2, 4.6)

fig3_main <- wrap_plots(
  A = pA,
  B = pB,
  C = pC,
  D = pD,
  E = pE,
  F = pF,
  design = "
ABC
DDE
FFF
",
  widths = c(1, 1, 1),
  heights = c(1.0, 0.82, 1.06)
) +
  plot_annotation(
    title = "Figure 3. A focused transition-corridor analysis identifies candidate intermediate states",
    theme = theme(plot.title = element_text(face = "bold", size = 11, family = figure_font))
  )

manifest[[length(manifest) + 1]] <- save_plot(fig3_main, "Figure3_transition_corridor_main_core", 14.5, 11.2)

# -------------------------------------------------------------------------
# Sensitivity figure
# -------------------------------------------------------------------------

sens_cells <- step2_cells |>
  filter(corridor_space == "sensitivity") |>
  mutate(cluster_display = factor(as.character(cluster_display), levels = sensitivity_clusters))

pS1 <- ggplot(sens_cells, aes(corridor_UMAP_1, corridor_UMAP_2, color = cluster_display)) +
  geom_point(size = 0.10, alpha = 0.84) +
  scale_color_manual(values = sensitivity_cluster_palette, drop = FALSE) +
  coord_equal() +
  labs(title = "Sensitivity corridor by cluster",
       x = "corridor UMAP_1", y = "corridor UMAP_2", color = "cluster") +
  base_theme()

pS2 <- ggplot(sens_cells, aes(corridor_UMAP_1, corridor_UMAP_2, color = pseudotime_from_C19_s0)) +
  geom_point(size = 0.10, alpha = 0.84) +
  scale_color_viridis_c(option = "magma", na.value = "grey85") +
  coord_equal() +
  labs(title = "Sensitivity graph distance from C19_s0",
       x = "corridor UMAP_1", y = "corridor UMAP_2", color = "scaled\ndistance") +
  base_theme()

sens_bin_cluster <- step2_bin_cluster |>
  filter(corridor_space == "sensitivity") |>
  mutate(cluster_display = factor(as.character(cluster_display), levels = sensitivity_clusters))

pS3 <- ggplot(sens_bin_cluster, aes(x = pseudotime_bin, y = pct_bin, fill = cluster_display)) +
  geom_col(width = 0.78) +
  scale_fill_manual(values = sensitivity_cluster_palette, drop = FALSE) +
  labs(title = "Sensitivity cluster composition along pseudotime",
       x = "pseudotime bin from C19_s0", y = "% cells per bin", fill = "cluster") +
  base_theme()

sens_bin_time <- step2_bin_time |> filter(corridor_space == "sensitivity")
pS4 <- ggplot(sens_bin_time, aes(x = pseudotime_bin, y = pct_bin, fill = timepoint)) +
  geom_col(width = 0.78) +
  scale_fill_manual(values = time_palette, labels = timepoint_labels, drop = FALSE) +
  labs(title = "Sensitivity time composition along pseudotime",
       x = "pseudotime bin from C19_s0", y = "% cells per bin", fill = "time") +
  base_theme()

marker_sens <- step2_marker |>
  filter(corridor_space == "sensitivity", !is.na(mean_expression)) |>
  mutate(
    pseudotime_bin = factor(pseudotime_bin, levels = paste0("B", 1:10)),
    display_symbol = factor(display_symbol, levels = rev(c("WOX5", "PLT1", "SCR", "CUC2", "ESR2", "WUS", "STM", "CLV3"))),
    stage_group = factor(stage_group, levels = c("Root / regeneration competence",
                                                 "Shoot-founder / acquisition",
                                                 "SAM initiation"))
  )

pS5 <- ggplot(marker_sens,
              aes(x = pseudotime_bin, y = display_symbol,
                  size = pct_expressing,
                  color = scaled_mean_expression)) +
  geom_point(alpha = 0.92) +
  facet_grid(stage_group ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(range = c(0.3, 4.8), limits = c(0, NA)) +
  scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(title = "Sensitivity 8-gene progression",
       x = "pseudotime bin from C19_s0", y = NULL,
       size = "% expressing", color = "scaled mean\nexpression") +
  base_theme() +
  theme(strip.text.y = element_text(angle = 0, face = "bold"))

sens_fig <- (pS1 + pS2) / (pS3 + pS4) / pS5 +
  plot_layout(heights = c(1.0, 0.82, 1.05)) +
  plot_annotation(
    title = "Extended Figure 3. Sensitivity transition corridor including late atlas-context clusters",
    theme = theme(plot.title = element_text(face = "bold", size = 11, family = figure_font))
  )
manifest[[length(manifest) + 1]] <- save_plot(sens_fig, "Extended_Figure3_sensitivity_corridor", 12.5, 11.0)

# -------------------------------------------------------------------------
# Source data
# -------------------------------------------------------------------------

write.csv(step1_cluster_summary,
          file.path(out_table_dir, "Figure3_source_step1_all25_cluster_summary.csv"),
          row.names = FALSE)
write.csv(step1_top_candidates,
          file.path(out_table_dir, "Figure3_source_step1_top_candidates.csv"),
          row.names = FALSE)
write.csv(filter(step2_cluster_summary, corridor_space == "core"),
          file.path(out_table_dir, "Figure3_source_core_cluster_summary.csv"),
          row.names = FALSE)
write.csv(filter(step2_bin_cluster, corridor_space == "core"),
          file.path(out_table_dir, "Figure3_source_core_cluster_composition.csv"),
          row.names = FALSE)
write.csv(filter(step2_bin_time, corridor_space == "core"),
          file.path(out_table_dir, "Figure3_source_core_time_composition.csv"),
          row.names = FALSE)
write.csv(marker_core,
          file.path(out_table_dir, "Figure3_source_core_marker_progression.csv"),
          row.names = FALSE)
write.csv(bind_rows(manifest),
          file.path(out_table_dir, "Figure3_figure_manifest.csv"),
          row.names = FALSE)

run_summary <- data.frame(
  item = c(
    "main_figure_basis",
    "panel_A_source",
    "panels_B_to_F_source",
    "core_corridor_clusters",
    "sensitivity_corridor_clusters",
    "interpretive_guardrail"
  ),
  value = c(
    "Step 1 all-25 screen plus Step 2 core corridor",
    "Fig3_step1_all25_cluster_corridor_summary.csv",
    "Figure3_transition_corridor_step2_v2 CSV outputs",
    paste(core_clusters, collapse = ", "),
    paste(sensitivity_clusters, collapse = ", "),
    "Graph-distance pseudotime is a transition-corridor analysis, not lineage proof."
  )
)
write.csv(run_summary,
          file.path(out_table_dir, "Figure3_run_summary.csv"),
          row.names = FALSE)

message2("Done.")
message2("Main figure:")
message2("  ", file.path(out_fig_dir, "Figure3_transition_corridor_main_core.pdf"))
message2("Sensitivity figure:")
message2("  ", file.path(out_fig_dir, "Extended_Figure3_sensitivity_corridor.pdf"))
