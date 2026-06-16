#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 35_make_main_figure1_redesigned_v3.R
#
# Redesigned manuscript Figure 1:
# A time-course atlas identifies a rare off-axis candidate founder-like population
# during shoot regeneration.
#
# Main message:
#   The global time-course atlas captures population-level dynamics after
#   transfer from CIM to SIM, but the candidate shoot-founder-like signal is
#   rare and off-axis. Therefore, the dominant high-abundance temporal backbone should
#   not be interpreted as the shoot-progenitor trajectory.
#
# Main panels:
#   A. Experimental design: root explants -> CIM -> transfer to SIM -> D4-D16
#   B. Global UMAP by time after SIM transfer
#   C. Global UMAP by selected key clusters
#   D. Cluster abundance versus founder-like enrichment
#   E. C10 highlighted on the global UMAP
#
# Optional extended panels:
#   Ext1A. Cluster-time composition heatmap
#   Ext1B. Dynamic module heatmap along dominant population-level backbone
#
# This script is visualization-only. It does not perform new clustering,
# trajectory inference, DEG analysis, marker discovery, or GO enrichment.
# -------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

set.seed(123)

# -------------------------------------------------------------------------
# User options
# -------------------------------------------------------------------------

make_main_figure <- TRUE
make_extended_population_dynamics <- TRUE

png_dpi <- 600
point_size_umap <- 0.055
point_alpha_umap <- 0.75
point_size_highlight <- 0.11
panel_base_size <- 8.5
label_size <- 3.0

# The display label "C10" corresponds to internal "cl10".
key_clusters <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5", "cl10")
dominant_backbone_clusters <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5")

timepoint_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
timepoint_labels <- c("D4", "D6", "D8", "D10", "D14", "D16")
names(timepoint_labels) <- timepoint_order

out_dir <- file.path("outputs", "figures", "manuscript_figures", "fig1_redesigned_v3")
out_table_dir <- file.path("outputs", "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# Input files
# -------------------------------------------------------------------------

rds_candidates <- c(
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"),
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed.rds"),
  file.path("data", "raw", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014.rds")
)

table_candidates <- list(
  v3_score_by_cluster = c(
    file.path("outputs", "tables", "v3_0_score_summary_by_cluster.csv"),
    "v3_0_score_summary_by_cluster.csv"
  ),
  v2_shoot_rank = c(
    file.path("outputs", "tables", "v2_4_shoot_identity_score_ranked_clusters.csv"),
    "v2_4_shoot_identity_score_ranked_clusters.csv"
  ),
  dynamic_cluster = c(
    file.path("outputs", "tables", "dynamic_cluster_classification.csv"),
    "dynamic_cluster_classification.csv"
  ),
  module_backbone = c(
    file.path("outputs", "tables", "v1_4_backbone_module_summary.csv"),
    "v1_4_backbone_module_summary.csv"
  ),
  module_summary = c(
    file.path("outputs", "tables", "v1_5_module_summary.csv"),
    "v1_5_module_summary.csv"
  )
)

# -------------------------------------------------------------------------
# Helper functions
# -------------------------------------------------------------------------

find_first_existing <- function(paths, label = "file") {
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0) {
    stop("Could not find ", label, ". Tried:\n  ", paste(paths, collapse = "\n  "), call. = FALSE)
  }
  hit[[1]]
}

find_optional <- function(paths) {
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0) return(NA_character_)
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

base_theme <- function(base_size = panel_base_size) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1),
      plot.subtitle = element_text(size = base_size - 1, color = "grey30"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 2),
      strip.background = element_rect(fill = "grey95", color = NA),
      strip.text = element_text(face = "bold", size = base_size - 1),
      plot.margin = margin(4, 4, 4, 4)
    )
}

save_plot <- function(plot, stem, width, height) {
  pdf_path <- file.path(out_dir, paste0(stem, ".pdf"))
  png_path <- file.path(out_dir, paste0(stem, ".png"))
  ggsave(pdf_path, plot, width = width, height = height, units = "in", device = cairo_pdf)
  ggsave(png_path, plot, width = width, height = height, units = "in", dpi = png_dpi)
  invisible(data.frame(file = stem, pdf = pdf_path, png = png_path))
}

add_labels <- function(p, label_df, x_col = "UMAP_1", y_col = "UMAP_2", label_col = "label") {
  if (nrow(label_df) == 0) return(p)

  # Publication-style labels: no leader lines. Draw a subtle white halo by
  # plotting the same label twice, first in white and slightly larger, then in black.
  p +
    geom_text(
      data = label_df,
      aes(x = .data[[x_col]], y = .data[[y_col]], label = .data[[label_col]]),
      inherit.aes = FALSE,
      size = label_size + 0.45,
      fontface = "bold",
      color = "white",
      check_overlap = FALSE
    ) +
    geom_text(
      data = label_df,
      aes(x = .data[[x_col]], y = .data[[y_col]], label = .data[[label_col]]),
      inherit.aes = FALSE,
      size = label_size,
      fontface = "bold",
      color = "black",
      check_overlap = FALSE
    )
}

make_time_palette <- function() {
  # Sequential, intuitive palette from early to late after SIM transfer.
  cols <- c(
    "D4-root"  = "#253494",
    "D6-root"  = "#2C7FB8",
    "D8-root"  = "#41B6C4",
    "D10-root" = "#7FCDBB",
    "D14-root" = "#FDBB84",
    "D16-root" = "#D7301F"
  )
  cols[timepoint_order]
}

make_key_cluster_palette <- function() {
  c(
    "cl4"  = "#6A3D9A",
    "cl0"  = "#E76F51",
    "cl3"  = "#4F86F7",
    "cl2"  = "#39B600",
    "cl1"  = "#B79F00",
    "cl5"  = "#CC79A7",
    "cl10" = "#009E73",
    "Other" = "grey82"
  )
}

message2 <- function(...) message(paste0(...))

# -------------------------------------------------------------------------
# Load Seurat object and metadata
# -------------------------------------------------------------------------

rds_path <- find_first_existing(rds_candidates, label = "processed Seurat RDS")
message2("Reading Seurat object: ", rds_path)
obj <- readRDS(rds_path)

reduction_names <- names(obj@reductions)
umap_reduction <- if ("umap" %in% reduction_names) {
  "umap"
} else {
  reduction_names[grep("umap", reduction_names, ignore.case = TRUE)][1]
}
if (is.na(umap_reduction) || length(umap_reduction) == 0) {
  stop("No UMAP-like reduction found in object.", call. = FALSE)
}

meta <- obj@meta.data
meta$cell <- rownames(meta)

cluster_col <- dplyr::case_when(
  "seurat_clusters" %in% colnames(meta) ~ "seurat_clusters",
  "SCT_snn_res.1.2" %in% colnames(meta) ~ "SCT_snn_res.1.2",
  "SCT_snn_res.0.8" %in% colnames(meta) ~ "SCT_snn_res.0.8",
  TRUE ~ NA_character_
)
if (is.na(cluster_col)) {
  stop("Could not find cluster column. Expected seurat_clusters or SCT_snn_res.*", call. = FALSE)
}

time_col <- dplyr::case_when(
  "timepoint" %in% colnames(meta) ~ "timepoint",
  "origin" %in% colnames(meta) ~ "origin",
  "date" %in% colnames(meta) ~ "date",
  TRUE ~ NA_character_
)
if (is.na(time_col)) {
  stop("Could not find timepoint column. Expected timepoint, origin or date.", call. = FALSE)
}

emb <- as.data.frame(Embeddings(obj, reduction = umap_reduction)[, 1:2, drop = FALSE])
colnames(emb) <- c("UMAP_1", "UMAP_2")
emb$cell <- rownames(emb)

plot_df <- emb |>
  left_join(meta[, c("cell", cluster_col, time_col), drop = FALSE], by = "cell") |>
  mutate(
    cluster_raw = as.character(.data[[cluster_col]]),
    cluster = ifelse(grepl("^cl", cluster_raw), cluster_raw, paste0("cl", cluster_raw)),
    cluster = factor(cluster, levels = natural_cluster_order(cluster)),
    cluster_display = display_cluster(cluster),
    timepoint_raw = as.character(.data[[time_col]]),
    timepoint = dplyr::case_when(
      timepoint_raw %in% timepoint_order ~ timepoint_raw,
      grepl("^D[0-9]+", timepoint_raw) ~ paste0(sub("^(D[0-9]+).*", "\\1", timepoint_raw), "-root"),
      TRUE ~ timepoint_raw
    ),
    timepoint = factor(timepoint, levels = timepoint_order),
    timepoint_display = dplyr::recode(as.character(timepoint), !!!as.list(timepoint_labels))
  ) |>
  filter(!is.na(cluster), !is.na(timepoint))

cluster_levels <- levels(plot_df$cluster)

# Store provenance.
write.csv(
  data.frame(
    item = c("rds_path", "umap_reduction", "cluster_col", "time_col", "n_cells_plotted"),
    value = c(rds_path, umap_reduction, cluster_col, time_col, as.character(nrow(plot_df)))
  ),
  file.path(out_table_dir, "fig1_redesigned_v3_plotting_provenance.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    group = c("dominant population-level clusters", "off-axis candidate population", "other clusters"),
    clusters = c(
      paste(display_cluster(dominant_backbone_clusters), collapse = ", "),
      "C10",
      "All remaining clusters"
    ),
    rationale = c(
      "These are the most abundant clusters at individual sampling days and summarize the dominant population-level time-course structure. They are not interpreted as a shoot-progenitor trajectory.",
      "C10 is highlighted because previous post-hoc founder/root scoring identified it as the strongest candidate founder-like cluster outside the dominant population-level backbone. Detailed subcluster-level molecular evidence is intentionally deferred to Figure 2.",
      "Other clusters are retained in the analysis and plotted in grey/background or as unlabeled points. They are not removed; they are de-emphasized in Figure 1 to keep the main message focused."
    ),
    stringsAsFactors = FALSE
  ),
  file.path(out_table_dir, "fig1_key_cluster_selection_rationale.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "Figure 1 v3 note",
    "C10 is presented only as an off-axis candidate founder-like population.",
    "The evidence used in this figure is cluster-level founder-like scoring and population abundance.",
    "Subcluster-level marker evidence, including genes beyond WUS, should be introduced in Figure 2 rather than Figure 1.",
    "Dominant population-level clusters are shown to summarize the global time-course structure but are not interpreted as the shoot-progenitor trajectory."
  ),
  file.path(out_table_dir, "fig1_v3_interpretation_note.txt")
)

# -------------------------------------------------------------------------
# Panel A. Experimental design
# -------------------------------------------------------------------------

# D4 means 4 days after transfer from CIM to SIM.
panelA_days <- data.frame(
  day = c(4, 6, 8, 10, 14, 16),
  label = c("D4", "D6", "D8", "D10", "D14", "D16"),
  x = c(4, 6, 8, 10, 14, 16),
  y = 0
)

pA <- ggplot() +
  # Main process arrows
  annotate("segment", x = -7.5, xend = -3.2, y = 0, yend = 0,
           arrow = arrow(length = unit(0.18, "cm")), linewidth = 0.45) +
  annotate("segment", x = -2.8, xend = 0, y = 0, yend = 0,
           arrow = arrow(length = unit(0.18, "cm")), linewidth = 0.45) +
  annotate("segment", x = 0, xend = 16.8, y = 0, yend = 0,
           arrow = arrow(length = unit(0.18, "cm")), linewidth = 0.45) +
  # Process nodes
  annotate("point", x = -8, y = 0, size = 3.0, shape = 21, fill = "#7FBF7B", color = "black", stroke = 0.45) +
  annotate("point", x = -3, y = 0, size = 3.0, shape = 21, fill = "#FDB863", color = "black", stroke = 0.45) +
  annotate("point", x = 0, y = 0, size = 3.2, shape = 21, fill = "#80CDC1", color = "black", stroke = 0.45) +
  annotate("text", x = -8, y = 0.55, label = "root explants", size = 3.0) +
  annotate("text", x = -3, y = 0.55, label = "CIM", size = 3.0, fontface = "bold") +
  annotate("text", x = -3, y = -0.45, label = "callus induction", size = 2.5, color = "grey35") +
  annotate("text", x = 0, y = 0.55, label = "transfer to SIM", size = 3.0, fontface = "bold") +
  annotate("text", x = 0, y = -0.45, label = "day 0 on SIM", size = 2.5, color = "grey35") +
  # Harvest days after SIM transfer
  geom_point(data = panelA_days, aes(x = x, y = y), size = 2.7, shape = 21,
             fill = "white", color = "black", stroke = 0.45) +
  geom_text(data = panelA_days, aes(x = x, y = 0.52, label = label),
            size = 2.8, fontface = "bold") +
  geom_text(data = panelA_days, aes(x = x, y = -0.45, label = paste0(day, " d")),
            size = 2.3, color = "grey35") +
  annotate("text", x = 8.5, y = -0.9,
           label = "days after transfer from callus induction medium (CIM)\nto shoot induction medium (SIM)",
           size = 2.6, color = "grey25") +
  annotate("segment", x = 17.0, xend = 19.0, y = 0, yend = 0,
           arrow = arrow(length = unit(0.18, "cm")), linewidth = 0.45) +
  annotate("text", x = 19.7, y = 0.18, label = "snRNA-seq", size = 3.0, fontface = "bold", hjust = 0) +
  coord_cartesian(xlim = c(-8.8, 23), ylim = c(-1.2, 1.1), clip = "off") +
  labs(title = "A  Experimental design", x = NULL, y = NULL) +
  base_theme() +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    plot.margin = margin(4, 16, 4, 4)
  )

# -------------------------------------------------------------------------
# Panel B. Global UMAP by time after SIM transfer
# -------------------------------------------------------------------------

time_palette <- make_time_palette()

pB <- ggplot(plot_df, aes(UMAP_1, UMAP_2, color = timepoint)) +
  geom_point(size = point_size_umap, alpha = point_alpha_umap) +
  scale_color_manual(
    values = time_palette,
    labels = timepoint_labels,
    guide = guide_legend(override.aes = list(size = 2.3, alpha = 1))
  ) +
  labs(
    title = "B  Global atlas by time after SIM transfer",
    subtitle = "The atlas shows strong population-level temporal structure",
    x = "UMAP_1",
    y = "UMAP_2",
    color = "time"
  ) +
  base_theme()

# -------------------------------------------------------------------------
# Panel C. Global UMAP by selected clusters
# -------------------------------------------------------------------------

key_palette <- make_key_cluster_palette()

plot_df_C <- plot_df |>
  mutate(
    cluster_key = ifelse(as.character(cluster) %in% key_clusters,
                         as.character(cluster), "Other"),
    cluster_key = factor(cluster_key, levels = c(key_clusters, "Other"))
  )

label_df_C <- plot_df_C |>
  filter(as.character(cluster) %in% key_clusters) |>
  group_by(cluster) |>
  summarise(
    UMAP_1 = median(UMAP_1, na.rm = TRUE),
    UMAP_2 = median(UMAP_2, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(label = display_cluster(cluster))

pC <- ggplot() +
  geom_point(
    data = filter(plot_df_C, cluster_key == "Other"),
    aes(UMAP_1, UMAP_2),
    color = "grey86",
    size = point_size_umap,
    alpha = 0.55
  ) +
  geom_point(
    data = filter(plot_df_C, cluster_key != "Other"),
    aes(UMAP_1, UMAP_2, color = cluster_key),
    size = point_size_highlight,
    alpha = 0.82
  ) +
  scale_color_manual(
    values = key_palette,
    labels = function(x) display_cluster(x),
    guide = guide_legend(override.aes = list(size = 2.4, alpha = 1))
  ) +
  labs(
    title = "C  Key clusters in the global atlas",
    subtitle = "Six dominant population clusters and candidate C10 are highlighted; other clusters are grey",
    x = "UMAP_1",
    y = "UMAP_2",
    color = "cluster"
  ) +
  base_theme()

pC <- add_labels(pC, label_df_C)

# -------------------------------------------------------------------------
# Panel D. Cluster abundance versus founder-like enrichment
# -------------------------------------------------------------------------

score_path <- find_first_existing(table_candidates$v3_score_by_cluster,
                                  label = "v3_0_score_summary_by_cluster.csv")
score_df <- read.csv(score_path, stringsAsFactors = FALSE)

dynamic_path <- find_optional(table_candidates$dynamic_cluster)
if (!is.na(dynamic_path)) {
  dynamic_df <- read.csv(dynamic_path, stringsAsFactors = FALSE) |>
    mutate(cluster = ifelse(grepl("^cl", cluster), cluster, paste0("cl", cluster)))
} else {
  dynamic_df <- data.frame(cluster = character(), peak_timepoint = character(), pattern = character())
}

# Compute abundance directly from metadata to avoid relying on table n_cells.
cluster_abundance <- plot_df |>
  count(cluster, name = "n_cells_from_metadata") |>
  mutate(
    pct_all_cells = n_cells_from_metadata / sum(n_cells_from_metadata) * 100,
    cluster = as.character(cluster)
  )

score_plot_df <- score_df |>
  mutate(cluster = ifelse(grepl("^cl", cluster), cluster, paste0("cl", cluster))) |>
  left_join(cluster_abundance, by = "cluster") |>
  left_join(dynamic_df[, intersect(c("cluster", "peak_timepoint", "pattern"), colnames(dynamic_df)), drop = FALSE],
            by = "cluster") |>
  mutate(
    cluster_display = display_cluster(cluster),
    class = dplyr::case_when(
      cluster == "cl10" ~ "C10 founder-like candidate",
      cluster %in% dominant_backbone_clusters ~ "dominant population backbone",
      TRUE ~ "other clusters"
    ),
    peak_timepoint = factor(peak_timepoint, levels = timepoint_order),
    founder_enrichment = pct_founder_high_switch_positive
  )

write.csv(score_plot_df,
          file.path(out_table_dir, "fig1D_v3_cluster_abundance_founder_score.csv"),
          row.names = FALSE)

label_D_clusters <- intersect(c(dominant_backbone_clusters, "cl10"),
                              score_plot_df$cluster)

label_df_D <- score_plot_df |>
  filter(cluster %in% label_D_clusters) |>
  transmute(
    x = pct_all_cells,
    y = founder_enrichment,
    label = cluster_display
  )

pD <- ggplot(score_plot_df,
             aes(x = pct_all_cells,
                 y = founder_enrichment,
                 color = peak_timepoint)) +
  geom_point(aes(size = n_cells_from_metadata), alpha = 0.78) +
  geom_point(data = filter(score_plot_df, cluster == "cl10"),
             aes(x = pct_all_cells, y = founder_enrichment),
             inherit.aes = FALSE,
             shape = 21, size = 5.2, stroke = 1.2,
             fill = "#009E73", color = "black") +
  scale_color_manual(
    values = time_palette,
    labels = timepoint_labels,
    na.value = "grey65",
    guide = guide_legend(override.aes = list(size = 2.5, alpha = 1))
  ) +
  scale_size_continuous(range = c(1.0, 4.2), guide = "none") +
  labs(
    title = "D  Abundance versus candidate founder-like enrichment",
    subtitle = "Only six dominant population clusters and candidate C10 are labeled; all clusters are quantified",
    x = "cluster abundance (% of all nuclei)",
    y = "% founder-high / switch-positive cells",
    color = "peak time"
  ) +
  base_theme() +
  theme(legend.position = "right")

pD <- add_labels(pD, label_df_D, x_col = "x", y_col = "y", label_col = "label")

# Add a short annotation pointing to C10.
pD <- pD +
  annotate("text",
           x = max(score_plot_df$pct_all_cells, na.rm = TRUE) * 0.63,
           y = max(score_plot_df$founder_enrichment, na.rm = TRUE) * 0.96,
           label = "C10: off-axis\ncandidate founder-like",
           size = 2.7,
           hjust = 0,
           color = "#006D5B")

# -------------------------------------------------------------------------
# Panel E. C10 highlighted on global UMAP
# -------------------------------------------------------------------------

plot_df_E <- plot_df |>
  mutate(is_C10 = as.character(cluster) == "cl10")

pE <- ggplot() +
  geom_point(
    data = filter(plot_df_E, !is_C10),
    aes(UMAP_1, UMAP_2),
    color = "grey85",
    size = point_size_umap,
    alpha = 0.55
  ) +
  geom_point(
    data = filter(plot_df_E, is_C10),
    aes(UMAP_1, UMAP_2),
    color = "#009E73",
    size = 0.14,
    alpha = 0.9
  ) +
  labs(
    title = "E  C10 is an off-axis candidate population",
    subtitle = "C10 is highlighted on the global atlas; its substructure is examined in Figure 2",
    x = "UMAP_1",
    y = "UMAP_2"
  ) +
  base_theme()

label_E <- plot_df_E |>
  filter(is_C10) |>
  summarise(
    UMAP_1 = median(UMAP_1, na.rm = TRUE),
    UMAP_2 = median(UMAP_2, na.rm = TRUE),
    label = "C10"
  )

pE <- add_labels(pE, label_E)

# -------------------------------------------------------------------------
# Save main panels and composite
# -------------------------------------------------------------------------

manifest <- list()

manifest[[length(manifest) + 1]] <- save_plot(pA, "fig1A_experimental_design_CIM_SIM", 5.2, 2.2)
manifest[[length(manifest) + 1]] <- save_plot(pB, "fig1B_global_umap_by_time_after_SIM", 4.5, 4.0)
manifest[[length(manifest) + 1]] <- save_plot(pC, "fig1C_global_umap_key_clusters", 4.6, 4.0)
manifest[[length(manifest) + 1]] <- save_plot(pD, "fig1D_abundance_vs_founder_enrichment", 5.6, 4.1)
manifest[[length(manifest) + 1]] <- save_plot(pE, "fig1E_C10_highlight_global_umap", 4.6, 4.1)

# Layout: A spans top-left width; B and C occupy top row; D is wider on bottom row.
fig1_main <- (
  pA + pB + pC +
    plot_layout(widths = c(1.15, 1, 1))
) / (
  pD + pE +
    plot_layout(widths = c(1.35, 1))
) +
  plot_annotation(
    title = "Figure 1. A time-course atlas identifies a rare off-axis candidate founder-like population during shoot regeneration",
    subtitle = "D4–D16 denote days after transfer from callus induction medium (CIM) to shoot induction medium (SIM).",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 9.5, color = "grey30")
    )
  )

manifest[[length(manifest) + 1]] <- save_plot(fig1_main,
                                              "Figure1_redesigned_v3_timecourse_atlas_off_axis_candidate_founder",
                                              13.0, 8.2)

# -------------------------------------------------------------------------
# Optional extended panels: dominant population-level dynamics
# -------------------------------------------------------------------------

if (make_extended_population_dynamics) {

  # Extended panel: cluster-time heatmap
  cluster_time <- plot_df |>
    count(cluster, timepoint, name = "n") |>
    group_by(timepoint) |>
    mutate(prop_of_timepoint = n / sum(n)) |>
    ungroup()

  ext_clusters <- unique(c(dominant_backbone_clusters, "cl10", "cl17", "cl11", "cl21",
                           "cl19", "cl20", "cl23", "cl7"))
  ext_clusters <- intersect(ext_clusters, as.character(cluster_levels))

  cluster_time_ext <- cluster_time |>
    filter(as.character(cluster) %in% ext_clusters) |>
    mutate(
      cluster = factor(as.character(cluster), levels = rev(ext_clusters)),
      timepoint = factor(as.character(timepoint), levels = timepoint_order)
    )

  pExt1A <- ggplot(cluster_time_ext, aes(x = timepoint, y = cluster, fill = prop_of_timepoint)) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_x_discrete(labels = timepoint_labels) +
    scale_y_discrete(labels = function(x) display_cluster(x)) +
    scale_fill_gradient(low = "grey96", high = "#313695",
                        labels = function(x) paste0(round(x * 100), "%")) +
    labs(
      title = "Extended Fig. 1A  Dominant population-level dynamics",
      subtitle = "High-abundance clusters summarize population composition, not necessarily progenitor trajectory",
      x = "days after SIM transfer",
      y = "cluster",
      fill = "% cells\nper time"
    ) +
    base_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  manifest[[length(manifest) + 1]] <- save_plot(pExt1A,
                                                "ExtFig1A_cluster_time_composition_population_dynamics",
                                                5.2, 4.4)

  # Extended panel: dynamic module heatmap
  module_path <- find_optional(table_candidates$module_backbone)
  module_summary_path <- find_optional(table_candidates$module_summary)

  if (!is.na(module_path)) {
    module_df <- read.csv(module_path, stringsAsFactors = FALSE)

    state_order <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5")
    module_order <- c("M5", "M6", "M3", "M4", "M2", "M1")
    module_labels <- c(
      M5 = "M5\nCallus proliferation",
      M6 = "M6\nChromatin reprogramming",
      M3 = "M3\nRedox/metabolic transition",
      M4 = "M4\nPhotosynthetic priming",
      M2 = "M2\nCommitment/hypoxia",
      M1 = "M1\nLate regeneration-associated"
    )

    module_plot_df <- module_df |>
      filter(module %in% module_order, backbone_state %in% state_order) |>
      mutate(
        module = factor(module, levels = rev(module_order)),
        module_label = factor(module_labels[as.character(module)], levels = rev(module_labels[module_order])),
        backbone_state = factor(backbone_state, levels = state_order)
      )

    pExt1B <- ggplot(module_plot_df, aes(x = backbone_state, y = module_label, fill = mean_zscore)) +
      geom_tile(color = "white", linewidth = 0.25) +
      scale_x_discrete(labels = function(x) display_cluster(x)) +
      scale_fill_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
      labs(
        title = "Extended Fig. 1B  Dynamic gene programs",
        subtitle = "Unbiased modules along the dominant population-level backbone",
        x = "dominant population-level state",
        y = NULL,
        fill = "mean\nz-score"
      ) +
      base_theme() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))

    manifest[[length(manifest) + 1]] <- save_plot(pExt1B,
                                                  "ExtFig1B_dynamic_module_heatmap_population_backbone",
                                                  5.3, 4.4)

    ext_combined <- pExt1A + pExt1B +
      plot_annotation(
        title = "Extended Figure 1. Dominant population-level temporal dynamics and unbiased gene programs",
        subtitle = "These panels support Figure 1 but are not interpreted as the shoot-progenitor trajectory.",
        theme = theme(
          plot.title = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(size = 9, color = "grey30")
        )
      )

    manifest[[length(manifest) + 1]] <- save_plot(ext_combined,
                                                  "ExtendedFigure1_population_backbone_and_modules",
                                                  10.5, 4.8)
  }
}

manifest_df <- bind_rows(manifest)
write.csv(manifest_df,
          file.path(out_table_dir, "fig1_redesigned_v3_figure_manifest.csv"),
          row.names = FALSE)

message("Done.")
message("Main Figure 1 output:")
message("  ", file.path(out_dir, "Figure1_redesigned_v3_timecourse_atlas_off_axis_candidate_founder.pdf"))
message("  ", file.path(out_dir, "Figure1_redesigned_v3_timecourse_atlas_off_axis_candidate_founder.png"))
message("Individual panels and optional extended panels are in:")
message("  ", out_dir)
