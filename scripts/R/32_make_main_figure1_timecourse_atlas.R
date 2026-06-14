#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 32_make_main_figure1_timecourse_atlas.R
#
# Manuscript Figure 1:
# Time-course atlas reveals competence dynamics and an off-axis founder-like signal
#
# Panels:
#   A. Experimental design and time points
#   B. Global UMAP by original clusters
#   C. Global UMAP by time point
#   D. Cluster-time composition heatmap / dominant temporal backbone
#   E. Dynamic module heatmap along the unbiased temporal backbone
#   F. Root-competence versus shoot-founder score summary
#
# Design principle:
#   This script is a visualization layer. It reuses processed objects and
#   output tables from V1-V3 analyses. It does not perform new clustering,
#   trajectory inference, marker discovery, or GO analysis.
# -------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

# ----------------------------- configuration -----------------------------

project_root <- getwd()

out_dir <- file.path("outputs", "figures", "manuscript_figures", "fig1_timecourse_atlas")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_table_dir <- file.path("outputs", "tables")
if (!dir.exists(out_table_dir)) {
  dir.create(out_table_dir, recursive = TRUE, showWarnings = FALSE)
}

# Main processed RDS. The script tries these paths in order.
rds_candidates <- c(
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"),
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed.rds"),
  file.path("data", "raw", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014.rds")
)

timepoint_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
timepoint_display <- c("D4", "D6", "D8", "D10", "D14", "D16")
names(timepoint_display) <- timepoint_order

backbone_clusters <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5")
key_clusters <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5", "cl10", "cl17", "cl11", "cl21")
selected_heatmap_clusters <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5",
                               "cl10", "cl17", "cl11", "cl21",
                               "cl19", "cl20", "cl23", "cl7")

fig_width <- 14
fig_height <- 9.5
png_dpi <- 300

point_size_global <- 0.07
point_alpha_global <- 0.75
label_size <- 3.2

# ----------------------------- helper functions --------------------------

message2 <- function(...) message(paste0(...))

find_first_existing <- function(paths, label = "file") {
  paths <- unique(paths)
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0) {
    stop("Could not find ", label, ". Tried:\n  ", paste(paths, collapse = "\n  "), call. = FALSE)
  }
  hit[[1]]
}

find_table <- function(filename) {
  find_first_existing(
    c(
      file.path("outputs", "tables", filename),
      file.path("data", "processed", filename),
      filename
    ),
    label = filename
  )
}

natural_cluster_order <- function(x) {
  x <- unique(as.character(x))
  x[order(as.integer(gsub("^cl", "", x)))]
}

display_cluster <- function(x) {
  gsub("^cl", "C", as.character(x))
}

save_panel <- function(plot, name, width = 5, height = 4) {
  pdf_path <- file.path(out_dir, paste0(name, ".pdf"))
  png_path <- file.path(out_dir, paste0(name, ".png"))
  ggsave(pdf_path, plot, width = width, height = height, device = cairo_pdf)
  ggsave(png_path, plot, width = width, height = height, dpi = png_dpi)
  invisible(list(pdf = pdf_path, png = png_path))
}

make_cluster_palette <- function(levels) {
  cols <- grDevices::hcl.colors(length(levels), palette = "Dark 3")
  names(cols) <- levels
  cols
}

make_timepoint_palette <- function(levels) {
  cols <- grDevices::hcl.colors(length(levels), palette = "Viridis")
  names(cols) <- levels
  cols
}

base_theme <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1),
      plot.subtitle = element_text(size = base_size - 1, color = "grey30"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 2),
      strip.background = element_rect(fill = "grey95", color = NA),
      strip.text = element_text(face = "bold", size = base_size - 1)
    )
}

add_text_labels <- function(p, data, x = "UMAP_1", y = "UMAP_2", label = "label") {
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p + ggrepel::geom_text_repel(
      data = data,
      aes(x = .data[[x]], y = .data[[y]], label = .data[[label]]),
      inherit.aes = FALSE,
      size = label_size,
      fontface = "bold",
      color = "black",
      min.segment.length = 0,
      box.padding = 0.2,
      max.overlaps = Inf
    )
  } else {
    p + geom_text(
      data = data,
      aes(x = .data[[x]], y = .data[[y]], label = .data[[label]]),
      inherit.aes = FALSE,
      size = label_size,
      fontface = "bold",
      color = "black",
      check_overlap = TRUE
    )
  }
}

# ----------------------------- data loading ------------------------------

rds_path <- find_first_existing(rds_candidates, label = "processed Seurat RDS")
message2("Reading Seurat object: ", rds_path)
obj <- readRDS(rds_path)

# Find UMAP reduction.
reduction_names <- names(obj@reductions)
umap_reduction <- if ("umap" %in% reduction_names) {
  "umap"
} else {
  reduction_names[grep("umap", reduction_names, ignore.case = TRUE)][1]
}
if (is.na(umap_reduction) || length(umap_reduction) == 0) {
  stop("No UMAP-like reduction found in the object.", call. = FALSE)
}

emb <- Embeddings(obj, reduction = umap_reduction)
umap_df <- as.data.frame(emb[, 1:2, drop = FALSE])
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
umap_df$cell <- rownames(umap_df)

meta <- obj@meta.data
meta$cell <- rownames(meta)

# Cluster column.
cluster_col <- dplyr::case_when(
  "seurat_clusters" %in% colnames(meta) ~ "seurat_clusters",
  "SCT_snn_res.1.2" %in% colnames(meta) ~ "SCT_snn_res.1.2",
  "SCT_snn_res.0.8" %in% colnames(meta) ~ "SCT_snn_res.0.8",
  TRUE ~ NA_character_
)
if (is.na(cluster_col)) {
  stop("Could not find a cluster metadata column. Expected seurat_clusters or SCT_snn_res.*", call. = FALSE)
}

# Timepoint column.
time_col <- dplyr::case_when(
  "timepoint" %in% colnames(meta) ~ "timepoint",
  "origin" %in% colnames(meta) ~ "origin",
  "date" %in% colnames(meta) ~ "date",
  TRUE ~ NA_character_
)
if (is.na(time_col)) {
  stop("Could not find a timepoint column. Expected timepoint, origin, or date.", call. = FALSE)
}

plot_df <- umap_df |>
  left_join(meta[, c("cell", cluster_col, time_col), drop = FALSE], by = "cell") |>
  mutate(
    cluster_raw = as.character(.data[[cluster_col]]),
    cluster = ifelse(grepl("^cl", cluster_raw), cluster_raw, paste0("cl", cluster_raw)),
    cluster = factor(cluster, levels = natural_cluster_order(cluster)),
    cluster_display = display_cluster(cluster),
    timepoint_raw = as.character(.data[[time_col]]),
    timepoint = dplyr::case_when(
      timepoint_raw %in% timepoint_order ~ timepoint_raw,
      grepl("^D[0-9]+", timepoint_raw) ~ sub("^(D[0-9]+).*", "\\1-root", timepoint_raw),
      TRUE ~ timepoint_raw
    ),
    timepoint = factor(timepoint, levels = timepoint_order),
    timepoint_display = dplyr::recode(as.character(timepoint), !!!as.list(timepoint_display))
  ) |>
  filter(!is.na(cluster), !is.na(timepoint))

cluster_levels <- levels(plot_df$cluster)
cluster_palette <- make_cluster_palette(cluster_levels)
time_palette <- make_timepoint_palette(timepoint_order)

# Save a small plotting provenance table.
plotting_provenance <- data.frame(
  item = c("rds_path", "umap_reduction", "cluster_column", "timepoint_column", "n_cells_plotted"),
  value = c(rds_path, umap_reduction, cluster_col, time_col, as.character(nrow(plot_df)))
)
write.csv(plotting_provenance,
          file.path(out_table_dir, "fig1_plotting_provenance.csv"),
          row.names = FALSE)

# ----------------------------- Panel A -----------------------------------

panelA_df <- data.frame(
  timepoint = factor(timepoint_order, levels = timepoint_order),
  time_label = timepoint_display[timepoint_order],
  x = seq_along(timepoint_order),
  y = 1,
  stage = c(
    "Callus/\nproliferative",
    "Competence",
    "Redox/\nmetabolic",
    "Transition",
    "Late\ntransition",
    "Shoot-\nassociated"
  )
)

pA <- ggplot(panelA_df, aes(x = x, y = y)) +
  geom_line(linewidth = 0.6, color = "grey40") +
  geom_point(size = 3.3, color = "black", fill = "white", shape = 21, stroke = 0.8) +
  geom_text(aes(label = time_label), vjust = -1.1, fontface = "bold", size = 3.2) +
  geom_text(aes(label = stage), vjust = 1.6, size = 2.8, lineheight = 0.9) +
  annotate("segment", x = 1.2, xend = 5.8, y = 0.55, yend = 0.55,
           arrow = arrow(length = unit(0.18, "cm")), color = "grey35") +
  annotate("text", x = 3.5, y = 0.35, label = "time-course regeneration", size = 3, color = "grey25") +
  coord_cartesian(xlim = c(0.7, 6.3), ylim = c(0.1, 1.45), clip = "off") +
  labs(
    title = "A  Experimental design",
    subtitle = "Arabidopsis callus-to-shoot regeneration time course",
    x = NULL,
    y = NULL
  ) +
  base_theme(base_size = 9) +
  theme(
    axis.line = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.margin = margin(5.5, 12, 5.5, 12)
  )

# ----------------------------- Panel B -----------------------------------

label_clusters <- intersect(c(backbone_clusters, "cl10", "cl17", "cl11", "cl21"), as.character(cluster_levels))

centroids_B <- plot_df |>
  filter(as.character(cluster) %in% label_clusters) |>
  group_by(cluster) |>
  summarise(
    UMAP_1 = median(UMAP_1, na.rm = TRUE),
    UMAP_2 = median(UMAP_2, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(label = display_cluster(cluster))

pB <- ggplot(plot_df, aes(UMAP_1, UMAP_2, color = cluster)) +
  geom_point(size = point_size_global, alpha = point_alpha_global) +
  scale_color_manual(
    values = cluster_palette,
    labels = function(x) display_cluster(x),
    guide = guide_legend(override.aes = list(size = 2.2, alpha = 1), ncol = 2)
  ) +
  labs(
    title = "B  Global UMAP by cluster",
    subtitle = "Unsupervised Seurat clusters",
    color = "cluster",
    x = "UMAP_1",
    y = "UMAP_2"
  ) +
  base_theme(base_size = 9) +
  theme(legend.position = "right")

pB <- add_text_labels(pB, centroids_B)

# ----------------------------- Panel C -----------------------------------

pC <- ggplot(plot_df, aes(UMAP_1, UMAP_2, color = timepoint)) +
  geom_point(size = point_size_global, alpha = point_alpha_global) +
  scale_color_manual(
    values = time_palette,
    labels = timepoint_display,
    guide = guide_legend(override.aes = list(size = 2.4, alpha = 1))
  ) +
  labs(
    title = "C  Global UMAP by time point",
    subtitle = "Strong temporal segregation across the atlas",
    color = "time",
    x = "UMAP_1",
    y = "UMAP_2"
  ) +
  base_theme(base_size = 9) +
  theme(legend.position = "right")

# ----------------------------- Panel D -----------------------------------

cluster_time <- plot_df |>
  count(cluster, timepoint, name = "n") |>
  group_by(timepoint) |>
  mutate(prop_of_timepoint = n / sum(n)) |>
  ungroup()

# Use selected dynamic clusters for a compact main figure. Full heatmap can be
# generated by changing `clusters_for_D <- cluster_levels`.
clusters_for_D <- intersect(selected_heatmap_clusters, as.character(cluster_levels))
clusters_for_D <- unique(c(backbone_clusters, "cl10", "cl17", "cl11", "cl21", "cl19", "cl20", "cl23", "cl7"))
clusters_for_D <- intersect(clusters_for_D, as.character(cluster_levels))

cluster_time_D <- cluster_time |>
  filter(as.character(cluster) %in% clusters_for_D) |>
  mutate(
    cluster = factor(as.character(cluster), levels = rev(clusters_for_D)),
    timepoint = factor(as.character(timepoint), levels = timepoint_order)
  )

pD <- ggplot(cluster_time_D, aes(x = timepoint, y = cluster, fill = prop_of_timepoint)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_x_discrete(labels = timepoint_display) +
  scale_y_discrete(labels = function(x) display_cluster(x)) +
  scale_fill_gradient(low = "grey96", high = "#313695", labels = function(x) paste0(round(x * 100), "%")) +
  labs(
    title = "D  Cluster-time composition",
    subtitle = "Dominant backbone: C4 → C0 → C3 → C2 → C1 → C5",
    x = "time point",
    y = "cluster",
    fill = "% cells\nper time"
  ) +
  base_theme(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

write.csv(cluster_time,
          file.path(out_table_dir, "fig1D_cluster_time_composition_from_metadata.csv"),
          row.names = FALSE)

# ----------------------------- Panel E -----------------------------------

module_path <- find_table("v1_4_backbone_module_summary.csv")
module_summary_path <- find_table("v1_5_module_summary.csv")

module_df <- read.csv(module_path, stringsAsFactors = FALSE)
module_info <- read.csv(module_summary_path, stringsAsFactors = FALSE)

state_order <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5")
module_order <- c("M5", "M6", "M3", "M4", "M2", "M1")
module_labels <- c(
  M5 = "M5\nCallus proliferation",
  M6 = "M6\nChromatin reprogramming",
  M3 = "M3\nRedox/metabolic transition",
  M4 = "M4\nPhotosynthetic priming",
  M2 = "M2\nCommitment/hypoxia",
  M1 = "M1\nShoot maturation"
)

module_plot_df <- module_df |>
  filter(module %in% module_order, backbone_state %in% state_order) |>
  mutate(
    module = factor(module, levels = rev(module_order)),
    module_label = factor(module_labels[as.character(module)], levels = rev(module_labels[module_order])),
    backbone_state = factor(backbone_state, levels = state_order),
    backbone_display = display_cluster(backbone_state)
  )

pE <- ggplot(module_plot_df, aes(x = backbone_state, y = module_label, fill = mean_zscore)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_x_discrete(labels = function(x) display_cluster(x)) +
  scale_fill_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(
    title = "E  Dynamic gene programs",
    subtitle = "Unbiased modules along the dominant temporal backbone",
    x = "dominant backbone state",
    y = NULL,
    fill = "mean\nz-score"
  ) +
  base_theme(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ----------------------------- Panel F -----------------------------------

score_path <- find_table("v3_0_score_summary_by_cluster.csv")
score_df <- read.csv(score_path, stringsAsFactors = FALSE)

score_plot_df <- score_df |>
  mutate(
    cluster = ifelse(grepl("^cl", cluster), cluster, paste0("cl", cluster)),
    cluster_display = display_cluster(cluster),
    class = dplyr::case_when(
      cluster == "cl10" ~ "C10 founder-like candidate",
      cluster %in% backbone_clusters ~ "dominant backbone",
      TRUE ~ "other clusters"
    )
  )

label_F <- unique(c(backbone_clusters, "cl10", "cl17", "cl11", "cl21"))
label_F <- intersect(label_F, score_plot_df$cluster)
labels_F_df <- score_plot_df |>
  filter(cluster %in% label_F)

pF <- ggplot(score_plot_df,
             aes(x = mean_root_competence,
                 y = mean_switch_score,
                 size = pct_founder_high_switch_positive,
                 color = class)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.35) +
  geom_point(alpha = 0.85) +
  scale_color_manual(values = c(
    "C10 founder-like candidate" = "#D7191C",
    "dominant backbone" = "#2C7BB6",
    "other clusters" = "grey60"
  )) +
  scale_size_continuous(range = c(1.2, 5.0)) +
  labs(
    title = "F  Competence versus founder-like scoring",
    subtitle = "C10 shows the strongest founder-high/switch-positive enrichment",
    x = "mean root-competence score",
    y = "mean root-to-shoot switch score",
    size = "% founder-high /\nswitch-positive",
    color = NULL
  ) +
  base_theme(base_size = 9) +
  theme(legend.position = "right")

pF <- add_text_labels(
  pF,
  labels_F_df |>
    transmute(
      UMAP_1 = mean_root_competence,
      UMAP_2 = mean_switch_score,
      label = cluster_display
    ),
  x = "UMAP_1",
  y = "UMAP_2",
  label = "label"
)

# ----------------------------- save panels --------------------------------

save_panel(pA, "fig1A_experimental_design", width = 4.5, height = 3.2)
save_panel(pB, "fig1B_global_umap_clusters", width = 5.2, height = 4.2)
save_panel(pC, "fig1C_global_umap_timepoints", width = 5.2, height = 4.2)
save_panel(pD, "fig1D_cluster_time_composition", width = 5.4, height = 4.4)
save_panel(pE, "fig1E_dynamic_module_heatmap", width = 5.4, height = 4.4)
save_panel(pF, "fig1F_competence_founder_score_summary", width = 5.2, height = 4.2)

# ----------------------------- composite figure ---------------------------

fig1 <- (pA | pB | pC) / (pD | pE | pF) +
  plot_annotation(
    title = "Figure 1. Time-course atlas reveals competence dynamics and an off-axis founder-like signal",
    subtitle = "Panels generated from finalized V1-V3 outputs; no new clustering or marker discovery is performed.",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, color = "grey30")
    )
  )

fig1_pdf <- file.path(out_dir, "Figure1_timecourse_atlas_competence_founder.pdf")
fig1_png <- file.path(out_dir, "Figure1_timecourse_atlas_competence_founder.png")

ggsave(fig1_pdf, fig1, width = fig_width, height = fig_height, device = cairo_pdf)
ggsave(fig1_png, fig1, width = fig_width, height = fig_height, dpi = png_dpi)

message2("Done.")
message2("Individual panels written to: ", out_dir)
message2("Composite PDF: ", fig1_pdf)
message2("Composite PNG: ", fig1_png)
