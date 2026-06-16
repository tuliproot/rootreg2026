#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 61_make_main_figure1_redesigned_v16_legend_spacing.R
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
  library(Matrix)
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

# -------------------------------------------------------------------------
# Unified manuscript plotting specification, shared with Figure 2.
# -------------------------------------------------------------------------
figure_font <- "Arial"

# Global UMAP panels should have identical physical dimensions and coordinate
# handling across Figure 1 and Figure 2.
global_umap_panel_width <- 4.25
global_umap_panel_height <- 4.25
global_umap_x_breaks <- c(-5, 0, 5)
global_umap_y_breaks <- c(-4, 0, 4, 8)

# Dotplot panels should use the same visual width as a global UMAP panel.
# D does not need to be as wide as B, but it should start from the same
# left boundary in the composite figure. Its apparent width is reduced by
# rotating stage strips and using a compact legend.
dotplot_panel_width <- 4.35
dotplot_panel_height <- global_umap_panel_height

point_size_umap <- 0.050
point_alpha_umap <- 0.62
point_size_highlight <- 0.135
global_legend_point_size <- 2.8
legend_key_size <- unit(3.8, "pt")
legend_spacing_y <- unit(1.1, "pt")
legend_box_spacing <- unit(1.5, "pt")

panel_base_size <- 7.6
panel_title_size <- 8.6
axis_title_size <- 7.2
axis_text_size <- 6.3
legend_title_size <- 6.6
legend_text_size <- 6.1
strip_text_size <- 6.4
stage_strip_text_size <- 5.4
label_size <- 3.0

# Panel E polish: keep all C10 cells, but downsample grey background for cleaner printing.
panelE_background_fraction <- 0.60
panelE_background_alpha <- 0.38
panelE_background_size <- 0.035
panelE_C10_size <- 0.145

# Panel D polish: C10 is a solid green point without black outline, and its label
# is manually offset so it does not sit on top of the dot.
panelD_C10_size <- 4.6
panelD_C10_label_nudge_x <- -0.55
panelD_C10_label_nudge_y <- -0.28

# The display label "C10" corresponds to internal "cl10".
dominant_backbone_clusters <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5")
candidate_cluster <- "cl10"
contrast_cluster <- "cl19"  # SCR-high root/regeneration-competence contrast cluster

panelC_clusters <- dominant_backbone_clusters
gene_panel_clusters <- c(dominant_backbone_clusters, contrast_cluster, candidate_cluster)

# v10 molecular grounding panel.
# RAP2.6L/AT5G13330 was tested in the diagnostic analysis but is not included
# in the main Figure 1 v13 panel because it did not help identify C10.
main_gene_panel <- tibble::tribble(
  ~stage_group, ~stage_order, ~gene_order, ~display_symbol, ~tair,       ~aliases,                                  ~interpretation,
  "Root/regeneration competence", 1, 1, "WOX5", "AT3G11260", "WOX5;AT3G11260",                            "root/regeneration competence context",
  "Root/regeneration competence", 1, 2, "PLT1", "AT3G20840", "PLT1;PLETHORA1;AIL3;AT3G20840",             "root/regeneration competence context",
  "Root/regeneration competence", 1, 3, "SCR",  "AT3G54220", "SCR;SCARECROW;AT3G54220",                   "SCR-high root-competence contrast marker",
  "Shoot-founder / acquisition",  2, 4, "CUC2", "AT5G53950", "CUC2;CUP-SHAPED COTYLEDON2;AT5G53950",     "shoot-boundary / acquisition marker",
  "Shoot-founder / acquisition",  2, 5, "ESR2", "AT1G24590", "ESR2;DRNL;DORNROSCHEN-LIKE;AT1G24590",      "shoot acquisition / regeneration marker",
  "SAM initiation",               3, 6, "WUS",  "AT2G17950", "WUS;WUSCHEL;AT2G17950",                     "conservative SAM-initiation clue",
  "SAM initiation",               3, 7, "STM",  "AT1G62360", "STM;SHOOTMERISTEMLESS;AT1G62360",           "SAM initiation / maintenance marker",
  "SAM initiation",               3, 8, "CLV3", "AT2G27250", "CLV3;CLAVATA3;AT2G27250",                   "nascent/established SAM central-zone marker"
)

gene_levels <- unique(as.character(main_gene_panel$display_symbol))
stage_levels <- unique(as.character(main_gene_panel$stage_group))

panelD2_WUS_point_size <- 2.8
panelE_gene_dot_min_size <- 0.25
panelE_gene_dot_max_size <- 4.6

timepoint_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
timepoint_labels <- c("D4", "D6", "D8", "D10", "D14", "D16")
names(timepoint_labels) <- timepoint_order

out_dir <- file.path("outputs", "figures", "manuscript_figures", "fig1_redesigned_v16")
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
  ),
  WUS_positive_by_cluster = c(
    file.path("outputs", "tables", "v2_9_WUS_positive_summary_by_cluster.csv"),
    "v2_9_WUS_positive_summary_by_cluster.csv"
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

normalize_feature <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.\\d+$", "", x)
  toupper(x)
}

get_data_matrix <- function(obj, assay = DefaultAssay(obj)) {
  tryCatch(
    GetAssayData(obj, assay = assay, layer = "data"),
    error = function(e) GetAssayData(obj, assay = assay, slot = "data")
  )
}

feature_meta_safe <- function(obj, assay = DefaultAssay(obj)) {
  out <- tryCatch(obj[[assay]]@meta.features, error = function(e) data.frame())
  if (nrow(out) > 0) out$feature_rowname <- rownames(out)
  out
}

find_feature_for_gene <- function(display_symbol, tair, aliases, features, feature_meta = data.frame()) {
  alias_vec <- unique(c(display_symbol, tair, unlist(strsplit(aliases, ";", fixed = TRUE))))
  alias_vec <- alias_vec[!is.na(alias_vec) & nzchar(alias_vec)]

  norm_features <- normalize_feature(features)
  norm_aliases <- normalize_feature(alias_vec)

  exact_idx <- which(norm_features %in% norm_aliases)
  if (length(exact_idx) > 0) {
    return(list(
      feature_used = features[exact_idx[1]],
      match_type = "feature_rowname_exact_or_suffix_normalized",
      matched_alias = alias_vec[match(norm_features[exact_idx[1]], norm_aliases)]
    ))
  }

  if (nrow(feature_meta) > 0) {
    candidate_cols <- intersect(
      c("gene", "gene_name", "symbol", "external_gene_name", "gene_symbol", "tair", "TAIR", "annotation"),
      colnames(feature_meta)
    )
    for (cc in candidate_cols) {
      vals <- feature_meta[[cc]]
      idx <- which(normalize_feature(vals) %in% norm_aliases)
      if (length(idx) > 0) {
        return(list(
          feature_used = feature_meta$feature_rowname[idx[1]],
          match_type = paste0("meta_feature_", cc),
          matched_alias = as.character(vals[idx[1]])
        ))
      }
    }
  }

  partial_idx <- which(vapply(norm_aliases, function(a) any(grepl(a, norm_features, fixed = TRUE)), logical(1)))
  if (length(partial_idx) > 0) {
    a <- norm_aliases[partial_idx[1]]
    idx <- which(grepl(a, norm_features, fixed = TRUE))[1]
    return(list(
      feature_used = features[idx],
      match_type = "feature_rowname_partial",
      matched_alias = alias_vec[partial_idx[1]]
    ))
  }

  list(feature_used = NA_character_, match_type = "not_found", matched_alias = NA_character_)
}

safe_mean <- function(x) {
  if (length(x) == 0) return(NA_real_)
  mean(x, na.rm = TRUE)
}

safe_pct <- function(x) {
  if (length(x) == 0) return(NA_real_)
  mean(x > 0, na.rm = TRUE) * 100
}

write_source_workbook <- function(sheets, xlsx_path, csv_dir) {
  dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)

  # Always write CSV fallback sheets so the source data remain available even
  # if openxlsx is not installed in the R environment.
  for (nm in names(sheets)) {
    write.csv(sheets[[nm]], file.path(csv_dir, paste0(nm, ".csv")), row.names = FALSE)
  }

  if (requireNamespace("openxlsx", quietly = TRUE)) {
    wb <- openxlsx::createWorkbook()
    header_style <- openxlsx::createStyle(
      fontColour = "#FFFFFF",
      fgFill = "#0F766E",
      textDecoration = "bold",
      halign = "center"
    )
    for (nm in names(sheets)) {
      openxlsx::addWorksheet(wb, nm)
      openxlsx::writeData(wb, nm, sheets[[nm]])
      openxlsx::freezePane(wb, nm, firstRow = TRUE)
      if (ncol(sheets[[nm]]) > 0) {
        openxlsx::addStyle(wb, nm, header_style, rows = 1,
                           cols = seq_len(ncol(sheets[[nm]])), gridExpand = TRUE)
        openxlsx::setColWidths(wb, nm, cols = seq_len(ncol(sheets[[nm]])), widths = "auto")
      }
    }
    openxlsx::saveWorkbook(wb, xlsx_path, overwrite = TRUE)
    message2("Wrote source-data workbook: ", xlsx_path)
  } else {
    message2("Package openxlsx not available. Wrote CSV source sheets to: ", csv_dir)
  }
}

base_theme <- function(base_size = panel_base_size) {
  theme_classic(base_size = base_size, base_family = figure_font) +
    theme(
      plot.title = element_text(face = "bold", size = panel_title_size),
      plot.subtitle = element_text(size = axis_text_size, color = "grey30"),
      axis.title = element_text(size = axis_title_size),
      axis.text = element_text(size = axis_text_size),
      legend.title = element_text(size = legend_title_size),
      legend.text = element_text(size = legend_text_size),
      legend.key.size = legend_key_size,
      legend.spacing.y = legend_spacing_y,
      legend.box.spacing = legend_box_spacing,
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      strip.background = element_rect(fill = "grey95", color = NA),
      strip.text = element_text(face = "bold", size = strip_text_size),
      plot.margin = margin(4, 4, 4, 4)
    )
}

apply_global_umap_specs <- function(p) {
  p +
    scale_x_continuous(breaks = global_umap_x_breaks) +
    scale_y_continuous(breaks = global_umap_y_breaks) +
    coord_equal(xlim = global_umap_xlim, ylim = global_umap_ylim, expand = FALSE)
}

compact_umap_legend_theme <- function() {
  theme(
    legend.position = "right",
    legend.justification = c(0, 0.5),
    legend.box.just = "left",
    legend.box.spacing = unit(0.35, "mm"),
    legend.spacing.y = unit(0.55, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0),
    legend.key.height = unit(3.1, "mm"),
    legend.key.width = unit(3.1, "mm"),
    plot.margin = margin(4, 1, 4, 4)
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

  # Publication-style labels: no leader lines and no white halo.
  # Labels are placed directly inside or near the corresponding cloud.
  p +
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

add_scatter_labels <- function(p, label_df, x_col = "x", y_col = "y", label_col = "label") {
  if (nrow(label_df) == 0) return(p)

  # For scatter plots, place labels beside dots rather than centered on them.
  # If ggrepel is available, use it without visible leader lines.
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p + ggrepel::geom_text_repel(
      data = label_df,
      aes(x = .data[[x_col]], y = .data[[y_col]], label = .data[[label_col]]),
      inherit.aes = FALSE,
      size = label_size,
      fontface = "bold",
      color = "black",
      segment.color = NA,
      box.padding = 0.22,
      point.padding = 0.28,
      max.overlaps = Inf,
      min.segment.length = Inf
    )
  } else {
    p + geom_text(
      data = label_df,
      aes(x = .data[[x_col]], y = .data[[y_col]], label = .data[[label_col]]),
      inherit.aes = FALSE,
      size = label_size,
      fontface = "bold",
      color = "black",
      nudge_x = 0.28,
      nudge_y = 0.12,
      hjust = 0,
      check_overlap = FALSE
    )
  }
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

# Same global UMAP coordinate limits for all global atlas panels.
global_umap_xlim <- range(plot_df$UMAP_1, na.rm = TRUE)
global_umap_ylim <- range(plot_df$UMAP_2, na.rm = TRUE)

# Expression matrix and feature mapping for v10 molecular grounding panels.
assay <- DefaultAssay(obj)
expr <- get_data_matrix(obj, assay = assay)
features <- rownames(expr)
feat_meta <- feature_meta_safe(obj, assay = assay)

feature_mapping <- main_gene_panel |>
  rowwise() |>
  mutate(
    tmp = list(find_feature_for_gene(display_symbol, tair, aliases, features, feat_meta)),
    feature_used = tmp$feature_used,
    match_type = tmp$match_type,
    matched_alias = tmp$matched_alias,
    available = !is.na(feature_used)
  ) |>
  ungroup() |>
  select(-tmp)

if (any(!feature_mapping$available)) {
  warning("Some v10 panel genes were not found in the expression matrix: ",
          paste(feature_mapping$display_symbol[!feature_mapping$available], collapse = ", "))
}

# Metadata aligned to expression matrix columns for expression summaries.
cell_index <- setNames(seq_len(ncol(expr)), colnames(expr))
plot_meta_for_expr <- plot_df |>
  filter(cell %in% colnames(expr)) |>
  mutate(
    cell_index = cell_index[cell],
    cluster = as.character(cluster),
    cluster_display = display_cluster(cluster)
  )

gene_panel_clusters_present <- unique(intersect(gene_panel_clusters, as.character(cluster_levels)))

compute_gene_cluster_summary <- function(cluster_set) {
  rows <- list()
  k <- 1
  for (i in seq_len(nrow(feature_mapping))) {
    gene <- feature_mapping[i, ]

    if (!gene$available) {
      for (cl in cluster_set) {
        n_cl <- sum(plot_meta_for_expr$cluster == cl)
        rows[[k]] <- data.frame(
          stage_group = gene$stage_group,
          stage_order = gene$stage_order,
          gene_order = gene$gene_order,
          display_symbol = gene$display_symbol,
          tair = gene$tair,
          feature_used = NA_character_,
          cluster = cl,
          cluster_display = display_cluster(cl),
          n_cells = n_cl,
          mean_expression = NA_real_,
          pct_expressing = NA_real_,
          stringsAsFactors = FALSE
        )
        k <- k + 1
      }
      next
    }

    v_all <- as.numeric(expr[gene$feature_used, plot_meta_for_expr$cell_index, drop = TRUE])

    for (cl in cluster_set) {
      idx <- which(plot_meta_for_expr$cluster == cl)
      vals <- v_all[idx]
      rows[[k]] <- data.frame(
        stage_group = gene$stage_group,
        stage_order = gene$stage_order,
        gene_order = gene$gene_order,
        display_symbol = gene$display_symbol,
        tair = gene$tair,
        feature_used = gene$feature_used,
        cluster = cl,
        cluster_display = display_cluster(cl),
        n_cells = length(idx),
        mean_expression = safe_mean(vals),
        pct_expressing = safe_pct(vals),
        stringsAsFactors = FALSE
      )
      k <- k + 1
    }
  }
  bind_rows(rows)
}

panelE_gene_summary <- compute_gene_cluster_summary(gene_panel_clusters_present) |>
  mutate(
    cluster = factor(cluster, levels = gene_panel_clusters_present),
    cluster_display = factor(cluster_display, levels = display_cluster(gene_panel_clusters_present)),
    display_symbol = factor(display_symbol, levels = gene_levels),
    stage_group = factor(stage_group, levels = stage_levels)
  ) |>
  group_by(display_symbol) |>
  mutate(
    scaled_mean_expression = as.numeric(scale(mean_expression)),
    scaled_mean_expression = ifelse(is.nan(scaled_mean_expression), 0, scaled_mean_expression)
  ) |>
  ungroup()

all_cluster_gene_summary_v10 <- compute_gene_cluster_summary(natural_cluster_order(plot_meta_for_expr$cluster)) |>
  group_by(display_symbol) |>
  mutate(
    rank_pct_expressing = min_rank(desc(pct_expressing)),
    rank_mean_expression = min_rank(desc(mean_expression)),
    best_cluster_by_pct = cluster[which.max(pct_expressing)],
    best_cluster_by_mean = cluster[which.max(mean_expression)]
  ) |>
  ungroup()

# Store provenance.
write.csv(
  data.frame(
    item = c("rds_path", "assay", "umap_reduction", "cluster_col", "time_col", "n_cells_plotted"),
    value = c(rds_path, assay, umap_reduction, cluster_col, time_col, as.character(nrow(plot_df)))
  ),
  file.path(out_table_dir, "fig1_redesigned_v16_plotting_provenance.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    group = c("dominant population-level clusters", "candidate founder-like population", "other clusters"),
    clusters = c(
      paste(display_cluster(dominant_backbone_clusters), collapse = ", "),
      "C10",
      "All remaining clusters"
    ),
    rationale = c(
      "These are the most abundant clusters at individual sampling days and summarize the dominant population-level time-course structure. They are not interpreted as a shoot-progenitor trajectory.",
      "C10 is highlighted in Panels D-E because previous post-hoc founder/root scoring identified it as the strongest candidate founder-like cluster outside the dominant population-level backbone. It is intentionally not included in Panel C, which displays only the six dominant population-level clusters.",
      "Other clusters are retained in the analysis and plotted in grey/background or as unlabeled points. They are not removed; they are de-emphasized in Figure 1 to keep the main message focused."
    ),
    stringsAsFactors = FALSE
  ),
  file.path(out_table_dir, "fig1_key_cluster_selection_rationale.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "Figure 1 v13 note",
    "C10 is presented only as an off-axis candidate founder-like population.",
    "The evidence used in this figure is cluster-level founder-like scoring and population abundance.",
    "Subcluster-level marker evidence, including genes beyond WUS, should be introduced in Figure 2 rather than Figure 1.",
    "Dominant population-level clusters are shown to summarize the global time-course structure but are not interpreted as the shoot-progenitor trajectory.",
    "Cluster labels are drawn as plain bold text without leader lines or white halo to avoid visual noise.",
    "Panel C displays only the six dominant population-level clusters; C10 is introduced separately in Panels D-E.",
    "Detailed descriptions are kept for the figure legend rather than placed inside the panels.",
    "Panel A is drawn as a full-width design strip to avoid label overlap.",
    "Panel D labels are placed beside points rather than centered on dots.",
    "V8 polish: global UMAP points are slightly smaller and more transparent; Panel E downsamples the grey background while keeping all C10 cells.",
    "V9 polish: Panel D C10 is drawn as a solid green point without black outline, and the C10 label is manually offset from the dot.",
    "V16 legend spacing: B/C/E global UMAP legends use the same compact legend-spacing theme so the time legend in B sits closer to the UMAP, matching C and E.",
    "V15 strip fix: Panel D stage labels are wrapped into compact horizontal multi-line strips instead of 90-degree text, avoiding clipped letters while keeping the D panel compact.",
    "V14 layout polish: B/C/E UMAP legends use compact spacing; Panel D stage labels are compact and the standalone D panel is saved at a narrower width while keeping B/D and C/E left-aligned in the composite.",
    "V13 standardization: figure font is Arial; global UMAP panels share the same coordinate limits, physical dimensions and axis breaks; Panel D has the same physical width as Panel B.",
    "V12 polish: the figure title uses highlights rather than reveals to keep the claim conservative.",
    "V12 keeps the main figure focused on cell-state transition rather than a composite founder-high/switch-positive scoring panel.",
    "V12 uses an 8-gene dotplot to transparently ground off-dominant transition-relevant clusters: C19 as a root/regeneration-competence-like state and C10 as a shoot-founder/SAM-initiation-like state.",
    "V12 reduces the visual weight of C19 in Panel E while retaining it as a transition-relevant state; C10 remains the follow-up candidate for Figure 2.",
    "RAP2.6L was retained in the diagnostic source data but not used in the main figure panel because it did not help identify C10."
  ),
  file.path(out_table_dir, "fig1_v16_interpretation_note.txt")
)

# -------------------------------------------------------------------------
# Panel A. Experimental design
# -------------------------------------------------------------------------

# Wide-strip experimental design panel.
# D4-D16 are days after transfer from CIM to SIM.
panelA_days <- data.frame(
  day = c(4, 6, 8, 10, 14, 16),
  label = c("D4", "D6", "D8", "D10", "D14", "D16"),
  x = c(4, 6, 8, 10, 14, 16),
  y = 0
)

time_palette_A <- make_time_palette()

pA <- ggplot() +
  # continuous experimental timeline
  annotate("segment", x = -7.8, xend = -4.4, y = 0, yend = 0,
           arrow = arrow(length = unit(0.14, "cm")),
           linewidth = 0.40, color = "grey35") +
  annotate("segment", x = -3.6, xend = -0.45, y = 0, yend = 0,
           arrow = arrow(length = unit(0.14, "cm")),
           linewidth = 0.40, color = "grey35") +
  annotate("segment", x = 0.35, xend = 17.2, y = 0, yend = 0,
           arrow = arrow(length = unit(0.14, "cm")),
           linewidth = 0.40, color = "grey35") +
  annotate("segment", x = 17.7, xend = 20.0, y = 0, yend = 0,
           arrow = arrow(length = unit(0.14, "cm")),
           linewidth = 0.40, color = "grey35") +

  # nodes before SIM
  annotate("point", x = -8.2, y = 0, size = 2.8, shape = 21,
           fill = "#7FBF7B", color = "black", stroke = 0.45) +
  annotate("point", x = -4.0, y = 0, size = 2.8, shape = 21,
           fill = "#FDB863", color = "black", stroke = 0.45) +
  annotate("point", x = 0, y = 0, size = 3.0, shape = 21,
           fill = "#80CDC1", color = "black", stroke = 0.45) +

  # non-overlapping upper labels
  annotate("text", x = -8.2, y = 0.52, label = "root explants",
           size = 3.0, hjust = 0.5) +
  annotate("text", x = -4.0, y = 0.52, label = "CIM",
           size = 3.1, fontface = "bold", hjust = 0.5) +
  annotate("text", x = -4.0, y = -0.42, label = "callus induction",
           size = 2.35, color = "grey35", hjust = 0.5) +
  annotate("text", x = 0, y = 0.52, label = "transfer to SIM",
           size = 3.1, fontface = "bold", hjust = 0.5) +
  annotate("text", x = 0, y = -0.42, label = "D0 on SIM",
           size = 2.35, color = "grey35", hjust = 0.5) +

  # harvest timepoints
  geom_point(
    data = panelA_days,
    aes(x = x, y = y, fill = factor(paste0("D", day, "-root"), levels = timepoint_order)),
    size = 3.0, shape = 21, color = "black", stroke = 0.45
  ) +
  geom_text(data = panelA_days, aes(x = x, y = 0.52, label = label),
            size = 3.0, fontface = "bold") +
  geom_text(data = panelA_days, aes(x = x, y = -0.42, label = paste0(day, " d")),
            size = 2.35, color = "grey35") +
  scale_fill_manual(values = time_palette_A, guide = "none") +

  # endpoint
  annotate("text", x = 20.35, y = 0.16, label = "snRNA-seq",
           size = 3.1, fontface = "bold", hjust = 0) +

  # concise bottom definition line, safely below the design
  annotate("text", x = 8.0, y = -0.95,
           label = "D4-D16: days after transfer from callus induction medium (CIM) to shoot induction medium (SIM)",
           size = 2.55, color = "grey25", hjust = 0.5) +

  coord_cartesian(xlim = c(-9.2, 22.6), ylim = c(-1.18, 0.82), clip = "off") +
  labs(title = "A  Experimental design", x = NULL, y = NULL) +
  base_theme() +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    plot.margin = margin(2, 10, 2, 4)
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
    guide = guide_legend(override.aes = list(size = global_legend_point_size, alpha = 1))
  ) +
  labs(
    title = "B  Global atlas by time point",
    subtitle = NULL,
    x = "UMAP_1",
    y = "UMAP_2",
    color = "time"
  ) +
  base_theme()

pB <- apply_global_umap_specs(pB) + compact_umap_legend_theme()

# -------------------------------------------------------------------------
# Panel C. Global UMAP by selected clusters
# -------------------------------------------------------------------------

key_palette <- make_key_cluster_palette()

plot_df_C <- plot_df |>
  mutate(
    cluster_key = ifelse(as.character(cluster) %in% panelC_clusters,
                         as.character(cluster), "Other"),
    cluster_key = factor(cluster_key, levels = c(panelC_clusters, "Other"))
  )

label_df_C <- plot_df_C |>
  filter(as.character(cluster) %in% panelC_clusters) |>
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
    guide = guide_legend(override.aes = list(size = global_legend_point_size, alpha = 1))
  ) +
  labs(
    title = "C  Dominant clusters in the global atlas",
    subtitle = NULL,
    x = "UMAP_1",
    y = "UMAP_2",
    color = "cluster"
  ) +
  base_theme()

pC <- add_labels(pC, label_df_C)
pC <- apply_global_umap_specs(pC) + compact_umap_legend_theme()

# -------------------------------------------------------------------------
# Panel D. Molecular grounding of off-dominant transition states
# -------------------------------------------------------------------------

# In v11, the main figure avoids a composite post-hoc scoring panel.
# Instead, it uses a transparent 8-gene framework to show that C19 and C10
# represent distinct transition-relevant states outside the dominant backbone:
#   C19: SCR-high root/regeneration-competence-like state
#   C10: WUS/STM/CLV3-high shoot-founder/SAM-initiation-like state

plot_gene_dot <- panelE_gene_summary |>
  filter(!is.na(mean_expression)) |>
  mutate(
    display_symbol = factor(display_symbol, levels = rev(unique(.env$gene_levels))),
    stage_group = factor(stage_group, levels = unique(.env$stage_levels)),
    stage_group_display = dplyr::case_when(
      stage_group == "Root/regeneration competence" ~ "Root /\nregeneration\ncompetence",
      stage_group == "Shoot-founder / acquisition" ~ "Shoot-founder /\nacquisition",
      stage_group == "SAM initiation" ~ "SAM\ninitiation",
      TRUE ~ as.character(stage_group)
    ),
    stage_group_display = factor(
      stage_group_display,
      levels = c("Root /\nregeneration\ncompetence",
                 "Shoot-founder /\nacquisition",
                 "SAM\ninitiation")
    ),
    cluster_display = factor(as.character(cluster_display),
                             levels = display_cluster(.env$gene_panel_clusters_present)),
    transition_role = dplyr::case_when(
      as.character(cluster) == contrast_cluster ~ "C19 root/regeneration-competence-like",
      as.character(cluster) == candidate_cluster ~ "C10 shoot-founder/SAM-initiation-like",
      TRUE ~ "dominant population-level clusters"
    )
  )

# Light column bands behind C19 and C10 help the reader see that both
# off-dominant clusters are transition-relevant, but have distinct roles.
cluster_band_df <- data.frame(
  cluster_display = display_cluster(c(contrast_cluster, candidate_cluster)),
  xmid = match(display_cluster(c(contrast_cluster, candidate_cluster)),
               display_cluster(gene_panel_clusters_present)),
  role = c("C19 root/regeneration-competence-like",
           "C10 shoot-founder/SAM-initiation-like"),
  stringsAsFactors = FALSE
) |>
  mutate(xmin = xmid - 0.5,
         xmax = xmid + 0.5)

pD <- ggplot(plot_gene_dot,
             aes(x = cluster_display,
                 y = display_symbol,
                 size = pct_expressing,
                 color = scaled_mean_expression)) +
  annotate("rect",
           xmin = cluster_band_df$xmin[cluster_band_df$cluster_display == display_cluster(contrast_cluster)],
           xmax = cluster_band_df$xmax[cluster_band_df$cluster_display == display_cluster(contrast_cluster)],
           ymin = -Inf, ymax = Inf,
           fill = "grey70", alpha = 0.13) +
  annotate("rect",
           xmin = cluster_band_df$xmin[cluster_band_df$cluster_display == display_cluster(candidate_cluster)],
           xmax = cluster_band_df$xmax[cluster_band_df$cluster_display == display_cluster(candidate_cluster)],
           ymin = -Inf, ymax = Inf,
           fill = "#009E73", alpha = 0.10) +
  geom_point(alpha = 0.90) +
  facet_grid(stage_group_display ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(range = c(panelE_gene_dot_min_size, panelE_gene_dot_max_size),
                        limits = c(0, NA)) +
  scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(
    title = "D  Molecular grounding of off-dominant transition states",
    subtitle = NULL,
    x = "cluster",
    y = NULL,
    size = "% expressing",
    color = "scaled mean\nexpression"
  ) +
  base_theme(base_size = panel_base_size - 0.2) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text.y.right = element_text(angle = 0, face = "bold",
                                      size = stage_strip_text_size,
                                      lineheight = 0.88,
                                      hjust = 0.5, vjust = 0.5),
    legend.position = "right",
    legend.box = "vertical"
  )

# -------------------------------------------------------------------------
# Panel E. C19 and C10 highlighted on global UMAP
# -------------------------------------------------------------------------

plot_df_E <- plot_df |>
  mutate(
    is_C10 = as.character(cluster) == candidate_cluster,
    is_C19 = as.character(cluster) == contrast_cluster,
    highlight_state = dplyr::case_when(
      is_C10 ~ "C10",
      is_C19 ~ "C19",
      TRUE ~ "background"
    )
  )

background_E <- plot_df_E |>
  filter(highlight_state == "background")

if (panelE_background_fraction < 1) {
  background_E <- background_E |>
    slice_sample(prop = panelE_background_fraction)
}

highlight_E <- plot_df_E |>
  filter(highlight_state %in% c("C19", "C10"))

pE <- ggplot() +
  geom_point(
    data = background_E,
    aes(UMAP_1, UMAP_2),
    color = "grey86",
    size = panelE_background_size,
    alpha = panelE_background_alpha
  ) +
  geom_point(
    data = highlight_E,
    aes(UMAP_1, UMAP_2, color = highlight_state),
    size = panelE_C10_size,
    alpha = 0.88
  ) +
  scale_color_manual(
    values = c(C19 = "grey50", C10 = "#009E73"),
    guide = guide_legend(override.aes = list(size = global_legend_point_size, alpha = 1))
  ) +
  labs(
    title = "E  Off-dominant transition-relevant clusters",
    subtitle = NULL,
    x = "UMAP_1",
    y = "UMAP_2",
    color = "cluster"
  ) +
  base_theme(base_size = panel_base_size - 0.2)

label_E <- plot_df_E |>
  filter(highlight_state %in% c("C19", "C10")) |>
  group_by(highlight_state) |>
  summarise(
    UMAP_1 = median(UMAP_1, na.rm = TRUE),
    UMAP_2 = median(UMAP_2, na.rm = TRUE),
    label = first(highlight_state),
    .groups = "drop"
  ) |>
  mutate(
    UMAP_1 = dplyr::case_when(
      label == "C19" ~ UMAP_1 - 0.35,
      label == "C10" ~ UMAP_1 + 0.25,
      TRUE ~ UMAP_1
    ),
    UMAP_2 = dplyr::case_when(
      label == "C19" ~ UMAP_2 + 0.25,
      label == "C10" ~ UMAP_2 + 0.25,
      TRUE ~ UMAP_2
    )
  )

pE <- add_labels(pE, label_E)
pE <- apply_global_umap_specs(pE) + compact_umap_legend_theme()

# -------------------------------------------------------------------------
# Save main panels and composite
# -------------------------------------------------------------------------

manifest <- list()

manifest[[length(manifest) + 1]] <- save_plot(pA, "fig1A_experimental_design_CIM_SIM", 9.2, 1.8)
manifest[[length(manifest) + 1]] <- save_plot(pB, "fig1B_global_umap_by_time_after_SIM", global_umap_panel_width, global_umap_panel_height)
manifest[[length(manifest) + 1]] <- save_plot(pC, "fig1C_global_umap_dominant_clusters", global_umap_panel_width, global_umap_panel_height)
manifest[[length(manifest) + 1]] <- save_plot(pD, "fig1D_8gene_transition_state_grounding_C19_C10", dotplot_panel_width, dotplot_panel_height)
manifest[[length(manifest) + 1]] <- save_plot(pE, "fig1E_C19_C10_highlight_global_umap", global_umap_panel_width, global_umap_panel_height)

# Layout: standardized 2-column figure.
# B/D and C/E are left-aligned by column. B/C/E global UMAPs have identical
# physical dimensions. D is a compact dotplot panel in the left column.
fig1_main <- wrap_plots(
  A = pA,
  B = pB,
  C = pC,
  D = pD,
  E = pE,
  design = "
AA
BC
DE
",
  widths = c(1, 1),
  heights = c(0.55, 1.35, 1.35)
) +
  plot_annotation(
    title = "Figure 1. A time-course atlas highlights off-dominant transition-relevant states during shoot regeneration",
    theme = theme(
      plot.title = element_text(face = "bold", size = 11, family = figure_font)
    )
  )

manifest[[length(manifest) + 1]] <- save_plot(fig1_main,
                                              "Figure1_redesigned_v16_timecourse_atlas_transition_states",
                                              9.8, 10.1)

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

plotting_parameters <- data.frame(
  parameter = c(
    "point_size_umap", "point_alpha_umap", "point_size_highlight",
    "panelE_background_fraction", "panelE_background_alpha",
    "panelE_background_size", "panelE_C10_size",
    "panelD_C10_size", "panelD_C10_label_nudge_x", "panelD_C10_label_nudge_y",
    "panelD2_WUS_point_size", "panelE_gene_dot_min_size", "panelE_gene_dot_max_size"
  ),
  value = c(
    point_size_umap, point_alpha_umap, point_size_highlight,
    panelE_background_fraction, panelE_background_alpha,
    panelE_background_size, panelE_C10_size,
    panelD_C10_size, panelD_C10_label_nudge_x, panelD_C10_label_nudge_y,
    panelD2_WUS_point_size, panelE_gene_dot_min_size, panelE_gene_dot_max_size
  ),
  stringsAsFactors = FALSE
)

write.csv(plotting_parameters,
          file.path(out_table_dir, "fig1_redesigned_v16_plotting_parameters.csv"),
          row.names = FALSE)

write.csv(
  data.frame(
    parameter = c(
      "figure_font", "global_umap_panel_width", "global_umap_panel_height",
      "dotplot_panel_width", "dotplot_panel_height",
      "global_legend_point_size"
    ),
    value = c(
      figure_font, global_umap_panel_width, global_umap_panel_height,
      dotplot_panel_width, dotplot_panel_height,
      global_legend_point_size
    ),
    stringsAsFactors = FALSE
  ),
  file.path(out_table_dir, "fig1_redesigned_v16_standardization_parameters.csv"),
  row.names = FALSE
)

# -------------------------------------------------------------------------
# Figure 1 v13 source data workbook
# -------------------------------------------------------------------------

panel_A_source <- data.frame(
  step = c("root explants", "CIM", "transfer to SIM", "D4", "D6", "D8", "D10", "D14", "D16", "snRNA-seq"),
  description = c(
    "root explants used to initiate regeneration",
    "callus induction medium",
    "transfer from CIM to SIM; D0 on SIM",
    "4 days after SIM transfer",
    "6 days after SIM transfer",
    "8 days after SIM transfer",
    "10 days after SIM transfer",
    "14 days after SIM transfer",
    "16 days after SIM transfer",
    "single-nucleus RNA-seq sampling"
  ),
  x_position_in_panel_A = c(-8.2, -4.0, 0, 4, 6, 8, 10, 14, 16, 20.35),
  stringsAsFactors = FALSE
)

panel_B_source <- plot_df |>
  count(timepoint, timepoint_display, name = "n_cells") |>
  mutate(pct_cells = n_cells / sum(n_cells) * 100) |>
  arrange(timepoint)

panel_C_source <- plot_df |>
  count(cluster, cluster_display, name = "n_cells") |>
  mutate(
    pct_all_cells = n_cells / sum(n_cells) * 100,
    displayed_in_panel_C = as.character(cluster) %in% panelC_clusters,
    reason = ifelse(displayed_in_panel_C,
                    "dominant population-level cluster",
                    "not highlighted in Panel C")
  ) |>
  arrange(cluster_number(cluster))

panel_D_source <- panelE_gene_summary |>
  mutate(
    displayed_cluster_role = dplyr::case_when(
      as.character(cluster) == candidate_cluster ~ "C10 shoot-founder/SAM-initiation-like state",
      as.character(cluster) == contrast_cluster ~ "C19 root/regeneration-competence-like state",
      as.character(cluster) %in% dominant_backbone_clusters ~ "dominant population-level cluster",
      TRUE ~ "other"
    )
  ) |>
  select(stage_group, stage_order, gene_order, display_symbol, tair, feature_used,
         cluster, cluster_display, displayed_cluster_role, n_cells,
         mean_expression, pct_expressing, scaled_mean_expression)

panel_E_source <- plot_df |>
  count(cluster, cluster_display, name = "n_cells") |>
  mutate(
    pct_all_cells = n_cells / sum(n_cells) * 100,
    highlighted_in_panel_E = as.character(cluster) %in% c(contrast_cluster, candidate_cluster),
    highlighted_role = dplyr::case_when(
      as.character(cluster) == contrast_cluster ~ "C19 root/regeneration-competence-like state",
      as.character(cluster) == candidate_cluster ~ "C10 shoot-founder/SAM-initiation-like state",
      TRUE ~ "background context"
    )
  ) |>
  arrange(desc(highlighted_in_panel_E), cluster_number(cluster))

concept_definition <- data.frame(
  term = c(
    "dominant population-level clusters",
    "off-dominant transition-relevant states",
    "C19",
    "C10",
    "8-gene molecular grounding panel",
    "excluded scoring panel"
  ),
  definition = c(
    "High-abundance clusters that summarize the main population-level temporal structure of the atlas.",
    "Clusters outside the dominant population-level backbone that are molecularly informative for cell-state transition.",
    "SCR-high root/regeneration-competence-like state used to frame the competence side of the transition.",
    "WUS/STM/CLV3-associated shoot-founder/SAM-initiation-like state prioritized for follow-up.",
    "Transparent gene-level summary using WOX5, PLT1, SCR, CUC2, ESR2, WUS, STM and CLV3.",
    "The founder-high/switch-positive composite score is not shown in the main Figure 1 v13 to avoid introducing a black-box prioritization metric."
  ),
  caution = c(
    "Do not interpret the dominant cluster sequence as a direct shoot-founder trajectory.",
    "Do not infer direct lineage solely from UMAP proximity or marker contrast.",
    "C19 is transition-relevant but is not presented as a second shoot-founder candidate.",
    "C10 is a candidate state; detailed substructure and molecular identity are examined in Figure 2.",
    "The panel is intended as molecular grounding, not a definitive cell identity assignment.",
    "Composite scoring can be retained as supporting/extended analysis if the underlying gene sets and thresholds are fully specified."
  ),
  stringsAsFactors = FALSE
)

readme_source <- data.frame(
  item = c(
    "figure",
    "purpose",
    "rds_path",
    "assay",
    "umap_reduction",
    "cluster_col",
    "time_col",
    "dominant_clusters",
    "contrast_cluster",
    "candidate_cluster",
    "main_gene_panel",
    "excluded_from_main_gene_panel",
    "main_design_change_from_v10",
    "workbook_note"
  ),
  value = c(
    "Figure 1 v13",
    "Source data for a Figure 1 v13 structure focused on cell-state transition rather than composite founder/switch scoring.",
    rds_path,
    assay,
    umap_reduction,
    cluster_col,
    time_col,
    paste(display_cluster(dominant_backbone_clusters), collapse = ", "),
    paste0(display_cluster(contrast_cluster), " as root/regeneration-competence-like state"),
    paste0(display_cluster(candidate_cluster), " as shoot-founder/SAM-initiation-like state"),
    paste(main_gene_panel$display_symbol, collapse = ", "),
    "RAP2.6L / AT5G13330 was tested in diagnostic analysis but excluded from the main v11 dotplot because it did not identify C10.",
    "Retains the v11 structure but uses a conservative title and lighter C19 display in Panel E; Panel D is the 8-gene transition-state dotplot and Panel E highlights C19 and C10 in the atlas.",
    "If openxlsx is unavailable, equivalent CSV sheets are written in Figure1_source_data_v16_csv."
  ),
  stringsAsFactors = FALSE
)

source_sheets <- list(
  README = readme_source,
  Panel_A_experimental_design = panel_A_source,
  Panel_B_timepoint_counts = panel_B_source,
  Panel_C_dominant_clusters = panel_C_source,
  Panel_D_8gene_dotplot = panel_D_source,
  Panel_E_C19_C10_summary = panel_E_source,
  Gene_panel = main_gene_panel,
  Feature_mapping = feature_mapping,
  All_cluster_8gene_summary = all_cluster_gene_summary_v10,
  Concept_definition = concept_definition,
  Plotting_parameters = plotting_parameters,
  Figure_manifest = manifest_df
)

write_source_workbook(
  sheets = source_sheets,
  xlsx_path = file.path(out_table_dir, "Figure1_source_data_v16.xlsx"),
  csv_dir = file.path(out_table_dir, "Figure1_source_data_v16_csv")
)

message("Done.")
message("Main Figure 1 output:")
message("  ", file.path(out_dir, "Figure1_redesigned_v16_timecourse_atlas_transition_states.pdf"))
message("  ", file.path(out_dir, "Figure1_redesigned_v16_timecourse_atlas_transition_states.png"))
message("Individual panels and optional extended panels are in:")
message("  ", out_dir)
