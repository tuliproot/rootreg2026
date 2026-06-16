#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# 46_test_figure1_9gene_C10_C19_diagnostic_v5.R
#
# Purpose:
#   Before adding a 9-gene molecular-grounding panel to Figure 1, test whether
#   the proposed 3-stage marker framework actually helps identify C10.
#
# The 9 genes are organized as:
#   Root / regeneration competence: WOX5, PLT1, SCR
#   Shoot-founder / shoot-acquisition: CUC2, RAP2.6L, ESR2
#   SAM initiation / nascent SAM: WUS, STM, CLV3
#
# Main diagnostic questions:
#   1. Are these genes detectable in the current object?
#   2. Is C10 enriched for founder/SAM-initiation genes relative to dominant
#      population-level clusters?
#   3. Which genes actually support C10, and which genes are only contextual?
#   4. Should a 9-gene panel be included in Figure 1, or should we reduce it?
#
# Outputs:
#   outputs/figures/manuscript_figures/fig1_9gene_C10_C19_diagnostic/
#     - fig1_9gene_major_plus_C19_cluster_dotplot_v5.pdf/png
#     - fig1_9gene_all_cluster_dotplot_v5.pdf/png
#     - fig1_9gene_stage_score_by_cluster_v5.pdf/png
#
#   outputs/tables/Figure1_9gene_C10_C19_diagnostic_source_data_v5.xlsx
#     sheets:
#       README
#       Gene_panel
#       Feature_mapping
#       Major_cluster_gene_summary
#       All_cluster_gene_summary
#       C10_gene_ranking
#       Stage_scores_by_cluster
#       Timepoint_gene_summary
#       Decision_summary
#
# If openxlsx is unavailable, the same sheets are also written as CSV files
# under outputs/tables/Figure1_9gene_C10_C19_diagnostic_source_data_v5_csv/.
# -------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
})

set.seed(123)

# -------------------------------------------------------------------------
# User options
# -------------------------------------------------------------------------

png_dpi <- 600

dominant_backbone_clusters <- c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5")
candidate_cluster <- "cl10"

# C19 is included as a contrast cluster because the first diagnostic suggested
# SCR is strongest in C19 rather than C10.
contrast_cluster <- "cl19"

# Display order for the focused diagnostic:
# dominant population-level clusters, then SCR-high contrast C19, then C10.
major_clusters <- c(dominant_backbone_clusters, contrast_cluster, candidate_cluster)

timepoint_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
timepoint_labels <- c("D4", "D6", "D8", "D10", "D14", "D16")
names(timepoint_labels) <- timepoint_order

out_fig_dir <- file.path("outputs", "figures", "manuscript_figures", "fig1_9gene_C10_C19_diagnostic")
out_table_dir <- file.path("outputs", "tables")
out_csv_dir <- file.path(out_table_dir, "Figure1_9gene_C10_C19_diagnostic_source_data_v5_csv")
dir.create(out_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_csv_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# Input files
# -------------------------------------------------------------------------

rds_candidates <- c(
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"),
  file.path("data", "processed", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed.rds"),
  file.path("data", "raw", "AT_Shoot_rege_r1.2_d4-16_celltype_20241014.rds")
)

# Optional previous tables; used only for comparison / annotation if present.
optional_tables <- list(
  v3_score_by_cluster = c(
    file.path("outputs", "tables", "v3_0_score_summary_by_cluster.csv"),
    "v3_0_score_summary_by_cluster.csv"
  ),
  WUS_positive_by_cluster = c(
    file.path("outputs", "tables", "v2_9_WUS_positive_summary_by_cluster.csv"),
    "v2_9_WUS_positive_summary_by_cluster.csv"
  )
)

# -------------------------------------------------------------------------
# 9-gene panel
# -------------------------------------------------------------------------

gene_panel <- tibble::tribble(
  ~stage_group, ~stage_order, ~gene_order, ~display_symbol, ~tair,       ~aliases,                                      ~interpretation,
  "Root/regeneration competence", 1, 1, "WOX5",    "AT3G11260", "WOX5;AT3G11260",                                "Root stem-cell / regeneration-competence context",
  "Root/regeneration competence", 1, 2, "PLT1",    "AT3G20840", "PLT1;PLETHORA1;AIL3;AT3G20840",                 "Root stem-cell / regeneration-competence context",
  "Root/regeneration competence", 1, 3, "SCR",     "AT3G54220", "SCR;SCARECROW;AT3G54220",                       "QC/ground-tissue / competence context",
  "Shoot-founder / acquisition",  2, 4, "CUC2",    "AT5G53950", "CUC2;CUP-SHAPED COTYLEDON2;AT5G53950",         "Early shoot-boundary / acquisition marker",
  "Shoot-founder / acquisition",  2, 5, "RAP2.6L", "AT5G13330", "RAP2.6L;Rap2.6L;RAP2_6L;ERF113;AT5G13330",      "Early shoot-acquisition AP2/ERF marker",
  "Shoot-founder / acquisition",  2, 6, "ESR2",    "AT1G24590", "ESR2;DRNL;DORNROSCHEN-LIKE;AT1G24590",          "Shoot regeneration / acquisition marker",
  "SAM initiation",               3, 7, "WUS",     "AT2G17950", "WUS;WUSCHEL;AT2G17950",                         "Conservative SAM-initiation clue",
  "SAM initiation",               3, 8, "STM",     "AT1G62360", "STM;SHOOTMERISTEMLESS;AT1G62360",               "SAM initiation / maintenance marker",
  "SAM initiation",               3, 9, "CLV3",    "AT2G27250", "CLV3;CLAVATA3;AT2G27250",                       "Nascent / established SAM central-zone marker"
)

# Factor-level vectors.
# Do not call the external vector "gene_order": gene_panel and downstream
# summaries also contain a numeric column named gene_order. Inside dplyr verbs,
# data columns take precedence unless .env$ is used.
gene_levels <- unique(as.character(gene_panel$display_symbol))
stage_levels <- unique(as.character(gene_panel$stage_group))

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
  # Compatible with both Seurat v4 slot= and Seurat v5 layer= APIs.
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
  alias_vec <- unique(c(
    display_symbol,
    tair,
    unlist(strsplit(aliases, ";", fixed = TRUE))
  ))
  alias_vec <- alias_vec[!is.na(alias_vec) & nzchar(alias_vec)]

  norm_features <- normalize_feature(features)
  norm_aliases <- normalize_feature(alias_vec)

  # 1. Exact rowname match, ignoring transcript suffix/case.
  exact_idx <- which(norm_features %in% norm_aliases)
  if (length(exact_idx) > 0) {
    return(list(
      feature_used = features[exact_idx[1]],
      match_type = "feature_rowname_exact_or_suffix_normalized",
      matched_alias = alias_vec[match(norm_features[exact_idx[1]], norm_aliases)]
    ))
  }

  # 2. Look through common meta-feature columns if available.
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

  # 3. Last resort: partial match to rownames. This is conservative and flagged.
  #    Useful if features look like "AT5G13330_RAP2.6L" etc.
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

save_plot <- function(plot, stem, width, height) {
  pdf_path <- file.path(out_fig_dir, paste0(stem, ".pdf"))
  png_path <- file.path(out_fig_dir, paste0(stem, ".png"))
  ggsave(pdf_path, plot, width = width, height = height, units = "in", device = cairo_pdf)
  ggsave(png_path, plot, width = width, height = height, units = "in", dpi = png_dpi)
  invisible(data.frame(file = stem, pdf = pdf_path, png = png_path))
}

# -------------------------------------------------------------------------
# Load object and metadata
# -------------------------------------------------------------------------

rds_path <- find_first_existing(rds_candidates, label = "processed Seurat RDS")
message("Reading Seurat object: ", rds_path)
obj <- readRDS(rds_path)

assay <- DefaultAssay(obj)
expr <- get_data_matrix(obj, assay = assay)
features <- rownames(expr)
feat_meta <- feature_meta_safe(obj, assay = assay)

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

meta2 <- meta |>
  mutate(
    cluster_raw = as.character(.data[[cluster_col]]),
    cluster = ifelse(grepl("^cl", cluster_raw), cluster_raw, paste0("cl", cluster_raw)),
    cluster = as.character(cluster),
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

all_clusters <- natural_cluster_order(meta2$cluster)
major_clusters_present <- unique(intersect(major_clusters, all_clusters))

if (length(gene_levels) != length(unique(gene_levels))) {
  stop("Internal error: duplicated gene_levels: ",
       paste(gene_levels[duplicated(gene_levels)], collapse = ", "),
       call. = FALSE)
}

# -------------------------------------------------------------------------
# Map features
# -------------------------------------------------------------------------

feature_mapping <- gene_panel |>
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
  warning("Some genes were not found in the expression matrix: ",
          paste(feature_mapping$display_symbol[!feature_mapping$available], collapse = ", "))
}

available_features <- feature_mapping |>
  filter(available) |>
  pull(feature_used)

# -------------------------------------------------------------------------
# Compute gene summaries by cluster and timepoint
# -------------------------------------------------------------------------

cell_index <- setNames(seq_len(ncol(expr)), colnames(expr))
meta2 <- meta2 |>
  filter(cell %in% colnames(expr)) |>
  mutate(cell_index = cell_index[cell])

compute_gene_cluster_summary <- function(cluster_set = all_clusters) {
  rows <- list()
  k <- 1

  for (i in seq_len(nrow(feature_mapping))) {
    gene <- feature_mapping[i, ]

    if (!gene$available) {
      for (cl in cluster_set) {
        n_cl <- sum(meta2$cluster == cl)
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

    v_all <- as.numeric(expr[gene$feature_used, meta2$cell_index, drop = TRUE])

    for (cl in cluster_set) {
      idx <- which(meta2$cluster == cl)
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

all_cluster_gene_summary <- compute_gene_cluster_summary(all_clusters)
major_cluster_gene_summary <- all_cluster_gene_summary |>
  filter(cluster %in% major_clusters_present) |>
  mutate(
    cluster = factor(cluster, levels = unique(major_clusters_present)),
    cluster_display = factor(cluster_display, levels = unique(display_cluster(major_clusters_present))),
    display_symbol = factor(display_symbol, levels = unique(.env$gene_levels)),
    stage_group = factor(stage_group, levels = unique(stage_levels))
  )

# Scale mean expression per gene across displayed major clusters for dotplot color.
major_cluster_gene_summary <- major_cluster_gene_summary |>
  group_by(display_symbol) |>
  mutate(
    scaled_mean_expression = as.numeric(scale(mean_expression)),
    scaled_mean_expression = ifelse(is.nan(scaled_mean_expression), 0, scaled_mean_expression)
  ) |>
  ungroup()

all_cluster_gene_summary <- all_cluster_gene_summary |>
  group_by(display_symbol) |>
  mutate(
    rank_pct_expressing = min_rank(desc(pct_expressing)),
    rank_mean_expression = min_rank(desc(mean_expression)),
    best_cluster_by_pct = cluster[which.max(pct_expressing)],
    best_cluster_by_mean = cluster[which.max(mean_expression)]
  ) |>
  ungroup()

# Timepoint summaries by cluster for the 9 genes.
timepoint_rows <- list()
kk <- 1
for (i in seq_len(nrow(feature_mapping))) {
  gene <- feature_mapping[i, ]
  if (!gene$available) next
  v_all <- as.numeric(expr[gene$feature_used, meta2$cell_index, drop = TRUE])

  for (cl in major_clusters_present) {
    for (tp in timepoint_order) {
      idx <- which(meta2$cluster == cl & as.character(meta2$timepoint) == tp)
      vals <- v_all[idx]
      timepoint_rows[[kk]] <- data.frame(
        stage_group = gene$stage_group,
        display_symbol = gene$display_symbol,
        tair = gene$tair,
        feature_used = gene$feature_used,
        cluster = cl,
        cluster_display = display_cluster(cl),
        timepoint = tp,
        timepoint_display = timepoint_labels[[tp]],
        n_cells = length(idx),
        mean_expression = safe_mean(vals),
        pct_expressing = safe_pct(vals),
        stringsAsFactors = FALSE
      )
      kk <- kk + 1
    }
  }
}
timepoint_gene_summary <- bind_rows(timepoint_rows)

# -------------------------------------------------------------------------
# Ranking and decision summaries
# -------------------------------------------------------------------------

c10_gene_ranking <- all_cluster_gene_summary |>
  filter(cluster == candidate_cluster) |>
  mutate(
    C10_rank_pct_expressing = rank_pct_expressing,
    C10_rank_mean_expression = rank_mean_expression,
    C10_best_by_pct = best_cluster_by_pct == candidate_cluster,
    C10_best_by_mean = best_cluster_by_mean == candidate_cluster
  ) |>
  mutate(
    support_class = dplyr::case_when(
      is.na(pct_expressing) ~ "not available",
      C10_best_by_pct | C10_best_by_mean ~ "strong C10-supporting gene",
      C10_rank_pct_expressing <= 3 | C10_rank_mean_expression <= 3 ~ "moderate C10-supporting gene",
      stage_group == "Root/regeneration competence" ~ "context/contrast gene",
      TRUE ~ "weak or non-specific for C10"
    )
  ) |>
  select(
    stage_group, display_symbol, tair, feature_used,
    n_cells, mean_expression, pct_expressing,
    C10_rank_pct_expressing, C10_rank_mean_expression,
    C10_best_by_pct, C10_best_by_mean,
    best_cluster_by_pct, best_cluster_by_mean,
    support_class
  ) |>
  arrange(stage_group, match(display_symbol, .env$gene_levels))

# Stage-level scores by cluster: average expression of available genes in each stage group.
stage_score_rows <- list()
ss <- 1
for (sg in stage_levels) {
  genes_sg <- feature_mapping |>
    filter(stage_group == sg, available) |>
    pull(feature_used)

  if (length(genes_sg) == 0) next

  mat_sg <- expr[genes_sg, meta2$cell_index, drop = FALSE]
  if (length(genes_sg) == 1) {
    score_vec <- as.numeric(mat_sg)
  } else {
    score_vec <- Matrix::colMeans(mat_sg)
  }

  for (cl in all_clusters) {
    idx <- which(meta2$cluster == cl)
    stage_score_rows[[ss]] <- data.frame(
      stage_group = sg,
      cluster = cl,
      cluster_display = display_cluster(cl),
      n_cells = length(idx),
      mean_stage_score = safe_mean(score_vec[idx]),
      pct_stage_score_positive = safe_pct(score_vec[idx]),
      n_genes_available = length(genes_sg),
      genes_available = paste(feature_mapping$display_symbol[feature_mapping$stage_group == sg & feature_mapping$available], collapse = ", "),
      stringsAsFactors = FALSE
    )
    ss <- ss + 1
  }
}
stage_scores_by_cluster <- bind_rows(stage_score_rows) |>
  group_by(stage_group) |>
  mutate(
    rank_mean_stage_score = min_rank(desc(mean_stage_score)),
    best_cluster_by_stage_score = cluster[which.max(mean_stage_score)]
  ) |>
  ungroup()

# -------------------------------------------------------------------------
# C19-specific contrast diagnostics
# -------------------------------------------------------------------------

contrast_clusters_present <- intersect(c(contrast_cluster, candidate_cluster), all_clusters)

C10_C19_gene_comparison <- all_cluster_gene_summary |>
  filter(cluster %in% contrast_clusters_present) |>
  select(
    stage_group, display_symbol, tair, feature_used,
    cluster, cluster_display, n_cells,
    mean_expression, pct_expressing,
    rank_pct_expressing, rank_mean_expression,
    best_cluster_by_pct, best_cluster_by_mean
  ) |>
  mutate(
    role = dplyr::case_when(
      cluster == candidate_cluster ~ "candidate C10",
      cluster == contrast_cluster ~ "SCR-high contrast C19",
      TRUE ~ "other"
    )
  ) |>
  arrange(display_symbol, factor(cluster, levels = c(contrast_cluster, candidate_cluster)))

SCR_contrast_summary <- all_cluster_gene_summary |>
  filter(display_symbol == "SCR") |>
  mutate(
    highlight_role = dplyr::case_when(
      cluster == candidate_cluster ~ "candidate C10",
      cluster == contrast_cluster ~ "SCR-high contrast C19",
      cluster %in% dominant_backbone_clusters ~ "dominant backbone cluster",
      TRUE ~ "other cluster"
    )
  ) |>
  arrange(rank_pct_expressing, rank_mean_expression)

root_competence_contrast_summary <- all_cluster_gene_summary |>
  filter(stage_group == "Root/regeneration competence") |>
  mutate(
    highlight_role = dplyr::case_when(
      cluster == candidate_cluster ~ "candidate C10",
      cluster == contrast_cluster ~ "SCR-high contrast C19",
      cluster %in% dominant_backbone_clusters ~ "dominant backbone cluster",
      TRUE ~ "other cluster"
    )
  ) |>
  arrange(display_symbol, rank_pct_expressing, rank_mean_expression)

stage_score_C10_C19 <- stage_scores_by_cluster |>
  filter(cluster %in% contrast_clusters_present) |>
  mutate(
    role = dplyr::case_when(
      cluster == candidate_cluster ~ "candidate C10",
      cluster == contrast_cluster ~ "SCR-high contrast C19",
      TRUE ~ "other"
    )
  ) |>
  arrange(stage_group, factor(cluster, levels = c(contrast_cluster, candidate_cluster)))

decision_summary <- tibble::tibble(
  question = c(
    "Are all nine genes available?",
    "Does C10 rank first for any of the nine genes?",
    "Does C10 rank in the top 3 for any shoot-founder/SAM genes?",
    "Is root/regeneration competence uniquely high in C10?",
    "Does C19 behave as a root-competence contrast cluster?",
    "Recommended Figure 1 use"
  ),
  answer = c(
    ifelse(all(feature_mapping$available), "Yes", paste0("No: missing ", paste(feature_mapping$display_symbol[!feature_mapping$available], collapse = ", "))),
    paste(c10_gene_ranking$display_symbol[
      c10_gene_ranking$C10_best_by_pct | c10_gene_ranking$C10_best_by_mean
    ], collapse = ", "),
    paste(c10_gene_ranking$display_symbol[
      c10_gene_ranking$stage_group %in% c("Shoot-founder / acquisition", "SAM initiation") &
        (c10_gene_ranking$C10_rank_pct_expressing <= 3 | c10_gene_ranking$C10_rank_mean_expression <= 3)
    ], collapse = ", "),
    "Use WOX5/PLT1/SCR mainly as context/contrast unless C10 also ranks high for them.",
    paste0(
      "Check SCR_contrast_summary and C10_C19_gene_comparison. If C19 is SCR-high but not WUS/STM/CLV3-high, it is useful as a root-like contrast rather than a founder-like candidate."
    ),
    "Include the 9-gene panel only if C10 is supported mainly by shoot-founder/SAM-initiation genes; use C19 only as a contrast/reference cluster unless it also shows founder/SAM-initiation signals."
  )
)

decision_summary$answer[decision_summary$answer == ""] <- "None"

readme <- tibble::tibble(
  item = c(
    "purpose",
    "input_object",
    "assay",
    "cluster_column",
    "timepoint_column",
    "candidate_cluster",
    "contrast_cluster",
    "major_clusters_displayed",
    "dotplot_size",
    "dotplot_color",
    "interpretation_caution",
    "v4_fix"
  ),
  value = c(
    "Diagnostic test of whether the proposed 9-gene, 3-stage panel helps identify C10 before adding it to Figure 1.",
    rds_path,
    assay,
    cluster_col,
    time_col,
    display_cluster(candidate_cluster),
    display_cluster(contrast_cluster),
    paste(display_cluster(major_clusters_present), collapse = ", "),
    "% expressing cells",
    "scaled mean expression per gene across displayed major clusters",
    "This diagnostic is for candidate prioritization only. It is not a definitive cell identity assignment.",
    "C10_best_by_pct and C10_best_by_mean are retained in C10_gene_ranking before Decision_summary is generated."
  )
)

factor_level_check <- tibble::tibble(
  factor_name = c("gene_levels", "stage_levels", "major_clusters_present", "all_plot_clusters"),
  n_values = c(length(gene_levels), length(stage_levels), length(major_clusters_present), length(all_clusters)),
  n_unique_values = c(length(unique(gene_levels)), length(unique(stage_levels)), length(unique(major_clusters_present)), length(unique(all_clusters))),
  values = c(
    paste(gene_levels, collapse = ", "),
    paste(stage_levels, collapse = " | "),
    paste(major_clusters_present, collapse = ", "),
    paste(all_clusters, collapse = ", ")
  )
)

# -------------------------------------------------------------------------
# Plots
# -------------------------------------------------------------------------

plot_major <- major_cluster_gene_summary |>
  filter(!is.na(mean_expression)) |>
  mutate(
    display_symbol = factor(display_symbol, levels = rev(unique(.env$gene_levels))),
    stage_group = factor(stage_group, levels = unique(stage_levels)),
    cluster_display = factor(as.character(cluster_display), levels = unique(display_cluster(major_clusters_present)))
  )

p_dot_major <- ggplot(plot_major,
                      aes(x = cluster_display,
                          y = display_symbol,
                          size = pct_expressing,
                          color = scaled_mean_expression)) +
  geom_point(alpha = 0.9) +
  facet_grid(stage_group ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(range = c(0.3, 5.5), limits = c(0, NA)) +
  scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(
    title = "9-gene diagnostic across dominant clusters and C10",
    subtitle = "Test whether the 3-stage marker framework helps identify C10",
    x = "cluster",
    y = NULL,
    size = "% expressing",
    color = "scaled mean\nexpression"
  ) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text.y = element_text(face = "bold", angle = 0),
    legend.position = "right"
  )

save_plot(p_dot_major, "fig1_9gene_major_plus_C19_cluster_dotplot_v5", 7.2, 4.6)

# All-cluster dotplot, ordered naturally, for checking whether C10 is actually distinctive.
all_plot_clusters <- all_clusters
plot_all <- all_cluster_gene_summary |>
  filter(!is.na(mean_expression)) |>
  group_by(display_symbol) |>
  mutate(scaled_mean_expression = as.numeric(scale(mean_expression))) |>
  ungroup() |>
  mutate(
    scaled_mean_expression = ifelse(is.nan(scaled_mean_expression), 0, scaled_mean_expression),
    display_symbol = factor(display_symbol, levels = rev(unique(.env$gene_levels))),
    cluster_display = factor(display_cluster(cluster), levels = unique(display_cluster(all_plot_clusters))),
    stage_group = factor(stage_group, levels = unique(stage_levels))
  )

p_dot_all <- ggplot(plot_all,
                    aes(x = cluster_display,
                        y = display_symbol,
                        size = pct_expressing,
                        color = scaled_mean_expression)) +
  geom_point(alpha = 0.88) +
  facet_grid(stage_group ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(range = c(0.2, 4.8), limits = c(0, NA)) +
  scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(
    title = "9-gene diagnostic across all clusters",
    subtitle = "Use this to check whether C10 is distinctive relative to other rare clusters",
    x = "cluster",
    y = NULL,
    size = "% expressing",
    color = "scaled mean\nexpression"
  ) +
  theme_classic(base_size = 8) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text.y = element_text(face = "bold", angle = 0),
    legend.position = "right"
  )

save_plot(p_dot_all, "fig1_9gene_all_cluster_dotplot_v5", 10.5, 4.8)

plot_stage_major <- stage_scores_by_cluster |>
  filter(cluster %in% major_clusters_present) |>
  mutate(
    cluster_display = factor(display_cluster(cluster), levels = unique(display_cluster(major_clusters_present))),
    stage_group = factor(stage_group, levels = unique(stage_levels))
  )

p_stage <- ggplot(plot_stage_major,
                  aes(x = cluster_display, y = mean_stage_score, fill = stage_group)) +
  geom_col(width = 0.74) +
  facet_wrap(~stage_group, scales = "free_y", ncol = 1) +
  labs(
    title = "Stage-level marker scores across dominant clusters and C10",
    subtitle = "Average expression of available genes in each 3-gene stage group",
    x = "cluster",
    y = "mean stage score",
    fill = "stage group"
  ) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(face = "bold")
  )

save_plot(p_stage, "fig1_9gene_stage_score_by_cluster_v5", 5.8, 6.2)

# SCR-specific all-cluster plot: does C19 stand out as SCR-high?
scr_plot <- SCR_contrast_summary |>
  filter(!is.na(pct_expressing)) |>
  mutate(
    cluster_display = factor(cluster_display, levels = cluster_display[order(pct_expressing)]),
    highlight_role = factor(
      highlight_role,
      levels = c("SCR-high contrast C19", "candidate C10", "dominant backbone cluster", "other cluster")
    )
  )

p_scr <- ggplot(scr_plot, aes(x = cluster_display, y = pct_expressing, fill = highlight_role)) +
  geom_col(width = 0.75) +
  coord_flip() +
  labs(
    title = "SCR expression across clusters",
    subtitle = "C19 is tested as a root-competence contrast cluster relative to C10",
    x = "cluster",
    y = "% SCR-expressing cells",
    fill = "role"
  ) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

save_plot(p_scr, "fig1_9gene_SCR_cluster_contrast_v5", 6.6, 5.4)

# Direct C10 versus C19 comparison for all 9 genes.
plot_c10_c19 <- C10_C19_gene_comparison |>
  filter(!is.na(mean_expression)) |>
  mutate(
    display_symbol = factor(display_symbol, levels = rev(unique(.env$gene_levels))),
    cluster_display = factor(cluster_display, levels = display_cluster(c(contrast_cluster, candidate_cluster))),
    stage_group = factor(stage_group, levels = unique(.env$stage_levels))
  )

p_c10_c19 <- ggplot(plot_c10_c19,
                    aes(x = cluster_display,
                        y = display_symbol,
                        size = pct_expressing,
                        color = mean_expression)) +
  geom_point(alpha = 0.9) +
  facet_grid(stage_group ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(range = c(0.3, 6.0), limits = c(0, NA)) +
  scale_color_gradient(low = "grey92", high = "#D7191C") +
  labs(
    title = "Direct 9-gene comparison of C19 and C10",
    subtitle = "Use this to decide whether C19 is root-like contrast or another candidate",
    x = "cluster",
    y = NULL,
    size = "% expressing",
    color = "mean\nexpression"
  ) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text.y = element_text(face = "bold", angle = 0),
    legend.position = "right"
  )

save_plot(p_c10_c19, "fig1_9gene_C19_vs_C10_dotplot_v5", 5.2, 4.6)

# -------------------------------------------------------------------------
# Write source data workbook + CSV fallback
# -------------------------------------------------------------------------

sheets <- list(
  README = readme,
  Gene_panel = gene_panel,
  Feature_mapping = feature_mapping,
  Major_cluster_gene_summary = major_cluster_gene_summary |> as.data.frame(),
  All_cluster_gene_summary = all_cluster_gene_summary |> as.data.frame(),
  C10_gene_ranking = c10_gene_ranking |> as.data.frame(),
  Stage_scores_by_cluster = stage_scores_by_cluster |> as.data.frame(),
  Timepoint_gene_summary = timepoint_gene_summary |> as.data.frame(),
  C10_C19_gene_comparison = C10_C19_gene_comparison |> as.data.frame(),
  SCR_contrast_summary = SCR_contrast_summary |> as.data.frame(),
  Root_competence_contrast = root_competence_contrast_summary |> as.data.frame(),
  Stage_score_C10_C19 = stage_score_C10_C19 |> as.data.frame(),
  Decision_summary = decision_summary,
  Factor_level_check = factor_level_check
)

# CSV fallback is always written for transparency.
for (nm in names(sheets)) {
  write.csv(sheets[[nm]], file.path(out_csv_dir, paste0(nm, ".csv")), row.names = FALSE)
}

xlsx_path <- file.path(out_table_dir, "Figure1_9gene_C10_C19_diagnostic_source_data_v5.xlsx")
if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  for (nm in names(sheets)) {
    openxlsx::addWorksheet(wb, nm)
    openxlsx::writeData(wb, nm, sheets[[nm]])

    # Simple but readable formatting.
    openxlsx::freezePane(wb, nm, firstRow = TRUE)
    header_style <- openxlsx::createStyle(
      fontColour = "#FFFFFF",
      fgFill = "#0F766E",
      textDecoration = "bold",
      halign = "center"
    )
    openxlsx::addStyle(wb, nm, header_style, rows = 1, cols = seq_len(ncol(sheets[[nm]])), gridExpand = TRUE)
    openxlsx::setColWidths(wb, nm, cols = seq_len(ncol(sheets[[nm]])), widths = "auto")
  }
  openxlsx::saveWorkbook(wb, xlsx_path, overwrite = TRUE)
  message("Wrote Excel source data: ", xlsx_path)
} else {
  message("Package openxlsx not available. Wrote CSV source sheets to: ", out_csv_dir)
  message("To also write the Excel workbook, install openxlsx and rerun:")
  message("  install.packages('openxlsx')")
}

message("Done.")
message("Diagnostic plots:")
message("  ", file.path(out_fig_dir, "fig1_9gene_major_plus_C19_cluster_dotplot_v5.pdf"))
message("  ", file.path(out_fig_dir, "fig1_9gene_all_cluster_dotplot_v5.pdf"))
message("  ", file.path(out_fig_dir, "fig1_9gene_stage_score_by_cluster_v5.pdf"))
message("  ", file.path(out_fig_dir, "fig1_9gene_SCR_cluster_contrast_v5.pdf"))
message("  ", file.path(out_fig_dir, "fig1_9gene_C19_vs_C10_dotplot_v5.pdf"))
message("Diagnostic source data:")
message("  ", xlsx_path)
message("  ", out_csv_dir)
