#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(AnnotationDbi)
  library(org.At.tair.db)
})

# ------------------------------------------------------------------
# V3.1b Post-hoc interpretation of unbiased local modules
#
# Modules U1–U10 were discovered in V3.1a without using candidate genes.
# This script only maps candidate genes onto those modules post hoc.
# It does NOT redefine modules or recluster cells.
# ------------------------------------------------------------------

module_file <- "outputs/tables/v3_1a_unbiased_local_module_gene_membership.csv"
module_profile_file <- "outputs/tables/v3_1a_unbiased_local_module_profile_by_local_cluster.csv"
module_global_score_file <- "outputs/tables/v3_1a_module_scores_by_global_cluster.csv"
module_founder_score_file <- "outputs/tables/v3_1a_module_scores_by_founder_high_status.csv"
module_cl10_score_file <- "outputs/tables/v3_1a_module_scores_by_cl10_subcluster.csv"

out_tab <- "outputs/tables"
out_fig <- "outputs/figures"
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

message("Reading unbiased module membership: ", module_file)
modules <- read.csv(module_file, stringsAsFactors = FALSE)

if (!all(c("gene", "module") %in% colnames(modules))) {
  stop("Module membership file must contain columns: gene, module")
}

# ------------------------------------------------------------------
# 1. Annotate all module genes with SYMBOL and GENENAME
# ------------------------------------------------------------------
all_tair <- unique(modules$gene)

symbol_map <- AnnotationDbi::mapIds(
  org.At.tair.db,
  keys = all_tair,
  keytype = "TAIR",
  column = "SYMBOL",
  multiVals = "first"
)

genename_map <- AnnotationDbi::mapIds(
  org.At.tair.db,
  keys = all_tair,
  keytype = "TAIR",
  column = "GENENAME",
  multiVals = "first"
)

modules_annotated <- modules |>
  dplyr::mutate(
    SYMBOL = unname(symbol_map[gene]),
    GENENAME = unname(genename_map[gene])
  )

write.csv(modules_annotated,
          file.path(out_tab, "v3_1b_unbiased_module_gene_membership_annotated.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 2. Candidate gene panel for post-hoc interpretation
# ------------------------------------------------------------------
candidate_panel <- data.frame(
  symbol = c(
    # Specific mechanistic candidates of interest
    "ATML1", "MYB31",

    # VLCFA elongation and cuticular lipid/wax-related candidates
    "KCS1", "KCS2", "KCS3", "KCS4", "KCS5", "KCS6", "KCS7", "KCS8", "KCS9",
    "KCS10", "KCS11", "KCS12", "KCS13", "KCS14", "KCS15", "KCS16", "KCS17",
    "KCS18", "KCS19", "KCS20",
    "CUT1", "CER6", "CER1", "CER2", "CER3", "CER4", "CER5", "CER10",
    "KCR1", "PAS2", "ECR", "HCD1",
    "LACS1", "LACS2", "LACS4", "LACS9",
    "ACBP1", "ACBP2", "ACBP3", "ACBP4", "ACBP5", "ACBP6",
    "FDH", "WSD1", "FAR1", "FAR2", "FAR3", "MAH1",

    # Shoot-founder / SAM identity candidates
    "WUS", "STM", "CLV3", "CLV1", "CLV2", "CUC1", "CUC2", "CUC3",
    "ESR1", "DRN", "ARR12", "ARR1", "ARR10",

    # Root-primordium / regeneration-competence candidates
    "WOX11", "WOX5", "LBD16", "LBD17", "LBD29",
    "PLT1", "PLT2", "PLT3", "PLT5", "PLT7", "SCR", "SHR",

    # Negative/regulatory context
    "WOX13", "ARR16", "ARR5", "ARR7", "TCP3", "TCP4",

    # Cell-cycle post-hoc checks
    "PCNA1", "PCNA2", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7",
    "CYCB1;1", "CYCB1;2", "CYCB2;1", "CYCA2;1",
    "CDKB1;1", "CDKB2;1", "CDKB2;2",
    "HTR13", "HTB4", "HTB9",

    # Redox / stress / transition context
    "ZAT10", "ZAT12", "APX1", "CAT2", "GSTF8", "WRKY33"
  ),
  category = c(
    rep("specific_candidate_ATML1_MYB31", 2),
    rep("VLCFA_lipid_cuticle", 48),
    rep("shoot_founder_SAM", 13),
    rep("root_primordium_competence", 12),
    rep("negative_regulatory_context", 6),
    rep("cell_cycle", 18),
    rep("redox_stress_transition", 6)
  ),
  stringsAsFactors = FALSE
) |>
  dplyr::distinct(symbol, .keep_all = TRUE)

manual_map <- data.frame(
  symbol = c(
    "ATML1", "MYB31",
    "CUT1", "CER6", "CER10", "PAS2", "ECR", "HCD1", "FDH",
    "WUS", "STM", "CLV3", "CUC1", "CUC2", "WOX11", "WOX5",
    "PLT1", "PLT2", "PLT3", "PLT5", "PLT7",
    "KCS1", "KCS2", "KCS6", "KCS10", "LACS1", "LACS2", "KCR1"
  ),
  tair_manual = c(
    "AT4G21750", "AT1G74650",
    "AT1G68530", "AT1G68530", "AT3G55360", "AT5G10480", "AT3G55360", "AT5G10480", "AT2G26250",
    "AT2G17950", "AT1G62360", "AT2G27250", "AT3G15170", "AT5G53950", "AT3G03660", "AT3G11260",
    "AT3G20840", "AT1G51190", "AT5G10510", "AT5G57390", "AT5G65510",
    "AT1G01120", "AT1G04220", "AT1G68530", "AT2G26250", "AT2G47240", "AT1G49430", "AT1G67730"
  ),
  stringsAsFactors = FALSE
)

write.csv(candidate_panel,
          file.path(out_tab, "v3_1b_posthoc_candidate_gene_panel.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 3. Map candidate SYMBOLs to TAIR
# ------------------------------------------------------------------
symbol_to_tair <- function(symbols) {
  AnnotationDbi::mapIds(
    x = org.At.tair.db,
    keys = symbols,
    keytype = "SYMBOL",
    column = "TAIR",
    multiVals = "first"
  )
}

mapped_tair <- symbol_to_tair(candidate_panel$symbol)

map_df <- data.frame(
  symbol = names(mapped_tair),
  tair = unname(mapped_tair),
  stringsAsFactors = FALSE
)

candidate_map <- candidate_panel |>
  dplyr::left_join(map_df, by = "symbol") |>
  dplyr::left_join(manual_map, by = "symbol") |>
  dplyr::mutate(
    tair_final = dplyr::if_else(!is.na(tair), tair, tair_manual)
  )

write.csv(candidate_map,
          file.path(out_tab, "v3_1b_posthoc_candidate_gene_mapping.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 4. Map candidate genes to unbiased modules
# ------------------------------------------------------------------
candidate_hits <- candidate_map |>
  dplyr::left_join(
    modules_annotated |>
      dplyr::select(gene, module, dynamic_range, SYMBOL, GENENAME),
    by = c("tair_final" = "gene")
  ) |>
  dplyr::mutate(
    found_in_unbiased_module = !is.na(module)
  ) |>
  dplyr::arrange(category, module, symbol)

write.csv(candidate_hits,
          file.path(out_tab, "v3_1b_candidate_gene_hits_in_unbiased_modules.csv"),
          row.names = FALSE)

candidate_hits_found <- candidate_hits |>
  dplyr::filter(found_in_unbiased_module)

write.csv(candidate_hits_found,
          file.path(out_tab, "v3_1b_candidate_gene_hits_found_only.csv"),
          row.names = FALSE)

candidate_missing <- candidate_hits |>
  dplyr::filter(!found_in_unbiased_module)

write.csv(candidate_missing,
          file.path(out_tab, "v3_1b_candidate_genes_not_in_unbiased_modules.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 5. Category summary by module
# ------------------------------------------------------------------
module_category_summary <- candidate_hits_found |>
  dplyr::group_by(module, category) |>
  dplyr::summarise(
    n_hits = dplyr::n(),
    symbols = paste(unique(symbol), collapse = ";"),
    tair_ids = paste(unique(tair_final), collapse = ";"),
    .groups = "drop"
  ) |>
  dplyr::arrange(module, desc(n_hits))

write.csv(module_category_summary,
          file.path(out_tab, "v3_1b_candidate_category_hits_by_module.csv"),
          row.names = FALSE)

module_category_wide <- module_category_summary |>
  dplyr::select(module, category, n_hits) |>
  tidyr::pivot_wider(names_from = category, values_from = n_hits, values_fill = 0)

write.csv(module_category_wide,
          file.path(out_tab, "v3_1b_candidate_category_hits_by_module_wide.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 6. Add module context
# ------------------------------------------------------------------
if (file.exists(module_profile_file)) {
  module_profile <- read.csv(module_profile_file, stringsAsFactors = FALSE)
  module_peak <- module_profile |>
    dplyr::group_by(module) |>
    dplyr::slice_max(order_by = mean_zscore, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::rename(peak_local_cluster = local_module_cluster,
                  peak_mean_zscore = mean_zscore)

  write.csv(module_peak,
            file.path(out_tab, "v3_1b_module_peak_local_cluster.csv"),
            row.names = FALSE)
}

if (file.exists(module_global_score_file)) {
  module_global <- read.csv(module_global_score_file, stringsAsFactors = FALSE)
  module_global_peak <- module_global |>
    dplyr::group_by(module) |>
    dplyr::slice_max(order_by = mean_score, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::rename(peak_global_cluster = global_cluster,
                  peak_global_cluster_score = mean_score)

  write.csv(module_global_peak,
            file.path(out_tab, "v3_1b_module_peak_global_cluster.csv"),
            row.names = FALSE)
}

if (file.exists(module_founder_score_file)) {
  module_founder <- read.csv(module_founder_score_file, stringsAsFactors = FALSE)

  module_founder_delta <- module_founder |>
    tidyr::pivot_wider(names_from = founder_high_switch_positive, values_from = mean_score)

  # Robustly handle column names TRUE/FALSE.
  if ("TRUE" %in% colnames(module_founder_delta) && "FALSE" %in% colnames(module_founder_delta)) {
    module_founder_delta <- module_founder_delta |>
      dplyr::rename(founder_false = `FALSE`, founder_true = `TRUE`) |>
      dplyr::mutate(founder_high_delta = founder_true - founder_false)
  }

  write.csv(module_founder_delta,
            file.path(out_tab, "v3_1b_module_founder_high_delta.csv"),
            row.names = FALSE)
}

if (file.exists(module_cl10_score_file)) {
  module_cl10 <- read.csv(module_cl10_score_file, stringsAsFactors = FALSE)

  module_cl10_peak <- module_cl10 |>
    dplyr::group_by(module) |>
    dplyr::slice_max(order_by = mean_score, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::rename(peak_cl10_subcluster = cl10_subcluster,
                  peak_cl10_subcluster_score = mean_score)

  write.csv(module_cl10_peak,
            file.path(out_tab, "v3_1b_module_peak_cl10_subcluster.csv"),
            row.names = FALSE)
}

# Compact table
compact <- module_category_summary |>
  dplyr::group_by(module) |>
  dplyr::summarise(
    candidate_categories = paste(category, collapse = " | "),
    candidate_symbols = paste(symbols, collapse = " | "),
    .groups = "drop"
  )

if (exists("module_peak")) {
  compact <- compact |> dplyr::left_join(module_peak, by = "module")
}
if (exists("module_global_peak")) {
  compact <- compact |> dplyr::left_join(module_global_peak, by = "module")
}
if (exists("module_cl10_peak")) {
  compact <- compact |> dplyr::left_join(module_cl10_peak, by = "module")
}
if (exists("module_founder_delta") && "founder_high_delta" %in% colnames(module_founder_delta)) {
  compact <- compact |>
    dplyr::left_join(module_founder_delta |> dplyr::select(module, founder_high_delta), by = "module")
}

write.csv(compact,
          file.path(out_tab, "v3_1b_compact_posthoc_module_interpretation.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 7. Figures
# ------------------------------------------------------------------
if (nrow(module_category_wide) > 0) {
  mat <- as.data.frame(module_category_wide)
  rownames(mat) <- mat$module
  mat$module <- NULL
  mat <- as.matrix(mat)

  pdf(file.path(out_fig, "v3_1b_candidate_category_hits_by_module_heatmap.pdf"),
      width = 10, height = 6)
  pheatmap(
    mat,
    cluster_rows = FALSE,
    cluster_cols = TRUE,
    display_numbers = TRUE,
    main = "Post-hoc candidate-category hits in unbiased modules"
  )
  dev.off()
}

if (nrow(module_category_summary) > 0) {
  p_bar <- ggplot(module_category_summary,
                  aes(x = module, y = n_hits, fill = category)) +
    geom_col(position = "stack") +
    theme_bw(base_size = 12) +
    labs(title = "Post-hoc candidate gene categories across unbiased modules",
         subtitle = "Candidates were not used for module discovery",
         x = "Unbiased module",
         y = "Number of candidate hits",
         fill = "Candidate category") +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  ggsave(file.path(out_fig, "v3_1b_candidate_category_hits_by_module_barplot.pdf"),
         p_bar, width = 11, height = 5)
}

message("Done.")
message("Main outputs:")
message("  outputs/tables/v3_1b_candidate_gene_hits_in_unbiased_modules.csv")
message("  outputs/tables/v3_1b_candidate_category_hits_by_module.csv")
message("  outputs/tables/v3_1b_compact_posthoc_module_interpretation.csv")
message("  outputs/tables/v3_1b_module_founder_high_delta.csv")
message("  outputs/tables/v3_1b_module_peak_cl10_subcluster.csv")
message("Figures:")
message("  outputs/figures/v3_1b_candidate_category_hits_by_module_heatmap.pdf")
message("  outputs/figures/v3_1b_candidate_category_hits_by_module_barplot.pdf")
