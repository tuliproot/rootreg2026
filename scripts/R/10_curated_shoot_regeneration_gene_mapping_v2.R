#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(AnnotationDbi)
  library(org.At.tair.db)
})

input_rds <- "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"
out_tab <- "outputs/tables"
out_fig <- "outputs/figures"

dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

message("Reading object: ", input_rds)
obj <- readRDS(input_rds)

DefaultAssay(obj) <- "SCT"
Idents(obj) <- "seurat_clusters"

# ------------------------------------------------------------------
# 1. Curated de novo shoot regeneration regulator list
#    ATML1 and MYB31 deliberately excluded.
# ------------------------------------------------------------------
regen_genes <- data.frame(
  symbol = c(
    # Positive regulators
    "WUS", "CLV3",
    "ARR12", "ARR1", "ARR10",
    "ESR1", "DRN",
    "PLT1", "PLT2", "PLT3", "PLT5", "PLT7",
    "CUC1", "CUC2", "STM",

    # Negative regulators
    "WOX13",
    "TCP3", "TCP4",
    "ARR16", "ARR5", "ARR7",
    "ATXR2", "HEN1",

    # Epigenetic/chromatin regulators
    "MET1", "SUVH4", "KYP", "JMJ14", "HAC1"
  ),
  category = c(
    rep("positive", 15),
    rep("negative", 8),
    rep("epigenetic_chromatin", 5)
  ),
  role = c(
    "core SAM regulator",
    "WUS target / SAM marker",
    "type-B ARR; cytokinin-to-WUS activation",
    "type-B ARR cytokinin response",
    "type-B ARR cytokinin response",
    "AP2/ERF; shoot organogenesis",
    "ESR1 alias / AP2-domain regulator",
    "regeneration competence",
    "regeneration competence",
    "regeneration competence",
    "regeneration competence",
    "regeneration competence",
    "shoot boundary / organogenesis",
    "shoot boundary / organogenesis",
    "shoot meristem identity",
    "negative WOX regulator of SAM fate",
    "CIN-like TCP; represses regeneration",
    "CIN-like TCP; represses regeneration",
    "type-A ARR; negative cytokinin response",
    "type-A ARR; negative cytokinin response",
    "type-A ARR; negative cytokinin response",
    "H3K36 methyltransferase; restrains WUS onset",
    "small RNA methyltransferase; TCP/miR319 axis",
    "DNA methyltransferase",
    "H3K9 methyltransferase / KYP alias",
    "SUVH4 alias / H3K9 methyltransferase",
    "H3K4 demethylase",
    "histone acetyltransferase"
  ),
  stringsAsFactors = FALSE
) %>%
  distinct(symbol, .keep_all = TRUE)

# Manual aliases / TAIR fallback for commonly problematic symbols.
manual_map <- data.frame(
  symbol = c(
    "WUS", "CLV3", "ARR12", "ARR1", "ARR10",
    "ESR1", "DRN",
    "PLT1", "PLT2", "PLT3", "PLT5", "PLT7",
    "CUC1", "CUC2", "STM",
    "WOX13", "TCP3", "TCP4",
    "ARR16", "ARR5", "ARR7",
    "ATXR2", "HEN1",
    "MET1", "SUVH4", "KYP", "JMJ14", "HAC1"
  ),
  tair_manual = c(
    "AT2G17950", "AT2G27250", "AT2G25180", "AT3G16857", "AT4G31920",
    "AT1G12980", "AT1G12980",
    "AT3G20840", "AT1G51190", "AT5G10510", "AT5G57390", "AT5G65510",
    "AT3G15170", "AT5G53950", "AT1G62360",
    "AT4G35550", "AT1G53230", "AT3G15030",
    "AT2G40670", "AT3G48100", "AT1G19050",
    "AT4G15180", "AT4G20910",
    "AT5G49160", "AT5G13960", "AT5G13960", "AT4G20400", "AT1G79000"
  ),
  stringsAsFactors = FALSE
)

write.csv(regen_genes,
          file.path(out_tab, "v2_2_curated_shoot_regeneration_gene_list.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 2. Robust SYMBOL to TAIR mapping
# ------------------------------------------------------------------
map_df <- tryCatch({
  AnnotationDbi::select(
    org.At.tair.db,
    keys = unique(regen_genes$symbol),
    keytype = "SYMBOL",
    columns = c("TAIR", "SYMBOL", "GENENAME")
  )
}, error = function(e) {
  message("AnnotationDbi mapping failed; using manual fallback only.")
  data.frame()
})

# Standardize mapping table if present.
if (nrow(map_df) > 0) {
  cn <- colnames(map_df)
  symbol_col <- if ("SYMBOL" %in% cn) "SYMBOL" else if ("symbol" %in% cn) "symbol" else NA
  tair_col <- if ("TAIR" %in% cn) "TAIR" else if ("tair" %in% cn) "tair" else NA
  genename_col <- if ("GENENAME" %in% cn) "GENENAME" else if ("genename" %in% cn) "genename" else NA

  if (!is.na(symbol_col) && !is.na(tair_col)) {
    map_std <- data.frame(
      symbol = map_df[[symbol_col]],
      tair = map_df[[tair_col]],
      genename = if (!is.na(genename_col)) map_df[[genename_col]] else NA_character_,
      stringsAsFactors = FALSE
    ) %>%
      filter(!is.na(symbol), !is.na(tair)) %>%
      distinct(symbol, tair, .keep_all = TRUE)
  } else {
    map_std <- data.frame(symbol=character(), tair=character(), genename=character())
  }
} else {
  map_std <- data.frame(symbol=character(), tair=character(), genename=character())
}

# Combine database mapping with manual mapping.
gene_table <- regen_genes %>%
  left_join(map_std, by = "symbol") %>%
  left_join(manual_map, by = "symbol") %>%
  mutate(
    tair_final = ifelse(!is.na(tair), tair, tair_manual)
  )

features <- rownames(obj)

gene_table <- gene_table %>%
  mutate(
    available_by_symbol = symbol %in% features,
    available_by_tair = tair_final %in% features,
    feature_used = case_when(
      available_by_symbol ~ symbol,
      available_by_tair ~ tair_final,
      TRUE ~ NA_character_
    ),
    available = !is.na(feature_used)
  )

write.csv(gene_table,
          file.path(out_tab, "v2_2_curated_regeneration_gene_mapping.csv"),
          row.names = FALSE)

available_genes <- gene_table %>%
  filter(available) %>%
  distinct(symbol, category, role, feature_used, .keep_all = TRUE)

missing_genes <- gene_table %>%
  filter(!available) %>%
  distinct(symbol, category, role, tair_final)

write.csv(available_genes,
          file.path(out_tab, "v2_2_curated_regeneration_genes_available.csv"),
          row.names = FALSE)

write.csv(missing_genes,
          file.path(out_tab, "v2_2_curated_regeneration_genes_missing.csv"),
          row.names = FALSE)

message("Available curated genes: ", nrow(available_genes))
message("Missing curated genes: ", nrow(missing_genes))

# ------------------------------------------------------------------
# 3. Expression across candidate backbone
# ------------------------------------------------------------------
backbone_clusters <- c("4", "0", "3", "2", "1", "5")
obj_backbone <- subset(obj, idents = backbone_clusters)
Idents(obj_backbone) <- "seurat_clusters"

features_use <- unique(available_genes$feature_used)

if (length(features_use) == 0) {
  stop("No curated regeneration genes found in object features. Check gene naming.")
}

avg <- AverageExpression(
  obj_backbone,
  assays = "SCT",
  features = features_use,
  group.by = "seurat_clusters",
  slot = "data",
  return.seurat = FALSE
)$SCT

colnames(avg) <- gsub("^g", "", colnames(avg))
avg <- avg[, backbone_clusters[backbone_clusters %in% colnames(avg)], drop = FALSE]
colnames(avg) <- paste0("cl", colnames(avg))

feature_to_symbol <- available_genes %>%
  select(feature_used, symbol, category, role) %>%
  distinct()

avg_df <- as.data.frame(avg)
avg_df$feature_used <- rownames(avg_df)
avg_df <- avg_df %>%
  left_join(feature_to_symbol, by = "feature_used") %>%
  relocate(symbol, category, role, feature_used)

write.csv(avg_df,
          file.path(out_tab, "v2_2_curated_regeneration_gene_expression_backbone.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------
# 4. DotPlot and heatmap
# ------------------------------------------------------------------
pdf(file.path(out_fig, "v2_2_curated_regeneration_gene_dotplot_backbone.pdf"),
    width = max(9, length(features_use) * 0.35), height = 5.5)
print(
  DotPlot(obj_backbone, features = features_use, group.by = "seurat_clusters") +
    RotatedAxis() +
    ggtitle("Curated de novo shoot regeneration regulators across backbone",
            subtitle = "ATML1 and MYB31 deliberately excluded")
)
dev.off()

mat <- as.matrix(avg)
mat_z <- t(scale(t(mat)))
mat_z[is.na(mat_z)] <- 0

symbol_labels <- feature_to_symbol$symbol[match(rownames(mat_z), feature_to_symbol$feature_used)]
rownames(mat_z) <- ifelse(is.na(symbol_labels), rownames(mat_z), symbol_labels)

row_anno <- feature_to_symbol %>%
  filter(feature_used %in% rownames(avg)) %>%
  distinct(feature_used, symbol, category)

rownames(row_anno) <- row_anno$symbol
row_anno <- row_anno[rownames(mat_z), "category", drop = FALSE]

pdf(file.path(out_fig, "v2_2_curated_regeneration_gene_heatmap_backbone.pdf"),
    width = 6.5, height = max(6, length(features_use) * 0.25))
pheatmap(
  mat_z,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_row = row_anno,
  main = "Curated regeneration regulators along candidate backbone"
)
dev.off()

# ------------------------------------------------------------------
# 5. Category-level score along backbone
# ------------------------------------------------------------------
expr_long <- avg_df %>%
  pivot_longer(cols = starts_with("cl"), names_to = "cluster", values_to = "expression")

category_score <- expr_long %>%
  group_by(category, cluster) %>%
  summarise(mean_expression = mean(expression, na.rm = TRUE), .groups = "drop")

write.csv(category_score,
          file.path(out_tab, "v2_2_curated_regeneration_category_score_backbone.csv"),
          row.names = FALSE)

p_cat <- ggplot(category_score, aes(x = factor(cluster, levels = paste0("cl", backbone_clusters)),
                                    y = mean_expression,
                                    group = category,
                                    color = category)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  theme_bw(base_size = 12) +
  labs(title = "Curated regeneration regulator categories across backbone",
       x = "Backbone cluster",
       y = "Mean SCT expression")

ggsave(file.path(out_fig, "v2_2_curated_regeneration_category_score_backbone.pdf"),
       p_cat, width = 8, height = 5)

message("Done.")
message("Main outputs:")
message("  outputs/tables/v2_2_curated_shoot_regeneration_gene_list.csv")
message("  outputs/tables/v2_2_curated_regeneration_gene_mapping.csv")
message("  outputs/tables/v2_2_curated_regeneration_gene_expression_backbone.csv")
message("  outputs/figures/v2_2_curated_regeneration_gene_dotplot_backbone.pdf")
message("  outputs/figures/v2_2_curated_regeneration_gene_heatmap_backbone.pdf")
