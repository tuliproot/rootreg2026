#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
})

top_file <- "outputs/tables/v1_5_module_top50_genes.csv"
all_file <- "outputs/tables/v1_5_module_top_genes_all.csv"

out_tab <- "outputs/tables"
out_fig <- "outputs/figures"
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

message("Reading: ", top_file)
top50 <- read.csv(top_file, stringsAsFactors = FALSE)
all_genes <- read.csv(all_file, stringsAsFactors = FALSE)

# -----------------------------
# 1. Simple gene-category flags
# -----------------------------

# Organelle genes in Arabidopsis often start with ATCG (chloroplast) or ATMG (mitochondrial).
annotate_gene <- function(gene) {
  gene_upper <- toupper(gene)

  is_chloroplast <- grepl("^ATCG", gene_upper)
  is_mitochondrial <- grepl("^ATMG", gene_upper)

  # broad candidate keyword patterns; this is only for annotation support, not analysis.
  is_cell_cycle <- grepl("CYCB|CYCA|CYCD|CDKB|CDKA|MCM|PCNA|CDC|HISTONE|HTR|HTA|HTB|BUB|MAD|KNOLLE", gene_upper)
  is_auxin <- grepl("IAA|ARF|YUC|TAA|AUX|PIN|LAX|GH3|SAUR", gene_upper)
  is_cytokinin <- grepl("ARR|AHK|AHP|LOG|CKX|IPT", gene_upper)
  is_meristem_shoot <- grepl("WUS|STM|CLV|CUC|ATML|REV|KAN|PHB|PHV|HD.ZIP|HDZIP|WOX", gene_upper)
  is_root_regen <- grepl("WOX5|PLT|SCR|SHR|RGF|LBD|ERF|NAC", gene_upper)
  is_cell_wall <- grepl("EXP|XTH|CESA|CSL|PME|PMEI|AGP|EXT|LTP|COBL|GLYCO|PECTIN", gene_upper)
  is_stress <- grepl("HSP|GST|WRKY|NAC|ERF|JAZ|MYC|ZAT|APX|CAT|PRX|PEROX|RD|DREB", gene_upper)

  cats <- c()
  if (is_chloroplast) cats <- c(cats, "chloroplast")
  if (is_mitochondrial) cats <- c(cats, "mitochondrial")
  if (is_cell_cycle) cats <- c(cats, "cell_cycle")
  if (is_auxin) cats <- c(cats, "auxin")
  if (is_cytokinin) cats <- c(cats, "cytokinin")
  if (is_meristem_shoot) cats <- c(cats, "shoot_meristem_candidate")
  if (is_root_regen) cats <- c(cats, "root_regeneration_candidate")
  if (is_cell_wall) cats <- c(cats, "cell_wall")
  if (is_stress) cats <- c(cats, "stress")

  if (length(cats) == 0) cats <- "unclassified"
  paste(cats, collapse = ";")
}

top50$annotation_flags <- sapply(top50$gene, annotate_gene)
all_genes$annotation_flags <- sapply(all_genes$gene, annotate_gene)

write.csv(top50, file.path(out_tab, "v1_6_module_top50_genes_annotated.csv"), row.names = FALSE)
write.csv(all_genes, file.path(out_tab, "v1_6_module_all_genes_annotated.csv"), row.names = FALSE)

# -----------------------------
# 2. Category enrichment-like summary
# -----------------------------
flag_long <- top50 %>%
  select(module, gene, annotation_flags, peak_state, peak_score) %>%
  separate_rows(annotation_flags, sep = ";") %>%
  group_by(module, annotation_flags) %>%
  summarise(n_genes = n(), genes = paste(gene, collapse = ";"), .groups = "drop") %>%
  arrange(module, desc(n_genes))

write.csv(flag_long,
          file.path(out_tab, "v1_6_module_annotation_flag_summary.csv"),
          row.names = FALSE)

# wide summary
flag_wide <- flag_long %>%
  select(module, annotation_flags, n_genes) %>%
  pivot_wider(names_from = annotation_flags, values_from = n_genes, values_fill = 0)

write.csv(flag_wide,
          file.path(out_tab, "v1_6_module_annotation_flag_wide.csv"),
          row.names = FALSE)

# -----------------------------
# 3. Top gene compact report
# -----------------------------
compact <- top50 %>%
  group_by(module, peak_state) %>%
  summarise(
    top10_genes = paste(head(gene, 10), collapse = ", "),
    top10_flags = paste(unique(unlist(strsplit(paste(head(annotation_flags, 10), collapse = ";"), ";"))), collapse = ";"),
    .groups = "drop"
  )

write.csv(compact,
          file.path(out_tab, "v1_6_module_compact_annotation_report.csv"),
          row.names = FALSE)

# -----------------------------
# 4. Heatmap of annotation flags
# -----------------------------
flag_matrix <- as.data.frame(flag_wide)
rownames(flag_matrix) <- flag_matrix$module
flag_matrix$module <- NULL
flag_matrix <- as.matrix(flag_matrix)

pdf(file.path(out_fig, "v1_6_module_annotation_flag_heatmap.pdf"), width = 8, height = 5)
pheatmap(flag_matrix,
         cluster_rows = FALSE,
         cluster_cols = TRUE,
         main = "Top50 gene annotation flags per module",
         display_numbers = TRUE)
dev.off()

# -----------------------------
# 5. Bar plot
# -----------------------------
p <- flag_long %>%
  filter(annotation_flags != "unclassified") %>%
  ggplot(aes(x = module, y = n_genes, fill = annotation_flags)) +
  geom_col(position = "stack") +
  theme_bw(base_size = 12) +
  labs(title = "Preliminary module annotation using gene-name flags",
       subtitle = "Supportive annotation only; no marker genes used for discovery",
       x = "Module", y = "Number of top50 genes", fill = "Flag")

ggsave(file.path(out_fig, "v1_6_module_annotation_flag_barplot.pdf"), p, width = 9, height = 5)

message("Done.")
message("Main outputs:")
message("  outputs/tables/v1_6_module_compact_annotation_report.csv")
message("  outputs/tables/v1_6_module_annotation_flag_summary.csv")
message("  outputs/tables/v1_6_module_top50_genes_annotated.csv")
message("Figures:")
message("  outputs/figures/v1_6_module_annotation_flag_heatmap.pdf")
message("  outputs/figures/v1_6_module_annotation_flag_barplot.pdf")
