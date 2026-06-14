#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
})

infile <- "outputs/tables/cluster_timepoint_proportion_wide.csv"
out_tab <- "outputs/tables"
out_fig <- "outputs/figures"

dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

df <- read.csv(infile, check.names = FALSE)
cluster_col <- "seurat_clusters"
time_cols <- setdiff(colnames(df), cluster_col)

# Ensure expected order if present
expected_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
time_cols <- expected_order[expected_order %in% time_cols]

mat <- as.matrix(df[, time_cols])
rownames(mat) <- paste0("cl", df[[cluster_col]])

# -----------------------------
# 1. Classify temporal pattern
# -----------------------------
classify_cluster <- function(x, time_cols) {
  peak_i <- which.max(x)
  peak_tp <- time_cols[peak_i]
  peak_val <- max(x)
  early_val <- x[1]
  late_val <- x[length(x)]
  mid_max <- if (length(x) > 2) max(x[2:(length(x)-1)]) else peak_val

  # Fold changes with pseudocount
  pc <- 1e-6
  late_vs_early <- (late_val + pc) / (early_val + pc)
  early_vs_late <- (early_val + pc) / (late_val + pc)

  if (peak_i == 1 && early_vs_late >= 3) {
    return("early_enriched")
  } else if (peak_i == length(x) && late_vs_early >= 3) {
    return("late_enriched")
  } else if (peak_i > 1 && peak_i < length(x) && peak_val >= 0.05 && peak_val >= 3 * max(early_val, late_val, pc)) {
    return("transient_peak")
  } else if (max(x) - min(x) < 0.03) {
    return("stable_low_dynamic")
  } else if (early_val > late_val && early_vs_late >= 2) {
    return("decreasing")
  } else if (late_val > early_val && late_vs_early >= 2) {
    return("increasing")
  } else {
    return("complex")
  }
}

pattern <- apply(mat, 1, classify_cluster, time_cols = time_cols)
peak_tp <- time_cols[apply(mat, 1, which.max)]
peak_prop <- apply(mat, 1, max)
early_prop <- mat[, 1]
late_prop <- mat[, ncol(mat)]
dynamic_range <- apply(mat, 1, max) - apply(mat, 1, min)

summary_df <- data.frame(
  cluster = rownames(mat),
  seurat_cluster = df[[cluster_col]],
  pattern = pattern,
  peak_timepoint = peak_tp,
  peak_proportion = peak_prop,
  D4_proportion = early_prop,
  D16_proportion = late_prop,
  dynamic_range = dynamic_range,
  stringsAsFactors = FALSE
)

summary_df <- summary_df %>%
  arrange(factor(pattern, levels = c("early_enriched", "decreasing", "transient_peak",
                                     "increasing", "late_enriched", "stable_low_dynamic", "complex")),
          peak_timepoint, desc(peak_proportion))

write.csv(summary_df,
          file.path(out_tab, "dynamic_cluster_classification.csv"),
          row.names = FALSE)

# -----------------------------
# 2. Long table with classification
# -----------------------------
long_df <- df %>%
  pivot_longer(cols = all_of(time_cols), names_to = "timepoint", values_to = "proportion") %>%
  mutate(cluster = paste0("cl", seurat_clusters)) %>%
  left_join(summary_df[, c("cluster", "pattern", "peak_timepoint")], by = "cluster")

write.csv(long_df,
          file.path(out_tab, "dynamic_cluster_long.csv"),
          row.names = FALSE)

# -----------------------------
# 3. Heatmap ordered by peak time
# -----------------------------
mat_z <- t(scale(t(mat)))
mat_z[is.na(mat_z)] <- 0

order_df <- summary_df %>%
  mutate(peak_timepoint = factor(peak_timepoint, levels = time_cols)) %>%
  arrange(peak_timepoint, pattern, desc(peak_proportion))

mat_z_ordered <- mat_z[order_df$cluster, , drop = FALSE]

pdf(file.path(out_fig, "dynamic_cluster_heatmap_zscore.pdf"), width = 7, height = 10)
pheatmap(mat_z_ordered,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "Dynamic cluster patterns across timepoints",
         fontsize_row = 8)
dev.off()

# -----------------------------
# 4. Line plot by cluster
# -----------------------------
p1 <- ggplot(long_df, aes(x = timepoint, y = proportion, group = cluster, color = pattern)) +
  geom_line(linewidth = 0.8, alpha = 0.9) +
  geom_point(size = 1.8) +
  facet_wrap(~pattern, scales = "free_y") +
  theme_bw(base_size = 12) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(title = "Unbiased dynamic cluster classification",
       x = "Timepoint",
       y = "Cluster proportion",
       color = "Pattern") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(file.path(out_fig, "dynamic_cluster_classification_lineplot.pdf"),
       p1, width = 12, height = 8)

# -----------------------------
# 5. Peak-time ordered dot plot
# -----------------------------
p2 <- ggplot(long_df, aes(x = timepoint, y = reorder(cluster, proportion, max), size = proportion, color = proportion)) +
  geom_point() +
  facet_grid(pattern ~ ., scales = "free_y", space = "free_y") +
  theme_bw(base_size = 11) +
  scale_size_continuous(range = c(0.5, 6), labels = scales::percent_format()) +
  labs(title = "Cluster proportion dot plot across time",
       x = "Timepoint", y = "Cluster", size = "Proportion", color = "Proportion") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(file.path(out_fig, "dynamic_cluster_proportion_dotplot.pdf"),
       p2, width = 9, height = 10)

message("Done.")
message("Main output: outputs/tables/dynamic_cluster_classification.csv")
message("Figures:")
message("  outputs/figures/dynamic_cluster_heatmap_zscore.pdf")
message("  outputs/figures/dynamic_cluster_classification_lineplot.pdf")
message("  outputs/figures/dynamic_cluster_proportion_dotplot.pdf")
