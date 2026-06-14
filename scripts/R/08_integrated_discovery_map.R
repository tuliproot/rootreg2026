#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

out_tab <- "outputs/tables"
out_fig <- "outputs/figures"
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

dominant_file <- file.path(out_tab, "dominant_cluster_by_timepoint.csv")
module_summary_file <- file.path(out_tab, "v1_5_module_summary.csv")
go_bp_file <- file.path(out_tab, "v1_7_GO_BP_all_modules.csv")

dominant <- read.csv(dominant_file, stringsAsFactors = FALSE)
module_summary <- read.csv(module_summary_file, stringsAsFactors = FALSE)
go_bp <- read.csv(go_bp_file, stringsAsFactors = FALSE)

# Manual program names based on V1.7 GO interpretation.
program_names <- data.frame(
  module = c("M5", "M6", "M3", "M4", "M2", "M1"),
  program_name = c(
    "Callus proliferation",
    "Epigenetic reprogramming",
    "Redox and metabolic transition",
    "Photosynthetic priming",
    "Developmental commitment",
    "Shoot maturation / photosynthetic"
  ),
  interpretation = c(
    "Ribosome biogenesis, rRNA processing, DNA replication and chromosome organization",
    "Chromatin remodeling, chromatin organization, RNA splicing and epigenetic regulation",
    "ROS regulation, hydrogen peroxide metabolism, sulfur response and cysteine biosynthesis",
    "High-light response, photosynthesis initiation, amino acid and indole metabolism",
    "Oxygen response, hypoxia response, protein import and GA catabolism",
    "Photosynthesis, light reaction, electron transport and energy metabolism"
  ),
  stringsAsFactors = FALSE
)

# Extract top GO terms per module.
go_top <- go_bp %>%
  group_by(module) %>%
  arrange(p.adjust, .by_group = TRUE) %>%
  slice_head(n = 5) %>%
  summarise(
    top_GO_terms = paste(Description, collapse = " | "),
    .groups = "drop"
  )

module_anno <- module_summary %>%
  left_join(program_names, by = "module") %>%
  left_join(go_top, by = "module")

# Link modules to dominant states by peak_state.
module_anno$peak_state <- as.character(module_anno$peak_state)

dominant2 <- dominant %>%
  mutate(cluster = as.character(cluster)) %>%
  select(peak_timepoint, cluster, peak_proportion, pattern)

integrated <- module_anno %>%
  left_join(dominant2, by = c("peak_state" = "cluster")) %>%
  arrange(match(peak_state, c("cl4", "cl0", "cl3", "cl2", "cl1", "cl5")))

# Some modules peak in same state; keep order manually.
integrated$stage_order <- match(integrated$module, c("M5", "M6", "M3", "M4", "M2", "M1"))
integrated <- integrated %>% arrange(stage_order)

write.csv(integrated,
          file.path(out_tab, "v1_8_integrated_discovery_map.csv"),
          row.names = FALSE)

# -----------------------------
# Plot 1: Program timeline
# -----------------------------
integrated$label <- paste0(
  integrated$module, "\n",
  integrated$program_name, "\n",
  integrated$peak_state
)

p_timeline <- ggplot(integrated, aes(x = stage_order, y = 1)) +
  geom_segment(aes(x = min(stage_order), xend = max(stage_order), y = 1, yend = 1),
               linewidth = 0.7, color = "grey60") +
  geom_point(aes(size = mean_peak_zscore, fill = program_name),
             shape = 21, color = "black", alpha = 0.95) +
  geom_text(aes(label = label), vjust = -1.1, size = 3.2) +
  scale_x_continuous(breaks = integrated$stage_order,
                     labels = integrated$peak_state,
                     limits = c(0.5, max(integrated$stage_order) + 0.5)) +
  theme_bw(base_size = 12) +
  theme(
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "none",
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(title = "Unbiased discovery map of de novo shoot regeneration",
       subtitle = "Cluster → module → GO-derived program name",
       x = "Candidate backbone state",
       size = "Mean peak z-score")

ggsave(file.path(out_fig, "v1_8_integrated_program_timeline.pdf"),
       p_timeline, width = 12, height = 4.5)

# -----------------------------
# Plot 2: GO term compact text figure
# -----------------------------
plot_df <- integrated %>%
  mutate(
    program_label = paste0(module, " | ", peak_state, " | ", program_name),
    top_GO_terms_wrapped = gsub(" \\| ", "\n", top_GO_terms)
  )

p_go <- ggplot(plot_df, aes(x = 1, y = reorder(program_label, -stage_order))) +
  geom_text(aes(label = top_GO_terms_wrapped), hjust = 0, size = 3) +
  xlim(1, 5) +
  theme_void(base_size = 11) +
  labs(title = "Top GO Biological Process terms per module")

ggsave(file.path(out_fig, "v1_8_GO_terms_by_program.pdf"),
       p_go, width = 11, height = 7)

# -----------------------------
# Plot 3: Program summary table-like PDF
# -----------------------------
summary_text <- integrated %>%
  transmute(
    Stage = stage_order,
    Cluster = peak_state,
    Module = module,
    Program = program_name,
    Interpretation = interpretation
  )

write.csv(summary_text,
          file.path(out_tab, "v1_8_program_naming_summary.csv"),
          row.names = FALSE)

message("Done.")
message("Main outputs:")
message("  outputs/tables/v1_8_integrated_discovery_map.csv")
message("  outputs/tables/v1_8_program_naming_summary.csv")
message("Figures:")
message("  outputs/figures/v1_8_integrated_program_timeline.pdf")
message("  outputs/figures/v1_8_GO_terms_by_program.pdf")
