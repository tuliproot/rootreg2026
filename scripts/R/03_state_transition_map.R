#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(igraph)
})

input_rds <- "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds"
dynamic_csv <- "outputs/tables/dynamic_cluster_classification.csv"

out_tab <- "outputs/tables"
out_fig <- "outputs/figures"
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

message("Reading object: ", input_rds)
obj <- readRDS(input_rds)

if (!"timepoint" %in% colnames(obj@meta.data)) {
  obj$timepoint <- obj@meta.data$origin
}

time_order <- c("D4-root", "D6-root", "D8-root", "D10-root", "D14-root", "D16-root")
obj$timepoint <- factor(obj$timepoint, levels = time_order[time_order %in% unique(obj$timepoint)])

dyn <- read.csv(dynamic_csv, stringsAsFactors = FALSE)
dyn$cluster <- as.character(dyn$cluster)
dyn$seurat_cluster <- as.character(dyn$seurat_cluster)

# -----------------------------
# 1. Cluster centroid on UMAP
# -----------------------------
emb <- as.data.frame(Embeddings(obj, "umap"))
colnames(emb)[1:2] <- c("UMAP_1", "UMAP_2")
emb$cell <- rownames(emb)
emb$seurat_cluster <- as.character(obj$seurat_clusters)
emb$timepoint <- obj$timepoint

centroids <- emb %>%
  group_by(seurat_cluster) %>%
  summarise(
    UMAP_1 = median(UMAP_1),
    UMAP_2 = median(UMAP_2),
    n_cells = n(),
    .groups = "drop"
  ) %>%
  mutate(cluster = paste0("cl", seurat_cluster)) %>%
  left_join(dyn, by = c("cluster", "seurat_cluster"))

write.csv(centroids, file.path(out_tab, "cluster_umap_centroids.csv"), row.names = FALSE)

# -----------------------------
# 2. Distance between cluster centroids
# -----------------------------
dist_mat <- as.matrix(dist(centroids[, c("UMAP_1", "UMAP_2")]))
rownames(dist_mat) <- centroids$cluster
colnames(dist_mat) <- centroids$cluster

dist_df <- as.data.frame(as.table(dist_mat))
colnames(dist_df) <- c("source", "target", "umap_distance")
dist_df <- dist_df %>% filter(source != target)

write.csv(dist_df, file.path(out_tab, "cluster_umap_distance_matrix_long.csv"), row.names = FALSE)

# -----------------------------
# 3. Candidate temporal transitions
# -----------------------------
time_index <- setNames(seq_along(time_order), time_order)

centroids$peak_index <- time_index[centroids$peak_timepoint]

edges <- dist_df %>%
  left_join(centroids %>% select(source = cluster, source_peak = peak_timepoint,
                                 source_peak_index = peak_index, source_pattern = pattern,
                                 source_peak_prop = peak_proportion),
            by = "source") %>%
  left_join(centroids %>% select(target = cluster, target_peak = peak_timepoint,
                                 target_peak_index = peak_index, target_pattern = pattern,
                                 target_peak_prop = peak_proportion),
            by = "target") %>%
  mutate(
    temporal_step = target_peak_index - source_peak_index,
    candidate_transition = temporal_step == 1,
    transition_score = source_peak_prop * target_peak_prop / (umap_distance + 1e-6)
  ) %>%
  filter(candidate_transition) %>%
  arrange(desc(transition_score))

write.csv(edges, file.path(out_tab, "candidate_temporal_transitions.csv"), row.names = FALSE)

# Top transition per adjacent timepoint pair
top_edges <- edges %>%
  group_by(source_peak, target_peak) %>%
  slice_max(order_by = transition_score, n = 5, with_ties = FALSE) %>%
  ungroup()

write.csv(top_edges, file.path(out_tab, "top_candidate_transitions_by_timepair.csv"), row.names = FALSE)

# -----------------------------
# 4. Build main backbone using highest peak cluster per timepoint
# -----------------------------
dominant <- centroids %>%
  group_by(peak_timepoint) %>%
  slice_max(order_by = peak_proportion, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(peak_index)

write.csv(dominant, file.path(out_tab, "dominant_cluster_by_timepoint.csv"), row.names = FALSE)

backbone_edges <- data.frame()
if (nrow(dominant) >= 2) {
  for (i in 1:(nrow(dominant) - 1)) {
    source <- dominant$cluster[i]
    target <- dominant$cluster[i + 1]
    d <- dist_mat[source, target]
    backbone_edges <- rbind(backbone_edges, data.frame(
      source = source,
      target = target,
      source_time = dominant$peak_timepoint[i],
      target_time = dominant$peak_timepoint[i + 1],
      umap_distance = d,
      stringsAsFactors = FALSE
    ))
  }
}
write.csv(backbone_edges, file.path(out_tab, "dominant_backbone_transitions.csv"), row.names = FALSE)

# -----------------------------
# 5. Plot UMAP centroids + candidate arrows
# -----------------------------
p_base <- ggplot() +
  geom_point(data = emb %>% sample_n(min(20000, nrow(emb))),
             aes(x = UMAP_1, y = UMAP_2),
             color = "grey85", size = 0.15, alpha = 0.5) +
  geom_point(data = centroids,
             aes(x = UMAP_1, y = UMAP_2, size = peak_proportion, color = peak_timepoint),
             alpha = 0.95) +
  geom_text_repel(data = centroids,
                  aes(x = UMAP_1, y = UMAP_2, label = cluster),
                  size = 3, max.overlaps = 100) +
  theme_bw(base_size = 12) +
  labs(title = "Cluster UMAP centroids colored by peak timepoint",
       x = "UMAP 1", y = "UMAP 2",
       size = "Peak proportion",
       color = "Peak timepoint")

ggsave(file.path(out_fig, "v1_3_cluster_centroids_peak_timepoint.pdf"),
       p_base, width = 9, height = 7)

# Candidate arrows: top 30
arrow_edges <- top_edges %>% slice_max(order_by = transition_score, n = min(30, nrow(top_edges)))

arrow_plot_df <- arrow_edges %>%
  left_join(centroids %>% select(source = cluster, x = UMAP_1, y = UMAP_2), by = "source") %>%
  left_join(centroids %>% select(target = cluster, xend = UMAP_1, yend = UMAP_2), by = "target")

p_arrow <- ggplot() +
  geom_point(data = emb %>% sample_n(min(20000, nrow(emb))),
             aes(x = UMAP_1, y = UMAP_2),
             color = "grey88", size = 0.12, alpha = 0.45) +
  geom_segment(data = arrow_plot_df,
               aes(x = x, y = y, xend = xend, yend = yend, linewidth = transition_score),
               arrow = arrow(length = unit(0.18, "cm")),
               alpha = 0.55, color = "black") +
  geom_point(data = centroids,
             aes(x = UMAP_1, y = UMAP_2, size = peak_proportion, color = peak_timepoint),
             alpha = 0.95) +
  geom_text_repel(data = centroids,
                  aes(x = UMAP_1, y = UMAP_2, label = cluster),
                  size = 3, max.overlaps = 100) +
  theme_bw(base_size = 12) +
  labs(title = "Candidate state-transition map based on time peaks and UMAP proximity",
       subtitle = "Unbiased: no marker genes used",
       x = "UMAP 1", y = "UMAP 2",
       size = "Peak proportion",
       color = "Peak timepoint",
       linewidth = "Transition score")

ggsave(file.path(out_fig, "v1_3_candidate_state_transition_map.pdf"),
       p_arrow, width = 10, height = 8)

# Dominant backbone arrows
backbone_plot_df <- backbone_edges %>%
  left_join(centroids %>% select(source = cluster, x = UMAP_1, y = UMAP_2), by = "source") %>%
  left_join(centroids %>% select(target = cluster, xend = UMAP_1, yend = UMAP_2), by = "target")

p_backbone <- ggplot() +
  geom_point(data = emb %>% sample_n(min(20000, nrow(emb))),
             aes(x = UMAP_1, y = UMAP_2),
             color = "grey90", size = 0.12, alpha = 0.4) +
  geom_segment(data = backbone_plot_df,
               aes(x = x, y = y, xend = xend, yend = yend),
               arrow = arrow(length = unit(0.22, "cm")),
               linewidth = 1.1, alpha = 0.75, color = "black") +
  geom_point(data = dominant,
             aes(x = UMAP_1, y = UMAP_2, size = peak_proportion, color = peak_timepoint),
             alpha = 1) +
  geom_text_repel(data = dominant,
                  aes(x = UMAP_1, y = UMAP_2, label = paste0(cluster, "\n", peak_timepoint)),
                  size = 3.5, max.overlaps = 100) +
  theme_bw(base_size = 12) +
  labs(title = "Dominant temporal backbone",
       subtitle = "Highest-proportion cluster at each peak timepoint",
       x = "UMAP 1", y = "UMAP 2",
       size = "Peak proportion",
       color = "Peak timepoint")

ggsave(file.path(out_fig, "v1_3_dominant_temporal_backbone.pdf"),
       p_backbone, width = 9, height = 7)

# -----------------------------
# 6. Save updated object with timepoint
# -----------------------------
saveRDS(obj, "data/processed/AT_Shoot_rege_r1.2_d4-16_celltype_20241014_reanalysed_timepoint.rds")

message("Done.")
message("Main outputs:")
message("  outputs/tables/candidate_temporal_transitions.csv")
message("  outputs/tables/top_candidate_transitions_by_timepair.csv")
message("  outputs/tables/dominant_cluster_by_timepoint.csv")
message("  outputs/tables/dominant_backbone_transitions.csv")
message("Figures:")
message("  outputs/figures/v1_3_cluster_centroids_peak_timepoint.pdf")
message("  outputs/figures/v1_3_candidate_state_transition_map.pdf")
message("  outputs/figures/v1_3_dominant_temporal_backbone.pdf")
