###############################################################################
# Fig3 Final: 6 immune subclusters (C0 FB + C5 CM debris removed)
# UMAP + Dotplot + Proportion stacked bar/boxplot → save for DEG
###############################################################################

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"

# ======================== 1. Load & remove C0 (FB contamination) =============
message("=== Loading & removing C0 (FB contamination) ===")
obj <- readRDS(file.path(OUT_DIR, "checkpoint_immune_clean.rds"))

# Remove cluster 0 = Fibro-like Mφ (FB contamination)
cells_keep <- WhichCells(obj, expression = immune_cluster != 0)
obj <- subset(obj, cells = cells_keep)

# Remap cluster numbers to biological names
cluster_map <- c(
  "1" = "Neutro/Mono",
  "2" = "Lyve1^hi Res. Mφ",
  "3" = "Spp1^hi Inf. Mφ",
  "4" = "Ccr2^hi Mono",
  "5" = "Scar-assoc. Mφ",
  "6" = "Proliferating"
)

obj$celltype <- unname(cluster_map[as.character(obj$immune_cluster)])

celltype_levels <- c(
  "Lyve1^hi Res. Mφ",
  "Ccr2^hi Mono",
  "Spp1^hi Inf. Mφ",
  "Scar-assoc. Mφ",
  "Neutro/Mono",
  "Proliferating"
)
obj$celltype <- factor(obj$celltype, levels = celltype_levels)

message(sprintf("Final: %d cells, %d subclusters", ncol(obj), length(unique(obj$celltype))))
print(table(obj$celltype))
cat("\nCondition × Celltype:\n")
print(table(obj$condition, obj$celltype))

# ======================== 2. Re-run UMAP (PCA-based) =========================
message("\n=== Re-running UMAP ===")
DefaultAssay(obj) <- "integrated"
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
obj <- RunUMAP(obj, reduction = "pca", dims = 1:30, n.neighbors = 15,
               min.dist = 0.3, verbose = FALSE)

# ======================== 3. Fig3A: UMAP =====================================
message("=== Fig3A: UMAP ===")

celltype_colors <- c(
  "Lyve1^hi Res. Mφ"  = "#E64B35",
  "Ccr2^hi Mono"       = "#4DBBD5",
  "Spp1^hi Inf. Mφ"   = "#00A087",
  "Scar-assoc. Mφ"     = "#3C5488",
  "Neutro/Mono"        = "#F39B7F",
  "Proliferating"      = "#8491B4"
)

pA <- DimPlot(obj, group.by = "celltype", label = TRUE, label.size = 4.5,
              repel = TRUE, cols = celltype_colors) +
  labs(title = "Immune Cell Subclusters",
       subtitle = sprintf("%d cells | FB debris & CM debris removed", ncol(obj))) +
  theme_classic(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 16),
        legend.position = "right",
        axis.line = element_line(linewidth = 0.8))

ggsave(file.path(OUT_DIR, "Fig3A_immune_umap_6clusters.pdf"), pA,
       width = 8, height = 6, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig3A_immune_umap_6clusters.png"), pA,
       width = 8, height = 6, dpi = 600)

# ======================== 4. Fig3B: DotPlot ==================================
message("=== Fig3B: DotPlot ===")

DefaultAssay(obj) <- "RNA"

# Preselect genes, check availability
dot_genes_list <- list(
  "Lyve1^hi Res."  = c("Lyve1", "Folr2", "Cd163", "Sepp1"),
  "Ccr2^hi Mono"   = c("Ccr2", "Fn1", "Thbs1", "Hopx"),
  "Spp1^hi Inf."   = c("Spp1", "Lgals3", "Gpnmb", "Trem2"),
  "Scar-assoc."    = c("Serpine1", "Tnc", "Tnfrsf12a", "Igfbp3"),
  "Neutro/Mono"    = c("Cxcr2", "Lcn2", "G0s2", "Mxd1"),
  "Proliferating"  = c("Top2a", "Mki67", "Cenpf", "Birc5")
)

dot_genes <- unlist(dot_genes_list)
dot_genes <- intersect(dot_genes, rownames(obj))
message(sprintf("Dotplot genes: %d / %d available", length(dot_genes),
                length(unlist(dot_genes_list))))

pB <- DotPlot(obj, features = dot_genes, group.by = "celltype",
              cols = c("lightgrey", "#3C5488"), dot.scale = 6) +
  RotatedAxis() +
  labs(x = "", y = "",
       title = "Marker Gene Expression by Immune Subtype") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 9),
        axis.text.y = element_text(size = 11, face = "bold"),
        plot.title = element_text(face = "bold", size = 14),
        panel.grid.major = element_line(color = "grey90"),
        panel.grid.minor = element_blank())

ggsave(file.path(OUT_DIR, "Fig3B_immune_dotplot_6clusters.pdf"), pB,
       width = 14, height = 5, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig3B_immune_dotplot_6clusters.png"), pB,
       width = 14, height = 5, dpi = 600)

# ======================== 5. Fig3C: Sample-level stacked bar ================
message("=== Fig3C: Sample-level proportion ===")

prop_data <- obj@meta.data %>%
  group_by(sample, condition, celltype) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(sample) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup() %>%
  mutate(condition = factor(condition, levels = c("Sham", "IR", "MI")))

pC <- ggplot(prop_data, aes(x = sample, y = proportion, fill = celltype)) +
  geom_bar(stat = "identity", width = 0.8, color = "white", linewidth = 0.1) +
  scale_fill_manual(values = celltype_colors, name = "") +
  facet_grid(~ condition, scales = "free_x", space = "free_x", switch = "x") +
  labs(x = "", y = "Proportion",
       title = "Immune Cell Composition by Sample") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 11),
        legend.position = "right",
        panel.spacing = unit(0.5, "lines"))

ggsave(file.path(OUT_DIR, "Fig3C_immune_proportion_samples.pdf"), pC,
       width = 10, height = 6, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig3C_immune_proportion_samples.png"), pC,
       width = 10, height = 6, dpi = 300)

# ======================== 6. Fig3D: Group-mean stacked bar ==================
message("=== Fig3D: Group-mean proportion ===")

prop_group <- prop_data %>%
  group_by(condition, celltype) %>%
  summarise(mean_prop = mean(proportion), sd_prop = sd(proportion),
            .groups = "drop")

pD <- ggplot(prop_group, aes(x = condition, y = mean_prop, fill = celltype)) +
  geom_bar(stat = "identity", width = 0.6, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = celltype_colors, name = "") +
  labs(x = "", y = "Mean Proportion",
       title = "Immune Cell Composition by Group") +
  theme_bw(base_size = 13) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "right",
        axis.text = element_text(size = 12))

ggsave(file.path(OUT_DIR, "Fig3D_immune_proportion_group.pdf"), pD,
       width = 6, height = 5, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig3D_immune_proportion_group.png"), pD,
       width = 6, height = 5, dpi = 300)

# ======================== 7. Fig3E: Boxplot per subtype ======================
message("=== Fig3E: Boxplot ===")

cond_colors <- c("Sham" = "#4DBBD5", "IR" = "#E69F00", "MI" = "#E64B35")

pE <- ggplot(prop_data, aes(x = condition, y = proportion, fill = condition)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.1, size = 1.5, alpha = 0.8) +
  scale_fill_manual(values = cond_colors) +
  facet_wrap(~ celltype, scales = "free_y", ncol = 3) +
  labs(y = "Cell Proportion",
       title = "Immune Subtype Proportion Across Conditions") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none",
        axis.title.x = element_blank(),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 10))

ggsave(file.path(OUT_DIR, "Fig3E_immune_boxplot.pdf"), pE,
       width = 10, height = 7, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig3E_immune_boxplot.png"), pE,
       width = 10, height = 7, dpi = 300)

# ======================== 8. Save & export ===================================
saveRDS(obj, file.path(OUT_DIR, "immune_clean_6clusters.rds"))

# Cell count summary
cell_summary <- obj@meta.data %>%
  group_by(condition, celltype) %>%
  summarise(cells = n(), n_sample = n_distinct(sample), .groups = "drop") %>%
  pivot_wider(names_from = condition, values_from = c(cells, n_sample),
              values_fill = 0)

write.csv(cell_summary, file.path(OUT_DIR, "Fig3_immune_6clusters_counts.csv"),
          row.names = FALSE)

# Print summary
cat("\n=== Cell counts per condition ===\n")
print(table(obj$celltype, obj$condition))

cat(sprintf("\nTotal: %d cells in 6 subclusters\n", ncol(obj)))

# Check small subtype sample coverage
for (ct in celltype_levels) {
  sm <- obj@meta.data[obj$celltype == ct & obj$condition %in% c("Sham", "MI"),
                      c("sample", "condition")]
  n_sham <- sum(sm$condition == "Sham")
  n_mi   <- sum(sm$condition == "MI")
  sham_s <- n_distinct(sm$sample[sm$condition == "Sham"])
  mi_s   <- n_distinct(sm$sample[sm$condition == "MI"])
  cat(sprintf("%-22s: Sham %d cells (%d samples) | MI %d cells (%d samples)\n",
              ct, n_sham, sham_s, n_mi, mi_s))
}

message("\n=== Fig3 immune final done ===")
