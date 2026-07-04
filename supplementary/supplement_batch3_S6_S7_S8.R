###############################################################################
# Supplement Batch 3: Fig S6 (phago receptor by condition), S7 (iron violin),
#                      S8 (per-sample CM + MHC-II distributions)
# Depends on: output/QC/immune_clean_6clusters.rds
# Output: output/supplement/FigS6_phago_receptors_by_condition.pdf|png
#         output/supplement/FigS7_iron_violin.pdf|png
#         output/supplement/FigS8_per_sample_distributions.pdf|png
###############################################################################

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output/supplement"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

celltype_colors <- c(
  "Lyve1^hi Res. Mφ"  = "#E64B35",
  "Ccr2^hi Mono"       = "#4DBBD5",
  "Spp1^hi Inf. Mφ"   = "#00A087",
  "Scar-assoc. Mφ"     = "#3C5488",
  "Neutro/Mono"        = "#F39B7F",
  "Proliferating"      = "#8491B4"
)
celltype_levels <- names(celltype_colors)
cond_levels <- c("Sham", "IR", "MI")
cond_colors <- c("Sham" = "#4DBBD5", "IR" = "#E64B35", "MI" = "#00A087")

theme_pub <- theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.2, color = "#E0E0E0"),
        strip.background = element_rect(fill = "#F5F5F5"),
        strip.text = element_text(size = 8, face = "bold"),
        plot.title = element_text(size = 10, face = "bold"),
        plot.subtitle = element_text(size = 8, color = "#555555"))

obj <- readRDS("D:/openclaw_workspace/figures_pub/output/fig1QC/immune_clean_6clusters.rds")
DefaultAssay(obj) <- "RNA"
obj <- JoinLayers(obj, assay = "RNA")

# Gene sets
cm_footprint_genes <- intersect(c(
  "Myh6", "Myh7", "Ttn", "Tnni3", "Tnnt2", "Actc1", "Myl2", "Myl3",
  "Mb", "Cox6a2", "Ckmt2", "Pln", "Nppa", "Nppb", "Tpm1", "Tnni1",
  "Des", "Ldhb", "Fabp3", "Ryr2", "Xirp2"
), rownames(obj))

mhc2_genes <- intersect(c(
  "H2-Ab1", "H2-Aa", "H2-Eb1", "H2-Eb2", "Cd74",
  "Ciita", "Rfx5", "Rfxap", "Rfxank", "Ctsl", "Ctsb", "Cd80", "Cd86"
), rownames(obj))

phago_receptors <- intersect(c(
  "Trem2", "Cd36", "Msr1", "Marco", "Axl", "Mertk",
  "Cd68", "Lrp1", "Stab1", "Timd4", "Itgav", "Itgb3",
  "Scarf1", "Lgals3", "Colec12", "Cd163"
), rownames(obj))

iron_genes <- intersect(c(
  "Hmox1", "Fth1", "Ftl1", "Tfrc", "Slc40a1", "Slc11a1"
), rownames(obj))

# Module scores
obj <- AddModuleScore(obj, features = list(cm = cm_footprint_genes),
                      name = "CM_score", ctrl = min(20, nrow(obj)))
obj <- AddModuleScore(obj, features = list(mhc2 = mhc2_genes),
                      name = "MHC2_score", ctrl = min(20, nrow(obj)))

meta <- obj@meta.data
meta$celltype <- factor(meta$celltype, levels = celltype_levels)
meta$condition <- factor(meta$condition, levels = cond_levels)

# ===========================================================================
# Fig S6: Phagocytic receptor expression split by condition
# Main Fig5 Panel C shows combined; S6 adds condition-level granularity
# ===========================================================================
message("=== Fig S6: Phagocytic receptors by condition ===")

# Build a per-subtype × condition dotplot using manual aggregation
phago_expr <- FetchData(obj, vars = c(phago_receptors, "celltype", "condition"))

phago_long <- phago_expr %>%
  tidyr::pivot_longer(all_of(phago_receptors), names_to = "Gene", values_to = "Expr")

phago_summary <- phago_long %>%
  group_by(celltype, condition, Gene) %>%
  summarise(
    pct_exp = sum(Expr > 0) / n() * 100,
    avg_exp = mean(Expr),
    .groups = "drop"
  ) %>%
  mutate(celltype = factor(celltype, levels = celltype_levels),
         condition = factor(condition, levels = cond_levels),
         Gene = factor(Gene, levels = rev(phago_receptors)),
         subtype_cond = paste(celltype, condition, sep = " | "))

figS6 <- ggplot(phago_summary, aes(x = Gene, y = celltype, size = pct_exp, color = avg_exp)) +
  geom_point() +
  scale_size_continuous(range = c(1, 5), name = "% expressed") +
  scale_color_gradient(low = "lightgrey", high = "#E64B35", name = "Avg expr") +
  facet_grid(cols = vars(condition)) +
  labs(title = "Supplementary Figure S6 | Phagocytic Receptor Expression by Condition",
       subtitle = sprintf("%d genes × 6 subtypes × 3 conditions", length(phago_receptors)),
       x = "", y = "") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 8),
        axis.text.y = element_text(size = 10, face = "bold"),
        strip.text = element_text(size = 10, face = "bold"),
        panel.grid.major = element_line(color = "grey92"),
        panel.grid.minor = element_blank(),
        legend.position = "bottom")

ggsave(file.path(OUT_DIR, "FigS6_phago_receptors_by_condition.pdf"),
       figS6, width = 14, height = 7)
ggsave(file.path(OUT_DIR, "FigS6_phago_receptors_by_condition.png"),
       figS6, width = 14, height = 7, dpi = 300)
message("Fig S6 saved.")

# ===========================================================================
# Fig S7: Iron metabolism violin per gene × condition, facet by subtype
# Shows distribution of each iron gene that dotplot can't capture
# ===========================================================================
message("=== Fig S7: Iron metabolism gene violins ===")

iron_expr <- FetchData(obj, vars = c(iron_genes, "celltype", "condition"))
iron_long <- iron_expr %>%
  tidyr::pivot_longer(all_of(iron_genes), names_to = "Gene", values_to = "Expression") %>%
  mutate(celltype = factor(celltype, levels = celltype_levels),
         condition = factor(condition, levels = cond_levels),
         Gene = factor(Gene, levels = iron_genes))

figS7 <- ggplot(iron_long, aes(x = Gene, y = Expression, fill = condition)) +
  geom_violin(alpha = 0.7, linewidth = 0.2, scale = "width", position = position_dodge(0.8)) +
  scale_fill_manual(values = cond_colors, name = "") +
  facet_wrap(~ celltype, ncol = 3, scales = "free_y") +
  labs(x = "", y = "Log-normalized expression",
       title = "Supplementary Figure S7 | Iron Metabolism Gene Expression Distributions",
       subtitle = "Violin per gene × condition, faceted by subtype | Key: uptake (Tfrc) → storage (Fth1, Ftl1) → export (Slc40a1) → degradation (Hmox1)") +
  theme_pub + theme(axis.text.x = element_text(angle = 30, hjust = 1, face = "italic", size = 8),
                     legend.position = "bottom")

ggsave(file.path(OUT_DIR, "FigS7_iron_violin.pdf"), figS7, width = 14, height = 10)
ggsave(file.path(OUT_DIR, "FigS7_iron_violin.png"), figS7, width = 14, height = 10, dpi = 300)
message("Fig S7 saved.")

# ===========================================================================
# Fig S8: Per-sample CM score and MHC-II score distributions
# Shows sample-level variance underlying the grouped boxplots in Fig5 A/B
# ===========================================================================
message("=== Fig S8: Per-sample distributions ===")

# CM score per sample
cm_sample <- meta %>%
  group_by(sample, celltype, condition) %>%
  summarise(median_CM = median(CM_score1),
            mean_CM = mean(CM_score1),
            n_cells = n(),
            .groups = "drop")

pS8a <- ggplot(cm_sample, aes(x = condition, y = median_CM, fill = celltype)) +
  geom_boxplot(alpha = 0.6, outlier.shape = 21, outlier.size = 1.5) +
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.6, shape = 21) +
  scale_fill_manual(values = celltype_colors, guide = "none") +
  facet_wrap(~ celltype, scales = "free_y", ncol = 3) +
  labs(y = "Per-sample median CM score", x = "",
       title = "CM gene carriage: per-sample medians") +
  theme_pub

# MHC-II score per sample
mhc2_sample <- meta %>%
  group_by(sample, celltype, condition) %>%
  summarise(median_MHC2 = median(MHC2_score1),
            n_cells = n(),
            .groups = "drop")

pS8b <- ggplot(mhc2_sample, aes(x = condition, y = median_MHC2, fill = celltype)) +
  geom_boxplot(alpha = 0.6, outlier.shape = 21, outlier.size = 1.5) +
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.6, shape = 21) +
  scale_fill_manual(values = celltype_colors, guide = "none") +
  facet_wrap(~ celltype, scales = "free_y", ncol = 3) +
  labs(y = "Per-sample median MHC-II score", x = "",
       title = "MHC-II pathway: per-sample medians") +
  theme_pub

figS8 <- wrap_plots(pS8a, pS8b, ncol = 1) +
  plot_annotation(
    title = "Supplementary Figure S8 | Per-Sample Module Score Distributions",
    subtitle = sprintf("%d samples | Each point = one biological replicate | Box = subtype-level distribution",
                       length(unique(meta$sample))),
    theme = theme(plot.title = element_text(size = 12, face = "bold"),
                  plot.subtitle = element_text(size = 8, color = "#555555")))

ggsave(file.path(OUT_DIR, "FigS8_per_sample_distributions.pdf"), figS8,
       width = 12, height = 14)
ggsave(file.path(OUT_DIR, "FigS8_per_sample_distributions.png"), figS8,
       width = 12, height = 14, dpi = 300)
message("Fig S8 saved.")

message("\n=== Batch 3 complete: S6 + S7 + S8 ===")
