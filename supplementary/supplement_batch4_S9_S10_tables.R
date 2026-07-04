###############################################################################
# Supplement Batch 4: Fig S9 (Hmox1-CM correlation), S10 (MHC-II violin),
#                      Tables S6-S11 (statistics export)
# Depends on: output/QC/immune_clean_6clusters.rds
# Output: output/supplement/FigS9_Hmox1_CM_correlation.pdf|png
#         output/supplement/FigS10_MHC2_violin.pdf|png
#         output/supplement/TableS6_CM_score_stats.csv
#         output/supplement/TableS7_MHC2_score_stats.csv
#         output/supplement/TableS8_correlation_matrix.csv
#         output/supplement/TableS9_Hmox1_stats.csv
#         output/supplement/TableS10_phago_receptor_stats.csv
#         output/supplement/TableS11_iron_metabolism_stats.csv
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
        strip.text = element_text(size = 9, face = "bold"),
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

mhc2_individual <- intersect(c("H2-Ab1", "H2-Aa", "H2-Eb1", "Cd74", "Ciita"), rownames(obj))

phago_receptors <- intersect(c(
  "Trem2", "Cd36", "Msr1", "Marco", "Axl", "Mertk",
  "Cd68", "Lrp1", "Stab1", "Timd4", "Itgav", "Itgb3",
  "Scarf1", "Lgals3", "Colec12", "Cd163"
), rownames(obj))

iron_genes <- intersect(c(
  "Hmox1", "Fth1", "Ftl1", "Tfrc", "Slc40a1", "Slc11a1",
  "Heph", "Cp", "Steap3", "Ncoa4", "Ireb2", "Fpn1"
), rownames(obj))

# Module scores
obj <- AddModuleScore(obj, features = list(cm = cm_footprint_genes),
                      name = "CM_score", ctrl = min(20, nrow(obj)))
obj <- AddModuleScore(obj, features = list(mhc2 = mhc2_genes),
                      name = "MHC2_score", ctrl = min(20, nrow(obj)))
obj <- AddModuleScore(obj, features = list(iron = iron_genes),
                      name = "Iron_score", ctrl = min(20, nrow(obj)))

meta <- obj@meta.data
meta$celltype <- factor(meta$celltype, levels = celltype_levels)
meta$condition <- factor(meta$condition, levels = cond_levels)

# Fetch Hmox1 expression
meta$Hmox1 <- FetchData(obj, vars = "Hmox1")[, 1]

# ===========================================================================
# Fig S9: Hmox1–CM score correlation by subtype
# ===========================================================================
message("=== Fig S9: Hmox1–CM score correlation ===")

rho_hmox1 <- data.frame()
for (ct in celltype_levels) {
  sd <- meta[meta$celltype == ct, ]
  rho <- cor(sd$CM_score1, sd$Hmox1, method = "spearman")
  rho_hmox1 <- rbind(rho_hmox1, data.frame(
    celltype = ct,
    rho = rho,
    label = sprintf("rho = %+.3f", rho),
    x = min(sd$CM_score1, na.rm = TRUE) + 0.05 * diff(range(sd$CM_score1, na.rm = TRUE)),
    y = max(sd$Hmox1, na.rm = TRUE) - 0.06 * diff(range(sd$Hmox1, na.rm = TRUE)),
    stringsAsFactors = FALSE
  ))
}
rho_hmox1$celltype <- factor(rho_hmox1$celltype, levels = celltype_levels)

figS9 <- ggplot(meta, aes(x = CM_score1, y = Hmox1)) +
  geom_point(aes(color = condition), size = 0.6, alpha = 0.5, stroke = 0) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.6, alpha = 0.15, color = "grey40") +
  geom_text(data = rho_hmox1, aes(x = x, y = y, label = label),
            size = 3, fontface = "bold", hjust = 0, inherit.aes = FALSE) +
  scale_color_manual(values = cond_colors, name = "") +
  facet_wrap(~ celltype, ncol = 3, scales = "free") +
  labs(x = "CM gene score (phagocytic footprint)", y = "Hmox1 (log-normalized)",
       title = "Supplementary Figure S9 | Hmox1 vs Phagocytic Burden",
       subtitle = "Per-cell Spearman correlation | Hmox1 induction logic differs by subtype") +
  theme_pub + theme(legend.position = "bottom")

ggsave(file.path(OUT_DIR, "FigS9_Hmox1_CM_correlation.pdf"),
       figS9, width = 12, height = 9)
ggsave(file.path(OUT_DIR, "FigS9_Hmox1_CM_correlation.png"),
       figS9, width = 12, height = 9, dpi = 300)
message("Fig S9 saved.")

# ===========================================================================
# Fig S10: MHC-II gene expression per condition (individual gene violins)
# ===========================================================================
message("=== Fig S10: MHC-II gene expression violin ===")

mhc2_expr <- FetchData(obj, vars = c(mhc2_individual, "celltype", "condition"))
mhc2_long <- mhc2_expr %>%
  tidyr::pivot_longer(all_of(mhc2_individual), names_to = "Gene", values_to = "Expression") %>%
  mutate(celltype = factor(celltype, levels = celltype_levels),
         condition = factor(condition, levels = cond_levels),
         Gene = factor(Gene, levels = mhc2_individual))

figS10 <- ggplot(mhc2_long, aes(x = condition, y = Expression, fill = condition)) +
  geom_violin(alpha = 0.7, linewidth = 0.2, scale = "width") +
  geom_boxplot(width = 0.15, outlier.size = 0.3, fill = "white", alpha = 0.5) +
  scale_fill_manual(values = cond_colors, guide = "none") +
  ggh4x::facet_grid2(Gene ~ celltype, scales = "free_y", independent = "y") +
  labs(x = "", y = "Log-normalized expression",
       title = "Supplementary Figure S10 | MHC-II Pathway Gene Expression",
       subtitle = "Individual MHC-II genes across subtypes and conditions | H2-Ab1/H2-Aa = MHC-II alpha/beta; Cd74 = invariant chain; Ciita = master regulator") +
  theme_pub + theme(axis.text.x = element_text(size = 8),
                     strip.text.y = element_text(face = "italic", size = 9),
                     strip.text.x = element_text(size = 8, face = "bold"))

ggsave(file.path(OUT_DIR, "FigS10_MHC2_violin.pdf"), figS10, width = 16, height = 10)
ggsave(file.path(OUT_DIR, "FigS10_MHC2_violin.png"), figS10, width = 16, height = 10, dpi = 300)
message("Fig S10 saved.")

# ===========================================================================
# Tables S6-S11: Statistics export
# ===========================================================================
message("=== Tables S6-S11 ===")

# Table S6: CM score statistics per subtype × condition
tS6 <- meta %>%
  group_by(celltype, condition) %>%
  summarise(
    n_cells = n(),
    mean_CM = mean(CM_score1),
    sd_CM = sd(CM_score1),
    median_CM = median(CM_score1),
    .groups = "drop"
  )
write.csv(tS6, file.path(OUT_DIR, "TableS6_CM_score_stats.csv"), row.names = FALSE)
message("Table S6 saved.")

# Table S7: MHC-II score statistics per subtype × condition
tS7 <- meta %>%
  group_by(celltype, condition) %>%
  summarise(
    n_cells = n(),
    mean_MHC2 = mean(MHC2_score1),
    sd_MHC2 = sd(MHC2_score1),
    median_MHC2 = median(MHC2_score1),
    .groups = "drop"
  )
write.csv(tS7, file.path(OUT_DIR, "TableS7_MHC2_score_stats.csv"), row.names = FALSE)
message("Table S7 saved.")

# Table S8: Spearman correlation matrix
tS8 <- data.frame(
  Comparison = character(),
  Subtype = character(),
  rho = numeric(),
  p_value = numeric(),
  stringsAsFactors = FALSE
)
for (ct in celltype_levels) {
  sd <- meta[meta$celltype == ct, ]
  for (pair in list(
    c("CM_score1", "MHC2_score1"),
    c("CM_score1", "Hmox1"),
    c("CM_score1", "Iron_score1"),
    c("MHC2_score1", "Hmox1"),
    c("MHC2_score1", "Iron_score1"),
    c("Hmox1", "Iron_score1")
  )) {
    r <- cor.test(sd[[pair[1]]], sd[[pair[2]]], method = "spearman")
    tS8 <- rbind(tS8, data.frame(
      Comparison = paste(pair[1], "vs", pair[2]),
      Subtype = ct,
      rho = round(r$estimate, 4),
      p_value = format(r$p.value, digits = 3, scientific = TRUE),
      stringsAsFactors = FALSE
    ))
  }
}
write.csv(tS8, file.path(OUT_DIR, "TableS8_correlation_matrix.csv"), row.names = FALSE)
message("Table S8 saved.")

# Table S9: Hmox1 expression statistics per subtype × condition
tS9 <- meta %>%
  group_by(celltype, condition) %>%
  summarise(
    n_cells = n(),
    mean_Hmox1 = mean(Hmox1),
    sd_Hmox1 = sd(Hmox1),
    median_Hmox1 = median(Hmox1),
    pct_expressing = sum(Hmox1 > 0) / n() * 100,
    .groups = "drop"
  )
write.csv(tS9, file.path(OUT_DIR, "TableS9_Hmox1_stats.csv"), row.names = FALSE)
message("Table S9 saved.")

# Table S10: Phagocytic receptor expression statistics
phago_data <- FetchData(obj, vars = c(phago_receptors, "celltype"))
tS10 <- phago_data %>%
  tidyr::pivot_longer(all_of(phago_receptors), names_to = "Gene", values_to = "Expression") %>%
  group_by(celltype, Gene) %>%
  summarise(
    pct_expressing = sum(Expression > 0) / n() * 100,
    mean_expression = mean(Expression),
    median_expression = median(Expression),
    .groups = "drop"
  )
write.csv(tS10, file.path(OUT_DIR, "TableS10_phago_receptor_stats.csv"), row.names = FALSE)
message("Table S10 saved.")

# Table S11: Iron metabolism gene statistics per subtype × condition
iron_data <- FetchData(obj, vars = c(iron_genes, "celltype", "condition"))
tS11 <- iron_data %>%
  tidyr::pivot_longer(all_of(iron_genes), names_to = "Gene", values_to = "Expression") %>%
  group_by(celltype, condition, Gene) %>%
  summarise(
    n_cells = n(),
    pct_expressing = sum(Expression > 0) / n() * 100,
    mean_expression = mean(Expression),
    median_expression = median(Expression),
    .groups = "drop"
  )
write.csv(tS11, file.path(OUT_DIR, "TableS11_iron_metabolism_stats.csv"), row.names = FALSE)
message("Table S11 saved.")

message("\n=== Batch 4 complete: S9 + S10 + Tables S6-S11 ===")
