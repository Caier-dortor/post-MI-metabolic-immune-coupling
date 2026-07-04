###############################################################################
# Fig4: Phagocytic burden and MHC-II capacity are subtype-dependently coupled
#   Panel A: CM gene score (phagocytic footprint) per subtype x condition
#   Panel B: MHC-II pathway score (H2-Ab1/Aa/Cd74 + CIITA regulon)
#   Panel C: Phagocytosis–MHC-II coupling scatter (per-cell Spearman ρ)
#   Panel D: Iron metabolism gene expression dotplot
#   Panel E: Hmox1 expression across subtypes and conditions
#   Supplementary: Phagocytic receptor expression dotplot
#
# Key finding: per-cell coupling is positive (not a trade-off). Spp1^hi Inf. Mφ
#   are dual-function phagocyte–APCs. MHC-II silencing is Scar-assoc.-specific.
###############################################################################

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"
FIG4_DIR <- file.path(OUT_DIR, "Fig4")
dir.create(FIG4_DIR, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS(file.path(OUT_DIR, "fig1QC/immune_clean_6clusters.rds"))
DefaultAssay(obj) <- "RNA"
obj <- JoinLayers(obj, assay = "RNA")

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

# ======================== Gene sets ==========================================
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
  "Hmox1", "Fth1", "Ftl1", "Tfrc", "Slc40a1", "Slc11a1",
  "Heph", "Cp", "Steap3", "Ncoa4", "Ireb2", "Fpn1"
), rownames(obj))

# ======================== Compute module scores ==============================
message("Computing module scores...")

# CM phagocytic footprint score
obj <- AddModuleScore(obj, features = list(cm = cm_footprint_genes),
                      name = "CM_score", ctrl = min(20, nrow(obj)))

# MHC-II pathway score
obj <- AddModuleScore(obj, features = list(mhc2 = mhc2_genes),
                      name = "MHC2_score", ctrl = min(20, nrow(obj)))

# Iron metabolism score
obj <- AddModuleScore(obj, features = list(iron = iron_genes),
                      name = "Iron_score", ctrl = min(20, nrow(obj)))

meta <- obj@meta.data
meta$celltype <- factor(meta$celltype, levels = celltype_levels)
meta$condition <- factor(meta$condition, levels = cond_levels)

# ======================== Panel A: Phagocytic footprint ======================
message("Panel A: CM gene score")

pA <- ggplot(meta, aes(x = condition, y = CM_score1, fill = celltype)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5, linewidth = 0.25) +
  scale_fill_manual(values = celltype_colors, name = "", guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ celltype, scales = "free_y", ncol = 3) +
  labs(title = "A  Phagocytic Footprint: CM mRNA in Macrophages",
       y = "CM gene module score (z-scored, 0 = population mean)",
       subtitle = sprintf("%d CM genes | AddModuleScore | %d cells", length(cm_footprint_genes), ncol(obj))) +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(axis.title.x = element_blank(),
        plot.title = element_text(face = "bold", size = 11, hjust = 0),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 9),
        panel.spacing = unit(0.8, "lines"))

# Summarize: median CM score per subtype per condition
cm_summary <- meta %>%
  group_by(celltype, condition) %>%
  summarise(median_score = median(CM_score1), .groups = "drop")

cat("CM score summary:\n")
print(as.data.frame(cm_summary %>% tidyr::pivot_wider(names_from = condition, values_from = median_score)), row.names = FALSE)

# ======================== Panel B: MHC-II pathway ============================
message("Panel B: MHC-II pathway score")

pB <- ggplot(meta, aes(x = condition, y = MHC2_score1, fill = celltype)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5, linewidth = 0.25) +
  scale_fill_manual(values = celltype_colors, name = "", guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ celltype, scales = "free_y", ncol = 3) +
  labs(title = "B  Antigen Presentation Capacity: MHC-II + CIITA Regulon",
       y = "MHC-II pathway module score (z-scored)",
       subtitle = sprintf("%d MHC-II pathway genes | AddModuleScore", length(mhc2_genes))) +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(axis.title.x = element_blank(),
        plot.title = element_text(face = "bold", size = 11, hjust = 0),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 9),
        panel.spacing = unit(0.8, "lines"))

# ======================== Supplementary: Phagocytic receptors =================
message("Supplementary: Phagocytic receptors")

pS_receptors <- DotPlot(obj, features = phago_receptors, group.by = "celltype",
              cols = c("lightgrey", "#E64B35"), dot.scale = 6) +
  RotatedAxis() +
  labs(x = "", y = "",
       title = "Phagocytic receptor expression") +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 8),
        axis.text.y = element_text(size = 10, face = "bold"),
        plot.title = element_text(face = "bold", size = 12),
        panel.grid.major = element_line(color = "grey92"),
        panel.grid.minor = element_blank())

ggsave(file.path(FIG4_DIR, "FigS_phagocytic_receptors.pdf"), pS_receptors,
       width = 14, height = 4, device = cairo_pdf)
ggsave(file.path(FIG4_DIR, "FigS_phagocytic_receptors.png"), pS_receptors,
       width = 14, height = 4, dpi = 300)

# ======================== Panel C: Co-activation scatter ======================
message("Panel C: Phagocytic load vs MHC-II (per-cell co-activation)")

# Per-cell scatter, colored by subtype
scatter_data <- meta %>%
  mutate(
    CM_z = scale(CM_score1)[, 1],
    MHC2_z = scale(MHC2_score1)[, 1]
  )

# Compute per-subtype Spearman ρ for annotation
rho_labels <- data.frame()
for (ct in celltype_levels) {
  sd <- scatter_data[scatter_data$celltype == ct, ]
  rho <- cor(sd$CM_score1, sd$MHC2_score1, method = "spearman")
  rho_labels <- rbind(rho_labels, data.frame(
    celltype = ct,
    rho = rho,
    label = sprintf("ρ = %+.3f", rho),
    x = min(sd$CM_score1, na.rm = TRUE) + 0.05 * diff(range(sd$CM_score1, na.rm = TRUE)),
    y = max(sd$MHC2_score1, na.rm = TRUE) - 0.08 * diff(range(sd$MHC2_score1, na.rm = TRUE)),
    stringsAsFactors = FALSE
  ))
}
rho_labels$celltype <- factor(rho_labels$celltype, levels = celltype_levels)

# Add density contours for each subtype
pC <- ggplot(scatter_data, aes(x = CM_score1, y = MHC2_score1)) +
  geom_point(aes(fill = celltype), size = 0.6, alpha = 0.5, shape = 21, stroke = 0.05) +
  geom_smooth(aes(color = celltype), method = "lm", se = TRUE, linewidth = 0.8, alpha = 0.15) +
  geom_text(data = rho_labels, aes(x = x, y = y, label = label),
            size = 3, fontface = "bold", hjust = 0, inherit.aes = FALSE,
            color = "grey30") +
  scale_fill_manual(values = celltype_colors, name = "") +
  scale_color_manual(values = celltype_colors, guide = "none") +
  facet_wrap(~ celltype, ncol = 3) +
  labs(title = "C  Phagocytosis–MHC-II Coupling: Per-Cell Spearman ρ",
       x = "CM gene score (phagocytic footprint)",
       y = "MHC-II pathway score") +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 11, hjust = 0),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 9),
        panel.grid = element_blank())

# Spearman correlation per subtype
cat("\nPhagocytic load vs MHC-II Spearman ρ (per-cell coupling):\n")
for (ct in celltype_levels) {
  sd <- scatter_data[scatter_data$celltype == ct, ]
  rho <- cor(sd$CM_score1, sd$MHC2_score1, method = "spearman")
  cat(sprintf("  %-22s: ρ = %+.3f\n", ct, rho))
}

# ======================== Panel D: Iron metabolism dotplot ====================
message("Panel D: Iron metabolism")

iron_key <- intersect(c("Hmox1", "Fth1", "Ftl1", "Tfrc", "Slc40a1", "Slc11a1"), rownames(obj))

pD <- DotPlot(obj, features = iron_key, group.by = "celltype",
               cols = c("lightgrey", "#E64B35"), dot.scale = 6) +
  RotatedAxis() +
  labs(title = "D  Iron Metabolism Gene Expression",
       x = "", y = "") +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 8),
        axis.text.y = element_text(size = 10, face = "bold"),
        plot.title = element_text(face = "bold", size = 11, hjust = 0),
        panel.grid.major = element_line(color = "grey92"),
        panel.grid.minor = element_blank())

# ======================== Panel E: Hmox1 expression ===========================
message("Panel E: Hmox1 expression")

meta$Hmox1_log1p <- FetchData(obj, vars = "Hmox1")[, 1]
short_labels <- c(
  "Lyve1^hi Res. Mφ" = "Lyve1^hi Res.",
  "Ccr2^hi Mono"      = "Ccr2^hi Mono",
  "Spp1^hi Inf. Mφ"  = "Spp1^hi Inf.",
  "Scar-assoc. Mφ"    = "Scar-assoc.",
  "Neutro/Mono"        = "Neutro/Mono",
  "Proliferating"      = "Proliferating"
)
meta$celltype_short <- factor(short_labels[as.character(meta$celltype)],
                               levels = unname(short_labels[celltype_levels]))

pE <- ggplot(meta, aes(x = condition, y = Hmox1_log1p, fill = celltype)) +
  geom_violin(alpha = 0.7, linewidth = 0.2) +
  scale_fill_manual(values = celltype_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  facet_wrap(~ celltype_short, scales = "free_y", ncol = 3) +
  labs(title = "E  Hmox1 Expression: Heme Degradation by Ischemic Stress + Phagocytic Iron",
       x = "", y = "Hmox1 (log-normalized)") +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(axis.text.x = element_text(size = 9),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 9),
        plot.title = element_text(face = "bold", size = 11, hjust = 0),
        panel.spacing = unit(0.6, "lines"))

# ======================== Combine =============================================
message("Combining Fig4 panels...")

combined <- (pA + pB) / (pC + pD) / pE +
  plot_annotation(
    title = "Figure 4 | Phagocytic burden and MHC-II antigen-presenting capacity are coupled in a subtype-dependent manner",
    subtitle = sprintf("CM gene score: %d genes | MHC-II pathway: %d genes | Iron metabolism: %d genes | %d cells",
                       length(cm_footprint_genes), length(mhc2_genes), length(iron_genes), ncol(obj)),
    caption = paste0(
      "CM gene score: AddModuleScore (z-transformed). Scar-assoc. Mφ negative scores = completed digestion of phagocytosed debris.\n",
      "Per-cell Spearman rho (CM vs MHC-II): Lyve1+ Res. rho=+0.180 | Ccr2+ Mono rho=+0.045 | Spp1+ Inf. rho=+0.511 | Scar-assoc. rho=+0.002.\n",
      "Spp1+ Inf. Mφ show strongest positive coupling — dual-function phagocyte-APCs bridging debris clearance to adaptive immunity.\n",
      "Hmox1 induced by ischemic stress (Lyve1+ Res. Sham 0.72 -> MI 2.63 log1p) and phagocytic heme/iron (Spp1+ MI: 2.96 log1p)."
    ),
    theme = theme(plot.title = element_text(size = 13, face = "bold", family = "serif"),
                  plot.subtitle = element_text(size = 9, color = "#555555", family = "serif"),
                  plot.caption = element_text(size = 8, color = "#666666", hjust = 0, family = "serif"))
  )

ggsave(file.path(FIG4_DIR, "Fig4_phagocytosis_MHC2.pdf"), combined,
       width = 14, height = 12, device = cairo_pdf)
ggsave(file.path(FIG4_DIR, "Fig4_phagocytosis_MHC2.png"), combined,
       width = 14, height = 12, dpi = 400)

message("Fig4 saved.")
