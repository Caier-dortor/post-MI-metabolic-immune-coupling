###############################################################################
# Supplement Batch 2: Fig S4 (MDS per subtype) + Fig S5 (CM carriage IR vs MI)
# Depends on: output/QC/immune_clean_6clusters.rds
# Output: output/supplement/FigS4_MDS.pdf|png
#         output/supplement/FigS5_CM_carriage.pdf|png
###############################################################################

library(Seurat)
library(edgeR)
library(ggplot2)
library(patchwork)

OUT_DIR  <- "D:/openclaw_workspace/figures_pub/output/supplement"
FIG4_DIR <- "D:/openclaw_workspace/figures_pub/output/Fig4"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

celltype_colors <- c(
  "Lyve1^hi Res. φ"  = "#E64B35",
  "Ccr2^hi Mono"          = "#4DBBD5",
  "Spp1^hi Inf. φ"   = "#00A087",
  "Scar-assoc. φ"    = "#3C5488",
  "Neutro/Mono"           = "#F39B7F",
  "Proliferating"         = "#8491B4"
)
# Use ASCII-safe labels for file paths
celltype_levels <- c(
  "Lyve1^hi Res. Mφ", "Ccr2^hi Mono", "Spp1^hi Inf. Mφ",
  "Scar-assoc. Mφ", "Neutro/Mono", "Proliferating"
)
names(celltype_colors) <- celltype_levels
cond_colors <- c("Sham" = "#4DBBD5", "IR" = "#E64B35", "MI" = "#00A087")

theme_pub <- theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.2, color = "#E0E0E0"),
        strip.background = element_rect(fill = "#F5F5F5"),
        strip.text = element_text(size = 9, face = "bold"),
        plot.title = element_text(size = 10, face = "bold"))

obj <- readRDS("D:/openclaw_workspace/figures_pub/output/fig1QC/immune_clean_6clusters.rds")
DefaultAssay(obj) <- "RNA"
obj <- JoinLayers(obj, assay = "RNA")

# ===========================================================================
# Fig S4: MDS plots per subtype (IR vs MI)
# ===========================================================================
message("=== Fig S4: MDS per subtype ===")

# Pseudobulk per sample for each subtype, then MDS via plotMDS
run_mds_plot <- function(obj, ct, conds = c("IR", "MI")) {
  cells_use <- WhichCells(obj, expression = celltype == ct & condition %in% conds)
  sub <- subset(obj, cells = cells_use)

  counts <- GetAssayData(sub, assay = "RNA", layer = "counts")
  meta <- sub@meta.data
  samples <- unique(meta$sample)

  pb_list <- list()
  sample_info <- c()
  for (s in samples) {
    sidx <- which(meta$sample == s)
    if (length(sidx) >= 2) {
      pb_list[[s]] <- Matrix::rowSums(counts[, sidx, drop = FALSE])
      sample_info[s] <- unique(meta$condition[sidx])
    }
  }
  if (length(pb_list) < 4) return(NULL)

  pb_mat <- do.call(cbind, pb_list)
  keep <- rowSums(cpm(pb_mat) > 1) >= 2
  pb_mat <- pb_mat[keep, , drop = FALSE]
  if (nrow(pb_mat) < 50) return(NULL)

  dge <- DGEList(counts = pb_mat)
  dge <- calcNormFactors(dge)

  mds <- plotMDS(dge, plot = FALSE)
  df <- data.frame(
    MDS1 = mds$x, MDS2 = mds$y,
    Sample = names(pb_list),
    Condition = sample_info[names(pb_list)]
  )
  ggplot(df, aes(x = MDS1, y = MDS2, color = Condition, label = Sample)) +
    geom_point(size = 2) +
    geom_text(vjust = -1, size = 2.5, show.legend = FALSE) +
    scale_color_manual(values = cond_colors) +
    labs(title = ct, x = "Leading logFC dim 1", y = "Leading logFC dim 2") +
    theme_pub + theme(legend.position = "bottom")
}

mds_plots <- lapply(celltype_levels, function(ct) run_mds_plot(obj, ct))
mds_plots <- mds_plots[!sapply(mds_plots, is.null)]

figS4 <- wrap_plots(mds_plots, ncol = 3) +
  plot_annotation(
    title = "Supplementary Figure S4 | MDS Plots per Immune Subtype (IR vs MI)",
    subtitle = "Pseudobulk per sample, TMM normalization, leading logFC dimensions",
    theme = theme(plot.title = element_text(size = 12, face = "bold"),
                  plot.subtitle = element_text(size = 8, color = "#555555")))

ggsave(file.path(OUT_DIR, "FigS4_MDS.pdf"), figS4, width = 14, height = 9)
ggsave(file.path(OUT_DIR, "FigS4_MDS.png"), figS4, width = 14, height = 9, dpi = 300)
message("Fig S4 saved.")

# ===========================================================================
# Fig S5: CM gene carriage index per subtype (IR vs MI comparison)
# ===========================================================================
message("=== Fig S5: CM gene carriage index ===")

cm_footprint_genes <- intersect(c(
  "Myh6", "Myh7", "Ttn", "Tnni3", "Tnnt2", "Actc1", "Myl2", "Myl3",
  "Mb", "Cox6a2", "Ckmt2", "Pln", "Nppa", "Nppb", "Tpm1", "Tnni1",
  "Des", "Ldhb", "Fabp3", "Ryr2", "Xirp2"
), rownames(obj))

obj <- AddModuleScore(obj, features = list(cm = cm_footprint_genes),
                      name = "CM_score", ctrl = min(20, nrow(obj)))

meta <- obj@meta.data
meta$celltype <- factor(meta$celltype, levels = celltype_levels)
meta$condition <- factor(meta$condition, levels = c("Sham", "IR", "MI"))

# IR vs MI comparison only (Sham has too few immune cells for some subtypes)
meta_comp <- meta[meta$condition %in% c("IR", "MI"), ]

figS5 <- ggplot(meta_comp, aes(x = condition, y = CM_score1, fill = condition)) +
  geom_violin(alpha = 0.6, linewidth = 0.25, draw_quantiles = 0.5) +
  geom_boxplot(width = 0.15, outlier.size = 0.3, fill = "white", alpha = 0.5) +
  scale_fill_manual(values = cond_colors, guide = "none") +
  facet_wrap(~ celltype, scales = "free_y", ncol = 3) +
  labs(x = "", y = "CM gene module score (z-scored)",
       title = "Supplementary Figure S5 | Phagocytic Footprint: IR vs MI",
       subtitle = sprintf("%d CM genes | AddModuleScore | Median + IQR shown",
                          length(cm_footprint_genes))) +
  theme_pub

ggsave(file.path(OUT_DIR, "FigS5_CM_carriage.pdf"), figS5, width = 12, height = 8)
ggsave(file.path(OUT_DIR, "FigS5_CM_carriage.png"), figS5, width = 12, height = 8, dpi = 300)
message("Fig S5 saved.")

message("\n=== Batch 2 complete: S4 + S5 ===")
