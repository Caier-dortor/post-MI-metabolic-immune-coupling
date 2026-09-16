# Fix FigS1 (QC scatter): enlarge legend condition points.
# Only the S1 QC scatter part (no SoupX/S2 recompute).
library(Seurat)
library(ggplot2)
library(patchwork)

DATA_DIR <- "D:/data/GSE146285/results"
OUT_DIR  <- "D:/openclaw_workspace/figures_pub/output/Frontiers/supplement"

COND_COLORS <- c("Sham" = "#4DBBD5", "IR" = "#E64B35", "MI" = "#00A087")
MIN_NCOUNT   <- 500
MIN_NFEATURE <- 200
MAX_MT_PCT   <- 30

theme_pub <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.2, color = "#E0E0E0"),
        strip.background = element_rect(fill = "#F5F5F5"),
        strip.text = element_text(size = 9, face = "bold"),
        plot.title = element_text(size = 10, face = "bold"),
        plot.subtitle = element_text(size = 8, color = "#555555"))

message("=== Fig S1: Pre-filter QC scatter (legend points enlarged) ===")

raw_mat_list_s1 <- readRDS(file.path(DATA_DIR, "step1_raw_matrix.Rds"))
pre_meta_s1 <- raw_mat_list_s1$meta
rownames(pre_meta_s1) <- pre_meta_s1$cell_id
raw <- CreateSeuratObject(counts = raw_mat_list_s1$matrix, min.cells = 0,
                          min.features = 0, meta.data = pre_meta_s1)
raw[["percent.mt"]] <- PercentageFeatureSet(raw, pattern = "^mt-")
raw$condition <- factor(raw$condition, levels = c("Sham", "IR", "MI"))

pS1a <- ggplot(raw@meta.data, aes(x = nCount_RNA, y = nFeature_RNA, color = condition)) +
  geom_point(size = 0.098, alpha = 0.4, stroke = 0) +
  scale_x_log10(breaks = c(100, 500, 1000, 5000, 20000),
                labels = c("100","500","1k","5k","20k")) +
  scale_y_log10() +
  geom_vline(xintercept = MIN_NCOUNT, linetype = "dashed", color = "#E64B35", linewidth = 0.4) +
  geom_hline(yintercept = MIN_NFEATURE, linetype = "dashed", color = "#E64B35", linewidth = 0.4) +
  scale_color_manual(values = COND_COLORS) +
  labs(x = "Read counts (log10)", y = "Genes detected (log10)") +
  theme_pub + theme(legend.position = "none")

pS1b <- ggplot(raw@meta.data, aes(x = nCount_RNA, y = percent.mt, color = condition)) +
  geom_point(size = 0.098, alpha = 0.4, stroke = 0) +
  scale_x_log10(breaks = c(100, 500, 1000, 5000, 20000),
                labels = c("100","500","1k","5k","20k")) +
  geom_vline(xintercept = MIN_NCOUNT, linetype = "dashed", color = "#E64B35", linewidth = 0.4) +
  geom_hline(yintercept = MAX_MT_PCT, linetype = "dashed", color = "#E64B35", linewidth = 0.4) +
  scale_color_manual(values = COND_COLORS) +
  labs(x = "Read counts (log10)", y = "% Mitochondrial") +
  theme_pub + theme(legend.position = "none")

pS1c <- ggplot(raw@meta.data, aes(x = nFeature_RNA, y = percent.mt, color = condition)) +
  geom_point(size = 0.098, alpha = 0.4, stroke = 0) +
  scale_x_log10(breaks = c(100, 200, 500, 1000, 3000, 7000),
                labels = c("100","200","500","1k","3k","7k")) +
  geom_vline(xintercept = MIN_NFEATURE, linetype = "dashed", color = "#E64B35", linewidth = 0.4) +
  geom_hline(yintercept = MAX_MT_PCT, linetype = "dashed", color = "#E64B35", linewidth = 0.4) +
  scale_color_manual(values = COND_COLORS) +
  labs(x = "Genes detected (log10)", y = "% Mitochondrial") +
  theme_pub +
  guides(color = guide_legend(override.aes = list(size = 4, alpha = 0.9)))

figS1 <- wrap_plots(pS1a, pS1b, pS1c, ncol = 1) +
  plot_annotation(
    title = "Supplementary Figure S1 | Pre-filter Quality Control",
    subtitle = sprintf("GSE146285 - %d cells pre-filter | Cutoffs: reads >= %d, genes >= %d, %%MT < %d%%",
                       ncol(raw), MIN_NCOUNT, MIN_NFEATURE, MAX_MT_PCT),
    theme = theme(plot.title = element_text(size = 12, face = "bold"),
                  plot.subtitle = element_text(size = 8, color = "#555555")))

ggsave(file.path(OUT_DIR, "FigS1_QC_scatter.pdf"), figS1, width = 7.087, height = 8.858, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "FigS1_QC_scatter.png"), figS1, width = 7.087, height = 8.858, dpi = 300, device = ragg::agg_png)
message("Fig S1 saved (legend points size 4).")
