###############################################################################
# Supplement Batch 1: Fig S1 (QC scatter) + Fig S2 (pre-RPCA UMAP)
# Depends on: step2_seurat_raw.Rds, step4_clean.Rds, step3_doublets.Rds
# Output: output/supplement/FigS1_QC_scatter.pdf|png
#         output/supplement/FigS2_preRPCA_UMAP.pdf|png
###############################################################################

library(Seurat)
library(ggplot2)
library(patchwork)

DATA_DIR <- "D:/data/GSE146285/results"
OUT_DIR  <- "D:/openclaw_workspace/figures_pub/output/supplement"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

COND_COLORS <- c("Sham" = "#4DBBD5", "IR" = "#E64B35", "MI" = "#00A087")
MIN_NCOUNT   <- 500
MIN_NFEATURE <- 200
MAX_MT_PCT   <- 15

theme_pub <- theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.2, color = "#E0E0E0"),
        strip.background = element_rect(fill = "#F5F5F5"),
        strip.text = element_text(size = 9, face = "bold"),
        plot.title = element_text(size = 10, face = "bold"),
        plot.subtitle = element_text(size = 8, color = "#555555"))

# ===========================================================================
# Fig S1: Pre-filter QC — joint scatter of nCount / nFeature / %MT
# Replicates Fig1 Panel A but as standalone 3-panel supplementary figure
# ===========================================================================
message("=== Fig S1: Pre-filter QC scatter ===")

raw <- readRDS(file.path(DATA_DIR, "step2_seurat_raw.Rds"))
raw$condition <- factor(raw$condition, levels = c("Sham", "IR", "MI"))

pS1a <- ggplot(raw@meta.data, aes(x = nCount_RNA, y = nFeature_RNA, color = condition)) +
  geom_point(size = 0.15, alpha = 0.4, stroke = 0) +
  scale_x_log10(breaks = c(100, 500, 1000, 5000, 20000),
                labels = c("100","500","1k","5k","20k")) +
  scale_y_log10() +
  geom_vline(xintercept = MIN_NCOUNT, linetype = "dashed", color = "#E64B35", linewidth = 0.4) +
  geom_hline(yintercept = MIN_NFEATURE, linetype = "dashed", color = "#E64B35", linewidth = 0.4) +
  scale_color_manual(values = COND_COLORS) +
  labs(x = "Read counts (log10)", y = "Genes detected (log10)") +
  theme_pub + theme(legend.position = "none")

pS1b <- ggplot(raw@meta.data, aes(x = nCount_RNA, y = percent.mt, color = condition)) +
  geom_point(size = 0.15, alpha = 0.4, stroke = 0) +
  scale_x_log10(breaks = c(100, 500, 1000, 5000, 20000),
                labels = c("100","500","1k","5k","20k")) +
  geom_vline(xintercept = MIN_NCOUNT, linetype = "dashed", color = "#E64B35", linewidth = 0.4) +
  geom_hline(yintercept = MAX_MT_PCT, linetype = "dashed", color = "#E64B35", linewidth = 0.4) +
  scale_color_manual(values = COND_COLORS) +
  labs(x = "Read counts (log10)", y = "% Mitochondrial") +
  theme_pub + theme(legend.position = "none")

pS1c <- ggplot(raw@meta.data, aes(x = nFeature_RNA, y = percent.mt, color = condition)) +
  geom_point(size = 0.15, alpha = 0.4, stroke = 0) +
  scale_x_log10(breaks = c(100, 200, 500, 1000, 3000, 7000),
                labels = c("100","200","500","1k","3k","7k")) +
  geom_vline(xintercept = MIN_NFEATURE, linetype = "dashed", color = "#E64B35", linewidth = 0.4) +
  geom_hline(yintercept = MAX_MT_PCT, linetype = "dashed", color = "#E64B35", linewidth = 0.4) +
  scale_color_manual(values = COND_COLORS) +
  labs(x = "Genes detected (log10)", y = "% Mitochondrial") +
  theme_pub

figS1 <- wrap_plots(pS1a, pS1b, pS1c, ncol = 1) +
  plot_annotation(
    title = "Supplementary Figure S1 | Pre-filter Quality Control",
    subtitle = sprintf("GSE146285 — %d cells pre-filter | Cutoffs: reads >= %d, genes >= %d, %%MT <= %d%%",
                       ncol(raw), MIN_NCOUNT, MIN_NFEATURE, MAX_MT_PCT),
    theme = theme(plot.title = element_text(size = 12, face = "bold"),
                  plot.subtitle = element_text(size = 8, color = "#555555")))

ggsave(file.path(OUT_DIR, "FigS1_QC_scatter.pdf"), figS1, width = 8, height = 10)
ggsave(file.path(OUT_DIR, "FigS1_QC_scatter.png"), figS1, width = 8, height = 10, dpi = 300)
message("Fig S1 saved.")

# ===========================================================================
# Fig S2: Pre-RPCA UMAP by sample (no batch correction)
# Replicates Fig1 Panel F — shows strong sample-driven clustering
# ===========================================================================
message("=== Fig S2: Pre-RPCA UMAP by sample ===")

clean <- readRDS(file.path(DATA_DIR, "step4_clean.Rds"))
dbl   <- readRDS(file.path(DATA_DIR, "step3_doublets.Rds"))
raw_mat_list <- readRDS(file.path(DATA_DIR, "step1_raw_matrix.Rds"))

# Rebuild obj (same as Fig1_QC.R lines 275-398)
suppressPackageStartupMessages(library(SoupX))
suppressPackageStartupMessages(library(Matrix))

soup_toc <- raw_mat_list$matrix
soup_pod <- GetAssayData(clean, layer = "counts")
common_cells <- intersect(colnames(soup_toc), colnames(soup_pod))
common_genes <- intersect(rownames(soup_toc), rownames(soup_pod))
soup_toc <- soup_toc[common_genes, , drop = FALSE]
soup_pod <- soup_pod[common_genes, common_cells, drop = FALSE]

sc <- SoupChannel(soup_toc, soup_pod, calcSoupProfile = FALSE)
sc <- estimateSoup(sc, soupRange = c(0, 100), keepDroplets = FALSE)
common_dbl_cells <- intersect(common_cells, colnames(dbl))
if (length(common_dbl_cells) > 0 && "seurat_clusters" %in% colnames(dbl@meta.data)) {
  clust_labels <- setNames(dbl$seurat_clusters, colnames(dbl))
  clust_labels <- clust_labels[common_cells]
  clust_labels <- as.character(clust_labels)
  clust_labels[is.na(clust_labels)] <- "Unknown"
  sc <- setClusters(sc, clust_labels)
}
sc <- autoEstCont(sc, forceAccept = TRUE)
soup_adj <- adjustCounts(sc)

common_adj <- intersect(colnames(soup_adj), colnames(clean))
counts_fixed <- soup_adj[, common_adj, drop = FALSE]
if (!inherits(counts_fixed, "dgCMatrix")) counts_fixed <- as(counts_fixed, "dgCMatrix")

obj <- CreateSeuratObject(counts = counts_fixed,
                           meta.data = clean@meta.data[common_adj, , drop = FALSE])
obj$percent.mt <- PercentageFeatureSet(obj, pattern = "^mt-")
obj$condition  <- factor(obj$condition, levels = c("Sham", "IR", "MI"))

SAMPLE_ORDER <- c(paste0("Sham", 1:8), paste0("IR", 1:9), paste0("MI", 1:5))
obj$sample <- factor(paste0(obj$condition, gsub(".*(\\d+).*", "\\1", obj$timepoint)),
                     levels = intersect(SAMPLE_ORDER,
                                        unique(paste0(obj$condition,
                                               gsub(".*(\\d+).*", "\\1", obj$timepoint)))))

# Remove doublets
dbl_cells <- intersect(colnames(obj), colnames(dbl))
obj$scDblFinder.class <- dbl$scDblFinder_class[dbl_cells]
obj <- subset(obj, subset = scDblFinder.class == "singlet")
message(sprintf("Post-doublet removal: %d cells", ncol(obj)))

# Norm + PCA + UMAP (pre-RPCA, no integration)
DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 30, verbose = FALSE)
obj <- RunUMAP(obj, reduction = "pca", dims = 1:30, verbose = FALSE)

umap_df <- as.data.frame(obj@reductions$umap@cell.embeddings)
umap_df$Sample <- obj$sample
umap_df$Condition <- obj$condition

sample_colors <- c(
  "Sham1"="#2166AC","Sham2"="#4393C3","Sham3"="#6BACD0","Sham4"="#92C5DE",
  "Sham5"="#B2D8EC","Sham6"="#BFD3E6","Sham7"="#9BB5D4","Sham8"="#7496C1",
  "IR1"="#B2182B","IR2"="#D12E3E","IR3"="#E65A4E","IR4"="#F48462",
  "IR5"="#F8A87D","IR6"="#FCCA9E","IR7"="#FDE3BF","IR8"="#FEF0D9","IR9"="#FFF5EB",
  "MI1"="#1B7837","MI2"="#369550","MI3"="#52AD6A","MI4"="#74C587","MI5"="#99D8A4"
)

figS2 <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = Sample)) +
  geom_point(size = 0.5, alpha = 0.7, stroke = 0) +
  scale_color_manual(values = sample_colors) +
  labs(title = "Supplementary Figure S2 | Pre-RPCA UMAP by Sample",
       subtitle = sprintf("%d cells | %d samples | No batch correction | SORT-seq pooled design",
                          ncol(obj), length(unique(obj$sample))),
       x = "UMAP 1", y = "UMAP 2") +
  theme_pub + theme(legend.position = "none")

ggsave(file.path(OUT_DIR, "FigS2_preRPCA_UMAP.pdf"), figS2, width = 10, height = 8)
ggsave(file.path(OUT_DIR, "FigS2_preRPCA_UMAP.png"), figS2, width = 10, height = 8, dpi = 300)
message("Fig S2 saved.")

message("\n=== Batch 1 complete: S1 + S2 ===")
