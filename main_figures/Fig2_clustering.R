###############################################################################
# Figure 2: RPCA Cluster Annotation & Table S2
# Depends on checkpoint_integrated.rds (from Fig1_QC.R)
###############################################################################

library(Seurat)
library(ggplot2)
library(patchwork)
library(gridExtra)
library(grid)
library(gtable)

DATA_DIR <- "D:/data/GSE146285/results"
OUT_DIR  <- "D:/openclaw_workspace/figures_pub/output"

COND_COLORS <- c("Sham" = "#4DBBD5", "IR" = "#E64B35", "MI" = "#00A087")

theme_pub <- theme_bw(base_size = 10, base_family = "serif") +
  theme(
    panel.grid.minor  = element_blank(),
    panel.grid.major  = element_line(linewidth = 0.2, color = "#E0E0E0"),
    strip.background  = element_rect(fill = "#F5F5F5"),
    strip.text        = element_text(size = 10, face = "bold"),
    plot.title        = element_text(size = 11, face = "bold"),
    plot.subtitle     = element_text(size = 9, color = "#555555"),
    legend.position   = "right",
    legend.title      = element_blank(),
    legend.key.size   = unit(0.4, "cm"),
    legend.text       = element_text(size = 9)
  )

# ========================== 1. Load & Cluster ================================
message("=== Loading RPCA integrated object ===")
checkpoint_file <- file.path(OUT_DIR, "checkpoint_integrated.rds")
if (!file.exists(checkpoint_file)) {
  stop("checkpoint_integrated.rds not found. Run Fig1_QC.R first.")
}
integrated <- readRDS(checkpoint_file)

# Re-run ScaleData + PCA + UMAP (not saved in checkpoint)
DefaultAssay(integrated) <- "integrated"
NPCS_RPCA <- 50
integrated <- ScaleData(integrated, verbose = FALSE)
integrated <- RunPCA(integrated, npcs = NPCS_RPCA, verbose = FALSE)
integrated <- RunUMAP(integrated, reduction = "pca", dims = 1:NPCS_RPCA, verbose = FALSE)

# Register integrated.rpca reduction
integrated[["integrated.rpca"]] <- integrated[["pca"]]

# Clustering
message("=== Clustering ===")
integrated <- FindNeighbors(integrated, reduction = "integrated.rpca", dims = 1:30)
integrated <- FindClusters(integrated, resolution = 0.4)
integrated$seurat_clusters <- factor(integrated$integrated_snn_res.0.4, levels = 0:11)

# Cell type annotation
cluster_labels <- c(
  "0"  = "CM1",  "1"  = "CM2",  "2"  = "CM3",
  "3"  = "MP",   "4"  = "EC",   "5"  = "FB",
  "6"  = "MP-inflammatory", "7"  = "CM4",
  "8"  = "T cells", "9"  = "CM-stressed",
  "10" = "CM-ischemic", "11" = "Pericytes"
)
integrated@meta.data$celltype <- cluster_labels[as.character(integrated$seurat_clusters)]

ct_colors <- c(
  "CM1"                = "#E64B35",
  "CM2"                = "#E41A1C",
  "CM3"                = "#D62728",
  "CM4"                = "#C62828",
  "CM-stressed"        = "#A23B72",
  "CM-ischemic"        = "#67001F",
  "EC"                 = "#00A087",
  "FB"                 = "#4DBBD5",
  "MP"                 = "#C4961A",
  "MP-inflammatory"    = "#F18F01",
  "T cells"            = "#3C5488",
  "Pericytes"          = "#B0B0B0"
)

nclust <- length(levels(integrated$seurat_clusters))
message(sprintf("Clustering done: res=0.4, %d clusters", nclust))

# Cluster counts
cat("\n=== Cells per cluster ===\n")
tbl_cl <- table(integrated$seurat_clusters)
print(tbl_cl)
cat(sprintf("Min: %d | Median: %.0f | Max: %d\n", min(tbl_cl), median(tbl_cl), max(tbl_cl)))

# UMAP coordinates (from existing reduction)
umap_rpca <- as.data.frame(integrated@reductions$umap@cell.embeddings)
colnames(umap_rpca) <- c("UMAP1", "UMAP2")
umap_rpca$Condition  <- integrated$condition
umap_rpca$Sample     <- integrated$sample
umap_rpca$CellType   <- integrated$celltype
umap_rpca$Cluster    <- integrated$seurat_clusters

# ========================== 2. Figure 2 ======================================
message("=== Figure 2: Cluster Annotation ===")

ct_centroids <- aggregate(cbind(UMAP1, UMAP2) ~ CellType, data = umap_rpca, FUN = median)

# A: UMAP by annotated cluster
p2A <- ggplot(umap_rpca, aes(x = UMAP1, y = UMAP2, color = CellType)) +
  geom_point(size = 0.3, alpha = 0.7, stroke = 0) +
  ggrepel::geom_text_repel(data = ct_centroids, aes(label = CellType),
                           color = "black", fontface = "bold", size = 2.8,
                           box.padding = 0.5, max.overlaps = 20, force = 3) +
  scale_color_manual(values = ct_colors) +
  labs(title = "A  RPCA UMAP — 12 Clusters",
       subtitle = sprintf("res=0.4 | %d cells | integrated.rpca", ncol(integrated)),
       x = "UMAP 1", y = "UMAP 2") +
  theme_pub + theme(legend.position = "none")

# B: Split UMAP by Condition
p2B <- ggplot(umap_rpca, aes(x = UMAP1, y = UMAP2, color = Condition)) +
  geom_point(size = 0.5, alpha = 0.8, stroke = 0) +
  scale_color_manual(values = COND_COLORS) +
  facet_wrap(~ Condition, ncol = 3) +
  labs(title = "B  UMAP by Condition", x = "UMAP 1", y = "UMAP 2") +
  theme_pub + theme(legend.position = "none",
                     strip.text = element_text(size = 9, face = "bold"))

# C: DotPlot
DefaultAssay(integrated) <- "RNA"
canonical_markers <- c(
  "Myh6", "Myh7", "Ttn", "Actc1", "Nppa", "Nppb",  # CM
  "Pecam1", "Cdh5", "Kdr", "Emcn",                    # EC
  "Col1a1", "Col1a2", "Postn", "Dcn", "Fn1",         # FB
  "Cd68", "Lyz2", "Ccr2",                              # MP
  "Cd3d",                                               # T
  "Acta2", "Rgs5", "Pdgfrb"                            # Pericyte
)
canonical_markers <- intersect(canonical_markers, rownames(integrated))

ct_short <- c(
  "0" = "0\nCM1",   "1" = "1\nCM2",   "2" = "2\nCM3",
  "3" = "3\nMP",    "4" = "4\nEC",    "5" = "5\nFB",
  "6" = "6\nMP-inf", "7" = "7\nCM4",  "8" = "8\nT",
  "9" = "9\nCM-str", "10" = "10\nCM-isc", "11" = "11\nPeri"
)

p2C <- DotPlot(integrated, features = canonical_markers, cols = c("lightgrey", "red")) +
  scale_y_discrete(limits = as.character(0:11), labels = ct_short) +
  RotatedAxis() + coord_flip() +
  labs(title = "C  Canonical Marker Dot Plot",
       x = NULL, y = NULL) +
  theme(axis.text.x = element_text(size = 7, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 8),
        plot.title = element_text(size = 11, face = "bold", hjust = 0))

# D: Cell proportion by condition
prop_df <- as.data.frame(table(integrated$celltype, integrated$condition))
colnames(prop_df) <- c("CellType", "Condition", "Count")
cond_totals <- tapply(prop_df$Count, prop_df$Condition, sum)
prop_df$Pct <- prop_df$Count / cond_totals[as.character(prop_df$Condition)]
prop_df$CellType <- factor(prop_df$CellType, levels = names(ct_colors))

p2D <- ggplot(prop_df, aes(x = Condition, y = Pct, fill = CellType)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = ct_colors) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  labs(title = "D  Cell Type Proportion by Condition",
       x = NULL, y = "Proportion") +
  theme_pub + theme(legend.key.size = unit(0.3, "cm"),
                     legend.text = element_text(size = 7),
                     legend.title = element_blank(),
                     plot.title = element_text(size = 11, face = "bold", hjust = 0))

# E: FeaturePlot Nppa + Nppb
Idents(integrated) <- "seurat_clusters"
p2E <- FeaturePlot(integrated, features = c("Nppa", "Nppb"), ncol = 2,
                   cols = c("lightgrey", "red"), max.cutoff = 5, combine = TRUE) &
  theme_pub & theme(plot.title = element_text(size = 10, face = "italic"),
                    axis.text = element_text(size = 6),
                    axis.title = element_text(size = 7))
p2E_title <- ggplot() + theme_void() +
  labs(title = "E  Stressed CM Markers: Nppa & Nppb") +
  theme(plot.title = element_text(size = 11, face = "bold", hjust = 0),
        plot.margin = margin(0, 0, 2, 0))
p2E <- wrap_plots(p2E_title, p2E, ncol = 1, heights = c(0.04, 1))

# F: FeaturePlot Acta2 + Pdgfrb
p2F <- FeaturePlot(integrated, features = c("Acta2", "Pdgfrb"), ncol = 2,
                   cols = c("lightgrey", "red"), max.cutoff = 5, combine = TRUE) &
  theme_pub & theme(plot.title = element_text(size = 10, face = "italic"),
                    axis.text = element_text(size = 6),
                    axis.title = element_text(size = 7))
p2F_title <- ggplot() + theme_void() +
  labs(title = "F  Pericyte/Ischemic Markers: Acta2 & Pdgfrb") +
  theme(plot.title = element_text(size = 11, face = "bold", hjust = 0),
        plot.margin = margin(0, 0, 2, 0))
p2F <- wrap_plots(p2F_title, p2F, ncol = 1, heights = c(0.04, 1))

# Assemble Figure 2
fig2 <- wrap_plots(
  wrap_plots(p2A, ncol = 1),
  wrap_plots(p2B, ncol = 1),
  wrap_plots(p2C, ncol = 1),
  wrap_plots(p2D, p2E, ncol = 2, widths = c(0.6, 1)),
  wrap_plots(p2F, ncol = 1),
  ncol = 1, heights = c(1.4, 0.85, 1.8, 1.1, 0.7)
) +
  plot_annotation(
    title = "Figure 2 | RPCA Integration — 12 Clusters (11 Cell Types)",
    subtitle = sprintf("GSE146285 Mouse Heart IRI | %d cells, 21 samples | integrated.rpca dims 1:30",
                       ncol(integrated)),
    caption = NULL,
    theme = theme(plot.title = element_text(size = 13, face = "bold"),
                  plot.subtitle = element_text(size = 9, color = "#555555"))
  )

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(OUT_DIR, "Fig2_cluster_annotation_final.pdf"), fig2,
       width = 14, height = 16, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig2_cluster_annotation_final.png"), fig2,
       width = 14, height = 16, dpi = 300)
message("=== Figure 2 saved ===")

# ========================== 2b. Verify disputed clusters (3/4/7) =============
message("=== Verifying clusters 3/4/7 (re-annotated) ===")

DefaultAssay(integrated) <- "RNA"
Idents(integrated) <- "seurat_clusters"

focus_genes <- c(
  "Pecam1", "Cdh5", "Kdr", "Emcn",
  "Col1a1", "Col1a2", "Postn", "Dcn",
  "Cd68", "Lyz2", "Ccr2",
  "Myh6", "Ttn", "Nppa", "Nppb",
  "Acta2", "Rgs5", "Pdgfrb"
)
focus_genes <- intersect(focus_genes, rownames(integrated))

p_verify <- DotPlot(integrated, features = focus_genes, cols = c("lightgrey", "red")) +
  RotatedAxis() + coord_flip() +
  scale_y_discrete(limits = as.character(0:11)) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(size = 8, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 9))

ggsave(file.path(OUT_DIR, "Fig2_dotplot_verification.pdf"), p_verify,
       width = 12, height = 8, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig2_dotplot_verification.png"), p_verify,
       width = 12, height = 8, dpi = 200)

# Print per-cluster expression summary from DotPlot data
dp_data <- DotPlot(integrated, features = focus_genes)$data
cat("\n=== Avg. Expression: C3/4/7 x key markers ===\n")
for (cl_id in c("3", "4", "7")) {
  sub <- dp_data[dp_data$id == cl_id, ]
  sub <- sub[order(-sub$avg.exp.scaled), ]
  cat(sprintf("\nCluster %s:\n", cl_id))
  top <- head(sub, 5)
  for (i in seq_len(nrow(top))) {
    cat(sprintf("  %-10s  avg=%.3f  scaled=%.2f  pct=%.0f%%\n",
                top$features.plot[i], top$avg.exp[i],
                top$avg.exp.scaled[i], top$pct.exp[i]))
  }
}

# ========================== 3. Table S2: Cluster Markers =====================
message("=== Table S2: FindAllMarkers ===")

integrated <- JoinLayers(integrated, assay = "RNA")

all_markers <- FindAllMarkers(
  object = integrated,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  test.use = "wilcox"
)

# Filter: FDR < 0.05, remove mt-genes, pseudogenes, housekeeping
markers_filt <- all_markers[all_markers$p_val_adj < 0.05, ]
mt_pattern  <- grepl("^mt", markers_filt$gene, ignore.case = TRUE)
pseudo_pat  <- grepl("^Gm[0-9]|^A[0-9].*Rik$|^[0-9]+-", markers_filt$gene)
hk_genes    <- markers_filt$gene %in% c("Hbb", "Hba", "Actb", "Gapdh")
markers_filt <- markers_filt[!mt_pattern & !pseudo_pat & !hk_genes, ]
message(sprintf("After filtering: %d markers (was %d)", nrow(markers_filt), nrow(all_markers)))

# Top 10 per cluster
top10 <- do.call(rbind, by(markers_filt, markers_filt$cluster, function(df) {
  df <- df[order(-df$avg_log2FC), ]
  df[1:min(10, nrow(df)), ]
}))
rownames(top10) <- NULL

top10$CellType <- cluster_labels[as.character(top10$cluster)]

tbl_s2 <- data.frame(
  CellType        = top10$CellType,
  Cluster         = top10$cluster,
  Gene            = top10$gene,
  Avg_log2FC      = round(top10$avg_log2FC, 4),
  FDR             = format(top10$p_val_adj, digits = 3, scientific = TRUE),
  Pct_in_cluster  = round(top10$pct.1, 3),
  Pct_background  = round(top10$pct.2, 3),
  stringsAsFactors = FALSE
)

write.csv(tbl_s2, file.path(OUT_DIR, "TableS2_cluster_top10_markers.csv"), row.names = FALSE)

# Check cluster coverage
cat("\n=== Markers per cluster after filtering ===\n")
n_per_cl <- table(top10$cluster)
print(n_per_cl)
missing10 <- names(n_per_cl)[n_per_cl < 10]
if (length(missing10) > 0) {
  cat(sprintf("WARNING — fewer than 10 markers in clusters: %s\n",
              paste(missing10, collapse = ", ")))
}
message(sprintf("Table S2 saved: %d markers, %d clusters",
                nrow(tbl_s2), length(unique(tbl_s2$Cluster))))

cat("\n=== Session Info ===\n")
si <- sessionInfo()
message(sprintf("R %s | Seurat %s", si$R.version$version.string, packageVersion("Seurat")))
