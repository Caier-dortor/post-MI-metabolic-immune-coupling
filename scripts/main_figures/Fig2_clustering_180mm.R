###############################################################################
# Figure 2: RPCA Cluster Annotation & Table S2
# Depends on checkpoint_integrated.rds (from Fig1_QC.R)
#
# ---- 180 mm typesetting (Frontiers in Immunology full page width) ------------
# Derived from scripts/Fig2_clustering.R. DATA, STATISTICS, GENE NAMES AND EVERY
# SCIENTIFIC RESULT ARE UNCHANGED - only typography/canvas/layout are touched.
#
# Mechanism: ggplot2 theme font sizes are ABSOLUTE points independent of the
# device, so the canvas is shrunk from 14 in to 180 mm (7.087 in) while the text
# keeps its point size: every glyph becomes ~2x larger relative to the figure.
#   * base_size 10.5 -> derived axis.text 8.4 pt (>= 8 pt floor)
#   * every element_text(size = 6/7) -> 8.2 pt
#   * text geoms use MILLIMETRES: 8 pt = 2.83 mm (ggrepel labels 2.8 -> 2.9 mm)
#   * geom_point / linewidth are absolute mm -> shrunk ~0.5x
#   * canvas 7.087 x 9.44 in (180 x 239.8 mm); panel heights re-balanced
#   * DotPlot un-flipped (genes along the bottom, clusters down the side) so the
#     21 marker labels keep 8.2 pt without colliding at 180 mm
#
# ---- r9: 14-cluster recalibration (2026-09-14) -------------------------------
# The re-QC'd object (6,234 cells, after correcting the 148 rescued CM cells)
# stably resolves 14 Louvain communities at res=0.4 (was 12 on the erroneous
# 6,108-cell object). Each of the 14 clusters is now annotated by canonical
# marker evidence (see _diag_c12_13 / _diag_cl810 / _diag_cl10neu logs):
#   cl10 = Neutrophils (Cxcr2/Ncf1/Lcn2/S100a6 hi, Cd68/Lyz2 lo, IR-enriched)
#   cl12 = Myofibroblasts (Col1a2/Col3a1/Acta2 hi, 98.6% MI)
#   cl13 = MP-proliferating (Cd68/Spp1/Mki67/Top2a hi)
#   cl11 = CM-mature (Myh6/Tnnt2/Ttn hi, Sham-enriched)
#   cl7  = CM-stressed (Nppa/Nppb/Ankrd1 hi)
# No pericyte cluster survives: Rgs5 marks EC (pct 20.4%), Pdgfrb marks
# FB-resting/EC and is near-absent in MyoFB (pct 1.4%) -> both dropped;
# cl12 is best resolved by Acta2 + Col3a1.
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

theme_pub <- theme_bw(base_size = 10.5, base_family = "serif") +
  theme(
    panel.grid.minor  = element_blank(),
    panel.grid.major  = element_line(linewidth = 0.15, color = "#E0E0E0"),
    strip.background  = element_rect(fill = "#F5F5F5"),
    strip.text        = element_text(size = 8.4, face = "bold"),
    axis.text         = element_text(size = 8.4),
    axis.title        = element_text(size = 9),
    plot.title        = element_text(size = 9.5, face = "bold"),
    plot.subtitle     = element_text(size = 8, color = "#555555"),
    legend.position   = "right",
    legend.title      = element_blank(),
    legend.key.size   = unit(0.22, "cm"),
    legend.text       = element_text(size = 8.2),
    plot.margin       = margin(3, 3, 3, 3)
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
integrated <- FindClusters(integrated, graph.name = "integrated_snn", resolution = 0.4)
# r9: accept all 14 communities (was factor(..., levels = 0:11) which silently
# dropped clusters 12/13 as NA -> 133 cells lost + DotPlot duplicate row.names).
integrated$seurat_clusters <- factor(integrated$integrated_snn_res.0.4, levels = 0:13)

# Cell type annotation (14 clusters, marker-calibrated)
cluster_labels <- c(
  "0"  = "CM1",
  "1"  = "CM2",
  "2"  = "FB",
  "3"  = "MP",
  "4"  = "CM3",
  "5"  = "EC",
  "6"  = "CM4",
  "7"  = "CM-stressed",
  "8"  = "T cells",
  "9"  = "FB-resting",
  "10" = "Neutrophils",
  "11" = "CM-mature",
  "12" = "Myofibroblasts",
  "13" = "MP-proliferating"
)
integrated@meta.data$celltype <- cluster_labels[as.character(integrated$seurat_clusters)]

ct_colors <- c(
  "CM1"               = "#E41A1C",
  "CM2"               = "#F8766D",
  "CM3"               = "#C62828",
  "CM4"               = "#B2182B",
  "CM-stressed"       = "#A23B72",
  "CM-mature"         = "#67001F",
  "FB"                = "#4DBBD5",
  "FB-resting"        = "#3C8DBC",
  "Myofibroblasts"    = "#1F5C99",
  "MP"                = "#C4961A",
  "MP-proliferating"  = "#F18F01",
  "EC"                = "#00A087",
  "T cells"           = "#3C5488",
  "Neutrophils"       = "#7570B3"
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
# 180 mm: points 0.3 -> 0.16 mm; centroid labels 2.8 -> 2.9 mm (= 8.2 pt)
p2A <- ggplot(umap_rpca, aes(x = UMAP1, y = UMAP2, color = CellType)) +
  geom_point(size = 0.16, alpha = 0.7, stroke = 0) +
  ggrepel::geom_text_repel(data = ct_centroids, aes(label = CellType),
                           color = "black", fontface = "bold", size = 2.9,
                           box.padding = 0.35, max.overlaps = 20, force = 3) +
  scale_color_manual(values = ct_colors) +
  labs(title = "A  RPCA UMAP \u2014 14 Clusters",
       subtitle = sprintf("res=0.4 | %d cells | integrated.rpca", ncol(integrated)),
       x = "UMAP 1", y = "UMAP 2") +
  theme_pub + theme(legend.position = "none")

# B: Split UMAP by Condition
p2B <- ggplot(umap_rpca, aes(x = UMAP1, y = UMAP2, color = Condition)) +
  geom_point(size = 0.22, alpha = 0.8, stroke = 0) +
  scale_color_manual(values = COND_COLORS) +
  facet_wrap(~ Condition, ncol = 3) +
  labs(title = "B  UMAP by Condition", x = "UMAP 1", y = "UMAP 2") +
  theme_pub + theme(legend.position = "none",
                     strip.text = element_text(size = 8.4, face = "bold"))

# C: DotPlot
DefaultAssay(integrated) <- "RNA"
canonical_markers <- c(
  "Myh6", "Myh7", "Ttn", "Actc1", "Nppa", "Nppb",  # CM
  "Pecam1", "Cdh5", "Kdr", "Emcn",                    # EC
  "Col1a1", "Col1a2", "Postn", "Dcn", "Fn1",         # FB
  "Cd68", "Lyz2", "Ccr2",                              # MP
  "Cd3d",                                               # T
  "Cxcr2", "Lcn2", "Ncf1",                             # Neutrophil
  "Acta2", "Col3a1",                                          # Myofibroblast
  "Mki67", "Top2a"                                     # Proliferation
)
canonical_markers <- intersect(canonical_markers, rownames(integrated))

# 180 mm: single-line cluster labels - the original two-line "0\nCM1" variants
# need ~19 pt of row pitch, which collides once the panel is only 2.6 in tall.
# Same text, newline removed only.
ct_short <- c(
  "0" = "0 CM1",   "1" = "1 CM2",   "2" = "2 FB",
  "3" = "3 MP",    "4" = "4 CM3",   "5" = "5 EC",
  "6" = "6 CM4",   "7" = "7 CM-str", "8" = "8 T",
  "9" = "9 FB-rest", "10" = "10 Neutro", "11" = "11 CM-mat",
  "12" = "12 MyoFB", "13" = "13 MP-prol"
)
# Cluster 0 at the top (bottom-up discrete axis reversed); labels reordered to match.
ct_order <- as.character(13:0)

# 180 mm: no coord_flip() - markers run along the bottom at 45 deg (needs
# ~5.4 in of the 7.087 in width) instead of rows down a 2.6 in tall panel.
# dot.scale 6 -> 3 mm so the largest dot stays inside its 11 pt row.
p2C <- DotPlot(integrated, features = canonical_markers, cols = c("lightgrey", "red"),
               dot.scale = 3) +
  scale_y_discrete(limits = ct_order, labels = ct_short[ct_order]) +
  labs(title = "C  Canonical Marker Dot Plot",
       x = NULL, y = NULL) +
  theme(axis.text.x = element_text(size = 8.2, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 8.2),
        legend.title = element_text(size = 8.4),
        legend.text  = element_text(size = 8.2),
        legend.key.size = unit(0.22, "cm"),
        plot.title  = element_text(size = 9.5, face = "bold", hjust = 0),
        plot.margin = margin(3, 3, 3, 3))

# D: Cell proportion by condition
prop_df <- as.data.frame(table(integrated$celltype, integrated$condition))
colnames(prop_df) <- c("CellType", "Condition", "Count")
cond_totals <- tapply(prop_df$Count, prop_df$Condition, sum)
prop_df$Pct <- prop_df$Count / cond_totals[as.character(prop_df$Condition)]
prop_df$CellType <- factor(prop_df$CellType, levels = names(ct_colors))

# r11: compact 2-column legend with short names matching Panel C rows; the
# 14-row single-column legend overflowed its panel and jammed against the
# Panel C x-axis labels above.
ct_legend_short <- c(
  "CM1" = "CM1", "CM2" = "CM2", "CM3" = "CM3", "CM4" = "CM4",
  "CM-stressed" = "CM-str", "CM-mature" = "CM-mat",
  "FB" = "FB", "FB-resting" = "FB-rest", "Myofibroblasts" = "MyoFB",
  "MP" = "MP", "MP-proliferating" = "MP-prol", "EC" = "EC",
  "T cells" = "T cells", "Neutrophils" = "Neutro"
)

p2D <- ggplot(prop_df, aes(x = Condition, y = Pct, fill = CellType)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = ct_colors,
                    labels = unname(ct_legend_short[levels(prop_df$CellType)]),
                    guide = guide_legend(ncol = 2, byrow = TRUE)) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  labs(title = "D  Cell Type Proportion",
       x = NULL, y = "Proportion") +
  theme_pub + theme(legend.key.size = unit(0.2, "cm"),
                     legend.text = element_text(size = 8.2),
                     legend.spacing.y = unit(0.02, "cm"),
                     legend.title = element_blank(),
                     plot.margin = margin(10, 3, 3, 3),
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0))

# E: FeaturePlot Nppa + Nppb
Idents(integrated) <- "seurat_clusters"
p2E <- FeaturePlot(integrated, features = c("Nppa", "Nppb"), ncol = 2,
                   cols = c("lightgrey", "red"), max.cutoff = 5, combine = TRUE) &
  theme_pub & theme(plot.title = element_text(size = 9.5, face = "italic"),
                    axis.text = element_text(size = 8.2),
                    axis.title = element_text(size = 9)) &
  # small panels: default ~6 x-ticks collide at 8.2 pt
  scale_x_continuous(n.breaks = 3)
p2E_title <- ggplot() + theme_void() +
  labs(title = "E  Stressed CM Markers: Nppa & Nppb") +
  theme(plot.title = element_text(size = 9.5, face = "bold", hjust = 0),
        plot.margin = margin(0, 0, 2, 0))
# 180 mm: title strip 0.04 -> 0.16 of the row so the 9.5 pt title fits.
p2E <- wrap_plots(p2E_title, p2E, ncol = 1, heights = c(0.16, 1))

# F: FeaturePlot Acta2 + Col3a1
p2F <- FeaturePlot(integrated, features = c("Acta2", "Col3a1"), ncol = 2,
                   cols = c("lightgrey", "red"), max.cutoff = 5, combine = TRUE) &
  theme_pub & theme(plot.title = element_text(size = 9.5, face = "italic"),
                    axis.text = element_text(size = 8.2),
                    axis.title = element_text(size = 9))
p2F_title <- ggplot() + theme_void() +
  labs(title = "F  Myofibroblast Markers: Acta2 & Col3a1") +
  theme(plot.title = element_text(size = 9.5, face = "bold", hjust = 0),
        plot.margin = margin(0, 0, 2, 0))
p2F <- wrap_plots(p2F_title, p2F, ncol = 1, heights = c(0.16, 1))

# Assemble Figure 2 - 180 mm x 239.8 mm
fig2 <- wrap_plots(
  wrap_plots(p2A, ncol = 1),
  wrap_plots(p2B, ncol = 1),
  wrap_plots(p2C, ncol = 1),
  wrap_plots(p2D, p2E, ncol = 2, widths = c(0.6, 1)),
  wrap_plots(p2F, ncol = 1),
  ncol = 1, heights = c(1.30, 0.78, 1.72, 1.25, 0.95)
) +
  plot_annotation(
    title = "Figure 2 | RPCA Integration \u2014 14 Clusters (14 Cell Types)",
    subtitle = sprintf("GSE146285 Mouse Heart IRI | %d cells, 21 samples | integrated.rpca dims 1:30",
                       ncol(integrated)),
    caption = NULL,
    theme = theme(plot.title = element_text(size = 10, face = "bold"),
                  plot.subtitle = element_text(size = 8, color = "#555555"))
  )

FIG_DIR <- file.path(OUT_DIR, "Frontiers")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# One-time backup of the pre-180 mm render (idempotent).
for (ext in c("pdf", "png")) {
  f_now <- file.path(FIG_DIR, paste0("Fig2_cluster_annotation.", ext))
  f_bak <- file.path(FIG_DIR, paste0("Fig2_cluster_annotation_14in.", ext))
  if (file.exists(f_now) && !file.exists(f_bak)) {
    file.copy(f_now, f_bak, overwrite = FALSE)
    message("Backed up ", f_now, " -> ", f_bak)
  }
}

# 180 mm x 239.8 mm (Frontiers full page width / max one-page height)
# r11: render to OUT_DIR first, then copy into FIG_DIR -- a PDF viewer holding
# the Frontiers file locks cairo_pdf's output stream (hit exactly that in r11).
tmp_pdf <- file.path(OUT_DIR, "Fig2_cluster_annotation_new.pdf")
tmp_png <- file.path(OUT_DIR, "Fig2_cluster_annotation_new.png")
ggsave(tmp_pdf, fig2, width = 7.087, height = 9.44, device = cairo_pdf)
ggsave(tmp_png, fig2, width = 7.087, height = 9.44, dpi = 600)
for (pair in list(
    list(tmp_pdf, file.path(FIG_DIR, "Fig2_cluster_annotation.pdf")),
    list(tmp_png, file.path(FIG_DIR, "Fig2_cluster_annotation.png")))) {
  ok <- tryCatch(file.copy(pair[[1]], pair[[2]], overwrite = TRUE),
                 error = function(e) FALSE)
  if (isTRUE(ok)) message("Copied -> ", pair[[2]])
  else warning("Could not overwrite ", pair[[2]],
               " -- close any viewer locking it; fresh copy at ", pair[[1]])
}
message("=== Figure 2 saved ===")

# ========================== 2b. Verify recalibrated clusters =================
message("=== Verifying recalibrated clusters (3 MP / 10 Neutro / 12 MyoFB / 13 MP-prol) ===")

DefaultAssay(integrated) <- "RNA"
Idents(integrated) <- "seurat_clusters"

focus_genes <- c(
  "Pecam1", "Cdh5", "Kdr", "Emcn",
  "Col1a1", "Col1a2", "Postn", "Dcn",
  "Cd68", "Lyz2", "Ccr2",
  "Myh6", "Ttn", "Nppa", "Nppb",
  "Cxcr2", "Lcn2", "Ncf1",
  "Acta2", "Col3a1",
  "Mki67", "Top2a"
)
focus_genes <- intersect(focus_genes, rownames(integrated))

p_verify <- DotPlot(integrated, features = focus_genes, cols = c("lightgrey", "red")) +
  RotatedAxis() + coord_flip() +
  scale_y_discrete(limits = as.character(0:13)) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(size = 8, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 9))

ggsave(file.path(OUT_DIR, "Fig2_dotplot_verification.pdf"), p_verify,
       width = 12, height = 8, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig2_dotplot_verification.png"), p_verify,
       width = 12, height = 8, dpi = 200)

# Print per-cluster expression summary from DotPlot data
dp_data <- DotPlot(integrated, features = focus_genes)$data
cat("\n=== Avg. Expression: recalibrated clusters x key markers ===\n")
for (cl_id in c("3", "10", "12", "13")) {
  sub <- dp_data[dp_data$id == cl_id, ]
  sub <- sub[order(-sub$avg.exp.scaled), ]
  cat(sprintf("\nCluster %s (%s):\n", cl_id, cluster_labels[cl_id]))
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

# Top 10 per cluster (FindAllMarkers, cluster-specific DE)
top10 <- do.call(rbind, by(markers_filt, markers_filt$cluster, function(df) {
  df <- df[order(-df$avg_log2FC), ]
  df[1:min(10, nrow(df)), ]
}))
rownames(top10) <- NULL
top10$MarkerClass <- "cluster-specific"

# Supplement low-depth CM clusters (0, 6) that yield no cluster-specific DE
# after mt/pseudo/hk filtering: report their top-expressed (shared CM lineage)
# genes so Table S2 covers all 14 clusters.
all_clusters <- as.character(0:13)
missing_cl <- setdiff(all_clusters, as.character(unique(top10$cluster)))
if (length(missing_cl) > 0) {
  data_mat <- GetAssayData(integrated, assay = "RNA", layer = "data")
  for (mc in missing_cl) {
    cells_in <- WhichCells(integrated, idents = mc)
    avg <- rowMeans(data_mat[, cells_in, drop = FALSE])
    avg <- sort(avg, decreasing = TRUE)
    keep <- names(avg)[!grepl("^mt", names(avg), ignore.case = TRUE) &
                       !grepl("^Gm[0-9]|^A[0-9].*Rik$|^[0-9]+-", names(avg)) &
                       !(names(avg) %in% c("Hbb", "Hba", "Actb", "Gapdh"))]
    keep <- keep[1:min(10, length(keep))]
    extra <- data.frame(
      p_val = NA_real_, avg_log2FC = NA_real_, pct.1 = NA_real_, pct.2 = NA_real_,
      p_val_adj = NA_real_, cluster = mc, gene = keep,
      MarkerClass = "shared-CM-lineage", stringsAsFactors = FALSE
    )
    top10 <- rbind(top10, extra)
  }
}

top10$CellType <- cluster_labels[as.character(top10$cluster)]

tbl_s2 <- data.frame(
  CellType        = top10$CellType,
  Cluster         = top10$cluster,
  Gene            = top10$gene,
  Avg_log2FC      = round(top10$avg_log2FC, 4),
  FDR             = format(top10$p_val_adj, digits = 3, scientific = TRUE),
  Pct_in_cluster  = round(top10$pct.1, 3),
  Pct_background  = round(top10$pct.2, 3),
  MarkerClass     = top10$MarkerClass,
  stringsAsFactors = FALSE
)

write.csv(tbl_s2, file.path(OUT_DIR, "TableS2_cluster_top10_markers.csv"), row.names = FALSE)

# Check cluster coverage
cat("\n=== Markers per cluster after filtering ===\n")
n_per_cl <- table(top10$cluster)
print(n_per_cl)
missing10 <- names(n_per_cl)[n_per_cl < 10]
if (length(missing10) > 0) {
  cat(sprintf("WARNING - fewer than 10 markers in clusters: %s\n",
              paste(missing10, collapse = ", ")))
}
message(sprintf("Table S2 saved: %d markers, %d clusters",
                nrow(tbl_s2), length(unique(tbl_s2$Cluster))))

cat("\n=== Session Info ===\n")
si <- sessionInfo()
message(sprintf("R %s | Seurat %s", si$R.version$version.string, packageVersion("Seurat")))
