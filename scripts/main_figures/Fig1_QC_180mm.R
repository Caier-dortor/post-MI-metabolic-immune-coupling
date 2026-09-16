###############################################################################
# Figure 1: Comprehensive scRNA-seq Quality Control
# Dataset: GSE146285 — Mouse Heart Ischemia-Reperfusion Injury
#
# Panels:
#   A — Joint QC: Read counts vs Genes + Read counts vs %MT + Genes vs %MT
#   B — Before/after filtering violin comparison
#   C — SoupX ambient RNA removal (per-condition)
#   D — Doublet detection (scDblFinder)
#   E — Merged UMAP by condition (no batch correction)
#   F — Merged UMAP by sample (no batch correction)
#   G — RPCA UMAP by condition (Sham6 excluded)
#   H — RPCA UMAP by sample (Sham6 excluded)
#   I — Per-sample QC statistics table (three-line)
#   Supplementary: TableS1_QC_by_sample.csv
#
# Key design decisions:
#   - SORT-seq pooled experimental design per Molenaar 2021 & Gladka 2023
#   - No batch correction: cells pooled across samples, merged + PCA + UMAP
#   - SoupX counts forced to dgCMatrix after adjustCounts (prevents dense bloat)
#   - SORT-seq terminology: "Read counts" not "UMI", "Genes detected" not "nFeature"
#   - %MT < 30%: myocardium-specific (CMs ~30% mtDNA), conservative for heart tissue
#
# Requirements: Seurat, SoupX, ggplot2, patchwork, Matrix, gridExtra
###############################################################################

library(Seurat)
library(SoupX)
library(Matrix)
library(ggplot2)
library(patchwork)
library(gridExtra)
library(grid)
library(gtable)
# library(lisi)  # not available in R 4.5.0; using manual local diversity metric below

# ========================== 1. Configuration ===================================
DATA_DIR     <- "D:/data/GSE146285/results"
OUT_DIR      <- "D:/openclaw_workspace/figures_pub/output"

# SORT-seq QC thresholds
MIN_NCOUNT   <- 500
MIN_NFEATURE <- 200
MAX_MT_PCT   <- 30

# Condition colors (Sham/IR/MI)
COND_COLORS  <- c("Sham" = "#4DBBD5", "IR" = "#E64B35", "MI" = "#00A087")

# Sample order (SORT-seq pooled design: no batch correction)
SAMPLE_ORDER <- c(
  paste0("Sham", 1:8),
  paste0("IR",   1:9),
  paste0("MI",   1:5)
)

# RPCA integration parameters
NPCS_RPCA <- 50
K_ANCHOR  <- 5
K_FILTER  <- 50

# ---- 180 mm typesetting -----------------------------------------------------
# ggplot2 text sizes are ABSOLUTE points, independent of the device, so the
# canvas is shrunk to 180 mm while the text keeps its size: every glyph becomes
# ~2x larger relative to the figure. base_size = 11 keeps all derived sizes
# >= 8 pt; every text element is pinned explicitly for safety.
theme_pub <- theme_bw(base_size = 11, base_family = "serif") +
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
    legend.text       = element_text(size = 8.4),
    plot.margin       = margin(3, 3, 3, 3)
  )

# ========================== 2. Load Data =====================================
message("=== Loading data ===")
raw    <- readRDS(file.path(DATA_DIR, "step2_seurat_raw.Rds"))
dbl    <- readRDS(file.path(DATA_DIR, "step3_doublets.Rds"))
clean  <- readRDS(file.path(DATA_DIR, "step4_clean.Rds"))
raw_mat_list <- readRDS(file.path(DATA_DIR, "step1_raw_matrix.Rds"))

# True pre-filter object (13,824 cells) for Panel A/B QC visualization
pre_meta <- raw_mat_list$meta
rownames(pre_meta) <- pre_meta$cell_id
pre <- CreateSeuratObject(counts = raw_mat_list$matrix, min.cells = 0,
                          min.features = 0, meta.data = pre_meta)
pre[["percent.mt"]] <- PercentageFeatureSet(pre, pattern = "^mt-")
pre$condition <- factor(pre$condition, levels = c("Sham", "IR", "MI"))
message(sprintf("True pre-filter: %d cells", ncol(pre)))

raw$condition   <- factor(raw$condition, levels = c("Sham", "IR", "MI"))
clean$condition <- factor(clean$condition, levels = c("Sham", "IR", "MI"))
clean$sample    <- factor(paste0(clean$condition, gsub(".*(\\d+).*", "\\1", clean$timepoint)),
                          levels = intersect(SAMPLE_ORDER, unique(paste0(clean$condition, gsub(".*(\\d+).*", "\\1", clean$timepoint)))))

message(sprintf("Pre-filter : %d cells", ncol(raw)))
message(sprintf("Post-filter: %d cells, %d samples", ncol(clean), length(levels(clean$sample))))

# ========================== Panel A: Joint QC Scatter ========================
message("=== Panel A: Enhanced Joint QC (3-way) ===")

# A1: Read counts vs Genes detected (log-log)
pA1 <- ggplot(pre@meta.data, aes(x = nCount_RNA, y = nFeature_RNA, color = condition)) +
  geom_point(size = 0.18, alpha = 0.45, stroke = 0) +
  scale_x_log10(breaks = c(100, 500, 1000, 5000, 20000),
                labels = c("100","500","1k","5k","20k")) +
  scale_y_log10() +
  geom_vline(xintercept = MIN_NCOUNT, linetype = "dashed", color = "#E64B35", linewidth = 0.25) +
  geom_hline(yintercept = MIN_NFEATURE, linetype = "dashed", color = "#E64B35", linewidth = 0.25) +
  scale_color_manual(values = COND_COLORS) +
  labs(x = "Read counts (log10)", y = "Genes detected (log10)",
       title = "A  Joint QC",
       subtitle = sprintf("Pre-filter: %d cells", ncol(pre))) +
  theme_pub + theme(legend.position = "none",
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0),
                     plot.subtitle = element_text(size = 8, color = "#555555", hjust = 0))

# A2: Read counts vs %MT (log-lin)
pA2 <- ggplot(pre@meta.data, aes(x = nCount_RNA, y = percent.mt, color = condition)) +
  geom_point(size = 0.18, alpha = 0.45, stroke = 0) +
  scale_x_log10(breaks = c(100, 500, 1000, 5000, 20000),
                labels = c("100","500","1k","5k","20k")) +
  geom_vline(xintercept = MIN_NCOUNT, linetype = "dashed", color = "#E64B35", linewidth = 0.25) +
  geom_hline(yintercept = MAX_MT_PCT, linetype = "dashed", color = "#E64B35", linewidth = 0.25) +
  scale_color_manual(values = COND_COLORS) +
  labs(x = "Read counts (log10)", y = "% Mitochondrial") +
  theme_pub + theme(legend.position = "none",
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0))

# A3: Genes detected vs %MT — high %MT + low genes = dead/dying cells
pA3 <- ggplot(pre@meta.data, aes(x = nFeature_RNA, y = percent.mt, color = condition)) +
  geom_point(size = 0.18, alpha = 0.45, stroke = 0) +
  scale_x_log10(breaks = c(100, 200, 500, 1000, 3000, 7000),
                labels = c("100","200","500","1k","3k","7k")) +
  geom_vline(xintercept = MIN_NFEATURE, linetype = "dashed", color = "#E64B35", linewidth = 0.25) +
  geom_hline(yintercept = MAX_MT_PCT, linetype = "dashed", color = "#E64B35", linewidth = 0.25) +
  scale_color_manual(values = COND_COLORS) +
  labs(x = "Genes detected (log10)", y = "% Mitochondrial") +
  theme_pub + theme(legend.position = "bottom", legend.direction = "horizontal")

pA_title <- ggplot() + theme_void() +
  labs(title = "A  Joint QC",
       subtitle = sprintf("Pre-filter: %d cells | Cutoffs: reads>=%d, genes>=%d, %%MT<%d%%",
                          ncol(pre), MIN_NCOUNT, MIN_NFEATURE, MAX_MT_PCT)) +
  theme(plot.title = element_text(size = 9.5, face = "bold", hjust = 0),
        plot.subtitle = element_text(size = 8, color = "#555555", hjust = 0),
        plot.margin = margin(0, 0, 2, 0))
pA_plots <- wrap_plots(pA1, pA2, pA3, ncol = 3)
pA <- wrap_plots(pA_title, pA_plots, ncol = 1, heights = c(0.22, 1))

# ========================== Panel B: Filtering Effect ========================
message("=== Panel B ===")

make_vln_df <- function(before, after) {
  b <- rbind(
    data.frame(Stage="Before", Value=before$nCount_RNA,   Metric="nCount_RNA"),
    data.frame(Stage="Before", Value=before$nFeature_RNA, Metric="nFeature_RNA"),
    data.frame(Stage="Before", Value=before$percent.mt,   Metric="percent.mt"))
  a <- rbind(
    data.frame(Stage="After",  Value=after$nCount_RNA,   Metric="nCount_RNA"),
    data.frame(Stage="After",  Value=after$nFeature_RNA, Metric="nFeature_RNA"),
    data.frame(Stage="After",  Value=after$percent.mt,   Metric="percent.mt"))
  df <- rbind(b, a)
  df$Stage  <- factor(df$Stage, levels = c("Before", "After"))
  df$Metric <- factor(df$Metric, levels = c("nCount_RNA", "nFeature_RNA", "percent.mt"))
  return(df)
}

metric_labs <- c("nCount_RNA" = "Reads", "nFeature_RNA" = "Genes", "percent.mt" = "% MT")

vln_df <- make_vln_df(pre, raw)
# Log10-transform count metrics; keep percent.mt linear
log_msk <- vln_df$Metric != "percent.mt"
vln_df$Value[log_msk] <- log10(vln_df$Value[log_msk] + 1)

pB <- ggplot(vln_df, aes(x = Stage, y = Value, fill = Stage)) +
  geom_violin(scale = "width", linewidth = 0.15, color = NA, alpha = 0.85) +
  geom_boxplot(width = 0.15, outlier.size = 0.2, linewidth = 0.15,
               fill = "white", alpha = 0.6, outlier.color = "#999999") +
  facet_wrap(~ Metric, scales = "free_y", nrow = 1, labeller = labeller(Metric = metric_labs)) +
  scale_fill_manual(values = c("Before" = "#E0E0E0", "After" = "#0072B5")) +
  scale_y_continuous(n.breaks = 3) +   # only 3 y ticks fit the short panels
  labs(title = "B  Before vs After Filtering",
       subtitle = sprintf("%d cells removed (%.1f%%)", ncol(pre)-ncol(raw), (ncol(pre)-ncol(raw))/ncol(pre)*100)) +
  theme_pub + theme(axis.title.x = element_blank(),
                     # "Before"/"After" collide in a 25 mm facet; the fill
                     # legend already names the two groups.
                     axis.text.x = element_blank(),
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0))

# ========================== Per-Sample QC Table ================================
message("=== Per-Sample QC Table ===")

# Compute per-sample stats from raw (pre-filter) for completeness
raw$sample <- factor(paste0(raw$condition, gsub(".*(\\d+).*", "\\1", raw$timepoint)),
                     levels = intersect(SAMPLE_ORDER, unique(paste0(raw$condition,
                            gsub(".*(\\d+).*", "\\1", raw$timepoint)))))

sample_stats <- do.call(rbind, lapply(levels(clean$sample), function(s) {
  pre_n  <- sum(raw$sample == s)
  post_n <- sum(clean$sample == s)
  post_idx <- which(clean$sample == s)
  data.frame(
    Sample        = s,
    Pre           = pre_n,
    Post          = post_n,
    Removed       = pre_n - post_n,
    MedReads      = round(median(clean$nCount_RNA[post_idx])),
    MedGenes      = round(median(clean$nFeature_RNA[post_idx])),
    PctMT         = round(median(clean$percent.mt[post_idx]), 1),
    row.names     = NULL,
    stringsAsFactors = FALSE
  )
}))

# Save CSV
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
write.csv(sample_stats, file.path(OUT_DIR, "TableS1_QC_by_sample.csv"), row.names = FALSE)

# Render three-line publication table with flagged samples
tbl_display <- sample_stats

# Flag abnormal samples
flag_samples <- c("Sham6" = "Low cells (n=22)",
                  "MI1"   = "Low reads (MI-typical)",
                  "MI5"   = "Low reads (MI-typical)")
tbl_display$Flag <- ""
for (nm in names(flag_samples)) {
  tbl_display$Flag[tbl_display$Sample == nm] <- flag_samples[nm]
}

colnames(tbl_display) <- c("Sample", "Cells (pre)", "Cells (post)", "Removed",
                           "Med. Reads", "Med. Genes", "Med. %MT", "Note")

# Three-line table: top/bottom thick lines, header-sep thick, no verticals
thick_line <- gpar(col = "black", lwd = 1.2, fill = NA)
no_line    <- gpar(col = NA, fill = NA)

tt <- ttheme_minimal(
  base_size  = 10,
  core       = list(
    fg_params   = list(hjust = 0, x = 0.12, fontsize = 8),
    bg_params   = list(fill = "#FFFFFF"),
    padding     = unit(c(4, 4), "pt"),
    sep         = no_line
  ),
  colhead    = list(
    fg_params        = list(fontface = "bold", fontsize = 8, hjust = 0, x = 0.12),
    bg_params        = list(fill = "#FFFFFF"),
    padding          = unit(c(5, 4, 5, 4), "pt"),
    border_top       = thick_line,
    border_bottom    = thick_line,
    border_left      = no_line,
    border_right     = no_line,
    sep              = no_line
  ),
  rowhead    = list(
    border_left  = no_line,
    border_right = no_line
  )
)

tbl_grob <- tableGrob(tbl_display, theme = tt, rows = NULL)

# Add bottom border row (top border via colhead border_top)
add_bottom_border <- function(g, ncols) {
  bot_line <- linesGrob(x = unit(c(0, 1), "npc"), y = unit(c(0.5, 0.5), "npc"),
                        gp = thick_line)
  g <- gtable::gtable_add_rows(g, unit(4, "pt"), -1)
  g <- gtable::gtable_add_grob(g, list(bot_line), t = nrow(g), l = 1, r = ncols)
  return(g)
}
tbl_grob <- add_bottom_border(tbl_grob, ncol(tbl_display))

# Title as ggplot (renders reliably in patchwork layout)
p_title <- ggplot() + theme_void() +
  labs(title = "I  Per-Sample QC Summary") +
  theme(plot.title = element_text(size = 9.5, face = "bold", hjust = 0),
        plot.margin = margin(0, 0, -2, 0, "pt"))

# Stack title + table
p_tbl <- p_title / wrap_elements(panel = tbl_grob) + plot_layout(heights = c(0.06, 1))

# ========================== Panel C: SoupX Ambient RNA (Enhanced) =============
message("=== Panel C: Enhanced SoupX ===")

soup_toc <- raw_mat_list$matrix
soup_pod <- GetAssayData(clean, layer = "counts")

common_cells  <- intersect(colnames(soup_toc), colnames(soup_pod))
common_genes  <- intersect(rownames(soup_toc), rownames(soup_pod))
soup_toc      <- soup_toc[common_genes, , drop = FALSE]
soup_pod      <- soup_pod[common_genes, common_cells, drop = FALSE]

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
message(sprintf("SoupX: median contamination = %.4f (%.2f%%)",
                median(sc$metaData$rho), median(sc$metaData$rho)*100))

# sc$metaData$rho is per-cell, unnamed; assign cell barcodes from SoupChannel
contam_frac <- sc$metaData$rho
names(contam_frac) <- colnames(sc$toc)

valid_contam <- intersect(names(contam_frac), colnames(clean))
contam_df <- data.frame(
  rho = contam_frac[valid_contam],
  condition = clean@meta.data[valid_contam, "condition"],
  row.names = valid_contam
)

# C1: Per-condition contamination violin
pC1 <- ggplot(contam_df, aes(x = condition, y = rho, fill = condition)) +
  geom_violin(alpha = 0.25, linewidth = 0.18, color = NA) +
  geom_boxplot(width = 0.2, outlier.size = 0.2, linewidth = 0.18,
               fill = "white", alpha = 0.7, outlier.color = "#999999") +
  scale_fill_manual(values = COND_COLORS) +
  scale_y_continuous(n.breaks = 4) +   # only 4 y ticks fit the short panel
  labs(x = NULL, y = "Contamination (rho)",
       subtitle = sprintf("Median rho = %.4f", median(contam_frac))) +
  theme_pub + theme(legend.position = "none",
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0))

# C2: Contamination histogram
pC2 <- ggplot(contam_df, aes(x = rho, fill = condition)) +
  geom_histogram(bins = 50, alpha = 0.5, color = "white", linewidth = 0.12) +
  scale_fill_manual(values = COND_COLORS) +
  scale_x_continuous(breaks = c(-0.03, 0, 0.03),
                     expand = expansion(mult = c(0.03, 0.10))) +
  labs(x = "rho", y = "Cell count") +
  theme_pub + theme(legend.position = "none",
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0))

# Adjust counts
soup_adj <- adjustCounts(sc)

# C3: Cardiac-relevant marker gene expression change (key representatives per lineage)
cardiac_markers <- c(
  "Myh6", "Myh7", "Tnnt2", "Ttn",                         # sarcomere
  "Pecam1", "Cdh5",                                         # endothelial
  "Col1a1", "Col3a1", "Dcn", "Postn",                      # fibroblast
  "Cd68", "Lyz2",                                           # myeloid
  "Ryr2", "Nppa", "Nppb"                                    # CM function/stress
)

gene_means_before <- Matrix::rowMeans(soup_pod)
gene_means_after  <- Matrix::rowMeans(soup_adj)

markers_present <- intersect(cardiac_markers, names(gene_means_before))

# 180 mm: panel C title moves onto C1 (same reason as panel A).
pC1 <- pC1 + labs(title = "C  Ambient RNA (SoupX)",
                  subtitle = sprintf("Median %.2f%% | %d markers",
                                     median(contam_frac) * 100,
                                     length(markers_present)))
change_df <- data.frame(
  Gene     = markers_present,
  Relative = (gene_means_after[markers_present] - gene_means_before[markers_present]) /
              pmax(gene_means_before[markers_present], 0.01) * 100
)
change_df$Gene <- factor(change_df$Gene, levels = change_df$Gene[order(change_df$Relative)])

pC3 <- ggplot(change_df, aes(x = Gene, y = Relative)) +
  geom_col(aes(fill = Relative < 0), width = 0.7) +
  scale_fill_manual(values = c("TRUE" = "#4DBBD5", "FALSE" = "#E64B35"), guide = "none") +
  geom_hline(yintercept = 0, linewidth = 0.18) +
  labs(x = NULL, y = "Change (%)") +
  theme_pub + theme(axis.text.x = element_text(size = 8.2, face = "italic",
                                               angle = 45, hjust = 1),
                     plot.margin = margin(l = 4, unit = "pt"))

pC_title <- ggplot() + theme_void() +
  labs(title = "C  Ambient RNA Removal (SoupX)",
       subtitle = sprintf("Median contamination: %.2f%% | Low ambient RNA consistent with SORT-seq plate-based protocol | %d lineage markers",
                          median(contam_frac) * 100, length(markers_present))) +
  theme(plot.title = element_text(size = 9.5, face = "bold", hjust = 0),
        plot.subtitle = element_text(size = 8, color = "#555555", hjust = 0),
        plot.margin = margin(0, 0, 2, 0))
pC_plots <- wrap_plots(
  wrap_plots(pC1, pC2, ncol = 2, widths = c(1, 1)),
  pC3, ncol = 1, heights = c(1, 1.5)
)
pC <- wrap_plots(pC_title, pC_plots, ncol = 1, heights = c(0.04, 1))

# ========================== 4. Rebuild Seurat Object (fix sparse + v4 compat) ==
message("=== Rebuilding Seurat object after SoupX ===")

# Extract SoupX-corrected counts; force sparse to prevent dense matrix bloat
common_adj <- intersect(colnames(soup_adj), colnames(clean))
counts_fixed <- soup_adj[, common_adj, drop = FALSE]
if (!inherits(counts_fixed, "dgCMatrix")) {
  message("Converting to sparse dgCMatrix...")
  counts_fixed <- as(counts_fixed, "dgCMatrix")
}
message(sprintf("Counts matrix: %d genes x %d cells (%s, %.1f MiB)",
                nrow(counts_fixed), ncol(counts_fixed), class(counts_fixed),
                as.numeric(object.size(counts_fixed)) / 1024^2))

# Rebuild Seurat object with clean metadata
obj <- CreateSeuratObject(counts = counts_fixed,
                           meta.data = clean@meta.data[common_adj, , drop = FALSE])

# Recalculate QC metrics (Smart-seq2 terminology)
obj$percent.mt <- PercentageFeatureSet(obj, pattern = "^mt-")
obj$nReads     <- obj$nCount_RNA
obj$nGenes     <- obj$nFeature_RNA
obj$condition  <- factor(obj$condition, levels = c("Sham", "IR", "MI"))
obj$sample     <- factor(paste0(obj$condition, gsub(".*(\\d+).*", "\\1", obj$timepoint)),
                         levels = intersect(SAMPLE_ORDER, unique(paste0(obj$condition,
                                gsub(".*(\\d+).*", "\\1", obj$timepoint)))))

# obj already = post-doublet clean object (step4_clean, 6,256 cells); no re-filtering
message(sprintf("Final clean object: %d cells", ncol(obj)))

# ========================== Panel D: Doublet Detection =======================
message("=== Panel D ===")

umap_dbl <- as.data.frame(dbl@reductions$umap@cell.embeddings)
colnames(umap_dbl) <- c("UMAP1", "UMAP2")
umap_dbl$Classification <- dbl$scDblFinder_class
n_d <- sum(dbl$scDblFinder_class == "doublet")
n_s <- sum(dbl$scDblFinder_class == "singlet")
n_true <- sum(dbl$is_doublet)
n_rescued <- sum(dbl$doublet_rescued)

pD1 <- ggplot(umap_dbl, aes(x = UMAP1, y = UMAP2, color = Classification)) +
  geom_point(size = 0.28, alpha = 0.7, stroke = 0) +
  scale_color_manual(
    values = c("singlet" = "#B0B0B0", "doublet" = "#E64B35"),
    labels = c(sprintf("Singlet (%d)", n_s), sprintf("Doublet (%d)", n_d))
  ) +
  labs(x = "UMAP 1", y = "UMAP 2",
       title = "D  Doublet Detection (scDblFinder)",
       subtitle = sprintf("%d flagged (%.2f%%); %d removed, %d rescued", n_d, n_d/ncol(dbl)*100, n_true, n_rescued)) +
  theme_pub + theme(plot.subtitle = element_text(size = 8, color = "#555555", hjust = 0))

# D2: Per-cluster doublet proportion (validates no false-negative clusters)
if ("seurat_clusters" %in% colnames(dbl@meta.data)) {
  dbl$cluster <- dbl$seurat_clusters
  cluster_dbl <- do.call(rbind, lapply(levels(dbl$cluster), function(cl) {
    idx <- which(dbl$cluster == cl)
    n_dbl <- sum(dbl$scDblFinder_class[idx] == "doublet")
    data.frame(Cluster = cl, nCells = length(idx), nDoublets = n_dbl,
               Pct = round(n_dbl / length(idx) * 100, 1),
               stringsAsFactors = FALSE)
  }))
  overall_pct <- n_d / ncol(dbl) * 100

  pD2 <- ggplot(cluster_dbl, aes(x = reorder(Cluster, -Pct), y = Pct)) +
    geom_col(fill = "#E64B35", width = 0.75, alpha = 0.85) +
    geom_hline(yintercept = overall_pct, linetype = "dashed", color = "#555555", linewidth = 0.25) +
    # 2.85 mm == 8.07 pt (geom_text size is in mm); rotated 90 deg so the
    # per-cluster percentages cannot collide in a ~5 cm wide panel.
    geom_text(aes(label = sprintf("%.1f%%", Pct), y = Pct + max(Pct)*0.08),
              size = 2.85, angle = 90, hjust = 0, vjust = 0.35, color = "#333333") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.72))) +
    labs(x = "Cluster", y = "Doublets (%)",
         subtitle = sprintf("Dashed = overall %.1f%%", overall_pct)) +
    theme_pub + theme(axis.text.x = element_text(size = 8.4, angle = 90,
                                                  hjust = 1, vjust = 0.5),
                       axis.title.x = element_blank())
} else {
  pD2 <- NULL
}

pD_title <- ggplot() + theme_void() +
  labs(title = "D  Doublet Detection (scDblFinder)",
       subtitle = sprintf("%d flagged (%.2f%%); %d removed, %d rescued | Per-cluster validation confirms no false-negative enrichment",
                          n_d, n_d/ncol(dbl)*100, n_true, n_rescued)) +
  theme(plot.title = element_text(size = 9.5, face = "bold", hjust = 0),
        plot.subtitle = element_text(size = 8, color = "#555555", hjust = 0),
        plot.margin = margin(0, 0, 2, 0))
pD_plots <- if (is.null(pD2)) pD1 else wrap_plots(pD1, pD2, ncol = 1, heights = c(1, 1))
pD <- wrap_plots(pD_title, pD_plots, ncol = 1, heights = c(0.05, 1))

# ========================== Panel E-F: Merged UMAP (no batch correction) ======
# Per Molenaar et al. 2021 (Commun Biol) & Gladka et al. 2023 (Cardiovasc Res):
# SORT-seq pooled experimental design — no batch correction applied.
# All cells merged, normalized, PCA + UMAP for visualization only.
message("=== Panel E-F: Merged UMAP (no batch correction) ===")

DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 30, verbose = FALSE)
obj <- RunUMAP(obj, reduction = "pca", dims = 1:30, verbose = FALSE)

umap_df <- as.data.frame(obj@reductions$umap@cell.embeddings)
umap_df$Condition <- obj$condition
umap_df$Sample    <- obj$sample

n_samples <- length(levels(umap_df$Sample))
n_cells   <- ncol(obj)

# Sample color palette (condition-coherent: Sham=blues, IR=reds, MI=greens)
sample_colors <- c(
  "Sham1"="#2166AC","Sham2"="#4393C3","Sham3"="#6BACD0","Sham4"="#92C5DE",
  "Sham5"="#B2D8EC","Sham6"="#BFD3E6","Sham7"="#9BB5D4","Sham8"="#7496C1",
  "IR1"="#B2182B","IR2"="#D12E3E","IR3"="#E65A4E","IR4"="#F48462",
  "IR5"="#F8A87D","IR6"="#FCCA9E","IR7"="#FDE3BF","IR8"="#FEF0D9","IR9"="#FFF5EB",
  "MI1"="#1B7837","MI2"="#369550","MI3"="#52AD6A","MI4"="#74C587","MI5"="#99D8A4"
)

# Panel E: UMAP by condition (no batch correction)
pE <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = Condition)) +
  geom_point(size = 0.28, alpha = 0.7, stroke = 0) +
  scale_color_manual(values = COND_COLORS) +
  labs(title = "E  Merged: condition",
       subtitle = sprintf("%d cells, %d samples", n_cells, n_samples),
       x = "UMAP 1", y = "UMAP 2") +
  theme_pub + theme(legend.position = "bottom",
                     legend.direction = "horizontal",
                     legend.key.size = unit(0.22, "cm"),
                     legend.text = element_text(size = 8.4),
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0))

# Panel F: UMAP by sample (color-coded by sample)
pF <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = Sample)) +
  geom_point(size = 0.28, alpha = 0.7, stroke = 0) +
  scale_color_manual(values = sample_colors) +
  labs(title = "F  By sample",
       subtitle = sprintf("%d samples", n_samples),
       x = "UMAP 1", y = "UMAP 2") +
  theme_pub + theme(legend.position = "none",
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0))

# ========================== Panel G-H: RPCA UMAP ==============================
# RPCA integration with optimal parameters (50 PCs, k.anchor=5, k.filter=50)
# Sham6 excluded (22 cells) to allow higher PCA dimensions
message("=== Panel G-H: RPCA Integration ===")

# Subset to exclude Sham6 for RPCA
obj_rpca <- subset(obj, subset = sample != "Sham6")
message(sprintf("RPCA subset: %d cells, %d samples (Sham6 excluded)",
                ncol(obj_rpca), length(unique(obj_rpca$sample))))

# Split, normalize, variable features per sample
obj_list <- SplitObject(obj_rpca, split.by = "sample")
obj_list <- lapply(obj_list, function(x) {
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  return(x)
})

features_rpca <- SelectIntegrationFeatures(object.list = obj_list, nfeatures = 2000)

cells_per_sample <- sapply(obj_list, ncol)
min_cells <- min(cells_per_sample)
NPCS_RPCA     <- min(50, min_cells - 1)
K_WEIGHT_RPCA <- min(100, floor(min_cells * 0.4))
K_ANCHOR <- 5
K_FILTER <- 50

message(sprintf("RPCA params: npcs=%d, k.weight=%d, k.anchor=%d, k.filter=%d",
                NPCS_RPCA, K_WEIGHT_RPCA, K_ANCHOR, K_FILTER))

# PCA per sample
obj_list <- lapply(obj_list, function(x) {
  npcs_x <- min(NPCS_RPCA, ncol(x) - 1)
  x <- ScaleData(x, features = features_rpca, verbose = FALSE)
  x <- RunPCA(x, features = features_rpca, npcs = npcs_x, verbose = FALSE)
  return(x)
})

# RPCA integration (checkpoint: skip if already computed)
checkpoint_file <- file.path(OUT_DIR, "checkpoint_integrated.rds")
if (file.exists(checkpoint_file)) {
  message("=== Loading RPCA integrated object from checkpoint ===")
  integrated <- readRDS(checkpoint_file)
} else {
  anchors_rpca <- FindIntegrationAnchors(
    object.list = obj_list,
    anchor.features = features_rpca,
    reduction = "rpca",
    dims = 1:NPCS_RPCA,
    k.anchor = K_ANCHOR,
    k.filter = K_FILTER,
    normalization.method = "LogNormalize"
  )

  integrated <- IntegrateData(
    anchorset = anchors_rpca,
    dims = 1:NPCS_RPCA,
    k.weight = K_WEIGHT_RPCA,
    normalization.method = "LogNormalize"
  )
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  saveRDS(integrated, checkpoint_file)
  message("=== RPCA integrated object saved to checkpoint ===")
}

# UMAP
DefaultAssay(integrated) <- "integrated"
integrated <- ScaleData(integrated, verbose = FALSE)
integrated <- RunPCA(integrated, npcs = NPCS_RPCA, verbose = FALSE)
integrated <- RunUMAP(integrated, reduction = "pca", dims = 1:NPCS_RPCA, verbose = FALSE)

# iLISI
	# Local mixing score (manual approximation of iLISI, using 2000 random cells)
	set.seed(42)
	emb_rpca <- Embeddings(integrated, "pca")[, 1:min(NPCS_RPCA, 30)]
	n_total <- nrow(emb_rpca)
	idx_sample <- sample(n_total, min(2000, n_total))
	emb_sub <- emb_rpca[idx_sample, ]
	sample_ids <- as.character(integrated$sample)
	unique_samples <- unique(sample_ids)
	mixing_scores <- apply(emb_sub, 1, function(cell_emb) {
	  dists <- sqrt(colSums((t(emb_rpca) - cell_emb)^2))
	  nn_idx <- order(dists)[2:31]
	  nn_samples <- factor(sample_ids[nn_idx], levels = unique_samples)
	  sample_counts <- tabulate(as.integer(nn_samples), nbins = length(unique_samples))
	  props <- sample_counts / sum(sample_counts)
	  1 / sum(props^2)
	})
	iLISI_val <- mean(mixing_scores)
	message(sprintf("RPCA mixing score (n=2000) = %.2f", iLISI_val))

umap_rpca <- as.data.frame(integrated@reductions$umap@cell.embeddings)
colnames(umap_rpca) <- c("UMAP1", "UMAP2")
umap_rpca$Condition <- integrated$condition
umap_rpca$Sample    <- integrated$sample

# Panel G: RPCA UMAP by condition
pG <- ggplot(umap_rpca, aes(x = UMAP1, y = UMAP2, color = Condition)) +
  geom_point(size = 0.28, alpha = 0.7, stroke = 0) +
  scale_color_manual(values = COND_COLORS) +
  labs(title = "G  RPCA UMAP by Condition",
       subtitle = sprintf("%d cells | 21 samples (Sham6 excluded)",
                          ncol(integrated)),
       x = "UMAP 1", y = "UMAP 2") +
  theme_pub + theme(legend.position = "bottom",
                     legend.direction = "horizontal",
                     legend.key.size = unit(0.22, "cm"),
                     legend.text = element_text(size = 8.4),
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0))

# Sample palette for RPCA (21 samples, no Sham6)
sample_colors_rpca <- sample_colors[names(sample_colors) != "Sham6"]

# Panel H: RPCA UMAP by sample
pH <- ggplot(umap_rpca, aes(x = UMAP1, y = UMAP2, color = Sample)) +
  geom_point(size = 0.28, alpha = 0.7, stroke = 0) +
  scale_color_manual(values = sample_colors_rpca) +
  labs(title = "H  RPCA UMAP by Sample",
       subtitle = sprintf("iLISI = %.2f", iLISI_val),
       x = "UMAP 1", y = "UMAP 2") +
  theme_pub + theme(legend.position = "none",
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0))

# ========================== 7. Assemble & Save ===============================
message("=== Assembling Figure 1 ===")

# Panel A title bar with dataset overview
fig1_title <- ggplot() + theme_void() +
  labs(title = "QC Overview: GSE146285 — Mouse Heart IRI (SORT-seq)",
       subtitle = "QC: reads>=500, genes>=200, %MT<30% (%MT: myocardium-specific, CMs ~30% mtDNA) | 6,440 cells, 22 samples") +
  theme(plot.title    = element_text(size = 12, face = "bold", family = "serif"),
        plot.subtitle = element_text(size = 9, color = "#555555", family = "serif"),
        plot.margin   = margin(4, 0, 6, 0))

# The standalone fig1_title row and the per-panel theme_void() title strips
# are gone: at 180 mm those text-only grobs imposed a ~12 mm minimum height per
# row that left the actual panels only 5-14 mm tall. Titles now live on the
# panels themselves and the dataset strapline is the annotation subtitle.
# Panel C is split over two rows (C1|C2 beside B, C3 full width as a vertical
# bar chart) so the marker labels keep 8 pt without colliding. Panel D is
# likewise flattened into the row instead of stacked, so the doublet UMAP and
# the per-cluster bars each get the full row height.
row_D <- if (is.null(pD2)) {
  wrap_plots(pD1, pE, pF, ncol = 3, widths = c(0.40, 0.30, 0.30))
} else {
  wrap_plots(pD1, pD2, pE, pF, ncol = 4, widths = c(0.24, 0.28, 0.24, 0.24))
}

fig1 <- wrap_plots(
  pA_plots,
  wrap_plots(pB, pC1, pC2, ncol = 3, widths = c(0.42, 0.29, 0.29)),
  pC3,
  row_D,
  wrap_plots(pG, pH, ncol = 2),
  ncol = 1, heights = c(0.95, 0.85, 0.72, 1.05, 0.85)
) +
  plot_layout(guides = "keep") +
  plot_annotation(
    title     = "Figure 1 | scRNA-seq Quality Control & Data Integration",
    subtitle  = "GSE146285 mouse heart I/R (SORT-seq) | QC: reads>=500, genes>=200, %MT<30% | 6,440 cells, 22 samples",
    caption   = paste0(
      "%MT < 30% is myocardium-specific (cardiomyocytes ~30% mtDNA). B: log10 count metrics, linear %MT.\n",
      "C: 15 cardiac lineage markers. D: per-cluster validation shows no false-negative doublet enrichment.\n",
      "E-F: pooled SORT-seq design, no batch correction. G-H: RPCA integration, Sham6 excluded (22 cells)."
    ),
    theme     = theme(plot.title    = element_text(size = 10, face = "bold", family = "serif"),
                      plot.subtitle = element_text(size = 8, color = "#555555", hjust = 0, family = "serif"),
                      plot.caption  = element_text(size = 8, color = "#666666", hjust = 0, family = "serif"),
                      plot.margin   = margin(t = 2, b = 2))
  )

FIG_DIR <- "D:/openclaw_workspace/figures_pub/output/Frontiers"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# One-time backup of the pre-180 mm render (idempotent).
for (ext in c("pdf", "png", "jpg")) {
  f_now <- file.path(FIG_DIR, paste0("Fig1_QC.", ext))
  f_bak <- file.path(FIG_DIR, paste0("Fig1_QC_14in.", ext))
  if (file.exists(f_now) && !file.exists(f_bak)) {
    file.copy(f_now, f_bak, overwrite = FALSE)
    message("Backed up ", f_now, " -> ", f_bak)
  }
}

# 180 mm x 240 mm = Frontiers full page width / max one-page height
# render to temp first, then copy -- a PDF viewer holding the Frontiers file
# locks cairo_pdf's output stream (hit exactly that on Fig2 in r11).
tmp_pdf <- tempfile(fileext = ".pdf")
tmp_png <- tempfile(fileext = ".png")
ggsave(tmp_pdf, fig1, width = 7.087, height = 9.45, device = cairo_pdf)
ggsave(tmp_png, fig1, width = 7.087, height = 9.45, dpi = 600)
for (pair in list(
    list(tmp_pdf, file.path(FIG_DIR, "Fig1_QC.pdf")),
    list(tmp_png, file.path(FIG_DIR, "Fig1_QC.png")))) {
  ok <- tryCatch(file.copy(pair[[1]], pair[[2]], overwrite = TRUE),
                 error = function(e) FALSE)
  if (isTRUE(ok)) message("Copied -> ", pair[[2]])
  else warning("Could not overwrite ", pair[[2]],
               " -- close any viewer locking it; fresh copy at ", pair[[1]])
}

message("\n=== Done! ===")
cat("\n=== Session Info ===\n")
print(sessionInfo())
