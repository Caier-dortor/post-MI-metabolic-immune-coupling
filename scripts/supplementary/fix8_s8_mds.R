# Fix FigS8 (MDS per subtype, old S4): resolve overlapping sample labels
# via ggrepel. Only the MDS part (no Fig S5 recompute).
library(Seurat)
library(edgeR)
library(ggplot2)
library(patchwork)
library(ggrepel)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output/Frontiers/supplement"

cond_colors <- c("Sham" = "#4DBBD5", "IR" = "#E64B35", "MI" = "#00A087")

theme_pub <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.2, color = "#E0E0E0"),
        strip.background = element_rect(fill = "#F5F5F5"),
        strip.text = element_text(size = 9, face = "bold"),
        plot.title = element_text(size = 10, face = "bold"))

obj <- readRDS("D:/openclaw_workspace/figures_pub/output/fig1QC/immune_clean_6clusters.rds")
DefaultAssay(obj) <- "RNA"
obj <- JoinLayers(obj, assay = "RNA")

# locale-proof celltype keys (same convention as batch2)
.rev_pick <- local({
  lv <- as.character(unique(obj@meta.data$celltype))
  function(p) lv[grepl(p, lv)][1]
})
celltype_levels <- c(.rev_pick("^Lyve1"), .rev_pick("^Ccr2"), .rev_pick("^Spp1"),
                     .rev_pick("^Scar"),  .rev_pick("^Neutro"), .rev_pick("^Prolif"))
message("celltypes: ", paste(celltype_levels, collapse = " | "))

message("=== Fig S8 (old S4): MDS per subtype with ggrepel labels ===")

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
    geom_point(size = 1.3) +
    geom_text_repel(size = 2.6, show.legend = FALSE, seed = 42,
                    max.overlaps = Inf, min.segment.length = 0,
                    box.padding = 0.25, point.padding = 0.25,
                    segment.size = 0.2, segment.alpha = 0.4) +
    scale_color_manual(values = cond_colors) +
    labs(title = ct, x = "Leading logFC dim 1", y = "Leading logFC dim 2") +
    theme_pub + theme(legend.position = "bottom")
}

mds_plots <- lapply(celltype_levels, function(ct) run_mds_plot(obj, ct))
mds_plots <- mds_plots[!sapply(mds_plots, is.null)]
message("panels: ", length(mds_plots))

figS8 <- wrap_plots(mds_plots, ncol = 3) +
  plot_annotation(
    title = "Supplementary Figure S8 | MDS Plots per Immune Subtype (IR vs MI)",
    subtitle = "Pseudobulk per sample, TMM normalization, leading logFC dimensions",
    theme = theme(plot.title = element_text(size = 12, face = "bold"),
                  plot.subtitle = element_text(size = 8, color = "#555555")))

ggsave(file.path(OUT_DIR, "FigS8_MDS.pdf"), figS8, width = 7.087, height = 4.556, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "FigS8_MDS.png"), figS8, width = 7.087, height = 4.556, dpi = 300, device = ragg::agg_png)
message("Fig S8 saved (labels repelled).")
