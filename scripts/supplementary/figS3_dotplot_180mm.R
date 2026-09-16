###############################################################################
# Fig S3 (marker-gene dotplot) — 180 mm re-typeset (r12)
#   r12 fixes (user feedback):
#     1. add the standard "Supplementary Figure S3 | ..." title line
#        (the only one of the 22 supplementary figures missing it)
#     2. avg-expr colourbar overflowed the page top (tick "2" at y=-3.9 pt):
#        explicit guide_colourbar(barheight) now caps it
#     3. ribbon group labels: Neutro/Mono and Proliferating collided -> short
#        tags for all six groups; canvas height 2.9 -> 3.4 in for headroom
###############################################################################
library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)

OUT_DIR   <- "D:/openclaw_workspace/figures_pub/output"
OUT_FRONT <- "D:/openclaw_workspace/figures_pub/output/Frontiers/supplement"
obj <- readRDS(file.path(OUT_DIR, "fig1QC/immune_clean_6clusters.rds"))

group_ribbon_colors <- c(
  "Lyve1^hi Res." = "#E64B35", "Ccr2^hi Mono" = "#4DBBD5",
  "Spp1^hi Inf." = "#00A087", "Scar-assoc." = "#3C5488",
  "Neutro/Mono" = "#F39B7F", "Proliferating" = "#8491B4"
)
# short display tags for the ribbon (full names stay on the y axis)
ribbon_short <- c(
  "Lyve1^hi Res." = "Lyve1^hi", "Ccr2^hi Mono" = "Ccr2^hi",
  "Spp1^hi Inf." = "Spp1^hi", "Scar-assoc." = "Scar",
  "Neutro/Mono" = "Neutro", "Proliferating" = "Prolif."
)

DefaultAssay(obj) <- "RNA"

dot_genes_list <- list(
  "Lyve1^hi Res."  = c("Lyve1", "Folr2", "Cd163", "Sepp1"),
  "Ccr2^hi Mono"   = c("Ccr2", "Fn1", "Thbs1", "Hopx"),
  "Spp1^hi Inf."   = c("Spp1", "Lgals3", "Gpnmb", "Trem2"),
  "Scar-assoc."    = c("Serpine1", "Tnc", "Tnfrsf12a", "Igfbp3"),
  "Neutro/Mono"    = c("Cxcr2", "Lcn2", "G0s2", "Mxd1"),
  "Proliferating"  = c("Top2a", "Mki67", "Cenpf")
)

dot_genes <- intersect(unlist(dot_genes_list), rownames(obj))

gene_group <- data.frame(
  gene  = unlist(dot_genes_list),
  group = rep(names(dot_genes_list), lengths(dot_genes_list)),
  stringsAsFactors = FALSE
)
gene_group <- gene_group[gene_group$gene %in% dot_genes, ]
gene_group$gene <- factor(gene_group$gene, levels = intersect(unlist(dot_genes_list), dot_genes))

pS_dot <- DotPlot(obj, features = dot_genes, group.by = "celltype",
                  cols = c("lightgrey", "#3C5488"), dot.scale = 5) +
  RotatedAxis() +
  guides(colour = guide_colourbar(barheight = unit(1.15, "in"))) +
  labs(x = "", y = "") +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 8),
        axis.text.y = element_text(size = 9, face = "bold"),
        panel.grid.major = element_line(color = "grey92"),
        panel.grid.minor = element_blank())

gene_group$x_idx <- seq_len(nrow(gene_group))
group_boundaries <- gene_group %>%
  group_by(group) %>%
  summarise(xmin = min(x_idx) - 0.5, xmax = max(x_idx) + 0.5, .groups = "drop") %>%
  mutate(xmid = (xmin + xmax) / 2)

pS_ribbon <- ggplot(gene_group, aes(x = x_idx, y = 1, fill = group)) +
  geom_tile(aes(width = 0.9), height = 0.6) +
  scale_fill_manual(values = group_ribbon_colors, guide = "none") +
  geom_text(data = group_boundaries,
            aes(x = xmid, y = 1, label = ribbon_short[group]),
            size = 2.82, fontface = "bold", color = "white") +
  theme_void() + theme(plot.margin = margin(0, 0, 0, 0))

pS <- wrap_plots(pS_ribbon, pS_dot, ncol = 1, heights = c(0.10, 1)) +
  plot_annotation(
    title = "Supplementary Figure S3 | Marker Gene Expression by Immune Subtype",
    theme = theme(plot.title = element_text(face = "bold", size = 12,
                                            family = "serif",
                                            margin = margin(b = 4)))
  )

FIG_W <- 7.087; FIG_H <- 3.4   # 180 x 86.4 mm
ggsave(file.path(OUT_DIR, "FigS3_dotplot.pdf"), pS,
       width = FIG_W, height = FIG_H, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "FigS3_dotplot.png"), pS,
       width = FIG_W, height = FIG_H, dpi = 300)
# keep the existing supplement filename
ggsave(file.path(OUT_FRONT, "FigS3_immune_marker_dotplot.pdf"), pS,
       width = FIG_W, height = FIG_H, device = cairo_pdf)

message("Fig S3 dotplot (180 mm, r12) saved.")
