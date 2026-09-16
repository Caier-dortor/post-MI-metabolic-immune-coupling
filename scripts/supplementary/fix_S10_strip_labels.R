# Fix Fig S10: strip headers were clipped (celltype names with M-phi cut off)
# and the subtitle ran past the right page edge.
# Changes vs supplement_batch4_S9_S10_tables_180mm.R:
#   1. Two-line column strip labels (line break at first space) so no clipping.
#      NOTE: phi char comes from the data itself (locale-proof); we only insert
#      "\n" into existing level strings - never construct M-phi in source.
#   2. Shortened subtitle so it fits within 180 mm.
# Output goes straight to the authoritative submission set:
#   output/Frontiers/supplement/FigS10_MHC2_violin.pdf|png
# No tables are touched by this script.

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggh4x)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output/Frontiers/supplement"

cond_levels <- c("Sham", "IR", "MI")
cond_colors <- c("Sham" = "#4DBBD5", "IR" = "#E64B35", "MI" = "#00A087")

theme_pub <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.2, color = "#E0E0E0"),
        strip.background = element_rect(fill = "#F5F5F5"),
        strip.text = element_text(size = 9, face = "bold"),
        plot.title = element_text(size = 10, face = "bold"),
        plot.subtitle = element_text(size = 8, color = "#555555"))

obj <- readRDS("D:/openclaw_workspace/figures_pub/output/fig1QC/immune_clean_6clusters.rds")
DefaultAssay(obj) <- "RNA"

# --- locale-proof celltype keys (same convention as the batch-4 script) ------
.rev_pick <- local({
  lv <- as.character(unique(obj@meta.data$celltype))
  function(p) lv[grepl(p, lv)][1]
})
celltype_levels <- c(.rev_pick("^Lyve1"), .rev_pick("^Ccr2"), .rev_pick("^Spp1"),
                     .rev_pick("^Scar"),  .rev_pick("^Neutro"), .rev_pick("^Prolif"))
celltype_colors <- setNames(
  c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4"),
  celltype_levels)
# -----------------------------------------------------------------------------

mhc2_individual <- intersect(c("H2-Ab1", "H2-Aa", "H2-Eb1", "Cd74", "Ciita"), rownames(obj))
stopifnot(length(mhc2_individual) == 5)

message("=== Fig S10 (fix): MHC-II gene expression violin ===")
mhc2_expr <- FetchData(obj, vars = c(mhc2_individual, "celltype", "condition"))
mhc2_long <- mhc2_expr %>%
  pivot_longer(all_of(mhc2_individual), names_to = "Gene", values_to = "Expression") %>%
  mutate(celltype = factor(celltype, levels = celltype_levels),
         condition = factor(condition, levels = cond_levels),
         Gene = factor(Gene, levels = mhc2_individual))

# Two-line strip labels: break at the FIRST space only (e.g.
# "Lyve1^hi Res. M<phi>" -> "Lyve1^hi\nRes. M<phi>"). Levels without a space
# (Neutro/Mono, Proliferating) stay on one line. No new characters introduced,
# so this is safe under any R locale.
ct_labeller <- function(x) sub(" ", "\n", x)

figS10 <- ggplot(mhc2_long, aes(x = condition, y = Expression, fill = condition)) +
  geom_violin(alpha = 0.7, linewidth = 0.2, scale = "width") +
  geom_boxplot(width = 0.15, outlier.size = 0.3, fill = "white", alpha = 0.5) +
  scale_fill_manual(values = cond_colors, guide = "none") +
  ggh4x::facet_grid2(Gene ~ celltype, scales = "free_y", independent = "y",
                     labeller = labeller(celltype = ct_labeller)) +
  labs(x = "", y = "Log-normalized expression",
       title = "Supplementary Figure S10 | MHC-II Pathway Gene Expression",
       subtitle = "Individual MHC-II genes per subtype and condition | H2-Ab1/H2-Aa = MHC-II alpha/beta; Ciita = master regulator") +
  theme_pub + theme(axis.text.x = element_text(size = 8),
                    strip.text.y = element_text(face = "italic", size = 9),
                    strip.text.x = element_text(size = 8, face = "bold"))

# anti-lock: save to temp then copy (PDF may be open in a viewer)
# device = cairo_pdf: the legacy pdf() device uses WinAnsi encoding which has
# no phi glyph - "M<phi>" was silently rendered with an 'f' glyph ("Mf").
# cairo_pdf embeds the correct phi. Same for PNG via ragg.
tmp_pdf <- tempfile(fileext = ".pdf"); tmp_png <- tempfile(fileext = ".png")
ggsave(tmp_pdf, figS10, width = 7.087, height = 4.429, device = cairo_pdf)
ggsave(tmp_png, figS10, width = 7.087, height = 4.429, dpi = 300, device = ragg::agg_png)
file.copy(tmp_pdf, file.path(OUT_DIR, "FigS10_MHC2_violin.pdf"), overwrite = TRUE)
file.copy(tmp_png, file.path(OUT_DIR, "FigS10_MHC2_violin.png"), overwrite = TRUE)
message("Fig S10 fixed and saved to Frontiers/supplement.")
