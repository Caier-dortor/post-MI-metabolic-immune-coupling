# -*- coding: utf-8 -*-
"""Re-typeset Fig1_QC.R for Frontiers 180 mm width (min 8 pt text).

Formatting only: no data, statistics or gene names are changed.
"""
import sys
from pathlib import Path

SRC = Path(r"D:\openclaw_workspace\figures_pub\scripts\Fig1_QC.R")
DST = Path(r"D:\openclaw_workspace\figures_pub\scripts\Fig1_QC_180mm.R")

REPL: list[tuple[str, str]] = [
    # ------------------------------------------------------------------ theme
    ('''theme_pub <- theme_bw(base_size = 10, base_family = "serif") +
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
  )''',
     '''# ---- 180 mm typesetting -----------------------------------------------------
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
  )'''),
    # every per-panel title 11 pt -> 9.5 pt so it fits the narrower panels
    ('plot.title = element_text(size = 11, face = "bold", hjust = 0)',
     'plot.title = element_text(size = 9.5, face = "bold", hjust = 0)'),
    # ----------------------------------------------------- Panel A: joint QC
    # scatter points: 0.15 mm on the 355 mm canvas -> 0.18 mm at 180 mm
    ('  geom_point(size = 0.15, alpha = 0.4, stroke = 0) +',
     '  geom_point(size = 0.18, alpha = 0.45, stroke = 0) +'),
    ('linetype = "dashed", color = "#E64B35", linewidth = 0.4)',
     'linetype = "dashed", color = "#E64B35", linewidth = 0.25)'),
    # Panel A title moves onto A1 (a separate title strip forced a ~12 mm
    # minimum row height that starved the panels at 180 mm).
    ('''  labs(x = "Read counts (log10)", y = "Genes detected (log10)") +
  theme_pub + theme(legend.position = "none",
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0))''',
     '''  labs(x = "Read counts (log10)", y = "Genes detected (log10)",
       title = "A  Joint QC",
       subtitle = sprintf("Pre-filter: %d cells", ncol(raw))) +
  theme_pub + theme(legend.position = "none",
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0),
                     plot.subtitle = element_text(size = 8, color = "#555555", hjust = 0))'''),
    ('''  labs(x = "Genes detected (log10)", y = "% Mitochondrial") +
  theme_pub''',
     '''  labs(x = "Genes detected (log10)", y = "% Mitochondrial") +
  theme_pub + theme(legend.position = "bottom", legend.direction = "horizontal")'''),
    # A1/A2/A3 side by side: stacked, the three y-axis titles collided.
    ('pA_plots <- wrap_plots(pA1, pA2, pA3, ncol = 1)',
     'pA_plots <- wrap_plots(pA1, pA2, pA3, ncol = 3)'),
    ('pA <- wrap_plots(pA_title, pA_plots, ncol = 1, heights = c(0.06, 1))',
     'pA <- wrap_plots(pA_title, pA_plots, ncol = 1, heights = c(0.22, 1))'),
    # --------------------------------------------------- Panel B: filtering
    ('metric_labs <- c("nCount_RNA" = "Read counts (log10)", "nFeature_RNA" = "Genes detected (log10)", "percent.mt" = "% MT")',
     'metric_labs <- c("nCount_RNA" = "Reads", "nFeature_RNA" = "Genes", "percent.mt" = "% MT")'),
    ('scale_fill_manual(values = c("Before" = "#E0E0E0", "After" = "#0072B5")) +',
     '''scale_fill_manual(values = c("Before" = "#E0E0E0", "After" = "#0072B5")) +
  scale_y_continuous(n.breaks = 3) +   # only 3 y ticks fit the short panels'''),
    ('''  theme_pub + theme(axis.title.x = element_blank(),
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0))''',
     '''  theme_pub + theme(axis.title.x = element_blank(),
                     # "Before"/"After" collide in a 25 mm facet; the fill
                     # legend already names the two groups.
                     axis.text.x = element_blank(),
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0))'''),
    ('''  geom_violin(scale = "width", linewidth = 0.25, color = NA, alpha = 0.85) +
  geom_boxplot(width = 0.15, outlier.size = 0.3, linewidth = 0.25,
               fill = "white", alpha = 0.6, outlier.color = "#999999") +''',
     '''  geom_violin(scale = "width", linewidth = 0.15, color = NA, alpha = 0.85) +
  geom_boxplot(width = 0.15, outlier.size = 0.2, linewidth = 0.15,
               fill = "white", alpha = 0.6, outlier.color = "#999999") +'''),
    # ------------------------------------------- Panel C: SoupX ambient RNA
    ('''  labs(x = NULL, y = "Contamination (rho)",
       subtitle = sprintf("Median rho = %.4f (%.2f%%)",
                          median(contam_frac), median(contam_frac)*100)) +''',
     '''  scale_y_continuous(n.breaks = 4) +   # only 4 y ticks fit the short panel
  labs(x = NULL, y = "Contamination (rho)",
       subtitle = sprintf("Median rho = %.4f", median(contam_frac))) +'''),
    ('''  geom_violin(alpha = 0.25, linewidth = 0.3, color = NA) +
  geom_boxplot(width = 0.2, outlier.size = 0.3, linewidth = 0.3,
               fill = "white", alpha = 0.7, outlier.color = "#999999") +''',
     '''  geom_violin(alpha = 0.25, linewidth = 0.18, color = NA) +
  geom_boxplot(width = 0.2, outlier.size = 0.2, linewidth = 0.18,
               fill = "white", alpha = 0.7, outlier.color = "#999999") +'''),
    ('  geom_histogram(bins = 50, alpha = 0.5, color = "white", linewidth = 0.2) +',
     '  geom_histogram(bins = 50, alpha = 0.5, color = "white", linewidth = 0.12) +'),
    ('  labs(x = "Contamination fraction (rho)", y = "Cell count") +',
     '  labs(x = "rho", y = "Cell count") +'),
    # C3: rotated to a full-width vertical bar chart. As a 15-row horizontal
    # bar chart it needed ~45 mm of panel height, which no 180 mm layout can
    # spare; the width is free, so the gene labels go on the x axis instead.
    ('''  coord_flip() +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  labs(x = NULL, y = "Expression change (%)",
       subtitle = "Cardiac lineage markers") +
  theme_pub + theme(axis.text.y = element_text(size = 8, face = "italic"),
                     plot.margin = margin(l = 8, unit = "pt"))''',
     '''  geom_hline(yintercept = 0, linewidth = 0.18) +
  labs(x = NULL, y = "Change (%)") +
  theme_pub + theme(axis.text.x = element_text(size = 8.2, face = "italic",
                                               angle = 45, hjust = 1),
                     plot.margin = margin(l = 4, unit = "pt"))'''),
    # Panel C title onto C1, added after the marker set exists
    ('''markers_present <- intersect(cardiac_markers, names(gene_means_before))''',
     '''markers_present <- intersect(cardiac_markers, names(gene_means_before))

# 180 mm: panel C title moves onto C1 (same reason as panel A).
pC1 <- pC1 + labs(title = "C  Ambient RNA (SoupX)",
                  subtitle = sprintf("Median %.2f%% | %d markers",
                                     median(contam_frac) * 100,
                                     length(markers_present)))'''),
    # ------------------------------------------------ Panel D: doublet calls
    ('''    geom_col(fill = "#E64B35", width = 0.6, alpha = 0.85) +
    geom_hline(yintercept = overall_pct, linetype = "dashed", color = "#555555", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.1f%%", Pct), y = Pct + max(Pct)*0.08),
              size = 2.2, color = "#333333") +
    labs(x = "Cluster", y = "Doublets (%)",
         subtitle = sprintf("Per-cluster validation | Dashed = overall %.1f%% | No cluster enrichment",
                            overall_pct)) +
    theme_pub + theme(axis.text.x = element_text(size = 7, angle = 45, hjust = 1),
                       axis.title.x = element_blank())''',
     '''    geom_col(fill = "#E64B35", width = 0.75, alpha = 0.85) +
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
                       axis.title.x = element_blank())'''),
    ('''  labels = c(sprintf("Singlet (%d)", n_s), sprintf("Doublet (%d)", n_d))
  ) +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme_pub''',
     '''  labels = c(sprintf("Singlet (%d)", n_s), sprintf("Doublet (%d)", n_d))
  ) +
  labs(x = "UMAP 1", y = "UMAP 2",
       title = "D  Doublet Detection (scDblFinder)",
       subtitle = sprintf("%d doublets (%.2f%%)", n_d, n_d/ncol(dbl)*100)) +
  theme_pub + theme(plot.subtitle = element_text(size = 8, color = "#555555", hjust = 0))'''),
    ('pD_plots <- if (is.null(pD2)) pD1 else wrap_plots(pD1, pD2, ncol = 1, heights = c(1.5, 1))',
     'pD_plots <- if (is.null(pD2)) pD1 else wrap_plots(pD1, pD2, ncol = 1, heights = c(1, 1))'),
    # ----------------------------------------------- Panels E-H: UMAP panels
    ('  geom_point(size = 0.5, alpha = 0.7, stroke = 0) +',
     '  geom_point(size = 0.28, alpha = 0.7, stroke = 0) +'),
    ('''  theme_pub + theme(legend.direction = "horizontal",
                     legend.key.size = unit(0.3, "cm"),
                     legend.text = element_text(size = 7),
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0))''',
     '''  theme_pub + theme(legend.position = "bottom",
                     legend.direction = "horizontal",
                     legend.key.size = unit(0.22, "cm"),
                     legend.text = element_text(size = 8.4),
                     plot.title = element_text(size = 9.5, face = "bold", hjust = 0))'''),
    # titles/subtitles must fit a ~40 mm panel at 9.5 / 8 pt
    ('labs(title = "E  Merged UMAP (No Correction)",', 'labs(title = "E  Merged: condition",'),
    ('labs(title = "F  Merged UMAP by Sample",', 'labs(title = "F  Merged: sample",'),
    ('''       subtitle = sprintf("%d cells | %d samples | SORT-seq pooled design",
                          n_cells, n_samples),''',
     '''       subtitle = sprintf("%d cells, %d samples", n_cells, n_samples),'''),
    ('''       subtitle = sprintf("%d samples | SORT-seq pooled design",
                          n_samples),''',
     '''       subtitle = sprintf("%d samples; SORT-seq", n_samples),'''),
    # ------------------------------------------------- three-line table (S1)
    ('  base_size  = 9,', '  base_size  = 10,'),
    ('    fg_params   = list(hjust = 0, x = 0.12, fontsize = 7),',
     '    fg_params   = list(hjust = 0, x = 0.12, fontsize = 8),'),
    ('    fg_params        = list(fontface = "bold", fontsize = 7.5, hjust = 0, x = 0.12),',
     '    fg_params        = list(fontface = "bold", fontsize = 8, hjust = 0, x = 0.12),'),
    ('  theme(plot.title = element_text(size = 10, face = "bold", hjust = 0),',
     '  theme(plot.title = element_text(size = 9.5, face = "bold", hjust = 0),'),
    # ------------------------------------------------------------ assembly
    ('''fig1 <- wrap_plots(
  fig1_title,
  wrap_plots(pA, pB, ncol = 2, widths = c(0.55, 0.45)),
  pC,
  wrap_plots(pD, pE, pF, ncol = 3, widths = c(0.28, 0.36, 0.36)),
  wrap_plots(pG, pH, ncol = 2),
  ncol = 1, heights = c(0.04, 1.2, 1.3, 1.2, 0.9)
) +
  plot_annotation(
    title     = "Figure 1 | scRNA-seq Quality Control & Data Integration",
    caption   = NULL,
    theme     = theme(plot.title    = element_text(size = 13, face = "bold", family = "serif"),
                      plot.caption  = element_text(size = 8, color = "#666666", hjust = 0, family = "serif"),
                      plot.margin   = margin(b = 8))
  )''',
     '''# The standalone fig1_title row and the per-panel theme_void() title strips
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
    subtitle  = "GSE146285 mouse heart I/R (SORT-seq) | QC: reads>=500, genes>=200, %MT<=15% | 6,108 cells, 22 samples",
    caption   = paste0(
      "%MT <= 15% is myocardium-specific (cardiomyocytes ~30% mtDNA). B: log10 count metrics, linear %MT.\\n",
      "C: 15 cardiac lineage markers. D: per-cluster validation shows no false-negative doublet enrichment.\\n",
      "E-F: pooled SORT-seq design, no batch correction. G-H: RPCA integration, Sham6 excluded (22 cells)."
    ),
    theme     = theme(plot.title    = element_text(size = 10, face = "bold", family = "serif"),
                      plot.subtitle = element_text(size = 8, color = "#555555", hjust = 0, family = "serif"),
                      plot.caption  = element_text(size = 8, color = "#666666", hjust = 0, family = "serif"),
                      plot.margin   = margin(t = 2, b = 2))
  )'''),
    # --------------------------------------------------------------- save
    ('''dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(OUT_DIR, "Fig1_QC_final.pdf"), fig1, width = 14, height = 16, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig1_QC_final.png"), fig1, width = 14, height = 16, dpi = 300)''',
     '''FIG_DIR <- "D:/openclaw_workspace/figures_pub/output/Frontiers"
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
ggsave(file.path(FIG_DIR, "Fig1_QC.pdf"), fig1, width = 7.087, height = 9.45, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "Fig1_QC.png"), fig1, width = 7.087, height = 9.45, dpi = 600)'''),
]


def main() -> None:
    src = SRC.read_text(encoding="utf-8").replace("\r\n", "\n")
    missing = []
    for old, new in REPL:
        cnt = src.count(old)
        if cnt == 0:
            missing.append(old.splitlines()[0][:80])
            continue
        src = src.replace(old, new)
        print(f"ok x{cnt}: {old.splitlines()[0][:70]}")
    if missing:
        print("\n!! NOT FOUND:")
        for m in missing:
            print("   ", m)
        sys.exit(1)
    DST.write_text(src, encoding="utf-8")
    print(f"\nwrote {DST}")


if __name__ == "__main__":
    main()
