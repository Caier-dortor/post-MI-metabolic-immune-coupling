# -*- coding: utf-8 -*-
"""Hand-tuned 180 mm re-typesetting of redraw_fig4_composite.R.

Blind canvas scaling fails at 180 mm: 5 panels x 88 mm each cannot hold the
original 11-13 pt titles and long subtitles, and dot plots turn into blobs.
This rewrites a copy with (1) shortened titles/subtitles/caption re-wrapped,
(2) compact 3-line rho labels, (3) reduced point/line sizes, (4) a full-page
180 x 240 mm canvas, (5) every text spec >= 8 pt.

r11 (2026-09-14): Panel C de-cluttering. The 3-line rho/CI/partial+n labels
overflowed the ~15 mm facets at 180 mm (CI bracket clipped) and covered the
scatter. In-facet labels are now 2 short lines (rho + 95% CI, 2 dp) drawn as
white-backed geom_label; partial rho moves to the figure caption (all six
values) and n stays in the manuscript legend / Table S23.
"""
import re
import sys
from pathlib import Path

SRC = Path(r"D:\openclaw_workspace\figures_pub\scripts\revision_analysis\redraw_fig4_composite.R")
DST = Path(r"D:\openclaw_workspace\figures_pub\scripts\revision_analysis\redraw_fig4_composite_180mm.R")

REPL: list[tuple[str, str]] = [
    # ---------- panel titles (88 mm panels @ 9.5 pt => <= 46 chars) ----------
    ('labs(title = "A  Phagocytic Footprint: CM mRNA in Macrophages",',
     'labs(title = "A  Phagocytic Footprint (CM mRNA)",'),
    ('labs(title = "B  Antigen Presentation Capacity: MHC-II Pathway",',
     'labs(title = "B  MHC-II Antigen-Presentation",'),
    (r'labs(title = "C  Phagocytosis\u2013MHC-II Coupling (Per-Cell)",',
     r'labs(title = "C  Phagocytosis\u2013MHC-II Coupling",'),
    ('labs(title = "D  Iron Metabolism Gene Expression",',
     'labs(title = "D  Iron-Metabolism Genes",'),
    ('labs(title = "E  Hmox1 Expression: Heme Degradation by Ischemic Stress + Phagocytic Iron",',
     'labs(title = "E  Hmox1 Expression:\\nIschemic Stress + Phagocytic Iron",'),
    # ---------- panel subtitles (8 pt => <= 56 chars per 88 mm) ----------
    ('subtitle = sprintf("CM footprint: %d/%d genes detected in SORT-seq (Methods 2.9) | AddModuleScore | %d cells",',
     'subtitle = sprintf("%d/%d CM genes detected | AddModuleScore | %d cells",'),
    ('subtitle = sprintf("MHC-II pathway: %d/%d genes detected in SORT-seq (Methods 2.11) | AddModuleScore",',
     'subtitle = sprintf("%d/%d MHC-II genes detected | AddModuleScore",'),
    (r'subtitle = "SORT-seq (GSE146285) | Spearman \u03c1 with 95% CI | \u03c1_part controls nFeature_RNA",',
     r'subtitle = "Spearman \u03c1, 95% Fisher-z CI | partial \u03c1 in caption",'),
    # ---------- compact 2-line rho labels (r11: partial rho + n -> caption) ----
    (r'''rho_labels_df$label_text <- paste0(
  "\u03c1 = ", sprintf("%+.3f", rho_labels_df$rho),
  " [", sprintf("%+.3f", rho_labels_df$ci_low),
  ", ", sprintf("%+.3f", rho_labels_df$ci_high), "]\n",
  "\u03c1_part = ", sprintf("%+.3f", rho_labels_df$partial_rho),
  " | n = ", rho_labels_df$n
)''',
     r'''rho_labels_df$label_text <- paste0(
  "\u03c1 = ", sprintf("%.2f", rho_labels_df$rho), "\n",
  "[", sprintf("%.2f", rho_labels_df$ci_low),
  ", ", sprintf("%.2f", rho_labels_df$ci_high), "]"
)'''),
    # ---------- figure-level title / subtitle / caption ----------
    ('    title = "Figure 4 | Phagocytic burden and MHC-II antigen-presenting capacity are coupled in a subtype-dependent manner",',
     '    title = "Figure 4 | Phagocytic burden and MHC-II presentation are subtype-dependent and coupled",'),
    ('''    subtitle = sprintf("CM footprint: %d/20 genes detected | MHC-II pathway: %d/10 genes detected | Iron metabolism: %d genes | %d cells (SORT-seq, GSE146285)",
                       length(cm_footprint_genes), length(mhc2_genes), length(iron_key), nrow(meta)),''',
     '''    subtitle = sprintf("%d/20 CM genes | %d/10 MHC-II genes | %d iron genes | %d cells (SORT-seq, GSE146285)",
                       length(cm_footprint_genes), length(mhc2_genes), length(iron_key), nrow(meta)),'''),
    (r'''    caption = paste0(
      "Module scores: AddModuleScore with unified gene sets (Methods 2.9 / 2.11).\n",
      "Per-cell Spearman \u03c1 (CM vs MHC-II): Spp1^hi Inf. \u03c1 = +0.313 [+0.147, +0.462], partial \u03c1 = +0.189 | Scar-assoc. \u03c1 = +0.410 [+0.217, +0.572], partial \u03c1 = +0.331.\n",
      "Coupling is positive across subtypes (not a trade-off). Spp1^hi Inf. coupling is MI-restricted: \u03c1 = +0.465 (p = 3e-04) in MI vs \u03c1 = +0.027 (ns) in IR.\n",
      sprintf("Hmox1 induced by ischemic stress (Lyve1^hi Res. Sham %.2f -> MI %.2f log1p) and phagocytic heme/iron (Spp1^hi Inf. MI: %.2f log1p).",
              lyve1_sham, lyve1_mi, spp1_mi)
    ),''',
     r'''    caption = paste0(
      "Module scores: AddModuleScore with unified gene sets (Methods 2.9 / 2.11).\n",
      "Per-cell Spearman \u03c1 (CM vs MHC-II): Spp1^hi Inf. \u03c1 = +0.313 [+0.147, +0.462], partial \u03c1 = +0.189;\n",
      "Scar-assoc. \u03c1 = +0.410 [+0.217, +0.572], partial \u03c1 = +0.331. Coupling is positive across subtypes.\n",
      "Spp1^hi Inf. coupling is MI-restricted: \u03c1 = +0.465 (p = 3e-04) in MI vs \u03c1 = +0.027 (ns) in IR.\n",
      "Partial \u03c1 (library-complexity-controlled) per facet: Lyve1 -0.043, Ccr2 -0.054, Spp1 +0.189, Scar +0.331, Neutro -0.015, Prolif +0.005.\n",
      "Facet tags: Lyve1 = Lyve1^hi Res. M\u03c6 | Ccr2 = Ccr2^hi Mono | Spp1 = Spp1^hi Inf. M\u03c6 |\n",
      "Scar = Scar-assoc. M\u03c6 | Neutro = Neutro/Mono | Prolif. = Proliferating.\n",
      sprintf("Hmox1 induced by ischemic stress (Lyve1^hi Res. Sham %.2f -> MI %.2f log1p);\n",
              lyve1_sham, lyve1_mi),
      sprintf("phagocytic heme/iron in Spp1^hi Inf. MI: %.2f log1p.", spp1_mi)
    ),'''),
    # ---------- point / line sizes (mm, absolute) ----------
    ('geom_point(aes(fill = celltype), size = 0.6, alpha = 0.55,',
     'geom_point(aes(fill = celltype), size = 0.30, alpha = 0.55,'),
    ('shape = 21, stroke = 0.05, color = "grey30") +',
     'shape = 21, stroke = 0.03, color = "grey30") +'),
    ('              linewidth = 0.8, alpha = 0.15, formula = y ~ x) +',
     '              linewidth = 0.45, alpha = 0.15, formula = y ~ x) +'),
    # r11: white-backed geom_label, 8.08 pt, replaces plain geom_text so the
    # 2-line rho label stays readable over the point cloud (replaces the old
    # standalone "size = 2.4 -> 2.85" entry).
    ('''  geom_text(data = rho_labels_df,
            aes(x = x_pos, y = y_pos, label = label_text),
            size = 2.4, hjust = 0, vjust = 1, inherit.aes = FALSE,
            color = "grey10", lineheight = 0.9) +''',
     '''  geom_label(data = rho_labels_df,
             aes(x = x_pos, y = y_pos, label = label_text),
             size = 2.85, hjust = 0, vjust = 1, inherit.aes = FALSE,
             color = "grey10", fill = "white", alpha = 0.8,
             linewidth = 0, label.padding = unit(0.12, "lines"),
             label.r = unit(0.05, "lines"), lineheight = 0.9) +'''),
    ('geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5, linewidth = 0.25) +',
     'geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5, linewidth = 0.18) +'),
    ('geom_violin(alpha = 0.7, linewidth = 0.2) +',
     'geom_violin(alpha = 0.7, linewidth = 0.15) +'),
    ('dot.scale = 6) +', 'dot.scale = 4) +'),
    ('panel.grid.major = element_line(color = "grey95", linewidth = 0.3))',
     'panel.grid.major = element_line(color = "grey95", linewidth = 0.25))'),
    # ---------- font hierarchy: everything >= 8 pt ----------
    ('plot.title = element_text(face = "bold", size = 11, hjust = 0)',
     'plot.title = element_text(face = "bold", size = 9.5, hjust = 0)'),
    ('strip.text = element_text(face = "bold", size = 9)',
     'strip.text = element_text(face = "bold", size = 8)'),
    ('plot.subtitle = element_text(size = 8.5, hjust = 0, color = "grey30")',
     'plot.subtitle = element_text(size = 8, hjust = 0, color = "grey30")'),
    ('axis.text.y = element_text(size = 9, face = "bold")',
     'axis.text.y = element_text(size = 8, face = "bold")'),
    ('axis.text.x = element_text(size = 9)',
     'axis.text.x = element_text(size = 8)'),
    ('theme(plot.title = element_text(size = 13, face = "bold", family = "serif"),',
     'theme(plot.title = element_text(size = 9.5, face = "bold", family = "serif"),'),
    ('plot.subtitle = element_text(size = 9, color = "#555555", family = "serif")',
     'plot.subtitle = element_text(size = 8, color = "#555555", family = "serif")'),
    # ---------- full-page 180 x 240 mm canvas ----------
    ('ggsave(file.path(FIG4_DIR, "Fig4_phagocytosis_MHC2.pdf"), combined,\n       width = 14, height = 12, device = cairo_pdf)',
     'ggsave(file.path(FIG4_DIR, "Fig4_phagocytosis_MHC2.pdf"), combined,\n       width = 7.087, height = 9.45, device = cairo_pdf)'),
    ('ggsave(file.path(FIG4_DIR, "Fig4_phagocytosis_MHC2.png"), combined,\n       width = 14, height = 12, dpi = 400)',
     'ggsave(file.path(FIG4_DIR, "Fig4_phagocytosis_MHC2.png"), combined,\n       width = 7.087, height = 9.45, dpi = 600)'),
    # ---------- short facet labels (full labels clip in narrow facets) ----------
    ('# ======================== Panel A: Phagocytic footprint ======================',
     '# Facet labels: full names clip inside ~24 mm facets at 180 mm, so panels\n'
     '# A/B/C use compact tags (full names are expanded in the figure caption).\n'
     'short_labels <- c("Lyve1", "Ccr2", "Spp1", "Scar", "Neutro", "Prolif.")\n'
     'names(short_labels) <- celltype_levels\n\n'
     '# ======================== Panel A: Phagocytic footprint ======================'),
    ('facet_wrap(~ celltype, scales = "free_y", ncol = 3) +',
     'facet_wrap(~ celltype, scales = "free_y", ncol = 3,\n             labeller = labeller(celltype = short_labels)) +'),
    ('facet_wrap(~ celltype, ncol = 3, scales = "free") +',
     '''facet_wrap(~ celltype, ncol = 3, scales = "free",
             labeller = labeller(celltype = short_labels)) +
  scale_x_continuous(n.breaks = 3) +
  scale_y_continuous(n.breaks = 3) +'''),
    # ---------- A/B subtitles: explicit 8 pt + shorter (they were colliding) ----------
    ('subtitle = sprintf("%d/%d CM genes detected | AddModuleScore | %d cells",',
     'subtitle = sprintf("%d/%d CM genes | AddModuleScore | %d cells",'),
    ('subtitle = sprintf("%d/%d MHC-II genes detected | AddModuleScore",',
     'subtitle = sprintf("%d/%d MHC-II genes | AddModuleScore",'),
    ('''  theme(axis.title.x = element_blank(),
        plot.title = element_text(face = "bold", size = 9.5, hjust = 0),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 8),
        panel.spacing = unit(0.8, "lines"))''',
     '''  theme(axis.title.x = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        plot.title = element_text(face = "bold", size = 9.5, hjust = 0),
        plot.subtitle = element_text(size = 8, hjust = 0, color = "grey30"),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 8),
        panel.spacing = unit(0.55, "lines"))'''),
    ('x = "", y = "Hmox1 (log-normalized)") +', 'x = "", y = "Hmox1 (log1p)") +'),
    # ---------- r11b: Panel C gets its own full-width row --------------------
    # C sharing a row with D left only ~32 pt per scatter facet, so even the
    # 2-line rho labels clipped at the facet edge. Full-width C doubles the
    # facet width; D pairs with E in the bottom row (same nesting pattern as
    # Fig2's wrap_plots(p2D, p2E, ncol = 2), proven there).
    ('combined <- (pA + pB) / (pC + pD) / pE +',
     'combined <- (pA + pB) / pC / wrap_plots(pD, pE, ncol = 2) +'),
    # ---------- r11c2: shorten Panel D row labels -----------------------------
    # With C full-width, D+E share the bottom row; patchwork honours content
    # minimum widths, and D's long raw row labels (Lyve1^hi Res. Mphi, ~85 pt)
    # starve E down to ~50 pt facets (clipped strips, overlapping x labels).
    # The short tags (already defined for the A/B/C labellers, expanded in the
    # caption's Facet tags line) cut D's minimum by ~55 pt and free E.
    ('  RotatedAxis() +',
     '  RotatedAxis() +\n  scale_y_discrete(labels = short_labels) +\n'
     '  guides(colour = guide_colourbar(title = "Avg expr"),\n'
     '         size = guide_legend(title = "Pct expr")) +'),
]


def main() -> None:
    src = SRC.read_text(encoding="utf-8")
    missing = []
    for old, new in REPL:
        cnt = src.count(old)
        if cnt == 0:
            missing.append(old[:70])
            continue
        src = src.replace(old, new)
        print(f"ok x{cnt}: {new.splitlines()[0][:76]}")
    if missing:
        print("\n!! NOT FOUND:")
        for m in missing:
            print("   ", m)
        sys.exit(1)
    DST.write_text(src, encoding="utf-8")
    print(f"\nwrote {DST} ({len(REPL)} replacement groups)")


if __name__ == "__main__":
    main()
