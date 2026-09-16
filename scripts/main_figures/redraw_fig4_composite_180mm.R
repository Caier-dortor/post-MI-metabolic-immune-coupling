###############################################################################
# Fig 4 composite (revision): Phagocytic burden and MHC-II capacity are
#   subtype-dependently coupled
#   Panel A: CM gene score (phagocytic footprint) per subtype x condition
#   Panel B: MHC-II pathway score per subtype x condition
#   Panel C: Phagocytosis-MHC-II coupling scatter (unified rho + 95% CI + partial rho)
#   Panel D: Iron metabolism gene expression dotplot
#   Panel E: Hmox1 expression across subtypes and conditions
#
# Gene sets: Methods 2.9 / 2.11 (exact match to unified coupling analysis)
#   CM:      Myh6 Myh7 Ttn Actc1 Nppa Nppb Ryr2 Myl2 Myl3 Acta1 Myl4 Casq2 Sln
#            Tnnt2 Tpm1 Mylpf Myl7 Tnni3 Tcap Pln  (20 genes)
#   MHC-II:  H2-Aa H2-Ab1 H2-Eb1 H2-DMa H2-DMb1 H2-DMb2 H2-Oa H2-Ob Cd74 Ciita
#            (10 genes)
#
# Encoding: celltype factor levels come from the RDS raw labels (real UTF-8 phi)
#   to avoid the Windows-locale "<U+03C6>" rendering bug. No phi is constructed
#   in source code.
#
# Unified rho labels (results/revision/unified/sortseq_unified_coupling.csv):
#   Spp1^hi Inf.:   rho = +0.313 [+0.147, +0.462], partial = +0.189 (n=127)
#   Scar-assoc.:    rho = +0.410 [+0.217, +0.572], partial = +0.331 (n=86)
#   Lyve1^hi Res.:  rho = +0.200 [+0.058, +0.334], partial = -0.043 (n=186)
#   Ccr2^hi Mono:   rho = +0.221 [+0.046, +0.382], partial = -0.054 (n=124)
#   Neutro/Mono:    rho = +0.112 [-0.025, +0.245], partial = -0.015 (n=206)
#   Proliferating:  rho = +0.312 [+0.072, +0.518], partial = +0.005 (n=64)
#   MI-restricted Spp1^hi: rho = +0.465 (p = 3e-04) vs IR rho = +0.027 (ns)
###############################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

set.seed(42)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"
FIG4_DIR <- file.path(OUT_DIR, "Fig4")
FRONTIERS_DIR <- file.path(OUT_DIR, "Frontiers")
dir.create(FIG4_DIR, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS(file.path(OUT_DIR, "fig1QC/immune_clean_6clusters.rds"))
DefaultAssay(obj) <- "RNA"
obj <- JoinLayers(obj, assay = "RNA")

# ---- Encoding-safe celltype levels: use raw labels from the RDS --------------
meta0 <- obj@meta.data
raw_labels <- sort(unique(as.character(meta0$celltype)))
label_key_map <- list(
  Lyve1  = raw_labels[grepl("^Lyve1",  raw_labels)],
  Ccr2   = raw_labels[grepl("^Ccr2",   raw_labels)],
  Spp1   = raw_labels[grepl("^Spp1",   raw_labels)],
  Scar   = raw_labels[grepl("^Scar",   raw_labels)],
  Neutro = raw_labels[grepl("^Neutro", raw_labels)],
  Prolif = raw_labels[grepl("^Prolif", raw_labels)]
)
celltype_levels <- unlist(label_key_map, use.names = FALSE)
stopifnot(length(celltype_levels) == 6, !any(is.na(celltype_levels)))
celltype_colors <- setNames(
  c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4"),
  celltype_levels
)
cond_levels <- c("Sham", "IR", "MI")

obj$celltype <- factor(as.character(obj$celltype), levels = celltype_levels)

# ======================== Gene sets (Methods 2.9 / 2.11) =====================
cm_footprint_genes <- intersect(c(
  "Myh6","Myh7","Ttn","Actc1","Nppa","Nppb","Ryr2","Myl2","Myl3","Acta1",
  "Myl4","Casq2","Sln","Tnnt2","Tpm1","Mylpf","Myl7","Tnni3","Tcap","Pln"
), rownames(obj))

mhc2_genes <- intersect(c(
  "H2-Aa","H2-Ab1","H2-Eb1","H2-DMa","H2-DMb1","H2-DMb2","H2-Oa","H2-Ob",
  "Cd74","Ciita"
), rownames(obj))

phago_receptors <- intersect(c(
  "Trem2", "Cd36", "Msr1", "Marco", "Axl", "Mertk",
  "Cd68", "Lrp1", "Stab1", "Timd4", "Itgav", "Itgb3",
  "Scarf1", "Lgals3", "Colec12", "Cd163"
), rownames(obj))

iron_genes <- intersect(c(
  "Hmox1", "Fth1", "Ftl1", "Tfrc", "Slc40a1", "Slc11a1",
  "Heph", "Cp", "Steap3", "Ncoa4", "Ireb2", "Fpn1"
), rownames(obj))

cat("CM genes:", length(cm_footprint_genes),
    "| MHC2 genes:", length(mhc2_genes),
    "| phago receptors:", length(phago_receptors),
    "| iron genes:", length(iron_genes), "\n")

# ======================== Module scores ======================================
message("Computing module scores...")
obj <- AddModuleScore(obj, features = list(cm = cm_footprint_genes),
                      name = "CM_score", ctrl = min(20, nrow(obj)))
obj <- AddModuleScore(obj, features = list(mhc2 = mhc2_genes),
                      name = "MHC2_score", ctrl = min(20, nrow(obj)))

meta <- obj@meta.data
meta$celltype <- factor(as.character(meta$celltype), levels = celltype_levels)
meta$condition <- factor(as.character(meta$condition), levels = cond_levels)
meta <- meta[!is.na(meta$celltype), ]
cat("Cells:", nrow(meta), "\n")

# Facet labels: full names clip inside ~24 mm facets at 180 mm, so panels
# A/B/C use compact tags (full names are expanded in the figure caption).
short_labels <- c("Lyve1", "Ccr2", "Spp1", "Scar", "Neutro", "Prolif.")
names(short_labels) <- celltype_levels

# ======================== Panel A: Phagocytic footprint ======================
message("Panel A: CM gene score")

pA <- ggplot(meta, aes(x = condition, y = CM_score1, fill = celltype)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5, linewidth = 0.18) +
  scale_fill_manual(values = celltype_colors, name = "", guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ celltype, scales = "free_y", ncol = 3,
             labeller = labeller(celltype = short_labels)) +
  labs(title = "A  Phagocytic Footprint (CM mRNA)",
       y = "CM gene module score",
       subtitle = sprintf("%d/%d CM genes | AddModuleScore | %d cells",
                          length(cm_footprint_genes), 20L, nrow(meta))) +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(axis.title.x = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        plot.title = element_text(face = "bold", size = 9.5, hjust = 0),
        plot.subtitle = element_text(size = 8, hjust = 0, color = "grey30"),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 8),
        panel.spacing = unit(0.55, "lines"))

cm_summary <- meta %>%
  group_by(celltype, condition) %>%
  summarise(median_score = median(CM_score1), .groups = "drop")
cat("CM score summary (median):\n")
print(as.data.frame(cm_summary %>% tidyr::pivot_wider(names_from = condition, values_from = median_score)), row.names = FALSE)

# ======================== Panel B: MHC-II pathway ============================
message("Panel B: MHC-II pathway score")

pB <- ggplot(meta, aes(x = condition, y = MHC2_score1, fill = celltype)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5, linewidth = 0.18) +
  scale_fill_manual(values = celltype_colors, name = "", guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ celltype, scales = "free_y", ncol = 3,
             labeller = labeller(celltype = short_labels)) +
  labs(title = "B  MHC-II Antigen-Presentation",
       y = "MHC-II pathway module score",
       subtitle = sprintf("%d/%d MHC-II genes | AddModuleScore",
                          length(mhc2_genes), 10L)) +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(axis.title.x = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        plot.title = element_text(face = "bold", size = 9.5, hjust = 0),
        plot.subtitle = element_text(size = 8, hjust = 0, color = "grey30"),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 8),
        panel.spacing = unit(0.55, "lines"))

# ======================== Panel C: Coupling scatter (unified rho) ============
message("Panel C: Phagocytosis-MHC-II coupling (unified rho labels)")

rho_labels_df <- data.frame(
  celltype = celltype_levels,
  rho = c(0.200218193007567, 0.220670338316286, 0.312933539557555,
          0.40970800509458, 0.112307687027904, 0.311904761904762),
  ci_low = c(0.0580072861485136, 0.0461460357687412, 0.146714427970304,
             0.216634650271516, -0.0247764874138712, 0.0715791516164812),
  ci_high = c(0.33446496571769, 0.3821222935243, 0.461965603198314,
              0.571937987990068, 0.245246233479593, 0.518002870531958),
  n = c(186L, 124L, 127L, 86L, 206L, 64L),
  partial_rho = c(-0.0425675348022151, -0.0538114443639582, 0.189004774762654,
                  0.331165695745217, -0.0147650879256546, 0.00451100906405286),
  stringsAsFactors = FALSE
)
rho_labels_df$label_text <- paste0(
  "\u03c1 = ", sprintf("%.2f", rho_labels_df$rho), "\n",
  "[", sprintf("%.2f", rho_labels_df$ci_low),
  ", ", sprintf("%.2f", rho_labels_df$ci_high), "]"
)
rho_labels_df$celltype <- factor(rho_labels_df$celltype, levels = celltype_levels)

label_pos <- meta %>%
  group_by(celltype) %>%
  summarise(
    x_pos = min(CM_score1, na.rm = TRUE) + 0.02 * diff(range(CM_score1, na.rm = TRUE)),
    y_pos = max(MHC2_score1, na.rm = TRUE) - 0.05 * diff(range(MHC2_score1, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(celltype = factor(as.character(celltype), levels = celltype_levels))

rho_labels_df <- rho_labels_df %>% left_join(label_pos, by = "celltype")

pC <- ggplot(meta, aes(x = CM_score1, y = MHC2_score1)) +
  geom_point(aes(fill = celltype), size = 0.30, alpha = 0.55,
             shape = 21, stroke = 0.03, color = "grey30") +
  geom_smooth(aes(color = celltype), method = "lm", se = TRUE,
              linewidth = 0.45, alpha = 0.15, formula = y ~ x) +
  geom_label(data = rho_labels_df,
             aes(x = x_pos, y = y_pos, label = label_text),
             size = 2.85, hjust = 0, vjust = 1, inherit.aes = FALSE,
             color = "grey10", fill = "white", alpha = 0.8,
             linewidth = 0, label.padding = unit(0.12, "lines"),
             label.r = unit(0.05, "lines"), lineheight = 0.9) +
  scale_fill_manual(values = celltype_colors, guide = "none") +
  scale_color_manual(values = celltype_colors, guide = "none") +
  facet_wrap(~ celltype, ncol = 3, scales = "free",
             labeller = labeller(celltype = short_labels)) +
  scale_x_continuous(n.breaks = 3) +
  scale_y_continuous(n.breaks = 3) +
  labs(title = "C  Phagocytosis\u2013MHC-II Coupling",
       subtitle = "Spearman \u03c1, 95% Fisher-z CI | partial \u03c1 in caption",
       x = "CM gene module score (phagocytic footprint)",
       y = "MHC-II pathway score") +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 9.5, hjust = 0),
        plot.subtitle = element_text(size = 8, hjust = 0, color = "grey30"),
        strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold", size = 8),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "grey95", linewidth = 0.25))

cat("\nRecomputed per-subtype rho (QC vs unified labels):\n")
for (ct in celltype_levels) {
  sd <- meta[meta$celltype == ct, ]
  r <- suppressWarnings(cor(sd$CM_score1, sd$MHC2_score1, method = "spearman", use = "complete.obs"))
  lr <- rho_labels_df[rho_labels_df$celltype == ct, ]
  cat(sprintf("  %-22s: rho = %+.3f (n=%d) | unified: %+.3f [%+.3f, %+.3f]\n",
              ct, r, nrow(sd), lr$rho, lr$ci_low, lr$ci_high))
}

# ======================== Panel D: Iron metabolism dotplot ===================
message("Panel D: Iron metabolism")

iron_key <- intersect(c("Hmox1", "Fth1", "Ftl1", "Tfrc", "Slc40a1", "Slc11a1"), rownames(obj))

pD <- DotPlot(obj, features = iron_key, group.by = "celltype",
               cols = c("lightgrey", "#E64B35"), dot.scale = 4) +
  RotatedAxis() +
  scale_y_discrete(labels = short_labels) +
  guides(colour = guide_colourbar(title = "Avg expr",
                                  barheight = unit(2.2, "cm"),
                                  barwidth = unit(0.28, "cm")),
         size = guide_legend(title = "Pct expr",
                             keyheight = unit(0.30, "cm"),
                             keywidth = unit(0.30, "cm"))) +
  labs(title = "D  Iron-Metabolism Genes",
       x = "", y = "") +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 8),
        axis.text.y = element_text(size = 8, face = "bold"),
        plot.title = element_text(face = "bold", size = 9.5, hjust = 0),
        panel.grid.major = element_line(color = "grey92"),
        panel.grid.minor = element_blank())

# ======================== Panel E: Hmox1 expression ==========================
message("Panel E: Hmox1 expression")

meta$Hmox1_log1p <- FetchData(obj, vars = "Hmox1")[, 1]

# Short labels without phi (prefix-mapped from raw RDS labels)
short_labels <- c("Lyve1^hi Res.", "Ccr2^hi Mono", "Spp1^hi Inf.",
                  "Scar-assoc.", "Neutro/Mono", "Proliferating")
names(short_labels) <- celltype_levels
meta$celltype_short <- factor(short_labels[as.character(meta$celltype)],
                              levels = unname(short_labels))

hmox1_summary <- meta %>%
  group_by(celltype_short, condition) %>%
  summarise(mean_hmox1 = mean(Hmox1_log1p), .groups = "drop")
cat("\nHmox1 mean log1p per subtype x condition:\n")
print(as.data.frame(hmox1_summary %>% tidyr::pivot_wider(names_from = condition, values_from = mean_hmox1)), row.names = FALSE)

# Dynamic caption numbers
lyve1_sham <- hmox1_summary$mean_hmox1[hmox1_summary$celltype_short == "Lyve1^hi Res." & hmox1_summary$condition == "Sham"]
lyve1_mi   <- hmox1_summary$mean_hmox1[hmox1_summary$celltype_short == "Lyve1^hi Res." & hmox1_summary$condition == "MI"]
spp1_mi    <- hmox1_summary$mean_hmox1[hmox1_summary$celltype_short == "Spp1^hi Inf." & hmox1_summary$condition == "MI"]

pE <- ggplot(meta, aes(x = condition, y = Hmox1_log1p, fill = celltype)) +
  geom_violin(alpha = 0.7, linewidth = 0.15) +
  scale_fill_manual(values = celltype_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  facet_wrap(~ celltype_short, scales = "free_y", ncol = 3) +
  labs(title = "E  Hmox1 Expression:\nIschemic Stress + Phagocytic Iron",
       x = "", y = "Hmox1 (log1p)") +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(axis.text.x = element_text(size = 8),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 8),
        plot.title = element_text(face = "bold", size = 9.5, hjust = 0),
        panel.spacing = unit(0.6, "lines"))

# ======================== Combine ============================================
message("Combining Fig 4 panels...")

combined <- (pA + pB) / pC / wrap_plots(pD, pE, ncol = 2) +
  plot_annotation(
    title = "Figure 4 | Phagocytic burden and MHC-II presentation are subtype-dependent and coupled",
    subtitle = sprintf("%d/20 CM genes | %d/10 MHC-II genes | %d iron genes | %d cells (SORT-seq, GSE146285)",
                       length(cm_footprint_genes), length(mhc2_genes), length(iron_key), nrow(meta)),
    caption = paste0(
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
    ),
    theme = theme(plot.title = element_text(size = 9.5, face = "bold", family = "serif"),
                  plot.subtitle = element_text(size = 8, color = "#555555", family = "serif"),
                  plot.caption = element_text(size = 8, color = "#666666", hjust = 0, family = "serif"))
  )

# Save to output/Fig4 (canonical location)
ggsave(file.path(FIG4_DIR, "Fig4_phagocytosis_MHC2.pdf"), combined,
       width = 7.087, height = 9.45, device = cairo_pdf)
ggsave(file.path(FIG4_DIR, "Fig4_phagocytosis_MHC2.png"), combined,
       width = 7.087, height = 9.45, dpi = 600)

# Copy to Frontiers submission folder (file.copy avoids re-rendering; the
# Frontiers PDF may be locked by a previewer, in which case we warn loudly)
frontiers_targets <- c(
  file.path(FRONTIERS_DIR, "Fig4_phagocytosis_MHC2.pdf"),
  file.path(FRONTIERS_DIR, "Fig4_phagocytosis_MHC2.png")
)
frontiers_sources <- c(
  file.path(FIG4_DIR, "Fig4_phagocytosis_MHC2.pdf"),
  file.path(FIG4_DIR, "Fig4_phagocytosis_MHC2.png")
)
for (i in seq_along(frontiers_sources)) {
  ok <- tryCatch(file.copy(frontiers_sources[i], frontiers_targets[i], overwrite = TRUE),
                 error = function(e) FALSE)
  if (!isTRUE(ok)) {
    warning("Could not overwrite ", frontiers_targets[i],
            " -- close any PDF/PNG viewer locking it, then copy manually from ",
            frontiers_sources[i])
  } else {
    message("Copied -> ", frontiers_targets[i])
  }
}

message("Fig 4 composite saved:")
message("  ", file.path(FIG4_DIR, "Fig4_phagocytosis_MHC2.pdf"))
message("  ", file.path(FRONTIERS_DIR, "Fig4_phagocytosis_MHC2.pdf"))
