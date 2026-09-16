###############################################################################
# Fig 4C: Per-subtype Spearman scatter for CM_score ~ MHC2_score
# (Using SORT-seq immune_clean_6clusters.rds + unified SORT-seq ρ labels)
#
# Outputs:
#   Fig4C_phagocytosis_MHC2_coupling.pdf  (panel C only)
#   Fig4C_phagocytosis_MHC2_coupling.png
#
# Numbers (unified SORT-seq, from results/revision/unified/sortseq_unified_coupling.csv):
#   Spp1^hi Inf. Mφ:   ρ = +0.313 [0.147, 0.462], partial ρ = +0.189 (n=127)
#   Scar-assoc. Mφ:    ρ = +0.410 [0.217, 0.572], partial ρ = +0.331 (n=86)
#   Lyve1^hi Res. Mφ:  ρ = +0.200 [0.058, 0.334], partial ρ = -0.043 (n=186)
#   Ccr2^hi Mono:      ρ = +0.221 [0.046, 0.382], partial ρ = -0.054 (n=124)
#   Neutro/Mono:       ρ = +0.112 [-0.025, 0.245], partial ρ = -0.015 (n=206)
#   Proliferating:     ρ = +0.312 [0.072, 0.518], partial ρ = +0.005 (n=64)
#
# NOTE: Encoding-sensitive level matching. RDS uses φ (U+03C6) bytes.
#   To avoid UTF-8/locale issues, use as.character() for filtering and patch
#   the displayed level name with the actual φ character at print time.
###############################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

set.seed(42)

# Load SORT-seq immune RDS
obj <- readRDS("D:/openclaw_workspace/figures_pub/output/fig1QC/immune_clean_6clusters.rds")
DefaultAssay(obj) <- "RNA"
obj <- JoinLayers(obj, assay = "RNA")  # join v5 layers so AddModuleScore works

# Use the EXACT labels present in the RDS as display labels; build an internal
# key column for safe matching. This avoids constructing φ in source code.
meta <- obj@meta.data
raw_labels <- sort(unique(as.character(meta$celltype)))
cat("Raw labels in RDS:\n")
print(raw_labels)

# Color map keyed by raw label (order as in unified CSV / manuscript)
label_key_map <- list(
  Lyve1  = raw_labels[grepl("^Lyve1", raw_labels)],
  Ccr2   = raw_labels[grepl("^Ccr2",  raw_labels)],
  Spp1   = raw_labels[grepl("^Spp1",  raw_labels)],
  Scar   = raw_labels[grepl("^Scar",  raw_labels)],
  Neutro = raw_labels[grepl("^Neutro", raw_labels)],
  Prolif = raw_labels[grepl("^Prolif", raw_labels)]
)
celltype_levels <- unlist(label_key_map, use.names = FALSE)
celltype_colors <- setNames(
  c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4"),
  celltype_levels
)

meta$celltype <- factor(meta$celltype, levels = celltype_levels)
cat("Celltype counts (RDS labels):\n")
print(table(meta$celltype, useNA = "ifany"))

# 20 CM genes (Methods §2.9 - exact match to unified coupling analysis)
cm_footprint_genes <- intersect(c(
  "Myh6","Myh7","Ttn","Actc1","Nppa","Nppb","Ryr2","Myl2","Myl3","Acta1",
  "Myl4","Casq2","Sln","Tnnt2","Tpm1","Mylpf","Myl7","Tnni3","Tcap","Pln"
), rownames(obj))

# 10 MHC-II pathway genes (Methods §2.11 - exact match to unified coupling analysis)
mhc2_genes <- intersect(c(
  "H2-Aa","H2-Ab1","H2-Eb1","H2-DMa","H2-DMb1","H2-DMb2","H2-Oa","H2-Ob","Cd74","Ciita"
), rownames(obj))

cat("CM genes:", length(cm_footprint_genes), "\n")
cat("MHC2 genes:", length(mhc2_genes), "\n")

# Compute module scores (AddModuleScore, same params as Fig5)
obj <- AddModuleScore(obj, features = list(cm = cm_footprint_genes),
                      name = "CM_score", ctrl = min(20, nrow(obj)))
obj <- AddModuleScore(obj, features = list(mhc2 = mhc2_genes),
                      name = "MHC2_score", ctrl = min(20, nrow(obj)))

# Refresh meta to include new scores; keep RDS labels as factor levels
meta <- obj@meta.data
meta$celltype <- factor(as.character(meta$celltype), levels = celltype_levels)

# Drop NAs (should be none, but safety)
meta <- meta[!is.na(meta$celltype), ]
cat("Meta rows after score computation:", nrow(meta), "\n")

# Unified coupling ρ + 95% CI (from sortseq_unified_coupling.csv)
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

# Build per-subtype label text
rho_labels_df$label_text <- paste0(
  "\u03c1 = ", sprintf("%+.3f", rho_labels_df$rho),
  " [", sprintf("%+.3f", rho_labels_df$ci_low),
  ", ", sprintf("%+.3f", rho_labels_df$ci_high), "]\n",
  "\u03c1_part = ", sprintf("%+.3f", rho_labels_df$partial_rho),
  " | n = ", rho_labels_df$n
)
rho_labels_df$celltype <- factor(rho_labels_df$celltype, levels = celltype_levels)

# Per-panel label position (top-left of each facet)
label_pos <- meta %>%
  group_by(celltype) %>%
  summarise(
    x_pos = min(CM_score1, na.rm = TRUE) + 0.02 * diff(range(CM_score1, na.rm = TRUE)),
    y_pos = max(MHC2_score1, na.rm = TRUE) - 0.05 * diff(range(MHC2_score1, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(celltype = factor(as.character(celltype), levels = celltype_levels))

rho_labels_df <- rho_labels_df %>%
  left_join(label_pos, by = "celltype")

# Per-subtype per-cell colors (filled)
pC <- ggplot(meta, aes(x = CM_score1, y = MHC2_score1)) +
  geom_point(aes(fill = celltype), size = 0.7, alpha = 0.55,
             shape = 21, stroke = 0.05, color = "grey30") +
  geom_smooth(aes(color = celltype), method = "lm", se = TRUE,
              linewidth = 0.8, alpha = 0.15, formula = y ~ x) +
  geom_text(data = rho_labels_df,
            aes(x = x_pos, y = y_pos, label = label_text),
            size = 2.6, hjust = 0, vjust = 1, inherit.aes = FALSE,
            color = "grey10", lineheight = 0.9) +
  scale_fill_manual(values = celltype_colors, guide = "none") +
  scale_color_manual(values = celltype_colors, guide = "none") +
  facet_wrap(~ celltype, ncol = 3, scales = "free") +
  labs(
    title = "C  Phagocytosis\u2013MHC-II Coupling (Per-Cell)",
    subtitle = "SORT-seq (GSE146285) | CM gene score ~ MHC-II pathway score",
    x = "CM gene module score (phagocytic footprint)",
    y = "MHC-II pathway score"
  ) +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 11, hjust = 0),
    plot.subtitle = element_text(size = 8.5, hjust = 0, color = "grey30"),
    strip.background = element_rect(fill = "grey92"),
    strip.text = element_text(face = "bold", size = 9),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey95", linewidth = 0.3)
  )

# Save
out_dir <- "D:/openclaw_workspace/figures_pub/output/Frontiers"
dir.create(out_dir, showWarnings = FALSE)

ggsave(file.path(out_dir, "Fig4C_phagocytosis_MHC2_coupling.pdf"),
       pC, width = 11, height = 7.5, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig4C_phagocytosis_MHC2_coupling.png"),
       pC, width = 11, height = 7.5, dpi = 300)

# Also save into the supplement folder so the panel can be reused
supp_dir <- "D:/openclaw_workspace/figures_pub/output/Frontiers/supplement"
ggsave(file.path(supp_dir, "Fig4C_phagocytosis_MHC2_coupling.pdf"),
       pC, width = 11, height = 7.5, device = cairo_pdf)
ggsave(file.path(supp_dir, "Fig4C_phagocytosis_MHC2_coupling.png"),
       pC, width = 11, height = 7.5, dpi = 300)

cat("\n=== Saved Fig 4C ===\n")
cat("  PDF:", file.path(out_dir, "Fig4C_phagocytosis_MHC2_coupling.pdf"), "\n")
cat("  PNG:", file.path(out_dir, "Fig4C_phagocytosis_MHC2_coupling.png"), "\n")

# Print recomputed ρs vs unified labels for QC
cat("\n=== Recomputed per-subtype ρ (SORT-seq) ===\n")
for (ct in celltype_levels) {
  sd <- meta[meta$celltype == ct, ]
  r <- suppressWarnings(cor(sd$CM_score1, sd$MHC2_score1, method = "spearman", use = "complete.obs"))
  label_row <- rho_labels_df[rho_labels_df$celltype == ct, ]
  cat(sprintf("  %-22s: \u03c1 = %+.3f (n=%d) | unified label: \u03c1 = %+.3f [%+.3f, %+.3f]\n",
              ct, r, nrow(sd),
              label_row$rho, label_row$ci_low, label_row$ci_high))
}
