###############################################################################
# Fig5: Transcriptional reprogramming of immune subtypes after MI
#   180 mm re-typeset of Fig4_DEG_viz.R for Frontiers in Immunology.
#   FORMATTING / LAYOUT ONLY -- data, statistics, gene names and all scientific
#   content are identical to the original script.
#   Panel A: DEG overview (IR vs MI, n_DEG per subtype, up/down split)
#   Panel B: Multi-volcano (6 subtypes, CM genes greyed out, key genes labelled)
#   Panel C: Top DEG heatmap (top non-CM DEGs per subtype)
#   Panel D: GO enrichment dotplot (selected pathways, IR vs MI)
#
#   Key change: export canvas is 180 mm (7.087 in) wide instead of 14 in.
#   ggplot2 text sizes are ABSOLUTE points, so every text spec is now >= 8 pt
#   (geom_text / ggrepel sizes are mm: 8 pt = 2.83 mm) and absolute point /
#   line sizes are shrunk so the figure looks the same at half the linear size.
###############################################################################

# R on this Windows box starts in the "C" locale, where list.files() silently
# drops non-ASCII file names -- 3 of the 6 DEG files contain "Mφ" and would go
# missing. Switch to the UTF-8 code page so all six comparisons are loaded.
if (!isTRUE(l10n_info()$`UTF-8`)) {
  try(Sys.setlocale("LC_CTYPE", "English_United States.65001"), silent = TRUE)
}

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(clusterProfiler)
library(org.Mm.eg.db)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"
DEG_DIR <- file.path(OUT_DIR, "Fig4")
FIG5_DIR <- file.path(OUT_DIR, "Frontiers")   # Frontiers 180 mm deliverables
dir.create(FIG5_DIR, showWarnings = FALSE, recursive = TRUE)

# ------------------- 180 mm typographic constants ----------------------------
# theme(base_size=) / element_text(size=) are POINTS.
# geom_text / geom_label / ggrepel size= are MILLIMETRES  (8 pt = 2.834645 mm)
SERIF  <- "serif"
BASE   <- 10      # base_size -> axis.text = 0.8 * BASE = 8.0 pt
PT_T   <- 9.5     # panel / figure titles
PT_S   <- 8       # subtitles, strips, axis titles, legends, caption
MM8    <- 2.85    # 8 pt expressed in mm for geom_text / ggrepel

# ======================== CM contamination gene set ==========================
# Comprehensive list of cardiomyocyte structural / muscle-specific genes
# that appear in macrophage DEGs due to phagocytosis of CM debris
cm_genes <- c(
  # Sarcomere / contractile
  "Myh6", "Myh7", "Myh7b", "Ttn", "Tnni3", "Tnnt2", "Actc1", "Myl2", "Myl3",
  "Myl4", "Myl7", "Tpm1", "Tpm2", "Tnni1", "Tnnt1", "Tnnt3", "Tnni2",
  "Mybpc3", "Mybpc1", "Mybpc2", "Tcap", "Actn2", "Csrp3", "Myl1",
  "Acta2", "Myom1", "Cmya5", "Trim72", "Srl", "Scn5a",
  # Cardiac metabolism / transport
  "Mb", "Cox6a2", "Ckmt2", "Pln", "Hrc", "Atp2a1", "Atp2a2",
  "Ldhb", "Fabp3", "Pygm", "Ckm", "Ckmt1", "Abcc9",
  # Cardiac peptides / signaling
  "Nppa", "Nppb", "Ryr2", "Fxyd1", "Ankrd1", "Xirp2",
  # Desmosome / cytoskeleton
  "Des", "Dsp", "Plxdc2", "Eef1a2",
  # Mitochondrial (mtDNA-encoded)
  "mtNd6", "mtNd3", "mtNd4", "mtNd4l", "mt-Ti", "mtAtp8",
  "mt-Co1", "mt-Co2", "mt-Co3", "mtCytb", "mt-Cytb"
)

# ======================== Load DEG results ====================================
# IR vs MI comparisons (best sample coverage)
deg_files <- list.files(DEG_DIR, pattern = "IR_vs_MI\\.csv$", full.names = TRUE)

celltype_levels <- c("Lyve1^hi Res. Mφ", "Ccr2^hi Mono", "Spp1^hi Inf. Mφ",
                     "Scar-assoc. Mφ", "Neutro/Mono", "Proliferating")

celltype_colors <- c(
  "Lyve1^hi Res. Mφ"  = "#E64B35",
  "Ccr2^hi Mono"       = "#4DBBD5",
  "Spp1^hi Inf. Mφ"   = "#00A087",
  "Scar-assoc. Mφ"     = "#3C5488",
  "Neutro/Mono"        = "#F39B7F",
  "Proliferating"      = "#8491B4"
)

# Compact tags: the full subtype names do not fit inside ~30 mm facets / ~15 mm
# tick slots at 180 mm. Full names are expanded in the figure caption.
short_labels <- c("Lyve1", "Ccr2", "Spp1", "Scar", "Neutro", "Prolif.")
names(short_labels) <- celltype_levels

# Map filename to celltype
ct_map <- c(
  "Fig4_DEG_Lyve1hiRes.Mφ_IR_vs_MI.csv" = "Lyve1^hi Res. Mφ",
  "Fig4_DEG_Ccr2hiMono_IR_vs_MI.csv"    = "Ccr2^hi Mono",
  "Fig4_DEG_Spp1hiInf.Mφ_IR_vs_MI.csv"  = "Spp1^hi Inf. Mφ",
  "Fig4_DEG_Scar-assoc.Mφ_IR_vs_MI.csv" = "Scar-assoc. Mφ",
  "Fig4_DEG_Neutro_Mono_IR_vs_MI.csv"   = "Neutro/Mono",
  "Fig4_DEG_Proliferating_IR_vs_MI.csv" = "Proliferating"
)

all_deg <- list()
deg_summary <- data.frame()

for (f in deg_files) {
  bn <- basename(f)
  ct <- ct_map[bn]
  if (is.na(ct)) next

  res <- read.csv(f, stringsAsFactors = FALSE)
  res$celltype <- ct
  res$is_cm <- res$gene %in% cm_genes

  # Mark significance and CM status
  res <- res %>%
    mutate(
      sig = FDR < 0.05 & abs(logFC) > 1,
      category = case_when(
        sig & is_cm ~ "CM debris",
        sig & !is_cm & logFC > 1 ~ "MI-up (clean)",
        sig & !is_cm & logFC < -1 ~ "MI-down (clean)",
        TRUE ~ "NS"
      )
    )

  all_deg[[ct]] <- res

  n_up_clean <- sum(res$sig & !res$is_cm & res$logFC > 1, na.rm = TRUE)
  n_down_clean <- sum(res$sig & !res$is_cm & res$logFC < -1, na.rm = TRUE)
  n_cm <- sum(res$sig & res$is_cm, na.rm = TRUE)

  deg_summary <- rbind(deg_summary, data.frame(
    celltype = ct, n_up = n_up_clean, n_down = n_down_clean,
    n_cm = n_cm, total = n_up_clean + n_down_clean + n_cm,
    stringsAsFactors = FALSE
  ))
}

deg_summary$celltype <- factor(deg_summary$celltype, levels = celltype_levels)

# ======================== Panel A: DEG overview bar chart =====================
message("Panel A: DEG overview")

deg_summary_long <- deg_summary %>%
  tidyr::pivot_longer(c(n_up, n_down, n_cm), names_to = "direction", values_to = "n") %>%
  mutate(direction = factor(direction, levels = c("n_cm", "n_up", "n_down"),
         labels = c("CM/phagocytic", "MI-up (clean)", "MI-down (clean)")))

direction_colors <- c(
  "CM/phagocytic"    = "grey70",
  "MI-up (clean)"    = "#E64B35",
  "MI-down (clean)"  = "#4DBBD5"
)

pA <- ggplot(deg_summary_long, aes(x = direction, y = n, fill = direction)) +
  geom_bar(stat = "identity", width = 0.6, color = "white", linewidth = 0.1) +
  geom_text(aes(label = ifelse(n > 0, n, "")), vjust = -0.3, size = MM8, fontface = "bold") +
  scale_fill_manual(values = direction_colors, name = NULL) +
  facet_wrap(~ celltype, scales = "free_y", ncol = 6,
             labeller = labeller(celltype = short_labels)) +
  scale_y_continuous(n.breaks = 3, expand = expansion(mult = c(0, 0.18))) +
  labs(x = NULL, y = "Number of DEGs",
       title = "A  Clean DEGs per subtype (IR vs MI)",
       subtitle = "FDR < 0.05 & |logFC| > 1  (CM genes excluded)") +
  theme_bw(base_size = BASE, base_family = SERIF) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 8),
        axis.title.y = element_text(size = PT_S),
        plot.title = element_text(face = "bold", size = PT_T, hjust = 0),
        plot.subtitle = element_text(size = PT_S, color = "grey40"),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = PT_S),
        legend.position = "bottom",
        legend.text = element_text(size = PT_S),
        legend.key.size = unit(0.22, "cm"),
        legend.margin = margin(t = -4, r = 0, b = 0, l = 0, unit = "pt"),
        panel.spacing = unit(0.35, "lines"),
        plot.margin = margin(2, 2, 0, 2))

# ======================== Panel B: Multi-volcano ==============================
message("Panel B: Multi-volcano")

# Select key genes to label (non-CM, top by significance)
label_genes <- c(
  "Spp1", "Thbs1", "Hmox1", "Timp1", "Lgals3", "Ccl2", "Ccr2",
  "Col1a1", "Col1a2", "Col3a1", "Fn1", "Sparc", "Tnc", "Serpine1",
  "Lcn2", "Apoe", "C1qa", "C1qb", "C1qc", "Trem2", "Gpnmb",
  "Igfbp3", "Csrp1", "Tgm2", "Mt2", "Fcgr3", "Top2a", "Mki67",
  "Lyve1", "Folr2", "Cd163", "Sepp1", "Mgl2", "Ptgds"
)

# 180 mm volcano panels are ~60 x 40 mm: only a handful of labels stay legible
# at 8 pt, so the label set is capped (top 6 by FDR + recognised markers
# among the top 40 significant non-CM genes).
N_LABEL_TOP <- 6
N_LABEL_MAX <- 8

volcano_list <- list()
for (ct in celltype_levels) {
  res <- all_deg[[ct]]
  if (is.null(res)) next

  # Cap extreme p-values for plot
  res <- res %>%
    mutate(
      negLog10FDR = pmax(0, -log10(FDR)),
      negLog10FDR = pmin(negLog10FDR, 30),
      plot_color = case_when(
        category == "CM debris" ~ "CM/phagocytic",
        category == "MI-up (clean)" ~ "MI-up",
        category == "MI-down (clean)" ~ "MI-down",
        TRUE ~ "NS"
      )
    )

  n_sig <- sum(res$category %in% c("MI-up (clean)", "MI-down (clean)"))

  # Genes to label: top non-CM by significance + known markers
  res_non_cm <- res[res$sig & !res$is_cm, ]
  res_non_cm <- res_non_cm[order(res_non_cm$FDR), ]
  top_genes <- head(res_non_cm$gene, N_LABEL_TOP)
  known_hits <- intersect(c("Spp1", "Hmox1", "Thbs1", "Timp1", "Lgals3",
                            "Col1a1", "Col3a1", "Fn1", "Lcn2", "Apoe",
                            "Serpine1", "Igfbp3", "Csrp1"),
                          head(res_non_cm$gene, 40))
  label_set <- unique(c(top_genes, known_hits))
  if (length(label_set) > N_LABEL_MAX) label_set <- label_set[1:N_LABEL_MAX]
  res$label <- ifelse(res$gene %in% label_set, res$gene, "")

  volcano_colors <- c(
    "NS"             = "grey85",
    "CM/phagocytic"  = "grey60",
    "MI-up"          = "#E64B35",
    "MI-down"        = "#4DBBD5"
  )

  p <- ggplot(res, aes(x = logFC, y = negLog10FDR, color = plot_color)) +
    geom_point(size = 0.26, alpha = 0.6) +
    geom_point(data = subset(res, plot_color != "NS" & plot_color != "CM/phagocytic"),
               size = 0.5, alpha = 0.85) +
    ggrepel::geom_text_repel(
      data = subset(res, label != ""),
      aes(label = label), size = MM8, max.overlaps = 6,
      box.padding = 0.22, min.segment.length = 0.1, fontface = "italic",
      segment.size = 0.12, seed = 42
    ) +
    scale_color_manual(values = volcano_colors, guide = "none") +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey60", linewidth = 0.14) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey60", linewidth = 0.14) +
    scale_x_continuous(n.breaks = 4) +
    scale_y_continuous(n.breaks = 3) +
    # plain "-log10(FDR)": an expression() would draw the "10" subscript at
    # ~0.7 x 8 pt = 5.6 pt, below the 8 pt minimum required by Frontiers.
    labs(x = "logFC (MI vs IR)", y = "-log10(FDR)",
         subtitle = sprintf("%s (%d clean DEGs)", short_labels[[ct]], n_sig)) +
    theme_bw(base_size = BASE, base_family = SERIF) +
    theme(plot.subtitle = element_text(size = PT_S, face = "bold", color = celltype_colors[ct]),
          axis.text = element_text(size = PT_S),
          axis.title = element_text(size = PT_S),
          axis.title.y = element_text(margin = margin(r = -3)),
          panel.grid = element_blank(),
          plot.margin = margin(1, 2, 0, 2))

  volcano_list[[ct]] <- p
}

pB_panels <- wrap_plots(volcano_list, ncol = 3)
pB_title <- ggplot() +
  labs(title = "B  Transcriptional changes: MI vs IR by subtype") +
  theme_void() +
  theme(plot.title = element_text(face = "bold", size = PT_T, family = SERIF, hjust = 0),
        plot.margin = margin(0, 0, 1.5, 2))
pB <- wrap_plots(pB_title, pB_panels, ncol = 1, heights = c(0.05, 1))

# ======================== Panel C: Top DEG heatmap ============================
message("Panel C: DEG heatmap")

# Collect top clean DEGs per subtype (strict CM exclusion verified above)
top_n_per_ct <- 4
heatmap_genes <- c()
for (ct in celltype_levels) {
  res <- all_deg[[ct]]
  if (is.null(res)) next
  clean <- res[res$sig & !res$is_cm, ]
  clean <- clean[order(clean$FDR), ]
  top_genes <- head(clean$gene, top_n_per_ct)
  heatmap_genes <- c(heatmap_genes, top_genes)
}
heatmap_genes <- unique(heatmap_genes)

# Build matrix: logFC per subtype per gene
logFC_mat <- matrix(0, nrow = length(heatmap_genes), ncol = length(celltype_levels))
rownames(logFC_mat) <- heatmap_genes
colnames(logFC_mat) <- celltype_levels

for (ct in celltype_levels) {
  res <- all_deg[[ct]]
  if (is.null(res)) next
  idx <- match(heatmap_genes, res$gene)
  logFC_mat[, ct] <- ifelse(is.na(idx), 0, res$logFC[idx])
}

# Cap extreme values for color scale
logFC_mat[logFC_mat > 5] <- 5
logFC_mat[logFC_mat < -5] <- -5

# Sort genes by max absolute logFC across subtypes (most variable first)
gene_order <- names(sort(apply(abs(logFC_mat), 1, max), decreasing = FALSE))

# Convert to long format
heatmap_df <- as.data.frame(logFC_mat) %>%
  tibble::rownames_to_column("gene") %>%
  tidyr::pivot_longer(-gene, names_to = "celltype", values_to = "logFC") %>%
  mutate(
    gene = factor(gene, levels = gene_order),
    celltype = factor(celltype, levels = celltype_levels)
  )

# Compact x-axis tags for the 180 mm column
heatmap_df$celltype_short <- factor(short_labels[as.character(heatmap_df$celltype)],
                                    levels = unname(short_labels))

pC <- ggplot(heatmap_df, aes(x = celltype_short, y = gene, fill = logFC)) +
  geom_tile(color = "white", linewidth = 0.15) +
  scale_fill_gradient2(low = "#4DBBD5", mid = "white", high = "#E64B35",
                       midpoint = 0, limits = c(-5, 5), name = "logFC") +
  labs(x = NULL, y = NULL,
       title = sprintf("C  Top %d non-CM DEGs per subtype", top_n_per_ct)) +
  theme_bw(base_size = BASE, base_family = SERIF) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = PT_S, face = "bold"),
        axis.text.y = element_text(face = "italic", size = PT_S),
        plot.title = element_text(face = "bold", size = PT_T),
        legend.position = "bottom",
        legend.text = element_text(size = PT_S),
        legend.title = element_text(size = PT_S),
        legend.margin = margin(t = -4, r = 0, b = 0, l = 0, unit = "pt"),
        panel.grid = element_blank(),
        plot.margin = margin(2, 2, 0, 0)) +
  guides(fill = guide_colorbar(direction = "horizontal",
                               title.position = "left",
                               barwidth = unit(1.6, "cm"),
                               barheight = unit(0.22, "cm")))

# ======================== Panel D: GO enrichment ==============================
message("Panel D: GO enrichment")

# Collect all clean DEGs for enrichment (across all subtypes)
all_clean_genes <- unique(unlist(lapply(all_deg, function(res) {
  res$gene[res$sig & !res$is_cm]
})))

message(sprintf("Total unique clean DEGs across all subtypes: %d", length(all_clean_genes)))

gene_universe <- unique(unlist(lapply(all_deg, function(res) res$gene)))

# GO terms to exclude as annotation artifacts for immune cells:
# "translation at synapse" is driven by ribosomal genes (Rpl/Rps) that map
# to synaptic GO terms due to neuronal annotation bias — not biological for
# neutrophils/monocytes/macrophages
artifact_go_patterns <- c(
  "translation at synapse", "translation at presynapse",
  "translation at postsynapse", "synaptic translation"
)

# Per-subtype enrichment (top GO BP terms per subtype)
top_n_go <- 4
go_results <- list()
for (ct in celltype_levels) {
  res <- all_deg[[ct]]
  if (is.null(res)) next
  ct_genes <- res$gene[res$sig & !res$is_cm]

  if (length(ct_genes) < 5) next

  ego <- tryCatch({
    enrichGO(gene = ct_genes,
             universe = gene_universe,
             OrgDb = org.Mm.eg.db,
             keyType = "SYMBOL",
             ont = "BP",
             pAdjustMethod = "BH",
             pvalueCutoff = 0.05,
             qvalueCutoff = 0.2)
  }, error = function(e) NULL)

  if (!is.null(ego) && nrow(ego@result) > 0) {
    # Remove artifact GO terms (ribosomal → synapse mapping)
    ego@result <- ego@result[!grepl(paste(artifact_go_patterns, collapse = "|"),
                                    ego@result$Description, ignore.case = TRUE), ]

    topN <- head(ego@result, top_n_go)
    if (nrow(topN) > 0) {
      topN$celltype <- ct
      go_results[[ct]] <- topN
    }
  }
}

if (length(go_results) > 0) {
  go_df <- do.call(rbind, go_results)
  go_df$celltype <- factor(go_df$celltype, levels = celltype_levels)

  # Shorten Description so it fits the ~99 mm panel at 8 pt
  go_df$Description <- ifelse(nchar(go_df$Description) > 32,
                              paste0(substr(go_df$Description, 1, 29), "..."),
                              go_df$Description)

  # Add GeneRatio numeric
  go_df <- go_df %>%
    mutate(
      GeneRatio_num = sapply(strsplit(GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2])),
      negLog10FDR = -log10(p.adjust)
    )

  go_df$ct_short <- factor(short_labels[as.character(go_df$celltype)],
                           levels = unname(short_labels))

  message(sprintf("GO panel rows: %d", nrow(go_df)))

  pD <- ggplot(go_df, aes(x = ct_short, y = Description, size = GeneRatio_num, color = negLog10FDR)) +
    geom_point() +
    scale_color_gradient(low = "#4DBBD5", high = "#E64B35", name = "-log10(FDR)") +
    scale_size_continuous(range = c(1.2, 3.0), name = "GeneRatio") +
    labs(x = NULL, y = NULL,
         title = sprintf("D  GO BP enrichment (top %d per subtype)", top_n_go)) +
    theme_bw(base_size = BASE, base_family = SERIF) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1, size = PT_S, face = "bold"),
          axis.text.y = element_text(size = PT_S),
          plot.title = element_text(face = "bold", size = PT_T),
          legend.position = "bottom",
          legend.box = "horizontal",
          legend.text = element_text(size = PT_S),
          legend.title = element_text(size = PT_S),
          legend.key.size = unit(0.25, "cm"),
          legend.margin = margin(t = -4, r = 0, b = 0, l = 0, unit = "pt"),
          panel.grid.major = element_line(color = "grey92", linewidth = 0.15),
          panel.grid.minor = element_blank(),
          plot.margin = margin(2, 2, 0, 2)) +
    guides(color = guide_colorbar(direction = "horizontal",
                                  title.position = "top",
                                  barwidth = unit(1.4, "cm"),
                                  barheight = unit(0.2, "cm")),
           size = guide_legend(direction = "horizontal",
                               title.position = "top",
                               override.aes = list(alpha = 1)))
} else {
  # Fallback: empty panel with message
  pD <- ggplot() +
    annotate("text", x = 1, y = 1, label = "GO enrichment requires\nclusterProfiler + org.Mm.eg.db") +
    theme_void()
}

# ======================== Combine =============================================
message("Combining Fig5 panels...")

row3 <- wrap_plots(pC, pD, ncol = 2, widths = c(0.45, 0.55))

combined <- wrap_plots(pA, pB, row3, ncol = 1, heights = c(0.19, 0.40, 0.41)) +
  plot_annotation(
    title = "Figure 5 | Subtype-specific transcriptional reprogramming between IR and MI (pseudobulk DEG)",
    caption = paste0(
      "Pseudobulk edgeR DEGs (IR vs MI). CM/muscle genes flagged as phagocytic footprint, excluded from GO.\n",
      "Volcano: FDR < 0.05 & |logFC| > 1; grey = CM/phagocytic debris; only selected top genes labelled.\n",
      "GO BP enrichment, top 4 terms per subtype; 'synaptic translation' terms excluded as annotation artifact.\n",
      "Subtypes: Lyve1 = Lyve1^hi Res. Mφ | Ccr2 = Ccr2^hi Mono | Spp1 = Spp1^hi Inf. Mφ |\n",
      "Scar = Scar-assoc. Mφ | Neutro = Neutro/Mono | Prolif. = Proliferating."
    ),
    theme = theme(plot.title = element_text(size = PT_T, face = "bold", family = SERIF),
                  plot.caption = element_text(size = PT_S, color = "#666666", hjust = 0,
                                              family = SERIF, lineheight = 0.95))
  )

ggsave(file.path(FIG5_DIR, "Fig5_immune_DEG_combined.pdf"), combined,
       width = 7.087, height = 9.449, device = cairo_pdf)
ggsave(file.path(FIG5_DIR, "Fig5_immune_DEG_combined.png"), combined,
       width = 7.087, height = 9.449, dpi = 600)

message("Fig5 saved (180 mm).")
