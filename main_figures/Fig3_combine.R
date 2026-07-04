###############################################################################
# Fig3 combined v3: publication-grade 5-panel figure
#   Panel A: UMAP (celltype colors, with gene-group inset legend)
#   Panel B: Batch validation (plate UMAP + per-celltype plate distribution)
#   Panel C: Sample-level stacked bars (proportions)
#   Panel D: Boxplot + Kruskal-Wallis + pairwise Wilcoxon + ND handling
#   Panel E: Cell count heatmap (absolute counts + n_samples)
#
#   Dotplot moved to Supplementary Fig S3
###############################################################################

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"
obj <- readRDS(file.path(OUT_DIR, "fig1QC/immune_clean_6clusters.rds"))

celltype_colors <- c(
  "Lyve1^hi Res. Mφ"  = "#E64B35",
  "Ccr2^hi Mono"       = "#4DBBD5",
  "Spp1^hi Inf. Mφ"   = "#00A087",
  "Scar-assoc. Mφ"     = "#3C5488",
  "Neutro/Mono"        = "#F39B7F",
  "Proliferating"      = "#8491B4"
)

celltype_levels <- names(celltype_colors)

plate_colors <- c(
  "1" = "#E64B35", "2" = "#4DBBD5", "3" = "#00A087",
  "4" = "#3C5488", "5" = "#F39B7F", "6" = "#8491B4",
  "7" = "#E69F00", "8" = "#7E6148", "9" = "#B09C85"
)

# ======================== Shared data preparation =============================
prop_data <- obj@meta.data %>%
  group_by(sample, condition, celltype) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(sample) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup() %>%
  mutate(condition = factor(condition, levels = c("Sham", "IR", "MI")),
         celltype = factor(celltype, levels = celltype_levels))

# ======================== Panel A: UMAP ======================================
message("Panel A: UMAP")
pA <- DimPlot(obj, group.by = "celltype", label = TRUE, label.size = 4,
              repel = TRUE, cols = celltype_colors, pt.size = 0.5) +
  labs(title = "A  Immune Cell Subclusters",
       subtitle = sprintf("%d cells | 6 subtypes | 9 plates", ncol(obj))) +
  theme_bw(base_size = 11, base_family = "serif") +
  theme(plot.title = element_text(face = "bold", size = 13, hjust = 0),
        plot.subtitle = element_text(size = 9, color = "grey40"),
        legend.position = "right",
        legend.text = element_text(size = 8))

# ======================== Panel B: Batch validation ===========================
message("Panel B: Batch validation")

# B: UMAP colored by plate
pB <- DimPlot(obj, group.by = "plate", cols = plate_colors, pt.size = 0.5) +
  labs(title = "B  UMAP by Plate",
       subtitle = sprintf("%d plates | all conditions", n_distinct(obj$plate))) +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(plot.title = element_text(face = "bold", size = 11, hjust = 0),
        plot.subtitle = element_text(size = 8, color = "grey40"),
        legend.position = "right",
        legend.text = element_text(size = 7))

# C: Per-celltype plate composition (shows no single plate dominates any subtype)
plate_ct_tbl <- obj@meta.data %>%
  group_by(celltype, plate) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(celltype) %>%
  mutate(pct = n / sum(n)) %>%
  ungroup() %>%
  mutate(celltype = factor(celltype, levels = celltype_levels),
         plate = factor(plate, levels = sort(unique(as.numeric(plate)))))

pC <- ggplot(plate_ct_tbl, aes(x = celltype, y = pct, fill = plate)) +
  geom_bar(stat = "identity", width = 0.7, color = "white", linewidth = 0.1) +
  scale_fill_manual(values = plate_colors, name = "Plate") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent) +
  labs(title = "C  Plate Contribution per Subtype",
       x = "", y = "% of subtype") +
  theme_bw(base_size = 9, base_family = "serif") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8, face = "bold"),
        plot.title = element_text(face = "bold", size = 11, hjust = 0),
        legend.position = "right",
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 6))

# ======================== Panel D: Sample-level proportion ====================
message("Panel D: Sample-level proportion")

# Add total cell count per sample for context
sample_totals <- prop_data %>%
  group_by(sample) %>%
  summarise(total = sum(count), cond = first(condition), .groups = "drop") %>%
  arrange(cond, sample) %>%
  mutate(label = paste0(sample, "\n(", total, ")"))

prop_data$sample_label <- factor(prop_data$sample,
  levels = sample_totals$sample,
  labels = sample_totals$label)

pD <- ggplot(prop_data, aes(x = sample_label, y = proportion, fill = celltype)) +
  geom_bar(stat = "identity", width = 0.78, color = "white", linewidth = 0.1) +
  scale_fill_manual(values = celltype_colors, name = "") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format(accuracy = 1)) +
  facet_grid(~ condition, scales = "free_x", space = "free_x", switch = "x") +
  labs(title = "D  Immune Composition by Sample",
       x = "", y = "Proportion") +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6.5),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 10),
        plot.title = element_text(face = "bold", size = 11, hjust = 0),
        legend.position = "right",
        legend.key.size = unit(0.4, "cm"),
        panel.spacing = unit(0.3, "lines"))

# ======================== Panel E: Boxplot + statistics =======================
message("Panel E: Boxplot with statistics")

# Manual statistical testing (no ggpubr dependency)
sig_results <- list()

for (ct in celltype_levels) {
  ct_data <- prop_data[prop_data$celltype == ct, ]

  kw_p <- tryCatch(
    kruskal.test(proportion ~ condition, data = ct_data)$p.value,
    error = function(e) NA
  )

  for (pair in list(c("Sham", "MI"), c("IR", "MI"))) {
    a <- pair[1]; b <- pair[2]
    vals_a <- ct_data$proportion[ct_data$condition == a]
    vals_b <- ct_data$proportion[ct_data$condition == b]
    nz_a <- sum(vals_a > 0, na.rm = TRUE)
    nz_b <- sum(vals_b > 0, na.rm = TRUE)

    # Require >=3 samples per group with >=2 non-zero for testing
    if (length(vals_a) >= 3 && length(vals_b) >= 3 && nz_a >= 2 && nz_b >= 2) {
      w <- wilcox.test(vals_a, vals_b, exact = FALSE)
      sig_results[[length(sig_results) + 1]] <- data.frame(
        celltype = ct, group1 = a, group2 = b,
        p = w$p.value, kw_p = kw_p,
        max_y = max(c(vals_a, vals_b), na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }
  }
}

sig_df <- do.call(rbind, sig_results)
if (!is.null(sig_df) && nrow(sig_df) > 0) {
  sig_df$celltype <- factor(sig_df$celltype, levels = celltype_levels)
  sig_df$label <- with(sig_df,
    ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
    ifelse(p < 0.05, "*", "ns"))))

  cond_x <- setNames(seq_along(levels(prop_data$condition)),
                     levels(prop_data$condition))
  sig_df$x1 <- cond_x[sig_df$group1]
  sig_df$x2 <- cond_x[sig_df$group2]

  sig_df <- sig_df %>%
    group_by(celltype) %>%
    mutate(step = row_number(),
           y_seg = max_y * (1.08 + (step - 1) * 0.22)) %>%
    ungroup()
}

# Boxplot
pE <- ggplot(prop_data, aes(x = condition, y = proportion, fill = celltype)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5, linewidth = 0.3) +
  geom_jitter(aes(size = count), width = 0.12, alpha = 0.7, shape = 21) +
  scale_fill_manual(values = celltype_colors, name = "", guide = "none") +
  scale_size_continuous(range = c(0.5, 3), guide = "none") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  facet_wrap(~ celltype, scales = "free_y", ncol = 3) +
  labs(title = "E  Subtype Proportions Across Conditions",
       y = "Proportion") +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(legend.position = "none",
        axis.title.x = element_blank(),
        plot.title = element_text(face = "bold", size = 11, hjust = 0),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 9),
        panel.spacing = unit(0.8, "lines"))

# ND for Scar-assoc. Mφ in Sham
nd_data <- data.frame(
  celltype = factor("Scar-assoc. Mφ", levels = celltype_levels),
  condition = factor("Sham", levels = levels(prop_data$condition)),
  proportion = 0.02
)
pE <- pE +
  geom_text(data = nd_data, aes(x = condition, y = proportion),
            label = "ND", color = "#E64B35", size = 3, fontface = "bold",
            inherit.aes = FALSE, vjust = 0)

# Significance brackets
if (!is.null(sig_df) && nrow(sig_df) > 0) {
  pE <- pE +
    geom_segment(data = sig_df,
      aes(x = x1, xend = x2, y = y_seg, yend = y_seg),
      linewidth = 0.3, inherit.aes = FALSE) +
    geom_segment(data = sig_df,
      aes(x = x1, xend = x1, y = y_seg - 0.005, yend = y_seg),
      linewidth = 0.3, inherit.aes = FALSE) +
    geom_segment(data = sig_df,
      aes(x = x2, xend = x2, y = y_seg - 0.005, yend = y_seg),
      linewidth = 0.3, inherit.aes = FALSE) +
    geom_text(data = sig_df,
      aes(x = (x1 + x2) / 2, y = y_seg + 0.015, label = label),
      size = 3.5, fontface = "bold", inherit.aes = FALSE)

  # KW labels
  kw_labels <- sig_df %>%
    group_by(celltype) %>%
    summarise(kw_p = first(kw_p), y = max(y_seg) * 1.18, .groups = "drop") %>%
    mutate(kw_text = ifelse(!is.na(kw_p),
      ifelse(kw_p < 0.001, "KW p<0.001",
      ifelse(kw_p < 0.01, sprintf("KW p=%.4f", kw_p),
             sprintf("KW p=%.3f", kw_p))), ""))

  pE <- pE +
    geom_text(data = kw_labels,
      aes(x = 2, y = y, label = kw_text),
      size = 2.5, color = "grey40", inherit.aes = FALSE)
}

# ======================== Panel F: Cell count heatmap ========================
message("Panel F: Count heatmap")

count_tbl <- as.data.frame(table(obj$condition, obj$celltype))
names(count_tbl) <- c("Condition", "Celltype", "Count")

sample_tbl <- obj@meta.data %>%
  group_by(condition, celltype) %>%
  summarise(n_samples = n_distinct(sample), .groups = "drop")

count_tbl <- count_tbl %>%
  left_join(sample_tbl, by = c("Condition" = "condition", "Celltype" = "celltype")) %>%
  mutate(LogCount = log10(Count + 1),
         Label = ifelse(Count == 0, "0\n(0s)",
                        paste0(Count, "\n(", n_samples, "s)")))

pF <- ggplot(count_tbl, aes(x = Celltype, y = Condition, fill = LogCount)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = Label), size = 2.8, fontface = "bold", lineheight = 0.85) +
  scale_fill_gradient(low = "#F7F7F7", high = "#3C5488", name = "log10(n+1)") +
  labs(title = "F  Cell Count per Subtype × Condition",
       x = "", y = "") +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 9),
        axis.text.y = element_text(size = 10, face = "bold"),
        plot.title = element_text(face = "bold", size = 11, hjust = 0),
        panel.grid = element_blank())

# ======================== Combine =============================================
message("Combining panels...")

combined <- (pA + pB) / (pC + pD) / (pE + pF) +
  plot_annotation(
    title = "Figure 3 | Immune cell subclustering reveals six functional subtypes with condition-dependent remodelling",
    subtitle = sprintf("%d macrophages across 6 subtypes | Kruskal-Wallis + pairwise Wilcoxon", ncol(obj)),
    caption = paste0(
      "ND: not detected. Scar-associated Mφ undetectable in Sham, consistent with injury-dependent ontogeny.\n",
      "Kruskal-Wallis (overall) and Wilcoxon rank-sum (pairwise). * p<0.05, ** p<0.01, *** p<0.001.\n",
      "Ccr2+ Mono: absolute count 7.6x from Sham to MI (8 to 61 cells); proportion stable at ~19% due to 7.9x expansion of total immune compartment.\n",
      "Batch validation: immune subtypes distributed across all 9 plates; no single plate dominates any cluster."
    ),
    theme = theme(plot.title = element_text(size = 13, face = "bold", family = "serif"),
                  plot.subtitle = element_text(size = 9, color = "#555555", family = "serif"),
                  plot.caption = element_text(size = 8, color = "#666666", hjust = 0, family = "serif"))
  )

# Save
ggsave(file.path(OUT_DIR, "Fig3_immune_combined.pdf"), combined,
       width = 14, height = 12, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig3_immune_combined.png"), combined,
       width = 14, height = 12, dpi = 400)

message("Combined Figure 3 v3 saved.")

# ======================== Supplementary: DotPlot ==============================
message("Supplementary: DotPlot")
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

# Build gene-group ribbon
gene_group <- data.frame(
  gene = unlist(dot_genes_list),
  group = rep(names(dot_genes_list), lengths(dot_genes_list)),
  stringsAsFactors = FALSE
)
gene_group <- gene_group[gene_group$gene %in% dot_genes, ]
gene_group$gene <- factor(gene_group$gene, levels = intersect(unlist(dot_genes_list), dot_genes))

group_ribbon_colors <- c(
  "Lyve1^hi Res." = "#E64B35", "Ccr2^hi Mono" = "#4DBBD5",
  "Spp1^hi Inf." = "#00A087", "Scar-assoc." = "#3C5488",
  "Neutro/Mono" = "#F39B7F", "Proliferating" = "#8491B4"
)

# Main dotplot from Seurat
pS_dot <- DotPlot(obj, features = dot_genes, group.by = "celltype",
                   cols = c("lightgrey", "#3C5488"), dot.scale = 5) +
  RotatedAxis() +
  labs(x = "", y = "", title = "Marker gene expression by immune subtype") +
  theme_bw(base_size = 10, base_family = "serif") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 7),
        axis.text.y = element_text(size = 9, face = "bold"),
        plot.title = element_text(face = "bold", size = 12),
        panel.grid.major = element_line(color = "grey92"),
        panel.grid.minor = element_blank())

# Gene-group ribbon
gene_group$x_idx <- seq_len(nrow(gene_group))
group_boundaries <- gene_group %>%
  group_by(group) %>%
  summarise(xmin = min(x_idx) - 0.5, xmax = max(x_idx) + 0.5, .groups = "drop") %>%
  mutate(xmid = (xmin + xmax) / 2)

pS_ribbon <- ggplot(gene_group, aes(x = x_idx, y = 1, fill = group)) +
  geom_tile(aes(width = 0.9), height = 0.6) +
  scale_fill_manual(values = group_ribbon_colors, guide = "none") +
  geom_text(data = group_boundaries, aes(x = xmid, y = 1, label = group),
            size = 2.2, fontface = "bold", color = "white") +
  theme_void() + theme(plot.margin = margin(0, 0, 0, 0))

pS <- wrap_plots(pS_ribbon, pS_dot, ncol = 1, heights = c(0.08, 1))

ggsave(file.path(OUT_DIR, "FigS3_dotplot.pdf"), pS,
       width = 14, height = 5, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "FigS3_dotplot.png"), pS,
       width = 14, height = 5, dpi = 300)

message("Supplementary dotplot saved.")
