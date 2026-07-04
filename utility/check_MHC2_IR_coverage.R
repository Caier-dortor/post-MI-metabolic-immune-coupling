###############################################################################
# (1) MHC-II violin plot across 6 immune subtypes
# (2) IR sample coverage check per subtype
###############################################################################

library(Seurat)
library(ggplot2)
library(dplyr)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"
obj <- readRDS(file.path(OUT_DIR, "immune_clean_6clusters.rds"))
DefaultAssay(obj) <- "RNA"

celltype_colors <- c(
  "Lyve1^hi Res. Mφ"  = "#E64B35",
  "Ccr2^hi Mono"       = "#4DBBD5",
  "Spp1^hi Inf. Mφ"   = "#00A087",
  "Scar-assoc. Mφ"     = "#3C5488",
  "Neutro/Mono"        = "#F39B7F",
  "Proliferating"      = "#8491B4"
)

# ======================== (1) MHC-II Violin Plot ===============================
message("=== MHC-II Violin Plot ===")

mhc_genes <- intersect(c("H2-Ab1", "H2-Aa", "Cd74"), rownames(obj))
cat(sprintf("MHC-II genes available: %s\n", paste(mhc_genes, collapse = ", ")))

p <- VlnPlot(obj, features = mhc_genes, group.by = "celltype",
             cols = celltype_colors, pt.size = 0.1, ncol = 1,
             stack = TRUE, flip = TRUE) &
  theme(legend.position = "none",
        axis.title.y = element_blank())

ggsave(file.path(OUT_DIR, "Fig3_MHC2_vlnplot.pdf"), p,
       width = 10, height = 8)
ggsave(file.path(OUT_DIR, "Fig3_MHC2_vlnplot.png"), p,
       width = 10, height = 8, dpi = 300)

# Also make a dotplot version (cleaner for publication)
p2 <- DotPlot(obj, features = mhc_genes, group.by = "celltype",
              cols = c("lightgrey", "#E64B35"), dot.scale = 8) +
  RotatedAxis() +
  labs(x = "", y = "", title = "MHC-II Expression by Immune Subtype") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 12, face = "bold"))

ggsave(file.path(OUT_DIR, "Fig3_MHC2_dotplot.pdf"), p2,
       width = 6, height = 4)
ggsave(file.path(OUT_DIR, "Fig3_MHC2_dotplot.png"), p2,
       width = 6, height = 4, dpi = 300)

# Quantify: mean expression per subtype
expr <- FetchData(obj, vars = mhc_genes)
expr$celltype <- obj$celltype

cat("\n=== Mean MHC-II expression per subtype ===\n")
for (g in mhc_genes) {
  cat(sprintf("\n%s:\n", g))
  means <- tapply(expr[[g]], expr$celltype, mean)
  pct <- tapply(expr[[g]] > 0, expr$celltype, mean) * 100
  for (ct in levels(obj$celltype)) {
    cat(sprintf("  %-22s: mean=%.3f  >0=%.1f%%\n", ct, means[ct], pct[ct]))
  }
}

# Lyve1^hi vs Spp1^hi fold change
cat("\n=== Lyve1^hi Res. Mφ vs Spp1^hi Inf. Mφ fold change ===\n")
for (g in mhc_genes) {
  m_lyve1 <- mean(expr[[g]][expr$celltype == "Lyve1^hi Res. Mφ"])
  m_spp1  <- mean(expr[[g]][expr$celltype == "Spp1^hi Inf. Mφ"])
  fc <- m_lyve1 / (m_spp1 + 0.001)
  cat(sprintf("  %s: Lyve1=%.3f  Spp1=%.3f  FC=%.1fx\n", g, m_lyve1, m_spp1, fc))
}

# ======================== (2) IR sample coverage per subtype ===================
message("\n=== IR sample coverage per subtype ===")

ir_data <- obj@meta.data %>%
  filter(condition == "IR") %>%
  group_by(celltype, sample) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(celltype, sample)

cat("\nIR group: cells per sample per subtype\n")
print(as.data.frame(ir_data), row.names = FALSE)

cat("\nIR summary per subtype:\n")
ir_summary <- obj@meta.data %>%
  filter(condition == "IR") %>%
  group_by(celltype) %>%
  summarise(
    total_cells = n(),
    n_samples = n_distinct(sample),
    mean_per_sample = round(mean(table(sample)), 1),
    min_per_sample = min(table(sample)),
    max_per_sample = max(table(sample)),
    samples_under_5 = sum(table(sample) < 5),
    .groups = "drop"
  )

print(as.data.frame(ir_summary), row.names = FALSE)

# Cross-tab: sample x celltype
cat("\nIR sample x celltype matrix:\n")
ir_tbl <- table(obj@meta.data$sample[obj@meta.data$condition == "IR"],
                obj@meta.data$celltype[obj@meta.data$condition == "IR"])
print(ir_tbl)

cat("\n=== Done ===\n")
