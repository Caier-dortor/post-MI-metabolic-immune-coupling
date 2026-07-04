###############################################################################
# Ccr2^hi Mono "悖论"：为什么 Sham 比例最高？
# 答案：绝对数量 vs 相对比例 — 分母效应的经典案例
###############################################################################

library(Seurat)
library(dplyr)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"
obj <- readRDS(file.path(OUT_DIR, "immune_clean_6clusters.rds"))

# ============ 1. 全局细胞池膨胀 ============
cat("=== Total immune cells per condition ===\n")
total <- obj@meta.data %>%
  group_by(condition) %>%
  summarise(
    total_cells = n(),
    n_samples = n_distinct(sample),
    cells_per_sample = round(total_cells / n_samples, 1),
    .groups = "drop"
  )
print(as.data.frame(total))

# ============ 2. Ccr2^hi Mono: 绝对数量 vs 相对比例 ============
cat("\n=== Ccr2^hi Mono: absolute count vs proportion ===\n")
ccr2_stats <- obj@meta.data %>%
  filter(celltype == "Ccr2^hi Mono") %>%
  group_by(condition) %>%
  summarise(
    n_cells = n(),
    n_samples = n_distinct(sample),
    cells_per_sample = round(n() / n_distinct(sample), 1),
    .groups = "drop"
  ) %>%
  left_join(total[, c("condition", "total_cells")], by = "condition") %>%
  mutate(
    proportion = n_cells / total_cells,
    fold_change_vs_sham = n_cells / n_cells[condition == "Sham"]
  )

print(as.data.frame(ccr2_stats))

# ============ 3. 各亚群绝对细胞数的 fold change vs Sham ===========
cat("\n=== Fold change in absolute cell count (vs Sham) ===\n")
fc_by_ct <- obj@meta.data %>%
  group_by(celltype, condition) %>%
  summarise(n = n(), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = condition, values_from = n, values_fill = 0) %>%
  mutate(
    FC_IR_vs_Sham = round(IR / (Sham + 0.001), 1),
    FC_MI_vs_Sham = round(MI / (Sham + 0.001), 1)
  )

print(as.data.frame(fc_by_ct), row.names = FALSE)

# ============ 4. 全局膨胀倍数 vs Ccr2^hi 膨胀倍数 ============
cat("\n=== Key insight ===\n")
sham_total <- total$total_cells[total$condition == "Sham"]
mi_total <- total$total_cells[total$condition == "MI"]
sham_ccr2 <- ccr2_stats$n_cells[ccr2_stats$condition == "Sham"]
mi_ccr2 <- ccr2_stats$n_cells[ccr2_stats$condition == "MI"]

cat(sprintf("Total immune compartment: Sham=%d → MI=%d (%.1fx expansion)\n",
    sham_total, mi_total, mi_total / sham_total))
cat(sprintf("Ccr2^hi Mono absolute:    Sham=%d → MI=%d  (%.1fx increase)\n",
    sham_ccr2, mi_ccr2, mi_ccr2 / sham_ccr2))
cat(sprintf("Ccr2^hi proportion:       Sham=%.1f%% → MI=%.1f%%\n",
    sham_ccr2 / sham_total * 100, mi_ccr2 / mi_total * 100))
cat(sprintf("\n→ Ccr2^hi Mono ARE recruited (%.1fx), but the immune compartment\n",
    mi_ccr2 / sham_ccr2))
cat(sprintf("  expands %.1fx overall, diluting their proportion.\n",
    mi_total / sham_total))
cat(sprintf("  Injury-specific populations (Spp1^hi Inf., Scar-assoc., Neutro)\n"))
cat(sprintf("  emerge de novo, further reducing Ccr2^hi relative share.\n"))

cat("\n=== Done ===\n")
