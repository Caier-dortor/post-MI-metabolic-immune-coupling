library(Seurat)
library(dplyr)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"
obj <- readRDS(file.path(OUT_DIR, "immune_clean_6clusters.rds"))

prop_data <- obj@meta.data %>%
  group_by(sample, condition, celltype) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(sample) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup() %>%
  mutate(condition = factor(condition, levels = c("Sham", "IR", "MI")))

cat("=== Statistical Tests per Subtype ===\n\n")

for (ct in levels(obj$celltype)) {
  ct_data <- prop_data[prop_data$celltype == ct, ]
  cat(sprintf("--- %s ---\n", ct))
  cat(sprintf("  n_total: %d samples\n", nrow(ct_data)))

  # Per-condition summary
  for (cond in c("Sham", "IR", "MI")) {
    vals <- ct_data$proportion[ct_data$condition == cond]
    cat(sprintf("  %-4s: n=%d mean=%.3f sd=%.3f values: %s\n",
        cond, length(vals), mean(vals), sd(vals),
        paste(sprintf("%.2f", vals), collapse=" ")))
  }

  # KW
  if (length(unique(ct_data$condition)) >= 2) {
    kw <- kruskal.test(proportion ~ condition, data = ct_data)
    cat(sprintf("  KW: p=%.4e\n", kw$p.value))
  }

  # Pairwise Wilcoxon
  for (pair in list(c("Sham", "MI"), c("IR", "MI"))) {
    a <- pair[1]; b <- pair[2]
    vals_a <- ct_data$proportion[ct_data$condition == a]
    vals_b <- ct_data$proportion[ct_data$condition == b]
    nz_a <- sum(vals_a > 0, na.rm = TRUE)
    nz_b <- sum(vals_b > 0, na.rm = TRUE)

    if (length(vals_a) >= 3 && length(vals_b) >= 3 && nz_a >= 2) {
      w <- wilcox.test(vals_a, vals_b, exact = FALSE)
      sig <- ifelse(w$p.value < 0.001, "***",
             ifelse(w$p.value < 0.01, "**",
             ifelse(w$p.value < 0.05, "*", "ns")))
      cat(sprintf("  %s vs %s: p=%.4e %s\n", a, b, w$p.value, sig))
    } else {
      cat(sprintf("  %s vs %s: NOT TESTED (nz_a=%d, len_a=%d)\n", a, b, nz_a, length(vals_a)))
    }
  }
  cat("\n")
}

cat("=== Done ===\n")
