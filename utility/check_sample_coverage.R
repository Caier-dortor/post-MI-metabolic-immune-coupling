###############################################################################
# Check sample-level coverage per immune subtype for pseudobulk feasibility
###############################################################################

library(Seurat)
library(dplyr)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"
obj <- readRDS(file.path(OUT_DIR, "immune_clean_6clusters.rds"))

cat("=== Sample coverage per subtype per condition ===\n\n")

coverage <- obj@meta.data %>%
  group_by(celltype, condition, sample) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  arrange(celltype, condition, sample)

print(as.data.frame(coverage), row.names = FALSE)

cat("\n=== Summary: samples per subtype per condition ===\n\n")
summary_tbl <- obj@meta.data %>%
  group_by(celltype, condition) %>%
  summarise(
    n_cells = n(),
    n_samples = n_distinct(sample),
    samples = paste(sort(unique(sample)), collapse = ","),
    .groups = "drop"
  )

print(as.data.frame(summary_tbl), row.names = FALSE)

cat("\n=== Subtypes eligible for Sham vs MI pseudobulk (>=3 samples each) ===\n\n")
eligible <- summary_tbl %>%
  filter(condition %in% c("Sham", "MI")) %>%
  group_by(celltype) %>%
  summarise(
    sham_samples = sum(n_samples[condition == "Sham"]),
    mi_samples = sum(n_samples[condition == "MI"]),
    sham_cells = sum(n_cells[condition == "Sham"]),
    mi_cells = sum(n_cells[condition == "MI"]),
    .groups = "drop"
  ) %>%
  mutate(eligible = sham_samples >= 3 & mi_samples >= 3)

print(as.data.frame(eligible), row.names = FALSE)

cat("\nDone.\n")
