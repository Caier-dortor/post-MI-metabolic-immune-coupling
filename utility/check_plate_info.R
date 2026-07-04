library(Seurat)
library(dplyr)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"
obj <- readRDS(file.path(OUT_DIR, "immune_clean_6clusters.rds"))

cat("Plate distribution:\n")
print(table(obj$plate))
cat("\nPlate x Condition:\n")
print(table(obj$plate, obj$condition))
cat("\nPlate x Celltype:\n")
print(table(obj$plate, obj$celltype))

# Per-plate per-celltype proportion
cat("\nPer-plate celltype composition (%):\n")
tbl <- table(obj$plate, obj$celltype)
pct <- round(prop.table(tbl, 1) * 100, 1)
print(pct)

cat("\nDone\n")
