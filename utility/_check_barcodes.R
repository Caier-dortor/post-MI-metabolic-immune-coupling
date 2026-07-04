# Check cell barcode mapping between Seurat object and raw reference
library(Seurat)
obj <- readRDS("D:/openclaw_workspace/figures_pub/output/QC/immune_clean_6clusters.rds")
meta <- obj@meta.data

cat("=== Metadata columns ===\n")
print(names(meta))

cat("\n=== Cell barcodes (first 10) ===\n")
print(head(rownames(meta), 10))

cat("\n=== Sample values ===\n")
print(table(meta$sample))

cat("\n=== Plate values ===\n")
print(table(meta$plate))

cat("\n=== Condition values ===\n")
print(table(meta$condition))

cat("\n=== Cell type values ===\n")
print(table(meta$celltype))

cat("\n=== Sample x Plate (first 20 rows) ===\n")
print(head(meta[, c("sample", "plate", "condition", "celltype")], 20))

# Check if there's an orig.ident or GSM column
for (col in c("orig.ident", "gsm", "GSM", "sample_id", "cell_id")) {
  if (col %in% names(meta)) {
    cat(sprintf("\n=== %s ===\n", col))
    print(head(meta[[col]]))
  }
}
