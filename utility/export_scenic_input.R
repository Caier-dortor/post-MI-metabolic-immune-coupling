# Export immune subset for SCENIC analysis
library(Seurat)

obj <- readRDS("D:/openclaw_workspace/figures_pub/output/QC/immune_clean_6clusters.rds")
DefaultAssay(obj) <- "RNA"
cat(sprintf("Cells: %d, Genes: %d\n", ncol(obj), nrow(obj)))
cat("Cell types:\n")
print(table(obj$celltype))

counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
cat(sprintf("Count matrix: %d genes x %d cells\n", nrow(counts), ncol(counts)))

OUT <- "D:/openclaw_workspace/figures_pub/output/SCENIC"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# Write cell metadata
meta <- data.frame(
  cell_id = colnames(obj),
  cell_type = as.character(obj$celltype),
  condition = obj$condition,
  sample = obj$sample,
  stringsAsFactors = FALSE
)
write.csv(meta, file.path(OUT, "immune_cell_metadata.csv"), row.names = FALSE)
cat(sprintf("Saved metadata: %d cells\n", nrow(meta)))

# Export raw counts as CSV (genes x cells, filtered to variable genes)
obj <- FindVariableFeatures(obj, nfeatures = 5000, verbose = FALSE)
top_genes <- VariableFeatures(obj)
counts_sub <- counts[top_genes, ]
counts_sub <- as.matrix(counts_sub)

# Write as cells x genes CSV
write.csv(t(counts_sub), file.path(OUT, "immune_counts.csv"))
cat(sprintf("Saved counts: %d cells x %d genes\n", ncol(counts_sub), nrow(counts_sub)))
cat(sprintf("File size: %s bytes\n", file.info(file.path(OUT, "immune_counts.csv"))$size))
