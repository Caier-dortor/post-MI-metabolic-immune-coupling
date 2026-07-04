# Export immune subtype annotations for SPOTlight reference update
library(Seurat)
obj <- readRDS("D:/openclaw_workspace/figures_pub/output/QC/immune_clean_6clusters.rds")
DefaultAssay(obj) <- "RNA"

meta <- obj@meta.data

# Build export table: cell barcode + immune subtype + condition + plate
export <- data.frame(
  cell_name = rownames(meta),
  immune_subtype = as.character(meta$celltype),
  condition = meta$condition,
  plate = meta$plate,
  sample = meta$sample,
  stringsAsFactors = FALSE
)

# The h5ad barcodes are like: GSM{gse_id}_{condition}_{timepoint}_plate{num}_{cell_barcode}
# Our cell_name is like: cell_{plate}_{index}
# We need to match by the ending cell name substring
# Also: the Seurat object only has IMMUNE cells (793 cells)
# We need to output these annotations for matching in the full reference

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"
write.csv(export, file.path(OUT_DIR, "immune_subtype_annotations.csv"), row.names = FALSE)

cat(sprintf("Exported %d immune cells with 6 subtypes\n", nrow(export)))
cat("Subtype counts:\n")
print(table(export$immune_subtype))
cat("\nSample cell names:\n")
print(head(export$cell_name))
cat("\nPlate distribution:\n")
print(table(export$plate))
