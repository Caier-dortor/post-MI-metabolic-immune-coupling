# Export top marker genes for each of the 6 immune subtypes
# These will be used to classify immune cells in the h5ad reference
library(Seurat)
library(dplyr)

obj <- readRDS("D:/openclaw_workspace/figures_pub/output/QC/immune_clean_6clusters.rds")
DefaultAssay(obj) <- "RNA"
obj <- JoinLayers(obj, assay = "RNA")

Idents(obj) <- "celltype"

# Find markers for each subtype
n_markers_per_type <- 30
mgs <- FindAllMarkers(obj, only.pos = TRUE, logfc.threshold = 0.25,
                      min.pct = 0.25, max.cells.ident = Inf,
                      verbose = FALSE)

# Filter and get top markers per cluster
mgs_filt <- mgs[mgs$p_val_adj < 0.05, ]
top_markers <- mgs_filt %>%
  group_by(cluster) %>%
  top_n(n = n_markers_per_type, wt = avg_log2FC) %>%
  arrange(cluster, desc(avg_log2FC))

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"

# Save as CSV (mouse gene symbols)
write.csv(top_markers[, c("cluster", "gene", "avg_log2FC", "p_val_adj")],
          file.path(OUT_DIR, "immune_subtype_markers.csv"), row.names = FALSE)

cat(sprintf("Exported top %d markers per subtype:\n", n_markers_per_type))
print(table(top_markers$cluster))

# Also show top 5 per subtype
for (ct in levels(Idents(obj))) {
  ct_genes <- head(top_markers$gene[top_markers$cluster == ct], 10)
  cat(sprintf("\n  %s: %s\n", ct, paste(ct_genes, collapse = ", ")))
}
