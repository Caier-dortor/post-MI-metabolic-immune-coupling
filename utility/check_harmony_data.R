###############################################################################
# Check what Harmony / batch correction data is available
###############################################################################

library(Seurat)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"

# Try to load the main integrated object
obj_main <- tryCatch(
  readRDS(file.path(OUT_DIR, "checkpoint_integrated.rds")),
  error = function(e) NULL
)

if (!is.null(obj_main)) {
  cat("=== checkpoint_integrated.rds ===\n")
  cat(sprintf("Cells: %d\n", ncol(obj_main)))
  cat("Reductions:", paste(Reductions(obj_main), collapse = ", "), "\n")
  cat("Assays:", paste(Assays(obj_main), collapse = ", "), "\n")

  # Check for Harmony reduction
  if ("harmony" %in% Reductions(obj_main)) {
    cat("\nHarmony reduction found!\n")
    cat("Harmony dims:", paste(dim(Embeddings(obj_main, "harmony")), collapse = " x "), "\n")
  }

  # Check metadata columns for batch info
  batch_cols <- grep("batch|plate|orig.ident|sample|run|chip",
                     names(obj_main@meta.data), value = TRUE, ignore.case = TRUE)
  cat("Potential batch columns:", paste(batch_cols, collapse = ", "), "\n")

  # Check orig.ident
  if ("orig.ident" %in% names(obj_main@meta.data)) {
    cat("\norig.ident values:", paste(unique(obj_main$orig.ident), collapse = ", "), "\n")
  }

  # If we have both pca and harmony, check kBET compatibility
  if ("pca" %in% Reductions(obj_main) && "harmony" %in% Reductions(obj_main)) {
    cat("\nBoth PCA and Harmony available — can compute batch mixing metrics\n")
  }
}

# Also check immune clean checkpoint
obj_imm <- tryCatch(
  readRDS(file.path(OUT_DIR, "checkpoint_immune_clean.rds")),
  error = function(e) NULL
)

if (!is.null(obj_imm)) {
  cat("\n=== checkpoint_immune_clean.rds ===\n")
  cat(sprintf("Cells: %d\n", ncol(obj_imm)))
  cat("Reductions:", paste(Reductions(obj_imm), collapse = ", "), "\n")
}

# Check immune 6-cluster object
obj_final <- readRDS(file.path(OUT_DIR, "immune_clean_6clusters.rds"))
cat(sprintf("\n=== immune_clean_6clusters.rds ===\n"))
cat(sprintf("Cells: %d\n", ncol(obj_final)))
cat("Reductions:", paste(Reductions(obj_final), collapse = ", "), "\n")
cat("Metadata cols:", paste(head(names(obj_final@meta.data), 30), collapse = ", "), "\n")

# Check sample column
if ("sample" %in% names(obj_final@meta.data)) {
  cat(sprintf("\nSamples: %d unique\n", n_distinct(obj_final$sample)))
}

# Check if orig.ident or batch info exists
batch_cols2 <- grep("batch|plate|orig|run|chip",
                    names(obj_final@meta.data), value = TRUE, ignore.case = TRUE)
cat("Batch-related cols in final obj:", paste(batch_cols2, collapse = ", "), "\n")

cat("\n=== Done ===\n")
