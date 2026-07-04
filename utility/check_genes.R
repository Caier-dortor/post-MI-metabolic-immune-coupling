library(Seurat)
obj <- readRDS("D:/openclaw_workspace/figures_pub/output/checkpoint_integrated.rds")
DefaultAssay(obj) <- "RNA"
genes <- rownames(obj)
cat("Il1b:",  "Il1b"  %in% genes, "\n")
cat("Ly6c2:", "Ly6c2" %in% genes, "\n")
cat("Tnf:",   "Tnf"   %in% genes, "\n")
cat("Il1a:",  "Il1a"  %in% genes, "\n")
cat("Nlrp3:", "Nlrp3" %in% genes, "\n")
