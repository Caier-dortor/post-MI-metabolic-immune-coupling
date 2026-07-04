library(Seurat)
library(dplyr)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"

obj <- readRDS(file.path(OUT_DIR, "checkpoint_integrated.rds"))
DefaultAssay(obj) <- "integrated"
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = 50, verbose = FALSE)
obj <- RunUMAP(obj, reduction = "pca", dims = 1:50, verbose = FALSE)
obj[["integrated.rpca"]] <- obj[["pca"]]
obj <- FindNeighbors(obj, reduction = "integrated.rpca", dims = 1:30)
obj <- FindClusters(obj, resolution = 0.4)
obj$seurat_clusters <- factor(obj$integrated_snn_res.0.4, levels = 0:11)
cluster_names_final <- c(
  "0" = "CM1", "1" = "CM2", "2" = "CM3",
  "3" = "MP", "4" = "EC", "5" = "FB",
  "6" = "MP-inflammatory", "7" = "CM4",
  "8" = "T cells", "9" = "CM-stressed",
  "10" = "CM-ischemic", "11" = "Pericytes"
)
obj@meta.data$cell_type <- cluster_names_final[as.character(obj$seurat_clusters)]

DefaultAssay(obj) <- "RNA"
obj <- JoinLayers(obj, assay = "RNA")

cm_genes_strict <- c("Myh6", "Myh7", "Ttn", "Tnni3", "Tnnt2", "Actc1", "Myl2", "Myl3")
cm_genes_avail <- intersect(cm_genes_strict, rownames(obj))

mp_cells <- WhichCells(obj, expression = cell_type == "MP")
mp_data <- GetAssayData(obj, assay = "RNA", layer = "counts")[, mp_cells, drop = FALSE]
cm_positive <- apply(mp_data[cm_genes_avail, , drop = FALSE], 2, function(x) any(x > 0))
mp_clean_cells <- mp_cells[!cm_positive]

obj_mp <- subset(obj, cells = mp_clean_cells)

cat("\n========== Clean MP cells: sample x condition ==========\n")
print(table(obj_mp$sample, obj_mp$condition))

cat(sprintf("\nTotal clean MP cells: %d\n", ncol(obj_mp)))

obj_mp_sm <- subset(obj_mp, subset = condition %in% c("Sham", "MI"))
cat("\n========== Sham+MI only ==========\n")
print(table(obj_mp_sm$sample, obj_mp_sm$condition))
cat(sprintf("Sham samples with >=1 MP cell: %d\n",
    sum(table(obj_mp_sm$sample[obj_mp_sm$condition=="Sham"]) > 0)))
cat(sprintf("MI samples with >=1 MP cell: %d\n",
    sum(table(obj_mp_sm$sample[obj_mp_sm$condition=="MI"]) > 0)))

# Also show MP-inflammatory (cluster 6) - these cluster with MP
obj_mpi <- subset(obj, subset = cell_type == "MP-inflammatory")
cat(sprintf("\nMP-inflammatory cells total: %d\n", ncol(obj_mpi)))
cat("\nMP-inflammatory sample x condition:\n")
print(table(obj_mpi$sample, obj_mpi$condition))
