# Recompute per-subtype phagocytosis-MHC-II coupling with the EXACT Fig5 (Seurat AddModuleScore) pipeline.
# Outputs real rho + p + Fisher-z 95% CI, replacing hard-coded values.
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

OUT <- "D:/openclaw_workspace/figures_pub/results/revision"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS("D:/openclaw_workspace/figures_pub/output/fig1QC/immune_clean_6clusters.rds")
DefaultAssay(obj) <- "RNA"
obj <- JoinLayers(obj, assay = "RNA")

# --- Gene sets identical to Fig5_phago_MHC2.R ---
cm_footprint_genes <- intersect(c(
  "Myh6", "Myh7", "Ttn", "Tnni3", "Tnnt2", "Actc1", "Myl2", "Myl3",
  "Mb", "Cox6a2", "Ckmt2", "Pln", "Nppa", "Nppb", "Tpm1", "Tnni1",
  "Des", "Ldhb", "Fabp3", "Ryr2", "Xirp2"
), rownames(obj))

mhc2_genes <- intersect(c(
  "H2-Ab1", "H2-Aa", "H2-Eb1", "H2-Eb2", "Cd74",
  "Ciita", "Rfx5", "Rfxap", "Rfxank", "Ctsl", "Ctsb", "Cd80", "Cd86"
), rownames(obj))

cat(sprintf("CM genes used: %d\n", length(cm_footprint_genes)))
cat(sprintf("MHC-II genes used: %d\n", length(mhc2_genes)))

obj <- AddModuleScore(obj, features = list(cm = cm_footprint_genes),
                      name = "CM_score", ctrl = min(20, nrow(obj)))
obj <- AddModuleScore(obj, features = list(mhc2 = mhc2_genes),
                      name = "MHC2_score", ctrl = min(20, nrow(obj)))

meta <- obj@meta.data
celltype_levels <- c("Lyve1^hi Res. Mφ", "Ccr2^hi Mono", "Spp1^hi Inf. Mφ",
                     "Scar-assoc. Mφ", "Neutro/Mono", "Proliferating")

fisher_ci <- function(r, n) {
  z <- atanh(r)
  se <- 1 / sqrt(n - 3)
  c(lo = tanh(z - 1.96 * se), hi = tanh(z + 1.96 * se))
}

results <- data.frame()
for (ct in celltype_levels) {
  sd <- meta[meta$celltype == ct, ]
  n <- nrow(sd)
  ct_test <- cor.test(sd$CM_score1, sd$MHC2_score1, method = "spearman", exact = FALSE)
  rho <- as.numeric(ct_test$estimate)
  p <- ct_test$p.value
  ci <- fisher_ci(rho, n)
  results <- rbind(results, data.frame(
    subtype = ct, rho = rho, p = p, n = n,
    ci_low = as.numeric(ci["lo"]), ci_high = as.numeric(ci["hi"]),
    stringsAsFactors = FALSE
  ))
  cat(sprintf("  %-20s: rho = %+.4f  p = %.3g  n = %d  CI[%.3f, %.3f]\n",
              ct, rho, p, n, ci["lo"], ci["hi"]))
}

write.csv(results, file.path(OUT, "coupling_R_seurat.csv"), row.names = FALSE)
cat(sprintf("\nSaved: %s\n", file.path(OUT, "coupling_R_seurat.csv")))
