# Recompute GSE214611 (10x) phagocytosis-MHC-II coupling using Seurat AddModuleScore,
# with the EXACT same CM (20) and MHC-II (10) gene sets as Fig5 (SORT-seq).
# Per-sample processing (mirrors 01_validate_GSE214611.py), then pooled subtype Spearman.
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
})

set.seed(42)

EXTRACT <- "D:/openclaw_workspace/figures_pub/data/GSE214611/extracted"
OUT <- "D:/openclaw_workspace/figures_pub/results/revision"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ── Gene sets: CM + MHC-II IDENTICAL to Fig5_phago_MHC2.R ──
cm_genes <- c("Myh6","Myh7","Ttn","Tnni3","Tnnt2","Actc1","Myl2","Myl3",
              "Mb","Cox6a2","Ckmt2","Pln","Nppa","Nppb","Tpm1","Tnni1",
              "Des","Ldhb","Fabp3","Ryr2","Xirp2")
mhc2_genes <- c("H2-Ab1","H2-Aa","H2-Eb1","H2-Eb2","Cd74",
                "Ciita","Rfx5","Rfxap","Rfxank","Ctsl","Ctsb","Cd80","Cd86")

# ── Immune panel + subtype markers (from 01_validate / immune_subtype_markers.csv) ──
immune_pan <- list(
  Macrophage = c("Csf1r","Adgre1","Cd68","Itgam","Fcgr1","C1qa","C1qb","C1qc","Aif1"),
  Monocyte   = c("Ly6c2","Ccr2","Cx3cr1","Plac8","F13a1"),
  T_cell     = c("Cd3d","Cd3e","Cd3g","Cd8a","Cd4"),
  B_cell     = c("Cd19","Cd79a","Ms4a1","Cd79b"),
  Neutrophil = c("S100a8","S100a9","Csf3r","Retnlg")
)

subtype_markers <- list(
  "Lyve1^hi Res. Mφ" = c("Lyve1","Slco2b1","Cbr2","Fcgrt","Pltp","Sepp1","Cd163","Folr2","Tanc2","Smagp","Etv1","Cd83","Cyp27a1","Ifi27l2a","Ednrb","Tmem176b","H2-Eb1","Tmem176a","Gas6","Ctla2b"),
  "Ccr2^hi Mono"      = c("Met","F10","Hopx","Vcan","Ccr2","Fn1","Rgcc","Tiam1","Thbs1","BC016423","Ccl2","Nr4a2","S100a4","Runx3","Hif1a","Tgm2","Slc7a2","Crem","Ccl9","Hilpda"),
  "Spp1^hi Inf. Mφ"   = c("Gpnmb","Fabp5","Syngr1","Slc27a1","Ctsl","Igf2bp2","Spp1","Slc6a8","Lgals3","Gdpd1","Ctsk","Pld3","Rnf128","Socs6","Lhfpl2","Ctsb","Lpl","Arhgap24","Nceh1","Cd68"),
  "Scar-assoc. Mφ"    = c("Rgma","Csgalnact1","Pcolce2","Lrig1","Gabra3","Ngf","Smoc2","Plat","Rbfox1","Ammecr1","Zfp462","Ctgf","Tnc","Ptgis","Kcnk2","Epdr1","Fbln2","Bmp1","Farp1","Bicc1"),
  "Neutro/Mono"       = c("G0s2","Mxd1","Lcn2","Ifitm1","Cxcr2","Id1","Cd300lf","Cd24a","Cdk2ap2","Tnfaip2","Gsr","Txnip","Lrg1","Marcksl1","Il17ra","Cxcl2","2810474O19Rik","Pbxip1","Pygl","Crispld2"),
  "Proliferating"     = c("Ube2c","Top2a","Cenpf","Racgap1","2810417H13Rik","Ncapd2","Stmn1","Birc5","Tacc3","Mki67","Cdkn2c","Dlgap5","Nuf2","Incenp","Smc2","Prr11","Cenpa","Cep128","Kif23","Neurl1b")
)

# ── Per-sample processing ──
sample_dirs <- list.dirs(EXTRACT, recursive = FALSE)
cat(sprintf("Samples found: %d\n", length(sample_dirs)))

all_obs <- list()
for (sd in sample_dirs) {
  gsm <- basename(sd)
  inner <- list.dirs(sd, recursive = FALSE)[1]
  cat(sprintf("  %s ...", gsm), flush = TRUE)
  tryCatch({
    counts <- Read10X(inner)
    obj <- CreateSeuratObject(counts, min.cells = 3, min.features = 200)
    obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt-")
    obj <- subset(obj, percent.mt < 25)
    if (ncol(obj) < 30) { cat(sprintf(" SKIP (%d cells)\n", ncol(obj))); next }
    obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)

    # Immune panel scores
    for (ct in names(immune_pan)) {
      g <- intersect(immune_pan[[ct]], rownames(obj))
      if (length(g) > 0)
        obj <- AddModuleScore(obj, features = list(g), name = paste0("score_", ct), ctrl = 20)
    }
    # Subtype scores
    for (st in names(subtype_markers)) {
      g <- intersect(subtype_markers[[st]], rownames(obj))
      if (length(g) >= 3) {
        nm <- paste0("sub_", gsub("[^A-Za-z0-9]", "", substr(st, 1, 12)))
        obj <- AddModuleScore(obj, features = list(g), name = nm, ctrl = 20)
      }
    }
    # CM + MHC-II scores (Fig5 gene sets)
    cm_f <- intersect(cm_genes, rownames(obj))
    mhc2_f <- intersect(mhc2_genes, rownames(obj))
    if (length(cm_f) >= 3)  obj <- AddModuleScore(obj, features = list(cm_f), name = "CM_score", ctrl = 20)
    if (length(mhc2_f) >= 3) obj <- AddModuleScore(obj, features = list(mhc2_f), name = "MHC2_score", ctrl = 20)

    obs <- obj@meta.data
    obs$sample <- gsm
    all_obs[[gsm]] <- obs
    cat(sprintf(" OK (%d cells)\n", ncol(obj)))
  }, error = function(e) cat(sprintf(" ERROR: %s\n", conditionMessage(e))))
}

if (length(all_obs) == 0) stop("No samples processed")

meta <- bind_rows(all_obs)
cat(sprintf("\nTotal cells (post-QC): %d\n", nrow(meta)))

# ── Immune filtering (max immune score > 0.05) ──
immune_cols <- grep("^score_.*1$", colnames(meta), value = TRUE)
cat(sprintf("Immune score cols: %s\n", paste(immune_cols, collapse = ", ")))
if (length(immune_cols) > 0) {
  meta$max_immune <- apply(meta[, immune_cols, drop = FALSE], 1, max, na.rm = TRUE)
  meta_immune <- meta[meta$max_immune > 0.05, ]
} else {
  meta_immune <- meta
}
cat(sprintf("Immune cells: %d / %d\n", nrow(meta_immune), nrow(meta)))

# ── Subtype assignment (max subtype score, top2 gap > 0.03) ──
sub_cols <- grep("^sub_.*1$", colnames(meta_immune), value = TRUE)
cat(sprintf("Subtype score cols: %d\n", length(sub_cols)))
# map sub_xxx1 -> subtype name
sub_col_to_name <- function(col) {
  key <- gsub("1$", "", sub("^sub_", "", col))
  for (st in names(subtype_markers)) {
    if (gsub("[^A-Za-z0-9]", "", substr(st, 1, 12)) == key) return(st)
  }
  return(NA)
}
name_map <- sapply(sub_cols, sub_col_to_name)

meta_immune$predicted_subtype <- NA_character_
if (length(sub_cols) >= 2) {
  score_mat <- as.matrix(meta_immune[, sub_cols, drop = FALSE])
  for (i in seq_len(nrow(score_mat))) {
    row <- sort(score_mat[i, ], decreasing = TRUE)
    if (!is.na(row[1]) && !is.na(row[2]) && (row[1] - row[2]) < 0.03) next
    best_col <- sub_cols[which.max(score_mat[i, ])]
    meta_immune$predicted_subtype[i] <- name_map[[best_col]]
  }
}

# ── Per-subtype Spearman + Fisher-z 95% CI ──
fisher_ci <- function(r, n) {
  z <- atanh(r); se <- 1 / sqrt(n - 3)
  c(lo = tanh(z - 1.96 * se), hi = tanh(z + 1.96 * se))
}

cat("\n=== GSE214611 (10x) coupling with Seurat AddModuleScore (Fig5 gene sets) ===\n")
results <- data.frame()
for (st in names(subtype_markers)) {
  mask <- meta_immune$predicted_subtype == st
  mask[is.na(mask)] <- FALSE
  n <- sum(mask)
  if (n < 10) { cat(sprintf("  %-20s: n=%d (too few, skip)\n", st, n)); next }
  r <- cor(meta_immune$CM_score1[mask], meta_immune$MHC2_score1[mask], method = "spearman")
  p <- cor.test(meta_immune$CM_score1[mask], meta_immune$MHC2_score1[mask], method = "spearman", exact = FALSE)$p.value
  ci <- fisher_ci(r, n)
  results <- rbind(results, data.frame(subtype = st, rho = r, p = p, n = n,
                                       ci_low = ci["lo"], ci_high = ci["hi"], stringsAsFactors = FALSE))
  cat(sprintf("  %-20s: rho = %+.4f  p = %.3g  n = %d  CI[%.3f, %.3f]\n", st, r, p, n, ci["lo"], ci["hi"]))
}

write.csv(results, file.path(OUT, "gse214611_coupling_R_seurat.csv"), row.names = FALSE)
cat(sprintf("\nSaved: %s\n", file.path(OUT, "gse214611_coupling_R_seurat.csv")))
