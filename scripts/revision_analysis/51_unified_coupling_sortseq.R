# Unified coupling recompute v1.0 — GSE146285 (SORT-seq, discovery cohort)
# Authoritative pipeline (2026-09-06): Methods gene sets + Seurat AddModuleScore,
# per-subtype Spearman + Fisher-z 95% CI + partial corr controlling nFeature_RNA
# + endothelial (clean) / fibroblast (contaminated-flagged) negative controls.
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})
.libPaths(c("D:/R_libs_4.5", .libPaths()))
set.seed(0)

OUT <- "D:/openclaw_workspace/figures_pub/results/revision/unified"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS("D:/openclaw_workspace/figures_pub/output/fig1QC/immune_clean_6clusters.rds")
DefaultAssay(obj) <- "RNA"
obj <- JoinLayers(obj, assay = "RNA")

# ── AUTHORITATIVE gene sets: manuscript Methods §2.9 / §2.11 ──
CM_GENES <- c("Myh6","Myh7","Ttn","Actc1","Nppa","Nppb","Ryr2","Myl2","Myl3","Acta1",
              "Myl4","Casq2","Sln","Tnnt2","Tpm1","Mylpf","Myl7","Tnni3","Tcap","Pln")
MHC2_GENES <- c("H2-Aa","H2-Ab1","H2-Eb1","H2-DMa","H2-DMb1","H2-DMb2","H2-Oa","H2-Ob","Cd74","Ciita")
ENDO_GENES <- c("Pecam1","Cdh5","Kdr","Emcn","Flt1","Vwf","Eng","Tek","Esam","Cldn5")
FIB_GENES <- c("Col1a1","Col1a2","Col3a1","Dcn","Postn","Fn1","Lum","Pdgfra","Vim","Sparc")

score_set <- function(obj, genes, name) {
  g <- intersect(genes, rownames(obj))
  cat(sprintf("%s: %d/%d genes found\n", name, length(g), length(genes)))
  if (length(g) >= 3) obj <- AddModuleScore(obj, features = list(g), name = name, ctrl = min(50, nrow(obj)))
  obj
}
obj <- score_set(obj, CM_GENES, "CMu")
obj <- score_set(obj, MHC2_GENES, "MHC2u")
obj <- score_set(obj, ENDO_GENES, "ENDOu")
obj <- score_set(obj, FIB_GENES, "FIBu")

meta <- obj@meta.data
ct_col <- if ("celltype" %in% colnames(meta)) "celltype" else stop("no celltype col")
# pattern matching avoids locale/encoding mismatch for the phi character
subtype_pat <- c("Lyve1^hi Res. M" = "^Lyve1", "Ccr2^hi Mono" = "^Ccr2",
                 "Spp1^hi Inf. M" = "^Spp1", "Scar-assoc. M" = "^Scar",
                 "Neutro/Mono" = "^Neutro", "Proliferating" = "^Proliferating")
subtypes <- names(subtype_pat)
cat("Subtype counts:\n"); print(table(meta[[ct_col]]))

fisher_ci <- function(r, n) {
  z <- atanh(max(min(r, 0.9999), -0.9999)); se <- 1 / sqrt(n - 3)
  c(lo = tanh(z - 1.96 * se), hi = tanh(z + 1.96 * se))
}
partial_spearman <- function(x, y, cv) {
  rx <- rank(x); ry <- rank(y); rc <- rank(cv)
  resid <- function(a, b) { fit <- lm(a ~ b); residuals(fit) }
  cor(resid(rx, rc), resid(ry, rc))
}

rows <- list()
for (st in subtypes) {
  s <- meta[grepl(subtype_pat[[st]], meta[[ct_col]]), ]
  n <- nrow(s)
  if (n < 30) next
  tst <- suppressWarnings(cor.test(s$CMu1, s$MHC2u1, method = "spearman", exact = FALSE))
  r <- unname(tst$estimate); p <- tst$p.value
  ci <- fisher_ci(r, n)
  rp <- partial_spearman(s$CMu1, s$MHC2u1, s$nFeature_RNA)
  re_ <- suppressWarnings(cor.test(s$ENDOu1, s$MHC2u1, method = "spearman", exact = FALSE))
  rf <- suppressWarnings(cor.test(s$FIBu1, s$MHC2u1, method = "spearman", exact = FALSE))
  rng <- cor(s$CMu1, s$nFeature_RNA, method = "spearman")
  rows[[st]] <- data.frame(
    subtype = st, n = n, rho = r, p = p, ci_low = ci["lo"], ci_high = ci["hi"],
    rho_partial_nfeature = rp,
    endo_rho = unname(re_$estimate), endo_p = re_$p.value,
    fib_rho = unname(rf$estimate), fib_p = rf$p.value,
    cm_vs_nfeature = rng)
  cat(sprintf("  %-20s n=%3d rho=%+.3f CI[%+.3f,%+.3f] partial=%+.3f ENDO=%+.3f FIB=%+.3f CM~nFeat=%+.3f\n",
              st, n, r, ci["lo"], ci["hi"], rp, unname(re_$estimate), unname(rf$estimate), rng))
}
res <- do.call(rbind, rows)
write.csv(res, file.path(OUT, "sortseq_unified_coupling.csv"), row.names = FALSE)

# condition-stratified for Spp1^hi
cond_col <- if ("condition" %in% colnames(meta)) "condition" else NULL
if (!is.null(cond_col)) {
  strat <- list()
  for (cd in unique(meta[[cond_col]])) {
    s <- meta[grepl("^Spp1", meta[[ct_col]]) & meta[[cond_col]] == cd, ]
    if (nrow(s) < 20) next
    tst <- suppressWarnings(cor.test(s$CMu1, s$MHC2u1, method = "spearman", exact = FALSE))
    ci <- fisher_ci(unname(tst$estimate), nrow(s))
    strat[[cd]] <- data.frame(condition = cd, n = nrow(s), rho = unname(tst$estimate),
                              p = tst$p.value, ci_low = ci["lo"], ci_high = ci["hi"])
    cat(sprintf("  Spp1^hi %-6s n=%3d rho=%+.3f CI[%+.3f,%+.3f] p=%.2e\n",
                cd, nrow(s), unname(tst$estimate), ci["lo"], ci["hi"], tst$p.value))
  }
  write.csv(do.call(rbind, strat), file.path(OUT, "sortseq_spp1hi_by_condition.csv"), row.names = FALSE)
}
cat("DONE\n")
