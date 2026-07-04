library(dplyr)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output"
DEG_DIR <- file.path(OUT_DIR, "Fig4_DEG")

cm_genes <- c("Myh6", "Myh7", "Ttn", "Tnni3", "Tnnt2", "Actc1", "Myl2", "Myl3",
              "Myl4", "Myl7", "Tpm1", "Tnni1", "Tnnt1", "Tnnt3", "Tnni2",
              "Mb", "Cox6a2", "Ckmt2", "Pln", "Hrc", "Tcap", "Xirp2",
              "mtNd6", "mtNd3", "mt-Ti", "mtAtp8", "mt-Co1", "mt-Co2", "mt-Co3",
              "mt-Cytb", "Ldhb", "Des", "Csrp3", "Myl1", "Atp2a1", "Casq2")

files <- list.files(DEG_DIR, pattern = "IR_vs_MI.csv", full.names = TRUE)
cat("=== Clean DEG counts ===\n\n")

for (f in files) {
  res <- read.csv(f, stringsAsFactors = FALSE)
  ct <- basename(f)
  sig <- res[res$FDR < 0.05 & abs(res$logFC) > 1, ]
  clean <- sig[!sig$gene %in% cm_genes, ]
  cm <- sig[sig$gene %in% cm_genes, ]

  cat(sprintf("%s:\n", ct))
  cat(sprintf("  Total: %d | Clean: %d | CM: %d\n", nrow(sig), nrow(clean), nrow(cm)))
  up <- clean[clean$logFC > 0, ]
  dn <- clean[clean$logFC < 0, ]
  cat(sprintf("  UP: %d | DOWN: %d\n", nrow(up), nrow(dn)))
  if (nrow(up) > 0) cat(sprintf("  Top UP: %s\n", paste(head(up$gene[order(up$FDR)], 5), collapse=", ")))
  if (nrow(dn) > 0) cat(sprintf("  Top DOWN: %s\n", paste(head(dn$gene[order(dn$FDR)], 5), collapse=", ")))
  cat("\n")
}

# Also check Sham vs MI
cat("=== Sham vs MI (clean) ===\n\n")
sham_files <- list.files(DEG_DIR, pattern = "Sham_vs_MI.csv", full.names = TRUE)
for (f in sham_files) {
  res <- read.csv(f, stringsAsFactors = FALSE)
  ct <- basename(f)
  sig <- res[res$FDR < 0.05 & abs(res$logFC) > 1, ]
  clean <- sig[!sig$gene %in% cm_genes, ]
  cm <- sig[sig$gene %in% cm_genes, ]
  cat(sprintf("%s:\n", ct))
  cat(sprintf("  Total: %d | Clean: %d | CM: %d\n", nrow(sig), nrow(clean), nrow(cm)))
  up <- clean[clean$logFC > 0, ]
  dn <- clean[clean$logFC < 0, ]
  cat(sprintf("  UP: %d | DOWN: %d\n", nrow(up), nrow(dn)))
  if (nrow(up) > 0) cat(sprintf("  Top UP: %s\n", paste(head(up$gene[order(up$FDR)], 5), collapse=", ")))
  if (nrow(dn) > 0) cat(sprintf("  Top DOWN: %s\n", paste(head(dn$gene[order(dn$FDR)], 5), collapse=", ")))
  cat("\n")
}

cat("=== Done ===\n")
