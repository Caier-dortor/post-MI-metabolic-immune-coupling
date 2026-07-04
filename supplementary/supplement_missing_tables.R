###############################################################################
# Supplement Missing Tables: S4 (GO terms), S5 (Top 20 DEGs), S13 (cell counts)
# Output: output/supplement/TableS4/S5/S13_*.csv
###############################################################################

library(Seurat)
library(dplyr)

OUT_DIR <- "D:/openclaw_workspace/figures_pub/output/supplement"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

celltype_levels <- c(
  "Lyve1^hi Res. Mφ", "Ccr2^hi Mono", "Spp1^hi Inf. Mφ",
  "Scar-assoc. Mφ", "Neutro/Mono", "Proliferating"
)

# ===========================================================================
# Table S5: Top 20 DEGs per comparison (from individual DEG CSV files)
# ===========================================================================
message("=== Table S5: Top 20 DEGs per comparison ===")

deg_dir <- "D:/openclaw_workspace/figures_pub/output/Fig4"
deg_files <- list.files(deg_dir, pattern = "Fig4_DEG_.*_vs_.*\\.csv$", full.names = TRUE)

tS5_all <- list()
for (f in deg_files) {
  fn <- basename(f)
  # Parse comparison info
  parts <- sub("Fig4_DEG_", "", sub("\\.csv$", "", fn))
  comp_parts <- strsplit(parts, "_vs_")[[1]]
  left <- comp_parts[1]
  right <- comp_parts[2]
  left_parts <- strsplit(left, "_")[[1]]
  cond_a <- left_parts[length(left_parts)]
  celltype_raw <- paste(left_parts[1:(length(left_parts)-1)], collapse = "_")
  cond_b <- right

  # Standardize celltype names
  ct_map <- c(
    "Lyve1hiRes.Mφ" = "Lyve1^hi Res. Mφ",
    "Lyve1_ResMp" = "Lyve1^hi Res. Mφ",
    "Ccr2hiMono" = "Ccr2^hi Mono",
    "Ccr2_Mono" = "Ccr2^hi Mono",
    "Spp1hiInf.Mφ" = "Spp1^hi Inf. Mφ",
    "Scar-assoc.Mφ" = "Scar-assoc. Mφ",
    "Neutro_Mono" = "Neutro/Mono",
    "Proliferating" = "Proliferating"
  )
  celltype <- ct_map[celltype_raw]
  if (is.na(celltype)) celltype <- celltype_raw
  comparison <- paste(cond_a, "vs", cond_b)

  deg <- read.csv(f)
  deg <- deg[order(deg$FDR), ]  # sort by FDR
  top20 <- head(deg, 20)
  top20$celltype <- celltype
  top20$comparison <- comparison
  top20$rank <- 1:nrow(top20)
  tS5_all[[length(tS5_all) + 1]] <- top20
}

tS5 <- do.call(rbind, tS5_all)
# Reorder columns
tS5 <- tS5[, c("rank", "celltype", "comparison", "gene", "logFC", "logCPM", "F", "PValue", "FDR")]
write.csv(tS5, file.path(OUT_DIR, "TableS5_top20_DEGs.csv"), row.names = FALSE)
message(sprintf("Table S5: %d rows across %d comparisons", nrow(tS5), length(unique(tS5$comparison))))

# ===========================================================================
# Table S13: Per-sample immune cell counts
# ===========================================================================
message("=== Table S13: Per-sample immune cell counts ===")

obj <- readRDS("D:/openclaw_workspace/figures_pub/output/fig1QC/immune_clean_6clusters.rds")
meta <- obj@meta.data
meta$celltype <- factor(meta$celltype, levels = celltype_levels)

tS13 <- meta %>%
  group_by(sample, condition, celltype) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  arrange(condition, sample, celltype)

write.csv(tS13, file.path(OUT_DIR, "TableS13_per_sample_immune_counts.csv"), row.names = FALSE)
message(sprintf("Table S13: %d rows, %d samples", nrow(tS13), length(unique(tS13$sample))))

# ===========================================================================
# Table S4: GO enrichment terms (re-compute with clusterProfiler)
# ===========================================================================
message("=== Table S4: GO BP enrichment ===")

# Load all clean DEGs
all_deg <- list()
for (f in deg_files) {
  fn <- basename(f)
  parts <- sub("Fig4_DEG_", "", sub("\\.csv$", "", fn))
  comp_parts <- strsplit(parts, "_vs_")[[1]]
  left <- comp_parts[1]
  right <- comp_parts[2]
  left_parts <- strsplit(left, "_")[[1]]
  cond_a <- left_parts[length(left_parts)]
  celltype_raw <- paste(left_parts[1:(length(left_parts)-1)], collapse = "_")
  cond_b <- right

  ct_map <- c(
    "Lyve1hiRes.Mφ" = "Lyve1^hi Res. Mφ",
    "Lyve1_ResMp" = "Lyve1^hi Res. Mφ",
    "Ccr2hiMono" = "Ccr2^hi Mono",
    "Ccr2_Mono" = "Ccr2^hi Mono",
    "Spp1hiInf.Mφ" = "Spp1^hi Inf. Mφ",
    "Scar-assoc.Mφ" = "Scar-assoc. Mφ",
    "Neutro_Mono" = "Neutro/Mono",
    "Proliferating" = "Proliferating"
  )
  celltype <- ct_map[celltype_raw]
  if (is.na(celltype)) celltype <- celltype_raw

  # Only use IR vs MI comparisons for GO
  if (cond_a != "IR" || cond_b != "MI" || !celltype %in% celltype_levels) next

  deg <- read.csv(f)
  deg$sig <- deg$FDR < 0.05
  # CM gene list (same as Fig4)
  cm_genes <- c("Myh6","Myh7","Ttn","Tnni3","Tnnt2","Actc1","Myl2","Myl3",
                "Mb","Cox6a2","Ckmt2","Pln","Nppa","Nppb","Tpm1","Tnni1",
                "Des","Ldhb","Fabp3","Ryr2","Xirp2",
                "Actn2","Atp2a2","Casq2","Csrp3","Fhl1","Fhl2","Lmna","Mybpc3",
                "Myh11","Myh9","Myl4","Myl7","Myom1","Myom2","Nebl","Obscn",
                "Pdlim3","Pgm1","Pygm","Sgcd","Sgcg","Slc2a4","Smpx","Sorbs1",
                "Srl","Synpo2l","Tcap","Tmpo","Tpm2","Vcl","Xirp1","Bdh1",
                "Ckm","Ckmt1","Cox7a1","Cpt1b","Eno3","Hadha","Lpl","Mdh1",
                "Pdk4","Pfkm","Slc25a4")
  deg$is_cm <- deg$gene %in% cm_genes
  all_deg[[celltype]] <- deg
}

# Collect clean DEGs
all_clean_genes <- unique(unlist(lapply(all_deg, function(res) {
  res$gene[res$sig & !res$is_cm]
})))
gene_universe <- unique(unlist(lapply(all_deg, function(res) res$gene)))

message(sprintf("Unique clean DEGs: %d, universe: %d", length(all_clean_genes), length(gene_universe)))

# Try GO enrichment if clusterProfiler + org.Mm.eg.db are available
has_go <- requireNamespace("clusterProfiler", quietly = TRUE) &&
          requireNamespace("org.Mm.eg.db", quietly = TRUE)

if (has_go) {
  library(clusterProfiler)
  library(org.Mm.eg.db)

  artifact_patterns <- c(
    "translation at synapse", "translation at presynapse",
    "translation at postsynapse", "synaptic translation"
  )

  tS4_all <- list()
  for (ct in celltype_levels) {
    res <- all_deg[[ct]]
    if (is.null(res)) next
    ct_genes <- res$gene[res$sig & !res$is_cm]
    if (length(ct_genes) < 5) next

    ego <- tryCatch({
      enrichGO(gene = ct_genes,
               universe = gene_universe,
               OrgDb = org.Mm.eg.db,
               keyType = "SYMBOL",
               ont = "BP",
               pAdjustMethod = "BH",
               pvalueCutoff = 0.05,
               qvalueCutoff = 0.2)
    }, error = function(e) NULL)

    if (!is.null(ego) && nrow(ego@result) > 0) {
      ego@result <- ego@result[!grepl(paste(artifact_patterns, collapse = "|"),
                                       ego@result$Description, ignore.case = TRUE), ]
      top5 <- head(ego@result, 5)
      if (nrow(top5) > 0) {
        top5$celltype <- ct
        tS4_all[[length(tS4_all) + 1]] <- top5
      }
    }
  }

  if (length(tS4_all) > 0) {
    tS4 <- do.call(rbind, tS4_all)
    tS4 <- tS4[, c("celltype", "ID", "Description", "GeneRatio", "BgRatio",
                    "pvalue", "p.adjust", "qvalue", "geneID", "Count")]
    write.csv(tS4, file.path(OUT_DIR, "TableS4_GO_enrichment.csv"), row.names = FALSE)
    message(sprintf("Table S4: %d GO terms across %d subtypes", nrow(tS4), length(unique(tS4$celltype))))
  } else {
    message("Table S4: No GO enrichment results")
  }
} else {
  message("Table S4: SKIPPED — clusterProfiler or org.Mm.eg.db not installed")
  # Save placeholder note
  write.csv(data.frame(note = "GO enrichment requires clusterProfiler + org.Mm.eg.db"),
            file.path(OUT_DIR, "TableS4_GO_enrichment_placeholder.csv"), row.names = FALSE)
}

message("\n=== Missing tables complete ===")
