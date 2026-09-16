# Reproducibility guide

This document describes how to reproduce the analyses and figures in the manuscript from the public input data. The pipeline is organized so that each downstream step depends on the object produced by the previous step.

---

## 1. Environment and software versions

| Component | Version used | Notes |
|---|---|---|
| R | 4.5.0 | Seurat 5.5.0, edgeR 4.8.2, ggplot2 4.0.3, patchwork, ggh4x, clusterProfiler 4.18.4, org.Mm.eg.db 3.22.0, scDblFinder 1.26.0, SPOTlight 1.16.0, SoupX |
| Python | 3.10+ (tested 3.13) | scanpy, squidpy, matplotlib, pandas, numpy, scipy |
| Space Ranger | 2.0 | Visium spatial preprocessing |
| CellChat | 1.6.1 (Python) | ligand–receptor communication |
| CMap / LINCS L1000 | — | drug repositioning (connectivity scores) |

Seurat ≥ 5 is required (the RPCA integration uses `IntegrateLayers`).

---

## 2. Input data

Download the following public datasets before running:

1. **GSE146285** (mouse SORT-seq scRNA-seq) — raw count matrices + metadata from GEO.
2. **GSE214611** (mouse 10x Genomics scRNA-seq) — cross-platform validation.
3. **Kuppe et al. 2022 (Nature)** — human post-MI Visium spatial transcriptomics (cross-species support).

> **Path note:** some scripts contain hard-coded local absolute paths (e.g. `D:/openclaw_workspace/figures_pub/output`). Replace them with your own working directory before running.

---

## 3. Analysis order

| Step | Analysis | Script(s) | Output |
|---|---|---|---|
| 1 | QC, filtering, doublet removal | `main_figures/Fig1_QC_180mm.R` | `checkpoint_integrated.rds`, Fig. 1 |
| 2 | RPCA integration (Sham6 excluded) | `main_figures/Fig2_clustering_180mm.R` | integrated object, Fig. 2 |
| 3 | Immune-cell extraction & re-clustering | `main_figures/Fig3_combine_180mm.R` | 6-subtype immune object, Fig. 3 |
| 4 | Phagocytic-footprint & MHC-II scoring | `main_figures/redraw_fig4_composite_180mm.R` | module scores, Fig. 4 |
| 5 | Pseudobulk differential expression | `main_figures/Fig4_DEG_viz_180mm.R` | edgeR results, Fig. 5 |
| 6 | Spatial mapping | `main_figures/make_fig6_180mm.py` | Fig. 6 |
| 7 | **Unified coupling (authoritative)** | `revision_analysis/51_unified_coupling_sortseq.R` → `revision_analysis/50_unified_coupling_10x.py` | ρ / partial-ρ / MI-IR stratification (Fig. S16, Table S23) |
| 8 | Sensitivity / robustness | `revision_analysis/03_sensitivity_analysis.py`, `04_virtual_perturbation.py` | Fig. S17 |
| 9 | GRN inference | `revision_analysis/02_mxi1_ciita_regulation.py` | SCENIC regulons (Fig. S9, S10) |
| 10 | Cell–cell communication | CellChat (see `revision_analysis/` helpers) | Fig. S14, S15, S21, S22 |
| 11 | Drug repositioning | `revision_analysis/02_cmap_drug_repurposing.py` | Fig. S18 |
| 12 | Supplementary figures | `supplementary/` scripts (180 mm versions) | Fig. S1–S22 |

---

## 4. Runtime estimate

Approximately **2 hours** on a standard workstation (16 GB RAM, 8 cores), excluding dataset download time. The slowest steps are module scoring and the SCENIC/CellChat runs; the unified coupling pipeline itself completes in a few minutes.

---

## 5. Figure font audit (180 mm compliance)

All main and supplementary figures were re-typeset to **180 mm width with minimum 8 pt text** for *Frontiers in Immunology*. To re-verify any re-generated figure:

```bash
python utility/audit_fig_fonts.py <figure.pdf>
```

The audit reports the minimum font size, the fraction of text < 8 pt, and out-of-page text spans. Re-typesetting helpers are in `utility/` (`rescale_180mm.py`, `make_fig1_180mm.py`, `make_fig4_180mm.py`).
