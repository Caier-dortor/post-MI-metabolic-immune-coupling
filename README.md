# Phagocytosis–antigen presentation coupling in post-infarction cardiac macrophages: single-cell and spatial transcriptomics, an in silico analysis

Analysis code for the manuscript by **Zhen-Guo Cai, Qi Xu, Yan-Wei Ye, Yi-Ting Yang, Ming-Ming Cao, Lin-Lin Che** (*Frontiers in Immunology*, in revision).

This repository contains the scripts used for data processing, statistical analysis, and figure generation reported in the manuscript. It is organized to allow full reproduction of the single-cell RNA-seq (SORT-seq and 10x Genomics), spatial transcriptomics (Visium), gene-regulatory-network (SCENIC), cell–cell communication (CellChat), and connectivity-map drug-repositioning analyses.

---

## Data availability

All input data are public:

| Dataset | Accession / source | Use |
|---|---|---|
| Mouse scRNA-seq (SORT-seq) | [GSE146285](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146285) (Molenaar et al. 2021) | Primary cohort (Sham / IR / MI) |
| Mouse scRNA-seq (10x Genomics) | [GSE214611](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214611) (Calcagno et al. 2022) | Cross-platform validation |
| Human Visium spatial transcriptomics | Kuppe et al. 2022, *Nature* | Cross-species support |

Processed/intermediate objects are available from the corresponding author upon reasonable request, and will be deposited in Zenodo upon acceptance.

---

## Repository structure

```
.
├── README.md
├── docs/
│   └── REPRODUCIBILITY.md          # Step-by-step analysis order, inputs, versions, runtime
└── scripts/
    ├── main_figures/               # Final (180 mm) scripts for Figures 1–6
    ├── supplementary/              # Final (180 mm) scripts for Supplementary Figures S1–S22
    ├── revision_analysis/          # Core coupling pipeline + revision analyses + renumbering
    └── utility/                    # Font audit, 180-mm re-typesetting helpers
```

### Figure → script map

> ⚠️ **Supplementary figures are numbered by order of first citation (rev13).** During revision the supplementary figures were renumbered from a thematic scheme to citation order, so most script filenames still carry the *old* thematic number. The tables below map each **current (final) figure number** to its generating script; the authoritative old→new renumbering map is `revision_analysis/renumber_supp_figs.py`.

#### Main figures

| Figure | Script(s) |
|---|---|
| Fig. 1 | `main_figures/Fig1_QC_180mm.R` |
| Fig. 2 | `main_figures/Fig2_clustering_180mm.R` |
| Fig. 3 | `main_figures/Fig3_combine_180mm.R` |
| Fig. 4 | `main_figures/redraw_fig4_composite_180mm.R` |
| Fig. 5 | `main_figures/Fig4_DEG_viz_180mm.R` |
| Fig. 6 | `main_figures/make_fig6_180mm.py` (+ `Fig6_assembly.py`, `Fig6_spatial_viz.py`, `rebuild_fig6_composite.py`) |

> Two historical filenames are intentionally left unchanged: `Fig4_DEG_viz_180mm.R` generates **Figure 5** (pseudobulk DEG), and the original `Fig5_phago_MHC2.R` corresponded to **Figure 4** (phagocytosis–MHC-II).

#### Supplementary figures (final numbering, rev13)

Eight figures were re-rendered with the final titles embedded directly (`fix8_*` scripts). The remaining 14 use the original `supplement_batch*` / `redraw_*` scripts followed by in-file title renumbering via `revision_analysis/renumber_supp_files.py`.

| Final figure | Content | Authoritative script (old filename number) |
|---|---|---|
| S1 | Pre-filter QC scatter | `supplementary/fix8_s1_qc.R` (S1) |
| S2 | Pre-RPCA UMAP | `supplementary/supplement_batch1_S1_S2_180mm.R` (S2) |
| S3 | Immune-marker dotplot | `supplementary/figS3_dotplot_180mm.R` (S3) |
| S4 | Phagocytic-receptor expression | `supplementary/supplement_batch3_S6_S7_S8_180mm.R` (S6) |
| S5 | MHC-II pathway violin | `supplementary/supplement_batch4_S9_S10_tables_180mm.R` (S10) |
| S6 | Hmox1–phagocytosis | `supplementary/52_redraw_figS9_unified_180mm.py` / `supplement_batch4_S9_S10_tables_180mm.R` (S9) |
| S7 | Iron metabolism | `supplementary/supplement_batch3_S6_S7_S8_180mm.R` (S7) |
| S8 | MDS subtype projection | `supplementary/fix8_s8_mds.R` (S4) |
| S9 | GRN TF importance heatmap | `supplementary/fix8_python_figs.py` + `supplementary/fix8_round2.py` (S13) |
| S10 | Mxi1 regulon hierarchy | `supplementary/redraw_S18_S19_S22_180mm.py` (S22) |
| S11 | IFN-γ response axis validation | `supplementary/fix8_python_figs.py` + `supplementary/fix8_round2.py` (S18) |
| S12 | SPOTlight deconvolution | `supplementary/supplement_batch5b_S11_rmse_180mm.py` (S11) |
| S13 | Spatial HMOX1 / HLA-DRA | `supplementary/fix8_s13_spatial.py` (S12) |
| S14 | Mφ→Fibroblast vs Mφ→Cardiomyocyte | `supplementary/fix8_python_figs.py` (S15) |
| S15 | Scar-assoc. Mφ→Fibroblast signaling | `supplementary/fix8_python_figs.py` (S16) |
| S16 | Cross-study validation | `supplementary/redraw_S18_S19_S22_180mm.py` / `supplementary/redraw_S19_abc_180mm.py` (S19) |
| S17 | Sensitivity DEG | `supplementary/plot_figS20_mxi1_network_180mm.py` (S20) |
| S18 | CMap drug repositioning | `supplementary/plot_revision_figures_180mm.py` (S21) |
| S19 | Phagocytic-footprint violin | `supplementary/supplement_batch2_S4_S5_180mm.R` (S5) |
| S20 | Per-sample module scores | `supplementary/supplement_batch3_S6_S7_S8_180mm.R` (S8) |
| S21 | LR chord diagram | `supplementary/fix8_python_figs.py` (S14) |
| S22 | Immune crosstalk network | `supplementary/supplement_batch6_S15_S16_S17_180mm.py` (S17) |

> The rev13 renumbering (applied to text citations, figure legends, single-figure PDFs/PNGs and the 4 compilation PDFs) is fully reproducible via `revision_analysis/renumber_supp_figs.py`, `renumber_supp_files.py`, `reorder_supp_legends.py`, `relabel_png_titles.py` and `rebuild_compilations.py`.

### Core analysis pipeline (named in the manuscript)

The unified coupling pipeline is the authoritative source of the Spearman ρ / partial-ρ coupling values reported throughout:

- `revision_analysis/51_unified_coupling_sortseq.R` — SORT-seq coupling (per-subtype ρ, 95% CI, partial ρ, MI/IR stratification)
- `revision_analysis/50_unified_coupling_10x.py` — 10x Genomics cross-platform coupling
- `revision_analysis/52_redraw_figS9_unified.py` — Hmox1-vs-CM reference plot (unified values)

---

## Software requirements

- **R** 4.5.0 — Seurat 5.5.0, edgeR 4.8.2, ggplot2 4.0.3, patchwork, ggh4x, clusterProfiler 4.18.4, org.Mm.eg.db 3.22.0, SCENIC, scDblFinder 1.26.0, SPOTlight 1.16.0, SoupX
- **Python** ≥ 3.10 — scanpy, squidpy, matplotlib, pandas, numpy, scipy, cellphonedb/CellChat
- **Other** — Space Ranger v2.0 (spatial), CellChat 1.6.1 (Python), CMap LINCS L1000 (drug repositioning)

> Note: the unified coupling and all 180-mm figure scripts were run under **R 4.5.0 / Seurat 5.5.0**. Seurat ≥ 5 is required for `IntegrateLayers` (RPCA integration). `scDblFinder` / `SPOTlight` were run under R 4.6.0 (their results were cached via `readRDS`, not recomputed here).

---

## Reproducibility

See [`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md) for the analysis order, required inputs, software versions, and expected runtime (≈ 2 hours on a 16 GB RAM / 8-core workstation).

---

## Citation

Cai Z-G, Xu Q, Ye Y-W, Yang Y-T, Cao M-M, Che L-L. Phagocytosis–antigen presentation coupling in post-infarction cardiac macrophages: single-cell and spatial transcriptomics, an in silico analysis. *In revision*.
