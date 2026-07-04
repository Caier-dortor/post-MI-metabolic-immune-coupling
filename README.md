# Metabolic-immune coupling after myocardial infarction reveals subtype-specific phagocytosis-MHC-II axis driving fibrosis

Analysis code for scRNA-seq, spatial transcriptomics, and computational analyses.

## Data availability

Mouse scRNA-seq: GSE146285  
Human Visium spatial transcriptomics: Kuppe et al. (2022), *Nature*  
External validation: GSE214611 (Calcagno et al., 2022)

## Repository structure

```
.
├── main_figures/          # Scripts for Figures 1-6
│   ├── Fig1_QC.R
│   ├── Fig2_clustering.R
│   ├── Fig3_immune_final.R
│   ├── Fig3_combine.R
│   ├── Fig5_phago_MHC2.R     # Figure 4 generation
│   ├── Fig4_DEG_viz.R         # Figure 5 generation
│   ├── Fig6_assembly.py
│   └── Fig6_spatial_viz.py
├── supplementary/          # Scripts for Supplementary Figures S1-S22
│   ├── supplement_batch1_S1_S2.R
│   ├── supplement_batch2_S4_S5.R
│   ├── supplement_batch3_S6_S7_S8.R
│   ├── supplement_batch4_S9_S10_tables.R
│   ├── supplement_batch5_S13.py
│   ├── supplement_batch5_S14.py
│   ├── supplement_batch5b_S11_rmse.py
│   ├── supplement_batch6_S15_S16_S17.py
│   ├── supplement_batch6b_S12.py
│   └── supplement_missing_tables.R
├── revision_analysis/      # Additional analyses for revision
│   ├── plot_revision_figures.py    # S18, S19, S21
│   ├── plot_figS20_mxi1_network.py # S20
│   ├── plot_figS22_ifng_axis.py    # S22
│   ├── 00_prepare_reference.py
│   ├── 01_validate_GSE214611.py
│   ├── 02_cmap_drug_repurposing.py
│   ├── 02_mxi1_ciita_regulation.py
│   ├── 03_sensitivity_analysis.py
│   ├── 04_virtual_perturbation.py
│   └── 05_depth_analyses.py
└── utility/                # Helper scripts and utilities
    ├── build_immune_reference.py
    ├── export_manuscript.py
    ├── check_fig4_results.R
    ├── check_MHC2_IR_coverage.R
    └── ...
```

## Software requirements

- **R** ≥ 4.5.0: Seurat v5, edgeR, ggplot2, patchwork, clusterProfiler, SCENIC
- **Python** ≥ 3.10: scanpy, matplotlib, pandas, numpy, scipy, cellchatpy
- **Other**: CellChat (Python), SPOTlight (R), CMap LINCS L1000

## Citation

Cai Z-G, Xu Q, Cao M-M, Che L-L. Metabolic-immune coupling after myocardial infarction reveals subtype-specific phagocytosis-MHC-II axis driving fibrosis. *In preparation*.
