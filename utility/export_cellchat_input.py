"""
Export full scRNA-seq reference (with immune subtypes) for CellChat.
Output: MTX sparse matrix + barcodes + features + metadata.
"""
import scanpy as sc
import pandas as pd
import numpy as np
from scipy.io import mmwrite
from scipy.sparse import csr_matrix
from pathlib import Path

OUT = Path("D:/openclaw_workspace/figures_pub/output/CellChat")
OUT.mkdir(parents=True, exist_ok=True)

print("Loading immune-updated reference...")
adata = sc.read_h5ad("D:/data/spatial/results/sc_reference_immune_raw.h5ad")

# Remove Unassigned and residual Macrophage (17 cells)
keep = ~adata.obs['cell_type'].isin(['Unassigned'])
adata = adata[keep].copy()

# Group: keep immune subtypes (6) + stromal types
# Merge "Macrophage" residual (17 cells) into Ccr2^hi Mono (closest type)
adata.obs['cell_type'] = adata.obs['cell_type'].replace('Macrophage', 'Ccr2^hi Mono')

print(f"Final: {adata.n_obs} cells, {adata.n_vars} genes")
print(adata.obs['cell_type'].value_counts().to_string())

# Clean cell type names for R compatibility
adata.obs['celltype_clean'] = adata.obs['cell_type'].str.replace(
    ' ', '_').str.replace('φ', 'phi').str.replace('^', '').str.replace('/', '_')
print(f"\nCell types for CellChat: {list(adata.obs['celltype_clean'].unique())}")

# Export sparse count matrix (MTX format)
print("\nExporting sparse matrix...")
X = adata.X
if hasattr(X, 'toarray'):
    X = csr_matrix(X)
mmwrite(str(OUT / "cellchat_counts.mtx"), X)
print(f"  MTX: {X.shape[0]} cells x {X.shape[1]} genes")

# Barcodes
with open(OUT / "cellchat_barcodes.tsv", 'w') as f:
    f.write('\n'.join(adata.obs_names.tolist()))

# Features (genes)
with open(OUT / "cellchat_features.tsv", 'w') as f:
    for g in adata.var_names:
        f.write(f"{g}\t{g}\tGene Expression\n")

# Metadata
meta = adata.obs[['celltype_clean', 'condition', 'timepoint']].copy()
meta.columns = ['cell_type', 'condition', 'timepoint']
meta.to_csv(OUT / "cellchat_metadata.csv")
print(f"  Metadata: {len(meta)} cells")

print("\nCellChat input ready!")
print(f"Output directory: {OUT}")
