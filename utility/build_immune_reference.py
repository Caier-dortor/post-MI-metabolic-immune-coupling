"""
Rebuild scRNA-seq reference for SPOTlight with 6 immune subtypes.
Uses marker-gene scoring to classify immune cells in the reference.
"""
import scanpy as sc
import pandas as pd
import numpy as np
from pathlib import Path
import warnings

warnings.filterwarnings('ignore')
sc.settings.verbosity = 1

SPATIAL_DIR = Path("D:/data/spatial/results")
MARKERS_CSV = Path("D:/openclaw_workspace/figures_pub/output/immune_subtype_markers.csv")
OUT_REF = SPATIAL_DIR / "sc_reference_immune.h5ad"

# ── Load processed reference (log-normalized, for gene scoring) ──
print("Loading processed sc_reference.h5ad...")
adata = sc.read_h5ad(SPATIAL_DIR / "sc_reference.h5ad")
print(f"  {adata.n_obs} cells, {adata.n_vars} genes")
print(f"  Cell types: {adata.obs['cell_type'].value_counts().to_dict()}")

# ── Load immune subtype markers ────────────────────────────────
markers_df = pd.read_csv(MARKERS_CSV)
print(f"\nLoaded {len(markers_df)} markers")
subtypes = markers_df['cluster'].unique()
print(f"  Subtypes: {list(subtypes)}")

# Build gene lists per subtype (mouse genes → human uppercase for cross-species)
# The reference has human symbols (uppercase), markers are mouse symbols (mixed case)
# Marker genes from Seurat are mouse: "Lyve1", "Cbr2", etc.
# Reference vars are human: "LYVE1", "CBR2", etc.
for st in subtypes:
    st_markers = markers_df[markers_df['cluster'] == st]['gene'].tolist()
    # Map to human uppercase
    st_markers_human = []
    for g in st_markers:
        gh = g.upper()
        if gh in adata.var_names:
            st_markers_human.append(gh)
    print(f"  {st}: {len(st_markers_human)}/{len(st_markers)} markers mapped to human")

    if st_markers_human:
        sc.tl.score_genes(adata, gene_list=st_markers_human, score_name=f'score_{st}')

# ── Classify immune cells ──────────────────────────────────────
# Get immune-related cells from reference (Macrophage, Neutrophil, some Proliferating)
immune_mask = adata.obs['cell_type'].isin(['Macrophage', 'Neutrophil', 'Proliferating', 'T_Cell'])

score_cols = [f'score_{st}' for st in subtypes]
if all(c in adata.obs.columns for c in score_cols):
    scores = adata.obs[score_cols].values

    # Add new categories to the categorical column
    orig_cats = list(adata.obs['cell_type'].cat.categories)
    new_cats = [st for st in subtypes if st not in orig_cats]
    adata.obs['cell_type'] = adata.obs['cell_type'].cat.add_categories(new_cats)

    # For each immune-related cell, find best-scoring subtype
    new_types = adata.obs['cell_type'].copy()
    reclassified = 0
    for i in range(adata.n_obs):
        if immune_mask.iloc[i]:
            best_idx = np.argmax(scores[i])
            best_score = scores[i][best_idx]
            if best_score > 0.2:  # minimum score threshold
                new_types.iloc[i] = subtypes[best_idx]
                reclassified += 1

    print(f"\nReclassified {reclassified} immune cells to subtypes")

    adata.obs['cell_type_original'] = adata.obs['cell_type'].copy()
    adata.obs['cell_type'] = new_types

    print("\nUpdated cell type distribution:")
    print(adata.obs['cell_type'].value_counts().to_string())
else:
    print("WARNING: Score columns missing, check marker mapping")

# ── Save ───────────────────────────────────────────────────────
# Remove Unassigned
keep = adata.obs['cell_type'] != 'Unassigned'
adata = adata[keep].copy()
print(f"\nAfter removing Unassigned: {adata.n_obs} cells, {adata.n_vars} genes, "
      f"{adata.obs['cell_type'].nunique()} cell types")

# Save processed reference with immune subtypes
adata.write(OUT_REF)
print(f"Saved: {OUT_REF}")

# ── Also update raw reference with new cell type labels ────────
print("\nUpdating raw reference with immune subtypes...")
adata_raw = sc.read_h5ad(SPATIAL_DIR / "sc_reference_raw.h5ad")
# Apply same cell type labels (aligned by index)
common_idx = adata_raw.obs_names.intersection(adata.obs_names)
adata_raw = adata_raw[common_idx].copy()
adata_common = adata[common_idx].copy()
adata_raw.obs['cell_type_original'] = adata_raw.obs['cell_type'].copy()
adata_raw.obs['cell_type'] = adata_common.obs['cell_type'].values

# Remove Unassigned
keep = adata_raw.obs['cell_type'] != 'Unassigned'
adata_raw = adata_raw[keep].copy()

raw_out = SPATIAL_DIR / "sc_reference_immune_raw.h5ad"
adata_raw.write(raw_out)
print(f"Saved: {raw_out}")
print(f"  {adata_raw.n_obs} cells, {adata_raw.n_vars} genes, {adata_raw.obs['cell_type'].nunique()} cell types")
for st in subtypes:
    n = (adata_raw.obs['cell_type'] == st).sum()
    print(f"  {st}: {n} cells")
print("Done.")
