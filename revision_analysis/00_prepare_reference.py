"""
Prepare reference AnnData from original GSE146285 immune cells.
Export expression matrix + subtype labels for label transfer to GSE214611.
"""
import numpy as np
import pandas as pd
import scanpy as sc
from pathlib import Path

BASE = Path("D:/openclaw_workspace/figures_pub")
OUTPUT_DIR = BASE / "output"
RESULTS = BASE / "results" / "revision"
RESULTS.mkdir(parents=True, exist_ok=True)

# ── Load expression matrix ──
print("Loading expression matrix...")
expr = pd.read_csv(OUTPUT_DIR / "SCENIC" / "immune_counts.csv", index_col=0)
print(f'  Expression: {expr.shape[0]} cells x {expr.shape[1]} genes')

# ── Load annotations ──
print("Loading annotations...")
ann = pd.read_csv(OUTPUT_DIR / "immune_subtype_annotations.csv")
print(f'  Annotations: {ann.shape[0]} cells')
print(f'  Subtypes: {ann["immune_subtype"].value_counts().to_dict()}')

# Align annotations to expression matrix
ann = ann.set_index('cell_name')
common_cells = expr.index.intersection(ann.index)
print(f'  Common cells: {len(common_cells)}')

expr = expr.loc[common_cells]
ann = ann.loc[common_cells]

# ── Load AUC matrix ──
auc = pd.read_csv(OUTPUT_DIR / "SCENIC" / "results" / "auc_mtx.csv", index_col=0)
auc.index = auc.index.astype(str)
common_auc = auc.index.intersection(expr.index)
print(f'  AUC: {auc.shape}, common: {len(common_auc)}')

# ── Create AnnData ──
print("\nCreating reference AnnData...")
adata_ref = sc.AnnData(
    X=expr.values.astype(np.float32),
    obs=ann.copy(),
    var=pd.DataFrame(index=expr.columns)
)
adata_ref.obs_names = expr.index.tolist()
adata_ref.var_names = expr.columns.tolist()

# Add AUC data to obsm
if len(common_auc) > 0:
    auc_aligned = auc.loc[common_auc]
    adata_ref.obsm['X_auc'] = auc_aligned.values

print(f'  Reference: {adata_ref.n_obs} cells x {adata_ref.n_vars} genes')
print(f'  obs columns: {adata_ref.obs.columns.tolist()}')

# ── Normalize and log-transform ──
print("\nNormalizing...")
sc.pp.normalize_total(adata_ref, target_sum=1e4)
sc.pp.log1p(adata_ref)

# ── Compute validation metrics to mirror in GSE214611 ──
print("\nComputing validation metrics...")

# CM score (cardiomyocyte gene carriage)
cm_genes = ['Myh6', 'Myh7', 'Ttn', 'Tnni3', 'Tnnt2', 'Actc1', 'Myl2', 'Myl3',
            'Ckm', 'Des', 'Myl7', 'Tnni1', 'Atp2a2', 'Ryr2', 'Casq2', 'Nppa', 'Nppb']
cm_present = [g for g in cm_genes if g in adata_ref.var_names]
if cm_present:
    sc.tl.score_genes(adata_ref, gene_list=cm_present, score_name='CM_score')
    print(f'  CM score: {len(cm_present)}/{len(cm_genes)} genes')

# MHC-II score
mhc2_genes = ['H2-Ab1', 'H2-Aa', 'H2-Eb1', 'H2-Ea', 'Cd74', 'Ciita']
mhc2_present = [g for g in mhc2_genes if g in adata_ref.var_names]
if mhc2_present:
    sc.tl.score_genes(adata_ref, gene_list=mhc2_present, score_name='MHC2_score')
    print(f'  MHC-II score: {len(mhc2_present)}/{len(mhc2_genes)} genes')

# Hmox1 expression
if 'Hmox1' in adata_ref.var_names:
    adata_ref.obs['Hmox1_expr'] = adata_ref[:, 'Hmox1'].X.toarray().flatten()

# ── Per-subtype Spearman correlation ──
from scipy.stats import spearmanr
print("\n--- Original GSE146285: CM_score ~ MHC2_score per subtype ---")
original_coupling = {}
for subtype in sorted(adata_ref.obs['immune_subtype'].unique()):
    mask = adata_ref.obs['immune_subtype'] == subtype
    if mask.sum() >= 5:
        r, p = spearmanr(
            adata_ref.obs.loc[mask, 'CM_score'],
            adata_ref.obs.loc[mask, 'MHC2_score']
        )
        direction = 'POSITIVE (coupled)' if r > 0.1 else ('NEGATIVE (decoupled)' if r < -0.1 else 'NEUTRAL')
        original_coupling[subtype] = {'rho': r, 'p': p, 'n': mask.sum()}
        print(f'  {subtype:<25s} n={mask.sum():>4d}  ρ={r:+.3f}  p={p:.2e}  [{direction}]')

# ── Export subtype marker genes ──
print("\nExporting subtype marker genes...")
marker_genes = {}
for subtype in sorted(adata_ref.obs['immune_subtype'].unique()):
    mask = adata_ref.obs['immune_subtype'] == subtype
    if mask.sum() >= 10:
        sc.tl.rank_genes_groups(adata_ref, groupby='immune_subtype', groups=[subtype],
                               reference='rest', method='wilcoxon', n_genes=30, key_added=f'rank_{subtype[:15]}')
        result = adata_ref.uns.get(f'rank_{subtype[:15]}', {})
        if 'names' in result:
            top_genes = result['names'].tolist()[:30] if hasattr(result['names'], 'tolist') else list(result['names'][:30])
        else:
            # Fallback: use known markers
            top_genes = []
        marker_genes[subtype] = top_genes
        print(f'  {subtype}: {len(top_genes)} markers')

# Save reference data
adata_ref.write(RESULTS / 'reference_immune.h5ad', compression='gzip')
print(f'\nSaved: {RESULTS / "reference_immune.h5ad"}')

# Save coupling results for comparison
pd.DataFrame(original_coupling).T.to_csv(RESULTS / 'original_coupling.csv')
print(f'Saved: {RESULTS / "original_coupling.csv"}')

# Save marker genes
marker_df = pd.DataFrame({k: pd.Series(v) for k, v in marker_genes.items()})
marker_df.to_csv(RESULTS / 'reference_markers.csv', index=False)
print(f'Saved: {RESULTS / "reference_markers.csv"}')

print("\nReference preparation complete!")
