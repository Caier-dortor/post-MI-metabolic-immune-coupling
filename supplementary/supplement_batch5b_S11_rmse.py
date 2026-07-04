"""
Fig S11: SPOTlight deconvolution quality — RMSE per region.
Computes reconstruction error without reading SPOTlight RDS:
  predicted = W × H^T
  RMSE = sqrt(mean((observed - predicted)^2))
where W = deconvolution proportions, H = per-cell-type mean expression.
"""
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

BASE = Path("D:/data/spatial")
FIG_DIR = Path("D:/openclaw_workspace/figures_pub/output/Fig6")
SUPP_DIR = Path("D:/openclaw_workspace/figures_pub/output/supplement")
SUPP_DIR.mkdir(parents=True, exist_ok=True)
SAMPLES = ["ACH002", "ACH005", "ACH007"]
REGION_LABELS = {"ACH002": "Remote", "ACH005": "Border", "ACH007": "Core"}

# ── 1. Load scRNA-seq reference, compute per-cell-type mean (H matrix) ──
print("Loading scRNA-seq reference...")
ref = sc.read_h5ad("D:/data/spatial/results/sc_reference_immune_raw.h5ad")
# raw counts → log-normalize like SPOTlight
sc.pp.normalize_total(ref, target_sum=1e4)
sc.pp.log1p(ref)
# Per-cell-type mean log-normalized expression
ctypes = ref.obs['cell_type'].cat.categories.tolist()
H = np.zeros((ref.n_vars, len(ctypes)))
for i, ct in enumerate(ctypes):
    mask = ref.obs['cell_type'] == ct
    H[:, i] = np.array(ref[mask].X.mean(axis=0)).flatten()
ref_genes = ref.var_names.tolist()
print(f"Reference: {ref.n_vars} genes, {len(ctypes)} cell types")
print(f"Cell types: {ctypes}")

# ── 2. Process each sample ──
all_rmse = []
for sample_id in SAMPLES:
    print(f"\n=== {sample_id} ({REGION_LABELS[sample_id]}) ===")

    # Load deconvolution proportions (W matrix: spots × celltypes)
    prop_csv = FIG_DIR / f"deconvolution_{sample_id}.csv"
    W_df = pd.read_csv(prop_csv, index_col=0)
    print(f"  Deconv: {W_df.shape[0]} spots × {W_df.shape[1]} types")

    # Load Visium counts
    visium_h5 = BASE / sample_id / sample_id / "outs" / "filtered_feature_bc_matrix.h5"
    if not visium_h5.exists():
        visium_h5 = BASE / sample_id / sample_id / "outs" / f"spatial_{sample_id}_filtered_feature_bc_matrix.h5"
    adata = sc.read_10x_h5(visium_h5)
    adata.var_names_make_unique()
    print(f"  Visium raw: {adata.n_vars} genes × {adata.n_obs} spots")

    # Normalize Visium same way
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # Align: common genes, align cell type order
    common_genes = list(set(ref_genes) & set(adata.var_names))
    print(f"  Common genes: {len(common_genes)}")

    # Subset and align
    ref_gene_idx = [ref_genes.index(g) for g in common_genes]
    adata_gene_idx = [list(adata.var_names).index(g) for g in common_genes]
    H_sub = H[ref_gene_idx, :]

    # Align cell types between reference and deconvolution
    # Deconvolution column order may differ from reference cell types
    common_ct = [ct for ct in ctypes if ct in W_df.columns]
    ct_idx = [ctypes.index(ct) for ct in common_ct]
    H_ct = H_sub[:, ct_idx]
    W_ct = W_df[common_ct].loc[adata.obs_names].values  # spots × celltypes
    X_sub = adata[:, adata_gene_idx].X.toarray()  # spots × genes

    # predicted = W × H^T  (spots × genes)
    predicted = W_ct @ H_ct.T

    # RMSE per spot
    rmse_per_spot = np.sqrt(np.mean((X_sub - predicted) ** 2, axis=1))

    print(f"  RMSE: mean={rmse_per_spot.mean():.4f}, median={np.median(rmse_per_spot):.4f}, "
          f"min={rmse_per_spot.min():.4f}, max={rmse_per_spot.max():.4f}")

    df_out = pd.DataFrame({
        'spot': adata.obs_names,
        'RMSE': rmse_per_spot,
        'region': REGION_LABELS[sample_id]
    })
    all_rmse.append(df_out)
    df_out.to_csv(SUPP_DIR / f"FigS11_RMSE_{sample_id}.csv", index=False)

# ── 3. Plot ──
rmse_all = pd.concat(all_rmse, ignore_index=True)
print(f"\nTotal spots: {len(rmse_all)}")
print(rmse_all.groupby('region')['RMSE'].describe())

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
fig.suptitle('Supplementary Figure S11 | SPOTlight Deconvolution Quality Assessment',
             x=0.01, ha='left', fontsize=11, fontweight='bold')

# Panel A: violin by region
region_order = ["Remote", "Border", "Core"]
colors = {"Remote": "#4DBBD5", "Border": "#E64B35", "Core": "#3C5488"}
positions = list(range(len(region_order)))
data_by_region = [rmse_all[rmse_all['region'] == r]['RMSE'].values for r in region_order]

vp = axes[0].violinplot(data_by_region, positions=positions, showmeans=True,
                         showmedians=True)
for i, region in enumerate(region_order):
    axes[0].scatter(np.random.normal(i, 0.04, size=len(data_by_region[i])),
                    data_by_region[i], alpha=0.15, s=2, color=colors[region])
axes[0].set_xticks(positions)
axes[0].set_xticklabels(region_order, fontsize=11)
axes[0].set_ylabel('RMSE (log-normalized)', fontsize=12)
axes[0].set_title('(a) SPOTlight Reconstruction Error by Region', fontweight='bold',
                  fontsize=9, loc='left')

# Panel B: RMSE vs immune content
immune_cols = ['Ccr2^hi Mono', 'Lyve1^hi Res. Mφ', 'Spp1^hi Inf. Mφ',
               'Scar-assoc. Mφ', 'Neutro/Mono', 'Proliferating', 'Macrophage', 'Neutrophil']
immune_fracs = []
for sample_id in SAMPLES:
    prop_csv = FIG_DIR / f"deconvolution_{sample_id}.csv"
    W_df = pd.read_csv(prop_csv, index_col=0)
    cols_present = [c for c in immune_cols if c in W_df.columns]
    immune_frac = W_df[cols_present].sum(axis=1)
    immune_fracs.append(immune_frac)
immune_all = pd.concat(immune_fracs)

axes[1].scatter(immune_all, rmse_all['RMSE'], alpha=0.2, s=3, c='#3C5488')
axes[1].set_xlabel('Immune fraction (SPOTlight)', fontsize=12)
axes[1].set_ylabel('RMSE', fontsize=12)
axes[1].set_title('(b) RMSE vs Immune Content', fontweight='bold', fontsize=9, loc='left')

# Expand axis limits 5% to prevent data from touching edges
x_vals = immune_all.values
y_vals = rmse_all['RMSE'].values
mask = ~(np.isnan(x_vals) | np.isnan(y_vals))
x_range = x_vals[mask].max() - x_vals[mask].min()
y_range = y_vals[mask].max() - y_vals[mask].min()
axes[1].set_xlim(x_vals[mask].min() - 0.05 * x_range,
                 x_vals[mask].max() + 0.05 * x_range)
axes[1].set_ylim(y_vals[mask].min() - 0.05 * y_range,
                 y_vals[mask].max() + 0.05 * y_range)

# Correlation — inset from right edge (at 85% not 95%)
r = np.corrcoef(x_vals[mask], y_vals[mask])[0, 1]
axes[1].text(0.85, 0.92, f'r = {r:.3f}', transform=axes[1].transAxes,
             ha='right', va='top', fontsize=10, bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

# All 4 spines visible, outward ticks left/bottom
for ax in axes:
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.8)
    ax.tick_params(direction='out', top=False, right=False, length=3, width=0.7)

fig.tight_layout(rect=[0.02, 0.02, 0.98, 0.94])
for fmt in ['pdf', 'png']:
    fig.savefig(SUPP_DIR / f'FigS11_SPOTlight_RMSE.{fmt}', dpi=300)
plt.close()
print("\nFig S11 saved.")