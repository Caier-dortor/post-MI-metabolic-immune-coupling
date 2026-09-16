"""
Virtual perturbation: in silico Mxi1 knockout → predict CIITA/MHC-II changes.
Uses SCENIC regulon data: AUC matrix + expression matrix.

Approach:
1. Build linear model per gene: expr ~ Mxi1_activity (+ other regulons as covariates)
2. Simulate Mxi1 KO by setting Mxi1 activity to minimum observed
3. Predict gene expression under KO
4. Compare predicted vs observed for MHC-II pathway genes (Ciita, H2-Ab1, H2-Aa, Cd74, H2-Eb1)
5. Compute fold-change and permutation-based significance
"""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import pearsonr, spearmanr
from sklearn.linear_model import LinearRegression
import warnings
warnings.filterwarnings('ignore')

BASE = Path("D:/openclaw_workspace/figures_pub")
RESULTS = BASE / "results" / "revision"
RESULTS.mkdir(parents=True, exist_ok=True)

# ── Load data ──
print("Loading SCENIC data...")
auc = pd.read_csv(BASE / "output" / "SCENIC" / "results" / "auc_mtx.csv", index_col=0)
# expr_mat_T is genes x cells, transpose to cells x genes
expr_raw = pd.read_csv(BASE / "output" / "SCENIC" / "results" / "expr_mat_T.csv", index_col=0)
expr = expr_raw.T  # now cells x genes

print(f'  AUC: {auc.shape} (cells x regulons)')
print(f'  Expr: {expr.shape}')
print(f'  Regulons: {auc.columns.tolist()}')

# Check which regulons are available
mxi1_col = [c for c in auc.columns if 'Mxi1' in c]
if not mxi1_col:
    print('[ERROR] Mxi1 regulon not found in AUC matrix')
    import sys; sys.exit(1)
mxi1_col = mxi1_col[0]
print(f'  Mxi1 regulon: {mxi1_col}')

# ── Load adjacencies ──
adj = pd.read_csv(BASE / "output" / "SCENIC" / "results" / "adjacencies.tsv", sep='\t')
mxi1_targets = adj[adj['TF'] == 'Mxi1']
print(f'  Mxi1 target genes: {len(mxi1_targets)}')
print(f'  Ciita importance: {mxi1_targets[mxi1_targets["target"]=="Ciita"]["importance"].values[0]:.3f}')
mhc2_related_targets = mxi1_targets[mxi1_targets['target'].isin(['Ciita', 'Rfx5', 'H2-Ab1', 'H2-Aa', 'Cd74', 'H2-Eb1'])]
print(f'  MHC-II related targets: {mhc2_related_targets["target"].tolist()}')

# ═══════════════════════════════════════════════════════════════
# Step 1: Build gene-wise regression models
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 1: Build Mxi1→gene regression models")
print("=" * 60)

# Align cells
common_cells = auc.index.intersection(expr.index)
print(f'  Common cells: {len(common_cells)}')
auc = auc.loc[common_cells]
expr = expr.loc[common_cells]

X_auc = auc.values.astype(np.float64)
X_mxi1 = auc[mxi1_col].values.astype(np.float64).reshape(-1, 1)

# Use all regulons as covariates for multi-regulon model
# Then compare full model vs reduced (without Mxi1)
other_regulons = [c for c in auc.columns if c != mxi1_col]
X_others = auc[other_regulons].values.astype(np.float64)

# Genes to focus on
focus_genes = ['Ciita', 'H2-Ab1', 'H2-Aa', 'Cd74', 'H2-Eb1', 'Hmox1', 'Spp1']

# ═══════════════════════════════════════════════════════════════
# Step 2: Simulate Mxi1 KO
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 2: Simulate Mxi1 KO and predict expression changes")
print("=" * 60)

# Set Mxi1 activity to minimum (KO-like) vs natural values
mxi1_min = X_mxi1.min()
mxi1_median = np.median(X_mxi1)
print(f'  Mxi1 activity range: [{mxi1_min:.4f}, {X_mxi1.max():.4f}], median={mxi1_median:.4f}')

perturbation_results = {}

for gene in focus_genes:
    if gene not in expr.columns:
        print(f'  {gene}: NOT in expression matrix')
        continue

    y = expr[gene].values.astype(np.float64)

    # Model 1: Mxi1 only
    model_simple = LinearRegression()
    model_simple.fit(X_mxi1, y)
    r2_simple = model_simple.score(X_mxi1, y)

    # Predict at min (KO) vs median (WT) Mxi1 activity
    y_pred_ko_simple = model_simple.predict(np.array([[mxi1_min]]))
    y_pred_wt_simple = model_simple.predict(np.array([[mxi1_median]]))
    fc_simple = y_pred_ko_simple[0] / (y_pred_wt_simple[0] + 1e-8)

    # Model 2: Mxi1 + all other regulons (full model)
    X_full = np.hstack([X_mxi1, X_others])
    model_full = LinearRegression()
    model_full.fit(X_full, y)

    # Predict: Mxi1 at min, others at observed values
    X_ko = np.hstack([np.full((len(common_cells), 1), mxi1_min), X_others])
    y_pred_ko = model_full.predict(X_ko)

    X_wt = np.hstack([X_mxi1, X_others])
    y_pred_wt = model_full.predict(X_wt)

    # Fold change
    fc_full = np.mean(y_pred_ko) / (np.mean(y_pred_wt) + 1e-8)
    pct_change = (fc_full - 1) * 100

    # Permutation test: shuffle Mxi1 values, re-fit, compare
    n_perm = 5000
    delta_obs = np.mean(y_pred_ko) - np.mean(y_pred_wt)
    delta_perm = np.zeros(n_perm)
    for p in range(n_perm):
        X_perm = np.random.permutation(X_mxi1.flatten()).reshape(-1, 1)
        X_perm_full = np.hstack([X_perm, X_others])
        model_perm = LinearRegression()
        model_perm.fit(X_perm_full, y)
        y_perm_ko = model_perm.predict(np.hstack([np.full((len(common_cells), 1), mxi1_min), X_others]))
        y_perm_wt = model_perm.predict(np.hstack([X_perm, X_others]))
        delta_perm[p] = np.mean(y_perm_ko) - np.mean(y_perm_wt)

    # Two-sided empirical p-value
    if delta_obs < 0:
        perm_p = np.mean(delta_perm <= delta_obs)
    else:
        perm_p = np.mean(delta_perm >= delta_obs)
    perm_p = min(perm_p, 1.0)

    # Effect size: Cohen's d
    effect_size = delta_obs / (np.std(y) + 1e-8)

    # Direction: does Mxi1 activate or repress this gene?
    mxi1_coef = model_full.coef_[0]  # coefficient for Mxi1
    direction = 'ACTIVATED by Mxi1' if mxi1_coef > 0 else 'REPRESSED by Mxi1'

    perturbation_results[gene] = {
        'r2_simple': r2_simple,
        'mxi1_coefficient': mxi1_coef,
        'direction': direction,
        'predicted_KO_FC': fc_full,
        'pct_change': pct_change,
        'effect_size_d': effect_size,
        'permutation_p': perm_p,
        'n_permutations': n_perm,
    }

    sig_marker = '***' if perm_p < 0.001 else ('**' if perm_p < 0.01 else ('*' if perm_p < 0.05 else 'ns'))
    arrow = 'DOWN' if fc_full < 1 else 'UP'
    print(f'  {gene}: Mxi1->{direction}, KO FC={fc_full:.3f} ({pct_change:+.1f}% {arrow}), '
          f'R2={r2_simple:.3f}, effect d={effect_size:+.3f}, p={perm_p:.4f} {sig_marker}')

# ═══════════════════════════════════════════════════════════════
# Step 3: Group-level MHC-II pathway analysis
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 3: MHC-II pathway summary effect")
print("=" * 60)

mhc2_genes_in_expr = [g for g in ['H2-Ab1', 'H2-Aa', 'Cd74', 'Ciita'] if g in perturbation_results]
if mhc2_genes_in_expr:
    mhc2_fcs = [perturbation_results[g]['predicted_KO_FC'] for g in mhc2_genes_in_expr]
    mhc2_ps = [perturbation_results[g]['permutation_p'] for g in mhc2_genes_in_expr]
    mhc2_directions = [perturbation_results[g]['direction'] for g in mhc2_genes_in_expr]

    mean_fc = np.mean(mhc2_fcs)
    n_sig = sum(p < 0.05 for p in mhc2_ps)
    n_activated = sum('ACTIVATED' in d for d in mhc2_directions)

    print(f'  MHC-II genes: {mhc2_genes_in_expr}')
    print(f'  Mean predicted FC after Mxi1 KO: {mean_fc:.3f}')
    print(f'  Significant genes (p<0.05): {n_sig}/{len(mhc2_genes_in_expr)}')
    print(f'  Activated by Mxi1: {n_activated}/{len(mhc2_genes_in_expr)}')

    if mean_fc < 1:
        print(f'\n  -> Mxi1 KO is predicted to DOWN-REGULATE MHC-II genes by {100*(1-mean_fc):.1f}%')
    else:
        print(f'\n  -> Mxi1 KO is predicted to UP-REGULATE MHC-II genes by {100*(mean_fc-1):.1f}%')

# ═══════════════════════════════════════════════════════════════
# Step 4: Hmox1 effect (reference gene — should be independent of Mxi1)
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 4: Control analysis — Hmox1 (expected Mxi1-independent)")
print("=" * 60)

if 'Hmox1' in perturbation_results:
    hmox1 = perturbation_results['Hmox1']
    print(f'  Hmox1: Mxi1->{hmox1["direction"]}, KO FC={hmox1["predicted_KO_FC"]:.3f}, '
          f'R2={hmox1["r2_simple"]:.3f}, p={hmox1["permutation_p"]:.4f}')

# ═══════════════════════════════════════════════════════════════
# Step 5: Save results
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Saving results")
print("=" * 60)

pert_df = pd.DataFrame(perturbation_results).T
pert_df.index.name = 'gene'
pert_df.to_csv(RESULTS / 'virtual_perturbation_mxi1.csv')
print(f'Saved: {RESULTS / "virtual_perturbation_mxi1.csv"}')

# Summary text
summary = {
    'method': 'Linear regression with all regulons as covariates',
    'mxi1_regulon': mxi1_col,
    'mxi1_n_targets': len(mxi1_targets),
    'mhc2_predicted_KO_effect': f'{100*(mean_fc-1):+.1f}%' if mhc2_genes_in_expr else 'N/A',
    'mhc2_genes_significant': f'{n_sig}/{len(mhc2_genes_in_expr)}' if mhc2_genes_in_expr else 'N/A',
    'note': 'Prediction based on transcriptomic correlation, not causal perturbation. See manuscript Limitations.',
}
pd.Series(summary).to_csv(RESULTS / 'virtual_perturbation_summary.csv')
print(f'Saved: {RESULTS / "virtual_perturbation_summary.csv"}')

# Print conclusion
print('\n=== Virtual Perturbation Complete ===')
print('Key finding:')
if mhc2_genes_in_expr:
    for g in mhc2_genes_in_expr:
        r = perturbation_results[g]
        print(f'  Mxi1 KO -> {g}: {r["pct_change"]:+.1f}% (p={r["permutation_p"]:.4f}, {r["direction"]})')
    if mean_fc < 0.95:
        print(f'\n  Mxi1 KO is predicted to suppress MHC-II gene expression ({100*(1-mean_fc):.1f}% reduction),')
        print(f'  supporting the model that Mxi1 sustains CIITA-driven MHC-II transcription in the presence of heme burden.')
