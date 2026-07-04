"""
Sensitivity analysis: bootstrap resampling and permutation test
to validate DEG robustness (MI vs IR per immune subtype).

Approach:
1. Bootstrap resampling of cells within each sample → reassess DEG stability
2. Split-half validation → compare DEG overlap across random sample splits
3. Permutation test → null distribution of FDR under shuffled labels
4. Report gene-level stability scores

Uses the immune_counts.csv (793 cells) with condition labels for pseudobulk aggregation.
"""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import spearmanr, rankdata
import warnings
warnings.filterwarnings('ignore')

BASE = Path("D:/openclaw_workspace/figures_pub")
RESULTS = BASE / "results" / "revision"
RESULTS.mkdir(parents=True, exist_ok=True)

np.random.seed(42)

# ── Load data ──
print("Loading data...")
expr = pd.read_csv(BASE / "output" / "SCENIC" / "immune_counts.csv", index_col=0)
ann = pd.read_csv(BASE / "output" / "immune_subtype_annotations.csv")
ann = ann.set_index('cell_name').loc[expr.index]

print(f'  Expression: {expr.shape}')
print(f'  Subtypes: {ann["immune_subtype"].nunique()}')
print(f'  Samples: {ann["sample"].nunique()}')

# ═══════════════════════════════════════════════════════════════
# Step 1: Pseudobulk aggregation (MI vs IR per subtype)
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 1: Pseudobulk aggregation")
print("=" * 60)

# Only use IR and MI conditions (exclude Sham)
mask = ann['condition'].isin(['IR', 'MI'])
expr_sub = expr.loc[mask]
ann_sub = ann.loc[mask]
print(f'  IR+MI cells: {expr_sub.shape[0]}')

pseudobulk = {}
for subtype in sorted(ann_sub['immune_subtype'].unique()):
    st_mask = ann_sub['immune_subtype'] == subtype
    if st_mask.sum() < 20:
        continue
    st_cells = expr_sub.loc[st_mask]
    st_ann = ann_sub.loc[st_mask]

    # Aggregate by sample and condition
    pb = {}
    for sample in st_ann['sample'].unique():
        s_mask = st_ann['sample'] == sample
        if s_mask.sum() >= 2:
            pb[sample] = st_cells.loc[s_mask].sum(axis=0)

    pb_df = pd.DataFrame(pb).T
    pb_meta = pd.DataFrame({
        'sample': list(pb.keys()),
        'condition': [ann[ann['sample'] == s]['condition'].iloc[0] for s in pb.keys()]
    }, index=list(pb.keys()))

    pseudobulk[subtype] = {'counts': pb_df, 'meta': pb_meta}
    print(f'  {subtype}: {len(pb)} samples, {pb_df.shape[1]} genes')

# ═══════════════════════════════════════════════════════════════
# Step 2: Split-half validation
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 2: Split-half validation (DEG overlap across random splits)")
print("=" * 60)

N_SPLITS = 100
split_results = {}

for subtype, data in pseudobulk.items():
    counts = data['counts']
    meta = data['meta']

    mi_samples = meta[meta['condition'] == 'MI'].index.tolist()
    ir_samples = meta[meta['condition'] == 'IR'].index.tolist()

    if len(mi_samples) < 2 or len(ir_samples) < 2:
        print(f'  {subtype}: too few samples, skipping')
        continue

    overlaps = []
    for n in range(N_SPLITS):
        # Randomly split each condition group
        np.random.shuffle(mi_samples)
        np.random.shuffle(ir_samples)

        mi_half1 = mi_samples[:len(mi_samples)//2]
        mi_half2 = mi_samples[len(mi_samples)//2:]
        ir_half1 = ir_samples[:len(ir_samples)//2]
        ir_half2 = ir_samples[len(ir_samples)//2:]

        # Simple t-test for each half
        def run_ttest(counts_df, mi_idx, ir_idx):
            mi_vals = counts_df.loc[mi_idx].values
            ir_vals = counts_df.loc[ir_idx].values
            mi_mean = mi_vals.mean(axis=0)
            ir_mean = ir_vals.mean(axis=0)
            mi_var = mi_vals.var(axis=0, ddof=1)
            ir_var = ir_vals.var(axis=0, ddof=1)
            with np.errstate(divide='ignore', invalid='ignore'):
                t_stat = (mi_mean - ir_mean) / np.sqrt(
                    mi_var/max(len(mi_idx),1) + ir_var/max(len(ir_idx),1))
            logfc = mi_mean - ir_mean
            return logfc, t_stat

        logfc1, t1 = run_ttest(counts, mi_half1, ir_half1)
        logfc2, t2 = run_ttest(counts, mi_half2, ir_half2)

        # Top 100 DEGs per half (by abs(t))
        top1 = set(np.argsort(np.abs(t1))[-100:])
        top2 = set(np.argsort(np.abs(t2))[-100:])
        overlap = len(top1 & top2) / 100
        overlaps.append(overlap)

        # Rank correlation of logFC
        valid = ~(np.isnan(logfc1) | np.isnan(logfc2))
        if valid.sum() > 10:
            r, _ = spearmanr(logfc1[valid], logfc2[valid])
        else:
            r = np.nan

    mean_overlap = np.mean(overlaps)
    std_overlap = np.std(overlaps)
    split_results[subtype] = {
        'mean_overlap': mean_overlap,
        'std_overlap': std_overlap,
        'n_samples_MI': len(mi_samples),
        'n_samples_IR': len(ir_samples),
    }
    print(f'  {subtype}: overlap={mean_overlap:.3f}±{std_overlap:.3f} (MI={len(mi_samples)}, IR={len(ir_samples)})')

# ═══════════════════════════════════════════════════════════════
# Step 3: Bootstrap gene-level stability
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 3: Bootstrap gene-level stability")
print("=" * 60)

N_BOOTSTRAP = 500
stability_scores = {}

for subtype, data in pseudobulk.items():
    counts = data['counts']
    meta = data['meta']

    mi_samples = meta[meta['condition'] == 'MI'].index.tolist()
    ir_samples = meta[meta['condition'] == 'IR'].index.tolist()

    if len(mi_samples) < 3 or len(ir_samples) < 3:
        continue

    # Pre-compute logFC for reference
    mi_ref = counts.loc[mi_samples].values.mean(axis=0)
    ir_ref = counts.loc[ir_samples].values.mean(axis=0)
    logfc_ref = mi_ref - ir_ref

    # Bootstrap
    logfc_bootstrap = np.zeros((N_BOOTSTRAP, len(logfc_ref)))
    for b in range(N_BOOTSTRAP):
        mi_boot = np.random.choice(mi_samples, size=len(mi_samples), replace=True)
        ir_boot = np.random.choice(ir_samples, size=len(ir_samples), replace=True)
        mi_boot_mean = counts.loc[mi_boot].values.mean(axis=0)
        ir_boot_mean = counts.loc[ir_boot].values.mean(axis=0)
        logfc_bootstrap[b] = mi_boot_mean - ir_boot_mean

    # Gene stability: fraction of bootstraps where gene has same sign as reference
    same_sign = (np.sign(logfc_bootstrap) == np.sign(logfc_ref)).mean(axis=0)
    # Coefficient of variation of logFC across bootstraps
    cv = np.std(logfc_bootstrap, axis=0) / (np.abs(logfc_ref) + 1e-8)

    # Stability score: combine sign consistency and low CV
    stability = same_sign * (1 / (1 + cv))
    stability[np.isnan(stability)] = 0

    # Store top stable genes
    gene_names = counts.columns
    top_genes = gene_names[np.argsort(-stability)[:50]]

    stability_scores[subtype] = {
        'mean_sign_consistency': float(np.mean(same_sign)),
        'mean_cv': float(np.mean(cv[~np.isinf(cv)])),
        'top_stable_genes': top_genes.tolist(),
    }
    print(f'  {subtype}: sign consistency={np.mean(same_sign):.3f}, mean CV={np.mean(cv[~np.isinf(cv)]):.3f}')

# ═══════════════════════════════════════════════════════════════
# Step 4: Permutation test (null distribution)
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 4: Permutation null distribution of DE statistics")
print("=" * 60)

N_PERM = 1000
perm_results = {}

for subtype, data in pseudobulk.items():
    counts = data['counts']
    meta = data['meta']
    conditions = meta['condition'].values

    if len(conditions) < 4:
        continue

    # Compute observed statistics
    mi_mask = conditions == 'MI'
    ir_mask = conditions == 'IR'
    obs_mi = counts.values[mi_mask].mean(axis=0)
    obs_ir = counts.values[ir_mask].mean(axis=0)
    obs_logfc = obs_mi - obs_ir
    obs_max_abs = np.max(np.abs(obs_logfc))

    # Permutation
    perm_max = np.zeros(N_PERM)
    for p in range(N_PERM):
        perm_idx = np.random.permutation(len(conditions))
        perm_mi = counts.values[perm_idx[:mi_mask.sum()]].mean(axis=0)
        perm_ir = counts.values[perm_idx[mi_mask.sum():]].mean(axis=0)
        perm_max[p] = np.max(np.abs(perm_mi - perm_ir))

    # Empirical p-value: fraction of permutations with more extreme max|logFC|
    empirical_p = np.mean(perm_max >= obs_max_abs)

    perm_results[subtype] = {
        'observed_max_abs_logFC': float(obs_max_abs),
        'permutation_95pct': float(np.percentile(perm_max, 95)),
        'empirical_p': float(empirical_p),
        'n_permutations': N_PERM,
    }
    sig = 'p < 0.001' if empirical_p < 0.001 else f'p = {empirical_p:.3f}'
    print(f'  {subtype}: obs max|logFC|={obs_max_abs:.2f}, perm 95%={np.percentile(perm_max, 95):.2f}, {sig}')

# ═══════════════════════════════════════════════════════════════
# Step 5: Summary
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Step 5: Summary")
print("=" * 60)

# Compile results
rows = []
for subtype in split_results:
    row = {'subtype': subtype}
    row.update(split_results[subtype])
    row.update({f'bootstrap_{k}': v for k, v in stability_scores.get(subtype, {}).items()
                if k != 'top_stable_genes'})
    row.update({f'perm_{k}': v for k, v in perm_results.get(subtype, {}).items()
                if k != 'n_permutations'})
    rows.append(row)

summary_df = pd.DataFrame(rows)
summary_df.to_csv(RESULTS / 'sensitivity_analysis.csv', index=False)
print(f'Saved: {RESULTS / "sensitivity_analysis.csv"}')

print('\n=== Sensitivity Analysis Complete ===')
print(f'Split-half validation: {len(split_results)} subtypes')
print(f'Bootstrap stability: {len(stability_scores)} subtypes')
print(f'Permutation tests: {len(perm_results)} subtypes')

# Interpretation guidance
print('\nInterpretation:')
for _, row in summary_df.iterrows():
    st = row['subtype']
    overlap = row.get('mean_overlap', 0)
    perm_p = row.get('perm_empirical_p', 1)
    print(f'  {st}:')
    print(f'    Split-half overlap: {overlap:.2f} (higher = more robust DEGs)')
    print(f'    Permutation p: {perm_p:.4f} (lower = non-random DE signal)')
