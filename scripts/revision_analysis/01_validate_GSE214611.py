"""
External validation: GSE214611 (10x Genomics mouse MI, Calcagno et al. 2022).
Memory-safe: per-sample processing, never concatenates full expression matrices.

Strategy:
- Extract & process one 10x sample at a time
- Load ALL genes (sparse), QC, normalize, compute scores
- Keep only obs (metadata + scores), discard full expression
- Concatenate obs across samples for final correlation
"""
import sys, tarfile, gc, warnings, shutil
import numpy as np
import pandas as pd
import scanpy as sc
from pathlib import Path
from scipy.stats import spearmanr
warnings.filterwarnings('ignore')
sc.settings.verbosity = 1

BASE = Path("D:/openclaw_workspace/figures_pub")
DATA = BASE / "data" / "GSE214611"
RESULTS = BASE / "results" / "revision"
RESULTS.mkdir(parents=True, exist_ok=True)
TAR_PATH = BASE / "data" / "GSE214611_RAW.tar"

if not TAR_PATH.exists():
    print(f"[ERROR] Data not found at {TAR_PATH}")
    sys.exit(1)

SAMPLE_GROUPS = {
    'snd0': 'Sham', 'snd1': 'MI_d1', 'snd3': 'MI_d3', 'snd7': 'MI_d7',
}

# ── Define marker gene sets ──
IMMUNE_PAN = {
    'Macrophage': ['Csf1r', 'Adgre1', 'Cd68', 'Itgam', 'Fcgr1', 'C1qa', 'C1qb', 'C1qc', 'Aif1'],
    'Monocyte': ['Ly6c2', 'Ccr2', 'Cx3cr1', 'Plac8', 'F13a1'],
    'T_cell': ['Cd3d', 'Cd3e', 'Cd3g', 'Cd8a', 'Cd4'],
    'B_cell': ['Cd19', 'Cd79a', 'Ms4a1', 'Cd79b'],
    'Neutrophil': ['S100a8', 'S100a9', 'Csf3r', 'Retnlg'],
}
CM_GENES = ['Myh6', 'Myh7', 'Ttn', 'Tnni3', 'Tnnt2', 'Actc1', 'Myl2', 'Myl3',
            'Ckm', 'Des', 'Myl7', 'Tnni1', 'Atp2a2', 'Ryr2', 'Casq2', 'Nppa', 'Nppb',
            'Mybpc3', 'Tpm1', 'Actn2', 'Fhl2']
MHC2_GENES = ['H2-Ab1', 'H2-Aa', 'H2-Eb1', 'H2-Ea', 'Cd74', 'Ciita']

# Load subtype markers from original analysis
markers_df = pd.read_csv(BASE / "output" / "immune_subtype_markers.csv")
subtypes = markers_df['cluster'].unique().tolist()
SUBTYPE_MARKERS = {}
for st in subtypes:
    genes = markers_df[markers_df['cluster'] == st].nlargest(20, 'avg_log2FC')['gene'].tolist()
    SUBTYPE_MARKERS[st] = genes

# ── Step 1: List scRNA-seq samples in tar ──
print("=" * 60)
print("Step 1: Inventory of scRNA-seq samples")
print("=" * 60)

sample_members = {}
with tarfile.open(TAR_PATH, 'r') as tar:
    for member in tar.getmembers():
        name = member.name.split('/')[-1]
        if not name.endswith('.tar.gz'):
            continue
        parts = name.replace('.tar.gz', '').split('_')
        # parts: ['GSM6613059', 'snd0', '1'] or ['GSM6613077', 'V', 'ISO', 'd3']
        if len(parts) < 2:
            continue
        sample_type = parts[1]
        if sample_type.startswith('V') or ('sn' in sample_type and 'hr' in sample_type):
            continue
        if sample_type not in SAMPLE_GROUPS:
            continue
        if sample_type not in sample_members:
            sample_members[sample_type] = []
        sample_members[sample_type].append(member)

print(f"scRNA-seq samples: {list(sample_members.keys())}")
total_tars = sum(len(v) for v in sample_members.values())
print(f"Total inner tars to process: {total_tars}")

# ── Setup temp directories ──
EXTRACT_DIR = DATA / "extracted"
TEMP_SAMPLE = DATA / "temp_10x"

def clean_temp():
    for d in [EXTRACT_DIR, TEMP_SAMPLE]:
        if d.exists():
            shutil.rmtree(d, ignore_errors=True)

clean_temp()
EXTRACT_DIR.mkdir(exist_ok=True)
TEMP_SAMPLE.mkdir(exist_ok=True)

# ── Step 2: Per-sample processing ──
print("\n" + "=" * 60)
print("Step 2: Per-sample processing (load -> QC -> score -> discard)")
print("=" * 60)

all_obs_parts = []

for sample_type, members in sorted(sample_members.items()):
    condition = SAMPLE_GROUPS.get(sample_type, 'Unknown')
    print(f"\n--- {sample_type} ({condition}): {len(members)} files ---")

    # Extract all inner tars for this sample type
    inner_paths = []
    for member in members:
        tarfile.open(TAR_PATH, 'r').extract(member, EXTRACT_DIR)
        inner_paths.append(EXTRACT_DIR / member.name.split('/')[-1])

    # Process each inner tar individually
    for idx, inner_path in enumerate(inner_paths):
        print(f"  [{idx+1}/{len(inner_paths)}] {inner_path.name}...", end=" ", flush=True)
        try:
            with tarfile.open(inner_path, 'r') as inner:
                # Clean and extract
                if TEMP_SAMPLE.exists():
                    shutil.rmtree(TEMP_SAMPLE)
                TEMP_SAMPLE.mkdir(exist_ok=True)
                inner.extractall(TEMP_SAMPLE)

                # Find the subdirectory containing the 10x files
                mtx_path = list(TEMP_SAMPLE.glob('**/matrix.mtx.gz'))
                if not mtx_path:
                    print("SKIP (no matrix.mtx.gz)")
                    continue
                mtx_dir = mtx_path[0].parent

                # Some inner tars use different names for features (genes.tsv.gz, features.tsv, etc.)
                # scanpy expects features.tsv.gz or genes.tsv.gz — handle edge cases
                has_features = (mtx_dir / 'features.tsv.gz').exists() or (mtx_dir / 'features.tsv').exists()
                has_genes = (mtx_dir / 'genes.tsv.gz').exists() or (mtx_dir / 'genes.tsv').exists()
                if not has_features and not has_genes:
                    print("SKIP (no features/genes file)")
                    continue

            # Load
            adata = sc.read_10x_mtx(mtx_dir, var_names='gene_symbols', cache=False)
            if adata.n_obs < 50:
                print(f"SKIP ({adata.n_obs} cells)")
                del adata; gc.collect(); continue

            # QC (manual mt fraction — avoids scanpy qc_vars API issues)
            mt_mask = adata.var_names.str.startswith('mt-')
            if mt_mask.sum() > 0:
                from scipy.sparse import issparse
                if issparse(adata.X):
                    total_counts = adata.X.sum(axis=1).A1
                    mt_counts = adata.X[:, mt_mask].sum(axis=1).A1
                else:
                    total_counts = adata.X.sum(axis=1)
                    mt_counts = adata.X[:, mt_mask].sum(axis=1)
                adata.obs['pct_counts_mt'] = (mt_counts / (total_counts + 1)) * 100
                adata = adata[adata.obs['pct_counts_mt'] < 25, :].copy()
            sc.pp.filter_cells(adata, min_genes=200)
            sc.pp.filter_genes(adata, min_cells=3)
            if adata.n_obs < 30:
                print(f"SKIP (QC left {adata.n_obs} cells)")
                del adata; gc.collect(); continue

            # Normalize
            sc.pp.normalize_total(adata, target_sum=1e4)
            sc.pp.log1p(adata)

            # Score immune types
            for ct, genes in IMMUNE_PAN.items():
                g = [x for x in genes if x in adata.var_names]
                if g:
                    sc.tl.score_genes(adata, gene_list=g, score_name=f'score_{ct}')

            # Score macrophage subtypes
            for st, genes in SUBTYPE_MARKERS.items():
                g = [x for x in genes if x in adata.var_names]
                if len(g) >= 3:
                    sname = f'sub_{st[:18].replace(" ","_").replace("^","").replace(".","")}'
                    sc.tl.score_genes(adata, gene_list=g, score_name=sname)

            # CM score + MHC-II score
            cm_found = [x for x in CM_GENES if x in adata.var_names]
            if cm_found:
                sc.tl.score_genes(adata, gene_list=cm_found, score_name='CM_score')
            mhc2_found = [x for x in MHC2_GENES if x in adata.var_names]
            if mhc2_found:
                sc.tl.score_genes(adata, gene_list=mhc2_found, score_name='MHC2_score')

            # Extract individual gene expression
            for gene in ['Hmox1', 'Spp1']:
                if gene in adata.var_names:
                    adata.obs[f'{gene}_expr'] = adata[:, gene].X.toarray().flatten()

            # Keep only obs (metadata + scores) — discard full expression!
            obs_part = adata.obs.copy()
            obs_part['sample_type'] = sample_type
            obs_part['condition'] = condition
            obs_part.index = [f"{sample_type}_{idx}_{i}" for i in range(adata.n_obs)]
            all_obs_parts.append(obs_part)

            print(f"OK ({adata.n_obs} cells)")
            del adata, obs_part; gc.collect()

        except Exception as e:
            print(f"ERROR: {e}")
            gc.collect()

    # Clean up inner tars to save disk
    for p in inner_paths:
        p.unlink(missing_ok=True)

if not all_obs_parts:
    print("[ERROR] No cells loaded!")
    sys.exit(1)

# ── Step 3: Combine obs only (lightweight) ──
print("\n" + "=" * 60)
print("Step 3: Combining observations (metadata + scores only)")
print("=" * 60)

obs_all = pd.concat(all_obs_parts, axis=0)
print(f"Combined: {obs_all.shape[0]} cells, {obs_all.shape[1]} columns")
print(f"Columns: {obs_all.columns.tolist()}")

# Clean up
clean_temp()
del all_obs_parts; gc.collect()

# ── Step 4: Immune cell filtering ──
print("\n" + "=" * 60)
print("Step 4: Immune cell identification")
print("=" * 60)

immune_cols = [c for c in obs_all.columns if c.startswith('score_') and
               any(ct in c for ct in ['Macrophage', 'Monocyte', 'T_cell', 'B_cell', 'Neutrophil'])]
if immune_cols:
    obs_all['max_immune'] = obs_all[immune_cols].max(axis=1)
    obs_immune = obs_all[obs_all['max_immune'] > 0.05].copy()
    print(f"Immune cells: {obs_immune.shape[0]} / {obs_all.shape[0]}")
else:
    obs_immune = obs_all.copy()

# ── Step 5: Macrophage subtype assignment ──
print("\n" + "=" * 60)
print("Step 5: Macrophage subtype assignment")
print("=" * 60)

sub_cols = [c for c in obs_immune.columns if c.startswith('sub_')]
print(f"Subtype score columns: {sub_cols}")

# Map score columns to subtype names
col_to_st = {}
for col in sub_cols:
    for st in subtypes:
        st_safe = st[:18].replace(' ', '_').replace('^', '').replace('.', '')
        if st_safe == col.replace('sub_', ''):
            col_to_st[col] = st
            break

if len(sub_cols) >= 2:
    obs_immune['predicted_subtype'] = 'Unknown'
    score_arr = obs_immune[sub_cols].values
    for i in range(obs_immune.shape[0]):
        row = score_arr[i]
        order = np.argsort(row)
        if len(order) >= 2 and (row[order[-1]] - row[order[-2]]) < 0.03:
            continue
        best_col = sub_cols[order[-1]]
        obs_immune.iloc[i, obs_immune.columns.get_loc('predicted_subtype')] = col_to_st.get(best_col, best_col)

    valid = obs_immune['predicted_subtype'] != 'Unknown'
    print(f"\nSubtype distribution:")
    print(obs_immune.loc[valid, 'predicted_subtype'].value_counts())

# ── Step 6: Spearman correlation per subtype ──
print("\n" + "=" * 60)
print("Step 6: CM_score ~ MHC2_score Spearman correlation per subtype")
print("=" * 60)

validation_coupling = {}
if 'CM_score' in obs_immune.columns and 'MHC2_score' in obs_immune.columns:
    for st in sorted(obs_immune['predicted_subtype'].unique()):
        if st in ('Unknown', 'Ambiguous'):
            continue
        mask = obs_immune['predicted_subtype'] == st
        if mask.sum() < 10:
            continue
        r, p = spearmanr(obs_immune.loc[mask, 'CM_score'], obs_immune.loc[mask, 'MHC2_score'])
        validation_coupling[st] = {'rho': r, 'p': p, 'n': int(mask.sum())}
        direction = 'POSITIVE (coupled)' if r > 0.1 else ('NEGATIVE' if r < -0.1 else 'NEUTRAL')
        sig = '***' if p < 0.001 else ('**' if p < 0.01 else ('*' if p < 0.05 else 'ns'))
        print(f"  {st:<30s} n={mask.sum():>5d}  rho={r:+.3f} {sig}  p={p:.2e}  [{direction}]")

# ── Step 7: Cross-study comparison ──
print("\n" + "=" * 60)
print("Step 7: Cross-study comparison (GSE146285 vs GSE214611)")
print("=" * 60)

original_file = RESULTS / "original_coupling.csv"
if original_file.exists():
    original = pd.read_csv(original_file, index_col=0)
    print(f"\n{'Subtype':<25s} {'GSE146285':>12s} {'GSE214611':>12s} {'Concordance':>15s}")
    print('-' * 70)
    n_concordant = 0
    n_total = 0
    for orig_st, orig_row in original.iterrows():
        orig_rho = orig_row['rho']
        matched = False
        for val_st, val_row in validation_coupling.items():
            if any(kw in val_st for kw in orig_st.split()[:2]):
                val_rho = val_row['rho']
                conc = 'CONCORDANT' if (orig_rho * val_rho) > 0 else 'DISCORDANT'
                if conc == 'CONCORDANT':
                    n_concordant += 1
                n_total += 1
                print(f"  {orig_st:<25s} {orig_rho:+11.3f} {val_rho:+11.3f} {conc:>15s}")
                matched = True
                break
        if not matched:
            print(f"  {orig_st:<25s} {orig_rho:+11.3f} {'N/A':>12s} {'NOT MATCHED':>15s}")
    if n_total > 0:
        print(f"\n  Concordance: {n_concordant}/{n_total} subtypes")

# ── Step 8: Save ──
print("\n" + "=" * 60)
print("Saving results")
print("=" * 60)

obs_immune.to_csv(RESULTS / 'gse214611_immune_obs.csv')
pd.DataFrame(validation_coupling).T.to_csv(RESULTS / 'gse214611_coupling.csv')

summary = {
    'validation_dataset': 'GSE214611 (Calcagno et al. 2022)',
    'technology': '10x Genomics (vs SORT-seq in GSE146285)',
    'n_total_cells': int(obs_all.shape[0]),
    'n_immune_cells': int(obs_immune.shape[0]),
    'n_matched_subtypes': len(validation_coupling),
}
pd.Series(summary).to_csv(RESULTS / 'gse214611_summary.csv')
print(f"\nSummary: {summary}")
print("\n=== External Validation Complete ===")
