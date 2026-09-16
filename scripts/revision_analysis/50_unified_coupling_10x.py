"""
Unified coupling recompute v1.0 — GSE214611 (10x)
Authoritative pipeline decision (2026-09-06):
- Gene sets = manuscript Methods version (CM 20 genes, MHC-II 10 genes)
- Scoring = scanpy.tl.score_genes (seed=0, ctrl_size=50, n_bins=25) — single fixed method
- Outputs per-subtype Spearman rho + p + Fisher-z 95% CI
- Partial Spearman controlling n_genes (library complexity confound)
- Negative controls: endothelial signature (clean), fibroblast signature (flagged contaminated)
- Ambient diagnostics: CM_score vs n_genes / pct_counts_mt
Per-sample processing (memory-safe), obs-only retention.
"""
import gc, warnings
import numpy as np
import pandas as pd
import scanpy as sc
from pathlib import Path
from scipy.stats import spearmanr
warnings.filterwarnings('ignore')
sc.settings.verbosity = 0
sc.settings.seed = 0

BASE = Path("D:/openclaw_workspace/figures_pub")
EXTRACT = BASE / "data" / "GSE214611" / "extracted"
OUT = BASE / "results" / "revision" / "unified"
OUT.mkdir(parents=True, exist_ok=True)

SAMPLE_GROUPS = {'snd0': 'Sham', 'snd1': 'MI_d1', 'snd3': 'MI_d3', 'snd7': 'MI_d7'}

# ── AUTHORITATIVE gene sets: manuscript Methods §2.9 / §2.11 ──
CM_GENES = ['Myh6','Myh7','Ttn','Actc1','Nppa','Nppb','Ryr2','Myl2','Myl3','Acta1',
            'Myl4','Casq2','Sln','Tnnt2','Tpm1','Mylpf','Myl7','Tnni3','Tcap','Pln']
MHC2_GENES = ['H2-Aa','H2-Ab1','H2-Eb1','H2-DMa','H2-DMb1','H2-DMb2','H2-Oa','H2-Ob','Cd74','Ciita']
ENDO_GENES = ['Pecam1','Cdh5','Kdr','Emcn','Flt1','Vwf','Eng','Tek','Esam','Cldn5']
FIB_GENES = ['Col1a1','Col1a2','Col3a1','Dcn','Postn','Fn1','Lum','Pdgfra','Vim','Sparc']  # contaminated control

IMMUNE_PAN = {
    'Macrophage': ['Csf1r','Adgre1','Cd68','Itgam','Fcgr1','C1qa','C1qb','C1qc','Aif1'],
    'Monocyte':   ['Ly6c2','Ccr2','Cx3cr1','Plac8','F13a1'],
    'T_cell':     ['Cd3d','Cd3e','Cd3g','Cd8a','Cd4'],
    'B_cell':     ['Cd19','Cd79a','Ms4a1','Cd79b'],
    'Neutrophil': ['S100a8','S100a9','Csf3r','Retnlg'],
}

markers_df = pd.read_csv(BASE / "output" / "immune_subtype_markers.csv")
SUBTYPE_MARKERS = {}
for st in markers_df['cluster'].unique():
    SUBTYPE_MARKERS[st] = markers_df[markers_df['cluster'] == st].nlargest(20, 'avg_log2FC')['gene'].tolist()

def safe(st):
    return st[:18].replace(' ', '_').replace('^', '').replace('.', '')

all_obs = []
gene_log = []
sample_dirs = sorted([d for d in EXTRACT.iterdir() if d.is_dir()])
print(f"Samples: {len(sample_dirs)}")

for sd in sample_dirs:
    parts = sd.name.split('_')
    stype = parts[1]
    if stype not in SAMPLE_GROUPS:
        continue
    cond = SAMPLE_GROUPS[stype]
    inner = [d for d in sd.iterdir() if d.is_dir()]
    mtx_dir = None
    for cand in inner + [sd]:
        hits = list(cand.rglob('matrix.mtx*'))
        if hits:
            mtx_dir = hits[0].parent
            break
    if mtx_dir is None:
        print(f"  {sd.name}: SKIP (no matrix)")
        continue
    # scanpy expects features.tsv(.gz); some samples ship genes.tsv(.gz) only
    import shutil as _sh
    if not list(mtx_dir.glob('features.tsv*')):
        g = list(mtx_dir.glob('genes.tsv*'))
        if g:
            _sh.copy(g[0], mtx_dir / ('features.tsv.gz' if g[0].suffix == '.gz' else 'features.tsv'))
    try:
        adata = sc.read_10x_mtx(mtx_dir, var_names='gene_symbols', cache=False)
        adata.var_names_make_unique()
        if adata.n_obs < 50:
            print(f"  {sd.name}: SKIP ({adata.n_obs} cells)"); continue
        mt = adata.var_names.str.startswith('mt-')
        if mt.sum() > 0:
            tot = np.asarray(adata.X.sum(axis=1)).ravel()
            mtc = np.asarray(adata.X[:, mt].sum(axis=1)).ravel()
            adata.obs['pct_counts_mt'] = mtc / (tot + 1) * 100
            adata = adata[adata.obs['pct_counts_mt'] < 25].copy()
        sc.pp.filter_cells(adata, min_genes=200)
        sc.pp.filter_genes(adata, min_cells=3)
        if adata.n_obs < 30:
            print(f"  {sd.name}: SKIP (QC left {adata.n_obs})"); continue
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)

        sets = {'CM': CM_GENES, 'MHC2': MHC2_GENES, 'ENDO': ENDO_GENES, 'FIB': FIB_GENES}
        for nm, gs in sets.items():
            found = [g for g in gs if g in adata.var_names]
            if len(found) >= 3:
                sc.tl.score_genes(adata, gene_list=found, score_name=f'{nm}_score', random_state=0)
            gene_log.append({'sample': sd.name, 'set': nm, 'found': len(found), 'total': len(gs),
                             'missing': ','.join(g for g in gs if g not in adata.var_names)})
        for ct, gs in IMMUNE_PAN.items():
            g = [x for x in gs if x in adata.var_names]
            if g:
                sc.tl.score_genes(adata, gene_list=g, score_name=f'score_{ct}', random_state=0)
        for st, gs in SUBTYPE_MARKERS.items():
            g = [x for x in gs if x in adata.var_names]
            if len(g) >= 3:
                sc.tl.score_genes(adata, gene_list=g, score_name=f'sub_{safe(st)}', random_state=0)

        obs = adata.obs.copy()
        obs['sample'] = sd.name
        obs['condition'] = cond
        all_obs.append(obs)
        print(f"  {sd.name}: OK ({adata.n_obs} cells)")
        del adata, obs; gc.collect()
    except Exception as e:
        print(f"  {sd.name}: ERROR {e}")

meta = pd.concat(all_obs)
pd.DataFrame(gene_log).to_csv(OUT / 'gene_coverage_log.csv', index=False)
print(f"\nTotal cells: {len(meta)}")

# immune filter
immune_cols = [c for c in meta.columns if c.startswith('score_')]
meta['max_immune'] = meta[immune_cols].max(axis=1)
mi = meta[meta['max_immune'] > 0.05].copy()
print(f"Immune: {len(mi)}")

# subtype assignment
sub_cols = [c for c in mi.columns if c.startswith('sub_')]
col_to_st = {c: st for c in sub_cols for st in SUBTYPE_MARKERS if f'sub_{safe(st)}' == c}
mi['predicted_subtype'] = 'Unknown'
arr = mi[sub_cols].values
order = np.argsort(arr, axis=1)
top1 = arr[np.arange(len(arr)), order[:, -1]]
top2 = arr[np.arange(len(arr)), order[:, -2]]
best = order[:, -1]
assigned = np.where((top1 - top2) >= 0.03)[0]
mi.iloc[assigned, mi.columns.get_loc('predicted_subtype')] = [
    col_to_st.get(sub_cols[j], 'Unknown') for j in best[assigned]]
print(mi['predicted_subtype'].value_counts())

mi.to_csv(OUT / 'gse214611_unified_obs.csv')

# ── analysis ──
def fisher_ci(r, n):
    z = np.arctanh(np.clip(r, -0.9999, 0.9999)); se = 1 / np.sqrt(n - 3)
    return np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)

def partial_spearman(x, y, covar):
    """Spearman partial correlation controlling covar (rank-residual method)."""
    rx, ry, rc = (pd.Series(v).rank().values for v in (x, y, covar))
    def resid(a, b):
        A = np.column_stack([np.ones_like(b), b])
        return a - A @ np.linalg.lstsq(A, a, rcond=None)[0]
    ux, uy = resid(rx, rc), resid(ry, rc)
    r = np.corrcoef(ux, uy)[0, 1]
    return r

rows = []
for st in sorted(mi['predicted_subtype'].unique()):
    if st == 'Unknown':
        continue
    s = mi[mi['predicted_subtype'] == st]
    if len(s) < 30:
        continue
    n = len(s)
    r, p = spearmanr(s['CM_score'], s['MHC2_score'])
    lo, hi = fisher_ci(r, n)
    rp = partial_spearman(s['CM_score'].values, s['MHC2_score'].values, s['n_genes'].values)
    re_, pe_ = spearmanr(s['ENDO_score'], s['MHC2_score'])
    rf, pf = spearmanr(s['FIB_score'], s['MHC2_score'])
    rng, _ = spearmanr(s['CM_score'], s['n_genes'])
    rmt, _ = spearmanr(s['CM_score'], s['pct_counts_mt'])
    rows.append({'subtype': st, 'n': n, 'rho': r, 'p': p, 'ci_low': lo, 'ci_high': hi,
                 'rho_partial_ngenes': rp,
                 'endo_rho': re_, 'endo_p': pe_, 'fib_rho': rf, 'fib_p': pf,
                 'cm_vs_ngenes': rng, 'cm_vs_pctmt': rmt})
    print(f"  {st:22s} n={n:5d} rho={r:+.3f} CI[{lo:+.3f},{hi:+.3f}] partial={rp:+.3f} "
          f"ENDO={re_:+.3f} FIB={rf:+.3f} CM~ngenes={rng:+.3f}")

res = pd.DataFrame(rows)
res.to_csv(OUT / 'gse214611_unified_coupling.csv', index=False)

# condition-stratified for Spp1^hi
sp = mi[mi['predicted_subtype'] == 'Spp1^hi Inf. Mφ']
strat = []
for cond, s2 in sp.groupby('condition'):
    if len(s2) < 30:
        continue
    r, p = spearmanr(s2['CM_score'], s2['MHC2_score'])
    lo, hi = fisher_ci(r, len(s2))
    strat.append({'condition': cond, 'n': len(s2), 'rho': r, 'p': p, 'ci_low': lo, 'ci_high': hi})
    print(f"  Spp1^hi {cond:8s} n={len(s2):5d} rho={r:+.3f} CI[{lo:+.3f},{hi:+.3f}] p={p:.2e}")
pd.DataFrame(strat).to_csv(OUT / 'gse214611_spp1hi_by_condition.csv', index=False)
print("\nDONE")
