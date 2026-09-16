# -*- coding: utf-8 -*-
"""Fix FigS13 (spatial violin): restore 3-line suptitle incl. erased
'Human Visium spatial transcriptomics (n=3 post-MI patients)' line.
Logic copied from supplement_batch6b_S12_180mm.py; new numbering S13."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import os, warnings
warnings.filterwarnings('ignore')

import scanpy as sc

BASE = Path('D:/data/spatial')
OUT = 'D:/openclaw_workspace/figures_pub/output/Frontiers/supplement'
SAMPLES = {
    'ACH002': 'Remote\nmyocardium',
    'ACH005': 'Border\nzone',
    'ACH007': 'Infarct\ncore',
}
GENES = ['HMOX1', 'HLA-DRA']

all_data = []
for sample_id, region_label in SAMPLES.items():
    vp = BASE / sample_id / sample_id / 'outs'
    if not vp.exists():
        print('SKIP', sample_id)
        continue
    print('Loading', sample_id)
    adata = sc.read_visium(path=str(vp),
                           count_file='spatial_%s_filtered_feature_bc_matrix.h5' % sample_id,
                           library_id=sample_id)
    adata.var_names_make_unique()
    for gene in GENES:
        if gene in adata.var_names:
            expr = adata[:, gene].X
            expr = expr.toarray().flatten() if hasattr(expr, 'toarray') else np.asarray(expr).flatten()
            for val in expr:
                all_data.append({'sample': sample_id, 'region': region_label,
                                 'gene': gene, 'expression': val})
        else:
            print('  WARNING: %s not in %s' % (gene, sample_id))
    print('  %s: %d spots' % (sample_id, adata.n_obs))

df = pd.DataFrame(all_data)
print('Total data points:', len(df))

fig, axes = plt.subplots(1, 2, figsize=(7.0866, 6 * 0.7087), sharey=False)
region_order = [SAMPLES[s] for s in ['ACH002', 'ACH005', 'ACH007']]
region_colors = ['#4DBBD5', '#F18F01', '#E64B35']

for gi, gene in enumerate(GENES):
    ax = axes[gi]
    gene_df = df[df['gene'] == gene]
    for ri, region in enumerate(region_order):
        region_data = gene_df[gene_df['region'] == region]['expression']
        if len(region_data) > 0:
            jitter = np.random.RandomState(42).uniform(-0.15, 0.15, size=len(region_data))
            ax.scatter(np.full(len(region_data), ri) + jitter, region_data,
                       s=0.1922, alpha=0.3, color=region_colors[ri], rasterized=True)
            vp = ax.violinplot(region_data, positions=[ri], showmeans=True,
                               showmedians=True, widths=0.6)
            for body in vp['bodies']:
                body.set_facecolor(region_colors[ri])
                body.set_alpha(0.4)
    ax.set_xticks(range(len(region_order)))
    ax.set_xticklabels(region_order, fontsize=9)
    ax.set_ylabel('Log-normalized UMI', fontsize=10)
    ax.set_title(gene, fontsize=12, fontweight='bold', fontstyle='italic')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

fig.suptitle('Supplementary Figure S13 | HMOX1 and HLA-DRA Expression Across Regions\n'
             'Human Visium spatial transcriptomics (n=3 post-MI patients)\n'
             'HMOX1 \u2191 toward core; HLA-DRA \u2193 toward core',
             fontsize=10, fontweight='bold', y=1.02)

plt.tight_layout()
fig.savefig(os.path.join(OUT, 'FigS13_HMOX1_HLA_DRA_spatial_violin.pdf'),
            dpi=300, bbox_inches='tight')
fig.savefig(os.path.join(OUT, 'FigS13_HMOX1_HLA_DRA_spatial_violin.png'),
            dpi=300, bbox_inches='tight')
plt.close()
print('Fig S13 saved.')
