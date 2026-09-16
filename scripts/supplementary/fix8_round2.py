# -*- coding: utf-8 -*-
"""Round 2: fix 3 remaining issues.
S9  - save with bbox_inches='tight' (x-axis labels + suptitle were clipped)
S11 - bbox_inches='tight' (rotated x labels clipped at bottom)
S13 - arrows via mathtext (Times New Roman lacks U+2191/2193 glyphs in PDF)
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = 'D:/openclaw_workspace/figures_pub'
SUPP = BASE + '/output/Frontiers/supplement'

plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'Times', 'DejaVu Serif', 'serif'],
    'mathtext.fontset': 'custom',
    'mathtext.rm': 'Times New Roman',
    'mathtext.it': 'Times New Roman:italic',
    'mathtext.bf': 'Times New Roman:bold',
    'pdf.fonttype': 42,
    'font.size': 8,
    'axes.titlesize': 9,
    'axes.labelsize': 8,
    'axes.linewidth': 0.8,
    'legend.frameon': False,
    'legend.fontsize': 8,
    'xtick.labelsize': 8,
    'ytick.labelsize': 8,
    'savefig.dpi': 300,
})


def save_tight(fig, name):
    fig.savefig(SUPP + '/' + name + '.pdf', bbox_inches='tight')
    fig.savefig(SUPP + '/' + name + '.png', dpi=300, bbox_inches='tight')
    plt.close(fig)
    print('  saved:', name)


# ---------------------------------------------------------------- S9
print('=== S9 GRN (tight) ===')
import seaborn as sns
adj = pd.read_csv(BASE + '/output/SCENIC/results/adjacencies_filtered.tsv', sep='\t')
immune_tfs = ["Gata6", "Gata4", "Klf11", "Klf12", "E2f3", "Arntl", "Tcf7l1",
              "Mxi1", "Gatad1", "Glis2", "Zkscan17", "Stat1", "Irf8", "Nfkb2"]
available_tfs = [tf for tf in immune_tfs if tf in adj['TF'].unique()]
tf_data, all_targets = {}, set()
for tf in available_tfs:
    rows = adj[adj['TF'] == tf].nlargest(15, 'importance')
    tf_data[tf] = dict(zip(rows['target'], rows['importance']))
    all_targets.update(rows['target'])
hm = pd.DataFrame(index=sorted(all_targets), columns=available_tfs)
for tf in available_tfs:
    for tgt, imp in tf_data[tf].items():
        hm.loc[tgt, tf] = imp
hm = hm.astype(float).fillna(0)
hm = hm.loc[(hm > 0).sum(axis=1) >= 2]
n_shared = len(hm)
motif_validated = ["Gata6", "Gata4", "Klf11", "Klf12", "E2f3",
                   "Arntl", "Tcf7l1", "Mxi1", "Gatad1", "Glis2", "Zkscan17"]
xlabels = [tf + '*' if tf in motif_validated else tf + ' (no motif)' for tf in available_tfs]

g = sns.clustermap(hm, method='average', metric='euclidean',
                   figsize=(7.0866, (max(10, n_shared * 0.3) + 0.5) * 0.4429 + 0.45),
                   cmap='YlOrRd', cbar_pos=(0.02, 0.85, 0.03, 0.15),
                   linewidths=0.5, linecolor='#EEEEEE',
                   dendrogram_ratio=(0.15, 0.1))
g.ax_heatmap.set_xticklabels(xlabels, fontsize=9, rotation=45, ha='right')
g.ax_heatmap.set_yticklabels(g.ax_heatmap.get_yticklabels(), fontsize=8, fontstyle='italic')
g.fig.suptitle(
    'Supplementary Figure S9 | GRN-boosted TF Importance Heatmap\n'
    'Top 15 targets per TF | %d immune-relevant TFs | %d shared targets shown\n'
    'Color = GRNBoost2 importance score | * = motif-validated regulon (cisTarget)'
    % (len(available_tfs), n_shared),
    x=0.02, ha='left', fontsize=10, fontweight='bold', y=0.985)
# push the whole clustermap grid (dendrogram + colorbar + heatmap) below the title
g.fig.subplots_adjust(top=0.86)
save_tight(g.fig, 'FigS9_GRN_TF_heatmap')

# ---------------------------------------------------------------- S11
print('=== S11 IFN-gamma (tight) ===')
from scipy.stats import kruskal
from scipy.stats import zscore
expr = pd.read_csv(BASE + '/output/SCENIC/results/expr_mat.csv', index_col=0)
meta = pd.read_csv(BASE + '/output/SCENIC/immune_cell_metadata.csv', index_col=0)
auc = pd.read_csv(BASE + '/output/SCENIC/results/auc_mtx.csv', index_col=0)
expr['subtype'] = meta['cell_type']
expr['Mxi1_activity'] = auc['Mxi1(+)']
ifng_genes = ['Stat1', 'Stat2', 'Irf7', 'Irf8', 'Gbp2', 'Gbp3', 'Gbp4', 'Gbp7',
              'Cxcl1', 'Cxcl2', 'Cxcl12', 'Cxcl16', 'Ccl2', 'Ccl6', 'Ccl7', 'Ccl9',
              'Ifit1', 'Ifit2', 'Ifitm1', 'Ifitm2', 'Ifitm3', 'Isg15', 'Isg20', 'Oasl2']
present = [g2 for g2 in ifng_genes if g2 in expr.columns]
expr['IFNg_score'] = expr[present].apply(zscore, nan_policy='omit').mean(axis=1)

fig = plt.figure(figsize=(7.0866, 5 * 0.86))
fig.suptitle('Supplementary Figure S11 | IFN-\u03b3 Response Axis Validation',
             x=0.01, ha='left', fontsize=11, fontweight='bold', y=1.005)
gs = fig.add_gridspec(1, 2, width_ratios=[1.2, 1.6], wspace=0.32)
axA = fig.add_subplot(gs[0, 0])
axB = fig.add_subplot(gs[0, 1])

subtype_order = ['Lyve1^hi Res. M\u03c6', 'Scar-assoc. M\u03c6', 'Spp1^hi Inf. M\u03c6',
                 'Ccr2^hi Mono', 'Neutro/Mono', 'Proliferating']
short_labels = ['Lyve1$^{hi}$\nRes. M\u03c6', 'Scar-assn.\nM\u03c6', 'Spp1$^{hi}$\nInf. M\u03c6',
                'Ccr2$^{hi}$\nMono', 'Neutro/\nMono', 'Prolif-\nerating']
subtype_colors = ['#1F77B4', '#D62728', '#FF7F0E', '#7F7F7F', '#7F7F7F', '#7F7F7F']

ifng_data = [expr.loc[expr['subtype'] == s, 'IFNg_score'].dropna().values for s in subtype_order]
bp = axA.boxplot(ifng_data, positions=range(len(subtype_order)), widths=0.6,
                 patch_artist=True, medianprops={'color': 'black', 'linewidth': 1},
                 flierprops={'marker': '.', 'markersize': 2, 'alpha': 0.5},
                 boxprops={'linewidth': 0.8}, whiskerprops={'linewidth': 0.8},
                 capprops={'linewidth': 0.8})
for patch, color in zip(bp['boxes'], subtype_colors):
    patch.set_facecolor(color)
    patch.set_alpha(0.3)
for i, (data, color) in enumerate(zip(ifng_data, subtype_colors)):
    jitter = np.random.uniform(-0.15, 0.15, len(data))
    axA.scatter(np.full(len(data), i) + jitter, data, s=0.3844, alpha=0.3,
                color=color, edgecolors='none', zorder=3)
from matplotlib.patches import Patch
box_legend = [
    Patch(facecolor='#1F77B4', alpha=0.3, edgecolor='black', linewidth=0.31, label='MHC-II high'),
    Patch(facecolor='#FF7F0E', alpha=0.3, edgecolor='black', linewidth=0.31, label='MHC-II intermediate'),
    Patch(facecolor='#D62728', alpha=0.3, edgecolor='black', linewidth=0.31, label='MHC-II silenced'),
    Patch(facecolor='#7F7F7F', alpha=0.3, edgecolor='black', linewidth=0.31, label='Other'),
]
axA.legend(handles=box_legend, fontsize=8, loc='upper left')
h_stat, kw_p = kruskal(*ifng_data)
kw_text = 'KW p = %.1e' % kw_p if kw_p < 0.001 else 'KW p = %.4f' % kw_p
y_max = max(d.max() for d in ifng_data if len(d) > 0)
axA.set_ylim(axA.get_ylim()[0], y_max * 1.30)
axA.text(0.98, 0.96, kw_text, transform=axA.transAxes, fontsize=8, ha='right', va='top',
         bbox=dict(boxstyle='round,pad=0.3', facecolor='white', edgecolor='grey',
                   alpha=0.85, linewidth=0.31))
axA.set_xticks(range(len(subtype_order)))
axA.set_xticklabels(short_labels, rotation=30, ha='right', fontsize=8)
axA.set_ylabel('IFN-\u03b3 response score (z-score)')
axA.set_title('(a) IFN-\u03b3 response across subtypes\n(KW p = 7.2e-57)',
              fontweight='bold', fontsize=9, loc='left')

spp1_mask = expr['subtype'] == 'Spp1^hi Inf. M\u03c6'
scar_mask = expr['subtype'] == 'Scar-assoc. M\u03c6'
other_mask = ~(spp1_mask | scar_mask)
axB.scatter(expr.loc[other_mask, 'IFNg_score'], expr.loc[other_mask, 'Mxi1_activity'],
            s=1.1532, alpha=0.2, color='#BDBDBD', edgecolors='none', label='Other subtypes')
axB.scatter(expr.loc[scar_mask, 'IFNg_score'], expr.loc[scar_mask, 'Mxi1_activity'],
            s=2.3064, alpha=0.6, color='#D62728', edgecolors='none', label='Scar-assoc. M\u03c6')
axB.scatter(expr.loc[spp1_mask, 'IFNg_score'], expr.loc[spp1_mask, 'Mxi1_activity'],
            s=2.3064, alpha=0.6, color='#FF7F0E', edgecolors='none',
            label='Spp1$^{hi}$ Inf. M\u03c6')
from numpy.polynomial.polynomial import polyfit
for mask, color in [(scar_mask, '#D62728'), (spp1_mask, '#FF7F0E')]:
    x = expr.loc[mask, 'IFNg_score'].dropna()
    y = expr.loc[mask, 'Mxi1_activity'].dropna()
    if len(x) > 5:
        coef = polyfit(x, y, 1)
        xs = np.linspace(x.min(), x.max(), 50)
        axB.plot(xs, coef[0] + coef[1] * xs, color=color, linewidth=0.62, alpha=0.5)
axB.text(0.97, 0.96, 'All cells: \u03c1 = -0.116, p = 1.1e-03\n  (\u03c1\u00b2 \u2248 1.3% \u2014 modest)',
         transform=axB.transAxes, fontsize=8, ha='right', va='top',
         bbox=dict(boxstyle='round,pad=0.3', facecolor='white', edgecolor='grey',
                   alpha=0.85, linewidth=0.31))
axB.set_xlabel('IFN-\u03b3 response score (z-score)')
axB.set_ylabel('Mxi1(+) regulon activity (AUC)')
axB.set_title('(b) Mxi1 regulon activity vs IFN-\u03b3 response',
              fontweight='bold', fontsize=9, loc='left')
axB.legend(fontsize=8, loc='upper left', frameon=False, markerscale=1.5)
fig.tight_layout(rect=[0, 0, 1, 0.88])
save_tight(fig, 'FigS11_ifng_axis_validation')

# ---------------------------------------------------------------- S13
print('=== S13 spatial (mathtext arrows) ===')
import scanpy as sc
import warnings
warnings.filterwarnings('ignore')
from pathlib import Path

SPATIAL = Path('D:/data/spatial')
SAMPLES = {'ACH002': 'Remote\nmyocardium', 'ACH005': 'Border\nzone', 'ACH007': 'Infarct\ncore'}
GENES = ['HMOX1', 'HLA-DRA']

all_data = []
for sample_id, region_label in SAMPLES.items():
    vp = SPATIAL / sample_id / sample_id / 'outs'
    adata = sc.read_visium(path=str(vp),
                           count_file='spatial_%s_filtered_feature_bc_matrix.h5' % sample_id,
                           library_id=sample_id)
    adata.var_names_make_unique()
    for gene in GENES:
        if gene in adata.var_names:
            ex = adata[:, gene].X
            ex = ex.toarray().flatten() if hasattr(ex, 'toarray') else np.asarray(ex).flatten()
            for val in ex:
                all_data.append({'sample': sample_id, 'region': region_label,
                                 'gene': gene, 'expression': val})
df = pd.DataFrame(all_data)
print('  points:', len(df))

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
             'HMOX1 $\\uparrow$ toward core; HLA-DRA $\\downarrow$ toward core',
             fontsize=10, fontweight='bold', y=1.02)
fig.savefig(SUPP + '/FigS13_HMOX1_HLA_DRA_spatial_violin.pdf', dpi=300, bbox_inches='tight')
fig.savefig(SUPP + '/FigS13_HMOX1_HLA_DRA_spatial_violin.png', dpi=300, bbox_inches='tight')
plt.close()
print('  saved: FigS13_HMOX1_HLA_DRA_spatial_violin')
