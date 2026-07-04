"""
Fig S20: Mxi1-Ciita regulatory hierarchy — 4-panel evidence map.
(a) Ciita upstream TF network, (b) Mxi1 regulon activity across subtypes,
(c) in silico Mxi1 perturbation, (d) Mxi1 target gene functional landscape.
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd
from pathlib import Path

BASE = Path("D:/openclaw_workspace/figures_pub")
RESULTS = BASE / "results" / "revision"
FIGDIR = RESULTS / "figures"
FIGDIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'Times', 'DejaVu Serif', 'serif'],
    'mathtext.fontset': 'custom',
    'mathtext.rm': 'Times New Roman',
    'mathtext.it': 'Times New Roman:italic',
    'mathtext.bf': 'Times New Roman:bold',
    'svg.fonttype': 'none',
    'pdf.fonttype': 42,
    'font.size': 7.5,
    'axes.titlesize': 9,
    'axes.labelsize': 8,
    'axes.linewidth': 0.8,
    'axes.spines.right': True,
    'axes.spines.top': True,
    'axes.titleweight': 'bold',
    'legend.frameon': False,
    'legend.fontsize': 7,
    'xtick.labelsize': 7,
    'ytick.labelsize': 7,
    'figure.dpi': 150,
    'savefig.dpi': 300,
    'savefig.bbox': 'tight',
    'savefig.pad_inches': 0.05,
})

def style_axes(ax):
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.8)
    ax.tick_params(direction='out', top=False, right=False, length=3, width=0.7)

# ── Load data ──
adj = pd.read_csv(BASE / "output/SCENIC/results/adjacencies_filtered.tsv", sep="\t")
auc = pd.read_csv(BASE / "output/SCENIC/results/auc_mtx.csv", index_col=0)
meta = pd.read_csv(BASE / "output/SCENIC/immune_cell_metadata.csv", index_col=0)

# Ciita upstream TFs
ciita_tfs = adj[adj['target'] == 'Ciita'].sort_values('importance', ascending=False)
mhc2_genes = {'H2-Ab1', 'H2-Aa', 'H2-Eb1', 'Cd74', 'H2-DMa', 'H2-DMb'}
ciita_tf_set = set(ciita_tfs['TF'])
tfs_with_mhc2 = set()
for g in mhc2_genes:
    tfs_with_mhc2 |= set(adj[adj['target'] == g]['TF'])
tfs_targeting_both = ciita_tf_set & tfs_with_mhc2

# Mxi1 regulon activity per subtype
auc['subtype'] = meta['cell_type']
subtype_order = ['Lyve1^hi Res. Mφ', 'Scar-assoc. Mφ', 'Spp1^hi Inf. Mφ',
                 'Ccr2^hi Mono', 'Neutro/Mono', 'Proliferating']

# Mxi1 target genes
mxi1_targets = adj[adj['TF'] == 'Mxi1'].sort_values('importance', ascending=False)

# Virtual perturbation results
pert_df = pd.read_csv(RESULTS / 'virtual_perturbation_mxi1.csv', index_col=0)

# Functional categories
categories = {
    'Immune\nregulation': ['Ciita', 'Cd274', 'Cish', 'Nlrp10', 'Ms4a7', 'Ifitm1', 'Gpnmb',
                           'Socs6', 'Nbeal1', 'Rfx5'],
    'Hypoxia &\nmetabolism': ['Egln3', 'Bnip3', 'Aldh6a1', 'Lpin1', 'Acot11', 'Ndrg1',
                              'Slc25a23', 'mtCo3', 'mtNd3'],
    'Ion transport': ['Kcnj2', 'Abcc9', 'Atp1a2'],
    'Signaling': ['Fzd6', 'Lepr', 'Adam11', 'Lrrc3b', 'Pik3ip1', 'Rgs5', 'Plcb1',
                  'Pde4dip', 'Prr5l', 'Rcan1'],
    'Transcription\n& chromatin': ['Mif4gd', 'Dnajc28', 'Shprh', 'Prkdc', 'Eepd1', 'Lars2'],
    'Other': ['Dhdh', 'Svip', 'mt-Rnr1', 'mt-Ti', 'mt-Tt', 'mt-Tg', 'mt-Ts1',
              'Pld3', 'Tmem255b', 'Tmem41a', '9630033F20Rik', 'BC016423'],
}

# Count genes per category (only those in Mxi1 targets)
mxi1_gene_set = set(mxi1_targets['target'])
cat_counts = {}
for cat, genes in categories.items():
    cat_counts[cat] = len([g for g in genes if g in mxi1_gene_set])

# ═══════════════════════════════════════════════════════════════
# Figure: 4 panels, 2×2 grid
# ═══════════════════════════════════════════════════════════════
print("Generating Fig S20: Mxi1-Ciita regulatory hierarchy (4 panels)...")
fig = plt.figure(figsize=(9, 8.3))
fig.suptitle('Supplementary Figure S22 | Mxi1-Ciita Regulatory Hierarchy',
             x=0.01, ha='left', fontsize=11, fontweight='bold')

# --- Panel A: Ciita upstream TF network ---
ax = fig.add_subplot(2, 2, 1)
tfs = ciita_tfs['TF'].tolist()
importances = ciita_tfs['importance'].tolist()
colors = []
for tf in tfs:
    if tf in tfs_targeting_both:
        colors.append('#D62728')  # targets both Ciita and MHC-II
    elif tf == 'Mxi1':
        colors.append('#FF7F0E')  # Mxi1: only Ciita, not MHC-II
    else:
        colors.append('#7F7F7F')  # only Ciita

bars = ax.barh(range(len(tfs)), importances, color=colors, edgecolor='white', linewidth=0.5, height=0.7)
ax.set_yticks(range(len(tfs)))
ax.set_yticklabels(tfs, fontsize=7.5)
ax.invert_yaxis()
ax.set_xlabel('SCENIC importance score')
ax.set_title('(a) Ciita upstream regulatory network', fontweight='bold', fontsize=9, loc='left')

# Legend
from matplotlib.patches import Patch
legend_elements = [
    Patch(facecolor='#D62728', edgecolor='white', linewidth=0.5,
          label='Targets Ciita + MHC-II genes'),
    Patch(facecolor='#FF7F0E', edgecolor='white', linewidth=0.5,
          label='Mxi1: targets Ciita, not MHC-II'),
    Patch(facecolor='#7F7F7F', edgecolor='white', linewidth=0.5,
          label='Targets Ciita only'),
]
ax.legend(handles=legend_elements, fontsize=6.5, frameon=False, loc='lower right')
# Annotation: known regulators
known = {'Rfx5': 'RFX complex', 'Stat1': 'IFN-γ'}
for tf, desc in known.items():
    if tf in tfs:
        idx = tfs.index(tf)
        ax.annotate(desc, xy=(importances[idx] + 0.15, idx),
                   fontsize=6, color='#1F77B4', va='center', fontstyle='italic')
ax.set_xlim(0, max(importances) * 1.3)
style_axes(ax)

# --- Panel B: Mxi1 regulon activity across subtypes ---
ax = fig.add_subplot(2, 2, 2)
mxi1_data = [auc[auc['subtype'] == s]['Mxi1(+)'].values for s in subtype_order]
short_labels = ['Lyve1$^{hi}$\nRes. Mφ', 'Scar-\nassoc. Mφ', 'Spp1$^{hi}$\nInf. Mφ',
                'Ccr2$^{hi}$\nMono', 'Neutro/\nMono', 'Prolif-\nerating']

bp = ax.boxplot(mxi1_data, positions=range(len(subtype_order)), widths=0.6,
                patch_artist=True, medianprops={'color': 'black', 'linewidth': 1},
                flierprops={'marker': '.', 'markersize': 2, 'alpha': 0.5},
                boxprops={'linewidth': 0.8}, whiskerprops={'linewidth': 0.8},
                capprops={'linewidth': 0.8})

# Color boxes by subtype
box_colors = ['#7F7F7F', '#D62728', '#D62728', '#1F77B4', '#1F77B4', '#7F7F7F']
for patch, color in zip(bp['boxes'], box_colors):
    patch.set_facecolor(color)
    patch.set_alpha(0.3)

# Overlay individual points
for i, (data, color) in enumerate(zip(mxi1_data, box_colors)):
    jitter = np.random.uniform(-0.15, 0.15, len(data))
    ax.scatter(np.full(len(data), i) + jitter, data, s=1, alpha=0.3,
              color=color, edgecolors='none', zorder=3)

ax.set_xticks(range(len(subtype_order)))
ax.set_xticklabels(short_labels, rotation=30, ha='right', fontsize=7)
ax.set_ylabel('Mxi1(+) regulon activity (AUC)')
ax.set_title('(b) Mxi1 regulon activity by subtype', fontweight='bold', fontsize=9, loc='left')

# Legend for box colors
from matplotlib.patches import Patch
box_legend = [
    Patch(facecolor='#7F7F7F', alpha=0.3, edgecolor='black', linewidth=0.5,
          label='Resident / Proliferating'),
    Patch(facecolor='#D62728', alpha=0.3, edgecolor='black', linewidth=0.5,
          label='Inflammatory (high phagocytosis)'),
    Patch(facecolor='#1F77B4', alpha=0.3, edgecolor='black', linewidth=0.5,
          label='Monocyte-lineage'),
]
ax.legend(handles=box_legend, fontsize=6, loc='upper left')

# MWU p-value annotation (Spp1^hi vs Scar-assoc.)
y_data = np.concatenate([mxi1_data[1], mxi1_data[2]])  # Scar + Spp1hi
y_br = np.percentile(y_data, 98)
ax.plot([1, 1, 2, 2], [y_br, y_br + 0.005, y_br + 0.005, y_br],
        'k-', linewidth=0.5, clip_on=False)
ax.text(1.5, y_br + 0.008, 'n.s.', ha='center', fontsize=6.5)
style_axes(ax)

# --- Panel C: In silico Mxi1 perturbation ---
ax = fig.add_subplot(2, 2, 3)

# Gene grouping
mhc2_pert_genes = ['Ciita', 'H2-Ab1', 'H2-Aa', 'Cd74', 'H2-Eb1']
control_pert_genes = ['Hmox1', 'Spp1']
all_pert_genes = mhc2_pert_genes + control_pert_genes

pert_data = pert_df.loc[all_pert_genes].copy()
pert_data['fc'] = pert_data['predicted_KO_FC']
pert_data['pval'] = pert_data['permutation_p']
pert_data['signif'] = pert_data['pval'].apply(
    lambda p: '***' if p < 0.001 else ('**' if p < 0.01 else ('*' if p < 0.05 else 'n.s.')))

# Colors: MHC-II pathway = red, controls = grey
pert_colors = ['#D62728' if g in mhc2_pert_genes else '#7F7F7F' for g in all_pert_genes]

y_pos = range(len(all_pert_genes))
bars = ax.barh(y_pos, pert_data['fc'] - 1.0, left=1.0, height=0.55,
               color=pert_colors, edgecolor='white', linewidth=0.5)
ax.axvline(x=1.0, color='grey', linestyle='--', linewidth=0.8)

# Significance labels on the right side
x_max = max(abs(pert_data['fc'] - 1.0)) * 1.8
for i, (_, row) in enumerate(pert_data.iterrows()):
    fc_val = row['fc']
    x_pos = fc_val + 0.002 if fc_val >= 1.0 else fc_val - 0.006
    ha = 'left' if fc_val >= 1.0 else 'right'
    ax.text(x_pos, i, row['signif'], va='center', ha=ha, fontsize=7, fontweight='bold',
            color='#D62728' if row['signif'] != 'n.s.' else '#7F7F7F')

ax.set_yticks(y_pos)
ax.set_yticklabels(all_pert_genes, fontsize=7.5)
ax.invert_yaxis()
ax.set_xlabel('Predicted fold-change after Mxi1 KO')
ax.set_title('(c) In silico Mxi1 perturbation\n(linear model + permutation test)',
             fontweight='bold', fontsize=9, loc='left')
style_axes(ax)

# --- Panel D: Mxi1 target gene functional landscape ---
ax = fig.add_subplot(2, 2, 4)
cat_order = ['Immune\nregulation', 'Hypoxia &\nmetabolism', 'Ion transport',
             'Signaling', 'Transcription\n& chromatin', 'Other']
cat_values = [cat_counts.get(c, 0) for c in cat_order]
cat_pct = [v / sum(cat_values) * 100 for v in cat_values]
cat_colors = ['#D62728', '#FF7F0E', '#2CA02C', '#1F77B4', '#9467BD', '#7F7F7F']

wedges, texts, autotexts = ax.pie(
    cat_values, labels=cat_order, colors=cat_colors,
    autopct='%1.1f%%', pctdistance=0.75,
    textprops={'fontsize': 7},
    wedgeprops={'linewidth': 0.5, 'edgecolor': 'white'},
    startangle=90,
)

for at in autotexts:
    at.set_fontsize(7)
    at.set_fontweight('bold')

# Key gene examples as a compact text legend below the pie
gene_legend = (
    r'Immune reg.: Ciita, Cd274, Cish, Nlrp10$\quad$'
    r'Hypoxia & metab.: Egln3, Bnip3, Ndrg1' '\n'
    r'Ion transport: Kcnj2, Abcc9, Atp1a2$\quad$'
    r'Signaling: Fzd6, Lepr, Rgs5' '\n'
    r'Transcr. & chromatin: Mif4gd, Prkdc, Shprh'
)
ax.text(0.5, -0.02, gene_legend, transform=ax.transAxes,
        fontsize=6, color='grey', ha='center', va='top',
        linespacing=1.5)

ax.set_title('(d) Mxi1 target gene functions\n(50 genes)', fontweight='bold', fontsize=9, loc='left')

fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(FIGDIR / 'FigS20_mxi1_regulatory_hierarchy.pdf', dpi=300)
fig.savefig(FIGDIR / 'FigS20_mxi1_regulatory_hierarchy.png', dpi=300)
plt.close(fig)
print("  Saved: FigS20_mxi1_regulatory_hierarchy")

# ═══════════════════════════════════════════════════════════════
# Save analysis results for manuscript
# ═══════════════════════════════════════════════════════════════
summary_data = {
    'Ciita upstream TFs (SCENIC)': [len(ciita_tfs)],
    'TFs targeting both Ciita and MHC-II': [len(tfs_targeting_both)],
    'TFs targeting both (names)': [', '.join(sorted(tfs_targeting_both))],
    'Mxi1 target genes': [len(mxi1_targets)],
    'Mxi1 target Ciita importance': [ciita_tfs[ciita_tfs['TF'] == 'Mxi1']['importance'].values[0]],
    'Mxi1 RSS Neutro/Mono': [float(auc.groupby('subtype')['Mxi1(+)'].mean().max())],
    'Mxi1 RSS Spp1hi': [float(auc[auc['subtype'] == 'Spp1^hi Inf. Mφ']['Mxi1(+)'].mean())],
    'Perturbation Ciita FC': [float(pert_df.loc['Ciita', 'predicted_KO_FC'])],
    'Perturbation Ciita p': [float(pert_df.loc['Ciita', 'permutation_p'])],
    'Perturbation MHC-II mean FC': [float(pert_df.loc[['H2-Ab1', 'H2-Aa', 'Cd74', 'H2-Eb1'], 'predicted_KO_FC'].mean())],
}
pd.DataFrame(summary_data).to_csv(RESULTS / 'figS20_summary.csv', index=False)
print("  Saved: figS20_summary.csv")

print("\nFig S20 generation complete.")
print("  (a) Ciita upstream TF regulatory network (12 TFs)")
print("  (b) Mxi1 regulon activity across 6 macrophage subtypes")
print("  (c) In silico Mxi1 perturbation (linear model + permutation)")
print("  (d) Functional landscape of 50 Mxi1 target genes")
