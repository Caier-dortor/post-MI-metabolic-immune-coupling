"""
Generate publication-quality figures for revision analyses.
Outputs 4 composite figures to results/revision/figures/
SCI-style: Times New Roman, editable PDF text, outward ticks, full-box axes.
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
from pathlib import Path

BASE = Path("D:/openclaw_workspace/figures_pub")
RESULTS = BASE / "results" / "revision"
FIGDIR = RESULTS / "figures"
FIGDIR.mkdir(parents=True, exist_ok=True)

# ── SCI-style rcParams ──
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

# ── Helper: apply SCI-style spines + ticks to axes ──
def style_axes(ax, tick_left=True, tick_bottom=True):
    """Ensure all 4 spines visible, outward ticks only on left/bottom."""
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.8)
    ax.tick_params(
        direction='out',
        top=False, right=False,
        left=tick_left, bottom=tick_bottom,
        length=3, width=0.7,
    )


# ── Color palette ──
COLORS = {
    'GSE146285': '#4472C4', 'GSE214611': '#ED7D31',
    'CONCORDANT': '#2CA02C', 'DISCORDANT': '#D62728',
    'POSITIVE': '#4393C3', 'NEGATIVE': '#F4A582', 'NEUTRAL': '#BDBDBD',
    'Scar_vs_Spp1hi': '#E41A1C', 'Spp1hi_vs_Lyve1hi': '#377EB8', 'MI_vs_Sham_inflammatory': '#4DAF4A',
    'MHC2': '#D62728', 'Control': '#7F7F7F',
}
SUBTYPE_ORDER = ['Lyve1^hi Res. Mφ', 'Scar-assoc. Mφ', 'Spp1^hi Inf. Mφ',
                 'Ccr2^hi Mono', 'Neutro/Mono', 'Proliferating']
SUBTYPE_SHORT = ['Lyve1$^{hi}$\nRes. Mφ', 'Scar-assoc.\nMφ', 'Spp1$^{hi}$\nInf. Mφ',
                 'Ccr2$^{hi}$\nMono', 'Neutro/Mono', 'Proliferating']

# ═══════════════════════════════════════════════════════════════
# Fig S18: Cross-study validation (GSE146285 vs GSE214611)
# ═══════════════════════════════════════════════════════════════
print("Generating Fig S18: Cross-study validation...")
fig, axes = plt.subplots(1, 2, figsize=(8.5, 4.8), gridspec_kw={'width_ratios': [1.6, 1]})
fig.suptitle('Supplementary Figure S19 | Cross-Study Validation: GSE146285 vs GSE214611',
             x=0.01, ha='left', fontsize=11, fontweight='bold')

# Panel A: Paired bar chart
ax = axes[0]
orig = pd.read_csv(RESULTS / 'original_coupling.csv', index_col=0)
val = pd.read_csv(RESULTS / 'gse214611_coupling.csv', index_col=0)

x = np.arange(len(SUBTYPE_ORDER))
w = 0.35
bars1 = ax.bar(x - w/2, [orig.loc[s, 'rho'] for s in SUBTYPE_ORDER], w,
               color=COLORS['GSE146285'], edgecolor='white', linewidth=0.5,
               label='GSE146285 (SORT-seq)')
bars2 = ax.bar(x + w/2, [val.loc[s, 'rho'] for s in SUBTYPE_ORDER], w,
               color=COLORS['GSE214611'], edgecolor='white', linewidth=0.5,
               label='GSE214611 (10x Genomics)')

for i, s in enumerate(SUBTYPE_ORDER):
    orig_r = orig.loc[s, 'rho']
    val_r = val.loc[s, 'rho']
    conc = 'C' if orig_r * val_r > 0 else 'D'
    color = COLORS['CONCORDANT'] if conc == 'C' else COLORS['DISCORDANT']
    y_max = max(orig_r, val_r) + 0.04
    ax.text(i, y_max, conc, ha='center', fontsize=11, fontweight='bold', color=color)

ax.set_xticks(x)
ax.set_xticklabels(SUBTYPE_SHORT, rotation=30, ha='right', fontsize=7)
ax.set_ylabel("Spearman ρ (CM score ~ MHC-II score)")
ax.axhline(y=0, color='grey', linestyle='--', linewidth=0.8)
ax.legend(frameon=False, fontsize=7)
# In-figure key for C/D markers
ax.text(0.98, 0.95, 'C = concordant direction\nD = discordant direction',
        transform=ax.transAxes, fontsize=6, ha='right', va='top',
        bbox=dict(boxstyle='round,pad=0.3', facecolor='white', edgecolor='grey',
                  alpha=0.85, linewidth=0.5))
ax.set_title('(a) Cross-platform replication of phagocytosis–MHC-II coupling',
             fontweight='bold', fontsize=9, loc='left')
style_axes(ax)

# Panel B: Concordance summary
ax = axes[1]
n_conc = sum(1 for s in SUBTYPE_ORDER if orig.loc[s, 'rho'] * val.loc[s, 'rho'] > 0)
n_disc = len(SUBTYPE_ORDER) - n_conc
bars = ax.bar(['Concordant\n(same direction)', 'Discordant\n(opposite direction)'],
              [n_conc, n_disc],
              color=[COLORS['CONCORDANT'], COLORS['DISCORDANT']],
              edgecolor='white', linewidth=0.5, width=0.5)
for b, v in zip(bars, [n_conc, n_disc]):
    ax.text(b.get_x() + b.get_width()/2, b.get_height() + 0.1,
            f'{v}/{len(SUBTYPE_ORDER)}',
            ha='center', fontsize=11, fontweight='bold')
ax.set_ylabel("Number of subtypes")
ax.set_title('(b) Replication concordance', fontweight='bold', fontsize=9, loc='left')
style_axes(ax)

fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(FIGDIR / 'FigS18_cross_study_validation.pdf', dpi=300)
fig.savefig(FIGDIR / 'FigS18_cross_study_validation.png', dpi=300)
plt.close(fig)
print("  Saved: FigS18")

# ═══════════════════════════════════════════════════════════════
# Fig S19: Sensitivity analysis (3 panels)
# ═══════════════════════════════════════════════════════════════
print("Generating Fig S19: Sensitivity analysis...")
fig, axes = plt.subplots(1, 3, figsize=(10.5, 4.5))
fig.suptitle('Supplementary Figure S20 | Sensitivity Analysis: DEG Robustness Assessment',
             x=0.01, ha='left', fontsize=11, fontweight='bold')

sns = pd.read_csv(RESULTS / 'sensitivity_analysis.csv')
st_order_idx = [list(sns['subtype']).index(
    [x for x in sns['subtype'] if s.split('^')[0] in x and s.split(' ')[-1].replace('φ','')[:3] in x][0]
) for s in SUBTYPE_ORDER]
st_labels_sns = [s[:20].replace(' ', '\n') for s in SUBTYPE_ORDER]

# A: Split-half overlap
ax = axes[0]
overlaps = [sns.iloc[i]['mean_overlap'] for i in st_order_idx]
stds = [sns.iloc[i]['std_overlap'] for i in st_order_idx]
bars = ax.bar(range(len(SUBTYPE_ORDER)), overlaps, yerr=stds,
              color=['#4393C3' if v > 0.25 else '#D6604D' for v in overlaps],
              edgecolor='white', linewidth=0.5, capsize=3, error_kw={'linewidth': 1})
ax.set_xticks(range(len(SUBTYPE_ORDER)))
ax.set_xticklabels(st_labels_sns, rotation=30, ha='right', fontsize=7)
ax.set_ylabel("Mean overlap (top 100 DEGs)")
ax.set_title('(a) Split-half validation', fontweight='bold', fontsize=9, loc='left')
ax.set_ylim(0, 0.7)
ax.axhline(y=0.1, color='grey', linestyle=':', linewidth=0.8)
style_axes(ax)

# B: Bootstrap sign consistency
ax = axes[1]
cons = [sns.iloc[i]['bootstrap_mean_sign_consistency'] for i in st_order_idx]
bars = ax.bar(range(len(SUBTYPE_ORDER)), cons,
              color=['#4393C3' if v > 0.9 else '#D6604D' for v in cons],
              edgecolor='white', linewidth=0.5)
ax.set_xticks(range(len(SUBTYPE_ORDER)))
ax.set_xticklabels(st_labels_sns, rotation=30, ha='right', fontsize=7)
ax.set_ylabel("Sign consistency (500 bootstraps)")
ax.set_title('(b) Bootstrap gene-level stability', fontweight='bold', fontsize=9, loc='left')
ax.set_ylim(0.7, 1.05)
ax.axhline(y=0.9, color='grey', linestyle=':', linewidth=0.8)
style_axes(ax)

# C: Permutation test
ax = axes[2]
pvals = [sns.iloc[i]['perm_empirical_p'] for i in st_order_idx]
neg_log_p = [-np.log10(max(p, 1e-5)) for p in pvals]
bars = ax.bar(range(len(SUBTYPE_ORDER)), neg_log_p,
              color=['#D62728' if p < 0.05 else '#BDBDBD' for p in pvals],
              edgecolor='white', linewidth=0.5)
ax.set_xticks(range(len(SUBTYPE_ORDER)))
ax.set_xticklabels(st_labels_sns, rotation=30, ha='right', fontsize=7)
ax.set_ylabel(r"$-\log_{10}$(empirical p)")
ax.set_title('(c) Permutation test (DE signal)', fontweight='bold', fontsize=9, loc='left')
ax.axhline(y=-np.log10(0.05), color='grey', linestyle='--', linewidth=0.8, label='p = 0.05')
ax.legend(fontsize=7, frameon=False)
style_axes(ax)

fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(FIGDIR / 'FigS19_sensitivity_analysis.pdf', dpi=300)
fig.savefig(FIGDIR / 'FigS19_sensitivity_analysis.png', dpi=300)
plt.close(fig)
print("  Saved: FigS19")

# ═══════════════════════════════════════════════════════════════
# Fig S21: CMap drug repurposing
# ═══════════════════════════════════════════════════════════════
print("Generating Fig S21: CMap drug repurposing...")
fig, ax = plt.subplots(1, 1, figsize=(7, 5.3))
fig.suptitle('Supplementary Figure S21 | CMap Drug Repurposing: Therapeutic Candidates',
             x=0.01, ha='left', fontsize=11, fontweight='bold')

drug_df = pd.read_csv(RESULTS / 'cmap_drug_ranking.csv')

def parse_drug_name(name):
    parts = name.split(' ')
    compound = parts[-1] if len(parts) > 2 else name
    if len(compound) > 25:
        compound = compound[:22] + '...'
    return compound

sig_colors = {
    'Scar_vs_Spp1hi': '#E41A1C',
    'Spp1hi_vs_Lyve1hi': '#377EB8',
    'MI_vs_Sham_inflammatory': '#4DAF4A',
}
sig_labels = {
    'Scar_vs_Spp1hi': 'Scar > Spp1$^{hi}$ (fibrosis reversal)',
    'Spp1hi_vs_Lyve1hi': 'Spp1$^{hi}$ > Lyve1$^{hi}$ (activation reversal)',
    'MI_vs_Sham_inflammatory': 'MI > Sham (inflammatory reversal)',
}

top_drugs = drug_df.groupby('Signature').head(6).copy()
top_drugs['tau_num'] = pd.to_numeric(top_drugs['tau_norm'])
top_drugs['compound'] = [parse_drug_name(n) for n in top_drugs['Drug']]

# Build grouped scatter with correct y-tick positions
y_offset = 0
yticks_pos = []
yticks_labels = []

for sig in ['Scar_vs_Spp1hi', 'Spp1hi_vs_Lyve1hi', 'MI_vs_Sham_inflammatory']:
    sig_data = top_drugs[top_drugs['Signature'] == sig].sort_values('tau_num')
    ys = np.arange(len(sig_data)) + y_offset
    ax.scatter(sig_data['tau_num'], ys, c=sig_colors[sig], s=80,
               edgecolors='white', linewidth=0.5, zorder=3, label=sig_labels[sig])
    ax.hlines(ys, 0, sig_data['tau_num'], colors=sig_colors[sig],
              linewidth=1.5, alpha=0.4)
    yticks_pos.extend(ys.tolist())
    yticks_labels.extend(sig_data['compound'].tolist())
    y_offset += len(sig_data) + 1

ax.set_yticks(yticks_pos)
ax.set_yticklabels(yticks_labels, fontsize=7)
ax.axvline(x=0, color='grey', linestyle='-', linewidth=0.5)
ax.axvline(x=0.5, color='grey', linestyle=':', linewidth=0.5)
# Label reference lines (blended data-x + axes-fraction-y transform)
trans = matplotlib.transforms.blended_transform_factory(ax.transData, ax.transAxes)
ax.text(0, 1.0, '  $\\tau$ = 0\n  baseline', fontsize=6, color='grey', va='top', transform=trans)
ax.text(0.5, 1.0, '  $\\tau$ = 0.5\n  therapeutic threshold', fontsize=6, color='grey', va='top', transform=trans)
ax.set_xlabel('Normalized CMap connectivity ($\\tau$)\npositive = therapeutic reversal')
ax.set_title('CMap drug repurposing: candidates reversing disease signatures',
             fontweight='bold', fontsize=9, loc='left')
ax.legend(fontsize=6, frameon=False, loc='lower right')
style_axes(ax)

fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(FIGDIR / 'FigS21_cmap_drug_repurposing.pdf', dpi=300)
fig.savefig(FIGDIR / 'FigS21_cmap_drug_repurposing.png', dpi=300)
plt.close(fig)
print("  Saved: FigS21")

# ═══════════════════════════════════════════════════════════════
# Done
# ═══════════════════════════════════════════════════════════════
print(f"\nAll figures saved to: {FIGDIR}")
print("  FigS18: Cross-study validation (GSE146285 vs GSE214611)")
print("  FigS19: Sensitivity analysis (split-half + bootstrap + permutation)")
print("  FigS21: CMap drug repurposing")
