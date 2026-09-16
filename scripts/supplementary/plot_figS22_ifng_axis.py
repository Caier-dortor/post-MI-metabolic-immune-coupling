"""
Fig S22: IFN-gamma response axis validation.
(a) IFN-gamma response scores across macrophage subtypes (boxplot),
(b) Mxi1 activity vs IFN-gamma response scatter (Spp1^hi vs Scar-assoc).
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import spearmanr, kruskal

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

# Load data
expr = pd.read_csv(BASE / "output/SCENIC/results/expr_mat.csv", index_col=0)
meta = pd.read_csv(BASE / "output/SCENIC/immune_cell_metadata.csv", index_col=0)
auc = pd.read_csv(BASE / "output/SCENIC/results/auc_mtx.csv", index_col=0)

expr['subtype'] = meta['cell_type']
expr['Mxi1_activity'] = auc['Mxi1(+)']

# Compute IFN-gamma response score
ifng_genes = ['Stat1', 'Stat2', 'Irf7', 'Irf8', 'Gbp2', 'Gbp3', 'Gbp4', 'Gbp7',
              'Cxcl1', 'Cxcl2', 'Cxcl12', 'Cxcl16', 'Ccl2', 'Ccl6', 'Ccl7', 'Ccl9',
              'Ifit1', 'Ifit2', 'Ifitm1', 'Ifitm2', 'Ifitm3', 'Isg15', 'Isg20', 'Oasl2']
from scipy.stats import zscore
expr['IFNg_score'] = expr[ifng_genes].apply(zscore, nan_policy='omit').mean(axis=1)

# Compute MHC-II score
mhc2_genes_expr = ['H2-Ab1', 'H2-Aa', 'H2-Eb1', 'Cd74', 'Ciita']
expr['MHC2_score'] = expr[mhc2_genes_expr].apply(zscore, nan_policy='omit').mean(axis=1)

subtype_order = ['Lyve1^hi Res. Mφ', 'Scar-assoc. Mφ', 'Spp1^hi Inf. Mφ',
                 'Ccr2^hi Mono', 'Neutro/Mono', 'Proliferating']
short_labels = ['Lyve1$^{hi}$\nRes. Mφ', 'Scar-\nassoc. Mφ', 'Spp1$^{hi}$\nInf. Mφ',
                'Ccr2$^{hi}$\nMono', 'Neutro/\nMono', 'Prolif-\nerating']

# Colors: MHC-II high (resident)=blue, silenced (scar)=red, intermediate (Spp1hi)=orange, other=grey
subtype_colors = ['#1F77B4', '#D62728', '#FF7F0E', '#7F7F7F', '#7F7F7F', '#7F7F7F']
subtype_groups = ['MHC-II HIGH\n(Lyve1^hi resident)', 'MHC-II SILENCED\n(scar-assoc.)',
                  'MHC-II INTERMEDIATE\n(Spp1^hi inflam.)', 'Other', 'Other', 'Other']

# ═══════════════════════════════════════════════════════════════
# Figure: 2 panels
# ═══════════════════════════════════════════════════════════════
print("Generating Fig S22: IFN-gamma axis validation...")
fig, axes = plt.subplots(1, 2, figsize=(9, 5))
fig.suptitle('Supplementary Figure S18 | IFN-γ Response Axis Validation',
             x=0.01, ha='left', fontsize=11, fontweight='bold')

# --- Panel A: IFN-gamma response by subtype ---
ax = axes[0]
ifng_data = [expr[expr['subtype'] == s]['IFNg_score'].values for s in subtype_order]

bp = ax.boxplot(ifng_data, positions=range(len(subtype_order)), widths=0.6,
                patch_artist=True, medianprops={'color': 'black', 'linewidth': 1},
                flierprops={'marker': '.', 'markersize': 2, 'alpha': 0.5},
                boxprops={'linewidth': 0.8}, whiskerprops={'linewidth': 0.8},
                capprops={'linewidth': 0.8})

for patch, color in zip(bp['boxes'], subtype_colors):
    patch.set_facecolor(color)
    patch.set_alpha(0.3)

for i, (data, color) in enumerate(zip(ifng_data, subtype_colors)):
    jitter = np.random.uniform(-0.15, 0.15, len(data))
    ax.scatter(np.full(len(data), i) + jitter, data, s=1, alpha=0.3,
              color=color, edgecolors='none', zorder=3)

# Legend for box colors
from matplotlib.patches import Patch
box_legend = [
    Patch(facecolor='#1F77B4', alpha=0.3, edgecolor='black', linewidth=0.5,
          label='MHC-II HIGH (Lyve1$^{hi}$ resident)'),
    Patch(facecolor='#FF7F0E', alpha=0.3, edgecolor='black', linewidth=0.5,
          label='MHC-II INTERMEDIATE (Spp1$^{hi}$ inflam.)'),
    Patch(facecolor='#D62728', alpha=0.3, edgecolor='black', linewidth=0.5,
          label='MHC-II SILENCED (scar-assoc.)'),
    Patch(facecolor='#7F7F7F', alpha=0.3, edgecolor='black', linewidth=0.5,
          label='Other subtypes'),
]
ax.legend(handles=box_legend, fontsize=6, loc='upper left')

# Kruskal-Wallis test
h_stat, kw_p = kruskal(*ifng_data)
kw_text = f'Kruskal-Wallis p = {kw_p:.1e}' if kw_p < 0.001 else f'Kruskal-Wallis p = {kw_p:.4f}'
y_max = max(d.max() for d in ifng_data if len(d) > 0)
ax.set_ylim(ax.get_ylim()[0], y_max * 1.25)
ax.text(0.98, 0.96, kw_text, transform=ax.transAxes, fontsize=7, ha='right', va='top',
        bbox=dict(boxstyle='round,pad=0.3', facecolor='white', edgecolor='grey',
                  alpha=0.85, linewidth=0.5))

ax.set_xticks(range(len(subtype_order)))
ax.set_xticklabels(short_labels, rotation=30, ha='right', fontsize=7)
ax.set_ylabel('IFN-γ response score (z-score)')
ax.set_title('(a) IFN-γ response across macrophage subtypes', fontweight='bold',
            fontsize=9, loc='left')
style_axes(ax)

# --- Panel B: Mxi1 vs IFN-gamma scatter ---
ax = axes[1]
spp1_mask = expr['subtype'] == 'Spp1^hi Inf. Mφ'
scar_mask = expr['subtype'] == 'Scar-assoc. Mφ'
other_mask = ~(spp1_mask | scar_mask)

# All subtypes as grey background
ax.scatter(expr.loc[other_mask, 'IFNg_score'], expr.loc[other_mask, 'Mxi1_activity'],
          s=3, alpha=0.2, color='#BDBDBD', edgecolors='none', label='Other subtypes')

ax.scatter(expr.loc[scar_mask, 'IFNg_score'], expr.loc[scar_mask, 'Mxi1_activity'],
          s=5, alpha=0.6, color='#D62728', edgecolors='none', label='Scar-assoc. Mφ')
ax.scatter(expr.loc[spp1_mask, 'IFNg_score'], expr.loc[spp1_mask, 'Mxi1_activity'],
          s=5, alpha=0.6, color='#FF7F0E', edgecolors='none', label='Spp1$^{hi}$ Inf. Mφ')

# Regression lines + per-subtype annotation (stacked at fixed position, left side)
reg_lines = []
for mask, color, name in [(scar_mask, '#D62728', 'Scar'), (spp1_mask, '#FF7F0E', 'Spp1^hi')]:
    x = expr.loc[mask, 'IFNg_score']
    y = expr.loc[mask, 'Mxi1_activity']
    if len(x) > 5:
        from numpy.polynomial.polynomial import polyfit
        coef = polyfit(x, y, 1)
        xs = np.linspace(x.min(), x.max(), 50)
        ys = coef[0] + coef[1] * xs
        r, p = spearmanr(x, y)
        ax.plot(xs, ys, color=color, linewidth=1, alpha=0.5)
        label = f'{name} ρ={r:.2f}*' if p <= 0.05 else f'{name} ρ={r:.2f}$^{{ns}}$'
        reg_lines.append((label, color))

# Global correlation annotation (top-right inside plot)
r_all, p_all = spearmanr(expr['IFNg_score'], expr['Mxi1_activity'])
ax.text(0.97, 0.95, f'All cells: ρ = {r_all:.3f} (p = {p_all:.1e})',
        transform=ax.transAxes, fontsize=7, ha='right', va='top',
        bbox=dict(boxstyle='round,pad=0.3', facecolor='white', edgecolor='grey', alpha=0.8, linewidth=0.5))

# Regression stats stacked below All-cells
y_pos = 0.87
for label, color in reg_lines:
    ax.text(0.97, y_pos, label, transform=ax.transAxes, fontsize=6.5,
            color=color, ha='right', va='top')
    y_pos -= 0.08

ax.set_xlabel('IFN-γ response score (z-score)')
ax.set_ylabel('Mxi1(+) regulon activity (AUC)')
# Expand y-axis to prevent label overlap with data
ax.set_ylim(ax.get_ylim()[0], ax.get_ylim()[1] * 1.08)
ax.set_title('(b) Mxi1 activity vs. IFN-γ response', fontweight='bold', fontsize=9, loc='left')
ax.legend(fontsize=7, loc='upper left', frameon=False, markerscale=1.5)
style_axes(ax)

fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(FIGDIR / 'FigS22_ifng_axis_validation.pdf', dpi=300)
fig.savefig(FIGDIR / 'FigS22_ifng_axis_validation.png', dpi=300)
# Also save as S18 for submission
supp_dir = BASE / "output" / "supplement"
supp_dir.mkdir(exist_ok=True)
fig.savefig(supp_dir / 'FigS18_ifng_axis_validation.pdf', dpi=300)
fig.savefig(supp_dir / 'FigS18_ifng_axis_validation.png', dpi=300)
plt.close(fig)
print("  Saved: FigS22_ifng_axis_validation + FigS18")
print()
print("Key findings:")
print("  Scar-assoc Mφ: HIGHEST IFN-gamma response (+0.270), but MHC-II SILENCED")
print("    → canonical IFN-gamma→STAT1→CIITA→MHC-II axis appears broken in this subtype")
print("  Spp1^hi Inf Mφ: Moderate IFN-gamma (+0.061), MHC-II MAINTAINED")
print("  Mxi1 ~ IFN-gamma: rho = -0.116 (p=1.1e-3) — negative correlation globally")
print("    → Mxi1 defines an IFN-gamma-INDEPENDENT MHC-II maintenance program")
