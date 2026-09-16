# Fix Fig S20 (sensitivity analysis): x-axis subtype labels overlapped in the
# 1x3 horizontal layout. Root cause: with ~27 pt spacing between categories,
# ANY multi-line rotated label is too wide (bbox = w*cos(t) + h*sin(t) > 27 pt
# for all practical t). Fix: switch to a 3x1 VERTICAL stack - each panel spans
# the full 180 mm width (~91 pt between categories), so full-length SINGLE-LINE
# horizontal labels fit without rotation.
# Output:
#   output/Frontiers/supplement/FigS20_sensitivity_analysis.pdf|png  (submission set)
#   results/revision/figures/FigS19_sensitivity_analysis.pdf|png     (working name)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path

BASE = Path("D:/openclaw_workspace/figures_pub")
RESULTS = BASE / "results" / "revision"
OUT_DIR = BASE / "output" / "Frontiers" / "supplement"

plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'Times', 'DejaVu Serif', 'serif'],
    'mathtext.fontset': 'custom',
    'mathtext.rm': 'Times New Roman',
    'mathtext.it': 'Times New Roman:italic',
    'mathtext.bf': 'Times New Roman:bold',
    'svg.fonttype': 'none',
    'pdf.fonttype': 42,
    'font.size': 8,
    'axes.titlesize': 9,
    'axes.labelsize': 8,
    'axes.linewidth': 0.8,
    'axes.spines.right': True,
    'axes.spines.top': True,
    'axes.titleweight': 'bold',
    'legend.frameon': False,
    'legend.fontsize': 8,
    'xtick.labelsize': 8,
    'ytick.labelsize': 8,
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

sns = pd.read_csv(RESULTS / 'sensitivity_analysis.csv')

SUBTYPE_PREFIX = ['Lyve1', 'Scar', 'Spp1', 'Ccr2', 'Neutro', 'Prolif']
st_order_idx = []
for pref in SUBTYPE_PREFIX:
    hit = [i for i, s in enumerate(sns['subtype']) if pref in s]
    assert len(hit) == 1, (pref, hit)
    st_order_idx.append(hit[0])

# Full-length single-line horizontal labels (fit easily at ~91 pt spacing)
ST_LABELS = ['Lyve1^hi Res. M\u03c6', 'Scar-assoc. M\u03c6', 'Spp1^hi Inf. M\u03c6',
             'Ccr2^hi Mono', 'Neutro/Mono', 'Proliferating']

fig, axes = plt.subplots(3, 1, figsize=(7.0866, 5.9), sharex=True)
fig.suptitle('Supplementary Figure S20 | Sensitivity Analysis: DEG Robustness Assessment',
             x=0.01, ha='left', fontsize=11, fontweight='bold')

# (a) Split-half overlap
ax = axes[0]
overlaps = [sns.iloc[i]['mean_overlap'] for i in st_order_idx]
stds = [sns.iloc[i]['std_overlap'] for i in st_order_idx]
ax.bar(range(6), overlaps, yerr=stds,
       color=['#4393C3' if v > 0.25 else '#D6604D' for v in overlaps],
       edgecolor='white', linewidth=0.31, capsize=3, error_kw={'linewidth': 1})
ax.set_ylabel("Mean overlap (top 100 DEGs)")
ax.set_title('(a) Split-half validation', fontweight='bold', fontsize=9, loc='left')
ax.set_ylim(0, 0.7)
ax.axhline(y=0.1, color='grey', linestyle=':', linewidth=0.496)
style_axes(ax)

# (b) Bootstrap sign consistency
ax = axes[1]
cons = [sns.iloc[i]['bootstrap_mean_sign_consistency'] for i in st_order_idx]
ax.bar(range(6), cons,
       color=['#4393C3' if v > 0.9 else '#D6604D' for v in cons],
       edgecolor='white', linewidth=0.31)
ax.set_ylabel("Sign consistency (500 bootstraps)")
ax.set_title('(b) Bootstrap gene-level stability', fontweight='bold', fontsize=9, loc='left')
ax.set_ylim(0.7, 1.05)
ax.axhline(y=0.9, color='grey', linestyle=':', linewidth=0.496)
style_axes(ax)

# (c) Permutation test
ax = axes[2]
pvals = [sns.iloc[i]['perm_empirical_p'] for i in st_order_idx]
neg_log_p = [-np.log10(max(p, 1e-5)) for p in pvals]
ax.bar(range(6), neg_log_p,
       color=['#D62728' if p < 0.05 else '#BDBDBD' for p in pvals],
       edgecolor='white', linewidth=0.31)
ax.set_ylabel(r"$-\log_{10}$(empirical p)")
ax.set_title('(c) Permutation test (DE signal)', fontweight='bold', fontsize=9, loc='left')
ax.axhline(y=-np.log10(0.05), color='grey', linestyle='--', linewidth=0.496, label='p = 0.05')
ax.legend(fontsize=8, frameon=False)
style_axes(ax)

ax.set_xticks(range(6))
ax.set_xticklabels(ST_LABELS, rotation=0, ha='center', fontsize=8)

fig.tight_layout(rect=[0, 0, 1, 0.965])

fig.savefig(OUT_DIR / 'FigS20_sensitivity_analysis.pdf', dpi=300)
fig.savefig(OUT_DIR / 'FigS20_sensitivity_analysis.png', dpi=300)
fig.savefig(RESULTS / 'figures' / 'FigS19_sensitivity_analysis.pdf', dpi=300)
fig.savefig(RESULTS / 'figures' / 'FigS19_sensitivity_analysis.png', dpi=300)
plt.close(fig)
print("Saved fixed S20 (3x1 vertical) to Frontiers/supplement + results/revision/figures.")
