# -*- coding: utf-8 -*-
"""
Redraw Fig S19 with THREE panels (180 mm typeset):
- (a) Cross-platform paired bars (FIXED: staggered n-labels, decluttered C/D
      markers, legend in clear headroom)
- (b) Directional concordance summary
- (c) NEW: injury-model stratification (MI vs IR) of the Spp1^hi Inf. Mφ
      coupling in SORT-seq data, from results/revision/unified/
      sortseq_spp1hi_by_condition.csv  (MI rho=+0.465 n=56 p=3.1e-4;
      IR rho=+0.027 n=68 p=0.83)

Output:
- results/revision/figures/FigS19_cross_study_validation.{pdf,png}
- output/Frontiers/supplement/FigS19_cross_study_validation.{pdf,png}
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path

BASE = Path("D:/openclaw_workspace/figures_pub")
RESULTS = BASE / "results" / "revision"
UNIFIED = RESULTS / "unified"
FIGDIR = RESULTS / "figures"
FIGDIR.mkdir(parents=True, exist_ok=True)
SUPP_OUT = BASE / "output/Frontiers/supplement"
SUPP_OUT.mkdir(parents=True, exist_ok=True)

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


SUBTYPE_ORDER = ['Lyve1^hi Res. Mφ', 'Scar-assoc. Mφ', 'Spp1^hi Inf. Mφ',
                 'Ccr2^hi Mono', 'Neutro/Mono', 'Proliferating']
SUBTYPE_SHORT = ['Lyve1$^{hi}$\nRes. Mφ', 'Scar-assoc.\nMφ', 'Spp1$^{hi}$\nInf. Mφ',
                 'Ccr2$^{hi}$\nMono', 'Neutro/\nMono', 'Prolif-\nerating']

sortseq_df = pd.read_csv(UNIFIED / "sortseq_unified_coupling.csv")
gse214611_df = pd.read_csv(UNIFIED / "gse214611_unified_coupling.csv")
bycond_df = pd.read_csv(UNIFIED / "sortseq_spp1hi_by_condition.csv")


def canonicalize(label):
    label = str(label)
    if 'Lyve1' in label: return 'Lyve1^hi Res. Mφ'
    if 'Ccr2'  in label: return 'Ccr2^hi Mono'
    if 'Spp1'  in label: return 'Spp1^hi Inf. Mφ'
    if 'Scar'  in label: return 'Scar-assoc. Mφ'
    if 'Neutro' in label: return 'Neutro/Mono'
    if 'Prolif' in label: return 'Proliferating'
    return label


sortseq_df['subtype_disp'] = sortseq_df['subtype'].apply(canonicalize)
gse214611_df['subtype_disp'] = gse214611_df['subtype'].apply(canonicalize)

# ════════════════════════════════════════════════════════════════
print("Generating Fig S19 (a/b/c): Cross-study validation...")
fig, axes = plt.subplots(1, 3, figsize=(7.0866, 4.35),   # 180 x ~110 mm
                         gridspec_kw={'width_ratios': [1.7, 0.65, 0.65]})
fig.subplots_adjust(left=0.075, right=0.985, top=0.80, bottom=0.24, wspace=0.42)
fig.suptitle('Supplementary Figure S19 | Cross-Study Validation: SORT-seq (GSE146285) vs 10x (GSE214611)',
             x=0.01, ha='left', y=0.985, va='top', fontsize=11, fontweight='bold')

# ---------------- Panel A: paired bars ----------------
ax = axes[0]
x = np.arange(len(SUBTYPE_ORDER))
w = 0.35

sort_rho = [sortseq_df.loc[sortseq_df['subtype_disp'] == s, 'rho'].values[0] for s in SUBTYPE_ORDER]
sort_err = [[sortseq_df.loc[sortseq_df['subtype_disp'] == s, 'rho'].values[0] - sortseq_df.loc[sortseq_df['subtype_disp'] == s, 'ci_low'].values[0] for s in SUBTYPE_ORDER],
            [sortseq_df.loc[sortseq_df['subtype_disp'] == s, 'ci_high'].values[0] - sortseq_df.loc[sortseq_df['subtype_disp'] == s, 'rho'].values[0] for s in SUBTYPE_ORDER]]
sort_n = [int(sortseq_df.loc[sortseq_df['subtype_disp'] == s, 'n'].values[0]) for s in SUBTYPE_ORDER]

tenx_rho = [gse214611_df.loc[gse214611_df['subtype_disp'] == s, 'rho'].values[0] for s in SUBTYPE_ORDER]
tenx_err = [[gse214611_df.loc[gse214611_df['subtype_disp'] == s, 'rho'].values[0] - gse214611_df.loc[gse214611_df['subtype_disp'] == s, 'ci_low'].values[0] for s in SUBTYPE_ORDER],
            [gse214611_df.loc[gse214611_df['subtype_disp'] == s, 'ci_high'].values[0] - gse214611_df.loc[gse214611_df['subtype_disp'] == s, 'rho'].values[0] for s in SUBTYPE_ORDER]]
tenx_n = [int(gse214611_df.loc[gse214611_df['subtype_disp'] == s, 'n'].values[0]) for s in SUBTYPE_ORDER]

ax.bar(x - w/2, sort_rho, w, yerr=sort_err,
       color='#4472C4', edgecolor='white', linewidth=0.31,
       capsize=2, error_kw={'linewidth': 0.7, 'alpha': 0.7},
       label='SORT-seq (GSE146285)')
ax.bar(x + w/2, tenx_rho, w, yerr=tenx_err,
       color='#ED7D31', edgecolor='white', linewidth=0.31,
       capsize=2, error_kw={'linewidth': 0.7, 'alpha': 0.7},
       label='10x (GSE214611)')

# Concordance markers (C/D) above the taller whisker of each pair
for i, s in enumerate(SUBTYPE_ORDER):
    o, t = sort_rho[i], tenx_rho[i]
    conc = 'C' if o * t > 0 else 'D'
    color = '#2CA02C' if conc == 'C' else '#D62728'
    y_max = max(o + sort_err[1][i], t + tenx_err[1][i]) + 0.04
    ax.text(i, y_max, conc, ha='center', va='bottom',
            fontsize=11, fontweight='bold', color=color)

# n labels: one staggered row per platform (fixes the former 12-way overlap)
for i in range(len(SUBTYPE_ORDER)):
    ax.text(i - w/2, -0.16, 'n=%d' % sort_n[i], ha='center', va='top',
            fontsize=8, color='#4472C4')
    ax.text(i + w/2, -0.30, 'n=%d' % tenx_n[i], ha='center', va='top',
            fontsize=8, color='#ED7D31')

ax.set_xticks(x)
ax.set_xticklabels(SUBTYPE_SHORT, rotation=40, ha='right', fontsize=8)
ax.set_ylabel("Spearman ρ (CM score ~ MHC-II score)")
ax.axhline(y=0, color='grey', linestyle='--', linewidth=0.496)
# C/D meaning is defined in the manuscript legend -> no in-figure box needed
ax.legend(frameon=False, fontsize=8, loc='upper right')
ax.set_title('(a) Cross-platform replication\nof phagocytosis–MHC-II coupling',
             fontweight='bold', fontsize=9, loc='left')
ax.set_ylim(-0.44, 1.05)
style_axes(ax)

# ---------------- Panel B: concordance summary ----------------
ax = axes[1]
n_conc = sum(1 for o, t in zip(sort_rho, tenx_rho) if o * t > 0)
n_disc = len(SUBTYPE_ORDER) - n_conc
bars = ax.bar(['Concordant\n(same sign)', 'Discordant\n(opposite sign)'],
              [n_conc, n_disc],
              color=['#2CA02C', '#D62728'],
              edgecolor='white', linewidth=0.31, width=0.5)
for b, v in zip(bars, [n_conc, n_disc]):
    ax.text(b.get_x() + b.get_width()/2, b.get_height() + 0.3,
            f'{v}/{len(SUBTYPE_ORDER)}',
            ha='center', fontsize=11, fontweight='bold')
ax.set_ylabel("Number of subtypes")
ax.set_title('(b) Directional concordance', fontweight='bold', fontsize=9, loc='left')
ax.set_ylim(0, 6.4)

# Underneath: ambient-RNA caveat
caveat = ('Lyve1$^{hi}$ discordance traces to\n'
          'ambient CM mRNA on 10x platforms:\n'
          'CM ↔ nGenes ρ = -0.40 (10x) vs -0.64 (SORT-seq)\n'
          '\nSpp1$^{hi}$ coupling (ρ≈+0.31 → +0.08)\n'
          'replicates in direction; effect size\n'
          'shrinks with ambient contamination.')
ax.text(0.5, -0.28, caveat, transform=ax.transAxes, fontsize=8, ha='center', va='top',
        bbox=dict(boxstyle='round,pad=0.4', facecolor='#F8F8F8', edgecolor='grey',
                  alpha=0.85, linewidth=0.31))
style_axes(ax)

# ---------------- Panel C: MI vs IR stratified coupling (NEW) ----------------
ax = axes[2]
mi = bycond_df.loc[bycond_df['condition'] == 'MI'].iloc[0]
ir = bycond_df.loc[bycond_df['condition'] == 'IR'].iloc[0]

cx = np.array([0, 1])
c_rho = [mi['rho'], ir['rho']]
c_err = [[mi['rho'] - mi['ci_low'], ir['rho'] - ir['ci_low']],
         [mi['ci_high'] - mi['rho'], ir['ci_high'] - ir['rho']]]
ax.bar(cx, c_rho, 0.55, yerr=c_err,
       color=['#4472C4', '#B4C7E7'], edgecolor='white', linewidth=0.31,
       capsize=3, error_kw={'linewidth': 0.8, 'alpha': 0.8})

# significance + p annotations above whiskers
ax.text(0.08, mi['ci_high'] + 0.05, 'p = 3.1×10⁻⁴', ha='center', va='bottom',
        fontsize=8, fontweight='bold')
ax.text(1, ir['ci_high'] + 0.05, 'n.s.\n(p = 0.83)', ha='center', va='bottom',
        fontsize=8, color='#555555', linespacing=1.1)
# n inside x tick labels
ax.set_xticks(cx)
ax.set_xticklabels(['MI\n(n = %d)' % mi['n'], 'IR\n(n = %d)' % ir['n']], fontsize=8)
ax.set_ylabel('Spearman ρ')
ax.axhline(y=0, color='grey', linestyle='--', linewidth=0.496)
ax.set_title('(c) MI vs IR coupling\n(Spp1$^{hi}$, SORT-seq)',
             fontweight='bold', fontsize=9, loc='left')
ax.set_ylim(-0.30, 0.90)
style_axes(ax)

out_pdf = FIGDIR / 'FigS19_cross_study_validation.pdf'
out_png = FIGDIR / 'FigS19_cross_study_validation.png'
fig.savefig(out_pdf)
fig.savefig(out_png)
fig.savefig(SUPP_OUT / 'FigS19_cross_study_validation.pdf')
fig.savefig(SUPP_OUT / 'FigS19_cross_study_validation.png')
plt.close(fig)
print("Saved:", out_pdf)
print("MI  rho=%.3f n=%d p=%.2e | IR rho=%.3f n=%d p=%.2f"
      % (mi['rho'], mi['n'], mi['p'], ir['rho'], ir['n'], ir['p']))
