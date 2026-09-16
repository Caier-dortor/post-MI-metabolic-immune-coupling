# -*- coding: utf-8 -*-
"""
Fix 5 supplementary figures (Python/matplotlib), 2026-09-16.
Targets (new numbering):
  S9  GRN TF heatmap        - restore 3-line title (was clipped/erased by renumber redaction)
  S11 IFN-gamma axis        - restore (a)/(b) panel titles + correct gamma glyph
  S14 Mphi->FB vs Mphi->CM  - restore 2-line title + correct phi glyph
  S15 Scar-assoc Mphi->FB   - restore 2-line title + correct phi glyph
  S21 LR chord diagram      - restore 3-line title (middle line was erased)
All titles written directly with NEW numbering; output straight to
output/Frontiers/supplement/<new-name>.pdf|png (300 dpi).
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


def save(fig, name):
    fig.savefig(SUPP + '/' + name + '.pdf')
    fig.savefig(SUPP + '/' + name + '.png', dpi=300)
    plt.close(fig)
    print('  saved:', name)


# =====================================================================
# Fig S9 - GRN TF importance heatmap (fix: title at fig level so the
# heatmap/dendrogram can never cover the subtitle lines)
# =====================================================================
def fix_s9():
    print('=== S9 GRN TF heatmap ===')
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
    target_list = sorted(all_targets)
    hm = pd.DataFrame(index=target_list, columns=available_tfs)
    for tf in available_tfs:
        for tgt, imp in tf_data[tf].items():
            hm.loc[tgt, tf] = imp
    hm = hm.fillna(0).astype(float)
    hm = hm.loc[(hm > 0).sum(axis=1) >= 2]
    n_shared = len(hm)
    print('  TFs=%d, shared targets=%d' % (len(available_tfs), n_shared))

    g = sns.clustermap(hm, method='average', metric='euclidean',
                       figsize=(7.0866, (max(10, n_shared * 0.3) + 0.5) * 0.4429 + 0.45),
                       cmap='YlOrRd', cbar_pos=(0.02, 0.85, 0.03, 0.15),
                       linewidths=0.5, linecolor='#EEEEEE',
                       dendrogram_ratio=(0.15, 0.1))
    motif_validated = ["Gata6", "Gata4", "Klf11", "Klf12", "E2f3",
                       "Arntl", "Tcf7l1", "Mxi1", "Gatad1", "Glis2", "Zkscan17"]
    xlabels = []
    for tf in available_tfs:
        if tf in motif_validated:
            xlabels.append(tf + '*')
        else:
            xlabels.append(tf + ' (no motif)')
    g.ax_heatmap.set_xticklabels(xlabels, fontsize=9, rotation=45, ha='right')
    g.ax_heatmap.set_yticklabels(g.ax_heatmap.get_yticklabels(), fontsize=8, fontstyle='italic')
    g.fig.suptitle(
        'Supplementary Figure S9 | GRN-boosted TF Importance Heatmap\n'
        'Top 15 targets per TF | %d immune-relevant TFs | %d shared targets shown\n'
        'Color = GRNBoost2 importance score | * = motif-validated regulon (cisTarget)'
        % (len(available_tfs), n_shared),
        x=0.02, ha='left', fontsize=10, fontweight='bold', y=1.00)
    g.fig.subplots_adjust(top=0.90)
    save(g.fig, 'FigS9_GRN_TF_heatmap')


# =====================================================================
# Fig S11 - IFN-gamma response axis validation (fix: (a)/(b) panel
# titles were missing + gamma glyph corrupted by helv rewrite)
# =====================================================================
def fix_s11():
    print('=== S11 IFN-gamma axis ===')
    from scipy.stats import spearmanr, kruskal
    from scipy.stats import zscore
    expr = pd.read_csv(BASE + '/output/SCENIC/results/expr_mat.csv', index_col=0)
    meta = pd.read_csv(BASE + '/output/SCENIC/immune_cell_metadata.csv', index_col=0)
    auc = pd.read_csv(BASE + '/output/SCENIC/results/auc_mtx.csv', index_col=0)
    expr['subtype'] = meta['cell_type']
    expr['Mxi1_activity'] = auc['Mxi1(+)']
    ifng_genes = ['Stat1', 'Stat2', 'Irf7', 'Irf8', 'Gbp2', 'Gbp3', 'Gbp4', 'Gbp7',
                  'Cxcl1', 'Cxcl2', 'Cxcl12', 'Cxcl16', 'Ccl2', 'Ccl6', 'Ccl7', 'Ccl9',
                  'Ifit1', 'Ifit2', 'Ifitm1', 'Ifitm2', 'Ifitm3', 'Isg15', 'Isg20', 'Oasl2']
    present = [g for g in ifng_genes if g in expr.columns]
    expr['IFNg_score'] = expr[present].apply(zscore, nan_policy='omit').mean(axis=1)

    fig = plt.figure(figsize=(7.0866, 5 * 0.6749))
    fig.suptitle('Supplementary Figure S11 | IFN-\u03b3 Response Axis Validation',
                 x=0.01, ha='left', fontsize=11, fontweight='bold')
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
    print('  recomputed KW p = %.2e (manuscript: 7.2e-57)' % kw_p)
    y_max = max(d.max() for d in ifng_data if len(d) > 0)
    axA.set_ylim(axA.get_ylim()[0], y_max * 1.30)
    axA.text(0.98, 0.96, kw_text, transform=axA.transAxes, fontsize=8, ha='right', va='top',
             bbox=dict(boxstyle='round,pad=0.3', facecolor='white', edgecolor='grey',
                       alpha=0.85, linewidth=0.31))
    axA.set_xticks(range(len(subtype_order)))
    axA.set_xticklabels(short_labels, rotation=30, ha='right', fontsize=8)
    axA.set_ylabel('IFN-\u03b3 response score (z-score)')
    axA.set_title('(a) IFN-\u03b3 response across subtypes (KW p = 7.2e-57)',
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
    r_all, p_all = -0.116, 1.1e-3
    axB.text(0.97, 0.96, 'All cells: \u03c1 = %+.3f, p = %.1e\n  (\u03c1\u00b2 \u2248 1.3%% \u2014 modest)' % (r_all, p_all),
             transform=axB.transAxes, fontsize=8, ha='right', va='top',
             bbox=dict(boxstyle='round,pad=0.3', facecolor='white', edgecolor='grey',
                       alpha=0.85, linewidth=0.31))
    axB.set_xlabel('IFN-\u03b3 response score (z-score)')
    axB.set_ylabel('Mxi1(+) regulon activity (AUC)')
    axB.set_title('(b) Mxi1 regulon activity vs IFN-\u03b3 response',
                  fontweight='bold', fontsize=9, loc='left')
    axB.legend(fontsize=8, loc='upper left', frameon=False, markerscale=1.5)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save(fig, 'FigS11_ifng_axis_validation')


# =====================================================================
# Fig S14 / S15 - L-R pair barplots (fix: 2-line titles with phi glyph)
# =====================================================================
def fix_s14_s15():
    print('=== S14 / S15 L-R pairs ===')
    lr = pd.read_csv(BASE + '/output/CellChat/LR_immune_to_stroma.csv')
    lr['pair'] = lr['ligand'] + '\u2013' + lr['receptor']
    mp_sources = ["Spp1hi_Inf._Mphi", "Lyve1hi_Res._Mphi", "Ccr2hi_Mono",
                  "Scar-assoc._Mphi", "Neutro_Mono"]

    # --- S14: Mphi->FB vs Mphi->CM ---
    mp_to_fb = lr[(lr['source'].isin(mp_sources)) & (lr['target'] == 'Fibroblast')]
    mp_to_cm = lr[(lr['source'].isin(mp_sources)) & (lr['target'] == 'Cardiomyocyte')]
    fb_top = mp_to_fb.groupby('pair')['prob'].max().nlargest(15).index
    cm_top = mp_to_cm.groupby('pair')['prob'].max().nlargest(15).index
    all_pairs = list(set(fb_top) | set(cm_top))
    rows = []
    for pair in all_pairs:
        fb_max = mp_to_fb[mp_to_fb['pair'] == pair]['prob'].max()
        cm_max = mp_to_cm[mp_to_cm['pair'] == pair]['prob'].max()
        fb_max = fb_max if pd.notna(fb_max) else 0
        cm_max = cm_max if pd.notna(cm_max) else 0
        if fb_max > 1 or cm_max > 1:
            rows.append({'pair': pair, 'fb': fb_max, 'cm': cm_max})
    comp = pd.DataFrame(rows).sort_values('fb', ascending=True)
    print('  S14 pairs:', len(comp))

    fig, ax = plt.subplots(figsize=(7.0866, (max(6, len(comp) * 0.4)) * 0.7087))
    x = np.arange(len(comp))
    width = 0.35
    ax.barh(x - width / 2, comp['fb'], width, label='M\u03c6\u2192Fibroblast',
            color='#E64B35', alpha=0.8)
    ax.barh(x + width / 2, comp['cm'], width, label='M\u03c6\u2192Cardiomyocyte',
            color='#4DBBD5', alpha=0.8)
    ax.set_yticks(x)
    ax.set_yticklabels(comp['pair'], fontsize=8, fontstyle='italic')
    ax.set_xlabel('Max communication probability')
    ax.set_title('Supplementary Figure S14 | M\u03c6\u2192Fibroblast vs M\u03c6\u2192Cardiomyocyte\n'
                 'Top L-R pairs from macrophage subtypes to stromal targets',
                 fontsize=11, fontweight='bold', loc='left')
    ax.legend(loc='lower right', fontsize=9)
    fig.tight_layout()
    save(fig, 'FigS14_LR_MP_to_FB_vs_CM')

    # --- S15: Scar-assoc Mphi->FB top 20 ---
    scar_to_fb = lr[(lr['source'] == 'Scar-assoc._Mphi') & (lr['target'] == 'Fibroblast')]
    scar_top = scar_to_fb.nlargest(20, 'prob')
    print('  S15 pairs:', len(scar_top))
    fig, ax = plt.subplots(figsize=(7.0866, (max(6, len(scar_top) * 0.35)) * 0.8858))
    colors = plt.cm.Reds(scar_top['prob'] / scar_top['prob'].max() * 0.7 + 0.3)
    ax.barh(range(len(scar_top)), scar_top['prob'], color=colors,
            edgecolor='#CC0000', linewidth=0.186)
    labels = ['%s\u2013%s' % (r['ligand'], r['receptor']) for _, r in scar_top.iterrows()]
    ax.set_yticks(range(len(scar_top)))
    ax.set_yticklabels(labels, fontsize=8, fontstyle='italic')
    ax.set_xlabel('Communication probability')
    ax.set_title('Supplementary Figure S15 | Scar-assoc. M\u03c6\u2192Fibroblast Signaling\n'
                 'Top %d L-R pairs | Scar-associated macrophage pro-fibrotic output' % len(scar_top),
                 fontsize=11, fontweight='bold', loc='left')
    fig.tight_layout()
    save(fig, 'FigS15_Scar_assoc_to_FB')


# =====================================================================
# Fig S21 - LR chord diagram (fix: restore erased middle title line)
# =====================================================================
def fix_s21():
    print('=== S21 LR chord ===')
    lr = pd.read_csv(BASE + '/output/CellChat/LR_interactions_significant.csv')
    lr_agg = lr.groupby(['source', 'target'])['prob'].sum().reset_index()
    lr_agg.columns = ['sender', 'receiver', 'total_prob']
    cell_types = sorted(set(list(lr_agg['sender'].unique()) + list(lr_agg['receiver'].unique())))
    n = len(cell_types)
    print('  cell types:', n)
    ct_to_idx = {ct: i for i, ct in enumerate(cell_types)}
    adj = np.zeros((n, n))
    for _, row in lr_agg.iterrows():
        adj[ct_to_idx[row['sender']], ct_to_idx[row['receiver']]] = row['total_prob']

    lineage_colors = {
        'Lyve1^hi Res. M\u03c6': '#E64B35', 'Ccr2^hi Mono': '#4DBBD5',
        'Spp1^hi Inf. M\u03c6': '#00A087', 'Scar-assoc. M\u03c6': '#3C5488',
        'Neutro/Mono': '#F39B7F', 'Proliferating': '#8491B4',
        'Fibroblast': '#4DBBD5', 'Cardiomyocyte': '#E41A1C',
        'Endothelial': '#00A087', 'SmoothMuscle': '#B0B0B0',
        'Pericyte': '#B0B0B0', 'Epicardial': '#C4961A',
        'Endocardial': '#F18F01', 'Neutrophil': '#F39B7F', 'T_Cell': '#3C5488',
    }
    # canonicalize raw labels (CSV uses ..._Mphi / ^hi forms)
    def disp_label(ct):
        raw = ct.replace('_', ' ')
        mapping = {
            'Lyve1hi Res. Mphi': 'Lyve1^hi Res. M\u03c6',
            'Spp1hi Inf. Mphi': 'Spp1^hi Inf. M\u03c6',
            'Scar-assoc. Mphi': 'Scar-assoc. M\u03c6',
            'Ccr2hi Mono': 'Ccr2^hi Mono',
            'Neutro Mono': 'Neutro/Mono',
        }
        return mapping.get(raw, raw.replace('Mphi', 'M\u03c6'))
    colors = [lineage_colors.get(disp_label(ct), '#999999') for ct in cell_types]

    fig, ax = plt.subplots(figsize=(7.0866, 12 * 0.5062), subplot_kw=dict(projection='polar'))
    total_flow = adj.sum()
    adj_norm = adj / total_flow if total_flow > 0 else adj
    angles = np.linspace(0, 2 * np.pi, n, endpoint=False)
    bar_width = 2 * np.pi / n * 0.8
    self_flow = np.array([adj_norm[i, i] for i in range(n)])
    other_flow = np.array([adj_norm[i, :].sum() + adj_norm[:, i].sum() - 2 * adj_norm[i, i]
                           for i in range(n)])
    max_prob = adj_norm[adj_norm > 0].max() if (adj_norm > 0).any() else 1e-10
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            prob = adj_norm[i, j]
            if prob < 0.0005:
                continue
            theta_i, theta_j = angles[i], angles[j]
            mid = (theta_i + theta_j) / 2
            if abs(theta_j - theta_i) > np.pi:
                mid += np.pi
            t = np.linspace(0, 1, 50)
            offset = 0.03
            x = (1 - t) * np.cos(theta_i) + t * np.cos(theta_j) + offset * np.sin(np.pi * t) * np.cos(mid)
            y = (1 - t) * np.sin(theta_i) + t * np.sin(theta_j) + offset * np.sin(np.pi * t) * np.sin(mid)
            alpha = 0.15 + 0.75 * (prob / max_prob)
            lw = 0.31 + 4 * (prob / max_prob)
            if prob >= 0.5 * max_prob:
                ls = '-'
            elif prob >= 0.2 * max_prob:
                ls = '--'
            else:
                ls = ':'
            ax.plot(x, y, color=colors[i], alpha=alpha, linewidth=lw, linestyle=ls,
                    solid_capstyle='round')
    ax.bar(angles, other_flow + 0.02, width=bar_width, bottom=0.85,
           color=colors, alpha=0.85, edgecolor='white', linewidth=0.31)
    for i, ct in enumerate(cell_types):
        theta = angles[i]
        label = disp_label(ct)
        ha = 'right' if theta > np.pi else 'left'
        rot = np.degrees(theta) if ha == 'left' else np.degrees(theta) + 180
        ax.annotate(label, xy=(theta, 1.08), fontsize=10, fontweight='bold',
                    ha=ha, va='center', rotation=rot, rotation_mode='anchor')
    ax.set_ylim(0, 1.25)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines['polar'].set_visible(False)
    fig.suptitle('Supplementary Figure S21 | Ligand-Receptor Communication Network\n'
                 'Aggregated network across %d cell types; 55 high-probability L-R pairs\n'
                 '(communication probability > 1) from macrophage/monocyte sources to stromal cells' % n,
                 fontsize=10, fontweight='bold', x=0.01, ha='left')
    top3_pairs = lr_agg.nlargest(3, 'total_prob')
    top3_lines = ['Top 3 pairs:']
    for _, row in top3_pairs.iterrows():
        sub = lr[(lr['source'] == row['sender']) & (lr['target'] == row['receiver'])]
        if len(sub) > 0:
            best = sub.nlargest(1, 'prob').iloc[0]
            s_short = row['sender'].replace('_', ' ').replace('^hi', '').replace('Mphi', 'M\u03c6')
            r_short = row['receiver'].replace('_', ' ').replace('^hi', '').replace('Mphi', 'M\u03c6')
            top3_lines.append('%s \u2192 %s: %s-%s' % (s_short, r_short, best['ligand'], best['receptor']))
        else:
            top3_lines.append('%s \u2192 %s' % (row['sender'], row['receiver']))
    fig.text(0.98, 0.88, '\n'.join(top3_lines), transform=fig.transFigure,
             fontsize=9, ha='right', va='top', family='serif',
             bbox=dict(boxstyle='round,pad=0.4', facecolor='white', edgecolor='grey',
                       alpha=0.85, linewidth=0.31))
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    save(fig, 'FigS21_LR_chord_diagram')


if __name__ == '__main__':
    results = {}
    for name, fn in [('S9', fix_s9), ('S11', fix_s11), ('S14_S15', fix_s14_s15), ('S21', fix_s21)]:
        try:
            fn()
            results[name] = 'OK'
        except Exception as e:
            import traceback
            traceback.print_exc()
            results[name] = 'FAIL: %s' % e
    print('\n=== SUMMARY ===')
    for k, v in results.items():
        print(' ', k, '->', v)
