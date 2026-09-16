"""
Fig6 Assembly: A(spatial) B(dominant) C(fixed bars) D(gene expr) E(L-R fibrosis)
Regenerates panels with fixed ordering and Panel C label fix.
"""
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'Times', 'DejaVu Serif', 'serif'],
    'mathtext.fontset': 'custom',
    'mathtext.rm': 'Times New Roman',
    'mathtext.it': 'Times New Roman:italic',
    'mathtext.bf': 'Times New Roman:bold',
    'pdf.fonttype': 42,
    'svg.fonttype': 'none',
})
import seaborn as sns
import scanpy as sc
import squidpy as sq
from matplotlib.gridspec import GridSpec
from matplotlib.colors import ListedColormap
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

BASE = Path("D:/data/spatial")
FIG6_DIR = Path("D:/openclaw_workspace/figures_pub/output/Fig6")
CELLCHAT_FIGS = Path("D:/openclaw_workspace/figures_pub/output/CellChat/figures")
FIG6_DIR.mkdir(parents=True, exist_ok=True)
SAMPLES = ["ACH002", "ACH005", "ACH007"]

# ── Colors & labels ──────────────────────────────────────────────────
IMMUNE_PATTERNS = {
    "Lyve1":  ("Lyve1^hi Res. Mφ", "#E64B35"),
    "Ccr2":   ("Ccr2^hi Mono",         "#4DBBD5"),
    "Spp1":   ("Spp1^hi Inf. Mφ",  "#00A087"),
    "Scar":   ("Scar-assoc. Mφ",   "#3C5488"),
    "Neutro/":("Neutro/Mono",          "#F39B7F"),
    "Proliferat": ("Proliferating",    "#8491B4"),
}

SAMPLE_LABELS = {
    "ACH002": "Remote\nmyocardium",
    "ACH005": "Border\nzone",
    "ACH007": "Infarct\ncore",
}

SHORT_LABELS = {
    "Lyve1^hi Res. Mφ": "Lyve1^hi",
    "Ccr2^hi Mono":         "Ccr2^hi",
    "Spp1^hi Inf. Mφ":  "Spp1^hi",
    "Scar-assoc. Mφ":   "Scar",
    "Neutro/Mono":          "Neutro",
    "Proliferating":        "Prolif",
}

def find_immune_columns(columns):
    mapping = {}
    for col in columns:
        col_clean = col.strip().replace('"', '')
        for pattern, (label, color) in IMMUNE_PATTERNS.items():
            if pattern in col_clean:
                mapping[col_clean] = (label, color)
                break
    return mapping

# ── Step 1: Load all deconvolution data ──────────────────────────────
print("Step 1: Loading data...")
all_deconv = {}
for sample_id in SAMPLES:
    deconv_csv = FIG6_DIR / f"deconvolution_{sample_id}.csv"
    prop_df = pd.read_csv(deconv_csv, index_col=0)
    prop_df.columns = [c.strip().replace('"', '') for c in prop_df.columns]
    immune_map = find_immune_columns(prop_df.columns)

    adata = sc.read_visium(
        path=str(BASE / sample_id / sample_id / "outs"),
        count_file=f"spatial_{sample_id}_filtered_feature_bc_matrix.h5",
        library_id=sample_id,
    )
    adata.var_names_make_unique()

    sp_barcodes = list(adata.obs_names)
    deconv_barcodes = prop_df.index.tolist()
    bc_map = {}
    for dbc in deconv_barcodes:
        dbc_clean = dbc.strip()
        if dbc_clean in sp_barcodes:
            bc_map[dbc_clean] = dbc_clean
        elif dbc_clean + "-1" in sp_barcodes:
            bc_map[dbc_clean] = dbc_clean + "-1"
        elif dbc_clean.endswith("-1") and dbc_clean[:-2] in sp_barcodes:
            bc_map[dbc_clean] = dbc_clean[:-2]

    for ct_raw, (ct_label, ct_color) in immune_map.items():
        col_name = f"sp_{ct_label}"
        adata.obs[col_name] = 0.0
        for dc_bc, sp_bc in bc_map.items():
            if sp_bc in adata.obs_names:
                adata.obs.loc[sp_bc, col_name] = float(prop_df.loc[dc_bc, ct_raw])

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    all_deconv[sample_id] = {
        'prop_df': prop_df, 'adata': adata, 'bc_map': bc_map,
        'immune_map': immune_map,
    }
    print(f"  {sample_id}: {len(bc_map)} spots, {len(immune_map)} immune subtypes")

# Collect present immune labels
present_labels = set()
for sample_id in SAMPLES:
    for _, (label, _) in all_deconv[sample_id]['immune_map'].items():
        present_labels.add(label)
immune_labels_ordered = [v[0] for v in IMMUNE_PATTERNS.values()]
present_labels = sorted(present_labels, key=lambda x: immune_labels_ordered.index(x) if x in immune_labels_ordered else 99)
immune_colors_dict = {v[0]: v[1] for v in IMMUNE_PATTERNS.values()}

# ── Step 2: Generate Panel A (immune spatial maps) ───────────────────
print("Step 2: Panel A - immune spatial maps")
n_ct = len(present_labels)
n_cols = 3

fig_a, axes_a = plt.subplots(n_ct, n_cols, figsize=(14, n_ct * 2.2 + 0.8),
                              gridspec_kw={'hspace': 0.3, 'wspace': 0.05})

for i, ct_label in enumerate(present_labels):
    for j, sample_id in enumerate(SAMPLES):
        ax = axes_a[i, j]
        info = all_deconv[sample_id]
        col_name = f"sp_{ct_label}"
        if col_name in info['adata'].obs.columns:
            all_vals = info['adata'].obs[col_name].values
            nonzero = all_vals[all_vals > 0]
            vmax = max(np.percentile(nonzero, 90), 0.03) if len(nonzero) > 10 else 0.05
            sq.pl.spatial_scatter(info['adata'], shape=None, color=col_name,
                                  ax=ax, size=0.5, cmap='Reds',
                                  vmin=0, vmax=vmax, colorbar=False)
            ax.set_aspect('auto')
        if i == 0:
            ax.set_title(SAMPLE_LABELS[sample_id].replace('\n', ' '), fontsize=10, fontweight='bold')
        if j == 0:
            ax.set_ylabel(SHORT_LABELS.get(ct_label, ct_label), fontsize=9, fontweight='bold')
        ax.set_xticklabels([]); ax.set_yticklabels([]); ax.set_xlabel('')

fig_a.subplots_adjust(left=0.02, right=0.98)
fig_a.suptitle('A  Immune Spatial Maps', x=0.01, ha='left', fontsize=12, fontweight='bold')
fig_a.savefig(FIG6_DIR / "Fig6A_immune_spatial.pdf", dpi=300, bbox_inches='tight')
fig_a.savefig(FIG6_DIR / "Fig6A_immune_spatial.png", dpi=600, bbox_inches='tight')
plt.close(fig_a)
print("  Saved: Fig6A")

# ── Step 3: Panel B - dominant immune type ──────────────────────────
print("Step 3: Panel B - dominant immune")
for j, sample_id in enumerate(SAMPLES):
    info = all_deconv[sample_id]
    immune_col_names = [f"sp_{label}" for _, (label, _) in info['immune_map'].items()]
    if immune_col_names:
        vals = info['adata'].obs[immune_col_names]
        dominant_idx = vals.values.argmax(axis=1)
        dominant_vals = vals.values.max(axis=1)
        info['adata'].obs['dominant_immune'] = [
            immune_col_names[i].replace('sp_', '') if dominant_vals[k] > 0.05 else 'Other'
            for k, i in enumerate(dominant_idx)
        ]

all_dominant_cats = set()
for sample_id in SAMPLES:
    info = all_deconv[sample_id]
    if 'dominant_immune' in info['adata'].obs.columns:
        all_dominant_cats.update(info['adata'].obs['dominant_immune'].unique())
all_dominant_cats.discard('Other')
dom_colors = {}
for ct in sorted(all_dominant_cats):
    dom_colors[ct] = immune_colors_dict.get(ct, "#DDDDDD")
dom_colors['Other'] = '#EEEEEE'

fig_b, axes_b = plt.subplots(1, 3, figsize=(14, 4.8), gridspec_kw={'wspace': 0.05})

for j, sample_id in enumerate(SAMPLES):
    ax = axes_b[j]
    info = all_deconv[sample_id]
    if 'dominant_immune' in info['adata'].obs.columns:
        cats = sorted(info['adata'].obs['dominant_immune'].unique())
        cat_colors = [dom_colors.get(c, '#DDDDDD') for c in cats]
        sq.pl.spatial_scatter(info['adata'], shape=None, color='dominant_immune',
                              ax=ax, size=0.5, palette=ListedColormap(cat_colors))
        ax.set_aspect('auto')
    ax.set_title(SAMPLE_LABELS[sample_id].replace('\n', ' '), fontsize=10, fontweight='bold')
    ax.set_xticklabels([]); ax.set_yticklabels([]); ax.set_xlabel('')

fig_b.subplots_adjust(left=0.02, right=0.98)
fig_b.suptitle('B  Dominant Immune Type', x=0.01, ha='left', fontsize=12, fontweight='bold')
fig_b.savefig(FIG6_DIR / "Fig6B_dominant_immune.pdf", dpi=300, bbox_inches='tight')
fig_b.savefig(FIG6_DIR / "Fig6B_dominant_immune.png", dpi=600, bbox_inches='tight')
plt.close(fig_b)
print("  Saved: Fig6B")

# ── Step 4: Panel C - CROSS-SAMPLE BAR CHART (FIXED group layout) ────
print("Step 4: Panel C - cross-sample bars (fixed labels)")

fig_c, ax_c = plt.subplots(figsize=(14, 4.3))

bar_width = 0.13
n_groups = len(SAMPLES)
n_bars = len(present_labels)
group_positions = np.arange(n_groups) * (n_bars + 0.8)  # spaced groups

for i, ct_label in enumerate(present_labels):
    means = []
    for sample_id in SAMPLES:
        info = all_deconv[sample_id]
        for ct_raw, (lbl, _) in info['immune_map'].items():
            if lbl == ct_label:
                means.append(np.nanmean(info['prop_df'][ct_raw].values))
                break
        else:
            means.append(0)

    offset = i * bar_width
    bars = ax_c.bar(group_positions + offset, means, bar_width,
                    color=immune_colors_dict[ct_label],
                    alpha=0.85, edgecolor='white', linewidth=0.3,
                    label=SHORT_LABELS.get(ct_label, ct_label))

# Group labels: only 3 sample names, no overlap
ax_c.set_xticks(group_positions + (n_bars - 1) * bar_width / 2)
ax_c.set_xticklabels([SAMPLE_LABELS[s].replace('\n', ' ') for s in SAMPLES],
                     fontsize=10, fontweight='bold')
ax_c.set_ylabel('Mean SPOTlight\nproportion', fontsize=10)
ax_c.spines['top'].set_visible(False)
ax_c.spines['right'].set_visible(False)

# Legend below, no overlap
ax_c.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15),
            ncol=3, fontsize=8, frameon=False)

fig_c.subplots_adjust(left=0.02, right=0.98)
fig_c.suptitle('C  Immune Subtype Proportions', x=0.01, ha='left', fontsize=12, fontweight='bold')
fig_c.savefig(FIG6_DIR / "Fig6C_cross_sample_bars.pdf", dpi=300, bbox_inches='tight')
fig_c.savefig(FIG6_DIR / "Fig6C_cross_sample_bars.png", dpi=600, bbox_inches='tight')
plt.close(fig_c)
print("  Saved: Fig6C (fixed)")

# ── Step 5: Panel D - HMOX1 + HLA-DRA gene expression ───────────────
print("Step 5: Panel D - gene expression")
GENE_PANEL = {'HMOX1': 'Hmox1', 'HLA-DRA': 'HLA-DR'}

fig_d, axes_d = plt.subplots(2, 3, figsize=(14, 6.3),
                               gridspec_kw={'hspace': 0.15, 'wspace': 0.05})

for gi, (gene, gname) in enumerate(GENE_PANEL.items()):
    for j, sample_id in enumerate(SAMPLES):
        ax = axes_d[gi, j]
        info = all_deconv[sample_id]
        if gene in info['adata'].var_names:
            expr = (info['adata'][:, gene].X.toarray().flatten()
                    if hasattr(info['adata'][:, gene].X, 'toarray')
                    else info['adata'][:, gene].X.flatten())
            info['adata'].obs[f'_tmp_{gene}'] = expr
            vmax_val = max(np.percentile(expr[expr > 0], 95) if (expr > 0).sum() > 0 else 0.5, 0.5)
            sq.pl.spatial_scatter(info['adata'], shape=None, color=f'_tmp_{gene}',
                                  ax=ax, size=0.5, cmap='Reds',
                                  vmin=0, vmax=vmax_val, colorbar=False)
            ax.set_aspect('auto')
        if gi == 0 and j == 0:
            ax.set_ylabel(gname, fontsize=9, fontweight='bold')
        if gi == 1 and j == 0:
            ax.set_ylabel(gname, fontsize=9, fontweight='bold')
        if gi == 0:
            ax.set_title(SAMPLE_LABELS[sample_id].replace('\n', ' '), fontsize=10, fontweight='bold')
        ax.set_xticklabels([]); ax.set_yticklabels([]); ax.set_xlabel('')

fig_d.subplots_adjust(left=0.02, right=0.98)
fig_d.suptitle('D  HMOX1 and HLA-DRA Expression', x=0.01, ha='left', fontsize=12, fontweight='bold')
fig_d.savefig(FIG6_DIR / "Fig6D_gene_expression.pdf", dpi=300, bbox_inches='tight')
fig_d.savefig(FIG6_DIR / "Fig6D_gene_expression.png", dpi=600, bbox_inches='tight')
plt.close(fig_d)
print("  Saved: Fig6D")

# ── Step 6: Panel E - L-R fibrosis heatmap ──────────────────────────
print("Step 6: Panel E - L-R fibrosis heatmap")

df = pd.read_csv("D:/openclaw_workspace/figures_pub/output/CellChat/LR_interactions_significant.csv")

mphi_types = ['Ccr2hi_Mono','Lyve1hi_Res._Mphi','Neutro_Mono',
              'Scar-assoc._Mphi','Spp1hi_Inf._Mphi','Proliferating']

mf = df[df['source'].isin(mphi_types) & (df['target'] == 'Fibroblast')]
top12_pairs = mf.groupby(['ligand','receptor'])['prob'].max().nlargest(12).index.tolist()

rows = []
for (lig, rec) in top12_pairs:
    row = {}
    for src in mphi_types:
        sub = mf[(mf['ligand']==lig) & (mf['receptor']==rec) & (mf['source']==src)]
        row[src] = sub['prob'].max() if len(sub) > 0 else np.nan
    row['pair'] = f"{lig}-{rec}"
    rows.append(row)
heatmap_data = pd.DataFrame(rows).set_index('pair')

# Short labels for x-axis
src_short = {'Ccr2hi_Mono': 'Ccr2^hi', 'Lyve1hi_Res._Mphi': 'Lyve1^hi',
             'Neutro_Mono': 'Neutro', 'Scar-assoc._Mphi': 'Scar',
             'Spp1hi_Inf._Mphi': 'Spp1^hi', 'Proliferating': 'Prolif'}
heatmap_data.columns = [src_short.get(c, c) for c in heatmap_data.columns]

fig_e, ax_e = plt.subplots(figsize=(14, 5.8))
mask = heatmap_data.isna()
sns.heatmap(heatmap_data, annot=True, fmt='.2f', cmap='Reds',
            linewidths=0.5, linecolor='white',
            mask=mask, ax=ax_e,
            cbar_kws={'label': 'Comm. Probability', 'shrink': 0.7},
            vmin=0, vmax=heatmap_data.max().max(),
            annot_kws={'fontsize': 7})
ax_e.set_title('')
ax_e.set_xlabel('Macrophage Subtype', fontsize=9)
ax_e.set_ylabel('')
ax_e.tick_params(axis='both', labelsize=8)
fig_e.subplots_adjust(left=0.02, right=0.98)
fig_e.suptitle('E  L–R Interactions: Mφ → Fibroblast', x=0.01, ha='left', fontsize=12, fontweight='bold')
fig_e.savefig(FIG6_DIR / "Fig6E_LR_fibrosis.pdf", dpi=300, bbox_inches='tight')
fig_e.savefig(FIG6_DIR / "Fig6E_LR_fibrosis.png", dpi=600, bbox_inches='tight')
plt.close(fig_e)
print("  Saved: Fig6E")

# ── Step 7: Composite Fig6 (A+B+C+D+E) ──────────────────────────────
print("Step 7: Composite Fig6 assembly")

fig_a_img = plt.imread(str(FIG6_DIR / "Fig6A_immune_spatial.png"))
fig_b_img = plt.imread(str(FIG6_DIR / "Fig6B_dominant_immune.png"))
fig_c_img = plt.imread(str(FIG6_DIR / "Fig6C_cross_sample_bars.png"))
fig_d_img = plt.imread(str(FIG6_DIR / "Fig6D_gene_expression.png"))
fig_e_img = plt.imread(str(FIG6_DIR / "Fig6E_LR_fibrosis.png"))

# Ratio: A(tall) + B(medium) + C(short) + D(medium-tall) + E(medium)
# Scale heights proportionally
h_ratios = [fig_a_img.shape[0]/fig_a_img.shape[1],
            fig_b_img.shape[0]/fig_b_img.shape[1],
            fig_c_img.shape[0]/fig_c_img.shape[1],
            fig_d_img.shape[0]/fig_d_img.shape[1],
            fig_e_img.shape[0]/fig_e_img.shape[1]]

total_h = sum(h_ratios)
# CR journal: max 175mm x 240mm = 6.89in x 9.45in
max_h = 8.5
panel_heights = [max_h * h / total_h for h in h_ratios]
heights = [0.08] + panel_heights  # title row + 5 panels
fig_h = sum(heights)

fig = plt.figure(figsize=(6.89, fig_h))
gs = GridSpec(6, 1, figure=fig, height_ratios=heights, hspace=0.12,
               left=0.02, right=0.98)

# Title row
ax_title = fig.add_subplot(gs[0])
ax_title.text(0.5, 0.5, 'Figure 6  |  Spatial Immune Landscape of Myocardial Infarction',
              fontsize=5, fontweight='bold', family='serif', va='center', ha='center')
ax_title.axis('off')

# Panel rows
for idx, img in enumerate([fig_a_img, fig_b_img, fig_c_img, fig_d_img, fig_e_img]):
    ax = fig.add_subplot(gs[idx + 1])
    ax.imshow(img)
    ax.axis('off')

fig.savefig(FIG6_DIR / "Fig6_composite.pdf", dpi=600, bbox_inches='tight')
fig.savefig(FIG6_DIR / "Fig6_composite.png", dpi=600, bbox_inches='tight')
plt.close(fig)
print("  Saved: Fig6_composite.pdf/png")

# ── Summary ─────────────────────────────────────────────────────────
print("\n" + "="*60)
print("FIG6 PANELS GENERATED (CORRECT ORDER: A-B-C-D-E)")
print("="*60)
for f in ['Fig6A_immune_spatial', 'Fig6B_dominant_immune', 'Fig6C_cross_sample_bars',
           'Fig6D_gene_expression', 'Fig6E_LR_fibrosis', 'Fig6_composite']:
    print(f"  {FIG6_DIR / f}.pdf")
