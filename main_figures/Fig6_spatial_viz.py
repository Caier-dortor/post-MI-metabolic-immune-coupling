"""
Fig6: Spatial mapping of immune subtypes on Visium.
Publication-quality spatial scatterplots for 6 immune subtypes + dominant map.
"""
import scanpy as sc
import squidpy as sq
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import warnings
import re

warnings.filterwarnings('ignore')
sc.settings.verbosity = 1

BASE = Path("D:/data/spatial")
FIG6_DIR = Path("D:/openclaw_workspace/figures_pub/output/Fig6")
FIG6_DIR.mkdir(parents=True, exist_ok=True)
SAMPLES = ["ACH002", "ACH005", "ACH007"]

# Immune subtype colors (consistent with Fig3-Fig5)
IMMUNE_PATTERNS = {
    "Lyve1": ("Lyve1^hi Res.", "#E64B35"),
    "Ccr2": ("Ccr2^hi Mono", "#4DBBD5"),
    "Spp1": ("Spp1^hi Inf.", "#00A087"),
    "Scar": ("Scar-assoc.", "#3C5488"),
    "Neutro/": ("Neutro/Mono", "#F39B7F"),
    "Proliferat": ("Prolif.", "#8491B4"),
}

SAMPLE_LABELS = {
    "ACH002": "Remote myocardium",
    "ACH005": "Border zone",
    "ACH007": "Infarct core",
}

# Map CSV column names to our short labels
def find_immune_columns(columns):
    """Match CSV columns to immune subtypes by pattern."""
    mapping = {}
    for col in columns:
        col_clean = col.strip().replace('"', '')
        for pattern, (label, color) in IMMUNE_PATTERNS.items():
            if pattern in col_clean:
                mapping[col_clean] = (label, color)
                break
    return mapping

all_deconv = {}
for sample_id in SAMPLES:
    deconv_csv = FIG6_DIR / f"deconvolution_{sample_id}.csv"
    if not deconv_csv.exists():
        print(f"WARNING: {deconv_csv} not found")
        continue

    print(f"\n{'='*60}")
    print(f"Processing: {sample_id}")

    prop_df = pd.read_csv(deconv_csv, index_col=0)
    # Clean column names
    prop_df.columns = [c.strip().replace('"', '') for c in prop_df.columns]
    print(f"  {prop_df.shape[0]} spots x {prop_df.shape[1]} cell types")

    # Find immune columns
    immune_map = find_immune_columns(prop_df.columns)
    print(f"  Immune subtypes found: {list(immune_map.keys())}")

    # Load spatial data
    adata = sc.read_visium(
        path=str(BASE / sample_id / sample_id / "outs"),
        count_file=f"spatial_{sample_id}_filtered_feature_bc_matrix.h5",
        library_id=sample_id,
    )
    adata.var_names_make_unique()

    # Match barcodes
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

    # Add proportions to AnnData
    for ct_raw, (ct_label, ct_color) in immune_map.items():
        col_name = f"sp_{ct_label}"
        adata.obs[col_name] = 0.0
        for dc_bc, sp_bc in bc_map.items():
            if sp_bc in adata.obs_names:
                adata.obs.loc[sp_bc, col_name] = float(prop_df.loc[dc_bc, ct_raw])

    # Normalize for gene expression visualization (Panel D)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    print(f"  Matched {len(bc_map)} spots")
    for ct_raw, (ct_label, _) in immune_map.items():
        mean_prop = prop_df[ct_raw].mean()
        print(f"    {ct_label}: mean={mean_prop:.4f}")

    # Check key genes for Panel D
    for g in ['HMOX1', 'HLA-DRA']:
        if g in adata.var_names:
            nz = (adata[:, g].X.toarray().flatten() > 0).sum() if hasattr(adata[:, g].X, 'toarray') else (adata[:, g].X.flatten() > 0).sum()
            print(f"    {g}: {nz}/{adata.n_obs} spots nonzero")

    all_deconv[sample_id] = {
        'prop_df': prop_df,
        'adata': adata,
        'bc_map': bc_map,
        'immune_map': immune_map,
    }

if len(all_deconv) != len(SAMPLES):
    print(f"\nERROR: Only {len(all_deconv)}/{len(SAMPLES)} samples available")
    exit(1)

# ── Build composite Figure 6 (A+B+C+D) ──────────────────────────
print("\nGenerating composite Fig6...")
immune_labels = [v[0] for v in IMMUNE_PATTERNS.values()]
immune_colors_dict = {v[0]: v[1] for v in IMMUNE_PATTERNS.values()}

# Find which immune subtypes are actually present across samples
present_labels = set()
for sample_id in SAMPLES:
    for _, (label, _) in all_deconv[sample_id]['immune_map'].items():
        present_labels.add(label)
present_labels = sorted(present_labels, key=lambda x: list(immune_labels).index(x) if x in immune_labels else 99)

n_ct = len(present_labels)
if n_ct == 0:
    print("No immune subtypes found!")
    exit(1)

from matplotlib.colors import ListedColormap
from matplotlib.gridspec import GridSpec

SPACER_H = 0.4

n_rows_A = n_ct          # 6: immune subtype maps
n_spacer1 = 1            # gap A→B
n_rows_B = 1             # 1: dominant map
n_spacer2 = 1            # gap B→D
n_rows_D = 2             # 2: HMOX1 + HLA-DRA
n_spacer3 = 1            # gap D→C
n_rows_C = 2             # 2: bar chart
n_total = n_rows_A + n_spacer1 + n_rows_B + n_spacer2 + n_rows_D + n_spacer3 + n_rows_C

ratios = ([2.0]*n_rows_A + [SPACER_H] + [1.8] +
          [SPACER_H] + [1.8, 1.8] + [SPACER_H] + [2.0, 2.0])
fig_h = 26
fig = plt.figure(figsize=(20, fig_h))
gs = GridSpec(n_total, 3, figure=fig, hspace=0.55, wspace=0.06,
              height_ratios=ratios)

# ── Panel A: Immune subtype spatial maps ────────────────────────
for i, ct_label in enumerate(present_labels):
    for j, sample_id in enumerate(SAMPLES):
        ax = fig.add_subplot(gs[i, j])
        info = all_deconv[sample_id]
        col_name = f"sp_{ct_label}"

        if col_name in info['adata'].obs.columns:
            all_vals = info['adata'].obs[col_name].values
            # Use 90th percentile of NONZERO values for color ceiling
            # SPOTlight proportions are 0–0.1 for most subtypes;
            # a global percentile gets dragged down by zeros
            nonzero = all_vals[all_vals > 0]
            if len(nonzero) > 10:
                vmax = max(np.percentile(nonzero, 90), 0.03)
            else:
                vmax = 0.05

            sq.pl.spatial_scatter(info['adata'], shape=None, color=col_name,
                                  ax=ax, size=0.7, cmap='Reds',
                                  vmin=0, vmax=vmax, colorbar=False)
            ax.set_aspect('auto')

        if i == 0:
            ax.set_title(SAMPLE_LABELS[sample_id], fontsize=12, fontweight='bold',
                        pad=10)
        if j == 0:
            ax.set_ylabel(ct_label, fontsize=10, fontweight='bold', rotation=90,
                         labelpad=20)
        ax.set_xticklabels([])
        ax.set_yticklabels([])
        ax.set_xlabel('')

# A label
fig.text(0.008, 0.988, 'A', fontsize=18, fontweight='bold', va='top', ha='left')

# ── Panel B: Dominant immune subtype per spot ───────────────────
all_dominant_cats = set()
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
        all_dominant_cats.update(info['adata'].obs['dominant_immune'].unique())

all_dominant_cats.discard('Other')
dom_colors = {ct: immune_colors_dict.get(ct, "#DDDDDD") for ct in all_dominant_cats}
dom_colors['Other'] = '#EEEEEE'

b_row = n_rows_A + n_spacer1
for j, sample_id in enumerate(SAMPLES):
    ax = fig.add_subplot(gs[b_row, j])
    info = all_deconv[sample_id]
    if 'dominant_immune' in info['adata'].obs.columns:
        cats = sorted(info['adata'].obs['dominant_immune'].unique())
        cat_colors = [dom_colors.get(c, '#DDDDDD') for c in cats]
        info['adata'].uns['dominant_immune_colors'] = cat_colors
        sq.pl.spatial_scatter(info['adata'], shape=None, color='dominant_immune',
                              ax=ax, size=0.7, palette=ListedColormap(cat_colors))
        ax.set_aspect('auto')
    if j == 0:
        ax.set_ylabel('Dominant', fontsize=10, fontweight='bold', rotation=90,
                      labelpad=20)
    ax.set_xticklabels([])
    ax.set_yticklabels([])
    ax.set_xlabel('')

# B label
fig.text(0.008, 0.465, 'B', fontsize=18, fontweight='bold', va='top', ha='left')

# ── Panel D: HMOX1 + HLA-DRA gene expression ────────────────────
GENE_PANEL = {'HMOX1': 'Hmox1 (heme oxygenase)', 'HLA-DRA': 'HLA-DR (MHC-II)'}

d_start = n_rows_A + n_spacer1 + n_rows_B + n_spacer2
for gi, (gene, gname) in enumerate(GENE_PANEL.items()):
    for j, sample_id in enumerate(SAMPLES):
        ax = fig.add_subplot(gs[d_start + gi, j])
        info = all_deconv[sample_id]
        if gene in info['adata'].var_names:
            expr = (info['adata'][:, gene].X.toarray().flatten()
                    if hasattr(info['adata'][:, gene].X, 'toarray')
                    else info['adata'][:, gene].X.flatten())
            info['adata'].obs[f'_tmp_{gene}'] = expr
            vmax = max(np.percentile(expr[expr > 0], 95) if (expr > 0).sum() > 0 else 0.5, 0.5)
            sq.pl.spatial_scatter(info['adata'], shape=None, color=f'_tmp_{gene}',
                                  ax=ax, size=0.7, cmap='Reds',
                                  vmin=0, vmax=vmax, colorbar=False)
            ax.set_aspect('auto')
        if gi == 0 and j == 0:
            ax.set_ylabel('HMOX1', fontsize=10, fontweight='bold', rotation=90,
                         labelpad=20)
        if gi == 1 and j == 0:
            ax.set_ylabel('HLA-DRA', fontsize=10, fontweight='bold', rotation=90,
                         labelpad=20)
        ax.set_xticklabels([])
        ax.set_yticklabels([])
        ax.set_xlabel('')

# D label
fig.text(0.008, 0.375, 'D', fontsize=18, fontweight='bold', va='top', ha='left')

# ── Panel C: Cross-sample summary bar chart ─────────────────────
prop_summary = []
for sample_id in SAMPLES:
    info = all_deconv[sample_id]
    for ct_raw, (ct_label, _) in info['immune_map'].items():
        vals = info['prop_df'][ct_raw].values
        prop_summary.append({
            'sample': SAMPLE_LABELS[sample_id],
            'sample_id': sample_id,
            'celltype': ct_label,
            'mean': np.nanmean(vals),
            'std': np.nanstd(vals),
            'sem': np.nanstd(vals) / np.sqrt((~np.isnan(vals)).sum()),
            'n_spots': (~np.isnan(vals)).sum(),
        })
summary_df = pd.DataFrame(prop_summary)
summary_df.to_csv(FIG6_DIR / "Fig6_immune_proportion_summary.csv", index=False)
print(f"Saved: Fig6_immune_proportion_summary.csv ({len(summary_df)} rows)")

c_start = n_rows_A + n_spacer1 + n_rows_B + n_spacer2 + n_rows_D + n_spacer3
ax_c = fig.add_subplot(gs[c_start:, :])
bar_width = 0.25
x_pos = []
for j, sample_id in enumerate(SAMPLES):
    info = all_deconv[sample_id]
    for i, (ct_raw, (ct_label, ct_color)) in enumerate(info['immune_map'].items()):
        pos = j * (len(info['immune_map']) + 1) + i
        x_pos.append(pos)
        mean_val = np.nanmean(info['prop_df'][ct_raw].values)
        ax_c.bar(pos, mean_val, bar_width, color=immune_colors_dict[ct_label],
                 alpha=0.85, edgecolor='white', linewidth=0.5)

ax_c.set_xticks(x_pos)
ax_c.set_xticklabels(immune_labels * 3, rotation=45, ha='right', fontsize=8)
ax_c.set_ylabel('Mean proportion\n(SPOTlight)', fontsize=11)
ax_c.spines['top'].set_visible(False)
ax_c.spines['right'].set_visible(False)

for j, sample_id in enumerate(SAMPLES):
    mid = j * (len(immune_labels) + 1) + (len(immune_labels) - 1) / 2
    ax_c.text(mid, -0.10, SAMPLE_LABELS[sample_id], ha='center', va='top',
              transform=ax_c.get_xaxis_transform(), fontsize=10, fontweight='bold',
              style='italic')

# C label
fig.text(0.008, 0.184, 'C', fontsize=18, fontweight='bold', va='top', ha='left')

# ── Legend for panels A–B (shared immune colors) ────────────────
legend_handles = [plt.Line2D([0], [0], marker='o', color='w', markerfacecolor=c,
                              markersize=8, label=l)
                  for l, c in immune_colors_dict.items() if l in present_labels]
fig.legend(handles=legend_handles, loc='lower center', ncol=n_ct,
           fontsize=9, frameon=False, bbox_to_anchor=(0.5, 0.012))

plt.subplots_adjust(left=0.05, right=0.99, top=0.978, bottom=0.045)
plt.savefig(FIG6_DIR / "Fig6_spatial_immune.pdf", dpi=300, bbox_inches='tight')
plt.savefig(FIG6_DIR / "Fig6_spatial_immune.png", dpi=300, bbox_inches='tight')
print("Saved: Fig6_spatial_immune")
plt.close()

print("\n=== Fig6 generation complete ===")
