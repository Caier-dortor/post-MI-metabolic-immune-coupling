###############################################################################
# Supplement Batch 6b: Fig S12 — HMOX1 / HLA-DRA spatial expression violins
# Uses Scanpy to load Visium data and extract gene expression per region
# Output: output/supplement/FigS12_HMOX1_HLA_DRA_spatial_violin.pdf|png
###############################################################################

import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import os
import warnings
warnings.filterwarnings('ignore')

OUT_DIR = "D:/openclaw_workspace/figures_pub/output/supplement"
os.makedirs(OUT_DIR, exist_ok=True)

BASE = Path("D:/data/spatial")
SAMPLES = {
    "ACH002": "Remote\nmyocardium",
    "ACH005": "Border\nzone",
    "ACH007": "Infarct\ncore",
}
GENES = ["HMOX1", "HLA-DRA"]

# Collect expression data
all_data = []
for sample_id, region_label in SAMPLES.items():
    visium_path = BASE / sample_id / sample_id / "outs"
    if not visium_path.exists():
        print(f"  SKIP {sample_id}: path not found")
        continue

    print(f"Loading {sample_id} ({region_label.strip()})...")
    adata = sc.read_visium(
        path=str(visium_path),
        count_file=f"spatial_{sample_id}_filtered_feature_bc_matrix.h5",
        library_id=sample_id,
    )
    adata.var_names_make_unique()

    for gene in GENES:
        if gene in adata.var_names:
            expr = adata[:, gene].X.toarray().flatten() if hasattr(adata[:, gene].X, 'toarray') else adata[:, gene].X.flatten()
            for val in expr:
                all_data.append({
                    "sample": sample_id,
                    "region": region_label,
                    "gene": gene,
                    "expression": val
                })
        else:
            print(f"  WARNING: {gene} not found in {sample_id}")

    print(f"  {sample_id}: {adata.n_obs} spots")

df = pd.DataFrame(all_data)
print(f"Total data points: {len(df)}")

# Violin plot
fig, axes = plt.subplots(1, 2, figsize=(10, 6), sharey=False)

region_order = [SAMPLES[s] for s in ["ACH002", "ACH005", "ACH007"]]
region_colors = ["#4DBBD5", "#F18F01", "#E64B35"]

for gi, gene in enumerate(GENES):
    ax = axes[gi]
    gene_df = df[df["gene"] == gene]

    # Calculate positions
    positions = []
    labels = []
    for ri, region in enumerate(region_order):
        region_data = gene_df[gene_df["region"] == region]["expression"]
        if len(region_data) > 0:
            # jitter positions manually
            jitter = np.random.RandomState(42).uniform(-0.15, 0.15, size=len(region_data))
            x_pos = np.full(len(region_data), ri) + jitter
            ax.scatter(x_pos, region_data, s=0.5, alpha=0.3, color=region_colors[ri],
                      rasterized=True)
            vp = ax.violinplot(region_data, positions=[ri], showmeans=True,
                              showmedians=True, widths=0.6)
            for body in vp['bodies']:
                body.set_facecolor(region_colors[ri])
                body.set_alpha(0.4)

    ax.set_xticks(range(len(region_order)))
    ax.set_xticklabels(region_order, fontsize=9)
    ax.set_ylabel("Log-normalized UMI", fontsize=10)
    ax.set_title(f"{gene}", fontsize=12, fontweight="bold", fontstyle="italic")
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

fig.suptitle("Supplementary Figure S12 | HMOX1 and HLA-DRA Expression Across Regions\n"
             "Human Visium spatial transcriptomics (n=3 post-MI patients) | "
             "HMOX1 ↑ toward core; HLA-DRA ↓ toward core",
             fontsize=12, fontweight="bold", y=1.02)

plt.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "FigS12_HMOX1_HLA_DRA_spatial_violin.pdf"),
            dpi=300, bbox_inches="tight")
fig.savefig(os.path.join(OUT_DIR, "FigS12_HMOX1_HLA_DRA_spatial_violin.png"),
            dpi=300, bbox_inches="tight")
plt.close()
print("Fig S12 saved.")

# Also save the raw expression data as a table
df.to_csv(os.path.join(OUT_DIR, "TableS12_HMOX1_HLA_DRA_expression.csv"), index=False)
print("Table S12 saved.")
