###############################################################################
# Supplement Batch 5b: Fig S13 — GRN-based TF importance heatmap
# Uses SCENIC adjacencies (importance scores) for immune-relevant TFs
# Output: output/supplement/FigS13_GRN_TF_heatmap.pdf|png
###############################################################################

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import os

OUT_DIR = "D:/openclaw_workspace/figures_pub/output/supplement"
os.makedirs(OUT_DIR, exist_ok=True)

# Load filtered adjacencies (top 50 targets per TF)
adj = pd.read_csv("D:/openclaw_workspace/figures_pub/output/SCENIC/results/adjacencies_filtered.tsv", sep="\t")

# Focus on immune-relevant TFs that exist in the data
immune_tfs = [
    # Motif-validated regulons (12 regulons, 9 unique TFs)
    "Gata6", "Gata4", "Klf11", "Klf12", "E2f3",
    "Arntl", "Tcf7l1", "Mxi1", "Gatad1", "Glis2", "Zkscan17",
    # Immune TFs with edges but NO motif validation
    "Stat1", "Irf8", "Nfkb2",
]

available_tfs = [tf for tf in immune_tfs if tf in adj["TF"].unique()]
print(f"Available TFs: {len(available_tfs)}/{len(immune_tfs)}")
missing = set(immune_tfs) - set(available_tfs)
if missing:
    print(f"  Missing: {missing}")

# For each TF, get its top targets and importance scores
tf_data = {}
all_targets = set()
for tf in available_tfs:
    tf_rows = adj[adj["TF"] == tf].nlargest(15, "importance")
    tf_data[tf] = dict(zip(tf_rows["target"], tf_rows["importance"]))
    all_targets.update(tf_rows["target"])

# Build heatmap matrix: TFs × top targets
# Use union of all top-15 targets across selected TFs
target_list = sorted(all_targets)
heatmap_data = pd.DataFrame(index=target_list, columns=available_tfs)
for tf in available_tfs:
    for target, imp in tf_data[tf].items():
        heatmap_data.loc[target, tf] = imp

heatmap_data = heatmap_data.fillna(0).astype(float)

# Keep only targets that appear in >= 2 TFs (for visual clarity)
target_prevalence = (heatmap_data > 0).sum(axis=1)
heatmap_data = heatmap_data.loc[target_prevalence >= 2]
print(f"Targets in >=2 TFs: {len(heatmap_data)}")

# Cluster
row_linkage = sns.clustermap(heatmap_data, method="average", metric="euclidean",
                              figsize=(16, max(10, len(heatmap_data) * 0.3) + 0.5),
                              cmap="YlOrRd", cbar_pos=(0.02, 0.85, 0.03, 0.15),
                              linewidths=0.5, linecolor="#EEEEEE",
                              dendrogram_ratio=(0.15, 0.1))

row_linkage.ax_heatmap.set_title(
    "Supplementary Figure S13 | GRN-boosted TF Importance Heatmap\n"
    f"Top 15 targets per TF | {len(available_tfs)} immune-relevant TFs | "
    f"{len(heatmap_data)} shared targets shown\n"
    "Color = GRNBoost2 importance score | * = motif-validated regulon (cisTarget)",
    fontsize=11, fontweight="bold", pad=50)

# Annotate which TFs have motif validation
motif_validated = ["Gata6", "Gata4", "Klf11", "Klf12", "E2f3",
                   "Arntl", "Tcf7l1", "Mxi1", "Gatad1", "Glis2", "Zkscan17"]
xlabels = []
for tf in available_tfs:
    if tf in motif_validated:
        xlabels.append(f"{tf}*")
    elif tf == "Stat1":
        xlabels.append(f"{tf} (no motif)")
    elif tf == "Irf8":
        xlabels.append(f"{tf} (no motif)")
    elif tf == "Nfkb2":
        xlabels.append(f"{tf} (no motif)")
    else:
        xlabels.append(tf)

row_linkage.ax_heatmap.set_xticklabels(xlabels, fontsize=9, rotation=45, ha="right")
row_linkage.ax_heatmap.set_yticklabels(
    row_linkage.ax_heatmap.get_yticklabels(), fontsize=7, fontstyle="italic")

row_linkage.fig.savefig(os.path.join(OUT_DIR, "FigS13_GRN_TF_heatmap.pdf"),
                         dpi=300, bbox_inches="tight")
row_linkage.fig.savefig(os.path.join(OUT_DIR, "FigS13_GRN_TF_heatmap.png"),
                         dpi=300, bbox_inches="tight")
plt.close()
print("Fig S13 saved.")

# Print summary
print(f"\nTF summary:")
for tf in available_tfs:
    is_motif = tf in motif_validated
    n_targets = len(tf_data[tf])
    mean_imp = np.mean(list(tf_data[tf].values()))
    status = "MOTIF VALIDATED" if is_motif else "no motif"
    print(f"  {tf:12s} | {n_targets:3d} targets | mean importance {mean_imp:.2f} | {status}")
