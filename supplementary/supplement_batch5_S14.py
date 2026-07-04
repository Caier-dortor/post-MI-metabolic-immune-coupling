###############################################################################
# Supplement Batch 5a: Fig S14 — Full L-R communication chord diagram
# Uses all 55 significant L-R pairs
# Output: output/supplement/FigS14_LR_chord_diagram.pdf|png
###############################################################################

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import os

OUT_DIR = "D:/openclaw_workspace/figures_pub/output/supplement"
os.makedirs(OUT_DIR, exist_ok=True)

# Load significant L-R interactions
lr = pd.read_csv("D:/openclaw_workspace/figures_pub/output/CellChat/LR_interactions_significant.csv")

# Aggregate communication probability by source-target pair
lr_agg = lr.groupby(["source", "target"])["prob"].sum().reset_index()
lr_agg.columns = ["sender", "receiver", "total_prob"]

# Build adjacency matrix for all cell types
cell_types = sorted(set(list(lr_agg["sender"].unique()) + list(lr_agg["receiver"].unique())))
n = len(cell_types)
ct_to_idx = {ct: i for i, ct in enumerate(cell_types)}

adj = np.zeros((n, n))
for _, row in lr_agg.iterrows():
    i, j = ct_to_idx[row["sender"]], ct_to_idx[row["receiver"]]
    adj[i, j] = row["total_prob"]

# Color palette for cell types (grouped by lineage)
lineage_colors = {
    "Lyve1^hi Res. Mφ": "#E64B35",
    "Ccr2^hi Mono": "#4DBBD5",
    "Spp1^hi Inf. Mφ": "#00A087",
    "Scar-assoc. Mφ": "#3C5488",
    "Neutro/Mono": "#F39B7F",
    "Proliferating": "#8491B4",
    "Fibroblast": "#4DBBD5",
    "Cardiomyocyte": "#E41A1C",
    "Endothelial": "#00A087",
    "SmoothMuscle": "#B0B0B0",
    "Pericyte": "#B0B0B0",
    "Epicardial": "#C4961A",
    "Endocardial": "#F18F01",
    "Neutrophil": "#F39B7F",
    "T_Cell": "#3C5488",
    "Macrophage": "#C4961A",
}

colors = [lineage_colors.get(ct, "#999999") for ct in cell_types]

# Create chord diagram
fig, ax = plt.subplots(figsize=(14, 12), subplot_kw=dict(projection="polar"))

# Normalize for chord thickness
total_flow = adj.sum()
if total_flow > 0:
    adj_norm = adj / total_flow
else:
    adj_norm = adj

# Compute angles for each cell type on the circle
angles = np.linspace(0, 2 * np.pi, n, endpoint=False)
bar_width = 2 * np.pi / n * 0.8

# Draw outer ring segments (self-flow as bar height)
self_flow = np.array([adj_norm[i, i] for i in range(n)])
other_flow = np.array([adj_norm[i, :].sum() + adj_norm[:, i].sum() - 2*adj_norm[i, i] for i in range(n)])

# Draw chords — one per direction, colored by source cell type
# Probability range for alpha + linestyle scaling
max_prob = adj_norm[adj_norm > 0].max() if (adj_norm > 0).any() else 1e-10

for i in range(n):
    for j in range(n):
        if i == j:
            continue
        prob = adj_norm[i, j]
        if prob < 0.0005:  # threshold for visibility
            continue

        theta_i = angles[i]
        theta_j = angles[j]
        mid = (theta_i + theta_j) / 2
        if abs(theta_j - theta_i) > np.pi:
            mid += np.pi

        t = np.linspace(0, 1, 50)
        # Offset chord slightly outward from center for directional clarity
        offset = 0.03
        x = (1 - t) * np.cos(theta_i) + t * np.cos(theta_j) + offset * np.sin(np.pi * t) * np.cos(mid)
        y = (1 - t) * np.sin(theta_i) + t * np.sin(theta_j) + offset * np.sin(np.pi * t) * np.sin(mid)

        # Alpha: map prob to 0.15–0.9
        alpha = 0.15 + 0.75 * (prob / max_prob)
        # Linewidth: proportional to probability
        lw = 0.5 + 4 * (prob / max_prob)
        # Linestyle: solid for strong (top 50%), dashed for weak
        if prob >= 0.5 * max_prob:
            ls = '-'
        elif prob >= 0.2 * max_prob:
            ls = '--'
        else:
            ls = ':'

        # Color by source cell type
        src_color = colors[i]
        ax.plot(x, y, color=src_color, alpha=alpha, linewidth=lw, linestyle=ls,
                solid_capstyle='round')

# Draw outer ring bars
bars = ax.bar(angles, other_flow + 0.02, width=bar_width, bottom=0.85,
              color=colors, alpha=0.85, edgecolor="white", linewidth=0.5)

# Add cell type labels
for i, ct in enumerate(cell_types):
    theta = angles[i]
    # Shorten labels for display
    label = ct.replace("^hi", "").replace("_", " ")
    label = label.replace("Lyve1 Res. M", "Lyve1 Res.")
    label = label.replace("Spp1 Inf. M", "Spp1 Inf.")
    label = label.replace("Scar-assoc. M", "Scar-assoc.")
    label = label.replace("Ccr2 Mono", "Ccr2 Mono")
    if theta > np.pi:
        ha = "right"
        theta_text = theta
    else:
        ha = "left"
        theta_text = theta
    ax.annotate(label, xy=(theta, 1.08), fontsize=10, fontweight="bold",
                ha=ha, va="center",
                rotation=np.degrees(theta_text) if ha == "left" else np.degrees(theta_text) + 180,
                rotation_mode="anchor")

ax.set_ylim(0, 1.25)
ax.set_xticks([])
ax.set_yticks([])
ax.spines["polar"].set_visible(False)

fig.suptitle("Supplementary Figure S14 | Ligand-Receptor Communication Network\n"
             f"55 significant L-R pairs (FDR < 0.05) among {n} cell types | "
             "Arc thickness = sum of L-R communication probability",
             fontsize=12, fontweight="bold", x=0.01, ha='left')

# Top 3 sender-receiver pairs with ligand-receptor details (right side annotation)
top3_pairs = lr_agg.nlargest(3, "total_prob")
top3_lines = ["Top 3 pairs:"]
for _, row in top3_pairs.iterrows():
    # Get the top L-R pair within this sender-receiver pair
    sub = lr[(lr["source"] == row["sender"]) & (lr["target"] == row["receiver"])]
    if len(sub) > 0:
        best = sub.nlargest(1, "prob").iloc[0]
        s_short = row["sender"].replace("_", " ").replace("^hi", "")
        r_short = row["receiver"].replace("_", " ").replace("^hi", "")
        top3_lines.append(
            f'{s_short} → {r_short}: {best["ligand"]}-{best["receptor"]}'
        )
    else:
        top3_lines.append(f'{row["sender"]} → {row["receiver"]}')
top3_text = "\n".join(top3_lines)
fig.text(0.98, 0.88, top3_text, transform=fig.transFigure,
         fontsize=9, ha='right', va='top', family='serif',
         bbox=dict(boxstyle='round,pad=0.4', facecolor='white', edgecolor='grey',
                   alpha=0.85, linewidth=0.5))

fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(OUT_DIR, "FigS14_LR_chord_diagram.pdf"), dpi=300)
fig.savefig(os.path.join(OUT_DIR, "FigS14_LR_chord_diagram.png"), dpi=300)
print("Fig S14 saved.")

# Also save summary statistics
print(f"\nTotal L-R interactions: {len(lr_agg)}")
print(f"Total probability mass: {total_flow:.2f}")
top_5 = lr_agg.nlargest(5, "total_prob")
print("\nTop 5 sender→receiver pairs by total probability:")
for _, row in top_5.iterrows():
    print(f"  {row['sender']} → {row['receiver']}: {row['total_prob']:.2f}")
