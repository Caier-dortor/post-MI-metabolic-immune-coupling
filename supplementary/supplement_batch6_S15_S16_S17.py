###############################################################################
# Supplement Batch 6: Fig S15-S17 — L-R detail figures
# S15: Mφ→FB vs Mφ→CM comparison (top L-R pairs)
# S16: Scar-assoc. Mφ→FB detail (top 20 pairs barplot)
# S17: Immune crosstalk heatmap
# Output: output/supplement/FigS1[5-7]_*.pdf|png
###############################################################################

import pandas as pd
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')
import seaborn as sns
import numpy as np
import os

OUT_DIR = "D:/openclaw_workspace/figures_pub/output/supplement"
os.makedirs(OUT_DIR, exist_ok=True)

# Load L-R data
lr = pd.read_csv("D:/openclaw_workspace/figures_pub/output/CellChat/LR_immune_to_stroma.csv")

# Filter by q < 0.05 for significant pairs (use lr_q_value from R CellChat if available)
# The Python implementation has all pairs at p=0.0099; filter by prob > threshold instead
# Use top pairs by probability (prob > 0.5 as meaningful threshold)
lr["pair"] = lr["ligand"] + "–" + lr["receptor"]

# Immune MP source types
mp_sources = ["Spp1hi_Inf._Mphi", "Lyve1hi_Res._Mphi", "Ccr2hi_Mono",
              "Scar-assoc._Mphi", "Neutro_Mono"]

# ===========================================================================
# Fig S15: Mφ→Fibroblast vs Mφ→Cardiomyocyte L-R comparison
# ===========================================================================
print("=== Fig S15: Mφ→FB vs Mφ→CM L-R comparison ===")

# Top pairs from macrophage to Fibroblast and Cardiomyocyte
mp_to_fb = lr[(lr["source"].isin(mp_sources)) & (lr["target"] == "Fibroblast")]
mp_to_cm = lr[(lr["source"].isin(mp_sources)) & (lr["target"] == "Cardiomyocyte")]

# Get top pairs by max probability across MP sources
fb_top = mp_to_fb.groupby("pair")["prob"].max().nlargest(15).index
cm_top = mp_to_cm.groupby("pair")["prob"].max().nlargest(15).index
all_pairs = list(set(fb_top) | set(cm_top))

# Build comparison matrix
comparison_rows = []
for pair in all_pairs:
    fb_max = mp_to_fb[mp_to_fb["pair"] == pair]["prob"].max()
    cm_max = mp_to_cm[mp_to_cm["pair"] == pair]["prob"].max()
    fb_max = fb_max if pd.notna(fb_max) else 0
    cm_max = cm_max if pd.notna(cm_max) else 0
    # Only keep if at least one direction has prob > 1
    if fb_max > 1 or cm_max > 1:
        comparison_rows.append({
            "pair": pair,
            "Mφ→Fibroblast": fb_max,
            "Mφ→Cardiomyocyte": cm_max,
            "delta": fb_max - cm_max
        })

comp_df = pd.DataFrame(comparison_rows).sort_values("delta", ascending=False)

if len(comp_df) > 0:
    fig, ax = plt.subplots(figsize=(10, max(6, len(comp_df) * 0.4)))

    x = np.arange(len(comp_df))
    width = 0.35
    bars1 = ax.barh(x - width/2, comp_df["Mφ→Fibroblast"], width,
                     label="Mφ→Fibroblast", color="#E64B35", alpha=0.8)
    bars2 = ax.barh(x + width/2, comp_df["Mφ→Cardiomyocyte"], width,
                     label="Mφ→Cardiomyocyte", color="#4DBBD5", alpha=0.8)

    ax.set_yticks(x)
    ax.set_yticklabels(comp_df["pair"], fontsize=8, fontstyle="italic")
    ax.set_xlabel("Max communication probability")
    ax.set_title("Supplementary Figure S15 | Mφ→Fibroblast vs Mφ→Cardiomyocyte\n"
                 "Top L-R pairs from macrophage subtypes to stromal targets",
                 fontsize=11, fontweight="bold")
    ax.legend(loc="lower right", fontsize=9)
    ax.invert_yaxis()

    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "FigS15_LR_MP_to_FB_vs_CM.pdf"),
                dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(OUT_DIR, "FigS15_LR_MP_to_FB_vs_CM.png"),
                dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  Fig S15 saved ({len(comp_df)} pairs)")
else:
    print("  Fig S15: SKIPPED — no qualifying pairs")

# ===========================================================================
# Fig S16: Scar-assoc. Mφ→Fibroblast detail (top 20 pairs)
# ===========================================================================
print("=== Fig S16: Scar-assoc. Mφ→FB detail ===")

scar_to_fb = lr[(lr["source"] == "Scar-assoc._Mphi") & (lr["target"] == "Fibroblast")]
scar_top = scar_to_fb.nlargest(20, "prob")

if len(scar_top) > 0:
    fig, ax = plt.subplots(figsize=(8, max(6, len(scar_top) * 0.35)))

    colors = plt.cm.Reds(scar_top["prob"] / scar_top["prob"].max() * 0.7 + 0.3)
    bars = ax.barh(range(len(scar_top)), scar_top["prob"], color=colors, edgecolor="#CC0000", linewidth=0.3)

    ax.set_yticks(range(len(scar_top)))
    labels = [f"{row['ligand']}–{row['receptor']}" for _, row in scar_top.iterrows()]
    ax.set_yticklabels(labels, fontsize=8, fontstyle="italic")
    ax.set_xlabel("Communication probability")
    ax.set_title("Supplementary Figure S16 | Scar-assoc. Mφ→Fibroblast Signaling\n"
                 f"Top {len(scar_top)} L-R pairs | Scar-associated macrophage pro-fibrotic output",
                 fontsize=11, fontweight="bold")
    ax.invert_yaxis()

    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "FigS16_Scar_assoc_to_FB.pdf"),
                dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(OUT_DIR, "FigS16_Scar_assoc_to_FB.png"),
                dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  Fig S16 saved ({len(scar_top)} pairs)")
else:
    print("  Fig S16: SKIPPED — no qualifying pairs")

# ===========================================================================
# Fig S17: Immune crosstalk heatmap (aggregated L-R prob by source-target)
# ===========================================================================
print("=== Fig S17: Immune crosstalk heatmap ===")

# Filter to immune ↔ immune + immune → stroma
immune_types = mp_sources + ["Proliferating"]
stroma_types = ["Fibroblast", "Cardiomyocyte", "Endothelial", "SmoothMuscle",
                "Pericyte", "Endocardial", "Epicardial"]
all_relevant = immune_types + stroma_types

crosstalk = lr[lr["source"].isin(immune_types) & lr["target"].isin(all_relevant)]
crosstalk_agg = crosstalk.groupby(["source", "target"])["prob"].sum().reset_index()
crosstalk_agg.columns = ["sender", "receiver", "total_prob"]

# Pivot to matrix
heatmap_data = crosstalk_agg.pivot_table(
    index="sender", columns="receiver", values="total_prob", fill_value=0
)

# Ensure both axes have all types
all_types_ordered = immune_types + stroma_types
heatmap_data = heatmap_data.reindex(index=all_types_ordered, columns=all_types_ordered, fill_value=0)

# Clean up labels for display
def clean_label(s):
    return s.replace("_Mphi", " Mφ").replace("_", " ").replace("hi", "^hi")

heatmap_data.index = [clean_label(s) for s in heatmap_data.index]
heatmap_data.columns = [clean_label(s) for s in heatmap_data.columns]

# Remove all-zero rows/cols
heatmap_data = heatmap_data.loc[(heatmap_data > 0).any(axis=1), (heatmap_data > 0).any(axis=0)]

fig, ax = plt.subplots(figsize=(14, 8))
mask = heatmap_data == 0

sns.heatmap(heatmap_data, annot=True, fmt=".0f", cmap="YlOrRd",
            linewidths=0.5, linecolor="#EEEEEE", mask=mask,
            cbar_kws={"label": "Total communication probability", "shrink": 0.8},
            ax=ax)
ax.set_title("Supplementary Figure S17 | Immune Subtype Crosstalk Network\n"
             f"Summed L-R communication probability | "
             f"{len(heatmap_data)} senders × {len(heatmap_data.columns)} receivers",
             fontsize=11, fontweight="bold", pad=15)
ax.set_xlabel("Receiver", fontsize=10)
ax.set_ylabel("Sender", fontsize=10)
plt.xticks(rotation=45, ha="right", fontsize=8)
plt.yticks(fontsize=8)

plt.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "FigS17_immune_crosstalk_heatmap.pdf"),
            dpi=300, bbox_inches="tight")
fig.savefig(os.path.join(OUT_DIR, "FigS17_immune_crosstalk_heatmap.png"),
            dpi=300, bbox_inches="tight")
plt.close()
print(f"  Fig S17 saved")

print("\n=== Batch 6 complete: S15 + S16 + S17 ===")
