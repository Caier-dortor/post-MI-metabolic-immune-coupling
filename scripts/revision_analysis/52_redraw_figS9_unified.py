#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Redraw Supplementary Fig. S9 (Hmox1 vs phagocytic burden) on the
revision-era UNIFIED coupling pipeline, so that the figure, its legend
and TableS23 all carry the same correlation values.

Data source (authoritative):
    results/revision/reference_immune.h5ad   (793 SORT-seq immune cells,
    6 subtypes; columns CM_score / MHC2_score / Hmox1_expr)

This is the same object and the same CM_score definition that produced
results/revision/unified/R2_efferocytosis_hypoxia.csv (= TableS23):

    Lyve1^hi Res. Mφ -0.4912 | Ccr2^hi Mono -0.2628 | Spp1^hi Inf. Mφ -0.4446
    Scar-assoc. Mφ   -0.2830 | Neutro/Mono   -0.1463 | Proliferating  -0.3530

Supersedes the FigS9 block in scripts/supplement_batch4_S9_S10_tables.R
(which used the pre-revision CM_score1 / 21-gene RDS scoring).
"""
import os
import shutil

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

ROOT = r"D:/openclaw_workspace/figures_pub"
H5 = os.path.join(ROOT, "results/revision/reference_immune.h5ad")
OUT_SRC = os.path.join(ROOT, "output/supplement")
OUT_FRONT = os.path.join(ROOT, "output/Frontiers/supplement")
os.makedirs(OUT_SRC, exist_ok=True)

SUBTYPES = ["Lyve1^hi Res. M\u03c6", "Ccr2^hi Mono", "Spp1^hi Inf. M\u03c6",
            "Scar-assoc. M\u03c6", "Neutro/Mono", "Proliferating"]
COND_ORDER = ["Sham", "IR", "MI"]
COND_COLORS = {"Sham": "#4DBBD5", "IR": "#E64B35", "MI": "#00A087"}

a = ad.read_h5ad(H5)
obs = a.obs

fig, axes = plt.subplots(2, 3, figsize=(12, 9))
axes = axes.ravel()

rho_tbl = []
for ax, st in zip(axes, SUBTYPES):
    sub = obs[obs.immune_subtype == st]
    x = sub["CM_score"].values.astype(float)
    y = sub["Hmox1_expr"].values.astype(float)
    rho, p = stats.spearmanr(x, y)
    rho_tbl.append((st, len(sub), rho, p))

    # scatter, coloured by condition
    for cd in COND_ORDER:
        m = (sub["condition"].values == cd)
        if m.sum() == 0:
            continue
        ax.scatter(x[m], y[m], s=7, alpha=0.55, linewidths=0,
                   color=COND_COLORS[cd], label=cd)

    # linear fit + 95% mean-confidence band (mirrors geom_smooth(method="lm"))
    if len(x) > 2 and np.ptp(x) > 0:
        n = len(x)
        slope, intercept = np.polyfit(x, y, 1)
        xs = np.linspace(x.min(), x.max(), 100)
        ys = slope * xs + intercept
        resid = y - (slope * x + intercept)
        s_err = np.sqrt(np.sum(resid ** 2) / (n - 2))
        Sxx = np.sum((x - x.mean()) ** 2)
        se = s_err * np.sqrt(1.0 / n + (xs - x.mean()) ** 2 / Sxx)
        tcrit = stats.t.ppf(0.975, n - 2)
        ax.fill_between(xs, ys - tcrit * se, ys + tcrit * se,
                        color="grey", alpha=0.18, linewidth=0)
        ax.plot(xs, ys, color="grey", linewidth=0.9)
    else:
        xs = None

    span_x = np.ptp(x) if np.ptp(x) > 0 else 1.0
    span_y = np.ptp(y) if np.ptp(y) > 0 else 1.0
    ax.set_xlim(x.min() - 0.05 * span_x, x.max() + 0.05 * span_x)
    ax.set_ylim(y.min() - 0.06 * span_y, y.max() + 0.10 * span_y)
    ax.text(x.min() - 0.03 * span_x,
            y.max() + 0.055 * span_y,
            f"rho = {rho:+.3f}", fontsize=9, fontweight="bold",
            ha="left", va="center")

    ax.set_title(st, fontsize=10, fontweight="bold")
    ax.set_facecolor("#FCFCFC")
    ax.grid(True, which="major", color="#E0E0E0", linewidth=0.4)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8)

for ax in axes[3:]:
    ax.set_xlabel("CM gene score (phagocytic footprint)", fontsize=9)
for ax in axes[::3]:
    ax.set_ylabel("Hmox1 (log-normalized)", fontsize=9)

handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=5,
                      color=COND_COLORS[c], label=c) for c in COND_ORDER]
fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
           fontsize=9, bbox_to_anchor=(0.5, -0.005))

fig.suptitle("Supplementary Figure S9 | Hmox1 vs Phagocytic Burden",
             fontsize=12, fontweight="bold", x=0.012, ha="left", y=0.985)
fig.text(0.012, 0.952,
         "Per-cell Spearman correlation | Hmox1 induction logic differs by subtype",
         fontsize=8.5, color="#555555", ha="left")

fig.tight_layout(rect=[0, 0.03, 1, 0.945])

pdf = os.path.join(OUT_SRC, "FigS9_Hmox1_CM_correlation.pdf")
png = os.path.join(OUT_SRC, "FigS9_Hmox1_CM_correlation.png")
fig.savefig(pdf, dpi=300)
fig.savefig(png, dpi=300)
fig.savefig(os.path.join(OUT_FRONT, "FigS9_Hmox1_CM_correlation.pdf"), dpi=300)
plt.close(fig)

print("saved:", pdf)
print("saved:", png)
print("\nunified-pipeline rho values now embedded in the figure:")
for st, n, rho, p in rho_tbl:
    print(f"  {st:20s} n={n:4d}  rho={rho:+.4f}  p={p:.3e}")
