# -*- coding: utf-8 -*-
"""Fig 6 — 180 mm (Frontiers double-column) re-typesetting.

Why a rewrite instead of rescaling the old composite
----------------------------------------------------
The previous Fig6_composite.pdf was assembled at 14 in (1008 pt) wide by
`rebuild_fig6_composite.py`, placing panels B-E at *half* width (~473 pt) from
source pages ~1000 pt wide.  Effective font = 10 pt x 0.43 = 4.3 pt, and after
the journal scales 1008 pt -> 510.24 pt (180 mm) the smallest span measured
1.79 pt (audit_fig_fonts.py).  100% of spans failed the 8 pt minimum.

Matplotlib/ggplot font sizes are absolute points and do NOT scale with the
canvas, so the fix is to author every panel directly at its final on-page size
with every text spec >= 8 pt.  Font sizes below are therefore literal.

Two more defects fixed while regenerating
-----------------------------------------
1. `sq.pl.spatial_scatter` stamped the Visium `library_id` ("spatial2") as a
   stray rotated label on every map.  Panels A/B/D now use a direct matplotlib
   scatter of `adata.obsm['spatial']` - identical point layout, no stray text.
2. Panel E annotation font was 7 pt (below the 8 pt floor) -> now 8 pt.

Output: 510.24 x 680 pt (180 x 240 mm) vector PDF + 600 dpi PNG/JPG,
matching the house style of Fig 1-5 (10 pt figure title, 8 pt subtitle,
9.5 pt panel headers).
"""
from __future__ import annotations

import shutil
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "DejaVu Serif", "serif"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Times New Roman",
    "mathtext.it": "Times New Roman:italic",
    "mathtext.bf": "Times New Roman:bold",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
})
import scanpy as sc  # noqa: E402

warnings.filterwarnings("ignore")
sc.settings.verbosity = 0

# ── paths ────────────────────────────────────────────────────────────────────
BASE = Path("D:/data/spatial")
FIG6_DIR = Path("D:/openclaw_workspace/figures_pub/output/Fig6")
FRONTIERS = Path("D:/openclaw_workspace/figures_pub/output/Frontiers")
LR_CSV = Path("D:/openclaw_workspace/figures_pub/output/CellChat/LR_interactions_significant.csv")
FIG6_DIR.mkdir(parents=True, exist_ok=True)

SAMPLES = ["ACH002", "ACH005", "ACH007"]
SAMPLE_LABELS = {           # short forms - full names would clip at 8 pt in ~79 pt maps
    "ACH002": "Remote",
    "ACH005": "Border zone",
    "ACH007": "Infarct core",
}
SAMPLE_LONG = {
    "ACH002": "Remote myocardium",
    "ACH005": "Border zone",
    "ACH007": "Infarct core",
}

IMMUNE_PATTERNS = {
    "Lyve1":      ("Lyve1^hi Res. M\u03c6", "#E64B35"),
    "Ccr2":       ("Ccr2^hi Mono",          "#4DBBD5"),
    "Spp1":       ("Spp1^hi Inf. M\u03c6",  "#00A087"),
    "Scar":       ("Scar-assoc. M\u03c6",   "#3C5488"),
    "Neutro/":    ("Neutro/Mono",           "#F39B7F"),
    "Proliferat": ("Proliferating",         "#8491B4"),
}
SHORT_LABELS = {
    "Lyve1^hi Res. M\u03c6": "Lyve1^hi",
    "Ccr2^hi Mono":          "Ccr2^hi",
    "Spp1^hi Inf. M\u03c6":  "Spp1^hi",
    "Scar-assoc. M\u03c6":   "Scar",
    "Neutro/Mono":           "Neutro",
    "Proliferating":         "Prolif",
}

# ── type scale (absolute pt, >= 8) ───────────────────────────────────────────
FS_TITLE = 10.0     # figure title   (house style: Fig 1-5 use 10 pt)
FS_SUB = 8.2        # figure subtitle
FS_HEAD = 9.5       # panel header   ("A  Immune Spatial Maps")
FS = 8.2            # everything else (8.2 not 8.0: PDF stores sizes as float32,
                    # so a literal 8.0 can round to 7.9999995 and trip the floor)

# ── page geometry: 180 x 240 mm ──────────────────────────────────────────────
TARGET_W_PT = 180.0 / 25.4 * 72.0        # 510.236 pt
H_PT = 680.0                             # 240 mm  (Fig 1-5 are all 680 pt)
PAGE_W_IN = TARGET_W_PT / 72.0           # 7.087 in
PAGE_H_IN = H_PT / 72.0                  # 9.444 in

MARGIN_X = 4.0
MARGIN_TOP = 4.0
MARGIN_BOT = 4.0
TITLE_H = 30.0
GAP_Y = 6.0
GAP_X = 6.0

H_A, H_BC, H_DE = 296.0, 130.0, 204.0
TOPPAD = 22.0   # must clear the row's panel header, which sits at y_row+6
CONTENT_TOP = MARGIN_TOP + TITLE_H
Y_A = CONTENT_TOP
Y_BC = Y_A + H_A + GAP_Y
Y_DE = Y_BC + H_BC + GAP_Y
assert abs((Y_DE + H_DE + MARGIN_BOT) - H_PT) < 1e-6, Y_DE + H_DE

INNER = TARGET_W_PT - 2 * MARGIN_X          # 502.236
HALF = (INNER - GAP_X) / 2.0                # 248.118
LEFT_X = MARGIN_X
RIGHT_X = MARGIN_X + HALF + GAP_X


def rect(x_pt: float, y_pt: float, w_pt: float, h_pt: float):
    """Axes rect in figure fraction; y_pt measured downward from page top."""
    return [x_pt / TARGET_W_PT, 1.0 - (y_pt + h_pt) / H_PT,
            w_pt / TARGET_W_PT, h_pt / H_PT]


def grid(x0, y0, w, h, nrow, ncol, gapx, gapy, row_allow_top=0.0):
    """Rect list for an nrow x ncol block (row-major), top-down."""
    cw = (w - gapx * (ncol - 1)) / ncol
    ch = (h - gapy * (nrow - 1)) / nrow
    out = []
    for i in range(nrow):
        for j in range(ncol):
            x = x0 + j * (cw + gapx)
            y = y0 + i * (ch + gapy) + row_allow_top
            hh = ch - row_allow_top
            out.append(rect(x, y, cw, hh))
    return out


# ── data ─────────────────────────────────────────────────────────────────────
def find_immune_columns(columns):
    mapping = {}
    for col in columns:
        col_clean = col.strip().replace('"', "")
        for pattern, (label, color) in IMMUNE_PATTERNS.items():
            if pattern in col_clean:
                mapping[col_clean] = (label, color)
                break
    return mapping


print("Loading Visium + SPOTlight deconvolution ...")
all_deconv = {}
for sid in SAMPLES:
    prop_df = pd.read_csv(FIG6_DIR / f"deconvolution_{sid}.csv", index_col=0)
    prop_df.columns = [c.strip().replace('"', "") for c in prop_df.columns]
    immune_map = find_immune_columns(prop_df.columns)

    adata = sc.read_visium(
        path=str(BASE / sid / sid / "outs"),
        count_file=f"spatial_{sid}_filtered_feature_bc_matrix.h5",
        library_id=sid,
    )
    adata.var_names_make_unique()

    sp_bc = list(adata.obs_names)
    bc_map = {}
    for dbc in prop_df.index.tolist():
        d = dbc.strip()
        if d in sp_bc:
            bc_map[d] = d
        elif d + "-1" in sp_bc:
            bc_map[d] = d + "-1"
        elif d.endswith("-1") and d[:-2] in sp_bc:
            bc_map[d] = d[:-2]

    for ct_raw, (ct_label, _) in immune_map.items():
        col = f"sp_{ct_label}"
        adata.obs[col] = 0.0
        for dc_bc, sp in bc_map.items():
            if sp in adata.obs_names:
                adata.obs.loc[sp, col] = float(prop_df.loc[dc_bc, ct_raw])

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    xy = np.asarray(adata.obsm["spatial"], dtype=float)
    all_deconv[sid] = dict(prop_df=prop_df, adata=adata, bc_map=bc_map,
                           immune_map=immune_map, xy=xy)
    print(f"  {sid}: {len(bc_map)} spots, {len(immune_map)} subtypes")

ordered = [v[0] for v in IMMUNE_PATTERNS.values()]
present = sorted({lab for s in SAMPLES for _, (lab, _) in all_deconv[s]["immune_map"].items()},
                 key=lambda x: ordered.index(x) if x in ordered else 99)
colors = {v[0]: v[1] for v in IMMUNE_PATTERNS.values()}
n_ct = len(present)
n_spots = sum(len(all_deconv[s]["xy"]) for s in SAMPLES)
print(f"  subtypes present: {n_ct} | total spots: {n_spots}")


def scatter_spots(ax, xy, values, cmap="Reds", vmax=None,
                  cats=None, cat_colors=None):
    """Direct matplotlib scatter of Visium spot coordinates (image y inverted)."""
    if cats is not None:
        levels = sorted(set(cats))
        cmap_obj = ListedColormap([cat_colors[c] for c in levels])
        idx = np.array([levels.index(c) for c in cats])
        ax.scatter(xy[:, 0], -xy[:, 1], c=idx, cmap=cmap_obj, s=2.2,
                   linewidths=0, marker="s")
    else:
        ax.scatter(xy[:, 0], -xy[:, 1], c=values, cmap=cmap, s=2.2,
                   linewidths=0, marker="s", vmin=0, vmax=vmax)
    ax.set_aspect("auto")   # 'equal' would resize the axes box and overlap its
    ax.set_xticks([]); ax.set_yticks([])   # neighbours - matches the old Fig6
    for sp in ax.spines.values():
        sp.set_linewidth(0.4)
        sp.set_color("#888888")


# ── build the page ───────────────────────────────────────────────────────────
print("Rendering 180 mm page ...")
fig = plt.figure(figsize=(PAGE_W_IN, PAGE_H_IN))

fig.text(MARGIN_X / TARGET_W_PT, 1 - (MARGIN_TOP + 11) / H_PT,
         "Figure 6 | Spatial Immune Landscape of Myocardial Infarction",
         fontsize=FS_TITLE, fontweight="bold", va="baseline", ha="left")
fig.text(MARGIN_X / TARGET_W_PT, 1 - (MARGIN_TOP + 23) / H_PT,
         f"10x Visium, 3 myocardial regions | SPOTlight deconvolution | "
         f"{n_ct} immune subtypes | {n_spots:,} spots",
         fontsize=FS_SUB, va="baseline", ha="left", color="#555555")

# ── Panel A: immune subtype spatial maps (6 x 3) ─────────────────────────────
A_X, A_W = LEFT_X + 18.0, INNER - 18.0
rects_a = grid(A_X, Y_A + TOPPAD, A_W, H_A - TOPPAD, n_ct, 3, 5.0, 4.0)
fig.text(MARGIN_X / TARGET_W_PT, 1 - (Y_A + 6) / H_PT,
         "A  Immune Spatial Maps", fontsize=FS_HEAD, fontweight="bold",
         va="baseline", ha="left")

for i, lab in enumerate(present):
    for j, sid in enumerate(SAMPLES):
        ax = fig.add_axes(rects_a[i * 3 + j])
        inf = all_deconv[sid]
        vals = inf["adata"].obs[f"sp_{lab}"].values
        nz = vals[vals > 0]
        vmax = max(np.percentile(nz, 90), 0.03) if len(nz) > 10 else 0.05
        scatter_spots(ax, inf["xy"], vals, vmax=vmax)
        if i == 0:
            ax.set_title(SAMPLE_LONG[sid], fontsize=FS, fontweight="bold", pad=2)
        if j == 0:
            ax.set_ylabel(SHORT_LABELS.get(lab, lab), fontsize=FS,
                          fontweight="bold", rotation=90, labelpad=1.5)

# ── Panel B: dominant immune subtype per spot (1 x 3) ────────────────────────
B_X = LEFT_X
B_Y_MAPS = Y_BC + TOPPAD
B_H_MAPS = H_BC - TOPPAD - 34
fig.text(B_X / TARGET_W_PT, 1 - (Y_BC + 6) / H_PT,
         "B  Dominant Immune Type", fontsize=FS_HEAD, fontweight="bold",
         va="baseline", ha="left")

rects_b = grid(B_X, B_Y_MAPS, HALF, B_H_MAPS, 1, 3, 5.0, 0.0)
dom_overall = set()
for sid in SAMPLES:
    inf = all_deconv[sid]
    cols = [f"sp_{lab}" for _, (lab, _) in inf["immune_map"].items()]
    v = inf["adata"].obs[cols].values
    dom = [cols[k].replace("sp_", "") if v[r].max() > 0.05 else "Other"
           for r, k in enumerate(v.argmax(axis=1))]
    inf["adata"].obs["dominant_immune"] = dom
    dom_overall |= set(dom)
dom_overall.discard("Other")
dom_colors = {c: colors.get(c, "#DDDDDD") for c in sorted(dom_overall)}
dom_colors["Other"] = "#EEEEEE"

for j, sid in enumerate(SAMPLES):
    ax = fig.add_axes(rects_b[j])
    inf = all_deconv[sid]
    scatter_spots(ax, inf["xy"], None,
                  cats=list(inf["adata"].obs["dominant_immune"]),
                  cat_colors=dom_colors)
    ax.set_title(SAMPLE_LONG[sid], fontsize=FS, fontweight="bold", pad=2)

# shared immune legend under panel B
handles = [Line2D([0], [0], marker="s", color="none", markerfacecolor=colors[l],
                  markeredgecolor="none", markersize=4.2, label=l)
           for l in present]
fig.legend(handles=handles, loc="upper left",
           bbox_to_anchor=(B_X / TARGET_W_PT, 1 - (Y_BC + H_BC - 30) / H_PT),
           ncol=3, fontsize=FS, frameon=False, handletextpad=0.4,
           columnspacing=1.0, labelspacing=0.35, borderpad=0.0)

# ── Panel C: subtype proportions across regions ──────────────────────────────
C_X, C_W = RIGHT_X + 26.0, HALF - 26.0 - 12.0   # right inset keeps the last
ax_c = fig.add_axes(rect(C_X, Y_BC + 16, C_W, H_BC - 16 - 44))  # tick on-page
fig.text(RIGHT_X / TARGET_W_PT, 1 - (Y_BC + 6) / H_PT,
         "C  Immune Subtype Proportions", fontsize=FS_HEAD,
         fontweight="bold", va="baseline", ha="left")

bw = 0.13
groups = np.arange(len(SAMPLES)) * (n_ct + 0.8)
for i, lab in enumerate(present):
    means = []
    for sid in SAMPLES:
        inf = all_deconv[sid]
        for ct_raw, (lbl, _) in inf["immune_map"].items():
            if lbl == lab:
                means.append(float(np.nanmean(inf["prop_df"][ct_raw].values)))
                break
        else:
            means.append(0.0)
    ax_c.bar(groups + i * bw, means, bw, color=colors[lab], alpha=0.9,
             edgecolor="white", linewidth=0.25,
             label=SHORT_LABELS.get(lab, lab))
ax_c.set_xticks(groups + (n_ct - 1) * bw / 2)
ax_c.set_xticklabels([SAMPLE_LABELS[s] for s in SAMPLES],
                     fontsize=FS, fontweight="bold")
ax_c.set_ylabel("Mean SPOTlight\nproportion", fontsize=FS)
ax_c.tick_params(axis="y", labelsize=FS, length=2, width=0.4)
ax_c.tick_params(axis="x", length=0)
ax_c.spines["top"].set_visible(False)
ax_c.spines["right"].set_visible(False)
for s in ("left", "bottom"):
    ax_c.spines[s].set_linewidth(0.4)
ax_c.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3,
            fontsize=FS, frameon=False, handlelength=1.0, handletextpad=0.4,
            columnspacing=1.0, labelspacing=0.3)

# ── Panel D: HMOX1 / HLA-DRA expression (2 x 3) ─────────────────────────────
D_X, D_W = LEFT_X + 22.0, HALF - 22.0
GENE_PANEL = {"HMOX1": "Hmox1", "HLA-DRA": "HLA-DR"}
rects_d = grid(D_X, Y_DE + TOPPAD, D_W, H_DE - TOPPAD, 2, 3, 5.0, 4.0)
fig.text(LEFT_X / TARGET_W_PT, 1 - (Y_DE + 6) / H_PT,
         "D  HMOX1 and HLA-DRA Expression", fontsize=FS_HEAD,
         fontweight="bold", va="baseline", ha="left")

for gi, (gene, gname) in enumerate(GENE_PANEL.items()):
    for j, sid in enumerate(SAMPLES):
        ax = fig.add_axes(rects_d[gi * 3 + j])
        inf = all_deconv[sid]
        if gene in inf["adata"].var_names:
            e = inf["adata"][:, gene].X
            expr = e.toarray().flatten() if hasattr(e, "toarray") else np.asarray(e).flatten()
            vmax = max(np.percentile(expr[expr > 0], 95) if (expr > 0).sum() else 0.5, 0.5)
            scatter_spots(ax, inf["xy"], expr, vmax=vmax)
        if gi == 0:
            ax.set_title(SAMPLE_LONG[sid], fontsize=FS, fontweight="bold", pad=2)
        if j == 0:
            ax.set_ylabel(gname, fontsize=FS, fontweight="bold",
                          rotation=90, labelpad=1.5)

# ── Panel E: L-R interactions, Mphi -> fibroblast ───────────────────────────
E_X, E_W = RIGHT_X + 58.0, HALF - 58.0 - 34.0
ax_e = fig.add_axes(rect(E_X, Y_DE + TOPPAD, E_W, H_DE - TOPPAD - 44))
fig.text(RIGHT_X / TARGET_W_PT, 1 - (Y_DE + 6) / H_PT,
         "E  L-R Interactions: M\u03c6 \u2192 Fibroblast", fontsize=FS_HEAD,
         fontweight="bold", va="baseline", ha="left")

mphi = ["Ccr2hi_Mono", "Lyve1hi_Res._Mphi", "Neutro_Mono",
        "Scar-assoc._Mphi", "Spp1hi_Inf._Mphi", "Proliferating"]
lr = pd.read_csv(LR_CSV)
mf = lr[lr["source"].isin(mphi) & (lr["target"] == "Fibroblast")]
pairs = mf.groupby(["ligand", "receptor"])["prob"].max().nlargest(12).index.tolist()
rows = []
for lig, rec in pairs:
    r = {}
    for src in mphi:
        sub = mf[(mf.ligand == lig) & (mf.receptor == rec) & (mf.source == src)]
        r[src] = sub["prob"].max() if len(sub) else np.nan
    r["pair"] = f"{lig}-{rec}"
    rows.append(r)
hm = pd.DataFrame(rows).set_index("pair")
src_short = {"Ccr2hi_Mono": "Ccr2^hi", "Lyve1hi_Res._Mphi": "Lyve1^hi",
             "Neutro_Mono": "Neutro", "Scar-assoc._Mphi": "Scar",
             "Spp1hi_Inf._Mphi": "Spp1^hi", "Proliferating": "Prolif"}
hm.columns = [src_short.get(c, c) for c in hm.columns]

im = ax_e.imshow(hm.values, cmap="Reds", aspect="auto",
                 vmin=0, vmax=np.nanmax(hm.values))
ax_e.set_xticks(range(hm.shape[1]))
ax_e.set_xticklabels(hm.columns, fontsize=FS, rotation=45, ha="right")
ax_e.set_yticks(range(hm.shape[0]))
ax_e.set_yticklabels(hm.index, fontsize=FS)
ax_e.set_xlabel("Macrophage Subtype", fontsize=FS)
ax_e.tick_params(length=1.5, width=0.4)
for sp in ax_e.spines.values():
    sp.set_linewidth(0.4)
for i in range(hm.shape[0]):
    for j in range(hm.shape[1]):
        v = hm.values[i, j]
        if not np.isnan(v):
            ax_e.text(j, i, f"{v:.2f}", ha="center", va="center",
                      fontsize=FS, color="white" if v > 0.62 * np.nanmax(hm.values)
                      else "black")
cb = fig.colorbar(im, ax=ax_e, fraction=0.055, pad=0.03, shrink=0.85)
cb.ax.tick_params(labelsize=FS, length=1.5, width=0.4)
cb.set_label("Comm. Probability", fontsize=FS)
cb.outline.set_linewidth(0.4)

# ── save ─────────────────────────────────────────────────────────────────────
FIG6_DIR.mkdir(parents=True, exist_ok=True)
tmp_pdf = FIG6_DIR / "Fig6_composite_180mm.pdf"
tmp_png = FIG6_DIR / "Fig6_composite_180mm.png"
fig.savefig(tmp_pdf, format="pdf")
fig.savefig(tmp_png, dpi=600)
plt.close(fig)
print(f"  page: {TARGET_W_PT:.2f} x {H_PT:.0f} pt "
      f"({PAGE_W_IN:.3f} x {PAGE_H_IN:.3f} in)")

# ── deploy: back up the 14 in version, install the 180 mm one ────────────────
target_pdf = FRONTIERS / "Fig6_composite.pdf"
target_png = FRONTIERS / "Fig6_composite.png"
target_jpg = FRONTIERS / "Fig6_composite.jpg"
for src, dst in ((target_pdf, FRONTIERS / "Fig6_composite_14in.pdf"),
                 (target_png, FRONTIERS / "Fig6_composite_14in.png"),
                 (target_jpg, FRONTIERS / "Fig6_composite_14in.jpg")):
    if src.exists() and not dst.exists():
        shutil.copy2(src, dst)
        print(f"  backup -> {dst.name}")
if target_jpg.exists() and not (FRONTIERS / "Fig6_composite_14in.jpg").exists():
    shutil.copy2(target_jpg, FRONTIERS / "Fig6_composite_14in.jpg")

shutil.copy2(tmp_pdf, target_pdf)
shutil.copy2(tmp_png, target_png)
print(f"  deployed -> {target_pdf}")
print(f"  deployed -> {target_png}")

# JPEG 300 dpi re-render from the vector PDF.  The previous file may be held
# open by a viewer, so write to a temp name and swap if the target is writable.
import fitz  # noqa: E402
doc = fitz.open(str(target_pdf))
pix = doc[0].get_pixmap(dpi=300)
tmp_jpg = FIG6_DIR / "Fig6_composite_180mm.jpg"
pix.save(str(tmp_jpg), jpg_quality=95)
doc.close()
try:
    shutil.copy2(tmp_jpg, target_jpg)
    print(f"  deployed -> {target_jpg}")
except PermissionError:
    print(f"  !! {target_jpg.name} is locked (close any viewer) - "
          f"new JPEG left at {tmp_jpg}")
print("\n=== Fig6 180 mm build complete ===")
