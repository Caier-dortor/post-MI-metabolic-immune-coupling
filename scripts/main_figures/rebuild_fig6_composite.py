"""
Fig 6 composite rebuild — vector-preserving, size-consistent with other main figures.

Problem with the original Fig6_assembly.py composite:
  - page 6.81 x 6.81 in, but each panel drawn only 2.52 in wide (37% of page width)
  - because max_h=8.5 in is far below the natural aspect sum (2.363 x width),
    matplotlib imshow letterboxed every panel -> huge side margins, illegible text
  - composite was rasterised (embedded PNGs), not vector

This script re-assembles the existing per-panel VECTOR PDFs (Fig6A..Fig6E.pdf)
into a single vector PDF of width 14 in (1008 pt), matching Fig1-Fig5.

Layouts:
  A_full : A full width / B|C / D|E          -> tall, panel A at full scale
  A_half : A|B+C (two cols) / D|E            -> compact, all panels at half scale
"""
import fitz
from pathlib import Path

FIG6_DIR = Path(r"D:\openclaw_workspace\figures_pub\output\Fig6")
FRONTIERS = Path(r"D:\openclaw_workspace\figures_pub\output\Frontiers")

PANELS = ["Fig6A_immune_spatial", "Fig6B_dominant_immune", "Fig6C_cross_sample_bars",
          "Fig6D_gene_expression", "Fig6E_LR_fibrosis"]

W = 1008.0            # 14 in, same as Fig1-Fig5
MARGIN = 24.0
TITLE_H = 34.0
GAP_X = 14.0
GAP_Y = 18.0
TITLE = "Figure 6  |  Spatial Immune Landscape of Myocardial Infarction"


def panel_aspects():
    """h/w ratio of each panel PDF page."""
    out = []
    for name in PANELS:
        doc = fitz.open(str(FIG6_DIR / f"{name}.pdf"))
        r = doc[0].rect
        out.append(r.height / r.width)
        doc.close()
    return out


def build(layout, out_pdf, add_title=True):
    asp = panel_aspects()
    aA, aB, aC, aD, aE = asp
    inner = W - 2 * MARGIN
    half = (inner - GAP_X) / 2.0

    rows = []
    if layout == "A_full":
        rows.append([(0, (inner, inner * aA))])                       # A full width
        rows.append([(1, (half, half * aB)), (2, (half, half * aC))])  # B | C
        rows.append([(3, (half, half * aD)), (4, (half, half * aE))])  # D | E
    elif layout == "A_half":
        rows.append([(0, (half, half * aA)),
                     (1, (half, half * aB)), (2, (half, half * aC))])  # A | B/C
        rows.append([(3, (half, half * aD)), (4, (half, half * aE))])  # D | E
    else:
        raise ValueError(layout)

    row_h = [max(w_h[1] for _, w_h in row) for row in rows]
    content_h = sum(row_h) + GAP_Y * (len(rows) - 1)
    H = MARGIN + (TITLE_H if add_title else 0) + 8 + content_h + MARGIN

    doc = fitz.open()
    page = doc.new_page(width=W, height=H)

    if add_title:
        page.insert_text((MARGIN, MARGIN + 22), TITLE,
                         fontname="tibo", fontsize=15, color=(0, 0, 0))

    y = MARGIN + (TITLE_H if add_title else 0) + 8
    srcs = {i: fitz.open(str(FIG6_DIR / f"{PANELS[i]}.pdf")) for i in range(5)}

    for ri, row in enumerate(rows):
        # centre the row horizontally
        row_w = sum(w for _, (w, _) in row) + GAP_X * (len(row) - 1)
        x = MARGIN + (inner - row_w) / 2.0
        for idx, (w, h) in row:
            # vertically centre each panel inside its row
            y_off = y + (row_h[ri] - h) / 2.0
            rect = fitz.Rect(x, y_off, x + w, y_off + h)
            page.show_pdf_page(rect, srcs[idx], pno=0, keep_proportion=True)
            x += w + GAP_X
        y += row_h[ri] + GAP_Y

    doc.save(str(out_pdf), garbage=3, deflate=True)
    for s in srcs.values():
        s.close()
    doc.close()
    print(f"  {layout:7s} -> {out_pdf.name}  {W:.0f} x {H:.0f} pt "
          f"({W/72:.2f} x {H/72:.2f} in)  aspect={H/W:.3f}")
    return H


if __name__ == "__main__":
    import sys
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else FIG6_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    for lay in ["A_full", "A_half"]:
        build(lay, out_dir / f"Fig6_composite_{lay}.pdf")
