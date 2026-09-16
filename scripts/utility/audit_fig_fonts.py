# -*- coding: utf-8 -*-
"""Audit effective font sizes of main figures when scaled to 180 mm (Frontiers double-column).

180 mm = 7.0866 in = 510.24 pt  (Frontiers guideline: figure width 85 mm or 180 mm, min font 8 pt)
"""
import os
import sys
import fitz

TARGET_PT = 180 / 25.4 * 72          # 510.24 pt
MIN_FONT = 8.0
# PDF stores glyph sizes as float32, so an authored 8.0 pt can be written back as
# 7.9999995.  Treat anything within 0.02 pt of the floor as compliant - it is a
# storage artefact, not a typographic difference.
TOL = 0.02

FIGURES = [
    ("Fig1", r"D:\openclaw_workspace\figures_pub\output\Frontiers\Fig1_QC.pdf"),
    ("Fig2", r"D:\openclaw_workspace\figures_pub\output\Frontiers\Fig2_cluster_annotation.pdf"),
    ("Fig3", r"D:\openclaw_workspace\figures_pub\output\Frontiers\Fig3_immune_combined.pdf"),
    ("Fig4", r"D:\openclaw_workspace\figures_pub\output\Frontiers\Fig4_phagocytosis_MHC2.pdf"),
    ("Fig5", r"D:\openclaw_workspace\figures_pub\output\Frontiers\Fig5_immune_DEG_combined.pdf"),
    ("Fig6", r"D:\openclaw_workspace\figures_pub\output\Frontiers\Fig6_composite.pdf"),
]


def audit(name, path):
    doc = fitz.open(path)
    page = doc[0]
    w_pt = page.rect.width
    h_pt = page.rect.height
    scale = TARGET_PT / w_pt
    h_at_180 = h_pt * scale

    sizes = []
    for blk in page.get_text("dict")["blocks"]:
        if blk["type"] != 0:
            continue
        for line in blk["lines"]:
            for span in line["spans"]:
                txt = span["text"].strip()
                if not txt:
                    continue
                sz = span["size"]
                sizes.append((sz * scale, sz, txt))

    doc.close()
    if not sizes:
        return name, w_pt, h_pt, scale, h_at_180, None

    eff = sorted(s[0] for s in sizes)
    n = len(eff)
    p05 = eff[int(0.05 * n)]
    p50 = eff[n // 2]
    mn = eff[0]
    n_fail = sum(1 for v in eff if v < MIN_FONT - TOL)
    smallest = sorted(sizes, key=lambda x: x[0])[:5]
    return name, w_pt, h_pt, scale, h_at_180, dict(
        n=n, mn=mn, p05=p05, p50=p50, n_fail=n_fail, pct_fail=100.0 * n_fail / n,
        smallest=smallest)


def main():
    print(f"Target width: 180 mm = {TARGET_PT:.1f} pt   |   min font {MIN_FONT} pt")
    print("=" * 104)
    print(f"{'Fig':5s} {'pageW':>7s} {'pageH':>7s} {'scale':>6s} {'H@180mm':>8s} "
          f"{'nSpan':>6s} {'min':>6s} {'p05':>6s} {'med':>6s} {'<8pt':>7s}")
    print("-" * 104)
    results = []
    for name, path in FIGURES:
        if not os.path.isfile(path):
            print(f"{name:5s} MISSING {path}")
            continue
        r = audit(name, path)
        results.append(r)
        name_, w, h, sc, h180, st = r
        if st is None:
            print(f"{name_:5s} {w:7.1f} {h:7.1f} {sc:6.3f} {h180:8.1f}   (no text spans)")
            continue
        flag = "  <<< FAIL" if st["mn"] < MIN_FONT - TOL else ""
        print(f"{name_:5s} {w:7.1f} {h:7.1f} {sc:6.3f} {h180:8.1f} {st['n']:6d} "
              f"{st['mn']:6.2f} {st['p05']:6.2f} {st['p50']:6.2f} "
              f"{st['pct_fail']:6.1f}%{flag}")
    print("-" * 104)
    print("\nSmallest text spans per figure (effective pt at 180 mm | original pt | text):")
    for name_, w, h, sc, h180, st in results:
        if st is None:
            continue
        print(f"\n  [{name_}]  scale={sc:.3f}  {st['n_fail']}/{st['n']} spans below {MIN_FONT} pt")
        for eff, orig, txt in st["smallest"]:
            mark = "  BAD" if eff < MIN_FONT - TOL else "   ok"
            print(f"    {mark}  {eff:6.2f} pt  (orig {orig:5.2f})  {txt[:46]!r}")


if __name__ == "__main__":
    main()
