# -*- coding: utf-8 -*-
"""Re-typeset ggplot2 figure scripts for a 180 mm (two-column) figure width.

Background
----------
Frontiers requires figure width = 85 mm (1 col) or 180 mm (2 col), <= 1 page,
and smallest visible text >= 8 pt at actual size.

The existing figures were authored at 14 in (355.6 mm) wide with 6-13 pt text.
Scaled to 180 mm that becomes 1.8-4.1 pt -> every span fails the 8 pt rule.

Key mechanism: ggplot2 theme text sizes are ABSOLUTE points, independent of the
device size. So shrinking the export canvas from 14 in to 7.0866 in (180 mm)
while leaving font sizes untouched makes text twice as large *relative to the
figure* -- exactly what 180 mm typesetting needs. Only two things then need
fixing: (a) any spec below 8 pt must be raised to 8 pt; (b) point/line sizes
are in mm (absolute) so they must shrink to stop panels turning into blobs.

Unit gotcha
-----------
* theme(base_size=) / element_text(size=) / fontsize=  -> POINTS
* geom_text / geom_label / annotate(size=)             -> MILLIMETRES (1 mm = 2.834645 pt)
* geom_point(size=) / linewidth=                       -> MILLIMETRES

Usage
-----
    python rescale_180mm.py <script.R> [--out NEW.R] [--k 0.50619]
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

IN_PER_MM = 1.0 / 25.4
TARGET_WIDTH_IN = 180.0 * IN_PER_MM          # 7.0866 in
DEFAULT_K = TARGET_WIDTH_IN / 14.0           # 0.50619 for a 14-in original
MIN_FONT_PT = 8.0
PT_PER_MM = 72.0 / 25.4                      # 2.834645
MIN_TEXT_GEOM_MM = MIN_FONT_PT / PT_PER_MM   # 2.822 mm
POINT_SHRINK = 0.65                          # point/line sizes are absolute mm

TEXT_GEOMS = {"geom_text", "geom_text_repel", "geom_label", "geom_label_repel",
              "annotate", "geom_richtext"}
POINT_GEOMS = {"geom_point", "geom_jitter", "geom_pointrange", "geom_dotplot"}

IDENT = re.compile(r"[A-Za-z_.][A-Za-z0-9_.]*")
NUM = re.compile(r"\d+(?:\.\d+)?")


def transform(src: str, k: float, point_shrink: float) -> tuple[str, list[str]]:
    """Return (transformed_source, list_of_change_descriptions)."""
    log: list[str] = []
    out: list[str] = []
    i, n = 0, len(src)
    stack: list[tuple[str, int]] = []   # (call_name, depth_at_open)
    depth = 0

    def top_call() -> str | None:
        return stack[-1][0] if stack else None

    while i < n:
        ch = src[i]

        # ---- track call context -------------------------------------
        if ch in "([":
            if ch == "(":
                # find the identifier immediately preceding this '('
                j = i - 1
                while j >= 0 and src[j] == " ":
                    j -= 1
                end = j + 1
                while j >= 0 and (src[j].isalnum() or src[j] in "._"):
                    j -= 1
                name = src[j + 1:end]
                stack.append((name, depth))
            depth += 1
            out.append(ch)
            i += 1
            continue

        if ch in ")]":
            depth -= 1
            if stack and stack[-1][1] == depth:
                stack.pop()
            out.append(ch)
            i += 1
            continue

        # ---- 'size = N' ---------------------------------------------
        if src.startswith("size", i) and (i == 0 or not (src[i - 1].isalnum() or src[i - 1] in "._")):
            m = re.match(r"size\s*=\s*(\d+(?:\.\d+)?)", src[i:])
            if m:
                raw = m.group(1)
                call = top_call()
                is_theme = call in ("element_text",) or call is None
                consumed = False
                if call in TEXT_GEOMS:
                    v = float(raw)
                    if v < MIN_TEXT_GEOM_MM - 1e-9:
                        new = f"{MIN_TEXT_GEOM_MM:.2f}"
                        log.append(f"L{_ln(src, i)}: {call} size {raw}mm -> {new}mm "
                                   f"({v*PT_PER_MM:.2f} -> {MIN_FONT_PT:.2f} pt)")
                        out.append(f"size = {new}")
                        consumed = True
                elif call in POINT_GEOMS:
                    v = float(raw)
                    new = max(0.05, round(v * point_shrink, 3))
                    log.append(f"L{_ln(src, i)}: {call} size {raw} -> {new} mm (shrink)")
                    out.append(f"size = {new}")
                    consumed = True
                elif is_theme:
                    v = float(raw)
                    if v < MIN_FONT_PT - 1e-9:
                        log.append(f"L{_ln(src, i)}: theme size {raw} -> {MIN_FONT_PT} pt")
                        out.append(f"size = {int(MIN_FONT_PT) if MIN_FONT_PT.is_integer() else MIN_FONT_PT}")
                        consumed = True
                if consumed:
                    i += m.end()
                    continue

        # ---- 'base_size = N' / 'fontsize = N' (points) ---------------
        for key in ("base_size", "fontsize", "label.size"):
            if src.startswith(key, i) and (i == 0 or not (src[i - 1].isalnum() or src[i - 1] in "._")):
                m = re.match(re.escape(key) + r"\s*=\s*(\d+(?:\.\d+)?)", src[i:])
                if m:
                    v = float(m.group(1))
                    if v < MIN_FONT_PT - 1e-9 and key != "label.size":
                        log.append(f"L{_ln(src, i)}: {key} {v} -> {MIN_FONT_PT} pt")
                        out.append(f"{key} = {int(MIN_FONT_PT)}")
                        i += m.end()
                        break
        else:
            out.append(ch)
            i += 1
            continue
        continue

    src2 = "".join(out)

    # ---- ggsave / export dimensions ---------------------------------
    def scale_dims(m: re.Match) -> str:
        w, h = float(m.group("w")), float(m.group("h"))
        if abs(w - 14.0) > 6.0 and w > 20:      # not a 14-in-class canvas
            return m.group(0)
        nw, nh = round(w * k, 3), round(h * k, 3)
        log.append(f"canvas {w}x{h} in -> {nw}x{nh} in "
                   f"({nw*25.4:.1f} x {nh*25.4:.1f} mm)")
        return (f"{m.group('pre')}width = {nw}, height = {nh}"
                f"{m.group('post')}")

    pat = re.compile(r"(?P<pre>ggsave\((?:[^()]|\([^()]*\))*?,\s*)"
                     r"width\s*=\s*(?P<w>\d+(?:\.\d+)?)\s*,\s*"
                     r"height\s*=\s*(?P<h>\d+(?:\.\d+)?)(?P<post>)")
    src2, n_dim = pat.subn(scale_dims, src2)
    if n_dim:
        log.append(f"scaled {n_dim} ggsave canvas/canvases by k={k:.5f}")

    return src2, log


def _ln(src: str, idx: int) -> int:
    return src.count("\n", 0, idx) + 1


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("script")
    ap.add_argument("--out", default=None)
    ap.add_argument("--k", type=float, default=DEFAULT_K)
    ap.add_argument("--point-shrink", type=float, default=POINT_SHRINK)
    args = ap.parse_args()

    p = Path(args.script)
    src = p.read_text(encoding="utf-8", errors="replace")
    new, log = transform(src, args.k, args.point_shrink)

    out_path = Path(args.out) if args.out else p.with_name(p.stem + "_180mm.R")
    header = (
        "# -*- autogenerated by rescale_180mm.py -*-\n"
        f"# 180 mm typeset: canvas x{args.k:.5f}; theme text >= {MIN_FONT_PT:g} pt;\n"
        f"# text-geom size >= {MIN_TEXT_GEOM_MM:.2f} mm; point sizes x{args.point_shrink}\n"
    )
    out_path.write_text(header + new, encoding="utf-8")

    print(f"wrote {out_path}")
    print(f"changes ({len(log)}):")
    for l in log:
        print("  ", l)


if __name__ == "__main__":
    main()
