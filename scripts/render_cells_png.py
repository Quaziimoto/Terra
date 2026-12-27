#!/usr/bin/env python3
"""Render a planet-tui --dump-cells JSON file to an SVG and a PNG screenshot.

Uses ImageMagick (librsvg) and Iosevka Nerd Font, which contains the Braille
patterns used by the TUI. Useful for docs/QA without needing a real terminal.
"""
import argparse
import html
import subprocess
from pathlib import Path
import json


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cells_json")
    ap.add_argument("out_png")
    ap.add_argument("--out-svg", default=None)
    ap.add_argument("--cell-w", type=float, default=10.0)
    ap.add_argument("--cell-h", type=float, default=20.0)
    ap.add_argument("--font-size", type=float, default=17.0)
    ap.add_argument("--font", default="Iosevka Nerd Font, Iosevka NF, DejaVu Sans Mono, monospace")
    args = ap.parse_args()

    d = json.loads(Path(args.cells_json).read_text())
    w, h = d["width"], d["height"]
    cells = d["cells"]
    W = int(w * args.cell_w)
    H = int(h * args.cell_h)
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        f'<rect width="{W}" height="{H}" fill="#090e1c"/>',
        f'<g font-family="{args.font}" font-size="{args.font_size}" font-weight="500">',
    ]
    # Backgrounds first, then glyphs, so glyphs are never covered by later cell rects.
    for c in cells:
        x, y = c["x"], c["y"]
        r, g, b = c["bg"]
        parts.append(f'<rect x="{x*args.cell_w:.2f}" y="{y*args.cell_h:.2f}" width="{args.cell_w+0.35:.2f}" height="{args.cell_h+0.35:.2f}" fill="#{r:02x}{g:02x}{b:02x}"/>')
    for c in cells:
        s = c["s"]
        if not s.strip():
            continue
        x, y = c["x"], c["y"]
        r, g, b = c["fg"]
        tx = x * args.cell_w + args.cell_w / 2
        ty = y * args.cell_h + args.cell_h * 0.76
        parts.append(f'<text x="{tx:.2f}" y="{ty:.2f}" text-anchor="middle" fill="#{r:02x}{g:02x}{b:02x}" xml:space="preserve">{html.escape(s)}</text>')
    parts.append("</g></svg>")
    svg = "\n".join(parts)
    svg_path = Path(args.out_svg) if args.out_svg else Path(args.out_png).with_suffix(".svg")
    svg_path.write_text(svg)
    subprocess.run(["magick", "-background", "none", str(svg_path), str(args.out_png)], check=True)
    print(f"wrote {svg_path} and {args.out_png} ({W}x{H})")


if __name__ == "__main__":
    main()
