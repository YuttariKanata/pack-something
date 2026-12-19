#!/usr/bin/env python3
"""Export the official A-Z glyph outlines as Deepnest-compatible SVG parts.

Run from the project root:
    uv run python scripts/deepnest_export.py

The official closed counters are omitted intentionally: all enclosed counters
are smaller than the minimum glyph diameter, so no complete letter can fit in
them. Keeping only the outer contours also avoids relying on Deepnest's
part-in-part handling. The original shapes.json is never modified.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
EXPECTED_SHA256 = "e34c8b7dff726a360dcdfd00ccb5c77a174e1235d0f8cc2cd1126dc3d6aa0e11"


def path_data(ring: list[list[int]], tx: float, ty: float) -> str:
    # shapes.json coordinates are in 1/256 official-pixel units.
    pts = [(u / 256.0 + tx, -v / 256.0 + ty) for u, v in ring]
    parts = [f"M {pts[0][0]:.4f},{pts[0][1]:.4f}"]
    parts.extend(f"L {x:.4f},{y:.4f}" for x, y in pts[1:])
    parts.append("Z")
    return " ".join(parts)


def outer_bounds(ring: list[list[int]]) -> tuple[float, float, float, float]:
    xs = [p[0] / 256.0 for p in ring]
    ys = [-p[1] / 256.0 for p in ring]
    return min(xs), min(ys), max(xs), max(ys)


def svg_doc(paths: list[str], width: float, height: float) -> str:
    body = "\n  ".join(paths)
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width:.3f}mm" '
        f'height="{height:.3f}mm" viewBox="0 0 {width:.3f} {height:.3f}">\n'
        '  <!-- One path = one independent glyph. Coordinates are px, exported as mm. -->\n'
        f'  {body}\n'
        '</svg>\n'
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="Create SVG input for Deepnest Next")
    ap.add_argument("--shapes", type=Path, default=Path("data/shapes.json"))
    ap.add_argument("--output-dir", type=Path, default=Path("results/deepnest"))
    ap.add_argument("--columns", type=int, default=5)
    ap.add_argument("--gap", type=float, default=12.0)
    args = ap.parse_args()
    if not args.shapes.is_file():
        raise SystemExit(f"shapes file not found: {args.shapes}")
    if args.columns < 1 or args.gap < 0:
        raise SystemExit("columns must be positive and gap nonnegative")
    raw = args.shapes.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != EXPECTED_SHA256:
        raise SystemExit(f"shapes.json SHA-256 mismatch: {digest}")
    shapes = json.loads(raw)
    if set(shapes) != set(LETTERS):
        raise SystemExit("shapes.json must contain exactly A-Z")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    parts_dir = args.output_dir / "parts"
    parts_dir.mkdir(parents=True, exist_ok=True)
    cells = []
    for ch in LETTERS:
        ring = shapes[ch][0]
        x0, y0, x1, y1 = outer_bounds(ring)
        cells.append((ch, ring, x1 - x0, y1 - y0, x0, y0))

    # Arrange each source part on a widely separated import grid. Deepnest
    # treats each closed path as an individual part; the grid is not a sheet.
    cell_w = max(w for _, _, w, _, _, _ in cells) + args.gap
    cell_h = max(h for _, _, _, h, _, _ in cells) + args.gap
    rows = math.ceil(len(cells) / args.columns)
    width = args.columns * cell_w + args.gap
    height = rows * cell_h + args.gap
    paths: list[str] = []
    for i, (ch, ring, _, _, x0, y0) in enumerate(cells):
        col, row = i % args.columns, i // args.columns
        tx = args.gap + col * cell_w - x0
        ty = args.gap + row * cell_h - y0
        d = path_data(ring, tx, ty)
        element = f'<path id="letter-{ch}" data-letter="{ch}" d="{d}" fill="#222" fill-rule="evenodd" stroke="none"/>'
        paths.append(element)
        # Individual one-part SVGs are useful if the application imports files separately.
        local_element = f'<path id="letter-{ch}" data-letter="{ch}" d="{path_data(ring, args.gap - x0, args.gap - y0)}" fill="#222" fill-rule="evenodd" stroke="none"/>'
        single = svg_doc([local_element], cell_w, cell_h)
        (parts_dir / f"{ch}.svg").write_text(single, encoding="utf-8")

    combined = args.output_dir / "alphabet-parts.svg"
    combined.write_text(svg_doc(paths, width, height), encoding="utf-8")
    z = next((w, h) for ch, _, w, h, _, _ in cells if ch == "Z")
    manifest = {
        "source_sha256": digest,
        "letters": list(LETTERS),
        "geometry": "official outer ring only; counters filled for nesting approximation",
        "unit": "mm, numerically equal to official px",
        "source_coordinate_unit": "1/256 official px",
        "conversion": "source coordinates divided by 256; 1 SVG mm = 1 official px",
        "import_grid_not_sheet": [round(width, 3), round(height, 3)],
        "recommended_sheet": [181.79, 181.79],
        "recommended_spacing": 0.0,
        "recommended_rotation_count": 360,
        "recommended_mode": "Bounding box",
    }
    (args.output_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote: {combined}")
    print(f"Also wrote 26 single-part SVG files under: {parts_dir}")
    print(f"Import grid size: {width:.1f} x {height:.1f} mm (not the stock sheet)")
    print(f"Scale check: Z = {z[0]:.2f} x {z[1]:.2f} mm (expected about 34.69 x 45.50)")
    print("In Deepnest, add one 181.79 x 181.79 mm sheet, spacing 0, Bounding box mode, rotations 360.")
    print("Deepnest output must be checked again with the official Alphabet Packing checker.")


if __name__ == "__main__":
    main()
