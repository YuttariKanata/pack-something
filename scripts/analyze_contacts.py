#!/usr/bin/env python3
"""Find close, nearly parallel boundary pairs in a Todofuken Packing layout.

Run from the todofuken directory (next to metric.py and shapes.json):
    uv run python ..\\scripts\\analyze_contacts.py submission.csv

This is a diagnostic only. It does not move pieces or replace metric.py's
exact overlap checker. Coordinates are taken from metric.py after its official
rotation/rounding, so the report uses hundredths of a kilometer.
"""
from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable
import sys

# Run from the todofuken directory so its official metric.py is imported.
sys.path.insert(0, str(Path.cwd()))
import metric


@dataclass(frozen=True, slots=True)
class Edge:
    ax: int
    ay: int
    bx: int
    by: int
    minx: int
    miny: int
    maxx: int
    maxy: int
    dx: int
    dy: int
    length: float
    length2: int


def make_edges(ring: list[tuple[int, int]], ox: int, oy: int) -> list[Edge]:
    result = []
    for (x1, y1), (x2, y2) in zip(ring, ring[1:] + ring[:1]):
        x1 += ox
        x2 += ox
        y1 += oy
        y2 += oy
        dx, dy = x2 - x1, y2 - y1
        length2 = dx * dx + dy * dy
        if length2 == 0:
            continue
        result.append(Edge(
            x1, y1, x2, y2,
            min(x1, x2), min(y1, y2), max(x1, x2), max(y1, y2),
            dx, dy, math.sqrt(length2), length2,
        ))
    return result


def bbox_gap(a: Edge, b: Edge) -> tuple[int, int]:
    gx = max(0, a.minx - b.maxx, b.minx - a.maxx)
    gy = max(0, a.miny - b.maxy, b.miny - a.maxy)
    return gx, gy


def point_segment_d2(px: int, py: int, e: Edge) -> float:
    t = ((px - e.ax) * e.dx + (py - e.ay) * e.dy) / e.length2
    t = max(0.0, min(1.0, t))
    qx = e.ax + t * e.dx
    qy = e.ay + t * e.dy
    return (px - qx) ** 2 + (py - qy) ** 2


def orient(ax: int, ay: int, bx: int, by: int, px: int, py: int) -> int:
    return (bx - ax) * (py - ay) - (by - ay) * (px - ax)


def between(a: int, b: int, x: int) -> bool:
    return min(a, b) <= x <= max(a, b)


def segments_intersect(a: Edge, b: Edge) -> bool:
    o1 = orient(a.ax, a.ay, a.bx, a.by, b.ax, b.ay)
    o2 = orient(a.ax, a.ay, a.bx, a.by, b.bx, b.by)
    o3 = orient(b.ax, b.ay, b.bx, b.by, a.ax, a.ay)
    o4 = orient(b.ax, b.ay, b.bx, b.by, a.bx, a.by)
    if ((o1 > 0 > o2) or (o2 > 0 > o1)) and ((o3 > 0 > o4) or (o4 > 0 > o3)):
        return True
    return (
        (o1 == 0 and between(a.ax, a.bx, b.ax) and between(a.ay, a.by, b.ay))
        or (o2 == 0 and between(a.ax, a.bx, b.bx) and between(a.ay, a.by, b.by))
        or (o3 == 0 and between(b.ax, b.bx, a.ax) and between(b.ay, b.by, a.ay))
        or (o4 == 0 and between(b.ax, b.bx, a.bx) and between(b.ay, b.by, a.by))
    )


def segment_distance_d2(a: Edge, b: Edge) -> float:
    if segments_intersect(a, b):
        return 0.0
    return min(
        point_segment_d2(a.ax, a.ay, b),
        point_segment_d2(a.bx, a.by, b),
        point_segment_d2(b.ax, b.ay, a),
        point_segment_d2(b.bx, b.by, a),
    )


def cells_for_box(e: Edge, pad: int, cell: int) -> Iterable[tuple[int, int]]:
    x0 = (e.minx - pad) // cell
    x1 = (e.maxx + pad) // cell
    y0 = (e.miny - pad) // cell
    y1 = (e.maxy + pad) // cell
    for cy in range(y0, y1 + 1):
        for cx in range(x0, x1 + 1):
            yield cx, cy


def make_grid(edges: list[Edge], cell: int) -> dict[tuple[int, int], list[int]]:
    grid: dict[tuple[int, int], list[int]] = {}
    for i, e in enumerate(edges):
        for key in cells_for_box(e, 0, cell):
            grid.setdefault(key, []).append(i)
    return grid


def pair_metrics(
    edges_a: list[Edge], edges_b: list[Edge], max_gap: int,
    angle_deg: float,
) -> tuple[float, float, int]:
    """Return (minimum distance, weighted parallel-contact length, feature count)."""
    if not edges_a or not edges_b:
        return math.inf, 0.0, 0

    # Spatial hashing avoids testing every edge of B against every edge of A.
    # Each B-edge is inserted into the cells its bbox meets; A-edge queries the
    # cells met by its bbox expanded by max_gap.
    cell = max(100, max_gap)
    grid = make_grid(edges_b, cell)
    sin_limit = math.sin(math.radians(angle_deg))
    min_d2 = math.inf
    acc_a = [0.0] * len(edges_a)
    acc_b = [0.0] * len(edges_b)
    features = 0

    for ia, a in enumerate(edges_a):
        candidate_ids: set[int] = set()
        for key in cells_for_box(a, max_gap, cell):
            candidate_ids.update(grid.get(key, ()))
        for ib in candidate_ids:
            b = edges_b[ib]
            gx, gy = bbox_gap(a, b)
            if gx > max_gap or gy > max_gap:
                continue
            # A lower bound from the two edge boxes can skip exact distances.
            box_d2 = gx * gx + gy * gy
            if box_d2 < min_d2:
                d2 = segment_distance_d2(a, b)
                if d2 < min_d2:
                    min_d2 = d2

            # A good rigid pair tends to have appreciable, nearly parallel
            # boundary portions facing one another, not just one close corner.
            cross = a.dx * b.dy - a.dy * b.dx
            if abs(cross) > sin_limit * a.length * b.length:
                continue
            dot = a.dx * b.dx + a.dy * b.dy
            if dot == 0:
                continue
            inv_len_a = 1.0 / a.length
            t0 = ((b.ax - a.ax) * a.dx + (b.ay - a.ay) * a.dy) * inv_len_a
            t1 = ((b.bx - a.ax) * a.dx + (b.by - a.ay) * a.dy) * inv_len_a
            overlap = min(a.length, max(t0, t1)) - max(0.0, min(t0, t1))
            if overlap <= 0.0:
                continue
            dc = abs(a.dx * (b.ay - a.ay) - a.dy * (b.ax - a.ax)) * inv_len_a
            dd = abs(a.dx * (b.by - a.ay) - a.dy * (b.bx - a.ax)) * inv_len_a
            mean_gap = (dc + dd) * 0.5
            if max(dc, dd) > max_gap:
                continue
            weight = math.exp(-mean_gap / max(1.0, max_gap))
            contribution = min(overlap, b.length) * weight
            acc_a[ia] += contribution
            acc_b[ib] += contribution
            features += 1

    if math.isinf(min_d2):
        min_distance = math.inf
    else:
        min_distance = math.sqrt(min_d2)
    parallel_length = min(
        sum(min(e.length, value) for e, value in zip(edges_a, acc_a)),
        sum(min(e.length, value) for e, value in zip(edges_b, acc_b)),
    )
    return min_distance, parallel_length, features


def main() -> None:
    ap = argparse.ArgumentParser(description="Report close and well-meshed prefecture pairs")
    ap.add_argument("layout", nargs="?", default="submission.csv", help="official layout CSV (default: submission.csv)")
    ap.add_argument("--max-gap", type=float, default=5.0, help="maximum boundary gap in km (default: 5)")
    ap.add_argument("--angle", type=float, default=15.0, help="parallel-edge angle tolerance in degrees (default: 15)")
    ap.add_argument("--csv", type=Path, default=Path("contact_pairs.csv"), help="output CSV path")
    ap.add_argument("--top", type=int, default=30, help="number of pairs to print (default: 30)")
    args = ap.parse_args()
    if args.max_gap <= 0 or not (0.0 < args.angle < 90.0) or args.top < 1:
        ap.error("--max-gap and --top must be positive; --angle must be between 0 and 90")

    shapes = metric.load_shapes()
    layout = metric.read_csv(args.layout)
    # Verify the input before interpreting contacts. The official checker is the authority.
    side, width, height, _, _ = metric.judge(layout, shapes)
    print(f"VALID input: side={side / 100:.2f} km ({width / 100:.2f} x {height / 100:.2f} km)")

    placed: dict[str, list[Edge]] = {}
    bounds: dict[str, tuple[int, int, int, int]] = {}
    for name, angle, x, y in layout:
        ring = metric.turned(shapes[name], angle)[0]
        edges = make_edges(ring, x, y)
        placed[name] = edges
        bounds[name] = (
            min(e.minx for e in edges), min(e.miny for e in edges),
            max(e.maxx for e in edges), max(e.maxy for e in edges),
        )

    max_gap = round(args.max_gap * 100)
    rows = []
    names = metric.NAMES
    for i, one in enumerate(names):
        ax0, ay0, ax1, ay1 = bounds[one]
        for two in names[i + 1:]:
            bx0, by0, bx1, by1 = bounds[two]
            gx = max(0, ax0 - bx1, bx0 - ax1)
            gy = max(0, ay0 - by1, by0 - ay1)
            if gx > max_gap or gy > max_gap:
                continue
            distance, parallel, features = pair_metrics(placed[one], placed[two], max_gap, args.angle)
            if distance <= max_gap:
                rows.append((one, two, distance / 100.0, parallel / 100.0, features))

    rows.sort(key=lambda r: (-r[3], r[2], r[0], r[1]))
    with args.csv.open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.writer(f)
        writer.writerow(("prefecture_a", "prefecture_b", "min_boundary_gap_km", "weighted_parallel_contact_km", "edge_pair_features"))
        for row in rows:
            writer.writerow((row[0], row[1], f"{row[2]:.3f}", f"{row[3]:.3f}", row[4]))

    print(f"near pairs (gap <= {args.max_gap:g} km): {len(rows)}")
    print(f"saved: {args.csv}")
    print("\nTop pairs (parallel-contact length is a heuristic, not a proof of a useful rigid group):")
    print(f"{'prefectures':<18} {'min gap':>9} {'parallel':>10} {'features':>9}")
    for one, two, distance, parallel, features in rows[:args.top]:
        print(f"{one}-{two:<12} {distance:>8.2f}km {parallel:>9.2f}km {features:>9}")


if __name__ == "__main__":
    main()
