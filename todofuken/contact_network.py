#!/usr/bin/env python3
r"""Measure curved boundary proximity and exact contact features.

Run from todofuken/:
    uv run python .\contact_network.py .\results\world-record\seed.csv

For each prefecture pair this measures, in both directions, the boundary
arclength whose distance to the other complete polyline boundary is at most r.
It does not require parallel edges. Segment/capsule intersections are computed
analytically and intervals on each source segment are unioned before lengths
are summed, preventing double counting at target-vertex joins.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

try:
    import metric
except ModuleNotFoundError:  # Geometry helpers are also testable without the official files.
    metric = None


@dataclass(frozen=True, slots=True)
class Edge:
    index: int
    ax: int
    ay: int
    bx: int
    by: int

    @property
    def dx(self) -> int:
        return self.bx - self.ax

    @property
    def dy(self) -> int:
        return self.by - self.ay

    @property
    def length(self) -> float:
        return math.hypot(self.dx, self.dy)

    @property
    def length2(self) -> int:
        return self.dx * self.dx + self.dy * self.dy

    @property
    def bbox(self) -> tuple[int, int, int, int]:
        return min(self.ax, self.bx), min(self.ay, self.by), max(self.ax, self.bx), max(self.ay, self.by)


@dataclass(slots=True)
class Boundary:
    name: str
    vertices: list[tuple[int, int]]
    edges: list[Edge]
    bbox: tuple[int, int, int, int]
    perimeter: float


def make_boundary(name: str, angle: int, x: int, y: int, shapes: dict) -> Boundary:
    if metric is None:
        raise RuntimeError("run from todofuken/ so the official metric.py is importable")
    ring = metric.turned(shapes[name], angle)[0]
    vertices = [(x + px, y + py) for px, py in ring]
    edges = [
        Edge(i, *vertices[i], *vertices[(i + 1) % len(vertices)])
        for i in range(len(vertices))
        if vertices[i] != vertices[(i + 1) % len(vertices)]
    ]
    x0 = min(p[0] for p in vertices)
    y0 = min(p[1] for p in vertices)
    x1 = max(p[0] for p in vertices)
    y1 = max(p[1] for p in vertices)
    return Boundary(name, vertices, edges, (x0, y0, x1, y1), sum(e.length for e in edges))


def _radius_label(radius_km: float) -> str:
    """Use 3 decimals normally, retaining sub-metre precision when needed."""
    rounded = round(radius_km, 3)
    if math.isclose(radius_km, rounded, rel_tol=0.0, abs_tol=1e-12):
        return f"{rounded:.3f}"
    return f"{radius_km:.6f}".rstrip("0").rstrip(".")


def radii_to_units(radii_km: list[float]) -> list[float]:
    """Convert km to 0.01-km coordinate units without quantizing the radius."""
    if not radii_km or any(radius < 0 for radius in radii_km):
        raise ValueError("radii must be nonnegative and nonempty")
    return sorted(set(float(radius) * 100.0 for radius in radii_km))


def _bbox_gap(a: Edge, b: Edge) -> tuple[int, int]:
    ax0, ay0, ax1, ay1 = a.bbox
    bx0, by0, bx1, by1 = b.bbox
    return max(0, ax0 - bx1, bx0 - ax1), max(0, ay0 - by1, by0 - ay1)


def _cells_for_box(box: tuple[int, int, int, int], pad: int, cell: int) -> Iterable[tuple[int, int]]:
    x0, y0, x1, y1 = box
    for cy in range((y0 - pad) // cell, (y1 + pad) // cell + 1):
        for cx in range((x0 - pad) // cell, (x1 + pad) // cell + 1):
            yield cx, cy


def _make_grid(edges: list[Edge], cell: int) -> dict[tuple[int, int], list[int]]:
    grid: dict[tuple[int, int], list[int]] = {}
    for index, edge in enumerate(edges):
        for key in _cells_for_box(edge.bbox, 0, cell):
            grid.setdefault(key, []).append(index)
    return grid


def _clip_linear(
    interval: tuple[float, float] | None,
    value0: float,
    slope: float,
    lower: float,
    upper: float,
) -> tuple[float, float] | None:
    """Clip t interval to lower <= value0 + slope*t <= upper."""
    if interval is None:
        return None
    lo, hi = interval
    if abs(slope) <= 1e-15:
        return interval if lower - 1e-12 <= value0 <= upper + 1e-12 else None
    t0 = (lower - value0) / slope
    t1 = (upper - value0) / slope
    lo = max(lo, min(t0, t1))
    hi = min(hi, max(t0, t1))
    return (lo, hi) if lo <= hi + 1e-12 else None


def _circle_interval(
    sx: int, sy: int, dx: int, dy: int,
    cx: int, cy: int, radius: float,
) -> tuple[float, float] | None:
    """Parameters on S(t) within a circle around C."""
    qa = dx * dx + dy * dy
    wx, wy = sx - cx, sy - cy
    qb = 2.0 * (wx * dx + wy * dy)
    qc = wx * wx + wy * wy - radius * radius
    disc = qb * qb - 4.0 * qa * qc
    tolerance = 1e-12 * max(1.0, qb * qb, abs(4.0 * qa * qc))
    if disc < -tolerance:
        return None
    root = math.sqrt(max(0.0, disc))
    lo = max(0.0, (-qb - root) / (2.0 * qa))
    hi = min(1.0, (-qb + root) / (2.0 * qa))
    return (lo, hi) if lo <= hi + 1e-12 else None


def capsule_intervals(source: Edge, target: Edge, radius: float) -> list[tuple[float, float]]:
    """Return disjoint parameter intervals where source is within radius of target."""
    if radius < 0:
        raise ValueError("radius must be nonnegative")
    sx, sy, dx, dy = source.ax, source.ay, source.dx, source.dy
    vx, vy = target.dx, target.dy
    vlen2 = vx * vx + vy * vy
    if vlen2 == 0:
        circle = _circle_interval(sx, sy, dx, dy, target.ax, target.ay, radius)
        return [] if circle is None else [circle]

    wx, wy = sx - target.ax, sy - target.ay
    # The rectangular part: projection onto target lies in [0, |v|^2],
    # while perpendicular distance is at most radius.
    strip: tuple[float, float] | None = (0.0, 1.0)
    projection0 = wx * vx + wy * vy
    projection_d = dx * vx + dy * vy
    strip = _clip_linear(strip, projection0, projection_d, 0.0, float(vlen2))
    cross0 = vx * wy - vy * wx
    cross_d = vx * dy - vy * dx
    radius_cross = radius * math.sqrt(vlen2)
    strip = _clip_linear(strip, cross0, cross_d, -radius_cross, radius_cross)

    parts = [] if strip is None else [strip]
    for cx, cy in ((target.ax, target.ay), (target.bx, target.by)):
        cap = _circle_interval(sx, sy, dx, dy, cx, cy, radius)
        if cap is not None:
            parts.append(cap)
    if not parts:
        return []

    parts.sort()
    merged: list[list[float]] = []
    for lo, hi in parts:
        lo = max(0.0, min(1.0, lo))
        hi = max(0.0, min(1.0, hi))
        if not merged or lo > merged[-1][1] + 1e-11:
            merged.append([lo, hi])
        else:
            merged[-1][1] = max(merged[-1][1], hi)
    return [(lo, hi) for lo, hi in merged]


def _point_segment_distance2(px: int, py: int, edge: Edge) -> tuple[float, tuple[float, float]]:
    t = ((px - edge.ax) * edge.dx + (py - edge.ay) * edge.dy) / edge.length2
    t = max(0.0, min(1.0, t))
    qx = edge.ax + t * edge.dx
    qy = edge.ay + t * edge.dy
    return (px - qx) ** 2 + (py - qy) ** 2, (qx, qy)


def _orient(a: tuple[int, int], b: tuple[int, int], p: tuple[int, int]) -> int:
    return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])


def _on_segment(p: tuple[int, int], a: tuple[int, int], b: tuple[int, int]) -> bool:
    return _orient(a, b, p) == 0 and min(a[0], b[0]) <= p[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= p[1] <= max(a[1], b[1])


def _strictly_inside_segment(p: tuple[int, int], a: tuple[int, int], b: tuple[int, int]) -> bool:
    return p != a and p != b and _on_segment(p, a, b)


def _segment_contact(a: Edge, b: Edge) -> dict | None:
    """Classify an exact integer-coordinate contact of two closed segments."""
    a0, a1 = (a.ax, a.ay), (a.bx, a.by)
    b0, b1 = (b.ax, b.ay), (b.bx, b.by)

    # Positive-length collinear overlap is an EE contact even when one or
    # both segment endpoints also coincide.
    if _orient(a0, a1, b0) == 0 and _orient(a0, a1, b1) == 0:
        t0 = ((b0[0] - a.ax) * a.dx + (b0[1] - a.ay) * a.dy) / a.length2
        t1 = ((b1[0] - a.ax) * a.dx + (b1[1] - a.ay) * a.dy) / a.length2
        lo, hi = max(0.0, min(t0, t1)), min(1.0, max(t0, t1))
        if hi > lo + 1e-12:
            p = (a.ax + lo * a.dx, a.ay + lo * a.dy)
            q = (a.ax + hi * a.dx, a.ay + hi * a.dy)
            return {"kind": "EE", "points": [p, q], "overlap_units": (hi - lo) * a.length}

    common = {p for p in (a0, a1) if p in (b0, b1)}
    if common:
        return {"kind": "VV", "points": sorted(common)}

    ve_points = set()
    for p in (a0, a1):
        if _strictly_inside_segment(p, b0, b1):
            ve_points.add(p)
    for p in (b0, b1):
        if _strictly_inside_segment(p, a0, a1):
            ve_points.add(p)
    if ve_points:
        return {"kind": "VE", "points": sorted(ve_points)}

    o1 = _orient(a0, a1, b0)
    o2 = _orient(a0, a1, b1)
    o3 = _orient(b0, b1, a0)
    o4 = _orient(b0, b1, a1)
    if (o1 > 0 > o2 or o2 > 0 > o1) and (o3 > 0 > o4 or o4 > 0 > o3):
        den = a.dx * b.dy - a.dy * b.dx
        t = ((b.ax - a.ax) * b.dy - (b.ay - a.ay) * b.dx) / den
        point = (a.ax + t * a.dx, a.ay + t * a.dy)
        return {"kind": "EE", "points": [point], "overlap_units": 0.0}
    return None


def _segment_distance2(a: Edge, b: Edge) -> tuple[float, tuple[float, float], tuple[float, float]]:
    contact = _segment_contact(a, b)
    if contact is not None:
        point = contact["points"][0]
        return 0.0, (float(point[0]), float(point[1])), (float(point[0]), float(point[1]))
    candidates = []
    d2, q = _point_segment_distance2(a.ax, a.ay, b)
    candidates.append((d2, (float(a.ax), float(a.ay)), q))
    d2, q = _point_segment_distance2(a.bx, a.by, b)
    candidates.append((d2, (float(a.bx), float(a.by)), q))
    d2, q = _point_segment_distance2(b.ax, b.ay, a)
    candidates.append((d2, q, (float(b.ax), float(b.ay))))
    d2, q = _point_segment_distance2(b.bx, b.by, a)
    candidates.append((d2, q, (float(b.bx), float(b.by))))
    return min(candidates, key=lambda item: item[0])


def _merge_intervals(intervals: list[tuple[float, float]]) -> list[tuple[float, float]]:
    if not intervals:
        return []
    intervals.sort()
    merged: list[list[float]] = [[intervals[0][0], intervals[0][1]]]
    for lo, hi in intervals[1:]:
        if lo > merged[-1][1] + 1e-10:
            merged.append([lo, hi])
        else:
            merged[-1][1] = max(merged[-1][1], hi)
    return [(lo, hi) for lo, hi in merged]


def _interval_length(edges: list[Edge], by_edge: dict[int, list[tuple[float, float]]]) -> float:
    total_units = 0.0
    for index, intervals in by_edge.items():
        edge = edges[index]
        total_units += edge.length * sum(hi - lo for lo, hi in _merge_intervals(intervals))
    return total_units / 100.0



def _near_components(
    edges: list[Edge], by_edge: dict[int, list[tuple[float, float]]],
) -> list[dict]:
    """Return connected positive-length near-boundary runs in cyclic perimeter order.

    start_km/end_km are arclength coordinates from the first vertex. For a run
    crossing the ring seam, end_km is smaller than start_km and wraps is true.
    """
    perimeter_units = sum(edge.length for edge in edges)
    if perimeter_units <= 0:
        return []

    pieces: list[tuple[float, float]] = []
    offset = 0.0
    for index, edge in enumerate(edges):
        for lo, hi in _merge_intervals(by_edge.get(index, [])):
            start = offset + lo * edge.length
            end = offset + hi * edge.length
            if end - start > 1e-9:
                pieces.append((start, end))
        offset += edge.length

    if not pieces:
        return []

    pieces.sort()
    merged: list[list[float]] = []
    for start, end in pieces:
        if not merged or start > merged[-1][1] + 1e-8:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)

    components: list[dict] = []
    if (len(merged) > 1 and merged[0][0] <= 1e-8
            and perimeter_units - merged[-1][1] <= 1e-8):
        first, last = merged[0], merged[-1]
        components.append({
            "start_km": last[0] / 100.0,
            "end_km": first[1] / 100.0,
            "length_km": (perimeter_units - last[0] + first[1]) / 100.0,
            "wraps": True,
        })
        middle = merged[1:-1]
    else:
        middle = merged

    for start, end in middle:
        components.append({
            "start_km": start / 100.0,
            "end_km": end / 100.0,
            "length_km": (end - start) / 100.0,
            "wraps": False,
        })

    components.sort(key=lambda item: (-item["length_km"], item["start_km"]))
    return components


def _longest_component_km(components: list[dict]) -> float:
    return components[0]["length_km"] if components else 0.0


def analyze_boundary_pair(
    a: Boundary, b: Boundary, radii_units: list[float],
) -> dict | None:
    max_radius = max(radii_units)
    ax0, ay0, ax1, ay1 = a.bbox
    bx0, by0, bx1, by1 = b.bbox
    if max(0, ax0 - bx1, bx0 - ax1) > max_radius or max(0, ay0 - by1, by0 - ay1) > max_radius:
        return None

    pad = math.ceil(max_radius)
    cell = max(100, pad)
    grid_b = _make_grid(b.edges, cell)
    intervals_a = {r: {} for r in radii_units}
    intervals_b = {r: {} for r in radii_units}
    min_d2 = math.inf
    closest = None
    vv_points: set[tuple[int, int]] = set()
    ve_points: set[tuple[int, int]] = set()
    ee_features: list[dict] = []
    ee_keys: set[tuple[int, int, str]] = set()

    for ia, ea in enumerate(a.edges):
        candidate_ids: set[int] = set()
        for key in _cells_for_box(ea.bbox, pad, cell):
            candidate_ids.update(grid_b.get(key, ()))
        for ib in candidate_ids:
            eb = b.edges[ib]
            gx, gy = _bbox_gap(ea, eb)
            if gx > max_radius or gy > max_radius or gx * gx + gy * gy > max_radius * max_radius:
                continue

            d2, pa, pb = _segment_distance2(ea, eb)
            if d2 < min_d2:
                min_d2 = d2
                closest = {"a_edge": ea.index, "b_edge": eb.index,
                           "point_a_km": [pa[0] / 100.0, pa[1] / 100.0],
                           "point_b_km": [pb[0] / 100.0, pb[1] / 100.0]}

            contact = _segment_contact(ea, eb)
            if contact is not None:
                if contact["kind"] == "VV":
                    vv_points.update(contact["points"])
                elif contact["kind"] == "VE":
                    ve_points.update(contact["points"])
                else:
                    key = (ea.index, eb.index, "EE")
                    if key not in ee_keys:
                        ee_keys.add(key)
                        ee_features.append({
                            "a_edge": ea.index,
                            "b_edge": eb.index,
                            "points_km": [[p[0] / 100.0, p[1] / 100.0] for p in contact["points"]],
                            "overlap_length_km": contact.get("overlap_units", 0.0) / 100.0,
                        })

            for radius in radii_units:
                ia_interval = capsule_intervals(ea, eb, float(radius))
                if ia_interval:
                    intervals_a[radius].setdefault(ia, []).extend(ia_interval)
                ib_interval = capsule_intervals(eb, ea, float(radius))
                if ib_interval:
                    intervals_b[radius].setdefault(ib, []).extend(ib_interval)

    if math.isinf(min_d2) or min_d2 > max_radius * max_radius:
        return None

    result = {
        "prefecture_a": a.name,
        "prefecture_b": b.name,
        "min_gap_km": math.sqrt(min_d2) / 100.0,
        "perimeter_a_km": a.perimeter / 100.0,
        "perimeter_b_km": b.perimeter / 100.0,
        "vv_contacts": len(vv_points),
        "ve_contacts": len(ve_points),
        "ee_features": len(ee_features),
        "coincident_boundary_a_km": _interval_length(a.edges, intervals_a.get(0, {})),
        "coincident_boundary_b_km": _interval_length(b.edges, intervals_b.get(0, {})),
        "near_lengths": {},
        "near_components": {},
        "contact_geometry": {
            "vv_points_km": [[x / 100.0, y / 100.0] for x, y in sorted(vv_points)],
            "ve_points_km": [[x / 100.0, y / 100.0] for x, y in sorted(ve_points)],
            "ee_features": ee_features,
            "closest": closest,
        },
    }
    for radius in radii_units:
        la = _interval_length(a.edges, intervals_a[radius])
        lb = _interval_length(b.edges, intervals_b[radius])
        components_a = _near_components(a.edges, intervals_a[radius])
        components_b = _near_components(b.edges, intervals_b[radius])
        label = _radius_label(radius / 100.0)
        result["near_lengths"][label] = {
            "a_km": la,
            "b_km": lb,
            "balanced_km": min(la, lb),
            "a_fraction": la / (a.perimeter / 100.0) if a.perimeter else 0.0,
            "b_fraction": lb / (b.perimeter / 100.0) if b.perimeter else 0.0,
            "a_run_count": len(components_a),
            "b_run_count": len(components_b),
            "a_longest_run_km": _longest_component_km(components_a),
            "b_longest_run_km": _longest_component_km(components_b),
        }
        result["near_components"][label] = {
            "a": components_a,
            "b": components_b,
        }
    return result


def analyze_layout(layout: list[tuple[str, int, int, int]], shapes: dict,
                   radii_km: list[float]) -> list[dict]:
    radii_units = radii_to_units(radii_km)
    if not radii_units or radii_units[0] < 0:
        raise ValueError("radii must be nonnegative and nonempty")
    boundaries = [make_boundary(name, angle, x, y, shapes) for name, angle, x, y in layout]
    rows = []
    for i, a in enumerate(boundaries):
        for b in boundaries[i + 1:]:
            result = analyze_boundary_pair(a, b, radii_units)
            if result is not None:
                rows.append(result)
    rows.sort(key=lambda row: (
        -row["near_lengths"][_radius_label(radii_units[-1] / 100.0)]["balanced_km"],
        row["min_gap_km"], row["prefecture_a"], row["prefecture_b"],
    ))
    return rows


def write_csv(path: Path, rows: list[dict], radii_km: list[float]) -> None:
    radii_units = radii_to_units(radii_km)
    fields = ["prefecture_a", "prefecture_b", "min_gap_km", "perimeter_a_km", "perimeter_b_km",
              "vv_contacts", "ve_contacts", "ee_features", "coincident_boundary_a_km", "coincident_boundary_b_km"]
    for units in radii_units:
        label = _radius_label(units / 100.0)
        fields.extend((
            f"a_near_km_{label}", f"b_near_km_{label}", f"balanced_near_km_{label}",
            f"a_fraction_{label}", f"b_fraction_{label}",
            f"a_run_count_{label}", f"b_run_count_{label}",
            f"a_longest_run_km_{label}", f"b_longest_run_km_{label}",
        ))
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            flat = {key: row[key] for key in fields if key in row}
            for radius, values in row["near_lengths"].items():
                flat[f"a_near_km_{radius}"] = f"{values['a_km']:.6f}"
                flat[f"b_near_km_{radius}"] = f"{values['b_km']:.6f}"
                flat[f"balanced_near_km_{radius}"] = f"{values['balanced_km']:.6f}"
                flat[f"a_fraction_{radius}"] = f"{values['a_fraction']:.6f}"
                flat[f"b_fraction_{radius}"] = f"{values['b_fraction']:.6f}"
                flat[f"a_run_count_{radius}"] = values["a_run_count"]
                flat[f"b_run_count_{radius}"] = values["b_run_count"]
                flat[f"a_longest_run_km_{radius}"] = f"{values['a_longest_run_km']:.6f}"
                flat[f"b_longest_run_km_{radius}"] = f"{values['b_longest_run_km']:.6f}"
            for key in fields:
                if key in flat and isinstance(flat[key], float):
                    flat[key] = f"{flat[key]:.6f}"
            writer.writerow(flat)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Measure two-sided curved boundary proximity and exact contact features."
    )
    parser.add_argument("layout", nargs="?", default="submission.csv",
                        help="official layout CSV, TP1 code, or URL (default: submission.csv)")
    parser.add_argument("--radii", nargs="+", type=float,
                        default=[0.0, 0.01, 0.03, 0.05, 0.10, 0.25],
                        help="boundary-proximity radii in km (default: 0 0.01 0.03 0.05 0.10 0.25)")
    parser.add_argument("--csv", type=Path, default=Path("contact_network.csv"))
    parser.add_argument("--json", type=Path, default=Path("contact_network.json"))
    parser.add_argument("--top", type=int, default=30)
    args = parser.parse_args()
    if args.top < 1 or not args.radii or any(radius < 0 for radius in args.radii):
        parser.error("--top must be positive and --radii must be nonnegative")

    if metric is None:
        parser.error("run this command from todofuken/ so metric.py can be imported")
    shapes = metric.load_shapes()
    layout = metric.read_csv(args.layout) if Path(args.layout).is_file() else metric.read_code(args.layout, shapes)
    side, width, height, _, _ = metric.judge(layout, shapes)
    radii_units = radii_to_units(args.radii)
    radii = [r / 100.0 for r in radii_units]
    print(f"VALID input: {side / 100:.2f} km ({width / 100:.2f} x {height / 100:.2f} km)")
    print("Measuring boundary arclength within each radius; no parallel-edge filter is used.")
    rows = analyze_layout(layout, shapes, radii)
    write_csv(args.csv, rows, radii)
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.json.write_text(json.dumps({
        "layout_score_km": side / 100.0,
        "radii_km": radii,
        "measurement": "two-sided arclength of each boundary lying within radius of the other complete boundary",
        "rows": rows,
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    print(f"near pairs (minimum gap <= {max(radii):.3f} km): {len(rows)}")
    print(f"saved: {args.csv}")
    print(f"saved: {args.json}")
    max_label = _radius_label(max(radii))
    print(f"\nTop pairs (ranked by balanced near-boundary length at r={max_label} km):")
    print(f"{'prefectures':<18} {'min gap':>9} {'A near':>9} {'B near':>9} {'balanced':>10} {'VV/VE/EE':>10}")
    for row in rows[:args.top]:
        v = row["near_lengths"][max_label]
        types = f"{row['vv_contacts']}/{row['ve_contacts']}/{row['ee_features']}"
        print(f"{row['prefecture_a']}-{row['prefecture_b']:<12} {row['min_gap_km']:>8.3f} "
              f"{v['a_km']:>8.3f} {v['b_km']:>8.3f} {v['balanced_km']:>9.3f} {types:>10}")


if __name__ == "__main__":
    main()