#!/usr/bin/env python3
"""Cluster-preserving LNS for the Alphabet Packing puzzle.

Rigid local neighborhoods are discovered from polygon-boundary proximity.
The exact boundary-supporting letters are released together with nearby
contact partners, and the requested anchor motif (default U+T) is preserved.
All other letters remain fixed. Every returned layout is checked by the
official checker; the open-dimension search is bounded by the current best
square size so it cannot wander arbitrarily far from the incumbent.

Run from the project root, for example:
    uv run python scripts/cluster_lns.py --runs 8 --time-limit 20
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
import random
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
SHAPES_SHA256 = "e34c8b7dff726a360dcdfd00ccb5c77a174e1235d0f8cc2cd1126dc3d6aa0e11"
ROTATIONS = [{"start": 0.0, "end": 360.0, "mirror": False}]
FIXED_ROTATIONS = [{"start": 0.0, "end": 0.0, "mirror": False}]


@dataclass(frozen=True)
class Pose:
    angle: int  # hundredths of a degree
    x: float    # solver x-translation (pixels)
    y: float    # solver y-translation (pixels; y-up)


@dataclass
class ClusterPose:
    letters: tuple[str, ...]
    anchor: tuple[float, float]
    poses: dict[str, Pose]


@dataclass
class MovableMeta:
    kind: str
    letter: str | None = None
    cluster: ClusterPose | None = None
    base_pose: Pose | None = None


def fail(message: str) -> None:
    raise RuntimeError(message)


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Cluster-preserving local repacking")
    ap.add_argument("--seed-csv", type=Path, default=Path("results/site-best.csv"))
    ap.add_argument("--shapes", type=Path, default=Path("data/shapes.json"))
    ap.add_argument("--checker", type=Path, default=Path("tools/official-checker/check.py"))
    ap.add_argument("--output-dir", type=Path, default=Path("results/cluster-lns"))
    ap.add_argument("--clusters", default="UT", help="anchor motifs to preserve, e.g. UT")
    ap.add_argument("--runs", type=int, default=12)
    ap.add_argument("--time-limit", type=float, default=25.0)
    ap.add_argument("--bin-size", type=float, default=0.0,
                    help="maximum square side; 0 means current best score + 0.05 px")
    ap.add_argument("--spacing", type=float, default=0.0,
                    help="minimum spacing; 0 preserves legal edge-touching seed layouts")
    ap.add_argument("--jitter", type=float, default=0.0,
                    help="max internal cluster translation jitter per member, in pixels")
    ap.add_argument("--jitter-angle", type=float, default=0.0,
                    help="max internal cluster angle jitter per member, in degrees")
    ap.add_argument("--contact-threshold", type=float, default=1.25,
                    help="letters this close along their polygon boundaries are grouped")
    ap.add_argument("--group-max-size", type=int, default=4,
                    help="maximum letters in an automatically generated rigid group")
    ap.add_argument("--groups-per-run", type=int, default=2,
                    help="maximum disjoint local groups released in one run")
    ap.add_argument("--seed", type=int, default=20261218)
    ap.add_argument("--verbosity", type=int, default=0)
    return ap.parse_args()


def parse_clusters(spec: str) -> list[tuple[str, ...]]:
    groups: list[tuple[str, ...]] = []
    seen: set[str] = set()
    for raw in spec.split(","):
        group = tuple(raw.strip().upper())
        if len(group) < 2 or any(ch not in LETTERS for ch in group) or len(set(group)) != len(group):
            fail(f"invalid cluster {raw!r}: use at least two distinct letters, e.g. UT")
        overlap = seen.intersection(group)
        if overlap:
            fail(f"letters appear in more than one cluster: {''.join(sorted(overlap))}")
        seen.update(group)
        groups.append(group)
    if not groups:
        fail("at least one cluster is required")
    return groups


def official_turn(rings: list[list[list[int]]], angle100: int) -> list[list[tuple[int, int]]]:
    """Exact fixed-point transform from the official checker."""
    a = angle100 % 36000
    r = a / 100 * math.pi / 180
    c = math.floor(math.cos(r) * 2**20 + 0.5)
    s = math.floor(math.sin(r) * 2**20 + 0.5)
    return [
        [
            ((100 * (c * u - s * v) + 2**27) >> 28,
             (100 * (-s * u - c * v) + 2**27) >> 28)
            for u, v in ring
        ]
        for ring in rings
    ]


def load_shapes(path: Path) -> dict[str, list[list[list[int]]]]:
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != SHAPES_SHA256:
        fail(f"shapes.json hash mismatch: {digest}")
    shapes = json.loads(data)
    if set(shapes) != set(LETTERS):
        fail("shapes.json must contain exactly A-Z")
    return shapes


def read_csv(path: Path) -> dict[str, tuple[int, int, int]]:
    rows: dict[str, tuple[int, int, int]] = {}
    with path.open(newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(line for line in f if line.strip() and not line.lstrip().startswith("#"))
        if reader.fieldnames is None or [x.strip().lower() for x in reader.fieldnames] != ["char", "deg", "x", "y"]:
            fail(f"{path}: expected CSV header char,deg,x,y")
        for row in reader:
            ch = row["char"].strip().upper()
            if ch in rows or ch not in LETTERS:
                fail(f"{path}: duplicate or invalid character {ch!r}")
            vals = [float(row[k]) for k in ("deg", "x", "y")]
            if any(not math.isfinite(v) for v in vals):
                fail(f"{path}: non-finite numeric value for {ch}")
            a, x, y = (int(round(v * 100)) for v in vals)
            if not 0 <= a < 36000:
                fail(f"{path}: {ch} angle is outside [0, 360)")
            rows[ch] = (a, x, y)
    if set(rows) != set(LETTERS):
        fail(f"{path}: expected each A-Z exactly once; got {''.join(sorted(rows))}")
    return rows


def run_official_checker(checker: Path, input_csv: Path, normalized_csv: Path) -> tuple[float, str, str]:
    cmd = [sys.executable, str(checker), str(input_csv), "--csv", str(normalized_csv)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    output = proc.stdout + proc.stderr
    if proc.returncode != 0 or "VALID" not in proc.stdout:
        reason = next((line for line in output.splitlines() if "INVALID" in line), output.strip())
        fail(f"official checker rejected {input_csv.name}: {reason}")
    match = re.search(r"score:\s*([0-9]+(?:\.[0-9]+)?)\s*px", proc.stdout)
    code_match = re.search(r"code:\s*(AP1\S+)", proc.stdout)
    if not match:
        fail(f"could not parse official checker score:\n{proc.stdout}")
    return float(match.group(1)), (code_match.group(1) if code_match else ""), proc.stdout


def poses_from_rows(rows: dict[str, tuple[int, int, int]], height: float) -> dict[str, Pose]:
    return {ch: Pose(a, x / 100.0, height - y / 100.0) for ch, (a, x, y) in rows.items()}


def translated_for_checker(shapes: dict[str, Any], ch: str, pose: Pose, height: float) -> list[list[tuple[int, int]]]:
    rings = official_turn(shapes[ch], pose.angle)
    dx = int(round(pose.x * 100))
    dy = int(round((height - pose.y) * 100))
    return [[(x + dx, y + dy) for x, y in ring] for ring in rings]


def cluster_is_internally_valid(
    cluster: ClusterPose,
    shapes: dict[str, Any],
    height: float,
    checker_module: Any,
) -> bool:
    letters = cluster.letters
    outlines = {ch: translated_for_checker(shapes, ch, cluster.poses[ch], height) for ch in letters}
    for i, one in enumerate(letters):
        for two in letters[i + 1:]:
            if checker_module.overlap(outlines[one], outlines[two]):
                return False
    return True


def jitter_cluster(
    group: tuple[str, ...],
    poses: dict[str, Pose],
    shapes: dict[str, Any],
    height: float,
    checker_module: Any,
    rng: random.Random,
    jitter_xy: float,
    jitter_angle: float,
) -> ClusterPose:
    base = {ch: poses[ch] for ch in group}
    anchor_ch = group[0]
    anchor_pose = base[anchor_ch]
    if jitter_xy <= 0 and jitter_angle <= 0:
        cluster = ClusterPose(group, (anchor_pose.x, anchor_pose.y), base)
        if not cluster_is_internally_valid(cluster, shapes, height, checker_module):
            fail(f"seed cluster {''.join(group)} is internally overlapping")
        return cluster

    # Keep the first member as the local anchor. Perturb the other members only;
    # every proposed internal arrangement is checked with the official overlap
    # predicate before it is passed to PackingSolver.
    accepted = dict(base)
    for ch in group[1:]:
        original = base[ch]
        found: Pose | None = None
        for _ in range(100):
            dx = round(rng.uniform(-jitter_xy, jitter_xy) * 100) / 100 if jitter_xy else 0.0
            dy = round(rng.uniform(-jitter_xy, jitter_xy) * 100) / 100 if jitter_xy else 0.0
            da = int(round(rng.uniform(-jitter_angle, jitter_angle) * 100)) if jitter_angle else 0
            accepted[ch] = Pose((original.angle + da) % 36000, original.x + dx, original.y + dy)
            trial = ClusterPose(group, (anchor_pose.x, anchor_pose.y), dict(accepted))
            if cluster_is_internally_valid(trial, shapes, height, checker_module):
                found = accepted[ch]
                break
        accepted[ch] = found if found is not None else original

    result = ClusterPose(group, (anchor_pose.x, anchor_pose.y), accepted)
    if (not cluster_is_internally_valid(result, shapes, height, checker_module)
            or not cluster_clear_of_seed(result, poses, shapes, height, checker_module)):
        # Preserve a feasible incumbent pose when a perturbation would hit a
        # glyph that remains fixed outside this macro.
        result = ClusterPose(group, (anchor_pose.x, anchor_pose.y), base)
    return result


def cluster_clear_of_seed(
    cluster: ClusterPose,
    all_poses: dict[str, Pose],
    shapes: dict[str, Any],
    height: float,
    checker_module: Any,
) -> bool:
    """Check a jittered macro against every other glyph at its seed pose."""
    members = set(cluster.letters)
    moved = {
        ch: translated_for_checker(shapes, ch, cluster.poses[ch], height)
        for ch in cluster.letters
    }
    for ch in cluster.letters:
        for other in LETTERS:
            if other in members:
                continue
            fixed_outline = translated_for_checker(
                shapes, other, all_poses[other], height
            )
            if checker_module.overlap(moved[ch], fixed_outline):
                return False
    return True


def turn_outer_solver_points(shapes: dict[str, Any], ch: str, angle100: int) -> list[tuple[float, float]]:
    # The source polygons use font-style y-up coordinates. The official
    # checker emits y-down points; negating that y coordinate restores y-up.
    ring = official_turn(shapes[ch], angle100)[0]
    points = [(x / 100.0, -y / 100.0) for x, y in ring]
    # PackingSolver's polygon convention is counter-clockwise. Font outlines
    # are commonly clockwise, so normalize the outer ring before building it.
    area2 = sum(
        points[i][0] * points[(i + 1) % len(points)][1]
        - points[(i + 1) % len(points)][0] * points[i][1]
        for i in range(len(points))
    )
    if area2 < 0:
        points.reverse()
    return points


def bbox(points: list[tuple[float, float]], dx: float = 0.0, dy: float = 0.0) -> tuple[float, float, float, float]:
    xs = [p[0] + dx for p in points]
    ys = [p[1] + dy for p in points]
    return min(xs), min(ys), max(xs), max(ys)


def bbox_gap(a: tuple[float, float, float, float], b: tuple[float, float, float, float]) -> float:
    dx = max(0.0, a[0] - b[2], b[0] - a[2])
    dy = max(0.0, a[1] - b[3], b[1] - a[3])
    return math.hypot(dx, dy)


def placed_rings(
    checker_module: Any,
    shapes: dict[str, Any],
    rows: dict[str, tuple[int, int, int]],
) -> dict[str, list[list[tuple[int, int]]]]:
    placed: dict[str, list[list[tuple[int, int]]]] = {}
    for ch, (angle, x, y) in rows.items():
        placed[ch] = [
            [(u + x, v + y) for u, v in ring]
            for ring in checker_module.turned(shapes[ch], angle)
        ]
    return placed


def box_gap(a: tuple[int, int, int, int], b: tuple[int, int, int, int]) -> float:
    dx = max(0, a[0] - b[2], b[0] - a[2])
    dy = max(0, a[1] - b[3], b[1] - a[3])
    return math.hypot(dx, dy) / 100.0


def point_segment_distance2(p, a, b) -> float:
    vx, vy = b[0] - a[0], b[1] - a[1]
    wx, wy = p[0] - a[0], p[1] - a[1]
    vv = vx * vx + vy * vy
    if vv == 0:
        return wx * wx + wy * wy
    t = max(0.0, min(1.0, (wx * vx + wy * vy) / vv))
    dx, dy = p[0] - (a[0] + t * vx), p[1] - (a[1] + t * vy)
    return dx * dx + dy * dy


def segment_distance2(a, b, c, d) -> float:
    def orient(p, q, r):
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])

    def on_segment(p, q, r):
        return (min(p[0], r[0]) <= q[0] <= max(p[0], r[0])
                and min(p[1], r[1]) <= q[1] <= max(p[1], r[1]))

    o1, o2 = orient(a, b, c), orient(a, b, d)
    o3, o4 = orient(c, d, a), orient(c, d, b)
    if ((o1 == 0 and on_segment(a, c, b))
            or (o2 == 0 and on_segment(a, d, b))
            or (o3 == 0 and on_segment(c, a, d))
            or (o4 == 0 and on_segment(c, b, d))
            or (((o1 > 0 and o2 < 0) or (o1 < 0 and o2 > 0))
                and ((o3 > 0 and o4 < 0) or (o3 < 0 and o4 > 0)))):
        return 0.0
    return min(
        point_segment_distance2(a, c, d),
        point_segment_distance2(b, c, d),
        point_segment_distance2(c, a, b),
        point_segment_distance2(d, a, b),
    )


def outline_edges(rings):
    result = []
    for ring in rings:
        for i, b in enumerate(ring):
            a = ring[i - 1]
            result.append((a, b, min(a[0], b[0]), min(a[1], b[1]),
                           max(a[0], b[0]), max(a[1], b[1])))
    return result


def polygon_boundary_distance(rings_a, rings_b, limit_px: float) -> float:
    limit2 = (limit_px * 100.0) ** 2
    edges_a, edges_b = outline_edges(rings_a), outline_edges(rings_b)
    best2 = limit2
    for a, b, ax0, ay0, ax1, ay1 in edges_a:
        for c, d, bx0, by0, bx1, by1 in edges_b:
            dx = max(0, ax0 - bx1, bx0 - ax1)
            dy = max(0, ay0 - by1, by0 - ay1)
            if dx * dx + dy * dy >= best2:
                continue
            d2 = segment_distance2(a, b, c, d)
            if d2 < best2:
                best2 = d2
                if best2 == 0:
                    return 0.0
    return math.sqrt(best2) / 100.0


def build_local_groups(
    rows: dict[str, tuple[int, int, int]],
    shapes: dict[str, Any],
    checker_module: Any,
    score: float,
    anchor_groups: list[tuple[str, ...]],
    contact_threshold: float,
    max_group_size: int,
) -> tuple[list[tuple[str, ...]], list[tuple[str, ...]]]:
    """Create small rigid neighborhoods around boundary-critical letters.

    Adjacency is based on polygon-boundary distance, not independent AABB
    proximity. This avoids freeing one member of a tightly interlocked motif.
    """
    placed = placed_rings(checker_module, shapes, rows)
    boxes = {ch: checker_module.box(placed[ch]) for ch in LETTERS}
    neighbors: dict[str, list[tuple[float, str]]] = {ch: [] for ch in LETTERS}
    for i, a in enumerate(LETTERS):
        for b in LETTERS[i + 1:]:
            if box_gap(boxes[a], boxes[b]) > contact_threshold:
                continue
            d = polygon_boundary_distance(placed[a], placed[b], contact_threshold)
            if d <= contact_threshold:
                neighbors[a].append((d, b))
                neighbors[b].append((d, a))
    for ch in LETTERS:
        neighbors[ch].sort()

    xs0 = {ch: boxes[ch][0] for ch in LETTERS}
    ys0 = {ch: boxes[ch][1] for ch in LETTERS}
    xs1 = {ch: boxes[ch][2] for ch in LETTERS}
    ys1 = {ch: boxes[ch][3] for ch in LETTERS}
    x_min, y_min = min(xs0.values()), min(ys0.values())
    x_max, y_max = max(xs1.values()), max(ys1.values())
    margin = max(2.0, 0.025 * score)
    boundary = {
        ch for ch in LETTERS
        if min(xs0[ch] - x_min, ys0[ch] - y_min,
               x_max - xs1[ch], y_max - ys1[ch]) <= margin * 100
    }
    # The exact extremal letters must be released together: otherwise a
    # remaining fixed letter pins the old width/height and makes compression
    # mathematically impossible.
    critical = set()
    tol = 1  # one hundredth of a pixel
    for ch in LETTERS:
        if (xs0[ch] <= x_min + tol or ys0[ch] <= y_min + tol
                or xs1[ch] >= x_max - tol or ys1[ch] >= y_max - tol):
            critical.add(ch)

    groups: set[tuple[str, ...]] = set(tuple(g) for g in anchor_groups)
    mandatory_raw: list[tuple[str, ...]] = []
    # Boundary groups: keep the boundary letter with its closest touching or
    # near-touching partners; never split a specified anchor motif such as UT.
    anchor_union = set(ch for g in anchor_groups for ch in g)
    anchor_of = {ch: tuple(g) for g in anchor_groups for ch in g}
    for ch in sorted(boundary):
        members = [ch]
        if ch in anchor_of:
            members.extend(x for x in anchor_of[ch] if x not in members)
        for _, other in neighbors[ch]:
            if other not in members and len(members) < max_group_size:
                members.append(other)
        # If a group touches an anchor member, retain only that member's own
        # anchor motif (not every anchor supplied on the command line).
        for member in list(members):
            if member in anchor_of:
                members.extend(x for x in anchor_of[member] if x not in members)
        members = [x for x in LETTERS if x in set(members)]
        group = tuple(members)
        groups.add(group)
        if ch in critical:
            mandatory_raw.append(group)

        # Also retain a two-letter motif as a smaller alternative; this can
        # be more useful than moving a whole local neighborhood rigidly.
        for _, other in neighbors[ch][:max_group_size - 1]:
            pair = {ch, other}
            if pair & anchor_union:
                pair |= anchor_union
            groups.add(tuple(x for x in LETTERS if x in pair))

    # A small set of the tightest contact pairs provides interior moves too.
    contact_pairs = []
    for ch in LETTERS:
        for d, other in neighbors[ch]:
            if ch < other:
                contact_pairs.append((d, ch, other))
    contact_pairs.sort()
    for _, a, b in contact_pairs[:18]:
        pair = {a, b}
        if pair & anchor_union:
            pair |= anchor_union
        groups.add(tuple(ch for ch in LETTERS if ch in pair))

    # Merge mandatory support groups that share a member. This avoids placing
    # the same glyph into two independently moving solver items.
    merged: list[set[str]] = []
    for raw in mandatory_raw:
        cur = set(raw)
        changed = True
        while changed:
            changed = False
            rest = []
            for old in merged:
                if cur & old:
                    cur |= old
                    changed = True
                else:
                    rest.append(old)
            merged = rest
        merged.append(cur)
    mandatory = [tuple(ch for ch in LETTERS if ch in g) for g in merged]
    for group in mandatory:
        groups.add(group)

    # Drop only very large optional groups. Mandatory extremal groups are kept
    # even when larger: they are needed to release every old boundary support.
    ordered = sorted(groups, key=lambda g: (len(g), g))
    result: list[tuple[str, ...]] = []
    mandatory_set = set(mandatory)
    for group in ordered:
        if group not in mandatory_set and len(group) > max(max_group_size, len(anchor_union)):
            continue
        if group not in result:
            result.append(group)
    for group in anchor_groups:
        if group not in result:
            result.insert(0, group)
    return result, mandatory


def choose_run_groups(
    groups: list[tuple[str, ...]],
    mandatory_groups: list[tuple[str, ...]],
    anchor_groups: list[tuple[str, ...]],
    max_groups: int,
    rng: random.Random,
) -> tuple[list[tuple[str, ...]], list[str]]:
    # Randomized group selection produces genuinely different instances on
    # repeated runs. Overlapping neighborhoods are never released separately.
    pool = list(groups)
    rng.shuffle(pool)
    anchor = rng.choice(anchor_groups) if anchor_groups else None
    selected: list[tuple[str, ...]] = list(mandatory_groups)
    used: set[str] = {ch for g in selected for ch in g}
    if anchor is not None and not any(set(anchor) & set(g) for g in selected):
        if rng.random() < 0.65:
            selected.append(anchor)
            used.update(anchor)
    optional_limit = max_groups
    optional_added = 0
    for group in pool:
        if optional_added >= optional_limit:
            break
        if any(ch in used for ch in group):
            continue
        if len(group) == 1 and rng.random() < 0.5:
            continue
        selected.append(group)
        used.update(group)
        optional_added += 1
    if not selected and pool:
        selected = [pool[0]]
        used.update(pool[0])
    clusters = [g for g in selected if len(g) >= 2]
    singles = sorted(ch for g in selected if len(g) == 1 for ch in g)
    return clusters, singles

def parse_free_letters(spec: str, clusters: list[tuple[str, ...]]) -> list[str]:
    requested = [ch for ch in re.split(r"[,\s]+", spec.upper()) if ch]
    cluster_letters = {ch for group in clusters for ch in group}
    letters: set[str] = set()
    for token in requested:
        for ch in token:
            if ch not in LETTERS:
                fail(f"invalid free letter {ch!r}")
            if ch in cluster_letters:
                fail(f"{ch} is already part of a rigid cluster")
            letters.add(ch)
    return sorted(letters)


def make_shape_json(psi: Any, points: list[tuple[float, float]]) -> dict[str, Any]:
    shape = psi.build_shape(points)
    return psi.ShapeWithHoles(shape, []).to_json()


def make_solver_instance(
    psi: Any,
    shapes: dict[str, Any],
    poses: dict[str, Pose],
    clusters: list[ClusterPose],
    free_singletons: list[str],
    bin_size: float,
    spacing: float,
) -> tuple[Any, dict[int, MovableMeta], dict[str, int]]:
    cluster_letters = {ch for c in clusters for ch in c.letters}
    free_set = set(free_singletons)
    item_types: list[dict[str, Any]] = []
    fixed_items: list[dict[str, Any]] = []
    movable_meta: dict[int, MovableMeta] = {}
    singleton_type_ids: dict[str, int] = {}

    # One item type per original character, with its current seed rotation
    # already baked into its geometry. Fixed instances then use angle=0.
    for ch in LETTERS:
        if ch in cluster_letters:
            continue
        pose = poses[ch]
        shape_json = make_shape_json(psi, turn_outer_solver_points(shapes, ch, pose.angle))
        item = dict(shape_json)
        item["copies"] = 1
        if ch in free_set:
            item["allowed_rotations"] = ROTATIONS
            item_type_id = len(item_types)
            movable_meta[item_type_id] = MovableMeta("singleton", letter=ch, base_pose=pose)
        else:
            item["allowed_rotations"] = FIXED_ROTATIONS
            item_type_id = len(item_types)
            fixed_items.append({
                "item_type_id": item_type_id,
                "bl_corner": {"x": pose.x, "y": pose.y},
                "angle": 0.0,
                "mirror": False,
            })
        item_types.append(item)
        singleton_type_ids[ch] = item_type_id

    # Each cluster is one item type consisting of several component outlines.
    # Component coordinates are shifted into one common local frame around the
    # first cluster member's original reference point.
    for cluster in clusters:
        ax, ay = cluster.anchor
        components = []
        for ch in cluster.letters:
            p = cluster.poses[ch]
            local_points = [
                (x + p.x - ax, y + p.y - ay)
                for x, y in turn_outer_solver_points(shapes, ch, p.angle)
            ]
            components.append(make_shape_json(psi, local_points))
        item_type_id = len(item_types)
        item_types.append({
            "shapes": components,
            "copies": 1,
            "allowed_rotations": ROTATIONS,
        })
        movable_meta[item_type_id] = MovableMeta("cluster", cluster=cluster)

    bin_shape = dict(psi.build_rectangle(0.0, bin_size, 0.0, bin_size).to_json())
    bin_shape.update({"copies": 1, "item_bin_minimum_spacing": 0.0, "fixed_items": fixed_items})
    instance_data = {
        "objective": "open-dimension-xy",
        "parameters": {
            "item_item_minimum_spacing": spacing,
            "open_dimension_xy_aspect_ratio": 1.0,
        },
        "bin_types": [bin_shape],
        "item_types": item_types,
    }
    builder = psi.InstanceBuilder()
    from io import StringIO
    builder.read(StringIO(json.dumps(instance_data)))
    instance = builder.build()
    return instance, movable_meta, singleton_type_ids


def expand_solution(
    solution: Any,
    movable_meta: dict[int, MovableMeta],
    seed_rows: dict[str, tuple[int, int, int]],
    height: float,
) -> dict[str, tuple[float, float, float]]:
    out: dict[str, tuple[float, float, float]] = {
        ch: (a / 100.0, x / 100.0, y / 100.0)
        for ch, (a, x, y) in seed_rows.items()
    }
    seen: set[int] = set()
    for item in solution.bin(0).items:
        if item.is_fixed:
            continue
        type_id = int(item.item_type_id)
        meta = movable_meta.get(type_id)
        if meta is None:
            fail(f"unexpected non-fixed item type in solution: {type_id}")
        seen.add(type_id)
        theta = float(item.angle)
        ddeg100 = int(round(theta * 100))
        theta = ddeg100 / 100.0
        bx = float(item.bl_corner.x)
        by = float(item.bl_corner.y)
        if meta.kind == "singleton":
            assert meta.letter is not None and meta.base_pose is not None
            ch = meta.letter
            angle = (meta.base_pose.angle + ddeg100) % 36000
            out[ch] = (angle / 100.0, bx, height - by)
        else:
            assert meta.cluster is not None
            c = math.cos(math.radians(theta))
            s = math.sin(math.radians(theta))
            ax, ay = meta.cluster.anchor
            for ch in meta.cluster.letters:
                p = meta.cluster.poses[ch]
                dx, dy = p.x - ax, p.y - ay
                tx = bx + c * dx - s * dy
                ty = by + s * dx + c * dy
                angle = (p.angle + ddeg100) % 36000
                out[ch] = (angle / 100.0, tx, height - ty)
    if seen != set(movable_meta):
        missing = sorted(set(movable_meta) - seen)
        fail(f"solver did not return every movable item type; missing {missing}")
    return out


def write_raw_csv(path: Path, rows: dict[str, tuple[float, float, float]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["char", "deg", "x", "y"])
        for ch in LETTERS:
            angle, x, y = rows[ch]
            writer.writerow([ch, f"{angle % 360:.2f}", f"{x:.2f}", f"{y:.2f}"])


def load_checker_module(checker: Path) -> Any:
    spec = importlib.util.spec_from_file_location("alphabet_official_checker", checker)
    if spec is None or spec.loader is None:
        fail(f"cannot import official checker: {checker}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def render_best(checker: Path, csv_path: Path, output_dir: Path, code: str) -> None:
    png_path = output_dir / "best.png"
    cmd = [sys.executable, str(checker), str(csv_path), "--png", str(png_path)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode == 0 and png_path.is_file():
        print(f"Best image: {png_path}")
    else:
        print("WARNING: the checker could not render best.png")
        details = (proc.stdout + proc.stderr).strip()
        if details:
            print(details)
    if code:
        code_path = output_dir / "best.ap1.txt"
        code_path.write_text(code + "\n", encoding="utf-8")
        print(f"Best AP1 code: {code_path}")


def main() -> None:
    args = parse_args()
    clusters_spec = parse_clusters(args.clusters)
    for path in (args.seed_csv, args.shapes, args.checker):
        if not path.is_file():
            fail(f"file not found: {path}")
    if args.runs < 1 or args.time_limit <= 0 or args.bin_size < 0 or args.spacing < 0:
        fail("runs/time-limit/bin-size/spacing values are invalid")
    if args.jitter < 0 or args.jitter_angle < 0 or args.contact_threshold < 0.0:
        fail("jitter/contact-threshold values are invalid")
    if args.group_max_size < 2 or args.groups_per_run < 1:
        fail("group-max-size must be >=2 and groups-per-run must be >=1")

    import packingsolver.irregular as psi

    shapes = load_shapes(args.shapes)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    # The official checker locates shapes.json next to check.py. Give it a
    # private verified copy so the script works even when the data file lives
    # separately under data/.
    checker_dir = args.output_dir / ".official-checker"
    checker_dir.mkdir(parents=True, exist_ok=True)
    checker_path = checker_dir / args.checker.name
    shutil.copy2(args.checker, checker_path)
    shutil.copy2(args.shapes, checker_dir / "shapes.json")
    checker_module = load_checker_module(checker_path)
    rng = random.Random(args.seed)

    # Normalize and verify the submitted seed before using it as a frame.
    seed_normalized = args.output_dir / "seed.normalized.csv"
    seed_score, seed_code, _ = run_official_checker(
        checker_path, args.seed_csv, seed_normalized
    )
    best_path = args.output_dir / "best.csv"
    best_score, best_code = seed_score, seed_code
    best_source = seed_normalized

    # Preserve improvements from earlier invocations. A newer seed may itself
    # be better, so compare both rather than blindly overwriting best.csv.
    previous_normalized = args.output_dir / ".previous-best.normalized.csv"
    if best_path.is_file():
        try:
            previous_score, previous_code, _ = run_official_checker(
                checker_path, best_path, previous_normalized
            )
            if previous_score < best_score:
                best_score, best_code = previous_score, previous_code
                best_source = previous_normalized
                print(f"previous best retained: {previous_score:.2f}px")
        except Exception as exc:
            print(f"previous best ignored: {exc}")
    shutil.copy2(best_source, best_path)
    previous_normalized.unlink(missing_ok=True)
    current_rows = read_csv(best_path)
    current_score = best_score
    print(f"seed: {seed_score:.2f}px")
    print(f"starting incumbent: {best_score:.2f}px")
    if best_code:
        print(f"incumbent AP1 code: {best_code}")
    print(f"anchor clusters: {','.join(''.join(g) for g in clusters_spec)}")

    for run in range(1, args.runs + 1):
        # Keep a single common frame for all fixed and movable items.
        poses = poses_from_rows(current_rows, current_score)
        groups, mandatory_groups = build_local_groups(
            current_rows, shapes, checker_module, current_score, clusters_spec,
            args.contact_threshold, args.group_max_size,
        )
        chosen_groups, free_singles = choose_run_groups(
            groups, mandatory_groups, clusters_spec, args.groups_per_run, rng,
        )
        print(f"  detected local motifs: {len(groups)}; mandatory edge clusters: "
              f"{','.join(''.join(g) for g in mandatory_groups) or '-'}")
        print(f"  sampled extra motifs: "
              f"{','.join(''.join(g) for g in chosen_groups if g not in mandatory_groups) or '-'}")
        cluster_poses = [
            jitter_cluster(g, poses, shapes, current_score, checker_module, rng,
                           args.jitter, args.jitter_angle)
            for g in chosen_groups
        ]
        print(f"\n[{run:03d}/{args.runs:03d}] free clusters="
              f"{','.join(''.join(c.letters) for c in cluster_poses) or '-'}; "
              f"free singles={''.join(free_singles) or '-'}; "
              f"fixed={26 - sum(len(c.letters) for c in cluster_poses) - len(free_singles)}")

        # Freeze the exact seed used to build this instance. Every solution in
        # the pool is expanded relative to this same frame, even if an earlier
        # pool member improves the global current seed.
        run_seed_rows = dict(current_rows)
        run_seed_score = current_score
        instance, movable_meta, _ = make_solver_instance(
            psi, shapes, poses, cluster_poses, free_singles,
            (args.bin_size if args.bin_size > 0 else run_seed_score + 0.05), args.spacing,
        )
        params = psi.OptimizeParameters()
        params.time_limit = args.time_limit
        params.verbosity_level = args.verbosity
        params.maximum_size_of_the_solution_pool = 12
        output = psi.optimize(instance, params)
        solutions = list(getattr(output, "solutions", ())) or [output.solution]
        print(f"  solver: {output.solution_label}; time={output.time:.2f}s; "
              f"pool={len(solutions)}")

        for sol_pos, solution in enumerate(solutions, start=1):
            if not solution.feasible() or not solution.full():
                print(f"  [{sol_pos}] rejected: incomplete or infeasible")
                continue
            try:
                expanded = expand_solution(solution, movable_meta, run_seed_rows, run_seed_score)
            except Exception as exc:
                print(f"  [{sol_pos}] rejected while expanding composite item: {exc}")
                continue

            raw_path = args.output_dir / f".trial-{run:03d}-{sol_pos:02d}.raw.csv"
            candidate_path = args.output_dir / f"candidate-{run:03d}-{sol_pos:02d}.csv"
            candidate_path.unlink(missing_ok=True)
            write_raw_csv(raw_path, expanded)
            try:
                score, code, _ = run_official_checker(checker_path, raw_path, candidate_path)
            except Exception as exc:
                print(f"  [{sol_pos}] rejected by official checker: {exc}")
                continue
            finally:
                raw_path.unlink(missing_ok=True)

            print(f"  [{sol_pos}] official: {score:.2f}px; saved {candidate_path}")
            if score + 1e-9 < best_score:
                best_score = score
                best_code = code
                shutil.copy2(candidate_path, best_path)
                current_rows = read_csv(candidate_path)
                current_score = score
                print(f"      BEST: {best_score:.2f}px")
                if code:
                    print(f"      code: {code}")
            elif score + 1e-9 < current_score:
                current_rows = read_csv(candidate_path)
                current_score = score
                print(f"      current seed improved to {current_score:.2f}px (best {best_score:.2f}px)")

    print(f"\nBest official score: {best_score:.2f}px")
    print(f"Best CSV: {best_path}")
    render_best(checker_path, best_path, args.output_dir, best_code)


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\nInterrupted.", file=sys.stderr)
        raise SystemExit(130)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(1)
