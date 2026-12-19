#!/usr/bin/env python3
"""Vibration-based local search for Todofuken Packing.

Run from the todofuken directory:
    uv run python .\vibrate.py submission.csv --seconds 300

The official metric.py remains the authority for geometry and validation.
This script proposes rigid transformations of automatically selected small
groups (pairs/triples) or single prefectures. It never scales a shape.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import random
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import metric

# Reuse the existing boundary-distance/parallel-contact analysis rather than
# maintaining a second, subtly different implementation of that heuristic.
REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))
from analyze_contacts import make_edges, pair_metrics  # noqa: E402


@dataclass(frozen=True, slots=True)
class Piece:
    name: str
    angle: int
    x: int
    y: int
    rings: list[list[tuple[int, int]]]
    bbox: tuple[int, int, int, int]
    edges: list[tuple[int, int, int, int]]
    contact_edges: list


@dataclass(frozen=True, slots=True)
class Group:
    indices: tuple[int, ...]
    quality: float
    parallel_km: float
    gap_km: float


def build_piece(name: str, angle: int, x: int, y: int, shapes: dict) -> Piece:
    local_rings = metric.turned(shapes[name], angle)
    rings = [[(x + u, y + v) for u, v in ring] for ring in local_rings]
    return Piece(
        name=name,
        angle=angle,
        x=x,
        y=y,
        rings=rings,
        bbox=metric.box(rings),
        edges=metric.edges(rings),
        contact_edges=make_edges(local_rings[0], x, y),
    )


def build_pieces(layout: list[tuple[str, int, int, int]], shapes: dict) -> list[Piece]:
    rows = sorted(layout, key=lambda row: metric.PLACE[row[0]])
    return [build_piece(name, angle, x, y, shapes) for name, angle, x, y in rows]


def layout_bounds(pieces: list[Piece]) -> tuple[int, int, int, int]:
    return (
        min(p.bbox[0] for p in pieces),
        min(p.bbox[1] for p in pieces),
        max(p.bbox[2] for p in pieces),
        max(p.bbox[3] for p in pieces),
    )


def layout_metrics(pieces: list[Piece]) -> tuple[int, int, int, float]:
    x0, y0, x1, y1 = layout_bounds(pieces)
    width, height = x1 - x0, y1 - y0
    side = max(width, height)
    # The official objective is side. This tiny tie-breaker prefers a more
    # square envelope while retaining the official side as the dominant term.
    energy = side + 0.005 * abs(width - height)
    return side, width, height, energy


def pieces_overlap(a: Piece, b: Piece) -> bool:
    ax0, ay0, ax1, ay1 = a.bbox
    bx0, by0, bx1, by1 = b.bbox
    if ax0 >= bx1 or bx0 >= ax1 or ay0 >= by1 or by0 >= ay1:
        return False
    return metric.overlap(a.edges, b.edges, a.bbox, b.bbox)


def valid_replacement(
    current: list[Piece], indices: tuple[int, ...], moved: dict[int, Piece]
) -> bool:
    moved_set = set(indices)
    for i in indices:
        candidate = moved[i]
        for j, other in enumerate(current):
            if j in moved_set:
                if j > i and pieces_overlap(candidate, moved[j]):
                    return False
            elif pieces_overlap(candidate, other):
                return False
    return True


def valid_all(pieces: list[Piece]) -> bool:
    for i, one in enumerate(pieces):
        for two in pieces[i + 1:]:
            if pieces_overlap(one, two):
                return False
    return True


def transformed_group(
    pieces: list[Piece], indices: tuple[int, ...], shapes: dict,
    dx: int, dy: int, da: int,
) -> dict[int, Piece]:
    """Apply one rigid transform to a group, then quantize to official units.

    x/y are in hundredths of km and angle is in hundredths of a degree.
    Coordinates use the checker's y-down convention, so positive angles use
    the screen-coordinate rotation matrix [[cos, sin], [-sin, cos]].
    """
    centers = [
        ((pieces[i].bbox[0] + pieces[i].bbox[2]) * 0.5,
         (pieces[i].bbox[1] + pieces[i].bbox[3]) * 0.5)
        for i in indices
    ]
    px = sum(c[0] for c in centers) / len(centers)
    py = sum(c[1] for c in centers) / len(centers)
    radians = da * math.pi / 18000.0
    co, si = math.cos(radians), math.sin(radians)
    out: dict[int, Piece] = {}
    for i in indices:
        p = pieces[i]
        nx = round(px + co * (p.x - px) + si * (p.y - py) + dx)
        ny = round(py - si * (p.x - px) + co * (p.y - py) + dy)
        na = (p.angle + da) % metric.TURN
        out[i] = build_piece(p.name, na, nx, ny, shapes)
    return out


def pair_bounds_gap(a: Piece, b: Piece) -> tuple[int, int]:
    ax0, ay0, ax1, ay1 = a.bbox
    bx0, by0, bx1, by1 = b.bbox
    return max(0, ax0 - bx1, bx0 - ax1), max(0, ay0 - by1, by0 - ay1)


def discover_groups(
    pieces: list[Piece], max_gap: int, min_parallel: float,
    angle_tolerance: float, max_groups: int,
) -> list[Group]:
    """Rebuild candidate pairs/triples from the current geometry.

    These are temporary move units, not connected components: groups may
    overlap one another, and only the selected group is rigid in a given move.
    """
    pair_rows: list[tuple[float, tuple[int, int], float, float]] = []
    for i, a in enumerate(pieces):
        for j in range(i + 1, len(pieces)):
            b = pieces[j]
            gx, gy = pair_bounds_gap(a, b)
            if gx > max_gap or gy > max_gap:
                continue
            gap, parallel, _features = pair_metrics(
                a.contact_edges, b.contact_edges, max_gap, angle_tolerance
            )
            if gap > max_gap or parallel < min_parallel * 100.0:
                continue
            gap_km, parallel_km = gap / 100.0, parallel / 100.0
            quality = parallel_km * math.exp(-gap_km / max(0.01, max_gap / 100.0))
            pair_rows.append((quality, (i, j), gap_km, parallel_km))

    pair_rows.sort(key=lambda row: (-row[0], row[2], row[1]))
    candidates: list[Group] = [
        Group(indices, quality, parallel, gap)
        for quality, indices, gap, parallel in pair_rows[: max_groups * 2]
    ]

    # A triangle is a candidate only when both of its constituent pair links
    # are strong. This avoids merging entire connected components.
    top_pairs = pair_rows[: min(len(pair_rows), max_groups * 2)]
    triple_rows: list[Group] = []
    for left, right in itertools.combinations(top_pairs, 2):
        common = set(left[1]).intersection(right[1])
        if len(common) != 1:
            continue
        indices = tuple(sorted(set(left[1]).union(right[1])))
        if len(indices) != 3:
            continue
        quality = 0.82 * min(left[0], right[0]) + 0.18 * max(left[0], right[0])
        parallel = min(left[3], right[3])
        gap = max(left[2], right[2])
        triple_rows.append(Group(indices, quality, parallel, gap))
    triple_rows.sort(key=lambda g: (-g.quality, g.gap_km, g.indices))

    candidates.extend(triple_rows[:max_groups])
    candidates.sort(key=lambda g: (-g.quality, len(g.indices), g.indices))
    return candidates[:max_groups]


def choose_indices(groups: list[Group], rng: random.Random) -> tuple[int, ...]:
    # Singletons preserve freedom to break old contacts. Group moves are
    # deliberately common, but never become a permanent partition.
    if not groups or rng.random() < 0.32:
        return (rng.randrange(47),)
    weights = [max(0.01, g.quality) * (1.0 if len(g.indices) == 2 else 0.75)
               for g in groups]
    return rng.choices(groups, weights=weights, k=1)[0].indices


def replace_pieces(pieces: list[Piece], moved: dict[int, Piece]) -> list[Piece]:
    out = pieces.copy()
    for i, p in moved.items():
        out[i] = p
    return out


def squeeze_axis(
    pieces: list[Piece], axis: int, shapes: dict, steps: int, min_factor: float
) -> tuple[list[Piece] | None, tuple[int, int, int, float] | None]:
    """Try global center compressions along one axis without scaling shapes.

    Each candidate is checked by the official polygon-overlap predicate.
    Several factors are sampled rather than binary-searched: with non-convex
    polygons, collision feasibility need not be monotone in the factor.
    """
    bounds = layout_bounds(pieces)
    lo, hi = (bounds[0], bounds[2]) if axis == 0 else (bounds[1], bounds[3])
    center = (lo + hi) * 0.5
    best_state = None
    best_metrics = layout_metrics(pieces)
    best_energy = best_metrics[3]
    for k in range(1, steps + 1):
        factor = 1.0 - (1.0 - min_factor) * k / steps
        candidate = []
        for p in pieces:
            pcenter = (p.bbox[axis] + p.bbox[axis + 2]) * 0.5
            shift = round(center + factor * (pcenter - center) - pcenter)
            if axis == 0:
                candidate.append(build_piece(p.name, p.angle, p.x + shift, p.y, shapes))
            else:
                candidate.append(build_piece(p.name, p.angle, p.x, p.y + shift, shapes))
        if not valid_all(candidate):
            continue
        metrics = layout_metrics(candidate)
        if metrics[3] < best_energy - 1e-9:
            best_state, best_metrics, best_energy = candidate, metrics, metrics[3]
    return best_state, best_metrics if best_state is not None else None


def layout_rows(pieces: list[Piece]) -> list[tuple[str, int, int, int]]:
    return [(p.name, p.angle, p.x, p.y) for p in pieces]


def save_solution(
    pieces: list[Piece], shapes: dict, output_dir: Path,
    seed: int, iteration: int, elapsed: float, accepted: int,
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    side, width, height, placed, (x0, y0) = metric.judge(layout_rows(pieces), shapes)
    csv_path = output_dir / "best.csv"
    tmp_path = csv_path.with_suffix(".csv.tmp")
    with tmp_path.open("w", encoding="utf-8", newline="") as f:
        f.write("id,x,y,deg\n")
        for p in sorted(pieces, key=lambda item: metric.PLACE[item.name]):
            f.write(
                f"{p.name},{(p.x - x0) / 100:.2f},{(p.y - y0) / 100:.2f},{p.angle / 100:.2f}\n"
            )
    tmp_path.replace(csv_path)
    metric.write_png(output_dir / "best.png", placed, side)
    meta = {
        "algorithm": "pair-triple rigid vibration with exact official collision checks",
        "seed": seed,
        "iteration": iteration,
        "elapsed_seconds": round(elapsed, 3),
        "accepted_moves": accepted,
        "score_km": round(side / 100.0, 2),
        "width_km": round(width / 100.0, 2),
        "height_km": round(height / 100.0, 2),
        "fill_percent": round(metric.AREA / (side / 100.0) ** 2 * 100.0, 3),
    }
    (output_dir / "best.json").write_text(
        json.dumps(meta, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="Automatically group and vibrate prefectures.")
    ap.add_argument("input", nargs="?", default="submission.csv", help="official layout CSV")
    ap.add_argument("--output-dir", type=Path, default=Path("results/vibration"))
    ap.add_argument("--seconds", type=float, default=300.0)
    ap.add_argument("--iterations", type=int, default=50000)
    ap.add_argument("--seed", type=int, default=20261219)
    ap.add_argument("--log-every", type=int, default=1000)
    ap.add_argument("--recluster-every", type=int, default=1000)
    ap.add_argument("--squeeze-every", type=int, default=2500)
    ap.add_argument("--max-gap", type=float, default=5.0)
    ap.add_argument("--min-parallel", type=float, default=0.15)
    ap.add_argument("--angle-tolerance", type=float, default=15.0)
    ap.add_argument("--max-groups", type=int, default=32)
    ap.add_argument("--squeeze-steps", type=int, default=10)
    ap.add_argument("--min-squeeze-factor", type=float, default=0.94)
    ap.add_argument("--temperature", type=float, default=250.0,
                    help="initial annealing temperature in hundredths of km (250 = 2.5 km)")
    args = ap.parse_args()
    if args.seconds <= 0 or args.iterations <= 0:
        ap.error("--seconds and --iterations must be positive")
    if min(args.log_every, args.recluster_every, args.squeeze_every,
           args.max_groups, args.squeeze_steps) <= 0:
        ap.error("intervals, max-groups and squeeze-steps must be positive")
    if args.max_gap <= 0 or args.min_parallel < 0:
        ap.error("--max-gap must be positive and --min-parallel nonnegative")
    if not (0.0 < args.angle_tolerance < 90.0):
        ap.error("--angle-tolerance must be between 0 and 90")
    if not (0.5 <= args.min_squeeze_factor < 1.0):
        ap.error("--min-squeeze-factor must be in [0.5, 1)")
    if args.temperature <= 0:
        ap.error("--temperature must be positive")

    shapes = metric.load_shapes()
    raw_layout = metric.read_csv(args.input)
    # judge() checks the full 47-piece set and exact official overlap rule.
    initial = metric.judge(raw_layout, shapes)
    pieces = build_pieces(raw_layout, shapes)
    current_metrics = layout_metrics(pieces)
    best_key = (current_metrics[0], current_metrics[1] * current_metrics[2],
                abs(current_metrics[1] - current_metrics[2]))
    rng = random.Random(args.seed)
    max_gap = round(args.max_gap * 100)
    started = time.monotonic()
    accepted = 0
    best_side = current_metrics[0]
    groups = discover_groups(pieces, max_gap, args.min_parallel,
                             args.angle_tolerance, args.max_groups)

    print(f"VALID input: side={initial[0] / 100:.2f} km "
          f"({initial[1] / 100:.2f} x {initial[2] / 100:.2f} km)")
    print(f"initial groups: {len(groups)} "
          f"(pairs={sum(len(g.indices) == 2 for g in groups)}, "
          f"triples={sum(len(g.indices) == 3 for g in groups)})")
    save_solution(pieces, shapes, args.output_dir, args.seed, 0, 0.0, 0)

    for iteration in range(1, args.iterations + 1):
        elapsed = time.monotonic() - started
        if elapsed >= args.seconds:
            break
        progress = min(1.0, max(iteration / args.iterations, elapsed / args.seconds))

        if iteration > 1 and iteration % args.recluster_every == 0:
            groups = discover_groups(pieces, max_gap, args.min_parallel,
                                     args.angle_tolerance, args.max_groups)

        if iteration > 1 and iteration % args.squeeze_every == 0:
            _side, width, height, _energy = layout_metrics(pieces)
            axis = 0 if width >= height else 1
            squeezed, _metrics = squeeze_axis(
                pieces, axis, shapes, args.squeeze_steps, args.min_squeeze_factor
            )
            if squeezed is not None:
                pieces = squeezed
                current_metrics = layout_metrics(pieces)
                accepted += 1
                key = (current_metrics[0], current_metrics[1] * current_metrics[2],
                       abs(current_metrics[1] - current_metrics[2]))
                elapsed = time.monotonic() - started
                if key < best_key:
                    best_key = key
                    best_side = current_metrics[0]
                    save_solution(pieces, shapes, args.output_dir, args.seed,
                                  iteration, elapsed, accepted)
                    print(f"[{iteration:>7}] BEST squeeze {'x' if axis == 0 else 'y'}: "
                          f"{best_side / 100:.2f} km "
                          f"({current_metrics[1] / 100:.2f} x "
                          f"{current_metrics[2] / 100:.2f})")
                else:
                    print(f"[{iteration:>7}] squeeze {'x' if axis == 0 else 'y'}: "
                          f"current={current_metrics[0] / 100:.2f} km")

        indices = choose_indices(groups, rng)
        # Broad motions early, fine adjustments late. All proposals are
        # rounded onto the official 0.01 km / 0.01 degree grid.
        sigma_km = 0.05 + 2.45 * (1.0 - 0.92 * progress) ** 1.7
        sigma_deg = 0.03 + 2.97 * (1.0 - 0.92 * progress) ** 1.7
        dx = round(rng.gauss(0.0, sigma_km * 100.0))
        dy = round(rng.gauss(0.0, sigma_km * 100.0))
        da = round(rng.gauss(0.0, sigma_deg * 100.0))
        if dx == 0 and dy == 0 and da == 0:
            dx = rng.choice((-1, 1))

        moved = transformed_group(pieces, indices, shapes, dx, dy, da)
        if valid_replacement(pieces, indices, moved):
            candidate = replace_pieces(pieces, moved)
            candidate_metrics = layout_metrics(candidate)
            delta = candidate_metrics[3] - current_metrics[3]
            # A mild cyclic reheat prevents the search from freezing too early.
            cycle = (iteration % 6000) / 6000.0
            temperature = max(5.0, args.temperature *
                              (0.30 + 0.70 * math.exp(-3.0 * cycle)) *
                              (1.0 - 0.65 * progress))
            if delta <= 0 or rng.random() < math.exp(-delta / temperature):
                pieces = candidate
                current_metrics = candidate_metrics
                accepted += 1

                key = (current_metrics[0], current_metrics[1] * current_metrics[2],
                       abs(current_metrics[1] - current_metrics[2]))
                if key < best_key:
                    best_key = key
                    best_side = current_metrics[0]
                    elapsed = time.monotonic() - started
                    save_solution(pieces, shapes, args.output_dir, args.seed,
                                  iteration, elapsed, accepted)
                    print(f"[{iteration:>7}] BEST: {best_side / 100:.2f} km "
                          f"({current_metrics[1] / 100:.2f} x "
                          f"{current_metrics[2] / 100:.2f})")

        if iteration % args.log_every == 0:
            elapsed = time.monotonic() - started
            side, width, height, _ = layout_metrics(pieces)
            print(f"[{iteration:>7}] {elapsed:7.1f}s accepted={accepted:>6} "
                  f"current={side / 100:.2f} best={best_side / 100:.2f} km "
                  f"groups={len(groups)}")

    elapsed = time.monotonic() - started
    print(f"Finished: iterations={iteration if 'iteration' in locals() else 0}, "
          f"elapsed={elapsed:.1f}s, accepted={accepted}")
    print(f"Best: {best_side / 100:.2f} km; output: {args.output_dir / 'best.csv'}")
    # Final round-trip through the official checker before reporting success.
    best_rows = metric.read_csv(str(args.output_dir / "best.csv"))
    final = metric.judge(best_rows, shapes)
    print(f"Official recheck: VALID, {final[0] / 100:.2f} km "
          f"({final[1] / 100:.2f} x {final[2] / 100:.2f})")


if __name__ == "__main__":
    main()
