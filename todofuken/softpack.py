#!/usr/bin/env python3
r"""Continuation-style packing with smoothed outlines and virtual thickness.

Run from todofuken/:
    uv run python .\softpack.py .\results\compact\best.csv --seconds 600

The smoothed/inflated outlines are only a temporary interaction potential.
The actual prefectures are always moved rigidly and every proposed layout is
checked with the official integer-geometry overlap predicate in metric.py.
"""
from __future__ import annotations

import argparse
import json
import math
import random
import time
from dataclasses import dataclass
from pathlib import Path

from shapely.affinity import rotate as geom_rotate, translate as geom_translate
from shapely.geometry import Polygon
from shapely.ops import nearest_points

import compact
import metric


@dataclass(frozen=True, slots=True)
class Stage:
    name: str
    smoothing_km: float
    thickness_km: float
    pressure: float


@dataclass(frozen=True, slots=True)
class SoftPiece:
    geometry: object
    bounds: tuple[float, float, float, float]


STAGES = (
    Stage("rounded-thick", 0.35, 0.50, 0.40),
    Stage("rounded-medium", 0.20, 0.30, 0.35),
    Stage("light-smoothing", 0.08, 0.15, 0.30),
    Stage("almost-real", 0.00, 0.05, 0.20),
    Stage("real-outline-shake", 0.00, 0.00, 0.00),
)


def make_soft_bases(shapes: dict, smoothing_km: float) -> tuple[dict, int]:
    """Create smoothed local-coordinate proxy polygons.

    Opening by buffer(-r).buffer(r) removes small protrusions/notches and
    rounds rough details. If an erosion would destroy a prefecture, that
    prefecture falls back to its original outline for this stage.
    """
    bases = {}
    fallback_count = 0
    for name, rings in shapes.items():
        raw_ring = rings[0]
        coords = [(u / 256.0, -v / 256.0) for u, v in raw_ring]
        base = Polygon(coords)
        if not base.is_valid:
            base = base.buffer(0)
        if smoothing_km > 0:
            eroded = base.buffer(-smoothing_km, quad_segs=6, join_style="round")
            if eroded.is_empty:
                fallback_count += 1
            else:
                smoothed = eroded.buffer(smoothing_km, quad_segs=6, join_style="round")
                if smoothed.is_empty or not smoothed.is_valid:
                    fallback_count += 1
                else:
                    base = smoothed
        bases[name] = base
    return bases, fallback_count


def make_soft_piece(piece: compact.Piece, bases: dict) -> SoftPiece:
    """Place a proxy in km coordinates using the official clockwise angle convention."""
    geometry = geom_rotate(
        bases[piece.name], -piece.angle / 100.0,
        origin=(0.0, 0.0), use_radians=False,
    )
    geometry = geom_translate(
        geometry, xoff=piece.x / 100.0, yoff=piece.y / 100.0
    )
    return SoftPiece(geometry, geometry.bounds)


def make_soft_pieces(pieces: list[compact.Piece], bases: dict) -> list[SoftPiece]:
    return [make_soft_piece(piece, bases) for piece in pieces]


def bbox_distance(a: SoftPiece, b: SoftPiece) -> float:
    ax0, ay0, ax1, ay1 = a.bounds
    bx0, by0, bx1, by1 = b.bounds
    dx = max(0.0, ax0 - bx1, bx0 - ax1)
    dy = max(0.0, ay0 - by1, by0 - ay1)
    return math.hypot(dx, dy)


def pair_interaction(
    a: SoftPiece, b: SoftPiece, target_gap: float, i: int, j: int,
) -> tuple[float, tuple[float, float], tuple[float, float], float]:
    """Return soft penalty, A->B normal, closest points, and gap.

    Each piece has a virtual shell of thickness t, so the desired gap is 2t.
    The quadratic penalty is a soft contact spring, not a hard collision rule.
    """
    if target_gap <= 0 or bbox_distance(a, b) >= target_gap:
        return 0.0, (0.0, 0.0), (0.0, 0.0), target_gap

    gap = float(a.geometry.distance(b.geometry))
    deficit = max(0.0, target_gap - gap)
    if deficit <= 0:
        return 0.0, (0.0, 0.0), (0.0, 0.0), gap

    pa, pb = nearest_points(a.geometry, b.geometry)
    ax, ay = pa.x, pa.y
    bx, by = pb.x, pb.y
    if gap > 1e-9:
        nx, ny = (bx - ax) / gap, (by - ay) / gap
    else:
        ca, cb = a.geometry.centroid, b.geometry.centroid
        dx, dy = cb.x - ca.x, cb.y - ca.y
        norm = math.hypot(dx, dy)
        if norm <= 1e-12:
            angle = (i * 0.754877666 + j * 0.569840296) * math.tau
            nx, ny = math.cos(angle), math.sin(angle)
        else:
            nx, ny = dx / norm, dy / norm
    penalty = deficit * deficit / target_gap
    return penalty, (nx, ny), (ax, ay), gap


def analyze_soft(
    states: list[SoftPiece], target_gap: float,
) -> tuple[float, list[tuple[float, float]], list[float]]:
    forces = [[0.0, 0.0] for _ in states]
    torques = [0.0 for _ in states]
    total_penalty = 0.0
    if target_gap <= 0:
        return 0.0, [(0.0, 0.0) for _ in states], torques

    for i, a in enumerate(states):
        for j in range(i + 1, len(states)):
            b = states[j]
            penalty, (nx, ny), point, gap = pair_interaction(
                a, b, target_gap, i, j
            )
            if penalty <= 0:
                continue
            total_penalty += penalty
            magnitude = max(0.0, (target_gap - gap) / target_gap)
            fax, fay = -nx * magnitude, -ny * magnitude
            fbx, fby = nx * magnitude, ny * magnitude
            forces[i][0] += fax
            forces[i][1] += fay
            forces[j][0] += fbx
            forces[j][1] += fby

            ca, cb = a.geometry.centroid, b.geometry.centroid
            torques[i] += (point[0] - ca.x) * fay - (point[1] - ca.y) * fax
            torques[j] += (point[0] - cb.x) * fby - (point[1] - cb.y) * fbx

    return total_penalty, [(x, y) for x, y in forces], torques


def affected_penalty(
    states: list[SoftPiece], replacements: dict[int, SoftPiece],
    target_gap: float,
) -> float:
    """Sum each soft interaction involving at least one replaced piece once."""
    if target_gap <= 0:
        return 0.0
    moved = set(replacements)
    total = 0.0
    for i in moved:
        a = replacements[i]
        for j, old_b in enumerate(states):
            if i == j or (j in moved and j < i):
                continue
            b = replacements.get(j, old_b)
            total += pair_interaction(a, b, target_gap, i, j)[0]
    return total


def choose_locked_pairs(
    pieces: list[compact.Piece], max_pairs: int, gap_km: float,
    angle_tolerance: float, min_parallel_km: float,
) -> list[tuple[int, int]]:
    if max_pairs <= 0:
        return []
    candidates = compact.pair_candidates(
        pieces, round(gap_km * 100), angle_tolerance
    )
    return compact.choose_disjoint_pairs(
        candidates, max_pairs, True, 0.03, min_parallel_km
    )


def inward_direction(pieces: list[compact.Piece], index: int) -> tuple[float, float]:
    x0, y0, x1, y1 = compact.bounds(pieces)
    cx, cy = (x0 + x1) * 0.5, (y0 + y1) * 0.5
    p = pieces[index]
    px, py = (p.bbox[0] + p.bbox[2]) * 0.5, (p.bbox[1] + p.bbox[3]) * 0.5
    return cx - px, cy - py


def make_single_proposal(
    pieces: list[compact.Piece], states: list[SoftPiece],
    forces: list[tuple[float, float]], torques: list[float],
    index: int, bases: dict, rng: random.Random,
    progress: float, slide_probability: float,
) -> dict[int, compact.Piece]:
    piece = pieces[index]
    fx, fy = forces[index]
    ix, iy = inward_direction(pieces, index)
    inorm = math.hypot(ix, iy)
    if inorm > 0:
        ix, iy = ix / inorm, iy / inorm

    fnorm = math.hypot(fx, fy)
    if fnorm > 1e-8:
        fx, fy = fx / fnorm, fy / fnorm
    else:
        fx, fy = 0.0, 0.0

    if rng.random() < slide_probability:
        vx = fx + 0.18 * ix + rng.gauss(0.0, 0.12)
        vy = fy + 0.18 * iy + rng.gauss(0.0, 0.12)
        if math.hypot(vx, vy) < 1e-8:
            vx, vy = ix, iy
        max_distance = round((1.0 + 3.0 * (1.0 - progress)) * 100)
        moved = compact.slide_single(
            pieces, index, (vx, vy), bases, max_distance, step=100
        )
        # compact.slide_single expects raw shapes, not proxy bases; the caller
        # supplies a real-shape cache through the separate proposal path below.
        return {index: moved} if moved is not None else {}

    if rng.random() < 0.20:
        torque = max(-1.5, min(1.5, torques[index] * 0.08))
        da_deg = torque + rng.gauss(0.0, 0.65 * (1.0 - 0.7 * progress))
        da = round(da_deg * 100)
        return {index: compact.rotate_single(piece, da or rng.choice((-1, 1)), bases)}

    vx = fx + 0.22 * ix + rng.gauss(0.0, 0.24)
    vy = fy + 0.22 * iy + rng.gauss(0.0, 0.24)
    norm = math.hypot(vx, vy)
    if norm < 1e-8:
        vx, vy = math.cos(rng.random() * math.tau), math.sin(rng.random() * math.tau)
        norm = 1.0
    distance_km = min(1.8, max(0.02, abs(rng.gauss(0.15 + 0.5 * fnorm, 0.18))))
    dx = round(vx / norm * distance_km * 100)
    dy = round(vy / norm * distance_km * 100)
    return {
        index: compact.make_piece(
            piece.name, piece.angle, piece.x + dx, piece.y + dy, bases
        )
    }


def save_best(
    pieces: list[compact.Piece], shapes: dict, output: Path, seed: int,
    iteration: int, stage: str, smoothing: float, thickness: float,
    penalty: float, elapsed: float,
) -> None:
    output.mkdir(parents=True, exist_ok=True)
    side, width, height, placed, (x0, y0) = metric.judge(
        [(p.name, p.angle, p.x, p.y) for p in pieces], shapes
    )
    temp = output / "best.csv.tmp"
    with temp.open("w", encoding="utf-8", newline="") as f:
        f.write("id,x,y,deg\n")
        for p in sorted(pieces, key=lambda q: metric.PLACE[q.name]):
            f.write(
                f"{p.name},{(p.x - x0) / 100:.2f},{(p.y - y0) / 100:.2f},{p.angle / 100:.2f}\n"
            )
    temp.replace(output / "best.csv")
    metric.write_png(output / "best.png", placed, side)
    metadata = {
        "algorithm": "smoothed-outline continuation with virtual shell and rigid-body vibration",
        "seed": seed,
        "iteration": iteration,
        "stage": stage,
        "smoothing_km": smoothing,
        "virtual_thickness_km_per_piece": thickness,
        "soft_penalty": round(penalty, 6),
        "elapsed_seconds": round(elapsed, 3),
        "score_km": round(side / 100.0, 2),
        "width_km": round(width / 100.0, 2),
        "height_km": round(height / 100.0, 2),
        "fill_percent": round(metric.AREA / (side / 100.0) ** 2 * 100.0, 3),
    }
    (output / "best.json").write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Relax smoothed, virtually thickened prefectures, then restore exact outlines."
    )
    ap.add_argument("input", nargs="?", default="results/compact/best.csv")
    ap.add_argument("--output-dir", type=Path, default=Path("results/softpack"))
    ap.add_argument("--seconds", type=float, default=600.0)
    ap.add_argument("--iterations", type=int, default=100000)
    ap.add_argument("--seed", type=int, default=20261222)
    ap.add_argument("--log-every", type=int, default=500)
    ap.add_argument("--rebuild-pairs-every", type=int, default=80)
    ap.add_argument("--max-locked-pairs", type=int, default=2)
    ap.add_argument("--lock-gap", type=float, default=0.03)
    ap.add_argument("--lock-parallel", type=float, default=0.25)
    ap.add_argument("--slide-probability", type=float, default=0.12)
    ap.add_argument("--temperature", type=float, default=0.18)
    args = ap.parse_args()

    if args.seconds <= 0 or args.iterations <= 0 or args.log_every <= 0:
        ap.error("seconds, iterations and log-every must be positive")
    if not 0 <= args.max_locked_pairs <= 2:
        ap.error("--max-locked-pairs must be 0, 1 or 2")
    if args.lock_gap < 0 or args.lock_parallel < 0:
        ap.error("lock thresholds must be nonnegative")
    if not 0 <= args.slide_probability <= 1 or args.temperature <= 0:
        ap.error("invalid slide probability or temperature")

    shapes = metric.load_shapes()
    input_layout = metric.read_csv(str(args.input))
    initial = metric.judge(input_layout, shapes)
    pieces = compact.make_pieces(input_layout, shapes)
    if not compact.valid_all(pieces):
        raise SystemExit("Initial layout disagrees with official overlap checker.")

    rng = random.Random(args.seed)
    started = time.monotonic()
    best_key = (
        initial[0],
        abs(initial[1] - initial[2]),
        initial[1] * initial[2],
    )
    best_side = initial[0]
    save_best(
        pieces, shapes, args.output_dir, args.seed, 0, "input",
        0.0, 0.0, 0.0, 0.0,
    )

    stage_seconds = args.seconds / len(STAGES)
    global_iteration = 0
    accepted = 0
    best_stage = "input"

    print(
        f"VALID input: {initial[0] / 100:.2f} km "
        f"({initial[1] / 100:.2f} x {initial[2] / 100:.2f} km)"
    )
    print(
        f"continuation stages={len(STAGES)}, each about {stage_seconds:.1f}s; "
        f"max rigid pairs={args.max_locked_pairs}"
    )

    raw_shapes = shapes
    for stage_index, stage in enumerate(STAGES):
        stage_started = time.monotonic()
        bases, fallback_count = make_soft_bases(raw_shapes, stage.smoothing_km)
        states = make_soft_pieces(pieces, bases)
        target_gap = 2.0 * stage.thickness_km
        total_penalty, forces, torques = analyze_soft(states, target_gap)
        current_energy = compact.energy(pieces) + stage.pressure * total_penalty
        stage_accepted = 0
        locked_pairs: list[tuple[int, int]] = []

        print(
            f"Stage {stage_index + 1}/{len(STAGES)} {stage.name}: "
            f"smooth={stage.smoothing_km:.2f}km, "
            f"thickness={stage.thickness_km:.2f}km, "
            f"soft_penalty={total_penalty:.3f}, fallbacks={fallback_count}"
        )

        stage_iteration = 0
        while (
            time.monotonic() - stage_started < stage_seconds
            and global_iteration < args.iterations
            and time.monotonic() - started < args.seconds
        ):
            stage_iteration += 1
            global_iteration += 1
            elapsed = time.monotonic() - started
            stage_progress = min(1.0, (time.monotonic() - stage_started) / stage_seconds)

            if stage_iteration == 1 or stage_iteration % args.rebuild_pairs_every == 0:
                locked_pairs = choose_locked_pairs(
                    pieces, args.max_locked_pairs, args.lock_gap,
                    18.0, args.lock_parallel,
                )

            # Contact forces are recomputed periodically; local energy updates
            # remain exact for every accepted proposal.
            if stage_iteration == 1 or stage_iteration % 12 == 0:
                total_penalty, forces, torques = analyze_soft(states, target_gap)
                current_energy = compact.energy(pieces) + stage.pressure * total_penalty

            if locked_pairs and rng.random() < 0.10:
                indices = rng.choice(locked_pairs)
                dx = round(rng.gauss(0.0, 0.45 * 100))
                dy = round(rng.gauss(0.0, 0.45 * 100))
                da = round(rng.gauss(0.0, 0.45 * 100))
                moved = compact.move_group(pieces, indices, shapes, dx, dy, da)
            else:
                weights = [1.0 + 2.0 * math.hypot(*force) for force in forces]
                index = rng.choices(range(len(pieces)), weights=weights, k=1)[0]
                moved = make_single_proposal(
                    pieces, states, forces, torques, index, shapes,
                    rng, stage_progress, args.slide_probability,
                )

            if moved and compact.valid_replacement(pieces, moved):
                candidate_pieces = compact.replace(pieces, moved)
                candidate_soft = {
                    i: make_soft_piece(candidate_pieces[i], bases) for i in moved
                }
                moved_indices = set(moved)
                old_affected = affected_penalty(states, {}, target_gap) if False else 0.0
                # Calculate the local old/new interaction sums without
                # recomputing every unaffected pair.
                old_replacements = {i: states[i] for i in moved}
                old_affected = affected_penalty(states, old_replacements, target_gap)
                new_affected = affected_penalty(states, candidate_soft, target_gap)
                candidate_penalty = max(0.0, total_penalty - old_affected + new_affected)
                candidate_energy = (
                    compact.energy(candidate_pieces) + stage.pressure * candidate_penalty
                )
                delta = candidate_energy - current_energy
                temperature = max(
                    0.015, args.temperature * (1.0 - 0.75 * stage_progress)
                )
                if delta <= 0 or rng.random() < math.exp(-delta / temperature):
                    pieces = candidate_pieces
                    for i, state in candidate_soft.items():
                        states[i] = state
                    total_penalty = candidate_penalty
                    current_energy = candidate_energy
                    accepted += 1
                    stage_accepted += 1

                    side, width, height = compact.metrics(pieces)
                    key = (side, abs(width - height), width * height)
                    if key < best_key:
                        best_key = key
                        best_side = side
                        best_stage = stage.name
                        save_best(
                            pieces, shapes, args.output_dir, args.seed,
                            global_iteration, stage.name,
                            stage.smoothing_km, stage.thickness_km,
                            total_penalty, elapsed,
                        )
                        print(
                            f"[{global_iteration:>7}] BEST {best_side / 100:.2f} km "
                            f"({width / 100:.2f} x {height / 100:.2f}) "
                            f"stage={stage.name}"
                        )

            if global_iteration % args.log_every == 0:
                side, width, height = compact.metrics(pieces)
                print(
                    f"[{global_iteration:>7}] {time.monotonic() - started:6.1f}s "
                    f"stage={stage.name} current={side / 100:.2f} "
                    f"best={best_side / 100:.2f}km penalty={total_penalty:.3f} "
                    f"accepted={accepted} locked={len(locked_pairs)}"
                )

        print(
            f"Stage done: {stage.name}, iterations={stage_iteration}, "
            f"accepted={stage_accepted}, soft_penalty={total_penalty:.3f}"
        )

    elapsed = time.monotonic() - started
    best_rows = metric.read_csv(str(args.output_dir / "best.csv"))
    final = metric.judge(best_rows, shapes)
    final_pieces = compact.make_pieces(best_rows, shapes)
    contacts = choose_locked_pairs(
        final_pieces, 47, 0.03, 18.0, 0.0
    )
    print(
        f"Finished: {elapsed:.1f}s, iterations={global_iteration}, accepted={accepted}"
    )
    print(
        f"Best: {final[0] / 100:.2f} km "
        f"({final[1] / 100:.2f} x {final[2] / 100:.2f}), "
        f"stage={best_stage}, near-contact pairs={len(contacts)}"
    )
    print(
        f"Official recheck: VALID; output={args.output_dir / 'best.csv'}"
    )


if __name__ == "__main__":
    main()
