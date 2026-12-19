#!/usr/bin/env python3
r"""Compact and vibrate a Todofuken Packing layout.

Run from this directory:
    uv run python .\compact.py .\submission.csv --seconds 300

Most prefectures move independently. At most two disjoint, actually touching
pairs may be locked as temporary rigid bodies. The whole layout is repeatedly
compressed by translating pieces toward the current box center; polygon shapes
are never scaled. All feasibility checks use the official metric.py geometry.
"""
from __future__ import annotations

import argparse
import json
import math
import random
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import metric

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))
from analyze_contacts import Edge, make_edges, pair_metrics, segments_intersect  # noqa: E402


@dataclass(frozen=True, slots=True)
class Piece:
    name: str
    angle: int
    x: int
    y: int
    bbox: tuple[int, int, int, int]
    edges: list[tuple[int, int, int, int]]
    contact_edges: list[Edge]


@dataclass(frozen=True, slots=True)
class Pair:
    i: int
    j: int
    gap: float
    parallel: float
    score: float


def make_piece(name: str, angle: int, x: int, y: int, shapes: dict) -> Piece:
    ring = metric.turned(shapes[name], angle)[0]
    placed = [(x + u, y + v) for u, v in ring]
    return Piece(
        name=name,
        angle=angle,
        x=x,
        y=y,
        bbox=metric.box([placed]),
        edges=metric.edges([placed]),
        contact_edges=make_edges(ring, x, y),
    )


def make_pieces(layout: list[tuple[str, int, int, int]], shapes: dict) -> list[Piece]:
    rows = sorted(layout, key=lambda row: metric.PLACE[row[0]])
    return [make_piece(name, angle, x, y, shapes) for name, angle, x, y in rows]


def bounds(pieces: list[Piece]) -> tuple[int, int, int, int]:
    return (
        min(p.bbox[0] for p in pieces),
        min(p.bbox[1] for p in pieces),
        max(p.bbox[2] for p in pieces),
        max(p.bbox[3] for p in pieces),
    )


def metrics(pieces: list[Piece]) -> tuple[int, int, int]:
    x0, y0, x1, y1 = bounds(pieces)
    return max(x1 - x0, y1 - y0), x1 - x0, y1 - y0


def energy(pieces: list[Piece]) -> float:
    """Official side plus a weak compactness term to guide moves on flat plateaus."""
    side, width, height = metrics(pieces)
    cx = sum((p.bbox[0] + p.bbox[2]) * 0.5 for p in pieces) / len(pieces)
    cy = sum((p.bbox[1] + p.bbox[3]) * 0.5 for p in pieces) / len(pieces)
    mean_radius = sum(
        math.hypot((p.bbox[0] + p.bbox[2]) * 0.5 - cx,
                   (p.bbox[1] + p.bbox[3]) * 0.5 - cy)
        for p in pieces
    ) / len(pieces)
    return side / 100.0 + 0.018 * mean_radius / 100.0 + 0.001 * abs(width - height) / 100.0


def overlap(a: Piece, b: Piece) -> bool:
    ax0, ay0, ax1, ay1 = a.bbox
    bx0, by0, bx1, by1 = b.bbox
    if ax0 >= bx1 or bx0 >= ax1 or ay0 >= by1 or by0 >= ay1:
        return False
    return metric.overlap(a.edges, b.edges, a.bbox, b.bbox)


def valid_all(pieces: list[Piece]) -> bool:
    for i, a in enumerate(pieces):
        for b in pieces[i + 1:]:
            if overlap(a, b):
                return False
    return True


def valid_replacement(current: list[Piece], moved: dict[int, Piece]) -> bool:
    indices = tuple(moved)
    moved_set = set(indices)
    for i in indices:
        for j, other in enumerate(current):
            if j in moved_set:
                if j > i and overlap(moved[i], moved[j]):
                    return False
            elif overlap(moved[i], other):
                return False
    return True


def replace(current: list[Piece], moved: dict[int, Piece]) -> list[Piece]:
    out = current.copy()
    for i, piece in moved.items():
        out[i] = piece
    return out


def pair_gap(a: Piece, b: Piece) -> tuple[int, int]:
    ax0, ay0, ax1, ay1 = a.bbox
    bx0, by0, bx1, by1 = b.bbox
    return max(0, ax0 - bx1, bx0 - ax1), max(0, ay0 - by1, by0 - ay1)


def nearest_point(px: int, py: int, edge: Edge) -> tuple[float, float, float]:
    t = ((px - edge.ax) * edge.dx + (py - edge.ay) * edge.dy) / edge.length2
    t = max(0.0, min(1.0, t))
    qx = edge.ax + t * edge.dx
    qy = edge.ay + t * edge.dy
    return qx, qy, (px - qx) ** 2 + (py - qy) ** 2


def closest_boundaries(a: Piece, b: Piece) -> tuple[float, tuple[float, float], tuple[float, float]]:
    best_d2 = math.inf
    best_a = (0.0, 0.0)
    best_b = (0.0, 0.0)
    for ea in a.contact_edges:
        for eb in b.contact_edges:
            gx, gy = max(0, ea.minx - eb.maxx, eb.minx - ea.minx), max(
                0, ea.miny - eb.maxy, eb.miny - ea.maxy
            )
            if gx * gx + gy * gy > best_d2:
                continue
            if segments_intersect(ea, eb):
                return 0.0, (float(ea.ax), float(ea.ay)), (float(ea.ax), float(ea.ay))
            candidates = []
            for p in ((ea.ax, ea.ay), (ea.bx, ea.by)):
                qx, qy, d2 = nearest_point(p[0], p[1], eb)
                candidates.append((d2, (float(p[0]), float(p[1])), (qx, qy)))
            for p in ((eb.ax, eb.ay), (eb.bx, eb.by)):
                qx, qy, d2 = nearest_point(p[0], p[1], ea)
                candidates.append((d2, (qx, qy), (float(p[0]), float(p[1]))))
            d2, pa, pb = min(candidates, key=lambda item: item[0])
            if d2 < best_d2:
                best_d2, best_a, best_b = d2, pa, pb
    return math.sqrt(best_d2), best_a, best_b


def pair_candidates(
    pieces: list[Piece], max_gap: int, angle_tolerance: float
) -> list[Pair]:
    pairs = []
    for i, a in enumerate(pieces):
        for j in range(i + 1, len(pieces)):
            b = pieces[j]
            gx, gy = pair_gap(a, b)
            if gx > max_gap or gy > max_gap:
                continue
            gap, parallel, _ = pair_metrics(
                a.contact_edges, b.contact_edges, max_gap, angle_tolerance
            )
            if gap > max_gap:
                continue
            gap_km, parallel_km = gap / 100.0, parallel / 100.0
            score = (parallel_km + 0.12) * math.exp(-gap_km / max(0.1, max_gap / 100.0))
            pairs.append(Pair(i, j, gap_km, parallel_km, score))
    pairs.sort(key=lambda p: (-p.score, p.gap, p.i, p.j))
    return pairs


def choose_disjoint_pairs(
    pairs: list[Pair], maximum: int, contact_only: bool,
    contact_tolerance: float, min_parallel: float,
) -> list[tuple[int, int]]:
    """Greedily retain at most maximum disjoint pairs; no triples/components."""
    if maximum <= 0:
        return []
    selected = []
    used = set()
    for pair in pairs:
        if contact_only and (pair.gap > contact_tolerance or pair.parallel < min_parallel):
            continue
        if pair.i in used or pair.j in used:
            continue
        selected.append((pair.i, pair.j))
        used.update((pair.i, pair.j))
        if len(selected) == maximum:
            break
    return selected


def move_group(
    pieces: list[Piece], indices: tuple[int, ...], shapes: dict,
    dx: int, dy: int, da: int,
) -> dict[int, Piece]:
    centers = [
        ((pieces[i].bbox[0] + pieces[i].bbox[2]) * 0.5,
         (pieces[i].bbox[1] + pieces[i].bbox[3]) * 0.5)
        for i in indices
    ]
    cx = sum(x for x, _ in centers) / len(centers)
    cy = sum(y for _, y in centers) / len(centers)
    radians = da * math.pi / 18000.0
    co, si = math.cos(radians), math.sin(radians)
    moved = {}
    for i in indices:
        p = pieces[i]
        x = round(cx + co * (p.x - cx) + si * (p.y - cy) + dx)
        y = round(cy - si * (p.x - cx) + co * (p.y - cy) + dy)
        moved[i] = make_piece(p.name, (p.angle + da) % metric.TURN, x, y, shapes)
    return moved


def rotate_single(piece: Piece, delta_angle: int, shapes: dict) -> Piece:
    target_x = (piece.bbox[0] + piece.bbox[2]) * 0.5
    target_y = (piece.bbox[1] + piece.bbox[3]) * 0.5
    angle = (piece.angle + delta_angle) % metric.TURN
    ring = metric.turned(shapes[piece.name], angle)[0]
    local_box = metric.box([ring])
    local_cx = (local_box[0] + local_box[2]) * 0.5
    local_cy = (local_box[1] + local_box[3]) * 0.5
    x, y = round(target_x - local_cx), round(target_y - local_cy)
    return make_piece(piece.name, angle, x, y, shapes)


def contract_layout(
    pieces: list[Piece], axis: int, pairs: list[tuple[int, int]],
    shapes: dict, step: float,
) -> list[Piece]:
    x0, y0, x1, y1 = bounds(pieces)
    center = (x0 + x1) * 0.5 if axis == 0 else (y0 + y1) * 0.5
    locked = {i for pair in pairs for i in pair}
    shifts: dict[int, int] = {}
    for i, j in pairs:
        ci = (pieces[i].bbox[axis] + pieces[i].bbox[axis + 2]) * 0.5
        cj = (pieces[j].bbox[axis] + pieces[j].bbox[axis + 2]) * 0.5
        shift = round((center - (ci + cj) * 0.5) * step)
        shifts[i] = shifts[j] = shift
    for i, p in enumerate(pieces):
        if i in locked:
            continue
        pc = (p.bbox[axis] + p.bbox[axis + 2]) * 0.5
        shifts[i] = round((center - pc) * step)
    return [
        make_piece(p.name, p.angle, p.x + shifts[i], p.y, shapes)
        if axis == 0 else make_piece(p.name, p.angle, p.x, p.y + shifts[i], shapes)
        for i, p in enumerate(pieces)
    ]


def try_contract(
    pieces: list[Piece], axis: int, pairs: list[tuple[int, int]],
    shapes: dict,
) -> list[Piece] | None:
    for step in (0.0012, 0.0008, 0.0004, 0.0002, 0.0001, 0.00005):
        candidate = contract_layout(pieces, axis, pairs, shapes, step)
        if metrics(candidate)[1 + axis] < metrics(pieces)[1 + axis] and valid_all(candidate):
            return candidate
    return None


def approach_pair(
    pieces: list[Piece], pair: Pair, shapes: dict, max_closure: int
) -> list[Piece] | None:
    a, b = pieces[pair.i], pieces[pair.j]
    gap, pa, pb = closest_boundaries(a, b)
    if gap <= 1.0:
        return None
    ux, uy = (pb[0] - pa[0]) / gap, (pb[1] - pa[1]) / gap
    closure = min(gap * 0.45, float(max_closure))
    dx, dy = round(ux * closure * 0.5), round(uy * closure * 0.5)
    if dx == 0 and dy == 0:
        return None
    proposals = (
        {pair.i: make_piece(a.name, a.angle, a.x + dx, a.y + dy, shapes),
         pair.j: make_piece(b.name, b.angle, b.x - dx, b.y - dy, shapes)},
        {pair.i: make_piece(a.name, a.angle, a.x + 2 * dx, a.y + 2 * dy, shapes)},
        {pair.j: make_piece(b.name, b.angle, b.x - 2 * dx, b.y - 2 * dy, shapes)},
    )
    for moved in proposals:
        if moved and valid_replacement(pieces, moved):
            candidate = replace(pieces, moved)
            new_gap, _, _ = closest_boundaries(candidate[pair.i], candidate[pair.j])
            if new_gap < gap:
                return candidate
    return None


def slide_single(
    pieces: list[Piece], index: int, direction: tuple[float, float],
    shapes: dict, max_distance: int, step: int = 100,
) -> Piece | None:
    """Move one piece along a ray until just before its first collision.

    Distances are sampled in official hundredths of km. Once the first
    colliding sample is found, integer bisection refines the last valid
    translation. The piece itself is never scaled or rotated here.
    """
    vx, vy = direction
    norm = math.hypot(vx, vy)
    if norm == 0 or max_distance <= 0 or step <= 0:
        return None
    vx, vy = vx / norm, vy / norm
    original = pieces[index]
    low = 0
    high = None
    best = None

    distance = min(step, max_distance)
    while True:
        dx = round(vx * distance)
        dy = round(vy * distance)
        candidate = make_piece(
            original.name, original.angle,
            original.x + dx, original.y + dy, shapes,
        )
        if valid_replacement(pieces, {index: candidate}):
            low = distance
            best = candidate
            if distance >= max_distance:
                return best
            distance = min(max_distance, distance + step)
        else:
            high = distance
            break

    if low == 0:
        # Try the nearest official coordinate unit; there may be a narrow
        # feasible movement smaller than the coarse sampling step.
        for distance in range(1, min(step, max_distance) + 1):
            candidate = make_piece(
                original.name, original.angle,
                original.x + round(vx * distance),
                original.y + round(vy * distance), shapes,
            )
            if not valid_replacement(pieces, {index: candidate}):
                high = distance
                break
            low, best = distance, candidate

    if high is None or best is None:
        return best
    while high - low > 1:
        middle = (low + high) // 2
        candidate = make_piece(
            original.name, original.angle,
            original.x + round(vx * middle),
            original.y + round(vy * middle), shapes,
        )
        if valid_replacement(pieces, {index: candidate}):
            low, best = middle, candidate
        else:
            high = middle
    return best


def move_toward_center(pieces: list[Piece], index: int, rng: random.Random) -> tuple[float, float]:
    x0, y0, x1, y1 = bounds(pieces)
    cx, cy = (x0 + x1) * 0.5, (y0 + y1) * 0.5
    p = pieces[index]
    px, py = (p.bbox[0] + p.bbox[2]) * 0.5, (p.bbox[1] + p.bbox[3]) * 0.5
    if rng.random() < 0.68:
        return cx - px, cy - py
    angle = rng.random() * math.tau
    return math.cos(angle), math.sin(angle)


def save_best(
    pieces: list[Piece], shapes: dict, output: Path, seed: int,
    iteration: int, accepted: int, elapsed: float,
) -> None:
    output.mkdir(parents=True, exist_ok=True)
    side, width, height, placed, (x0, y0) = metric.judge(
        [(p.name, p.angle, p.x, p.y) for p in pieces], shapes
    )
    tmp = output / "best.csv.tmp"
    with tmp.open("w", encoding="utf-8", newline="") as f:
        f.write("id,x,y,deg\n")
        for p in sorted(pieces, key=lambda q: metric.PLACE[q.name]):
            f.write(f"{p.name},{(p.x - x0) / 100:.2f},{(p.y - y0) / 100:.2f},{p.angle / 100:.2f}\n")
    tmp.replace(output / "best.csv")
    metric.write_png(output / "best.png", placed, side)
    (output / "best.json").write_text(json.dumps({
        "algorithm": "global coordinate contraction + individual vibration + at most two rigid contact pairs",
        "seed": seed,
        "iteration": iteration,
        "accepted_moves": accepted,
        "elapsed_seconds": round(elapsed, 3),
        "score_km": round(side / 100.0, 2),
        "width_km": round(width / 100.0, 2),
        "height_km": round(height / 100.0, 2),
        "fill_percent": round(metric.AREA / (side / 100.0) ** 2 * 100.0, 3),
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser(description="Compact a layout, create contacts, then vibrate it.")
    ap.add_argument("input", nargs="?", default="submission.csv")
    ap.add_argument("--output-dir", type=Path, default=Path("results/compact"))
    ap.add_argument("--seconds", type=float, default=300.0)
    ap.add_argument("--iterations", type=int, default=100000)
    ap.add_argument("--seed", type=int, default=20261220)
    ap.add_argument("--log-every", type=int, default=1000)
    ap.add_argument("--rebuild-pairs-every", type=int, default=100)
    ap.add_argument("--max-gap", type=float, default=5.0)
    ap.add_argument("--angle-tolerance", type=float, default=18.0)
    ap.add_argument("--max-locked-pairs", type=int, default=2)
    ap.add_argument("--contact-tolerance", type=float, default=0.03)
    ap.add_argument("--contact-parallel", type=float, default=0.25)
    ap.add_argument("--temperature", type=float, default=0.35)
    ap.add_argument("--slide-probability", type=float, default=0.58)
    ap.add_argument("--slide-distance", type=float, default=8.0)
    ap.add_argument("--slide-step", type=float, default=1.0)
    args = ap.parse_args()
    if args.seconds <= 0 or args.iterations <= 0 or args.log_every <= 0:
        ap.error("seconds, iterations and log-every must be positive")
    if args.max_gap <= 0 or not 0 <= args.max_locked_pairs <= 2:
        ap.error("--max-gap must be positive and --max-locked-pairs must be 0, 1 or 2")
    if not 0 < args.angle_tolerance < 90 or args.contact_tolerance < 0:
        ap.error("invalid angle/contact tolerance")
    if args.temperature <= 0 or not 0.0 <= args.slide_probability <= 1.0:
        ap.error("temperature must be positive and slide-probability in [0, 1]")
    if args.slide_distance <= 0 or args.slide_step <= 0:
        ap.error("slide-distance and slide-step must be positive")

    shapes = metric.load_shapes()
    initial_layout = metric.read_csv(args.input)
    initial = metric.judge(initial_layout, shapes)
    pieces = make_pieces(initial_layout, shapes)
    if not valid_all(pieces):
        raise SystemExit("Internal geometry differs from official metric: initial layout collision")
    best_key = (metrics(pieces)[0], metrics(pieces)[1] * metrics(pieces)[2])
    best_side = best_key[0]
    current_energy = energy(pieces)
    rng = random.Random(args.seed)
    started = time.monotonic()
    accepted = 0
    compressed = 0
    approached = 0
    slid = 0
    rotated = 0
    groups: list[tuple[int, int]] = []
    candidates = pair_candidates(pieces, round(args.max_gap * 100), args.angle_tolerance)

    print(f"VALID input: {initial[0] / 100:.2f} km ({initial[1] / 100:.2f} x {initial[2] / 100:.2f})")
    print(f"near pairs: {len(candidates)}; locked pairs: 0 (only actual contacts are locked)")
    print(f"policy: at most {args.max_locked_pairs} disjoint pairs; all other prefectures move individually")
    save_best(pieces, shapes, args.output_dir, args.seed, 0, 0, 0.0)

    for iteration in range(1, args.iterations + 1):
        elapsed = time.monotonic() - started
        if elapsed >= args.seconds:
            break
        progress = min(1.0, elapsed / args.seconds)

        if iteration == 1 or iteration % args.rebuild_pairs_every == 0:
            candidates = pair_candidates(pieces, round(args.max_gap * 100), args.angle_tolerance)
            groups = choose_disjoint_pairs(
                candidates, args.max_locked_pairs, True,
                args.contact_tolerance, args.contact_parallel,
            )

        if iteration % 12 == 0:
            axis = 0 if (iteration // 12) % 2 == 0 else 1
            contracted = try_contract(pieces, axis, groups, shapes)
            if contracted is not None:
                pieces = contracted
                compressed += 1
                accepted += 1
                current_energy = energy(pieces)

        if candidates and iteration % 5 == 0:
            approachable = [p for p in candidates if p.gap > args.contact_tolerance]
            if approachable:
                pair = rng.choice(approachable[:min(4, len(approachable))])
                candidate = approach_pair(
                    pieces, pair, shapes,
                    round((0.2 + 1.8 * (1.0 - progress)) * 100),
                )
                if candidate is not None:
                    pieces = candidate
                    approached += 1
                    accepted += 1
                    current_energy = energy(pieces)

        if groups and rng.random() < 0.12:
            indices = rng.choice(groups)
        else:
            indices = (rng.randrange(len(pieces)),)

        sigma_km = 0.08 + 1.4 * (1.0 - progress) ** 1.5
        sigma_deg = 0.05 + 2.8 * (1.0 - progress) ** 1.5
        if len(indices) == 1:
            i = indices[0]
            p = pieces[i]
            roll = rng.random()
            if roll < args.slide_probability:
                vx, vy = move_toward_center(pieces, i, rng)
                max_distance = round(args.slide_distance * (0.25 + 0.75 * (1.0 - progress)) * 100)
                slide_step = round(args.slide_step * 100)
                slid_piece = slide_single(
                    pieces, i, (vx, vy), shapes, max_distance, slide_step
                )
                moved = {i: slid_piece} if slid_piece is not None else {}
                if slid_piece is not None:
                    slid += 1
            elif roll < args.slide_probability + 0.30:
                da = round(rng.gauss(0.0, sigma_deg * 100.0))
                moved = {i: rotate_single(p, da or rng.choice((-1, 1)), shapes)}
                rotated += 1
            else:
                vx, vy = move_toward_center(pieces, i, rng)
                norm = max(1e-12, math.hypot(vx, vy))
                distance = rng.gauss(0.0, sigma_km * 100.0)
                dx, dy = round(vx / norm * distance), round(vy / norm * distance)
                moved = {i: make_piece(p.name, p.angle, p.x + dx, p.y + dy, shapes)}
        else:
            dx = round(rng.gauss(0.0, sigma_km * 100.0))
            dy = round(rng.gauss(0.0, sigma_km * 100.0))
            da = round(rng.gauss(0.0, sigma_deg * 100.0))
            moved = move_group(pieces, indices, shapes, dx, dy, da)

        if moved and valid_replacement(pieces, moved):
            candidate = replace(pieces, moved)
            candidate_energy = energy(candidate)
            delta = candidate_energy - current_energy
            temperature = max(0.025, args.temperature * (1.0 - 0.85 * progress))
            if delta <= 0 or rng.random() < math.exp(-delta / temperature):
                pieces = candidate
                current_energy = candidate_energy
                accepted += 1

        key = (metrics(pieces)[0], metrics(pieces)[1] * metrics(pieces)[2])
        if key < best_key:
            best_key = key
            best_side = key[0]
            elapsed = time.monotonic() - started
            save_best(pieces, shapes, args.output_dir, args.seed, iteration, accepted, elapsed)
            print(f"[{iteration:>7}] BEST {best_side / 100:.2f} km "
                  f"({metrics(pieces)[1] / 100:.2f} x {metrics(pieces)[2] / 100:.2f})")

        if iteration % args.log_every == 0:
            side, width, height = metrics(pieces)
            elapsed = time.monotonic() - started
            print(f"[{iteration:>7}] {elapsed:6.1f}s current={side / 100:.2f} "
                  f"best={best_side / 100:.2f} km accepted={accepted} "
                  f"compressed={compressed} pair-approaches={approached} "
                  f"near={len(candidates)} locked={len(groups)}")

    elapsed = time.monotonic() - started
    best_rows = metric.read_csv(str(args.output_dir / "best.csv"))
    final = metric.judge(best_rows, shapes)
    final_pairs = pair_candidates(make_pieces(best_rows, shapes), 500, args.angle_tolerance)
    actual_contacts = sum(p.gap <= args.contact_tolerance for p in final_pairs)
    print(f"Finished: {elapsed:.1f}s, accepted={accepted}, compressed={compressed}, "
          f"pair-approaches={approached}, slides={slid}, rotations={rotated}")
    print(f"Best: {final[0] / 100:.2f} km ({final[1] / 100:.2f} x {final[2] / 100:.2f})")
    print(f"Official recheck: VALID; near pairs={len(final_pairs)}, actual contact pairs={actual_contacts}")
    print(f"Output: {args.output_dir / 'best.csv'}")


if __name__ == "__main__":
    main()
