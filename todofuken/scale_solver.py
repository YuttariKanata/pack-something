#!/usr/bin/env python3
"""Large-scale near-field search for the Todofuken packing problem.

The interaction field is sampled along the original polygon boundaries. At a
given continuation stage, samples farther than the influence radius are
ignored; samples outside the target clearance attract the two rigid pieces.
Every accepted pose still passes compact.valid_replacement(), and every saved
best is rechecked by the official metric.judge().
"""
from __future__ import annotations

import argparse
import json
import math
import random
import time
from dataclasses import dataclass
from pathlib import Path

import compact
import metric
import vibrate


@dataclass(frozen=True, slots=True)
class Stage:
    name: str
    influence_km: float
    target_gap_km: float
    pressure: float


@dataclass(frozen=True, slots=True)
class FieldSample:
    x: float
    y: float
    weight_km: float


@dataclass(frozen=True, slots=True)
class FieldPiece:
    edges: list
    bbox: tuple[int, int, int, int]
    center: tuple[float, float]
    samples: list[FieldSample]


STAGES = (
    Stage("20-km-near-field", 20.0, 5.0, 0.25),
    Stage("10-km-near-field", 10.0, 2.5, 0.35),
    Stage("5-km-near-field", 5.0, 1.0, 0.45),
    Stage("2-km-jamming", 2.0, 0.25, 0.55),
)


def squeeze_due(iteration: int, interval: int) -> bool:
    """Whether a global-iteration contraction attempt is due."""
    return iteration > 0 and iteration % interval == 0


def make_field_piece(piece: compact.Piece, sample_step_units: float) -> FieldPiece:
    if sample_step_units <= 0:
        raise ValueError("sample step must be positive")
    samples: list[FieldSample] = []
    for edge in piece.contact_edges:
        count = max(1, math.ceil(edge.length / sample_step_units))
        weight = edge.length / count / 100.0
        for k in range(count):
            t = (k + 0.5) / count
            samples.append(FieldSample(
                (edge.ax + t * edge.dx) / 100.0,
                (edge.ay + t * edge.dy) / 100.0,
                weight,
            ))
    x0, y0, x1, y1 = piece.bbox
    area2 = cx_sum = cy_sum = 0.0
    for edge in piece.contact_edges:
        cross = edge.ax * edge.by - edge.bx * edge.ay
        area2 += cross
        cx_sum += (edge.ax + edge.bx) * cross
        cy_sum += (edge.ay + edge.by) * cross
    if abs(area2) > 1e-12:
        center = (cx_sum / (3.0 * area2 * 100.0),
                  cy_sum / (3.0 * area2 * 100.0))
    else:
        center = ((x0 + x1) * 0.005, (y0 + y1) * 0.005)
    return FieldPiece(
        edges=piece.contact_edges,
        bbox=piece.bbox,
        center=center,
        samples=samples,
    )


def make_field_pieces(
    pieces: list[compact.Piece], sample_step_km: float,
) -> list[FieldPiece]:
    return [
        make_field_piece(piece, sample_step_km * 100.0)
        for piece in pieces
    ]


def bbox_distance(a: FieldPiece, b: FieldPiece) -> float:
    ax0, ay0, ax1, ay1 = a.bbox
    bx0, by0, bx1, by1 = b.bbox
    dx = max(0, ax0 - bx1, bx0 - ax1)
    dy = max(0, ay0 - by1, by0 - ay1)
    return math.hypot(dx, dy) / 100.0


def nearest_boundary(
    sample: FieldSample, target: FieldPiece, radius_units: float,
) -> tuple[float, float, float] | None:
    """Nearest target point within radius; return (gap_km, x_km, y_km)."""
    px, py = sample.x * 100.0, sample.y * 100.0
    best_d2 = radius_units * radius_units
    best_q: tuple[float, float] | None = None
    for edge in target.edges:
        gx = max(0.0, edge.minx - px, px - edge.maxx)
        gy = max(0.0, edge.miny - py, py - edge.maxy)
        if gx * gx + gy * gy >= best_d2:
            continue
        t = ((px - edge.ax) * edge.dx + (py - edge.ay) * edge.dy) / edge.length2
        t = max(0.0, min(1.0, t))
        qx = edge.ax + t * edge.dx
        qy = edge.ay + t * edge.dy
        d2 = (px - qx) ** 2 + (py - qy) ** 2
        if d2 < best_d2:
            best_d2 = d2
            best_q = (qx / 100.0, qy / 100.0)
    if best_q is None:
        return None
    return math.sqrt(best_d2) / 100.0, best_q[0], best_q[1]


def pair_interaction(
    a: FieldPiece, b: FieldPiece,
    influence_km: float, target_gap_km: float,
    with_forces: bool = True,
) -> tuple[float, tuple[float, float], tuple[float, float], float, float]:
    """Integrate a reciprocal sampled-boundary attraction for one pair."""
    if bbox_distance(a, b) >= influence_km:
        return 0.0, (0.0, 0.0), (0.0, 0.0), 0.0, 0.0
    width = influence_km - target_gap_km
    if width <= 0:
        raise ValueError("influence radius must exceed target gap")
    radius_units = influence_km * 100.0
    penalty = 0.0
    force_a_x = force_a_y = force_b_x = force_b_y = 0.0
    torque_a = torque_b = 0.0

    def integrate(source: FieldPiece, target: FieldPiece, source_is_a: bool) -> None:
        nonlocal penalty, force_a_x, force_a_y, force_b_x, force_b_y
        nonlocal torque_a, torque_b
        for sample in source.samples:
            nearest = nearest_boundary(sample, target, radius_units)
            if nearest is None:
                continue
            gap, qx, qy = nearest
            excess = gap - target_gap_km
            if excess <= 0.0:
                continue
            ratio = min(1.0, excess / width)
            penalty += sample.weight_km * ratio * ratio
            if not with_forces:
                continue
            dx, dy = qx - sample.x, qy - sample.y
            norm = math.hypot(dx, dy)
            if norm <= 1e-12:
                continue
            magnitude = sample.weight_km * ratio
            nx, ny = dx / norm, dy / norm
            fx, fy = nx * magnitude, ny * magnitude
            if source_is_a:
                force_a_x += fx
                force_a_y += fy
                force_b_x -= fx
                force_b_y -= fy
                torque_a += (sample.x - a.center[0]) * fy - (sample.y - a.center[1]) * fx
                torque_b += (qx - b.center[0]) * (-fy) - (qy - b.center[1]) * (-fx)
            else:
                force_b_x += fx
                force_b_y += fy
                force_a_x -= fx
                force_a_y -= fy
                torque_b += (sample.x - b.center[0]) * fy - (sample.y - b.center[1]) * fx
                torque_a += (qx - a.center[0]) * (-fy) - (qy - a.center[1]) * (-fx)

    integrate(a, b, True)
    integrate(b, a, False)
    return (
        penalty,
        (force_a_x, force_a_y),
        (force_b_x, force_b_y),
        torque_a,
        torque_b,
    )


def analyze_field(
    states: list[FieldPiece], influence_km: float, target_gap_km: float,
) -> tuple[float, list[tuple[float, float]], list[float]]:
    forces = [[0.0, 0.0] for _ in states]
    torques = [0.0 for _ in states]
    total = 0.0
    for i, a in enumerate(states):
        for j in range(i + 1, len(states)):
            penalty, fa, fb, ta, tb = pair_interaction(
                a, states[j], influence_km, target_gap_km
            )
            total += penalty
            forces[i][0] += fa[0]
            forces[i][1] += fa[1]
            forces[j][0] += fb[0]
            forces[j][1] += fb[1]
            torques[i] += ta
            torques[j] += tb
    return total, [(x, y) for x, y in forces], torques


def affected_field_cost(
    index: int, replacement: FieldPiece, states: list[FieldPiece],
    influence_km: float, target_gap_km: float,
) -> float:
    total = 0.0
    for j, other in enumerate(states):
        if index == j:
            continue
        total += pair_interaction(
            replacement, other, influence_km, target_gap_km, False
        )[0]
    return total


def affected_group_field_cost(
    indices: tuple[int, ...], states: list[FieldPiece],
    replacements: dict[int, FieldPiece],
    influence_km: float, target_gap_km: float,
) -> float:
    """Recompute all pair penalties touching a moved group."""
    moved = set(indices)
    total = 0.0
    for i in indices:
        for j, old_state in enumerate(states):
            if j in moved and j <= i:
                continue
            a = replacements[i]
            b = replacements[j] if j in moved else old_state
            total += pair_interaction(
                a, b, influence_km, target_gap_km, False
            )[0]
    return total


def group_wrench(
    indices: tuple[int, ...], pieces: list[compact.Piece],
    states: list[FieldPiece], forces: list[tuple[float, float]],
    torques: list[float],
) -> tuple[float, float, float, tuple[float, float], float]:
    """Combine piece forces/torques about the pivot used by move_group."""
    centers = [
        ((pieces[i].bbox[0] + pieces[i].bbox[2]) * 0.005,
         (pieces[i].bbox[1] + pieces[i].bbox[3]) * 0.005)
        for i in indices
    ]
    cx = sum(p[0] for p in centers) / len(centers)
    cy = sum(p[1] for p in centers) / len(centers)
    fx = sum(forces[i][0] for i in indices)
    fy = sum(forces[i][1] for i in indices)
    torque = sum(
        torques[i]
        + (states[i].center[0] - cx) * forces[i][1]
        - (states[i].center[1] - cy) * forces[i][0]
        for i in indices
    )
    radius = max(
        math.hypot(px - cx, py - cy)
        + 0.5 * math.hypot(
            pieces[i].bbox[2] - pieces[i].bbox[0],
            pieces[i].bbox[3] - pieces[i].bbox[1],
        ) / 100.0
        for i, (px, py) in zip(indices, centers)
    )
    return fx, fy, torque, (cx, cy), radius


def slide_group(
    pieces: list[compact.Piece], indices: tuple[int, ...],
    direction: tuple[float, float], shapes: dict,
    max_distance: int, step: int = 100,
) -> dict[int, compact.Piece]:
    """Translate a rigid group to the last collision-free point on a ray."""
    vx, vy = direction
    norm = math.hypot(vx, vy)
    if norm <= 1e-12 or max_distance <= 0 or step <= 0:
        return {}
    vx, vy = vx / norm, vy / norm
    low, high = 0, None
    best: dict[int, compact.Piece] = {}
    distance = min(step, max_distance)
    while True:
        moved = compact.move_group(
            pieces, indices, shapes, round(vx * distance),
            round(vy * distance), 0,
        )
        if compact.valid_replacement(pieces, moved):
            low, best = distance, moved
            if distance >= max_distance:
                return best
            distance = min(max_distance, distance + step)
        else:
            high = distance
            break
    if low == 0:
        for distance in range(1, min(step, max_distance) + 1):
            moved = compact.move_group(
                pieces, indices, shapes, round(vx * distance),
                round(vy * distance), 0,
            )
            if not compact.valid_replacement(pieces, moved):
                high = distance
                break
            low, best = distance, moved
    if high is None or not best:
        return best
    while high - low > 1:
        middle = (low + high) // 2
        moved = compact.move_group(
            pieces, indices, shapes, round(vx * middle),
            round(vy * middle), 0,
        )
        if compact.valid_replacement(pieces, moved):
            low, best = middle, moved
        else:
            high = middle
    return best


def make_group_proposal(
    pieces: list[compact.Piece], states: list[FieldPiece],
    forces: list[tuple[float, float]], torques: list[float],
    indices: tuple[int, ...], shapes: dict, rng: random.Random,
    progress: float, slide_probability: float,
) -> dict[int, compact.Piece]:
    fx, fy, torque, (cx, cy), radius = group_wrench(
        indices, pieces, states, forces, torques
    )
    force_norm = math.hypot(fx, fy)
    if force_norm > 1e-12:
        fx, fy = fx / force_norm, fy / force_norm
    else:
        fx = fy = 0.0

    x0, y0, x1, y1 = compact.bounds(pieces)
    ix, iy = (x0 + x1) * 0.005 - cx, (y0 + y1) * 0.005 - cy
    inward_norm = math.hypot(ix, iy)
    if inward_norm > 1e-12:
        ix, iy = ix / inward_norm, iy / inward_norm
    else:
        ix = iy = 0.0

    noise = 0.22 * (1.0 - 0.70 * progress) + 0.035
    vx = fx + 0.18 * ix + rng.gauss(0.0, noise)
    vy = fy + 0.18 * iy + rng.gauss(0.0, noise)
    norm = math.hypot(vx, vy)
    if norm <= 1e-12:
        angle = rng.random() * math.tau
        vx, vy, norm = math.cos(angle), math.sin(angle), 1.0

    if rng.random() < slide_probability:
        max_distance = round((1.0 + 4.0 * (1.0 - progress)) * 100)
        return slide_group(
            pieces, indices, (vx, vy), shapes, max_distance, step=100
        )

    if rng.random() < 0.22:
        torque_signal = torque / max(1.0, force_norm * radius)
        torque_signal = max(-1.0, min(1.0, torque_signal))
        da = round(100.0 * (
            0.65 * torque_signal
            + rng.gauss(0.0, 0.45 * (1.0 - 0.65 * progress))
        ))
        return compact.move_group(
            pieces, indices, shapes, 0, 0, da or rng.choice((-1, 1))
        )

    distance_km = min(
        2.0,
        max(0.02, abs(rng.gauss(
            0.12 + 0.35 * min(1.0, force_norm / 20.0), 0.18
        ))),
    )
    dx = round(vx / norm * distance_km * 100.0)
    dy = round(vy / norm * distance_km * 100.0)
    return compact.move_group(pieces, indices, shapes, dx, dy, 0)


def try_contract_with_stats(
    pieces: list[compact.Piece], axis: int, shapes: dict,
) -> tuple[list[compact.Piece] | None, tuple[int, int]]:
    """Try compact.try_contract's factors and count geometric rejections."""
    before = compact.metrics(pieces)
    axis_reductions = collision_free = 0
    for step in (0.0012, 0.0008, 0.0004, 0.0002, 0.0001, 0.00005):
        candidate = compact.contract_layout(pieces, axis, [], shapes, step)
        after = compact.metrics(candidate)
        if after[1 + axis] >= before[1 + axis]:
            continue
        axis_reductions += 1
        if compact.valid_all(candidate):
            collision_free += 1
            if after[0] < before[0]:
                return candidate, (axis_reductions, collision_free)
    return None, (axis_reductions, collision_free)


def inward_direction(
    pieces: list[compact.Piece], index: int,
) -> tuple[float, float]:
    x0, y0, x1, y1 = compact.bounds(pieces)
    cx, cy = (x0 + x1) * 0.5, (y0 + y1) * 0.5
    piece = pieces[index]
    px = (piece.bbox[0] + piece.bbox[2]) * 0.5
    py = (piece.bbox[1] + piece.bbox[3]) * 0.5
    return cx - px, cy - py


def make_proposal(
    pieces: list[compact.Piece], forces: list[tuple[float, float]],
    torques: list[float], index: int, shapes: dict,
    rng: random.Random, progress: float, slide_probability: float,
) -> dict[int, compact.Piece]:
    piece = pieces[index]
    fx, fy = forces[index]
    force_norm = math.hypot(fx, fy)
    if force_norm > 1e-12:
        fx, fy = fx / force_norm, fy / force_norm
    else:
        fx = fy = 0.0

    ix, iy = inward_direction(pieces, index)
    inward_norm = math.hypot(ix, iy)
    if inward_norm > 1e-12:
        ix, iy = ix / inward_norm, iy / inward_norm
    else:
        ix = iy = 0.0

    noise = 0.22 * (1.0 - 0.70 * progress) + 0.035
    vx = fx + 0.18 * ix + rng.gauss(0.0, noise)
    vy = fy + 0.18 * iy + rng.gauss(0.0, noise)
    norm = math.hypot(vx, vy)
    if norm <= 1e-12:
        angle = rng.random() * math.tau
        vx, vy, norm = math.cos(angle), math.sin(angle), 1.0

    if rng.random() < slide_probability:
        max_distance = round((1.0 + 4.0 * (1.0 - progress)) * 100)
        moved = compact.slide_single(
            pieces, index, (vx, vy), shapes, max_distance, step=100
        )
        return {index: moved} if moved is not None else {}

    if rng.random() < 0.18:
        radius_km = max(
            1.0,
            max(piece.bbox[2] - piece.bbox[0], piece.bbox[3] - piece.bbox[1]) / 200.0,
        )
        torque_signal = torques[index] / max(1.0, force_norm * radius_km)
        torque_signal = max(-1.0, min(1.0, torque_signal))
        da = round(100.0 * (
            0.65 * torque_signal + rng.gauss(0.0, 0.45 * (1.0 - 0.65 * progress))
        ))
        return {index: compact.rotate_single(piece, da or rng.choice((-1, 1)), shapes)}

    distance_km = min(
        2.0,
        max(0.02, abs(rng.gauss(0.12 + 0.35 * min(1.0, force_norm / 20.0), 0.18))),
    )
    dx = round(vx / norm * distance_km * 100.0)
    dy = round(vy / norm * distance_km * 100.0)
    return {
        index: compact.make_piece(
            piece.name, piece.angle, piece.x + dx, piece.y + dy, shapes
        )
    }


def discover_groups(pieces: list[compact.Piece], args) -> list[vibrate.Group]:
    """Find small, approximately parallel near-contact pairs and triples."""
    return vibrate.discover_groups(
        pieces, round(args.group_max_gap * 100.0),
        args.group_min_parallel, args.group_angle_tolerance,
        args.max_groups,
    )


def save_best(
    pieces: list[compact.Piece], shapes: dict, output: Path, seed: int,
    iteration: int, stage: str, influence_km: float, target_gap_km: float,
    sample_km: float, field_cost: float, elapsed: float,
) -> None:
    output.mkdir(parents=True, exist_ok=True)
    side, width, height, placed, (x0, y0) = metric.judge(
        [(p.name, p.angle, p.x, p.y) for p in pieces], shapes
    )
    temporary = output / "best.csv.tmp"
    with temporary.open("w", encoding="utf-8", newline="") as f:
        f.write("id,x,y,deg\n")
        for piece in sorted(pieces, key=lambda p: metric.PLACE[p.name]):
            f.write(
                f"{piece.name},{(piece.x - x0) / 100:.2f},"
                f"{(piece.y - y0) / 100:.2f},{piece.angle / 100:.2f}\n"
            )
    temporary.replace(output / "best.csv")
    metric.write_png(output / "best.png", placed, side)
    metadata = {
        "algorithm": "sampled reciprocal near-field attraction with rigid pair/triple vibration",
        "seed": seed,
        "iteration": iteration,
        "stage": stage,
        "influence_radius_km": influence_km,
        "attraction_dead_zone_km": target_gap_km,
        "boundary_sample_step_km": sample_km,
        "near_field_penalty": round(field_cost, 6),
        "elapsed_seconds": round(elapsed, 3),
        "score_km": round(side / 100.0, 2),
        "width_km": round(width / 100.0, 2),
        "height_km": round(height / 100.0, 2),
        "fill_percent": round(metric.AREA / (side / 100.0) ** 2 * 100.0, 3),
    }
    (output / "best.json").write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Optimize packing with 2-20 km reciprocal boundary interactions."
    )
    parser.add_argument("input", nargs="?", default="results/world-record/seed.csv")
    parser.add_argument("--output-dir", type=Path, default=Path("results/scale-search"))
    parser.add_argument("--seconds", type=float, default=600.0)
    parser.add_argument("--iterations", type=int, default=200000)
    parser.add_argument("--seed", type=int, default=20261223)
    parser.add_argument("--sample-km", type=float, default=2.0)
    parser.add_argument("--temperature", type=float, default=0.20)
    parser.add_argument("--slide-probability", type=float, default=0.55)
    parser.add_argument("--log-every", type=int, default=500)
    parser.add_argument("--rebuild-forces-every", type=int, default=12)
    parser.add_argument("--squeeze-every", type=int, default=120,
                        help="attempt global contraction every N total iterations")
    parser.add_argument("--rebuild-groups-every", type=int, default=96)
    parser.add_argument("--group-max-gap", type=float, default=5.0)
    parser.add_argument("--group-min-parallel", type=float, default=0.15)
    parser.add_argument("--group-angle-tolerance", type=float, default=18.0)
    parser.add_argument("--max-groups", type=int, default=32)
    parser.add_argument("--group-probability", type=float, default=0.68)
    args = parser.parse_args()

    if args.seconds <= 0 or args.iterations <= 0 or args.log_every <= 0:
        parser.error("seconds, iterations and log-every must be positive")
    if args.sample_km <= 0 or args.temperature <= 0:
        parser.error("sample-km and temperature must be positive")
    if not 0.0 <= args.slide_probability <= 1.0:
        parser.error("slide-probability must be in [0, 1]")
    if args.rebuild_forces_every <= 0 or args.squeeze_every <= 0 or args.rebuild_groups_every <= 0:
        parser.error("rebuild-forces-every, rebuild-groups-every and squeeze-every must be positive")
    if args.group_max_gap <= 0 or args.max_groups <= 0:
        parser.error("group-max-gap and max-groups must be positive")
    if args.group_min_parallel < 0 or not 0.0 <= args.group_probability <= 1.0:
        parser.error("invalid group thresholds/probability")
    if not 0.0 < args.group_angle_tolerance < 90.0:
        parser.error("group-angle-tolerance must be between 0 and 90")

    shapes = metric.load_shapes()
    input_layout = metric.read_csv(str(args.input))
    initial = metric.judge(input_layout, shapes)
    pieces = compact.make_pieces(input_layout, shapes)
    if not compact.valid_all(pieces):
        raise SystemExit("Initial layout disagrees with official overlap checker.")

    rng = random.Random(args.seed)
    started = time.monotonic()
    best_key = (initial[0], abs(initial[1] - initial[2]), initial[1] * initial[2])
    best_side = initial[0]
    best_stage = "input"
    save_best(
        pieces, shapes, args.output_dir, args.seed, 0, "input",
        0.0, 0.0, args.sample_km, 0.0, 0.0,
    )

    stage_seconds = args.seconds / len(STAGES)
    global_iteration = 0
    accepted = 0
    groups: list[vibrate.Group] = discover_groups(pieces, args)
    group_proposed = group_valid = group_accepted = 0
    single_proposed = single_valid = single_accepted = 0
    squeeze_attempts = 0
    squeeze_axis_reductions = squeeze_collision_free = 0
    squeeze_accepted = 0
    print(
        f"VALID input: {initial[0] / 100:.2f} km "
        f"({initial[1] / 100:.2f} x {initial[2] / 100:.2f} km)"
    )
    print(
        f"near-field stages={len(STAGES)}, sample step={args.sample_km:.2f} km; "
        f"output={args.output_dir}; group probability={args.group_probability:.2f}"
    )
    print(
        f"initial rigid groups={len(groups)} "
        f"(pairs={sum(len(g.indices) == 2 for g in groups)}, "
        f"triples={sum(len(g.indices) == 3 for g in groups)})"
    )

    for stage in STAGES:
        if time.monotonic() - started >= args.seconds:
            break
        stage_started = time.monotonic()
        sample_km = max(0.25, min(args.sample_km, stage.influence_km / 3.0))
        states = make_field_pieces(pieces, sample_km)
        field_cost, forces, torques = analyze_field(
            states, stage.influence_km, stage.target_gap_km
        )
        current_energy = compact.energy(pieces) + stage.pressure * field_cost
        stage_iteration = 0
        stage_accepted = 0
        stage_group_proposed = stage_group_accepted = 0
        stage_squeeze_attempts = 0
        stage_squeeze_accepted = 0

        print(
            f"Stage {stage.name}: radius={stage.influence_km:g} km, "
            f"target={stage.target_gap_km:g} km, sample={sample_km:g} km, "
            f"field={field_cost:.3f}"
        )

        while (
            time.monotonic() - stage_started < stage_seconds
            and time.monotonic() - started < args.seconds
            and global_iteration < args.iterations
        ):
            stage_iteration += 1
            global_iteration += 1
            stage_progress = min(
                1.0, (time.monotonic() - stage_started) / stage_seconds
            )

            if stage_iteration == 1 or stage_iteration % args.rebuild_forces_every == 0:
                field_cost, forces, torques = analyze_field(
                    states, stage.influence_km, stage.target_gap_km
                )
                current_energy = compact.energy(pieces) + stage.pressure * field_cost

            if global_iteration > 1 and global_iteration % args.rebuild_groups_every == 0:
                groups = discover_groups(pieces, args)

            # Use the global counter: stage_iteration resets at every scale.
            if squeeze_due(global_iteration, args.squeeze_every):
                squeeze_attempts += 1
                stage_squeeze_attempts += 1
                _, width, height = compact.metrics(pieces)
                axis = 0 if width >= height else 1
                squeezed, squeeze_stats = try_contract_with_stats(
                    pieces, axis, shapes
                )
                squeeze_axis_reductions += squeeze_stats[0]
                squeeze_collision_free += squeeze_stats[1]
                if squeezed is not None:
                    squeezed_metrics = compact.metrics(squeezed)
                    pieces = squeezed
                    states = make_field_pieces(pieces, sample_km)
                    field_cost, forces, torques = analyze_field(
                        states, stage.influence_km, stage.target_gap_km
                    )
                    current_energy = compact.energy(pieces) + stage.pressure * field_cost
                    accepted += 1
                    stage_accepted += 1
                    squeeze_accepted += 1
                    stage_squeeze_accepted += 1
                    key = (
                        squeezed_metrics[0],
                        abs(squeezed_metrics[1] - squeezed_metrics[2]),
                        squeezed_metrics[1] * squeezed_metrics[2],
                    )
                    if key < best_key:
                        best_key = key
                        best_side = squeezed_metrics[0]
                        best_stage = stage.name
                        save_best(
                            pieces, shapes, args.output_dir, args.seed,
                            global_iteration, stage.name,
                            stage.influence_km, stage.target_gap_km,
                            sample_km, field_cost,
                            time.monotonic() - started,
                        )
                        print(
                            f"[{global_iteration:>7}] BEST squeeze "
                            f"{best_side / 100:.2f} km "
                            f"({squeezed_metrics[1] / 100:.2f} x "
                            f"{squeezed_metrics[2] / 100:.2f})"
                        )

            weights = [
                1.0 + math.sqrt(math.hypot(fx, fy))
                for fx, fy in forces
            ]
            use_group = bool(groups) and rng.random() < args.group_probability
            if use_group:
                group_weights = [
                    max(0.01, group.quality)
                    * (1.0 if len(group.indices) == 2 else 0.75)
                    for group in groups
                ]
                indices = tuple(sorted(rng.choices(
                    groups, weights=group_weights, k=1
                )[0].indices))
                moved = make_group_proposal(
                    pieces, states, forces, torques, indices, shapes, rng,
                    stage_progress, args.slide_probability,
                )
                group_proposed += 1
                stage_group_proposed += 1
            else:
                index = rng.choices(range(len(pieces)), weights=weights, k=1)[0]
                indices = (index,)
                moved = make_proposal(
                    pieces, forces, torques, index, shapes, rng,
                    stage_progress, args.slide_probability,
                )
                single_proposed += 1

            if moved and compact.valid_replacement(pieces, moved):
                candidate_pieces = compact.replace(pieces, moved)
                candidate_states = {
                    i: make_field_piece(candidate_pieces[i], sample_km * 100.0)
                    for i in indices
                }
                old_affected = affected_group_field_cost(
                    indices, states, {i: states[i] for i in indices},
                    stage.influence_km, stage.target_gap_km,
                )
                new_affected = affected_group_field_cost(
                    indices, states, candidate_states,
                    stage.influence_km, stage.target_gap_km,
                )
                candidate_field_cost = max(
                    0.0, field_cost - old_affected + new_affected
                )
                if len(indices) > 1:
                    group_valid += 1
                else:
                    single_valid += 1
                candidate_energy = (
                    compact.energy(candidate_pieces)
                    + stage.pressure * candidate_field_cost
                )
                delta = candidate_energy - current_energy
                cycle = (stage_iteration % 3000) / 3000.0
                temperature = max(
                    0.015,
                    args.temperature
                    * (0.30 + 0.70 * math.exp(-3.0 * cycle))
                    * (1.0 - 0.65 * stage_progress),
                )
                if delta <= 0.0 or rng.random() < math.exp(-delta / temperature):
                    pieces = candidate_pieces
                    for i, candidate_state in candidate_states.items():
                        states[i] = candidate_state
                    field_cost = candidate_field_cost
                    if len(indices) > 1:
                        group_accepted += 1
                        stage_group_accepted += 1
                    else:
                        single_accepted += 1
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
                            stage.influence_km, stage.target_gap_km,
                            sample_km, field_cost,
                            time.monotonic() - started,
                        )
                        print(
                            f"[{global_iteration:>7}] BEST {best_side / 100:.2f} km "
                            f"({width / 100:.2f} x {height / 100:.2f}) "
                            f"stage={stage.name}"
                        )

            if global_iteration % args.log_every == 0:
                side, width, height = compact.metrics(pieces)
                elapsed = time.monotonic() - started
                print(
                    f"[{global_iteration:>7}] {elapsed:6.1f}s "
                    f"current={side / 100:.2f} best={best_side / 100:.2f} km "
                    f"field={field_cost:.2f} accepted={accepted}"
                )

        print(
            f"Stage done: {stage.name}, iterations={stage_iteration}, "
            f"accepted={stage_accepted}, "
            f"group={stage_group_accepted}/{stage_group_proposed}, "
            f"squeezes={stage_squeeze_accepted}/{stage_squeeze_attempts}, "
            f"field={field_cost:.3f}"
        )

    best_rows = metric.read_csv(str(args.output_dir / "best.csv"))
    final = metric.judge(best_rows, shapes)
    print(
        f"Finished: {time.monotonic() - started:.1f}s, "
        f"iterations={global_iteration}, accepted={accepted}, "
        f"group={group_accepted}/{group_proposed} "
        f"(valid={group_valid}; single={single_accepted}/{single_proposed}, valid={single_valid}), "
        f"squeezes={squeeze_accepted}/{squeeze_attempts}, "
        f"axis-reductions={squeeze_axis_reductions}, "
        f"collision-free={squeeze_collision_free}"
    )
    print(
        f"Best: {final[0] / 100:.2f} km "
        f"({final[1] / 100:.2f} x {final[2] / 100:.2f}), stage={best_stage}"
    )
    print(f"Official recheck: VALID; output={args.output_dir / 'best.csv'}")


if __name__ == "__main__":
    main()
