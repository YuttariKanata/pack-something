from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
import shutil
from pathlib import Path

import packingsolver.irregular as psi


ROOT = Path(__file__).resolve().parents[1]
SHAPES_PATH = ROOT / "data" / "shapes.json"
LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"

EXPECTED_SHA256 = (
    "e34c8b7dff726a360dcdfd00ccb5c77a174e1235d0f8cc2cd1126dc3d6aa0e11"
)


def signed_area2(ring):
    return sum(
        ring[i][0] * ring[(i + 1) % len(ring)][1]
        - ring[(i + 1) % len(ring)][0] * ring[i][1]
        for i in range(len(ring))
    )


def load_shapes():
    raw = SHAPES_PATH.read_bytes()

    if hashlib.sha256(raw).hexdigest() != EXPECTED_SHA256:
        raise RuntimeError("Invalid shapes.json")

    return json.loads(raw)


def shape_metrics(ring):
    xs = [p[0] / 256 for p in ring]
    ys = [p[1] / 256 for p in ring]

    width = max(xs) - min(xs)
    height = max(ys) - min(ys)

    area = abs(signed_area2(ring)) / (2 * 256**2)
    bbox_area = width * height

    perimeter = sum(
        math.hypot(
            xs[(i + 1) % len(xs)] - xs[i],
            ys[(i + 1) % len(ys)] - ys[i],
        )
        for i in range(len(xs))
    )

    return {
        "area": area,
        "bbox_area": bbox_area,
        "perimeter": perimeter,
        "aspect": max(width / height, height / width),
        "concavity": 1 - area / bbox_area,
    }


def make_polygon(ring, rng):
    if signed_area2(ring) < 0:
        ring = list(reversed(ring))

    points = [(u / 256, v / 256) for u, v in ring]

    # Change the local reference orientation by 0, 90, 180 or 270 degrees.
    quarter_turns = rng.randrange(4)

    cx = (min(x for x, y in points) + max(x for x, y in points)) / 2
    cy = (min(y for x, y in points) + max(y for x, y in points)) / 2

    points = [(x - cx, y - cy) for x, y in points]

    for _ in range(quarter_turns):
        points = [(-y, x) for x, y in points]

    min_x = min(x for x, y in points)
    min_y = min(y for x, y in points)

    points = [(x - min_x, y - min_y) for x, y in points]

    # Change the first vertex without changing the polygon.
    vertex_offset = rng.randrange(len(points))
    points = points[vertex_offset:] + points[:vertex_offset]

    return psi.build_shape(points), {
        "quarter_turns": quarter_turns,
        "vertex_offset": vertex_offset,
    }


def make_orders(shapes):
    metrics = {
        ch: shape_metrics(shapes[ch][0])
        for ch in LETTERS
    }

    def sorted_by(key, reverse=False):
        return sorted(
            LETTERS,
            key=lambda ch: metrics[ch][key],
            reverse=reverse,
        )

    return [
        ("alphabetical", list(LETTERS)),
        ("reverse", list(reversed(LETTERS))),
        ("area_desc", sorted_by("area", True)),
        ("area_asc", sorted_by("area")),
        ("bbox_desc", sorted_by("bbox_area", True)),
        ("perimeter_desc", sorted_by("perimeter", True)),
        ("aspect_desc", sorted_by("aspect", True)),
        ("concavity_desc", sorted_by("concavity", True)),
        ("concavity_asc", sorted_by("concavity")),
        ("perimeter_asc", sorted_by("perimeter")),
    ]


def build_instance(shapes, order, spacing, rng):
    builder = psi.InstanceBuilder()

    builder.set_objective(psi.Objective.OpenDimensionXY)
    builder.set_open_dimension_xy_aspect_ratio(1.0)
    builder.set_item_item_minimum_spacing(spacing)

    builder.add_bin_type(
        psi.build_rectangle(0, 300, 0, 300)
    )

    transforms = {}

    for ch in order:
        # Intentionally use only the outer ring.
        shape, transform = make_polygon(shapes[ch][0], rng)

        transforms[ch] = transform

        builder.add_item_type(
            shape,
            allowed_rotations=[(0, 360, False)],
            copies=1,
        )

    return builder.build(), transforms


def solution_score(solution):
    width = solution.x_max() - solution.x_min()
    height = solution.y_max() - solution.y_min()

    return max(width, height), width, height


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--runs", type=int, default=12)
    parser.add_argument("--time-limit", type=float, default=20)
    parser.add_argument("--spacing", type=float, default=0.05)
    parser.add_argument("--seed", type=int, default=20261218)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results/multistart"),
    )

    args = parser.parse_args()

    if args.runs <= 0 or args.time_limit <= 0 or args.spacing < 0:
        parser.error("Invalid parameters")

    shapes = load_shapes()
    profiles = make_orders(shapes)

    output_dir = ROOT / args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    summary_path = output_dir / "summary.csv"

    best_score = math.inf
    best_run = None

    params_test = psi.OptimizeParameters()
    native_seed_available = hasattr(params_test, "seed")

    print(f"Runs: {args.runs}")
    print(f"Time limit per run: {args.time_limit}s")
    print(f"Native seed exposed: {native_seed_available}")
    print()

    with summary_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "run", "score", "width", "height",
            "order", "python_seed",
        ])

        for trial in range(args.runs):
            run_seed = args.seed + trial * 104729
            rng = random.Random(run_seed)

            if trial < len(profiles):
                order_name, order = profiles[trial]
            else:
                order_name = "random"
                order = list(LETTERS)
                rng.shuffle(order)

            instance, transforms = build_instance(
                shapes,
                order,
                args.spacing,
                rng,
            )

            params = psi.OptimizeParameters()
            params.time_limit = args.time_limit
            params.verbosity_level = 0
            params.messages_to_stdout = False

            if native_seed_available:
                params.seed = run_seed

            output = psi.optimize(instance, params)
            solution = output.solution

            if not solution.feasible() or not solution.full():
                print(f"[{trial + 1:03d}] Incomplete solution")
                continue

            score, width, height = solution_score(solution)

            run_id = f"run-{trial + 1:03d}"

            certificate = output_dir / f"{run_id}.json"
            svg = output_dir / f"{run_id}.svg"
            metadata = output_dir / f"{run_id}.meta.json"

            solution.write(str(certificate))
            solution.write_svg(str(svg), 0)

            meta = {
                "run": trial + 1,
                "score": score,
                "width": width,
                "height": height,
                "order_name": order_name,
                "letter_order": order,
                "python_seed": run_seed,
                "transforms": transforms,
            }

            metadata.write_text(
                json.dumps(meta, indent=2),
                encoding="utf-8",
            )

            writer.writerow([
                trial + 1,
                f"{score:.6f}",
                f"{width:.6f}",
                f"{height:.6f}",
                order_name,
                run_seed,
            ])
            f.flush()

            marker = ""

            if score < best_score:
                best_score = score
                best_run = trial + 1
                marker = " BEST"

                shutil.copy2(certificate, output_dir / "best.json")
                shutil.copy2(svg, output_dir / "best.svg")
                shutil.copy2(metadata, output_dir / "best.meta.json")

            print(
                f"[{trial + 1:03d}/{args.runs:03d}] "
                f"{score:.3f} px "
                f"({width:.3f} x {height:.3f}) "
                f"{order_name}{marker}"
            )

    print()
    print(f"Best score: {best_score:.3f} px")
    print(f"Best run: {best_run}")
    print(f"Results: {output_dir}")


if __name__ == "__main__":
    main()