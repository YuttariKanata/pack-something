from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import packingsolver.irregular as psi


ROOT = Path(__file__).resolve().parents[1]
SHAPES_PATH = ROOT / "data" / "shapes.json"
EXPECTED_SHA256 = (
    "e34c8b7dff726a360dcdfd00ccb5c77a174e1235d0f8cc2cd1126dc3d6aa0e11"
)
LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def signed_area2(ring: list[list[int]]) -> int:
    return sum(
        ring[i][0] * ring[(i + 1) % len(ring)][1]
        - ring[(i + 1) % len(ring)][0] * ring[i][1]
        for i in range(len(ring))
    )


def make_polygon(ring: list[list[int]]):
    area2 = signed_area2(ring)

    if area2 == 0:
        raise ValueError("Degenerate polygon")

    if area2 < 0:
        ring = list(reversed(ring))

    vertices = [(u / 256, v / 256) for u, v in ring]

    return psi.build_shape(vertices)


def make_shape(rings: list[list[list[int]]]):
    if not rings:
        raise ValueError("Empty shape")

    return make_polygon(rings[0])


def load_shapes():
    raw = SHAPES_PATH.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()

    if digest != EXPECTED_SHA256:
        raise RuntimeError(
            f"Unexpected shapes.json SHA-256: {digest}"
        )

    return json.loads(raw)


def build_instance(letters: str, spacing: float):
    shapes = load_shapes()

    builder = psi.InstanceBuilder()

    builder.set_objective(psi.Objective.OpenDimensionXY)
    builder.set_open_dimension_xy_aspect_ratio(1.0)
    builder.set_item_item_minimum_spacing(spacing)

    # 初期の最大探索領域。目的関数が正方形に縮小する。
    builder.add_bin_type(
        psi.build_rectangle(0, 300, 0, 300)
    )

    for ch in letters:
        shape = make_shape(shapes[ch])

        builder.add_item_type(
            shape,
            allowed_rotations=[(0, 360, False)],
            copies=1,
        )

    return builder.build()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--letters", default=LETTERS)
    parser.add_argument("--time-limit", type=float, default=60)
    parser.add_argument("--spacing", type=float, default=0.05)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/solver.json"),
    )

    args = parser.parse_args()

    letters = args.letters.upper()

    if not letters or any(ch not in LETTERS for ch in letters):
        parser.error("--letters must contain A-Z only")

    if len(set(letters)) != len(letters):
        parser.error("--letters must not contain duplicates")

    if args.time_limit <= 0 or args.spacing < 0:
        parser.error("Invalid time limit or spacing")

    print(f"Letters: {letters}")
    print(f"Count: {len(letters)}")
    print(f"Spacing: {args.spacing} px")

    instance = build_instance(letters, args.spacing)

    parameters = psi.OptimizeParameters()
    parameters.time_limit = args.time_limit

    output = psi.optimize(instance, parameters)

    output_path = ROOT / args.output
    output_path.parent.mkdir(parents=True, exist_ok=True)

    output.solution.write(str(output_path))

    print(f"\nSaved: {output_path}")
    print("Solver finished.")


if __name__ == "__main__":
    main()
