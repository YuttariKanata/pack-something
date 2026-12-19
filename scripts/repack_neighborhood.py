from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import packingsolver.irregular as psi


ROOT = Path(__file__).resolve().parents[1]
LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
SHAPES_PATH = ROOT / "data" / "shapes.json"
CHECKER_PATH = ROOT / "tools" / "official-checker" / "check.py"
EXPECTED_SHA256 = (
    "e34c8b7dff726a360dcdfd00ccb5c77a174e1235d0f8cc2cd1126dc3d6aa0e11"
)
# Cavity-heavy letters discussed in the project. The exact boundary letters
# are added automatically from the seed layout.
CAVITY_LETTERS = set("CGUEFWH")


@dataclass(frozen=True)
class SeedPlacement:
    letter: str
    angle_centi: int
    x_centi: int
    y_centi: int


def signed_area2(points: list[tuple[float, float]]) -> float:
    return sum(
        points[i][0] * points[(i + 1) % len(points)][1]
        - points[(i + 1) % len(points)][0] * points[i][1]
        for i in range(len(points))
    )


def normalize_polygon(points: list[tuple[float, float]]) -> list[tuple[float, float]]:
    # Remove consecutive duplicate vertices, which can arise after the
    # official 0.01-px quantization.
    clean: list[tuple[float, float]] = []
    for p in points:
        if not clean or p != clean[-1]:
            clean.append(p)
    if len(clean) > 1 and clean[0] == clean[-1]:
        clean.pop()
    if len(clean) < 3:
        raise ValueError("Polygon has fewer than three distinct consecutive vertices")
    area2 = signed_area2(clean)
    if abs(area2) < 1e-12:
        raise ValueError("Degenerate polygon")
    if area2 < 0:
        clean.reverse()
    return clean


def build_polygon(points: list[tuple[float, float]]):
    return psi.build_shape(normalize_polygon(points))


def load_shapes() -> dict:
    raw = SHAPES_PATH.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != EXPECTED_SHA256:
        raise RuntimeError(f"Unexpected shapes.json SHA-256: {digest}")
    return json.loads(raw)


def parse_seed_csv(path: Path) -> dict[str, SeedPlacement]:
    placements: dict[str, SeedPlacement] = {}
    with path.open("r", newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(line for line in f if line.strip() and not line.lstrip().startswith("#"))
        if reader.fieldnames is None or [x.strip().lower() for x in reader.fieldnames] != ["char", "deg", "x", "y"]:
            raise ValueError('Seed CSV header must be "char,deg,x,y"')
        for row in reader:
            ch = row["char"].strip().upper()
            if ch not in LETTERS or ch in placements:
                raise ValueError(f"Invalid or duplicate letter: {ch!r}")
            values = [row[k].strip() for k in ("deg", "x", "y")]
            if not all(re.fullmatch(r"[+-]?[0-9]+(?:\.[0-9]{1,2})?", v) for v in values):
                raise ValueError(f"Expected at most two decimal places: {row}")
            angle, x, y = (int(round(float(v) * 100)) for v in values)
            if not 0 <= angle < 36000:
                raise ValueError(f"Angle out of range for {ch}: {angle / 100}")
            placements[ch] = SeedPlacement(ch, angle, x, y)
    if set(placements) != set(LETTERS):
        missing = "".join(ch for ch in LETTERS if ch not in placements)
        raise ValueError(f"Seed CSV must contain every letter exactly once; missing: {missing}")
    return placements


def official_turn(ring: list[list[int]], angle_centi: int) -> list[tuple[int, int]]:
    # Exact transform used by the official checker. Return (X, Y-down) in
    # hundredths of a pixel.
    angle = angle_centi / 100 * math.pi / 180
    c = math.floor(math.cos(angle) * 2**20 + 0.5)
    s = math.floor(math.sin(angle) * 2**20 + 0.5)
    return [
        (
            (100 * (c * u - s * v) + 2**27) >> 28,
            (100 * (-s * u - c * v) + 2**27) >> 28,
        )
        for u, v in ring
    ]


def rotated_seed_ring(shapes: dict, placement: SeedPlacement) -> list[tuple[float, float]]:
    turned = official_turn(shapes[placement.letter][0], placement.angle_centi)
    # PackingSolver uses y-up coordinates; the checker uses y-down.
    return [(x / 100.0, -y / 100.0) for x, y in turned]


def original_ring(shapes: dict, ch: str, quarter_turns: int) -> list[tuple[float, float]]:
    points = [(u / 256.0, v / 256.0) for u, v in shapes[ch][0]]
    # Rotate the local reference frame by an exact multiple of 90 degrees.
    # This does not change the set of allowed orientations, but changes the
    # solver's starting frame. The final angle is adjusted on export.
    for _ in range(quarter_turns):
        points = [(-y, x) for x, y in points]
    return normalize_polygon(points)


def seed_geometry(
    shapes: dict,
    placements: dict[str, SeedPlacement],
) -> tuple[dict[str, list[tuple[int, int]]], int, int, set[str]]:
    turned: dict[str, list[tuple[int, int]]] = {}
    global_min_x = math.inf
    global_min_y = math.inf
    global_max_x = -math.inf
    global_max_y = -math.inf
    boxes: dict[str, tuple[int, int, int, int]] = {}

    for ch in LETTERS:
        p = placements[ch]
        pts = official_turn(shapes[ch][0], p.angle_centi)
        turned[ch] = pts
        xs = [x + p.x_centi for x, _ in pts]
        ys = [y + p.y_centi for _, y in pts]
        box = (min(xs), min(ys), max(xs), max(ys))
        boxes[ch] = box
        global_min_x = min(global_min_x, box[0])
        global_min_y = min(global_min_y, box[1])
        global_max_x = max(global_max_x, box[2])
        global_max_y = max(global_max_y, box[3])

    # The official checker exports a normalized CSV, so both minima should
    # be zero. Keep the general offsets for robustness.
    boundary = {
        ch for ch, (x0, y0, x1, y1) in boxes.items()
        if x0 == global_min_x or x1 == global_max_x
        or y0 == global_min_y or y1 == global_max_y
    }
    # This workflow expects the normalized CSV written by the official
    # checker, whose global top-left bounding-box corner is (0, 0).
    if global_min_x != 0 or global_min_y != 0:
        raise ValueError(
            "Seed CSV is not normalized. Generate it with official check.py --csv."
        )
    width = int(global_max_x - global_min_x)
    height = int(global_max_y - global_min_y)
    return turned, width, height, boundary


def build_seeded_instance(
    shapes: dict,
    placements: dict[str, SeedPlacement],
    free_letters: set[str],
    rng: random.Random,
    width_centi: int,
    height_centi: int,
    work_dir: Path,
    run_number: int,
):
    # Vary item-type insertion order. Fixed-item item_type_id values are
    # remapped through letter_to_id below.
    order = list(LETTERS)
    rng.shuffle(order)

    quarter_turns = {
        ch: (rng.randrange(4) if ch in free_letters else 0)
        for ch in LETTERS
    }

    builder = psi.InstanceBuilder()
    builder.set_objective(psi.Objective.OpenDimensionXY)
    builder.set_open_dimension_xy_aspect_ratio(1.0)
    # Existing seed contacts are legal, so do not impose positive clearance
    # between the already-fixed seed items.
    builder.set_item_item_minimum_spacing(0.0)
    builder.add_bin_type(psi.build_rectangle(0, 300, 0, 300))

    letter_to_id: dict[str, int] = {}

    for ch in order:
        if ch in free_letters:
            points = original_ring(shapes, ch, quarter_turns[ch])
            rotations = [(0, 360, False)]
        else:
            points = rotated_seed_ring(shapes, placements[ch])
            rotations = [(0, 0, False)]

        letter_to_id[ch] = builder.add_item_type(
            build_polygon(points),
            allowed_rotations=rotations,
            copies=1,
        )

    # The Python binding deliberately does not expose add_fixed_item(), but
    # InstanceBuilder.read() does accept the documented fixed_items JSON
    # representation. Write a normal instance and insert that field.
    base_instance = builder.build()
    instance_path = work_dir / f"run-{run_number:03d}-instance.json"
    base_instance.write(str(instance_path))

    data = json.loads(instance_path.read_text(encoding="utf-8"))
    if not data.get("bin_types"):
        raise RuntimeError("PackingSolver instance JSON has no bin_types")

    fixed_items = []
    for ch in LETTERS:
        if ch in free_letters:
            continue
        p = placements[ch]
        fixed_items.append({
            "item_type_id": letter_to_id[ch],
            "bl_corner": {
                "x": p.x_centi / 100.0,
                "y": (height_centi - p.y_centi) / 100.0,
            },
            "angle": 0.0,
            "mirror": False,
        })

    data["bin_types"][0]["fixed_items"] = fixed_items
    instance_path.write_text(json.dumps(data, indent=2), encoding="utf-8")

    seeded_builder = psi.InstanceBuilder()
    seeded_builder.read(str(instance_path))
    instance = seeded_builder.build()

    if instance.number_of_fixed_items() != len(fixed_items):
        raise RuntimeError(
            f"Expected {len(fixed_items)} fixed items, "
            f"got {instance.number_of_fixed_items()}"
        )
    if instance.number_of_items() != len(LETTERS):
        raise RuntimeError(f"Expected 26 items, got {instance.number_of_items()}")

    return instance, letter_to_id, quarter_turns, order


def write_candidate_csv(
    path: Path,
    solution,
    id_to_letter: dict[int, str],
    free_letters: set[str],
    placements: dict[str, SeedPlacement],
    quarter_turns: dict[str, int],
    height_centi: int,
) -> None:
    rows = []
    for item in solution.bin(0).items:
        ch = id_to_letter[item.item_type_id]
        if ch in free_letters:
            angle = (float(item.angle) + 90.0 * quarter_turns[ch]) % 360.0
        else:
            # Fixed item geometry was pre-rotated with the exact official
            # quantized transform. Restore its original official angle.
            angle = placements[ch].angle_centi / 100.0

        x = float(item.bl_corner.x)
        y = height_centi / 100.0 - float(item.bl_corner.y)
        rows.append((ch, angle, x, y))

    if {row[0] for row in rows} != set(LETTERS) or len(rows) != 26:
        raise RuntimeError("Solver output does not contain each letter exactly once")

    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["char", "deg", "x", "y"])
        for ch, angle, x, y in sorted(rows):
            angle = round(angle % 360.0, 2)
            if angle >= 360.0:
                angle = 0.0
            writer.writerow([ch, f"{angle:.2f}", f"{x:.2f}", f"{y:.2f}"])


def official_check(csv_path: Path, png_path: Path) -> tuple[bool, float | None, str]:
    command = [sys.executable, str(CHECKER_PATH), str(csv_path), "--png", str(png_path)]
    result = subprocess.run(command, text=True, capture_output=True)
    output = (result.stdout + result.stderr).strip()
    if result.returncode != 0:
        return False, None, output
    match = re.search(r"score:\s*([0-9]+(?:\.[0-9]+)?)\s*px", output)
    if not match:
        return False, None, "Checker succeeded but score could not be parsed:\n" + output
    return True, float(match.group(1)), output


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Large-neighborhood repacking seeded from an official layout CSV."
    )
    parser.add_argument("--seed-csv", type=Path, required=True)
    parser.add_argument("--runs", type=int, default=8)
    parser.add_argument("--time-limit", type=float, default=30.0)
    parser.add_argument("--free-extra", type=int, default=0,
                        help="Additional random interior letters to free per run.")
    parser.add_argument("--seed", type=int, default=20261218)
    parser.add_argument("--output-dir", type=Path, default=Path("results/lns"))
    args = parser.parse_args()

    if args.runs <= 0 or args.time_limit <= 0 or args.free_extra < 0:
        parser.error("Invalid runs, time limit, or free-extra")
    if not SHAPES_PATH.is_file() or not CHECKER_PATH.is_file():
        parser.error("Missing data/shapes.json or tools/official-checker/check.py")

    placements = parse_seed_csv(args.seed_csv)
    shapes = load_shapes()
    _, width_centi, height_centi, boundary_letters = seed_geometry(shapes, placements)

    always_free = boundary_letters | CAVITY_LETTERS
    candidates_for_extra = sorted(set(LETTERS) - always_free)
    if args.free_extra > len(candidates_for_extra):
        parser.error(f"free-extra must be <= {len(candidates_for_extra)}")

    output_dir = ROOT / args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    summary_path = output_dir / "summary.csv"

    print(f"Seed layout: {args.seed_csv}")
    print(f"Seed extent: {width_centi / 100:.2f} x {height_centi / 100:.2f} px")
    print(f"Boundary letters: {''.join(sorted(boundary_letters))}")
    print(f"Always free: {''.join(sorted(always_free))}")
    print(f"Runs: {args.runs}; time/run: {args.time_limit:g}s; extra free: {args.free_extra}")
    print()

    # Verify and retain the seed layout as the initial incumbent. A trial
    # only replaces it when the official checker reports a strictly better score.
    seed_png = output_dir / "seed.png"
    seed_valid, seed_score, seed_check = official_check(args.seed_csv, seed_png)
    if not seed_valid or seed_score is None:
        raise RuntimeError("Seed CSV is not valid according to the official checker:\n" + seed_check)
    seed_csv_copy = output_dir / "seed.csv"
    shutil.copy2(args.seed_csv, seed_csv_copy)
    (output_dir / "seed.check.txt").write_text(seed_check + "\n", encoding="utf-8")
    shutil.copy2(seed_csv_copy, output_dir / "best.csv")
    shutil.copy2(seed_png, output_dir / "best.png")
    best_score = seed_score
    best_run: int | None = 0

    with summary_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "run", "official_score", "solver_score", "free_letters",
            "fixed_letters", "python_seed", "valid",
        ])
        writer.writerow([0, f"{seed_score:.2f}", "", "", "", "", True])
        f.flush()

        print(f"Seed official score: {seed_score:.2f} px")

        for run_number in range(1, args.runs + 1):
            run_seed = args.seed + run_number * 104729
            rng = random.Random(run_seed)
            free_letters = set(always_free)
            if args.free_extra:
                free_letters.update(rng.sample(candidates_for_extra, args.free_extra))

            run_id = f"run-{run_number:03d}"
            instance, letter_to_id, quarter_turns, order = build_seeded_instance(
                shapes,
                placements,
                free_letters,
                rng,
                width_centi,
                height_centi,
                output_dir,
                run_number,
            )

            parameters = psi.OptimizeParameters()
            parameters.time_limit = args.time_limit
            parameters.verbosity_level = 0
            parameters.messages_to_stdout = False
            output = psi.optimize(instance, parameters)
            solution = output.solution

            solver_width = solution.x_max() - solution.x_min()
            solver_height = solution.y_max() - solution.y_min()
            solver_score = max(solver_width, solver_height)

            if not solution.feasible() or not solution.full():
                print(f"[{run_number:03d}/{args.runs:03d}] incomplete solution")
                writer.writerow([
                    run_number, "", f"{solver_score:.6f}",
                    "".join(sorted(free_letters)),
                    "".join(ch for ch in LETTERS if ch not in free_letters),
                    run_seed, False,
                ])
                f.flush()
                continue

            id_to_letter = {item_type_id: ch for ch, item_type_id in letter_to_id.items()}
            candidate_csv = output_dir / f"{run_id}.csv"
            candidate_png = output_dir / f"{run_id}.png"
            candidate_json = output_dir / f"{run_id}.json"
            candidate_svg = output_dir / f"{run_id}.svg"
            candidate_meta = output_dir / f"{run_id}.meta.json"

            solution.write(str(candidate_json))
            solution.write_svg(str(candidate_svg), 0)
            write_candidate_csv(
                candidate_csv,
                solution,
                id_to_letter,
                free_letters,
                placements,
                quarter_turns,
                height_centi,
            )

            valid, official_score, check_output = official_check(candidate_csv, candidate_png)
            (output_dir / f"{run_id}.check.txt").write_text(check_output + "\n", encoding="utf-8")

            meta = {
                "run": run_number,
                "python_seed": run_seed,
                "free_letters": "".join(sorted(free_letters)),
                "fixed_letters": "".join(ch for ch in LETTERS if ch not in free_letters),
                "item_order": order,
                "quarter_turns": quarter_turns,
                "solver_score": solver_score,
                "official_score": official_score,
                "valid": valid,
            }
            candidate_meta.write_text(json.dumps(meta, indent=2), encoding="utf-8")

            writer.writerow([
                run_number,
                f"{official_score:.2f}" if official_score is not None else "",
                f"{solver_score:.6f}",
                "".join(sorted(free_letters)),
                "".join(ch for ch in LETTERS if ch not in free_letters),
                run_seed,
                valid,
            ])
            f.flush()

            marker = ""
            if valid and official_score is not None and official_score < best_score:
                best_score = official_score
                best_run = run_number
                marker = " BEST"
                for src, dst in [
                    (candidate_csv, output_dir / "best.csv"),
                    (candidate_png, output_dir / "best.png"),
                    (candidate_json, output_dir / "best.json"),
                    (candidate_svg, output_dir / "best.svg"),
                    (candidate_meta, output_dir / "best.meta.json"),
                ]:
                    shutil.copy2(src, dst)

            if valid:
                print(
                    f"[{run_number:03d}/{args.runs:03d}] "
                    f"official {official_score:.2f} px; "
                    f"solver {solver_score:.3f}; "
                    f"free={''.join(sorted(free_letters))}{marker}"
                )
            else:
                first_line = check_output.splitlines()[0] if check_output else "INVALID"
                print(
                    f"[{run_number:03d}/{args.runs:03d}] INVALID; "
                    f"solver {solver_score:.3f}; {first_line}"
                )

    print()
    print(f"Best official score: {best_score:.2f} px" if best_run else "No officially valid candidate found.")
    print(f"Best run: {'seed (run 0)' if best_run == 0 else best_run}")
    print(f"Results: {output_dir}")


if __name__ == "__main__":
    main()
