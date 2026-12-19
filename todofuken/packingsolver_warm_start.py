from __future__ import annotations

import argparse
import csv
import io
import json
import math
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

import metric
import packingsolver.irregular as psi


def polygon_centroid(points: list[list[int]]) -> tuple[float, float]:
    twice_area = 0.0
    cx = 0.0
    cy = 0.0
    for i, (x1, y1) in enumerate(points):
        x2, y2 = points[(i + 1) % len(points)]
        cross = x1 * y2 - x2 * y1
        twice_area += cross
        cx += (x1 + x2) * cross
        cy += (y1 + y2) * cross
    if twice_area <= 0:
        raise ValueError("ポリゴンの向きまたは面積が不正です。")
    return (
        cx / (3.0 * twice_area * 256.0),
        cy / (3.0 * twice_area * 256.0),
    )


def build_instance(
    names: list[str],
    shapes: dict[str, list[list[list[int]]]],
    side: float,
    spacing: float,
):
    builder = psi.InstanceBuilder()
    builder.set_objective(psi.Objective.Feasibility)
    builder.set_item_item_minimum_spacing(spacing)
    builder.add_bin_type(
        psi.build_rectangle(0.0, side, 0.0, side),
        copies=1,
    )

    centroids: dict[str, tuple[float, float]] = {}
    for name in names:
        rings = shapes[name]
        if len(rings) != 1:
            raise RuntimeError(f"{name}: 穴または複数リングには未対応です。")
        ring = rings[0]
        cx, cy = polygon_centroid(ring)
        centroids[name] = (cx, cy)
        vertices = [(x / 256.0 - cx, y / 256.0 - cy) for x, y in ring]
        builder.add_item_type(
            psi.build_shape(vertices),
            allowed_rotations=[(0.0, 360.0, False)],
            copies=1,
        )
    return builder.build(), centroids


def make_seed_certificate(
    seed_path: Path,
    names: list[str],
    shapes: dict[str, list[list[list[int]]]],
    centroids: dict[str, tuple[float, float]],
) -> tuple[dict, tuple[float, float]]:
    """Convert the official CSV placement to PackingSolver coordinates.

    A single global translation moves the entire seed into the solver's
    positive-y, lower-left coordinate frame. This does not alter the packing.
    """
    seed_rows = metric.read_csv(str(seed_path))
    if len(seed_rows) != 47:
        raise RuntimeError(f"seed.csv の行数が47ではありません: {len(seed_rows)}")

    transforms: dict[str, tuple[float, float, float]] = {}
    min_x = math.inf
    min_y = math.inf
    max_x = -math.inf
    max_y = -math.inf

    for name, angle_hundredths, x_hundredths, y_hundredths in seed_rows:
        cx, cy = centroids[name]
        angle = angle_hundredths / 100.0
        theta = math.radians(angle)
        c = math.cos(theta)
        s = math.sin(theta)

        # Inverse of packingsolver_run.py's PackingSolver -> official CSV map.
        tx = x_hundredths / 100.0 + cx * c - cy * s
        ty = -y_hundredths / 100.0 + cx * s + cy * c
        transforms[name] = (tx, ty, angle)

        ring = shapes[name][0]
        for x, y in ring:
            vx = x / 256.0 - cx
            vy = y / 256.0 - cy
            px = tx + c * vx - s * vy
            py = ty + s * vx + c * vy
            min_x = min(min_x, px)
            min_y = min(min_y, py)
            max_x = max(max_x, px)
            max_y = max(max_y, py)

    if not all(math.isfinite(v) for v in (min_x, min_y, max_x, max_y)):
        raise RuntimeError("seed.csv から有効な初期配置を作れませんでした。")

    shift_x = -min_x
    shift_y = -min_y
    items = []
    for item_id, name in enumerate(names):
        tx, ty, angle = transforms[name]
        items.append({
            "id": item_id,
            "x": tx + shift_x,
            "y": ty + shift_y,
            "angle": angle,
            "mirror": False,
        })

    certificate = {
        "bins": [{
            "id": 0,
            "copies": 1,
            "items": items,
        }]
    }
    return certificate, (max_x - min_x, max_y - min_y)


def read_certificate(instance, certificate: dict):
    stream = io.StringIO(json.dumps(certificate, separators=(",", ":")))
    return psi.Solution.read(instance, stream)


def solution_to_rows(solution, names, centroids):
    if solution.number_of_different_bins() != 1:
        raise RuntimeError("解が単一の正方形容器ではありません。")
    items = list(solution.bin(0).items)
    rows = []
    seen: set[str] = set()
    for item in items:
        item_id = int(item.item_type_id)
        name = names[item_id]
        if name in seen:
            raise RuntimeError(f"{name} が重複しています。")
        seen.add(name)
        if item.mirror:
            raise RuntimeError(f"{name} が鏡映されています。")

        cx, cy = centroids[name]
        theta = math.radians(float(item.angle))
        c = math.cos(theta)
        s = math.sin(theta)
        tx = float(item.bl_corner.x)
        ty = float(item.bl_corner.y)

        # Same coordinate map as packingsolver_run.py.
        x_csv = tx - (cx * c - cy * s)
        y_csv = -ty + cx * s + cy * c
        rows.append((name, x_csv, y_csv, float(item.angle) % 360.0))

    if seen != set(metric.NAMES):
        missing = sorted(set(metric.NAMES) - seen)
        raise RuntimeError(f"配置された都道府県が47個ではありません。欠落: {missing}")
    return rows


def write_raw_csv(path: Path, rows) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["id", "x", "y", "deg"])
        for name, x, y, angle in rows:
            writer.writerow([name, f"{x:.2f}", f"{y:.2f}", f"{angle:.2f}"])


def main() -> None:
    parser = argparse.ArgumentParser(
        description="世界記録 seed.csv を初期解として PackingSolver local_search を実行する。"
    )
    parser.add_argument("--start-size", type=float, default=698.24,
                        help="最初の正方形容器の一辺 (km)。")
    parser.add_argument("--step", type=float, default=0.01,
                        help="成功するたびに縮める一辺の長さ (km)。")
    parser.add_argument("--max-levels", type=int, default=10,
                        help="試す容器サイズの最大数。")
    parser.add_argument("--seconds", type=float, default=180.0,
                        help="各 restart の制限時間 (秒)。")
    parser.add_argument("--restarts", type=int, default=3,
                        help="各サイズで失敗した場合の乱数 seed の変更回数。")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--spacing", type=float, default=0.0,
                        help="アイテム間隔 (km)。公式判定は最後に metric.py で行う。")
    parser.add_argument("--max-failed", type=int, default=-1,
                        help="失敗分離の上限。-1 は時間制限まで継続。")
    parser.add_argument("--initial-strikes", type=int, default=10)
    parser.add_argument("--initial-iterations", type=int, default=-1)
    parser.add_argument("--verbosity", type=int, default=1)
    parser.add_argument(
        "--output-dir",
        default="todofuken/results/world-record-warm-start",
    )
    args = parser.parse_args()

    if args.start_size <= 0 or args.step <= 0:
        parser.error("--start-size と --step は正である必要があります。")
    if args.max_levels < 1 or args.restarts < 1 or args.seconds <= 0:
        parser.error("--max-levels, --restarts, --seconds の値が不正です。")

    output_dir = Path(args.output_dir)
    if not output_dir.is_absolute():
        output_dir = ROOT / output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    shapes = metric.load_shapes()
    names = list(metric.NAMES)
    if len(names) != 47 or set(names) != set(shapes):
        raise RuntimeError("都道府県名と shapes.json の内容が一致しません。")

    seed_path = HERE / "results" / "world-record" / "seed.csv"
    seed_layout = metric.read_csv(str(seed_path))
    seed_score = metric.judge(seed_layout, shapes)[0] / 100.0
    print(f"World record seed: {seed_score:.2f} km")
    print(f"Initial bin side : {args.start_size:.2f} km")
    print("seed.csv は読み取り専用です。")

    # Build once at the first side to obtain the item centroids.
    first_instance, centroids = build_instance(
        names, shapes, args.start_size, args.spacing
    )
    seed_certificate, seed_extent = make_seed_certificate(
        seed_path, names, shapes, centroids
    )
    print(
        "Seed extent in solver coordinates: "
        f"{seed_extent[0]:.6f} x {seed_extent[1]:.6f} km"
    )

    best_certificate = seed_certificate
    best_official_score = seed_score
    best_official_csv = output_dir / "best.csv"
    best_official_png = output_dir / "best.png"
    metric.report(
        seed_layout,
        shapes,
        png=str(best_official_png),
        out=str(best_official_csv),
    )
    print(f"Initial official best: {best_official_score:.2f} km")
    first_instance.write(str(output_dir / "instance-first-size.json"))

    for level in range(args.max_levels):
        side = args.start_size - level * args.step
        level_dir = output_dir / f"level-{level:02d}-{side:.2f}"
        level_dir.mkdir(parents=True, exist_ok=True)
        if level == 0:
            instance = first_instance
        else:
            instance, _ = build_instance(names, shapes, side, args.spacing)
            instance.write(str(level_dir / "instance.json"))

        print()
        print(f"=== Level {level + 1}/{args.max_levels}: bin {side:.2f} km ===")
        level_start_certificate = best_certificate
        level_best_certificate = None
        level_best_key = None

        # Every restart starts from the same layout. This makes the random
        # seeds independent trials instead of a serial chain of perturbations.
        for restart in range(args.restarts):
            trial_seed = args.seed + level * 1009 + restart
            restart_dir = level_dir / f"restart-{restart:02d}-seed-{trial_seed}"
            restart_dir.mkdir(parents=True, exist_ok=True)
            initial_solution = read_certificate(instance, level_start_certificate)
            print(
                f"restart {restart + 1}/{args.restarts}, "
                f"seed={trial_seed}, time_limit={args.seconds:.0f}s"
            )

            result = psi.local_search_with_initial_solution(
                instance,
                initial_solution,
                time_limit=args.seconds,
                seed=trial_seed,
                maximum_number_of_failed_separations=args.max_failed,
                initial_separation_maximum_number_of_iterations_without_improvement=args.initial_iterations,
                initial_separation_maximum_number_of_strikes=args.initial_strikes,
                verbosity_level=args.verbosity,
                messages_to_stdout=True,
            )
            solution = result.solution
            print(f"local_search time: {result.time:.3f}s")

            if (
                not solution.feasible()
                or not solution.full()
                or solution.number_of_items() != 47
                or solution.number_of_different_bins() != 1
            ):
                print("この restart では47県すべての実行可能解を得られませんでした。")
                continue

            rows = solution_to_rows(solution, names, centroids)
            raw_csv = restart_dir / "candidate-raw.csv"
            write_raw_csv(raw_csv, rows)

            # The solver's bounding box is a useful fallback ranking when
            # the official 0.01-grid validator rejects a rounded candidate.
            solver_span = max(
                float(solution.x_max() - solution.x_min()),
                float(solution.y_max() - solution.y_min()),
            )
            official_valid = False
            try:
                score, fill = metric.score(rows, shapes)
            except metric.Invalid as exc:
                print(f"公式 metric: INVALID: {exc}")
                print(f"候補 CSV: {raw_csv}")
            else:
                official_valid = True
                normalized_csv = restart_dir / "candidate.csv"
                normalized_png = restart_dir / "candidate.png"
                metric.report(
                    metric.as_layout(rows),
                    shapes,
                    png=str(normalized_png),
                    out=str(normalized_csv),
                )
                print(f"PackingSolver side: {side:.2f} km")
                print(f"Official score    : {score:.2f} km")
                print(f"Fill rate         : {fill:.2f}%")
                if score < best_official_score:
                    best_official_score = score
                    shutil.copy2(normalized_csv, best_official_csv)
                    shutil.copy2(normalized_png, best_official_png)
                    print(f"NEW BEST official candidate: {score:.2f} km")

            # Prefer the smallest geometric extent for the next level; on an
            # exact tie, prefer a candidate accepted by the official metric.
            trial_key = (solver_span, 0 if official_valid else 1)
            if level_best_key is None or trial_key < level_best_key:
                level_best_key = trial_key
                level_best_certificate = solution.to_json()
                solution.write(str(restart_dir / "solution.json"))

        if level_best_certificate is None:
            print(
                f"{side:.2f} km では実行可能解を得られませんでした。"
                "これより小さいサイズの探索はここで止めます。"
            )
            break

        best_certificate = level_best_certificate
        print(
            "次のサイズに渡す配置: "
            f"span={level_best_key[0]:.6f} km, "
            f"official_valid={level_best_key[1] == 0}"
        )

    print()
    if math.isfinite(best_official_score):
        print(f"Best official score: {best_official_score:.2f} km")
        print(f"Best CSV            : {best_official_csv}")
        print(f"Best PNG            : {best_official_png}")
        if best_official_score < seed_score:
            print("世界記録 seed.csv を上回る候補が得られました。")
        else:
            print("公式判定で世界記録 seed.csv を上回る候補はまだ得られていません。")
    else:
        print("公式 metric で VALID となる候補は得られませんでした。")
    print(f"All trial data: {output_dir}")


if __name__ == "__main__":
    main()
