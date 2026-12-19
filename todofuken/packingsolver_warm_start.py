from __future__ import annotations

import argparse
import csv
import json
import math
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


def make_warm_start(
    seed_layout: list[tuple[str, int, int, int]],
    shapes: dict[str, list[list[list[int]]]],
    centroids: dict[str, tuple[float, float]],
) -> list[dict[str, float | int | bool]]:
    """公式CSVのy下向き座標をPackingSolverのy上向き座標に変換する。"""
    placements: dict[str, dict[str, float | int | bool]] = {}
    min_x = math.inf
    min_y = math.inf

    for name, angle_hundredths, x_hundredths, y_hundredths in seed_layout:
        angle = angle_hundredths / 100.0
        theta = math.radians(angle)
        c = math.cos(theta)
        s = math.sin(theta)
        cx, cy = centroids[name]

        # packingsolver_run.pyの出力変換を逆にする。
        tx = x_hundredths / 100.0 + cx * c - cy * s
        ty = -y_hundredths / 100.0 + cx * s + cy * c

        for ring in shapes[name]:
            for x, y in ring:
                vx = x / 256.0 - cx
                vy = y / 256.0 - cy
                px = tx + c * vx - s * vy
                py = ty + s * vx + c * vy
                min_x = min(min_x, px)
                min_y = min(min_y, py)

        placements[name] = {
            "x": tx,
            "y": ty,
            "angle": angle,
            "mirror": False,
        }

    # 1つの平行移動だけで、世界記録配置全体を容器の左下に合わせる。
    shift_x = -min_x
    shift_y = -min_y
    for placement in placements.values():
        placement["x"] = float(placement["x"]) + shift_x
        placement["y"] = float(placement["y"]) + shift_y

    if set(placements) != set(metric.NAMES):
        missing = sorted(set(metric.NAMES) - set(placements))
        extra = sorted(set(placements) - set(metric.NAMES))
        raise RuntimeError(f"seed.csvの都道府県が不正です。missing={missing}, extra={extra}")

    return [
        {
            "id": item_id,
            **placements[name],
        }
        for item_id, name in enumerate(metric.NAMES)
    ]


def build_instance(
    names: list[str],
    shapes: dict[str, list[list[list[int]]]],
    centroids: dict[str, tuple[float, float]],
    bin_size: float,
    spacing: float,
):
    builder = psi.InstanceBuilder()
    builder.set_objective(psi.Objective.Feasibility)
    builder.set_item_item_minimum_spacing(spacing)
    builder.add_bin_type(
        psi.build_rectangle(0.0, bin_size, 0.0, bin_size),
        copies=1,
    )

    for name in names:
        rings = shapes[name]
        if len(rings) != 1:
            raise RuntimeError(f"{name}: 穴または複数リングには未対応です。")

        cx, cy = centroids[name]
        vertices = [
            (x / 256.0 - cx, y / 256.0 - cy)
            for x, y in rings[0]
        ]
        builder.add_item_type(
            psi.build_shape(vertices),
            allowed_rotations=[(0.0, 360.0, False)],
            copies=1,
        )

    return builder.build()


def solution_to_rows(
    solution,
    names: list[str],
    centroids: dict[str, tuple[float, float]],
) -> list[tuple[str, float, float, float]]:
    if solution.number_of_different_bins() != 1:
        raise RuntimeError("解が単一の正方形容器に収まっていません。")

    rows = []
    used = set()
    for item in solution.bin(0).items:
        item_id = int(item.item_type_id)
        name = names[item_id]
        if name in used:
            raise RuntimeError(f"{name} が重複しています。")
        used.add(name)
        if item.mirror:
            raise RuntimeError(f"{name} が鏡映されています。")

        cx, cy = centroids[name]
        theta = math.radians(float(item.angle))
        c = math.cos(theta)
        s = math.sin(theta)
        tx = float(item.bl_corner.x)
        ty = float(item.bl_corner.y)

        # packingsolverのy上向き配置を公式metricのy下向きCSVへ戻す。
        x_csv = tx - (cx * c - cy * s)
        y_csv = -ty + cx * s + cy * c
        rows.append((name, x_csv, y_csv, float(item.angle) % 360.0))

    if used != set(metric.NAMES):
        raise RuntimeError("出力に欠落または未知の都道府県があります。")
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(
        description="世界記録seed.csvをPackingSolverの初期解として修復・改善する。"
    )
    parser.add_argument(
        "--seed-csv",
        default="todofuken/results/world-record/seed.csv",
    )
    parser.add_argument("--bin-size", type=float, default=None)
    parser.add_argument("--shrink-by", type=float, default=0.02)
    parser.add_argument("--seconds", type=float, default=300.0)
    parser.add_argument("--spacing", type=float, default=0.01)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--max-failed", type=int, default=100)
    parser.add_argument(
        "--output-dir",
        default="todofuken/results/packingsolver/warm-start-seed1",
    )
    args = parser.parse_args()

    if not hasattr(psi, "local_search_warm_start"):
        raise RuntimeError(
            "warm-start版PackingSolverが読み込まれていません。"
            "scripts/setup_packingsolver_warm_start.ps1 を先に実行してください。"
        )

    seed_path = Path(args.seed_csv)
    if not seed_path.is_absolute():
        seed_path = ROOT / seed_path
    if not seed_path.is_file():
        raise FileNotFoundError(f"世界記録seed.csvが見つかりません: {seed_path}")

    output_dir = Path(args.output_dir)
    if not output_dir.is_absolute():
        output_dir = ROOT / output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    if any(output_dir.iterdir()):
        raise FileExistsError(
            f"出力先に既存ファイルがあります。別の--output-dirを指定してください: {output_dir}"
        )

    shapes = metric.load_shapes()
    names = list(metric.NAMES)
    if len(names) != 47 or set(names) != set(shapes):
        raise RuntimeError("都道府県名とshapes.jsonの内容が一致しません。")

    centroids = {
        name: polygon_centroid(shapes[name][0])
        for name in names
    }

    seed_layout = metric.read_csv(str(seed_path))
    seed_score = metric.judge(seed_layout, shapes)[0] / 100.0
    bin_size = (
        args.bin_size
        if args.bin_size is not None
        else seed_score - args.shrink_by
    )
    if bin_size <= 0:
        raise ValueError("--bin-sizeが正でなければなりません。")

    initial_items = make_warm_start(seed_layout, shapes, centroids)
    instance = build_instance(
        names,
        shapes,
        centroids,
        bin_size,
        args.spacing,
    )
    instance.write(str(output_dir / "instance.json"))

    initial_certificate = {
        "bins": [{
            "id": 0,
            "copies": 1,
            "items": initial_items,
        }]
    }
    initial_path = output_dir / "initial_solution.json"
    with initial_path.open("w", encoding="utf-8") as f:
        json.dump(initial_certificate, f, ensure_ascii=False)

    initial_solution = psi.Solution.read(instance, str(initial_path))

    print("世界記録seedを初期解として局所探索します。")
    print(f"seed score : {seed_score:.2f} km")
    print(f"target     : {bin_size:.2f} km x {bin_size:.2f} km")
    print(f"spacing    : {args.spacing:.3f} km")
    print(f"time limit : {args.seconds:.0f} s")
    print(f"random seed: {args.seed}")
    print("objective  : Feasibility (warm start is passed directly)")

    output = psi.local_search_warm_start(
        instance,
        initial_solution,
        time_limit=args.seconds,
        seed=args.seed,
        maximum_number_of_failed_separations=args.max_failed,
    )
    solution = output.solution
    solution.write(str(output_dir / "solution.json"))

    print(f"elapsed    : {output.time:.2f} s")
    print(f"algorithm  : {output.solution_label or '(none)'}")
    print(f"items      : {solution.number_of_items()} / 47")

    if not solution.feasible() or not solution.full() or solution.number_of_items() != 47:
        print("実行可能解は見つかりませんでした。")
        print(f"ログと初期解: {output_dir}")
        return 2

    rows = solution_to_rows(solution, names, centroids)
    csv_path = output_dir / "candidate.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["id", "x", "y", "deg"])
        for name, x, y, angle in rows:
            writer.writerow([name, f"{x:.2f}", f"{y:.2f}", f"{angle:.2f}"])

    try:
        score, fill = metric.score(rows, shapes)
    except metric.Invalid as exc:
        print(f"公式判定: INVALID: {exc}")
        print(f"未検証候補: {csv_path}")
        return 3

    metric.report(
        metric.as_layout(rows),
        shapes,
        png=str(output_dir / "candidate.png"),
        out=str(csv_path),
    )

    print()
    print(f"Warm-start score : {score:.2f} km")
    print(f"World record    : {seed_score:.2f} km")
    print(f"Fill rate       : {fill:.2f}%")
    print(f"Candidate CSV   : {csv_path}")
    print(f"Candidate PNG   : {output_dir / 'candidate.png'}")
    if score < seed_score:
        print("NEW BEST: 世界記録seedを上回りました。")
    else:
        print("有効解ですが、入力seedよりは改善していません。")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
