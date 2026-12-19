from __future__ import annotations

import argparse
import csv
import math
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

sys.path.insert(0, str(HERE))

import metric
import packingsolver.irregular as psi


def polygon_centroid(points: list[list[int]]) -> tuple[float, float]:
    """整数座標のリングから面積重心をkm単位で計算する。"""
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


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--seconds", type=float, default=600)
    parser.add_argument("--spacing", type=float, default=0.20)
    parser.add_argument("--bin-size", type=float, default=1200.0)
    parser.add_argument("--order-seed", type=int, default=1)
    parser.add_argument(
        "--output-dir",
        default="todofuken/results/packingsolver/run-001",
    )
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    if not output_dir.is_absolute():
        output_dir = ROOT / output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    shapes = metric.load_shapes()
    names = list(metric.NAMES)

    if len(names) != 47 or set(names) != set(shapes):
        raise RuntimeError("都道府県名と shapes.json の内容が一致しません。")

    # 追加順序を変えた複数試行を可能にする。
    random.Random(args.order_seed).shuffle(names)

    builder = psi.InstanceBuilder()
    builder.set_objective(psi.Objective.OpenDimensionXY)
    builder.set_open_dimension_xy_aspect_ratio(1.0)
    builder.set_item_item_minimum_spacing(args.spacing)

    # 十分に大きな正方形を上限容器として与える。
    builder.add_bin_type(
        psi.build_rectangle(0.0, args.bin_size, 0.0, args.bin_size),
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

        # shapes.json の座標は 1/256 km 単位なのでkmへ変換し、重心を原点に移す。
        vertices = [
            (x / 256.0 - cx, y / 256.0 - cy)
            for x, y in ring
        ]

        builder.add_item_type(
            psi.build_shape(vertices),
            allowed_rotations=[(0.0, 360.0, False)],
            copies=1,
        )

    instance = builder.build()
    instance.write(str(output_dir / "instance.json"))

    parameters = psi.OptimizeParameters()
    parameters.time_limit = args.seconds
    parameters.verbosity_level = 1
    parameters.messages_to_stdout = True
    parameters.optimization_mode = psi.OptimizationMode.Anytime

    parameters.use_tree_search = False
    parameters.use_column_generation = False
    parameters.use_sequential_value_correction = False
    parameters.use_local_search_direct_trigonometry = True

    print(f"PackingSolver開始: {len(names)} shapes")
    print(f"time limit: {args.seconds:.0f} seconds")
    print(f"item spacing: {args.spacing:.3f} km")
    print(f"item order seed: {args.order_seed}")

    output = psi.optimize(instance, parameters)
    solution = output.solution
    solution.write(str(output_dir / "solution.json"))

    if not solution.feasible():
        raise RuntimeError("PackingSolverが実行可能解を返しませんでした。")

    if not solution.full() or solution.number_of_items() != 47:
        raise RuntimeError(
            f"47個すべて配置できていません: {solution.number_of_items()} items"
        )

    if solution.number_of_different_bins() != 1:
        raise RuntimeError("解が単一の正方形容器に収まっていません。")

    items = list(solution.bin(0).items)
    if len(items) != 47:
        raise RuntimeError(f"配置数が47ではありません: {len(items)}")

    rows = []
    used = set()

    for item in items:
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

        # PackingSolverのy上向き座標を、公式metricのy下向き座標へ変換。
        x_csv = tx - (cx * c - cy * s)
        y_csv = -ty + cx * s + cy * c
        angle_csv = float(item.angle) % 360.0

        rows.append((name, x_csv, y_csv, angle_csv))

    if used != set(metric.NAMES):
        raise RuntimeError("出力に欠落または未知の都道府県があります。")

    # まず未検証の候補CSVを保存する。
    csv_path = output_dir / "candidate.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["id", "x", "y", "deg"])
        for name, x, y, angle in rows:
            writer.writerow([
                name,
                f"{x:.2f}",
                f"{y:.2f}",
                f"{angle:.2f}",
            ])

    # metric.pyの公式判定は0.01 km・0.01度に丸めてから行う。
    try:
        score, fill = metric.score(rows, shapes)
    except metric.Invalid as exc:
        print(f"公式判定: INVALID: {exc}")
        print(f"未検証候補: {csv_path}")
        raise SystemExit(2) from exc

    # VALIDになった候補だけ、公式形式で正規化してPNGも生成する。
    layout = metric.as_layout(rows)
    metric.report(
        layout,
        shapes,
        png=str(output_dir / "candidate.png"),
        out=str(csv_path),
    )

    seed_path = HERE / "results" / "world-record" / "seed.csv"
    seed_layout = metric.read_csv(str(seed_path))
    seed_score = metric.judge(seed_layout, shapes)[0] / 100.0

    print()
    print(f"PackingSolver score : {score:.2f} km")
    print(f"World record seed   : {seed_score:.2f} km")
    print(f"Fill rate           : {fill:.2f}%")
    print(f"Candidate CSV       : {csv_path}")
    print(f"Candidate PNG       : {output_dir / 'candidate.png'}")

    if score < seed_score:
        print("NEW BEST: 世界記録seedを上回りました。")
    else:
        print("まだ世界記録seedは上回っていません。")


if __name__ == "__main__":
    main()