#!/usr/bin/env python3
"""Feasibility-preserving local search for Alphabet Packing.

Unlike a conventional nesting solver, this starts from a valid official layout
and only applies small translations/rotations to one glyph or a tiny local
motif. Every move is checked against the official polygon-overlap predicate.
The incumbent is never overwritten by a worse layout.

Run from the project root:
    uv run python scripts/local_search.py
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import random
import re
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"


@dataclass(frozen=True)
class LayoutStats:
    width: int
    height: int
    score: int
    xmin: int
    ymin: int
    xmax: int
    ymax: int


@dataclass
class Geometry:
    rings: dict[str, list[list[tuple[int, int]]]]
    boxes: dict[str, tuple[int, int, int, int]]
    stats: LayoutStats


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Official-checker-safe local search")
    p.add_argument("--seed-csv", type=Path, default=Path("results/site-best.csv"))
    p.add_argument("--shapes", type=Path, default=Path("data/shapes.json"))
    p.add_argument("--checker", type=Path, default=Path("tools/official-checker/check.py"))
    p.add_argument("--output-dir", type=Path, default=Path("results/local-search"))
    p.add_argument("--anchors", default="UT", help="comma-separated motifs kept together, e.g. UT,GH")
    p.add_argument("--seconds", type=float, default=600.0, help="wall-clock budget; default 10 minutes")
    p.add_argument("--iterations", type=int, default=50000, help="maximum attempted moves")
    p.add_argument("--checkpoint-every", type=int, default=1000)
    p.add_argument("--restart-every", type=int, default=2500)
    p.add_argument("--seed", type=int, default=20261218)
    p.add_argument("--resume", action=argparse.BooleanOptionalAction, default=True)
    p.add_argument("--verbose-every", type=int, default=500)
    return p.parse_args()


def die(message: str) -> None:
    raise RuntimeError(message)


def parse_groups(spec: str) -> list[tuple[str, ...]]:
    groups: list[tuple[str, ...]] = []
    used: set[str] = set()
    for raw in spec.split(","):
        token = raw.strip().upper()
        if not token:
            continue
        if len(token) < 2 or len(set(token)) != len(token) or any(c not in LETTERS for c in token):
            die(f"invalid anchor group {raw!r}; use groups such as UT,GH")
        if used.intersection(token):
            die(f"anchor groups overlap: {raw!r}")
        used.update(token)
        groups.append(tuple(token))
    return groups


def read_layout(path: Path) -> dict[str, tuple[int, int, int]]:
    out: dict[str, tuple[int, int, int]] = {}
    with path.open(newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(line for line in f if line.strip() and not line.lstrip().startswith("#"))
        if reader.fieldnames is None or [x.strip().lower() for x in reader.fieldnames] != ["char", "deg", "x", "y"]:
            die(f"{path}: CSV header must be char,deg,x,y")
        for row in reader:
            ch = row["char"].strip().upper()
            if ch not in LETTERS or ch in out:
                die(f"{path}: invalid or duplicate letter {ch!r}")
            vals = [float(row[k]) for k in ("deg", "x", "y")]
            if not all(math.isfinite(v) for v in vals):
                die(f"{path}: non-finite value for {ch}")
            a, x, y = (int(round(v * 100)) for v in vals)
            if not 0 <= a < 36000:
                die(f"{path}: angle for {ch} is outside [0, 359.99]")
            out[ch] = (a, x, y)
    if set(out) != set(LETTERS):
        die(f"{path}: expected A-Z exactly once")
    return out


def write_layout(path: Path, layout: dict[str, tuple[int, int, int]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(("char", "deg", "x", "y"))
        for ch in LETTERS:
            a, x, y = layout[ch]
            w.writerow((ch, f"{a / 100:.2f}", f"{x / 100:.2f}", f"{y / 100:.2f}"))


def load_checker(path: Path) -> Any:
    spec = importlib.util.spec_from_file_location("alphabet_official_checker", path)
    if spec is None or spec.loader is None:
        die(f"cannot import checker: {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def run_official(checker: Path, source: Path, normalized: Path, png: Path | None = None) -> tuple[float, str, str]:
    cmd = [sys.executable, str(checker), str(source), "--csv", str(normalized)]
    if png is not None:
        cmd.extend(("--png", str(png)))
    proc = subprocess.run(cmd, capture_output=True, text=True)
    out = proc.stdout + proc.stderr
    if proc.returncode != 0 or "VALID" not in proc.stdout:
        reason = next((s for s in out.splitlines() if "INVALID" in s), out.strip())
        die(f"official checker rejected {source.name}: {reason}")
    m = re.search(r"score:\s*([0-9]+(?:\.[0-9]+)?)\s*px", proc.stdout)
    c = re.search(r"code:\s*(AP1\S+)", proc.stdout)
    if not m:
        die(f"could not parse official checker output:\n{out}")
    return float(m.group(1)), c.group(1) if c else "", proc.stdout


def build_geometry(checker: Any, shapes: dict[str, Any], layout: dict[str, tuple[int, int, int]]) -> Geometry:
    rings: dict[str, list[list[tuple[int, int]]]] = {}
    boxes: dict[str, tuple[int, int, int, int]] = {}
    allx: list[int] = []
    ally: list[int] = []
    for ch in LETTERS:
        a, x, y = layout[ch]
        rr = [[(u + x, v + y) for u, v in ring] for ring in checker.turned(shapes[ch], a)]
        bb = checker.box(rr)
        rings[ch], boxes[ch] = rr, bb
        allx.extend((bb[0], bb[2]))
        ally.extend((bb[1], bb[3]))
    xmin, ymin, xmax, ymax = min(allx), min(ally), max(allx), max(ally)
    stats = LayoutStats(xmax - xmin, ymax - ymin, max(xmax - xmin, ymax - ymin), xmin, ymin, xmax, ymax)
    return Geometry(rings, boxes, stats)


def boxes_might_overlap(a: tuple[int, int, int, int], b: tuple[int, int, int, int]) -> bool:
    return a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]


def valid_move(checker: Any, candidate: Geometry, old: Geometry, changed: tuple[str, ...]) -> bool:
    moving = set(changed)
    for i, ch in enumerate(changed):
        for other in LETTERS:
            if other == ch or (other in moving and other < ch):
                continue
            if boxes_might_overlap(candidate.boxes[ch], candidate.boxes[other]):
                if checker.overlap(candidate.rings[ch], candidate.rings[other]):
                    return False
    return True


def energy(stats: LayoutStats) -> float:
    w, h = stats.width / 100.0, stats.height / 100.0
    # The official objective is max(w,h). The small secondary terms encourage
    # improvements in the non-limiting dimension without overriding that goal.
    return max(w, h) + 0.018 * (w + h) + 0.006 * abs(w - h)


def make_contact_groups(boxes: dict[str, tuple[int, int, int, int]], anchors: list[tuple[str, ...]]) -> list[tuple[str, ...]]:
    pairs: list[tuple[str, str]] = []
    for i, a in enumerate(LETTERS):
        for b in LETTERS[i + 1:]:
            aa, bb = boxes[a], boxes[b]
            dx = max(0, aa[0] - bb[2], bb[0] - aa[2])
            dy = max(0, aa[1] - bb[3], bb[1] - aa[3])
            if dx * dx + dy * dy <= 150 * 150:  # at most 1.5 px AABB gap
                pairs.append((a, b))
    groups: set[tuple[str, ...]] = set(tuple(g) for g in anchors)
    adjacency: dict[str, set[str]] = {c: set() for c in LETTERS}
    for a, b in pairs:
        adjacency[a].add(b)
        adjacency[b].add(a)
        groups.add((a, b))
    # Only local triples; deliberately do not take transitive connected components.
    for pivot in LETTERS:
        near = sorted(adjacency[pivot])
        for i, a in enumerate(near):
            for b in near[i + 1:]:
                groups.add(tuple(sorted((pivot, a, b))))
                if len([g for g in groups if len(g) == 3]) >= 80:
                    break
            if len([g for g in groups if len(g) == 3]) >= 80:
                break
    return sorted(groups, key=lambda g: (len(g), g))


def edge_letters(boxes: dict[str, tuple[int, int, int, int]], margin: int = 150) -> set[str]:
    xmin = min(b[0] for b in boxes.values())
    ymin = min(b[1] for b in boxes.values())
    xmax = max(b[2] for b in boxes.values())
    ymax = max(b[3] for b in boxes.values())
    return {c for c, b in boxes.items() if min(b[0] - xmin, b[1] - ymin, xmax - b[2], ymax - b[3]) <= margin}


def pick_group(rng: random.Random, groups: list[tuple[str, ...]], anchors: list[tuple[str, ...]], edges: set[str]) -> tuple[str, ...]:
    anchor_members = {c for group in anchors for c in group}
    r = rng.random()
    if anchors and r < 0.24:
        return rng.choice(anchors)
    # Never move one member of a declared rigid motif on its own. Also reject
    # partial contact groups that would split such a motif.
    singles = sorted((edges or set(LETTERS)) - anchor_members)
    if not singles:
        singles = sorted(set(LETTERS) - anchor_members)
    if r < 0.62 or not groups:
        if singles:
            return (rng.choice(singles),)
        return rng.choice(anchors) if anchors else (rng.choice(LETTERS),)
    candidates = [
        g for g in groups if len(g) <= 3
        and all(not (set(g) & set(anchor)) or set(anchor).issubset(g) for anchor in anchors)
    ]
    if candidates:
        return rng.choice(candidates)
    return rng.choice(anchors) if anchors else (rng.choice(LETTERS),)


def propose(
    rng: random.Random,
    layout: dict[str, tuple[int, int, int]],
    geom: Geometry,
    group: tuple[str, ...],
    iteration: int,
    total: int,
) -> dict[str, tuple[int, int, int]]:
    out = dict(layout)
    boxes = geom.boxes
    st = geom.stats
    # Large steps early; progressively focus on subpixel refinements.
    progress = min(1.0, iteration / max(1, total))
    sigma = 0.04 + 0.65 * (1.0 - progress) ** 1.35
    if rng.random() < 0.10:
        sigma *= 2.5
    dx = int(round(rng.gauss(0, sigma) * 100))
    dy = int(round(rng.gauss(0, sigma) * 100))

    # Bias extremal groups inward often enough to make actual square reduction likely.
    centerx = (st.xmin + st.xmax) // 2
    centery = (st.ymin + st.ymax) // 2
    member_boxes = [boxes[c] for c in group]
    gx0, gy0 = min(b[0] for b in member_boxes), min(b[1] for b in member_boxes)
    gx1, gy1 = max(b[2] for b in member_boxes), max(b[3] for b in member_boxes)
    if rng.random() < 0.58:
        if gx0 <= st.xmin + 1:
            dx = abs(dx) or rng.randint(1, 12)
        elif gx1 >= st.xmax - 1:
            dx = -abs(dx) or -rng.randint(1, 12)
        if gy0 <= st.ymin + 1:
            dy = abs(dy) or rng.randint(1, 12)
        elif gy1 >= st.ymax - 1:
            dy = -abs(dy) or -rng.randint(1, 12)
        # If the selected group is not on an edge, occasionally move toward the box centre.
        if gx0 > st.xmin + 1 and gx1 < st.xmax - 1:
            dx += int(round((centerx - (gx0 + gx1) // 2) * rng.uniform(0.0005, 0.004)))
        if gy0 > st.ymin + 1 and gy1 < st.ymax - 1:
            dy += int(round((centery - (gy0 + gy1) // 2) * rng.uniform(0.0005, 0.004)))

    # One of: common translation; rotation about the group's origin centroid;
    # or a small non-rigid micro-adjustment inside a contact motif.
    mode = rng.random()
    if len(group) == 1:
        mode = 0.0
    pivot_x = sum(layout[c][1] for c in group) / len(group)
    pivot_y = sum(layout[c][2] for c in group) / len(group)
    dangle = int(round(rng.gauss(0, 0.18 + 0.45 * (1.0 - progress))))
    if mode < 0.47:
        for c in group:
            a, x, y = layout[c]
            out[c] = (a, x + dx, y + dy)
    elif mode < 0.73:
        theta = math.radians(dangle / 100.0)
        co, si = math.cos(theta), math.sin(theta)
        for c in group:
            a, x, y = layout[c]
            rx, ry = x - pivot_x, y - pivot_y
            nx = int(round(pivot_x + co * rx - si * ry)) + dx
            ny = int(round(pivot_y + si * rx + co * ry)) + dy
            out[c] = ((a + dangle) % 36000, nx, ny)
    else:
        for c in group:
            a, x, y = layout[c]
            jx = int(round(rng.gauss(0, max(1.0, sigma * 16))))
            jy = int(round(rng.gauss(0, max(1.0, sigma * 16))))
            ja = int(round(rng.gauss(0, 4.0 + 15.0 * (1.0 - progress))))
            out[c] = ((a + ja) % 36000, x + dx + jx, y + dy + jy)
    if all(out[c] == layout[c] for c in group):
        c = group[0]
        a, x, y = layout[c]
        out[c] = (a, x + (1 if rng.random() < 0.5 else -1), y)
    return out


def geometry_for_move(checker: Any, shapes: dict[str, Any], old: Geometry, new_layout: dict[str, tuple[int, int, int]], changed: tuple[str, ...]) -> Geometry:
    rings, boxes = dict(old.rings), dict(old.boxes)
    for ch in changed:
        a, x, y = new_layout[ch]
        rr = [[(u + x, v + y) for u, v in ring] for ring in checker.turned(shapes[ch], a)]
        rings[ch] = rr
        boxes[ch] = checker.box(rr)
    allx = [v for b in boxes.values() for v in (b[0], b[2])]
    ally = [v for b in boxes.values() for v in (b[1], b[3])]
    xmin, ymin, xmax, ymax = min(allx), min(ally), max(allx), max(ally)
    return Geometry(rings, boxes, LayoutStats(xmax - xmin, ymax - ymin, max(xmax - xmin, ymax - ymin), xmin, ymin, xmax, ymax))


def normalize_file(checker_path: Path, source: Path, target: Path, png: Path | None = None) -> tuple[float, str, str]:
    return run_official(checker_path, source, target, png)


def main() -> None:
    args = parse_args()
    if args.seconds <= 0 or args.iterations < 1 or args.checkpoint_every < 1 or args.restart_every < 1:
        die("seconds, iterations, checkpoint-every, and restart-every must be positive")
    for p in (args.seed_csv, args.shapes, args.checker):
        if not p.is_file():
            die(f"file not found: {p}")
    anchors = parse_groups(args.anchors)
    import hashlib
    shape_bytes = args.shapes.read_bytes()
    digest = hashlib.sha256(shape_bytes).hexdigest()
    expected = "e34c8b7dff726a360dcdfd00ccb5c77a174e1235d0f8cc2cd1126dc3d6aa0e11"
    if digest != expected:
        die(f"shapes.json hash mismatch: {digest}")
    shapes = json.loads(shape_bytes)
    if set(shapes) != set(LETTERS):
        die("shapes.json must contain A-Z")
    checker = load_checker(args.checker)

    outdir = args.output_dir
    outdir.mkdir(parents=True, exist_ok=True)
    seed_norm = outdir / "seed.normalized.csv"
    seed_score, seed_code, _ = normalize_file(args.checker, args.seed_csv, seed_norm)

    best_csv = outdir / "best.csv"
    current_csv = outdir / "current.csv"
    if args.resume and best_csv.is_file() and current_csv.is_file():
        # Re-check both files before resuming; no checkpoint is trusted blindly.
        best_norm = outdir / "best.verified.csv"
        resume_best_score, _, _ = normalize_file(args.checker, best_csv, best_norm)
        cur_norm = outdir / "current.verified.csv"
        _, _, _ = normalize_file(args.checker, current_csv, cur_norm)
        best_layout = read_layout(best_norm)
        current_layout = read_layout(cur_norm)
        best_score = resume_best_score
    else:
        best_layout = read_layout(seed_norm)
        current_layout = dict(best_layout)
        best_score = seed_score
        shutil.copy2(seed_norm, best_csv)

    # Never let a stale checkpoint replace a better supplied seed.
    if seed_score < best_score:
        best_score = seed_score
        best_layout = read_layout(seed_norm)
        shutil.copy2(seed_norm, best_csv)
    if max(build_geometry(checker, shapes, best_layout).stats.score, 0) / 100.0 > best_score + 0.011:
        die("internal score mismatch for resumed best layout")

    best_geom = build_geometry(checker, shapes, best_layout)
    current_geom = build_geometry(checker, shapes, current_layout)
    if current_geom.stats.score / 100.0 > best_score + 0.02:
        current_layout = dict(best_layout)
        current_geom = build_geometry(checker, shapes, current_layout)

    groups = make_contact_groups(best_geom.boxes, anchors)
    rng = random.Random(args.seed)
    start = time.monotonic()
    last_checkpoint = start
    accepted = 0
    valid = 0
    best_side = best_score
    current_e = energy(current_geom.stats)
    print(f"official seed: {seed_score:.2f}px")
    print(f"starting best: {best_score:.2f}px ({best_geom.stats.width / 100:.2f} x {best_geom.stats.height / 100:.2f})")
    print(f"local motifs: {len(groups)} (singles, contact pairs/triples, anchors={','.join(''.join(g) for g in anchors) or '-'})")
    print(f"budget: {args.seconds:.0f}s or {args.iterations:,} attempted moves")

    try:
        for it in range(1, args.iterations + 1):
            elapsed = time.monotonic() - start
            if elapsed >= args.seconds:
                break
            edges = edge_letters(current_geom.boxes)
            group = pick_group(rng, groups, anchors, edges)
            proposed = propose(rng, current_layout, current_geom, group, it, args.iterations)
            candidate_geom = geometry_for_move(checker, shapes, current_geom, proposed, group)
            if not valid_move(checker, candidate_geom, current_geom, group):
                continue
            valid += 1
            new_e = energy(candidate_geom.stats)
            progress = min(1.0, elapsed / args.seconds)
            temp = 0.012 + 0.085 * (1.0 - progress) ** 1.5
            delta = new_e - current_e
            if delta <= 0 or rng.random() < math.exp(-min(50.0, delta / temp)):
                current_layout, current_geom, current_e = proposed, candidate_geom, new_e
                accepted += 1
                new_side = current_geom.stats.score / 100.0
                if new_side + 1e-9 < best_side:
                    raw = outdir / "best.proposed.csv"
                    norm = outdir / "best.csv.tmp"
                    write_layout(raw, current_layout)
                    official_score, code, _ = normalize_file(args.checker, raw, norm)
                    if official_score + 1e-9 < best_score:
                        best_score = official_score
                        best_layout = read_layout(norm)
                        best_geom = build_geometry(checker, shapes, best_layout)
                        shutil.move(norm, best_csv)
                        best_side = official_score
                        png = outdir / "best.png"
                        # Re-run checker to create PNG and authoritative code.
                        final_tmp = outdir / "best.final.csv"
                        _, code, _ = normalize_file(args.checker, best_csv, final_tmp, png)
                        shutil.move(final_tmp, best_csv)
                        (outdir / "best.ap1.txt").write_text(code + "\n", encoding="utf-8")
                        print(f"\n*** BEST {best_score:.2f}px at iteration {it:,} ***")
                    else:
                        norm.unlink(missing_ok=True)
                    raw.unlink(missing_ok=True)

            if it % args.restart_every == 0:
                # Re-anchor a long random walk at the best known valid solution.
                if rng.random() < 0.72 or energy(current_geom.stats) > energy(best_geom.stats) + 0.20:
                    current_layout = dict(best_layout)
                    current_geom = build_geometry(checker, shapes, current_layout)
                    current_e = energy(current_geom.stats)

            now = time.monotonic()
            if it % args.verbose_every == 0:
                print(f"[{it:7,d}] elapsed={elapsed:7.1f}s valid={valid:,} accepted={accepted:,} "
                      f"current={current_geom.stats.score / 100:.2f}px "
                      f"best={best_score:.2f}px")
            if it % args.checkpoint_every == 0 or now - last_checkpoint > 45:
                raw_cur = outdir / "current.proposed.csv"
                cur_norm = outdir / "current.csv.tmp"
                write_layout(raw_cur, current_layout)
                # Only checkpoint an officially verified layout.
                normalize_file(args.checker, raw_cur, cur_norm)
                shutil.move(cur_norm, current_csv)
                raw_cur.unlink(missing_ok=True)
                last_checkpoint = now
    except KeyboardInterrupt:
        print("\nInterrupted; saving the last valid checkpoint.")

    # Final verification and rendering of the best incumbent.
    final_csv = outdir / "best.final.csv"
    final_score, code, _ = normalize_file(args.checker, best_csv, final_csv, outdir / "best.png")
    shutil.move(final_csv, best_csv)
    (outdir / "best.ap1.txt").write_text(code + "\n", encoding="utf-8")
    raw_cur = outdir / "current.proposed.csv"
    cur_norm = outdir / "current.csv.tmp"
    write_layout(raw_cur, current_layout)
    normalize_file(args.checker, raw_cur, cur_norm)
    shutil.move(cur_norm, current_csv)
    raw_cur.unlink(missing_ok=True)
    print(f"\nFinished: official best={final_score:.2f}px; valid proposals={valid:,}; accepted={accepted:,}")
    print(f"best CSV : {best_csv}")
    print(f"best PNG : {outdir / 'best.png'}")
    print(f"best AP1 : {outdir / 'best.ap1.txt'}")
    print(f"resume   : next run will continue from {current_csv}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise
