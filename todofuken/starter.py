#!/usr/bin/env python3
"""A starting point for your own solver, like the Getting Started notebook of Kaggle's Santa 2025.

usage: python3 starter.py [submission.csv]

Places the prefectures one by one, the largest first, at the free spot that keeps the square smallest,
then writes the submission and scores it. sample_submission.csv was made with it. Plain Python, a few seconds.
It works on a board of 5 km cells. A cell that a prefecture so much as touches is taken, so nothing can overlap.
Keep metric.py and shapes.json next to this file.
"""
import sys

import metric

ANGLES = range(0, 360, 45)
CELL = 500  # hundredths of a kilometer
SIZE = 320  # cells, the board the prefectures are placed on

shapes = metric.load_shapes()


def as_rows(name, deg):
    """The prefecture as one integer per row of cells, so that & finds shared cells: bit k is cell k from the left.
    Also its width and height in cells, and where its origin is from the top left corner of its cells."""
    ring = metric.turned(shapes[name], deg * 100)[0]
    left, top = min(x for x, _ in ring), min(y for _, y in ring)
    ring = [(x - left, y - top) for x, y in ring]
    w, h = max(x for x, _ in ring) // CELL + 1, max(y for _, y in ring) // CELL + 1
    rows, inner = [0] * h, [[] for _ in range(h)]

    def take(j, a, b):
        rows[j] |= (1 << int((max(a, b) + 1e-6) // CELL) + 1) - (1 << max(0, int((min(a, b) - 1e-6) // CELL)))

    for (x1, y1), (x2, y2) in zip(ring, ring[1:] + ring[:1]):
        at = lambda y: x1 if y2 == y1 else x1 + (y - y1) * (x2 - x1) / (y2 - y1)
        for j in range(min(y1, y2) // CELL, max(y1, y2) // CELL + 1):
            low, high = max(min(y1, y2), j * CELL), min(max(y1, y2), (j + 1) * CELL)
            take(j, at(low) if y1 != y2 else x1, at(high) if y1 != y2 else x2)  # every cell the outline passes through
            middle = j * CELL + CELL / 2
            if (y1 > middle) != (y2 > middle):
                inner[j].append(at(middle))
    for j, xs in enumerate(inner):  # and every cell inside it
        xs.sort()
        for a, b in zip(xs[::2], xs[1::2]):
            take(j, a, b)
    return rows, min(w, max(r.bit_length() for r in rows)), h, -left, -top


def first_spot(board, rows, w, h, side):
    """The free spot nearest to the top left corner with the prefecture inside a square of this side."""
    best = None
    for y in range(side - h + 1):
        for x in range(side - w + 1):
            cost = max(x + w, y + h), x + y
            if best and cost >= best[0]:
                break
            if not any(board[y + j] & r << x for j, r in enumerate(rows)):
                best = cost, x, y
                break
    return best


def greedy():
    board, side, out = [0] * SIZE, 1, []
    turned = {name: [(deg, *as_rows(name, deg)) for deg in ANGLES] for name in metric.NAMES}
    size = {name: sum(bin(r).count("1") for r in turned[name][0][1]) for name in metric.NAMES}
    for name in sorted(metric.NAMES, key=lambda name: -size[name]):
        best = None
        for deg, rows, w, h, ox, oy in turned[name]:
            spot = first_spot(board, rows, w, h, min(SIZE, side + 24) if out else SIZE)  # the square may grow by 120 km at a time
            if spot and (best is None or spot[0] < best[0][0]):
                best = spot, deg, rows, ox, oy
        (_, x, y), deg, rows, ox, oy = best
        for j, r in enumerate(rows):
            board[y + j] |= r << x
        side = max(side, best[0][0][0])
        out.append((name, (x * CELL + ox) / 100, (y * CELL + oy) / 100, deg))
        print(name, "side", side * CELL // 100, "km", file=sys.stderr)
    return out


if __name__ == "__main__":
    layout = greedy()
    path = sys.argv[1] if len(sys.argv) > 1 else "submission.csv"
    with open(path, "w", encoding="utf-8") as f:
        f.write("id,x,y,deg\n" + "".join(f"{name},{x:.2f},{y:.2f},{deg}\n" for name, x, y, deg in sorted(layout, key=lambda p: metric.PLACE[p[0]])))
    side, fill = metric.score(layout, shapes)
    print(f"{path}: {side:.2f} km, {fill:.2f}% full")
