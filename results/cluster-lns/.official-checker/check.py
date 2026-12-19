#!/usr/bin/env python3
"""Alphabet Packing v1 checker. Runs offline on plain Python 3.8+, no packages needed.

usage: python3 check.py LAYOUT [--png out.png] [--csv out.csv]

LAYOUT is a layout code (AP1...), a link that contains one, or a CSV file.
  code  "AP1", then 8 base64url characters per letter from A to Z: angle, left and top, 16 bits each,
        in hundredths of a degree and of a pixel. left and top are where the letter's box starts.
  csv   header "char,deg,x,y", then one row per letter, at most 2 decimals. x, y move the letter's origin.
Keep shapes.json next to this file.
"""
import argparse, base64, csv, hashlib, json, math, os, re, struct, sys, zlib

LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
SHAPES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "shapes.json")
SHAPES_SHA256 = "e34c8b7dff726a360dcdfd00ccb5c77a174e1235d0f8cc2cd1126dc3d6aa0e11"
AREA = 23121.9
LIMIT = 10000000


def fail(msg):
    print("INVALID: " + msg)
    sys.exit(1)


def load_shapes():
    with open(SHAPES, "rb") as f:
        data = f.read()
    if hashlib.sha256(data).hexdigest() != SHAPES_SHA256:
        fail("shapes.json is not the official file")
    return json.loads(data)


def turned(rings, a):
    """The outline turned by a hundredths of a degree, in whole hundredths of a pixel, y pointing down."""
    r = a / 100 * math.pi / 180
    c, s = math.floor(math.cos(r) * 2**20 + 0.5), math.floor(math.sin(r) * 2**20 + 0.5)
    return [[((100 * (c * u - s * v) + 2**27) >> 28, (100 * (-s * u - c * v) + 2**27) >> 28) for u, v in ring] for ring in rings]


def box(rings):
    xs, ys = zip(*(p for ring in rings for p in ring))
    return min(xs), min(ys), max(xs), max(ys)


def read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        table = list(csv.reader(ln for ln in f if ln.strip() and not ln.lstrip().startswith("#")))
    if not table or [c.strip().lower() for c in table[0]] != ["char", "deg", "x", "y"]:
        fail('the first line must be "char,deg,x,y"')
    out = []
    for r in table[1:]:
        line = ",".join(r)
        if len(r) != 4:
            fail(f'"{line}" needs 4 values')
        ch = r[0].strip()
        if len(ch) != 1 or ch not in LETTERS:
            fail(f'"{ch}" is not a letter from A to Z')
        if not all(re.fullmatch(r"[+-]?[0-9]+(\.[0-9]{1,2})?", v.strip()) for v in r[1:]):
            fail(f'"{line}" must use numbers with at most 2 decimals')
        a, x, y = (round(float(v) * 100) for v in r[1:])
        if not 0 <= a < 36000:
            fail(f"{ch}: the angle must be 0 to 359.99")
        if max(abs(x), abs(y)) > LIMIT:
            fail(f"{ch} is too far away")
        out.append((ch, a, x, y))
    return out


def read_code(text, shapes):
    m = re.search(r"(?<![A-Za-z0-9_-])AP1([A-Za-z0-9_-]{208})(?![A-Za-z0-9_-])", text)
    if not m:
        fail("not a layout code, a link with a code, or a CSV file")
    out = []
    for ch, (a, left, top) in zip(LETTERS, struct.iter_unpack(">HHH", base64.urlsafe_b64decode(m[1]))):
        if a >= 36000:
            fail(f"{ch}: the angle must be 0 to 359.99")
        x, y, _, _ = box(turned(shapes[ch], a))
        out.append((ch, a, left - x, top - y))
    return out


def side(a, b, p):
    """Which side of the line from a to b is p on? Positive, negative, or 0 for on the line."""
    return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])


def edges(rings):
    return [(ring[i - 1], ring[i]) for ring in rings for i in range(len(ring))]


def inside(p, outline):
    """Is the point strictly inside the outline? On the outline is not inside."""
    odd = False
    for a, b in outline:
        s = side(a, b, p)
        if s == 0 and min(a[0], b[0]) <= p[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= p[1] <= max(a[1], b[1]):
            return False
        if (a[1] > p[1]) != (b[1] > p[1]) and (s > 0) == (b[1] > a[1]):
            odd = not odd
    return odd


def overlap(one, two):
    """Do two outlines overlap? Touching, along a point or a whole edge, is not an overlap."""
    ones, twos = edges(one), edges(two)
    cuts = {}
    # 1. Two edges cross: overlap.
    for e in ones:
        a, b = e
        for f in twos:
            c, d = f
            if (max(a[0], b[0]) < min(c[0], d[0]) or max(c[0], d[0]) < min(a[0], b[0])
                    or max(a[1], b[1]) < min(c[1], d[1]) or max(c[1], d[1]) < min(a[1], b[1])):
                continue
            sc, sd, sa, sb = side(a, b, c), side(a, b, d), side(c, d, a), side(c, d, b)
            if (sc > 0 > sd or sd > 0 > sc) and (sa > 0 > sb or sb > 0 > sa):
                return True
            cuts.setdefault(e, []).extend(p for p, s in ((c, sc), (d, sd)) if s == 0)
            cuts.setdefault(f, []).extend(p for p, s in ((a, sa), (b, sb)) if s == 0)
    # 2. No edges cross, so cut them where they touch. Now each piece is fully inside the other outline, or fully not.
    for mine, other in ((ones, twos), (twos, ones)):
        doubled = [tuple((2 * x, 2 * y) for x, y in e) for e in other]  # keeps the middles whole
        for a, b in mine:
            along = lambda p: (p[0] - a[0]) * (b[0] - a[0]) + (p[1] - a[1]) * (b[1] - a[1])
            stops = [a, *sorted((p for p in cuts.get((a, b), []) if 0 < along(p) < along(b)), key=along), b]
            for p, q in zip(stops, stops[1:]):
                if p != q and inside((p[0] + q[0], p[1] + q[1]), doubled):
                    return True
    return False


def write_png(path, placed, size):
    """Four picture pixels per pixel, one palette color per letter."""
    palette = [(18, 106, 84), (255, 255, 255), (255, 210, 63), (255, 147, 168), (143, 211, 255),
               (255, 157, 77), (200, 182, 255), (205, 235, 107)]
    step, pad = 25, 32
    n = -(-size // step) + 2 * pad
    rows = [bytearray(n + 1) for _ in range(n)]  # the first byte of a PNG row is its filter
    for k, ch in enumerate(sorted(placed)):
        lines = edges(placed[ch])
        for j in range(n):
            y = (j - pad) * step + step / 2
            xs = sorted(a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1]) for a, b in lines if (a[1] > y) != (b[1] > y))
            for x1, x2 in zip(xs[::2], xs[1::2]):
                i1, i2 = (math.ceil(x / step - 0.5) + pad + 1 for x in (x1, x2))
                rows[j][i1:i2] = bytes([k % 7 + 1]) * (i2 - i1)
    chunk = lambda kind, body: struct.pack(">I", len(body)) + kind + body + struct.pack(">I", zlib.crc32(kind + body))
    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", n, n, 8, 3, 0, 0, 0))
                + chunk(b"PLTE", bytes(v for c in palette for v in c)) + chunk(b"IDAT", zlib.compress(b"".join(rows), 9)) + chunk(b"IEND", b""))


def main():
    ap = argparse.ArgumentParser(description="Check an Alphabet Packing layout.")
    ap.add_argument("layout", help="a layout code, a link that contains one, or a CSV file")
    ap.add_argument("--png", help="also draw the layout")
    ap.add_argument("--csv", help="also write the layout as CSV")
    args = ap.parse_args()

    shapes = load_shapes()
    layout = sorted(read_csv(args.layout) if os.path.isfile(args.layout) else read_code(args.layout, shapes))
    used = "".join(p[0] for p in layout)
    if used != LETTERS:
        fail(f"use each letter from A to Z once (this has {used or 'none'})")

    placed = {ch: [[(x + u, y + v) for u, v in ring] for ring in turned(shapes[ch], a)] for ch, a, x, y in layout}
    x0, y0, x1, y1 = box([p for rings in placed.values() for p in rings])
    boxes = {ch: box(rings) for ch, rings in placed.items()}

    bad = []
    for i, one in enumerate(LETTERS):
        for two in LETTERS[i + 1:]:
            a, b = boxes[one], boxes[two]
            if a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3] and overlap(placed[one], placed[two]):
                bad.append(f"{one} and {two} overlap")
    if bad:
        fail(", ".join(bad))

    width, height = x1 - x0, y1 - y0
    score = max(width, height)
    code = "too spread out for a code (655.35 px at most)"
    if max(boxes[ch][k] - (x0, y0)[k] for ch in LETTERS for k in (0, 1)) < 65536:
        raw = b"".join(struct.pack(">HHH", a, boxes[ch][0] - x0, boxes[ch][1] - y0) for ch, a, _, _ in layout)
        code = "AP1" + base64.urlsafe_b64encode(raw).decode()
    print("VALID")
    print(f"score: {score / 100:.2f} px  ({width / 100:.2f} x {height / 100:.2f})")
    print(f"fill : {AREA / (score / 100) ** 2 * 100:.2f}%")
    print(f"code : {code}")
    if args.csv:
        with open(args.csv, "w", encoding="utf-8") as f:
            f.write("char,deg,x,y\n" + "".join(f"{ch},{a / 100:.2f},{(x - x0) / 100:.2f},{(y - y0) / 100:.2f}\n" for ch, a, x, y in layout))
    if args.png:
        write_png(args.png, {ch: [[(x - x0, y - y0) for x, y in ring] for ring in rings] for ch, rings in placed.items()}, score)


if __name__ == "__main__":
    main()
