#!/usr/bin/env python3
"""Todofuken Packing v1 metric. Runs offline on plain Python 3.8+, no packages needed.

usage: python3 metric.py LAYOUT [--png out.png] [--csv out.csv]

LAYOUT is a CSV file, a layout code (TP1...) or a link that contains one.
  csv   header "id,x,y,deg", then one row per prefecture, at most 2 decimals.
        id is the name (東京都 or 東京) or the number from 1 to 47. x and y, in km, are where the origin of
        the prefecture goes, with y pointing down. deg turns it counterclockwise.
  code  "TP1", then 10 base64url characters per prefecture in the official order: angle (16 bits),
        left and top of its box (22 bits each), in hundredths of a degree and of a kilometer.
Keep shapes.json next to this file.

From Python:  import metric;  metric.write_code([("北海道", x, y, deg), ...])
"""
import argparse, csv, hashlib, json, math, os, re, struct, sys, zlib

NAMES = [
    "北海道", "青森県", "岩手県", "宮城県", "秋田県", "山形県", "福島県", "茨城県", "栃木県", "群馬県", "埼玉県", "千葉県",
    "東京都", "神奈川県", "新潟県", "富山県", "石川県", "福井県", "山梨県", "長野県", "岐阜県", "静岡県", "愛知県", "三重県",
    "滋賀県", "京都府", "大阪府", "兵庫県", "奈良県", "和歌山県", "鳥取県", "島根県", "岡山県", "広島県", "山口県", "徳島県",
    "香川県", "愛媛県", "高知県", "福岡県", "佐賀県", "長崎県", "熊本県", "大分県", "宮崎県", "鹿児島県", "沖縄県",
]
SHAPES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "shapes.json")
SHAPES_SHA256 = "0ae73bcba1e6b71f3f51340b9003de91a721a5b049d7e21765930a319b597f45"
AREA = 362302.79  # square kilometers that the 47 prefectures cover
TURN, SPAN, LIMIT = 36000, 2**22, 10000000
B64 = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789-_"
PLACE = {name: i for i, name in enumerate(NAMES)}
KNOWN = {key: name for i, name in enumerate(NAMES)
         for key in (name, re.sub("[都府県]$", "", name), str(i + 1), f"{i + 1:02d}")}


class Invalid(Exception):
    """The layout cannot be read or breaks a rule."""


def load_shapes():
    with open(SHAPES, "rb") as f:
        data = f.read()
    if hashlib.sha256(data).hexdigest() != SHAPES_SHA256:
        raise Invalid("shapes.json is not the official file")
    return json.loads(data)


def turned(rings, a):
    """The outline turned by a hundredths of a degree, in whole hundredths of a kilometer, y pointing down."""
    r = a / 100 * math.pi / 180
    c, s = math.floor(math.cos(r) * 2**20 + 0.5), math.floor(math.sin(r) * 2**20 + 0.5)
    return [[((100 * (c * u - s * v) + 2**27) >> 28, (100 * (-s * u - c * v) + 2**27) >> 28) for u, v in ring] for ring in rings]


def box(rings):
    xs, ys = zip(*(p for ring in rings for p in ring))
    return min(xs), min(ys), max(xs), max(ys)


def hundredths(text, line):
    if not re.fullmatch(r"s?[+-]?[0-9]{1,7}(\.[0-9]{1,2})?", text):
        raise Invalid(f'"{line}" must use numbers with at most 2 decimals')
    return round(float(text.lstrip("s")) * 100)


def read_csv(path):
    """[(name, a, x, y)] in hundredths."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        table = list(csv.reader(ln for ln in f if ln.strip()))
    if not table or [c.strip() for c in table[0]] != ["id", "x", "y", "deg"]:
        raise Invalid('the first line must be "id,x,y,deg"')
    out = []
    for r in table[1:]:
        line = ",".join(r)
        name = KNOWN.get(r[0].strip())
        if len(r) != 4 or not name:
            raise Invalid(f'"{line}" needs a prefecture, x, y and deg')
        x, y, a = (hundredths(v.strip(), line) for v in r[1:])
        if max(abs(x), abs(y)) > LIMIT:
            raise Invalid(f"{name} is too far away")
        out.append((name, a % TURN, x, y))
    return out


def read_code(text, shapes):
    m = re.search(r"(?<![A-Za-z0-9_-])TP1([A-Za-z0-9_-]{470})(?![A-Za-z0-9_-])", text)
    if not m:
        raise Invalid("not a CSV file, a layout code or a link with a code")
    out = []
    for i, name in enumerate(NAMES):
        v = 0
        for ch in m[1][i * 10:i * 10 + 10]:
            v = v * 64 + B64.index(ch)
        a, left, top = v >> 44, v >> 22 & (SPAN - 1), v & (SPAN - 1)
        if a >= TURN:
            raise Invalid("the layout code is damaged")
        x, y, _, _ = box(turned(shapes[name], a))
        out.append((name, a, left - x, top - y))
    return out


def code_of(layout, shapes):
    """The layout code, or None when the layout is wider than a code can hold."""
    boxes = {name: box([[(x + u, y + v) for u, v in ring] for ring in turned(shapes[name], a)]) for name, a, x, y in layout}
    x0, y0 = min(b[0] for b in boxes.values()), min(b[1] for b in boxes.values())
    out = "TP1"
    for name, a, _, _ in sorted(layout, key=lambda p: PLACE[p[0]]):
        left, top = boxes[name][0] - x0, boxes[name][1] - y0
        if left >= SPAN or top >= SPAN:
            return None
        v = a << 44 | left << 22 | top
        out += "".join(B64[v >> k & 63] for k in range(54, -1, -6))
    return out


def side(ax, ay, bx, by, px, py):
    """Which side of the line from a to b is p on? Positive, negative, or 0 for on the line."""
    return (bx - ax) * (py - ay) - (by - ay) * (px - ax)


def edges(rings):
    return [(*ring[i - 1], *ring[i]) for ring in rings for i in range(len(ring))]


def inside(px, py, outline):
    """Is the point strictly inside the outline? On the outline is not inside. The point comes doubled."""
    odd = False
    for x1, y1, x2, y2 in outline:
        x1, y1, x2, y2 = 2 * x1, 2 * y1, 2 * x2, 2 * y2
        if (py < y1 and py < y2) or (py > y1 and py > y2):
            continue
        s = side(x1, y1, x2, y2, px, py)
        if s == 0 and min(x1, x2) <= px <= max(x1, x2):
            return False
        if (y1 > py) != (y2 > py) and (s > 0) == (y2 > y1):
            odd = not odd
    return odd


def overlap(one, two, a, b):
    """Do two outlines overlap? Touching, along a point or a whole edge, is not an overlap. a and b are their boxes."""
    x0, y0, x1, y1 = max(a[0], b[0]), max(a[1], b[1]), min(a[2], b[2]), min(a[3], b[3])
    if x0 >= x1 or y0 >= y1:
        return False
    near = lambda es: [e for e in es if max(e[0], e[2]) >= x0 and min(e[0], e[2]) <= x1 and max(e[1], e[3]) >= y0 and min(e[1], e[3]) <= y1]
    ones, twos = near(one), near(two)
    cuts_one, cuts_two = {}, {}
    # 1. Two edges cross: overlap.
    for e in ones:
        ax, ay, bx, by = e
        left, right, top, bottom = min(ax, bx), max(ax, bx), min(ay, by), max(ay, by)
        for f in twos:
            cx, cy, dx, dy = f
            if right < min(cx, dx) or max(cx, dx) < left or bottom < min(cy, dy) or max(cy, dy) < top:
                continue
            sc, sd = side(ax, ay, bx, by, cx, cy), side(ax, ay, bx, by, dx, dy)
            sa, sb = side(cx, cy, dx, dy, ax, ay), side(cx, cy, dx, dy, bx, by)
            if (sc > 0 > sd or sd > 0 > sc) and (sa > 0 > sb or sb > 0 > sa):
                return True
            if sc == 0:
                cuts_one.setdefault(e, []).append((cx, cy))
            if sd == 0:
                cuts_one.setdefault(e, []).append((dx, dy))
            if sa == 0:
                cuts_two.setdefault(f, []).append((ax, ay))
            if sb == 0:
                cuts_two.setdefault(f, []).append((bx, by))
    # 2. No edges cross, so cut them where they touch. Now each piece is fully inside the other outline, or fully not.
    for mine, cuts, other in ((ones, cuts_one, two), (twos, cuts_two, one)):
        for e in mine:
            ax, ay, bx, by = e
            along = lambda p: (p[0] - ax) * (bx - ax) + (p[1] - ay) * (by - ay)
            end = along((bx, by))
            stops = [(ax, ay), *sorted((p for p in cuts.get(e, ()) if 0 < along(p) < end), key=along), (bx, by)]
            for p, q in zip(stops, stops[1:]):
                if p != q and inside(p[0] + q[0], p[1] + q[1], other):
                    return True
    return False


def judge(layout, shapes):
    """Checks [(name, a, x, y)] in hundredths. Returns (side, width, height, placed, corner), in hundredths of a kilometer.
    placed has the outlines with the layout moved to start at (0, 0), and corner is where it started before."""
    used = sorted(PLACE[p[0]] for p in layout)
    if used != list(range(47)):
        missing = [n for n in NAMES if PLACE[n] not in used]
        twice = sorted({NAMES[i] for i in used if used.count(i) > 1}, key=PLACE.get)
        raise Invalid("Use each of the 47 prefectures once."
                      + (f" Missing prefectures: {', '.join(missing)}." if missing else "")
                      + (f" Repeated prefectures: {', '.join(twice)}." if twice else ""))
    layout = sorted(layout, key=lambda p: PLACE[p[0]])
    placed = {name: [[(x + u, y + v) for u, v in ring] for ring in turned(shapes[name], a)] for name, a, x, y in layout}
    boxes = {name: box(rings) for name, rings in placed.items()}
    outline = {name: edges(rings) for name, rings in placed.items()}
    bad = [f"{one}-{two}" for i, one in enumerate(NAMES) for two in NAMES[i + 1:]
           if overlap(outline[one], outline[two], boxes[one], boxes[two])]
    if bad:
        raise Invalid("Overlapping prefectures: " + ", ".join(bad))
    x0, y0 = min(b[0] for b in boxes.values()), min(b[1] for b in boxes.values())
    width, height = max(b[2] for b in boxes.values()) - x0, max(b[3] for b in boxes.values()) - y0
    return max(width, height), width, height, {name: [[(x - x0, y - y0) for x, y in ring] for ring in rings] for name, rings in placed.items()}, (x0, y0)


def as_layout(rows):
    """Rows of (name or number, x, y, deg), in km and degrees, as [(name, a, x, y)] in hundredths. Rounds to 2 decimals."""
    out = []
    for name, *numbers in rows:
        if str(name) not in KNOWN:
            raise Invalid(f'"{name}" is not a prefecture')
        x, y, a = (round(v * 100) for v in numbers)
        if max(abs(x), abs(y)) > LIMIT:
            raise Invalid(f"{name} is too far away")
        out.append((KNOWN[str(name)], a % TURN, x, y))
    return out


def score(rows, shapes=None):
    """The side of the square in km and the fill rate in percent, for rows of (name, x, y, deg). Raises Invalid."""
    length = judge(as_layout(rows), shapes or load_shapes())[0] / 100
    return length, AREA / length**2 * 100


def write_code(rows, shapes=None):
    """Rounds rows of (name, x, y, deg) to 2 decimals, checks them, prints the verdict and returns the layout code."""
    return report(as_layout(rows), shapes or load_shapes())


def report(layout, shapes, png=None, out=None):
    length, width, height, placed, (x0, y0) = judge(layout, shapes)
    code = code_of(layout, shapes)
    print("VALID")
    print(f"score: {length / 100:.2f} km  ({width / 100:.2f} x {height / 100:.2f})")
    print(f"fill : {AREA / (length / 100) ** 2 * 100:.2f}%")
    print(f"code : {code or 'too spread out for a code (41943 km at most)'}")
    if out:
        with open(out, "w", encoding="utf-8") as f:
            f.write("id,x,y,deg\n" + "".join(f"{n},{(x - x0) / 100:.2f},{(y - y0) / 100:.2f},{a / 100:.2f}\n"
                                             for n, a, x, y in sorted(layout, key=lambda p: PLACE[p[0]])))
    if png:
        write_png(png, placed, length)
    return code


def write_png(path, placed, size):
    """One picture pixel per kilometer, one palette color per prefecture."""
    palette = [(14, 90, 138), (255, 255, 255), (255, 210, 63), (255, 147, 168), (143, 240, 212),
               (255, 157, 77), (200, 182, 255), (205, 235, 107)]
    step, pad = 100, 24
    n = -(-size // step) + 2 * pad
    rows = [bytearray(n + 1) for _ in range(n)]  # the first byte of a PNG row is its filter
    for k, name in enumerate(NAMES):
        lines = edges(placed[name])
        top, bottom = min(e[1] for e in lines), max(e[1] for e in lines)
        for j in range(max(0, top // step + pad - 1), min(n, bottom // step + pad + 2)):
            y = (j - pad) * step + step / 2
            xs = sorted(x1 + (y - y1) * (x2 - x1) / (y2 - y1) for x1, y1, x2, y2 in lines if (y1 > y) != (y2 > y))
            for left, right in zip(xs[::2], xs[1::2]):
                i1, i2 = (math.ceil(x / step - 0.5) + pad + 1 for x in (left, right))
                rows[j][i1:i2] = bytes([k % 7 + 1]) * (i2 - i1)
    chunk = lambda kind, body: struct.pack(">I", len(body)) + kind + body + struct.pack(">I", zlib.crc32(kind + body))
    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", n, n, 8, 3, 0, 0, 0))
                + chunk(b"PLTE", bytes(v for c in palette for v in c)) + chunk(b"IDAT", zlib.compress(b"".join(rows), 9)) + chunk(b"IEND", b""))


def main():
    ap = argparse.ArgumentParser(description="Check a Todofuken Packing layout.")
    ap.add_argument("layout", help="a CSV file, a layout code or a link that contains one")
    ap.add_argument("--png", help="also draw the layout")
    ap.add_argument("--csv", help="also write the layout as CSV")
    args = ap.parse_args()
    try:
        shapes = load_shapes()
        layout = read_csv(args.layout) if os.path.isfile(args.layout) else read_code(args.layout, shapes)
        report(layout, shapes, args.png, args.csv)
    except Invalid as e:
        print(f"INVALID\n{e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
