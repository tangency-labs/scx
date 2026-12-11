# Written for solidcorex. Apache-2.0.
# The truths of conic_lengths.txt (PF2982): each curve's exact length over its range, by mpmath
# quadrature of its speed at 50 digits on the exact double inputs, the range split in 64 parts
# and checked against a 32-part split (they agree past 40 digits), written as the doubles just
# below and just above it. Run: python3 conic_lengths.py > conic_lengths.txt (mpmath 1.4).
from mpmath import mp, mpf, sqrt, sin, cos, sinh, cosh, quad, nstr

mp.dps = 50
TAU = 6.283185307179586


def ellipse(a, b):
    a, b = mpf(a), mpf(b)
    return lambda t: sqrt((a * sin(t)) ** 2 + (b * cos(t)) ** 2)


def hyperbola(a, b):
    a, b = mpf(a), mpf(b)
    return lambda t: sqrt((a * sinh(t)) ** 2 + (b * cosh(t)) ** 2)


def parabola(f):
    f = mpf(f)
    return lambda t: 2 * f * sqrt(t * t + 1)


def bezier(pts, w):
    # a rational Bezier's speed from its exact control points and weights
    pts = [[mpf(c) for c in p] for p in pts]
    w = [mpf(x) for x in w]
    n = len(pts) - 1
    from mpmath import binomial

    def speed(u):
        u = mpf(u)
        bs = [binomial(n, i) * u**i * (1 - u) ** (n - i) for i in range(n + 1)]
        ds = [
            binomial(n, i) * (i * u ** (i - 1) * (1 - u) ** (n - i) if i else 0)
            - binomial(n, i) * ((n - i) * u**i * (1 - u) ** (n - i - 1) if n - i else 0)
            for i in range(n + 1)
        ]
        W = sum(bs[i] * w[i] for i in range(n + 1))
        dW = sum(ds[i] * w[i] for i in range(n + 1))
        out = []
        for k in range(3):
            A = sum(bs[i] * w[i] * pts[i][k] for i in range(n + 1))
            dA = sum(ds[i] * w[i] * pts[i][k] for i in range(n + 1))
            out.append((dA * W - A * dW) / W**2)
        return sqrt(sum(x * x for x in out))

    return speed


def length(speed, t1, t2, parts):
    t1, t2 = mpf(t1), mpf(t2)
    xs = [t1 + (t2 - t1) * i / parts for i in range(parts + 1)]
    return sum(quad(speed, [xs[i], xs[i + 1]]) for i in range(parts))


def below_above(x):
    import struct

    d = float(x)
    def step(v, up):
        b = struct.unpack("<q", struct.pack("<d", v))[0]
        b += 1 if (up == (v >= 0)) else -1
        return struct.unpack("<d", struct.pack("<q", b))[0]
    lo = d if mpf(d) <= x else step(d, False)
    hi = d if mpf(d) >= x else step(d, True)
    assert mpf(lo) <= x <= mpf(hi)
    return lo, hi


CUBIC = [(0.0, 0.0, 0.0), (1.0, 2.0, 0.0), (3.0, -1.0, 1.0), (4.0, 1.0, 0.5)]
FAR = [(100.0 + p[0], -250.0 + p[1], 75.0 + p[2]) for p in CUBIC]
QUAD = [(1.0, 0.0, 0.0), (1.0, 1.0, 0.0), (0.0, 1.0, 0.0)]
W = 0.7071067811865476

cases = [
    ("ellipse", (15.0, 8.0), 0.1, 0.1000001),
    ("ellipse", (10.0, 0.01), 0.3, 0.3000001),
    ("ellipse", (10.0, 0.1), 0.2, 0.2000001),
    ("ellipse", (74514.0, 859081.0), TAU, TAU + 3.9e-6),
    ("ellipse", (10.0, 0.01), 0.0, TAU),
    ("ellipse", (8.0, 15.0), -1.3, 2.9),
    ("ellipse", (1e-3, 2e-3), 5.0, 5.0000000001),
    ("ellipse", (10.0, 0.001), 1.0, 2.5),
    ("hyperbola", (3.0, 2.0), 0.5, 0.5000001),
    ("hyperbola", (1.0, 5.0), -2.0, 3.0),
    ("hyperbola", (2.0, 0.5), 10.0, 10.000001),
    ("parabola", (2.5,), 1.2, 1.2000001),
    ("parabola", (0.1,), -3.0, 4.0),
    ("parabola", (1e3,), -1e-3, 2e-3),
    ("circle", (7.0,), 0.1, 0.1000001),
    ("cubic", (), 0.3, 0.3000001),
    ("cubic_far", (), 0.3, 0.3000001),
    ("quarter", (), 0.6, 0.6000001),
]
print("# kind sizes.. t1 t2 truth_below truth_above (conic_lengths.py; 50-digit mpmath)")
for kind, sizes, t1, t2 in cases:
    if kind == "ellipse":
        s = ellipse(*sizes)
    elif kind == "hyperbola":
        s = hyperbola(*sizes)
    elif kind == "parabola":
        s = parabola(*sizes)
    elif kind == "circle":
        s = lambda t, r=mpf(sizes[0]): r
    elif kind == "cubic":
        s = bezier(CUBIC, [1, 1, 1, 1])
    elif kind == "cubic_far":
        s = bezier(FAR, [1, 1, 1, 1])
    else:
        s = bezier(QUAD, [1.0, W, 1.0])
    a, b = length(s, t1, t2, 64), length(s, t1, t2, 32)
    assert abs(a - b) <= mpf(10) ** -40 * abs(a), (kind, a, b)
    lo, hi = below_above(a)
    print(kind, *[repr(x) for x in sizes], repr(t1), repr(t2), repr(lo), repr(hi), "#", nstr(a, 25))
