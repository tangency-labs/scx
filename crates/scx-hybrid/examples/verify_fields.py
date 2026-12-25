# Written for solidcorex. Apache-2.0.
"""Evaluate the scalar-only SCFG files exported by quilt_solid (Python 3.10+).

Only the small v2 subset used by these examples is understood.
Run with --gmsh to check the corresponding STEP solid through Open CASCADE.
"""
import argparse
import math
import operator
from pathlib import Path
import struct

OPS = {3: min, 4: max, 12: operator.add, 13: operator.sub,
       14: operator.mul, 15: operator.truediv}


def read(path):
    data = path.read_bytes()
    magic, version, size, root = struct.unpack_from("<4sBII", data)
    if magic != b"SCFG" or version != 2 or not root < size <= 65536:
        raise ValueError("Expected a scalar v2 graph")
    table = []
    pos = 13
    for i in range(size):
        tag, = struct.unpack_from("<B", data, pos)
        pos += 1
        if tag in (8, 9, 10):
            table.append((None, tag - 8, None))
        elif tag == 11:
            c, = struct.unpack_from("<d", data, pos)
            if not math.isfinite(c):
                raise ValueError("Non-finite constant")
            table.append((None, None, c))
            pos += 8
        elif tag in OPS:
            a, b = struct.unpack_from("<II", data, pos)
            if max(a, b) >= i:
                raise ValueError("Expected backward references")
            table.append((OPS[tag], a, b))
            pos += 8
        else:
            raise ValueError(f"Unsupported tag {tag}")
    if pos != len(data):
        raise ValueError("Trailing bytes")

    def field(p):
        v = []
        for op, a, b in table:
            f = op(v[a], v[b]) if op else (p[a] if a is not None else b)
            if not math.isfinite(f):
                raise ValueError("Non-finite evaluation")
            v.append(f)
        return v[root]
    return field


def fraction(n, radix):
    x, scale = 0., 1.
    while n:
        n, r = divmod(n, radix)
        scale /= radix
        x += r * scale
    return x


def probes(kind):
    # Sample the neighbourhood of the ideal faces, including both sides
    # of every wall. The STEP geometry is fitted, so leave 0.001 mm.
    def lower(top):
        return {"solid": 0., "layer": top - 0.75,
                "thin": top - 0.25, "taper": top / 2}[kind]

    for i in range(1, 257):
        x = 1.02 + 0.96 * fraction(i, 2)
        y = 1.02 + 0.96 * fraction(i, 3)
        top = x * y
        base = lower(top)
        yield (x, y, (top + base) / 2), True
        for d in (-0.001, 0.001):
            yield (x, y, top + d), d < 0
            yield (x, y, base + d), d > 0
        wall = i % 4
        xy = [x, y]
        xy[wall // 2] = 1. + wall % 2
        h = math.prod(xy)
        for d in (-0.001, 0.001):
            p = xy.copy()
            p[wall // 2] += d
            yield (*p, (h + lower(h)) / 2), (d > 0) == (wall % 2 == 0)


def check(folder, kind, gmsh):
    field = read(folder / (kind + ".scfg"))
    if gmsh:
        gmsh.clear()
        m = gmsh.model
        m.occ.importShapes(str(folder / (kind + ".step")))
        m.occ.synchronize()
        (solid,) = m.getEntities(3)
    count = inside = 0
    margin = math.inf
    for p, expected in probes(kind):
        f = field(p)
        if f == 0. or (f < 0) != expected:
            raise ValueError(f"Wrong field sign at {p}: {f}")
        if gmsh and m.isInside(*solid, p) != int(expected):
            raise ValueError(f"STEP membership disagreement at {p}: {f}")
        count += 1
        inside += expected
        margin = min(margin, abs(f))
    print(f"{kind}: {count} checks, {inside} inside, min |field| {margin:.9g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=Path("."))
    parser.add_argument("--gmsh", action="store_true")
    args = parser.parse_args()
    if args.gmsh:
        import gmsh
        gmsh.initialize()
        gmsh.option.setNumber("General.Terminal", 0)
        print("Gmsh", gmsh.__version__)
    else:
        gmsh = None
    try:
        for name in ("solid", "layer", "thin", "taper"):
            check(args.folder, name, gmsh)
    finally:
        if gmsh:
            gmsh.finalize()
