# Written for solidcorex. Apache-2.0.
"""Independent check of SCX quilt_solid, Python 3.10+.

This accepts this example's clamped STEP representation only. Fraction
checks apply to the full underlying patches. Optional Gmsh checks exercise
the exchanged solid including actual trims and topology.
"""
import argparse
from fractions import Fraction as F
from pathlib import Path
import re


def require(ok, what):
    if not ok:
        raise ValueError(what)


def weights(coords):
    """Integral of each quadratic basis function against dx.

    On each unit span Simpson's rule is exact for N_i * x' (degree 3).
    Clamped endpoints interpolate. Simple interior knots average two
    adjacent coefficients at the join. Midpoint uses quadratic de Casteljau.
    """
    n = len(coords)
    out = [F(0)] * n
    for i in range(n - 2):
        a, b, c = coords[i:i+3]
        x0 = a if i == 0 else (a+b)/2
        x2 = c if i == n-3 else (b+c)/2
        for j in range(3):
            p, q, r = [F(int(k == j)) for k in range(3)]
            u = p if i == 0 else (p+q)/2
            v = r if i == n-3 else (q+r)/2
            out[i+j] += (u*2*(b-x0)+(u+2*q+v)*(x2-x0)+v*2*(x2-b))/6
    require(sum(out) == 1 and min(out) > 0, "Bad quadrature")
    return out


def local(point, direction):
    """Undo the chosen cyclic permutation and optional height reflection."""
    x, y, z = point
    u, v, h = {"x": (y, z, x), "y": (z, x, y), "z": (x, y, z)}[direction[-1]]
    return u, v, 5-h if direction.startswith("-") else h


def verify(path, direction="z", layer=None, taper=False):
    text = path.read_text(encoding="ascii")
    require("SI_UNIT(.MILLI.,.METRE.)" in text, "Expected mm")
    require(text.count("=MANIFOLD_SOLID_BREP(") == 1, "Expected one solid")
    pts = {k: tuple(map(F, s.split(","))) for k, s in
           re.findall(r"^(#\d+)=CARTESIAN_POINT\('',\(([^)]+)\)\);$", text, re.M)}
    surfaces = re.findall(r"^#\d+=B_SPLINE_SURFACE_WITH_KNOTS\('',(\d),(\d),(.+)\);$", text, re.M)
    require(len(surfaces) == 6, "Expected six splines")
    mult = {"2": "(" + ",".join(["3"] + ["1"]*15 + ["3"]) + ")", "1": "(2,2)"}
    knots = {"2": "(" + ",".join(f"{n}." for n in range(17)) + ")", "1": "(0.,1.)"}
    size = {"2": 18, "1": 2}
    panels, degrees = [], []
    for u, v, data in surfaces:
        suffix = f",.UNSPECIFIED.,.U.,.U.,.U.,{mult[u]},{mult[v]},{knots[u]},{knots[v]},.UNSPECIFIED."
        require(data.endswith(suffix), "Unexpected knots or multiplicities")
        grid = data[:-len(suffix)]
        rows = re.findall(r"\((#\d+(?:,#\d+)+)\)", grid)
        require(grid == "(" + ",".join(f"({r})" for r in rows) + ")", "Bad net")
        net = [[local(pts[k], direction) for k in r.split(",")] for r in rows]
        require(len(net) == size[u] and all(len(r) == size[v] for r in net), "Bad net dimensions")
        # Reflection swaps parameter directions on every oriented patch.
        if direction.startswith("-"):
            net = list(map(list, zip(*net)))
            u, v = v, u
        panels.append(net)
        degrees.append((u, v))
    require(degrees ==
            list(zip("221221", "222112")), "Unexpected panel order or degree")
    top, base, xm, xp, ym, yp = panels
    xs = [row[0][0] for row in top]
    ys = [p[1] for p in top[0]]
    for axis in (xs, ys):
        require(axis[0] == 1 and axis[-1] == 2 and all(x < y for x, y in zip(axis, axis[1:])),
                "Bad XY domain")
    wx, wy = weights(xs), weights(ys)
    err = lower_err = volume = gap_err = F(0)
    for i, row in enumerate(top):
        for j, (x, y, z) in enumerate(row):
            require((x, y) == (xs[i], ys[j]) and z > 0, "Not a positive graph")
            a, b, floor = base[j][i]
            require((a, b) == (x, y) and floor < z, "Bad footprint or cap ordering")
            if layer or taper:
                gap = x*y/2 if taper else layer
                lower_err = max(lower_err, abs(floor-(x*y-gap)))
                gap_err = max(gap_err, abs(z-floor-gap))
            else:
                require(floor == 0, "Bad projected base")
            err = max(err, abs(z-x*y))
            volume += wx[i]*wy[j]*(z-floor)
    for k in range(18):
        require([xm[0][k], xm[1][k]] == [base[k][0], top[0][k]], "-X seam")
        require(xp[k] == [base[k][-1], top[-1][k]], "+X seam")
        require(ym[k] == [base[0][k], top[k][0]], "-Y seam")
        require([yp[0][k], yp[1][k]] == [base[-1][k], top[k][-1]], "+Y seam")
    target = F(9, 8) if taper else layer or F(9, 4)
    require(err < F(266, 1_000_000) and lower_err < F(3, 10000), "Outside tolerance")
    require(abs(volume - target) <= err + lower_err, "Unexpected graph volume")
    if layer or taper:
        require(abs(volume-target) <= gap_err <= err+lower_err, "Inconsistent gap")
        reference = "xy/2" if taper else str(layer)
        print(f"Fitted height gap within {gap_err} mm of {reference} mm")
    print(f"6 patches, 12 seams. Whole cap bounds {err}, {lower_err} mm")
    print(f"Exact graph volume {volume} mm^3 ({float(volume):.15g}), target {float(target)}")
    return max(err, lower_err), volume


def external(path, bound, volume, direction="z", layer=None, taper=False):
    import gmsh
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        model = gmsh.model
        model.occ.importShapes(str(path.resolve()))
        model.occ.synchronize()
        counts = [len(model.getEntities(i)) for i in range(4)]
        require(counts == [8, 12, 6, 1], f"Unexpected topology {counts}")
        mass = model.occ.getMass(*model.getEntities(3)[0])
        require(abs(mass - float(volume)) < float(bound), "Imported volume mismatch")
        print(f"Gmsh {gmsh.__version__}, {counts}, imported volume {mass:.15g} mm^3")
        for edge in model.getEntities(1):
            require(len(set(model.getAdjacencies(*edge)[0])) == 2, "Bad edge incidence")
        k = "xyz".index(direction[-1])
        caps = []
        for face in model.getEntities(2):
            box = model.getBoundingBox(*face)
            # Both graphs span the footprint. The tapered floor spans 1.5 mm in height.
            if all(box[i+3]-box[i] > (1.4 if i == k else 0.9) for i in range(3)):
                low = 5-box[k+3] if direction.startswith("-") else box[k]
                caps.append((low, face))
        require(len(caps) == (2 if layer or taper else 1), "Unexpected saddle count")
        err = 0
        for i, (_, face) in enumerate(sorted(caps, reverse=True)):
            lo, hi = model.getParametrizationBounds(*face)
            uv = [q for a in range(101) for b in range(101)
                  for q in (lo[0]+(hi[0]-lo[0])*a/100, lo[1]+(hi[1]-lo[1])*b/100)]
            xyz = model.getValue(*face, uv)
            require(len(xyz) == 30603, "Missing samples")
            samples = zip(xyz[0::3], xyz[1::3], xyz[2::3])
            residual = max(abs(z-x*y+i*(x*y/2 if taper else float(layer or 0)))
                           for x, y, z in (local(p, direction) for p in samples))
            err = max(err, residual)
        require(err <= float(bound), "Import residual exceeded bound")
        gmsh.option.setNumber("Mesh.MeshSizeMax", 0.14)
        model.mesh.generate(3)
        types, tags, _ = model.mesh.getElements(3)
        require(list(types) == [4] and len(tags[0]) > 0, "Expected tetrahedra")
        q = min(model.mesh.getElementQualities(tags[0], "minDetJac"))
        require(q > 0, "Nonpositive tetrahedron")
        print(f"{len(caps)*10201:,} samples, max residual {err:.12g} mm, {len(tags[0])} tets, min determinant {q:.9g}")
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", nargs="?", type=Path, default=Path(__file__).with_name("SCX-saddle-solid.step"))
    parser.add_argument("--gmsh", action="store_true", help="Also import the solid and mesh its volume")
    parser.add_argument("--direction", choices=("x", "y", "z", "-x", "-y", "-z"), default="z")
    base = parser.add_mutually_exclusive_group()
    base.add_argument("--layer", nargs="?", type=F, const=F(3, 4), metavar="GAP",
                      help="Expect a constant axial gap in mm (default 0.75)")
    base.add_argument("--taper", action="store_true", help="Expect an xy/2 axial gap")
    args = parser.parse_args()
    if args.layer is not None and not 0 < args.layer < 1:
        parser.error("Expected an axial gap strictly between 0 and 1 mm")
    bound, volume = verify(args.path, args.direction, args.layer, args.taper)
    if args.gmsh:
        external(args.path, bound, volume, args.direction, args.layer, args.taper)
