"""Generate offline HTML and shared native/browser vectors from release examples."""
from pathlib import Path
import argparse
import json
import math
import os
import random
import struct
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent


def generate(binaries):
    def run(name, *args, data=None):
        exe = binaries / (name + (".exe" if os.name == "nt" else ""))
        return subprocess.check_output([exe, *args], input=data)

    rng = random.Random(172)
    with tempfile.TemporaryDirectory() as td:
        wing = Path(td) / "wing.scxf"
        run("wing", wing)
        points = [(75, 72, 0), (75, -72, 0), (40, 64, 0)]
        points += [(rng.uniform(-2, 122), rng.uniform(-81, 81), rng.uniform(-8, 8))
                   for _ in range(190)]
        request = struct.pack("<I", len(points)) + b"".join(struct.pack("<3d", *p) for p in points)
        response = run("query", wing, data=request)
        status, *values = struct.unpack("<I193d", response)
        if status:
            raise ValueError("wing query failed")
        cases = [dict(name="Delta wing", shader=run("preview", "--graph", data=wing.read_bytes()).decode(),
                      points=points, ref=values, tol=2e-4, center=[50, 0, 0], radius=97)]

    points = [(i / 16., 1., 2.) for i in range(193)]
    def csg(x, y, z):
        r = math.hypot(x, y, z)
        q = (abs(x-2)-1, abs(y-.25)-2, abs(z)-1)
        box = math.hypot(*(max(v, 0) for v in q)) + min(max(q), 0)
        return max(min(r-1, box), .5-math.hypot(x-2, y, z), r-3)
    cases.append(dict(name="Boolean study", shader=run("preview").decode(), points=points,
                      ref=[csg(*p) for p in points], tol=2e-6, center=[1, 0, 0], radius=2.6))
    points = [(rng.uniform(.1, 4), rng.choice([-1, 1]), rng.uniform(-3, 3)) for _ in range(193)]
    cases.append(dict(name="Scalar", shader=run("preview", "--scalar").decode(), points=points,
                      ref=[min(math.sqrt(x)/y+math.sin(z)*math.cos(z)-abs(z)+y*y, 2)
                           for x, y, z in points], tol=2e-5))
    for case in cases:
        case["units"] = int(case["shader"].splitlines()[0].split()[-1])
    scans = []
    for limit in [0, 1, 2**32-1, 2**32-2] + [rng.randrange(1024) for _ in range(20)]:
        costs = [rng.randrange(0, 20) for _ in range(256)]
        if limit >= 2**32-2:
            costs[:4] = [0, 2**32-2, 1, 1]
        scans.append([limit, *costs])
    return dict(cases=cases, scans=scans, prefix=(HERE/"prefix.wgsl").read_text())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binaries", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    data = json.dumps(generate(args.binaries.resolve()), allow_nan=False)
    (args.out/"vectors.json").write_text(data, encoding="utf8")
    html = (HERE/"index.html").read_text(encoding="utf8")
    html = html.replace("/*VECTORS*/", data.replace("<", r"\u003c"))
    for name in ["test.js", "studio.js", "surface.wgsl"]:
        html = html.replace("/*"+name+"*/", (HERE/name).read_text(encoding="utf8"))
    (args.out/"SCX.html").write_text(html, encoding="utf8")
