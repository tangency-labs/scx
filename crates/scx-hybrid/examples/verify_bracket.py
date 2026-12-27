# Written for solidcorex. Apache-2.0.
"""Optional GPU sign check for the analytic preview emitted by bracket_rebind.

The GPU cannot bind an external B-rep. This compares a section of the
portable graph with the intended geometry, without certifying clearance.
"""
import argparse
from array import array
from math import hypot
from pathlib import Path
from statistics import median
import subprocess
import sys
from time import perf_counter


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("preview", type=Path, help="built scx-field-gpu preview example")
    parser.add_argument("graph", type=Path, help="SCFG from bracket_rebind")
    args = parser.parse_args()
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scx-field-gpu/examples"))
    from host import Preview
    from wgpu.utils import get_default_device

    shader = subprocess.run([str(args.preview.resolve()), "--graph"],
                            input=args.graph.read_bytes(), stdout=subprocess.PIPE, check=True)
    device = get_default_device()
    print(device.adapter.info)
    sampler = Preview(device, shader.stdout.decode())

    # A binary32 world coordinate cannot distinguish these sides of the bore.
    origin = 2**23
    world = [origin + 10.125, origin + 10.375]
    rounded = array("f", world)
    if rounded[0] != rounded[1]:
        raise ValueError("expected both world inputs to round to the same binary32 value")
    print(f"World x rounded to {rounded[0]} mm for both probes. Sign ambiguous.")
    local = array("f", (v for x in world for v in (x - origin, 0, 0, 0)))
    bore, wall = sampler.sample(local)
    if not bore > 0 > wall:
        raise ValueError(f"wrong signs after localizing before packing: {bore}, {wall}")
    print(f"Local samples at x = 10.125 and 10.375 mm: {bore}, {wall}")

    # Same section as the native CPU check. No point sits on the boundary.
    axis = [(i - 127.5) * 0.15 for i in range(256)]
    points = array("f", (v for y in axis for x in axis for v in (x, y, 0, 0)))
    expected = [abs(x) < 16 and abs(y) < 14 and hypot(x, y) > 10.25
                for y in axis for x in axis]
    times = []
    for _ in range(5):
        start = perf_counter()
        result = sampler.sample(points)
        times.append(1000 * (perf_counter() - start))
        for i, (value, inside) in enumerate(zip(result, expected, strict=True)):
            if value == 0 or (value < 0) != inside:
                raise ValueError(f"wrong sign at {points[4*i:4*i+3]}: {value}")
    print(f"{len(expected)} signs matched, {sum(expected)} inside. "
          f"Median of 5 calls with transfer and readback: {median(times):.3f} ms")


if __name__ == "__main__":
    main()
