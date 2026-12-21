# Written for solidcorex. Apache-2.0.
"""Cross-check 1,001 parameter edits on the reference wing with one Rust process."""
from itertools import product
from math import sin, cos, isclose
from statistics import median
from subprocess import Popen, PIPE
from time import perf_counter_ns
import sys

from query import query


def reference(point, setback, tip, twist):
    x, y, z = point
    t = min(abs(y) / 80, 1)
    chord = (1 - t) * 100 + t * tip
    dx = x - t * setback - chord / 2
    c, s = cos(t * twist), sin(t * twist)
    u = (dx * c + z * s) / (chord / 2)
    h = 0.06 * chord * (1 - u * u)
    return max(abs(z * c - dx * s) - h, abs(y) - 80)


def main(binary, graph):
    samples = [(i % 117 - 5, (37*i) % 171 - 85, (13*i) % 23 - 11) for i in range(256)]
    times = []
    worst = 0
    # Constant IDs in the reference SCXF. Taper is stored as tip minus root.
    with Popen([binary, graph, "13", "10", "19"], stdin=PIPE, stdout=PIPE) as worker:
        try:
            status, _ = query(worker, samples, [65, -80, float("nan")])
            if status != 1:
                raise ValueError("non-finite parameter accepted")
            for setback, tip, step in product(range(50, 81, 3), range(10, 35, 2), range(-3, 4)):
                twist = step * 0.025
                start = perf_counter_ns()
                status, values = query(worker, samples, [setback, tip - 100, twist])
                times.append((perf_counter_ns() - start) / 1e6)
                if status:
                    raise ValueError(f"worker returned {status}")
                for p, value in zip(samples, values, strict=True):
                    target = reference(p, setback, tip, twist)
                    worst = max(worst, abs(value - target))
                    if not isclose(value, target, rel_tol=1e-12, abs_tol=1e-12):
                        raise ValueError((p, value, target))
        finally:
            worker.stdin.close()
        if worker.wait():
            raise RuntimeError("worker exited unsuccessfully")
    print(f"{len(times)} designs, {len(samples)} probes each, max field difference {worst:.4g}")
    print(f"Request median {median(times):.4f} ms, p95 {sorted(times)[950]:.4f} ms")


if __name__ == "__main__":
    main(*sys.argv[1:])
