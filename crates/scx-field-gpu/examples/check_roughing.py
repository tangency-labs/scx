# Written for solidcorex. Apache-2.0.
"""Check the STEP quilt grid against the Rust f64 worker and time warm GPU jobs."""
from argparse import ArgumentParser
from array import array
from base64 import b64encode
from concurrent.futures import CancelledError
from dataclasses import asdict, replace
import json
from pathlib import Path
from statistics import median
from subprocess import PIPE, Popen, check_output
import sys
from time import perf_counter

from wgpu.utils import get_default_device

from host import Budget, Exhausted, Preview, Unsupported
from roughing import Grid, Roughing, slabs

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scx-field-eval" / "examples"))
from query import query


# Dyadic coordinates so f32 and f64 request exactly the same sites.
GRID = Grid(160, 160, 129, 8, 0.875, 0.875, 4.125, 1/128, 1/32, 2**-16)


def reference(binary, path, grid):
    """Stream one layer at a time to the Rust worker. Keep prepacked GPU inputs for timing."""
    w, h = grid.shape
    sites = [(grid.x + (x-grid.halo)*grid.pitch, grid.y + (y-grid.halo)*grid.pitch)
             for y in range(h) for x in range(w)]
    packed = array("f")
    near = [grid.layers] * len(sites)
    inside = near.copy()
    with Popen([binary, path], stdin=PIPE, stdout=PIPE) as worker:
        try:
            for k in range(grid.layers):
                z = grid.top - k * grid.step_down
                points = [(x, y, z) for x, y in sites]
                packed.extend(v for p in points for v in (*p, 0))
                status, values = query(worker, points)
                if status:
                    raise RuntimeError(f"CPU query failed with status {status}")
                for i, v in enumerate(values):
                    if v <= grid.band and near[i] == grid.layers:
                        near[i] = k
                    if v < -grid.band and inside[i] == grid.layers:
                        inside[i] = k
        finally:
            worker.stdin.close()
        if worker.wait():
            raise RuntimeError("CPU worker failed")
    return packed, near, inside


def disk(grid, near, inside, radius):
    """Independent CPU footprint. Include every point on the circle."""
    stride, _ = grid.shape
    offsets = [dx + dy * stride
               for dx in range(-radius, radius+1) for dy in range(-radius, radius+1)
               if dx**2 + dy**2 <= radius**2]
    for y in range(grid.height):
        for x in range(grid.width):
            i = (y + grid.halo) * stride + x + grid.halo
            lo = min(near[i+j] for j in offsets)
            hi = min(inside[i+j] for j in offsets)
            yield lo | (hi << 16)


def expect(exc, fn):
    try:
        fn()
    except exc:
        return
    raise RuntimeError(f"missing {exc.__name__}")


def check_edges(device, preview):
    # Uneven dimensions and padding. With the bench box, x = -12 is on
    # the boundary and x = -11 is inside. The first centre needs the halo.
    grid = Grid(1, 3, 5, 2, -13, 0, 13, 1, 1, 0)
    host = Roughing(device, check_output([preview, "--bench"], text=True), grid)
    units = grid.count * host.work_per_point
    budget = Budget(units)
    expect(ValueError, lambda: host.run(3))
    expect(Exhausted, lambda: host.run(1, budget=Budget(units - 1)))
    expect(CancelledError, lambda: host.run(1, budget=budget, cancelled=lambda: True))
    cancel = iter((False, False, True))
    expect(CancelledError, lambda: host.run(1, budget=budget, cancelled=lambda: next(cancel)))
    if budget.used != units:
        raise RuntimeError("incorrect charge after cancellation")
    expect(Exhausted, lambda: host.run(1, budget=budget))
    fresh = Budget(units)
    for radius, pair in [(0, (5, 5)), (1, (1, 5)), (2, (1, 2)), (0, (5, 5))]:
        word = host.run(radius, budget=fresh)[0]
        if (word & 65535, word >> 16) != pair:
            raise RuntimeError("unexpected boundary or halo result")
    # Division by zero occurs only in the first slab's first halo row.
    # Keep the failure across slabs even when the disk skips that row.
    scalar = check_output([preview, "--scalar"], text=True)
    bad = Roughing(device, scalar, Grid(32768, 4, 1, 1, 1, .25, .25, .25, 1, 0))
    expect(Unsupported, lambda: bad.run(0))
    expect(Unsupported, lambda: bad.run(0))

    # A single layer can exceed a slab. Cancel a refresh after its first
    # submission. A radius change now needs a fresh reservation and a full retry.
    wide = Grid(257, 257, 3, 1, -11, -11, 13, 1/16, 1, 0)
    host = Roughing(device, check_output([preview, "--bench"], text=True), wide)
    original = host.run(1)
    stop = iter((False, False, True))
    expect(CancelledError, lambda: host.run(1, refresh=True, cancelled=lambda: next(stop)))
    expect(Exhausted, lambda: host.run(0, budget=Budget(0)))
    footprint = Budget(wide.width * wide.height * 9)
    retry = host.run(1, footprint_budget=footprint, cancelled=lambda: False)
    if original != retry or footprint.used != footprint.limit:
        raise RuntimeError("incomplete slab retry or footprint charge")
    expect(Exhausted, lambda: host.run(0, footprint_budget=footprint))
    if host.run(1, budget=Budget(0)) != original:
        raise RuntimeError("radius reuse changed the result")


def decimal_check(device, shader, worker, path, x):
    """Measure rather than assume agreement when the shader rounds the grid."""
    grid = Grid(17, 17, 161, 2, x, .7, 4.1, .1, .025, 2**-16)

    def pairs(g):
        host = Roughing(device, shader, g)
        _, near, inside = reference(worker, path, g)
        for radius in range(g.halo + 1):
            cpu = disk(g, near, inside, radius)
            yield from zip(cpu, host.run(radius), strict=True)

    raw = pairs(replace(grid, band=0))
    banded = pairs(grid)
    total = changed = caught = band_changes = ambiguous = 0
    for (cpu, gpu), (cpu_band, gpu_band) in zip(raw, banded, strict=True):
        total += 1
        band_changes += cpu_band != gpu_band
        lo, hi = gpu_band & 65535, gpu_band >> 16
        ambiguous += lo != hi
        if cpu != gpu:
            changed += 1
            # Count coverage only when both raw pairs fit in the GPU band.
            caught += lo < hi and all(lo <= (word & 65535) and (word >> 16) <= hi
                                      for word in (cpu, gpu))
    print(f"0.1 mm pitch, x={x}: {total} pairs, {changed} raw differences, "
          f"{caught} covered, {ambiguous} GPU ambiguities, {band_changes} banded differences")


def milliseconds(fn):
    fn()
    times = []
    for _ in range(11):
        start = perf_counter()
        fn()
        times.append((perf_counter() - start) * 1000)
    return median(times)


def check(device, preview, worker, graph_path):
    print(graph_path.name)
    with graph_path.open("rb") as graph:
        shader = check_output([preview, "--graph"], stdin=graph, text=True)
    host = Roughing(device, shader, GRID)
    packed, near, inside = reference(worker, graph_path, GRID)
    maps = []
    budget = Budget(GRID.count * host.work_per_point)
    for radius in range(GRID.halo+1):
        result = host.run(radius, budget=budget)
        mismatches = sum(a != b for a, b in zip(result, disk(GRID, near, inside, radius), strict=True))
        if mismatches:
            raise RuntimeError(f"radius {radius}: {mismatches} packed f32/f64 depths differ")
        possible = sum((v & 65535) < GRID.layers for v in result)
        ambiguous = sum((v & 65535) != (v >> 16) for v in result)
        print(f"radius {radius}: {len(result)} matched, {possible} possible, {ambiguous} ambiguous")
        maps.append(b64encode(result).decode("ascii"))
    if budget.used != budget.limit:
        raise RuntimeError("unexpected field charge for radius changes")

    batch = Preview(device, shader).batch(GRID.count)

    def direct():
        batch.upload(packed)
        batch.dispatch()
        return batch.read()

    print(f"{GRID.count} sites, {budget.used} field work units")
    print(f"direct points: {20*GRID.count} bytes, {milliseconds(direct):.3f} ms")
    jobs = len(list(slabs(GRID, 6, True)))
    print(f"radius 6: {jobs} submissions, {48*jobs+host.size} bytes, "
          f"{milliseconds(lambda: host.run(6, refresh=True)):.3f} ms full, "
          f"{milliseconds(lambda: host.run(6)):.3f} ms reusing columns")
    print(f"radius 6, polling: "
          f"{milliseconds(lambda: host.run(6, refresh=True, cancelled=lambda: False)):.3f} ms")
    # On the second grid, move just off the wall while retaining the same f32 origin.
    for x in (.7, .70000001):
        decimal_check(device, shader, worker, graph_path, x)
    return maps


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("bin", type=Path, help="directory containing preview and query")
    parser.add_argument("graph", type=Path, help="layer.scfg from quilt_solid --layer")
    parser.add_argument("--html", type=Path, help="new offline viewer file")
    parser.add_argument("--compare", type=Path, help="second graph on the same grid")
    args = parser.parse_args()
    worker = args.bin.resolve() / "query"
    preview = args.bin.resolve() / "preview"
    device = get_default_device()
    print(device.adapter.info)
    check_edges(device, preview)
    print("padding, boundary, halo, cancellation, budget and domain checks passed")
    data = dict(grid=asdict(GRID), maps=check(device, preview, worker, args.graph))
    if args.compare:
        data["edited"] = check(device, preview, worker, args.compare)
    if args.html:
        template = Path(__file__).with_name("roughing.html").read_text(encoding="utf-8")
        with args.html.open("x", encoding="utf-8") as out:
            out.write(template.replace("__DATA__", json.dumps(data)))


if __name__ == "__main__":
    main()
