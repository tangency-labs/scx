# Written for solidcorex. Apache-2.0.
"""Compare SCXF wing preview with the SCX Rust query worker."""
from argparse import ArgumentParser
from array import array
from concurrent.futures import CancelledError
from pathlib import Path
from random import Random
from subprocess import PIPE, Popen, check_output
import sys

from wgpu.utils import get_default_device

from check import measure
from host import Budget, Preview
from indirect import QueuedPreview

# Reuse the CPU example's wire protocol without adding a Rust dependency.
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scx-field-eval" / "examples"))
from query import query


def cpu_reference(binary, path, points, size):
    values = []
    with Popen([binary, path], stdin=PIPE, stdout=PIPE) as worker:
        try:
            for i in range(0, len(points), size):
                status, batch = query(worker, points[i:i + size])
                if status:
                    raise RuntimeError(f"CPU query failed with status {status}")
                values.extend(batch)
        finally:
            worker.stdin.close()
        if worker.wait():
            raise RuntimeError("CPU worker failed")
    return values


def main():
    parser = ArgumentParser()
    parser.add_argument("graph", type=Path)
    parser.add_argument("preview")
    parser.add_argument("query")
    parser.add_argument("--queued", action="store_true", help="also verify the indirect queue")
    args = parser.parse_args()
    with args.graph.open("rb") as graph:
        shader = check_output([args.preview, "--graph"], stdin=graph, text=True)
    device = get_default_device()
    print(device.adapter.info)
    preview = Preview(device, shader)
    rng = Random(172)
    points = [(75, 72, 0), (75, -72, 0), (40, 64, 0)]
    # Add pairs on opposite sides of the leading edge and upper root surface.
    for d in (-1e-7, 0, 1e-7):
        points.extend([(d, 0, 0), (50, 0, 6 + d), (100 + d, 0, 0)])
    while len(points) < 262145:
        points.append((rng.uniform(-2, 122), rng.uniform(-81, 81), rng.uniform(-8, 8)))
    ref = cpu_reference(args.query, args.graph, points, 65536)
    # One point is shorter than a SIMD packet, exercising the scalar tail.
    scalar = cpu_reference(args.query, args.graph, points, 1)
    if ref != scalar:
        raise RuntimeError("scalar and batch CPU paths disagree")
    print(f"CPU batch and scalar agree for {len(ref)} positions")
    if not (ref[0] < 0 and ref[1] < 0 and ref[2] > 0):
        raise RuntimeError("unexpected wing fixture")
    packed = array("f", (v for p in points for v in (*p, 0)))
    # A preflight poll, polls before upload and submission and one after first readback.
    cancel = iter((False, False, False, True))
    try:
        preview.sample(packed, cancelled=lambda: next(cancel))
    except CancelledError:
        pass
    else:
        raise RuntimeError("failed to cancel a multi-batch preview")
    for n in (256, 65536, len(points)):
        measure(preview, packed[:4*n], ref[:n], 2e-4)
    ordered = preview.sample(packed, cancelled=lambda: False)
    full = preview.batch(len(points))
    full.upload(packed)
    full.dispatch()
    if ordered != full.read():
        raise RuntimeError("chunking changed preview results")
    print("Cancellation and ordered retry passed")
    if args.queued:
        queued = QueuedPreview(device, shader)
        budget = Budget(len(points) * preview.work_per_point)
        result = queued.sample(packed, budget=budget)
        if result != ordered or budget.used != budget.limit:
            raise RuntimeError("indirect wing dispatch disagrees with direct results or work")
        print(f"Indirect wing preview matches all {len(result)} samples, {budget.used} units")


if __name__ == "__main__":
    main()
