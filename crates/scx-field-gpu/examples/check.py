# Written for solidcorex. Apache-2.0.
"""Run with WGSL from the preview example on stdin. Requires wgpu-py."""
from argparse import ArgumentParser
from array import array
from math import cos, hypot, isfinite, sin, sqrt
from random import Random
from statistics import median
from sys import stdin
from time import perf_counter

import wgpu
from wgpu.utils import get_default_device

from host import Budget, Preview, Unsupported


def expected(x, y, z):
    """Independent reference in world coordinates for the example graph."""
    r = hypot(x, y, z)
    q = abs(x - 2) - 1, abs(y - 0.25) - 2, abs(z) - 1
    box = hypot(*(max(0, v) for v in q)) + min(0, max(q))
    return max(min(r - 1, box), 0.5 - hypot(x - 2, y, z), r - 3)


def cpu_fixture(n):
    """Identical positions and graph to scx-field-eval/examples/bench.rs."""
    points = [(i % 32 - 16, (i // 32) % 32 - 16, i // 1024 - 32)
              for i in range(n)]

    def difference(point):
        q = [abs(v) - 12 for v in point]
        box = hypot(*(max(0, v) for v in q)) + min(0, max(q))
        return max(box, 8 - hypot(*(v - 10 for v in point)))

    return points, [difference(p) for p in points]


def measure(preview, packed, reference, tolerance):
    n = len(reference)
    # Force a split across a non-workgroup-aligned boundary in the smoke test.
    capacity = preview.capacity
    if n == 1025:
        preview.capacity = min(capacity, 513)
    budget = Budget(n * preview.work_per_point)
    checked = preview.sample(packed, budget=budget)
    if budget.used != budget.limit:
        raise RuntimeError("incorrect charge for split preview")
    preview.capacity = capacity
    batch = preview.batch(n)
    queue = preview.device.queue

    def run():
        batch.upload(packed)
        batch.dispatch()
        return batch.read()

    def upload():
        batch.upload(packed)
        queue.submit([])
        queue.on_submitted_work_done_sync()

    def dispatch():
        batch.dispatch()
        queue.on_submitted_work_done_sync()

    def timing(operation):
        durations = []
        for _ in range(11):
            start = perf_counter()
            operation()
            durations.append((perf_counter() - start) * 1e6)
        return median(durations)

    raw = run()
    if checked != raw:
        raise RuntimeError("inconsistent repeated or split dispatch")
    errors = [abs(x - y) for x, y in zip(reference, raw, strict=True)]
    if not all(isfinite(e) and e <= tolerance for e in errors):
        raise RuntimeError(f"unexpected deviation: {max(errors)}")
    near = sum(abs(x) <= tolerance for x in raw)
    wrong = sum(abs(x) > tolerance and (x < 0) != (y < 0)
                for x, y in zip(raw, reference, strict=True))
    if wrong:
        raise RuntimeError(f"{wrong} sign errors outside ambiguity band")
    metrics = dict(n=n, max_error_mm=max(errors), ambiguous=near,
                   upload_us=timing(upload), dispatch_us=timing(dispatch),
                   read_us=timing(batch.read), total_us=timing(run))
    print(" ".join(f"{key}={value:.6g}" for key, value in metrics.items()))
    return metrics


def main():
    parser = ArgumentParser()
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--scalar", action="store_true", help="check scalar expressions")
    mode.add_argument("--range", action="store_true", help="check extreme magnitudes")
    mode.add_argument("--bench", action="store_true", help="use CPU benchmark fixture")
    parser.add_argument("--hardware", action="store_true", help="require physical GPU")
    parser.add_argument("--queued", action="store_true", help="use indirect dispatch")
    args = parser.parse_args()
    shader = stdin.read()
    if not shader:
        raise ValueError("missing preview shader on stdin")
    device = get_default_device()
    print(device.adapter.info)
    kind = device.adapter.info["adapter_type"]
    if kind not in ("DiscreteGPU", "IntegratedGPU"):
        if args.hardware:
            raise Unsupported("no physical GPU selected")
        print("Physical GPU benchmark skipped; these timings are diagnostic only.")
    start = perf_counter()
    if args.queued:
        from indirect import QueuedPreview
        preview = QueuedPreview(device, shader)
    else:
        preview = Preview(device, shader)
    print(f"pipeline_ms={(perf_counter() - start) * 1000:.2f}")
    if preview.sample(array("f")):
        raise RuntimeError("unexpected output for empty job")
    if args.scalar:
        points = [(0, -1, 0), (1, 1, -0.75), (2, -1, 1), (9, 1, 0)]
        packed = array("f", (v for p in points for v in (*p, 0)))
        ref = [min(sqrt(x) / y + sin(z) * cos(z) - abs(-z) + y*y, 2)
               for x, y, z in points]
        measure(preview, packed, ref, 2e-5)
        # A min/max must not mask an undefined intermediate result.
        for point in [(-1, 1, 0), (1, 0, 0), (1, 1, 4), (1, 1e25, 0),
                      (1e25, 1e-30, 0), (1, 1e-22, 0), (-1e-40, 1, 0)]:
            try:
                preview.sample(array("f", (*point, 0)))
            except Unsupported:
                continue
            raise RuntimeError(f"unexpected scalar result for {point}")
        print("Scalar domain guards passed")
        return
    if args.range:
        positions = [0, 2e-30, 1e25]
        packed = array("f", (v for x in positions for v in (x, 0, 0, 0)))
        for x, sample in zip(positions, preview.sample(packed), strict=True):
            ref = x - 1e-30
            if abs(sample - ref) > abs(ref) * 1e-6:
                raise RuntimeError(f"scaled norm at {x}: {sample} instead of {ref}")
        print("Extreme norm regression passed")
        return
    points = [(0, 0, 0), (-1, 0, 0), (1, 0, 0), (2, 0, 0),
              (2.5, 0, 0), (2, 1.5, 0), (3, 0, 0),
              (-1.00000001, 0, 0), (-0.99999999, 0, 0)]
    rng = Random(4261)
    for n in ([1, 256, 65536] if args.bench else [9, 1025, 32769]):
        if args.bench:
            points, ref = cpu_fixture(n)
        else:
            while len(points) < n:
                points.append(tuple(rng.uniform(-4, 4) for _ in range(3)))
            ref = [expected(*p) for p in points]
        packed = array("f", (v for p in points for v in (*p, 0)))
        measure(preview, packed, ref, 1e-5 if args.bench else 2e-6)


if __name__ == "__main__":
    try:
        main()
    except (Unsupported, wgpu.GPUError, RuntimeError) as error:
        raise SystemExit(f"Preview check failed. {error}") from error
