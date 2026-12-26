# Written for solidcorex. Apache-2.0.
"""Validate the threshold filter on the adapter selected by wgpu."""
from argparse import ArgumentParser
from concurrent.futures import CancelledError
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
from wgpu.utils import get_default_device

from step_filter import (BATCH, ESTIMATE, LIMIT, SCALE, SEPARATED, UNDECIDED, UNSUPPORTED,
                         _pack, _Screen, _tree, open_step)


def reference(boxes, values):
    """Flat CPU scan in int64 using twice-centre and full width coordinates."""
    safe = (np.abs(values[:, :3]) <= LIMIT / SCALE).all(axis=1)
    safe &= values[:, 3] <= 32767 / SCALE
    origins = np.floor(values[safe, :3] * SCALE).astype(np.int64)
    radius = np.ceil(values[safe, 3] * SCALE).astype(np.int64)
    clear = np.full(len(origins), 63, dtype=np.uint32)
    for box in boxes:
        a = np.floor(box[0] * SCALE).astype(np.int64)
        b = np.ceil(box[1] * SCALE).astype(np.int64)
        centre_delta = 2*origins + 1 - (a+b)
        twice_gap = np.abs(centre_delta) - (b-a+1)
        squared = (np.maximum(twice_gap, 0)**2).sum(axis=1)
        clear[squared <= (2*radius)**2] = 0
        for axis in range(3):
            aligned = ((twice_gap[:, (axis+1) % 3] <= 0)
                       & (twice_gap[:, (axis+2) % 3] <= 0))
            clear[aligned & (origins[:, axis] <= b[axis])] &= 63 ^ (1 << (2*axis))
            clear[aligned & (origins[:, axis]+1 >= a[axis])] &= 63 ^ (2 << (2*axis))
    result = np.zeros(len(values), dtype=np.uint32)
    result[safe] = clear
    return result


def check_edge_cases(device):
    # Closed cube of six faces. Its centre misses every face by more than
    # the requested radius, but no ray can escape. Touching is never accepted.
    box = np.array([[-1., -1., -1.], [1., 1., 1.]])
    faces = []
    for axis in range(3):
        for side in range(2):
            f = box.copy()
            f[:, axis] = box[side, axis]
            faces.append(f)
    faces = np.array(faces)
    gpu = _Screen(device, _tree(faces))
    m = LIMIT / SCALE
    r = 32767 / SCALE
    values = np.array([[0, 0, 0, .25], [1, 0, 0, 0], [2, 0, 0, 1],
                       [2-1/SCALE, 0, 0, 1], [2+1/SCALE, 0, 0, 1],
                       [1+3/SCALE, 1+4/SCALE, 0, 5/SCALE],
                       [1+r, 1+r, 1+r, r], [m, -m, m, r],
                       [m+1, 0, 0, 0], [-m, 0, 0, r+1],
                       [2, 0, 0, np.nextafter(1., 0.)]])
    actual = gpu.dispatch(_pack(values))
    np.testing.assert_array_equal(actual, reference(faces, values))
    np.testing.assert_array_equal(actual != 0, [0, 0, 0, 0, 1, 0, 1, 1, 0, 0, 0])
    if _tree(faces + 2*m) is not None:
        raise RuntimeError("out-of-grid tree accepted")
    # Artificial nonuniform and overlapping boxes test early subtree exits.
    rng = np.random.default_rng(83)
    low = rng.uniform(-1, 1, size=(67, 3))
    boxes = np.stack([low, low + rng.uniform(0, .2, size=low.shape)], axis=1)
    values = rng.uniform(-1.5, 1.5, size=(1025, 4))
    values[:, 3] = rng.uniform(0, .15, len(values))
    np.testing.assert_array_equal(_Screen(device, _tree(boxes)).dispatch(_pack(values)),
                                  reference(boxes, values))


def probes(boxes):
    """Half padded box, a quarter unpadded, a quarter close to a box plane."""
    rng = np.random.default_rng(20261226)
    a, b = boxes[:, 0].min(axis=0), boxes[:, 1].max(axis=0)
    span = b-a
    points = rng.uniform(a-.25*span, b+.25*span, (BATCH, 3))
    points[1::4] = rng.uniform(a, b, (BATCH//4, 3))
    choice = boxes[rng.integers(len(boxes), size=BATCH//4)]
    near = rng.uniform(choice[:, 0], choice[:, 1])
    rows = np.arange(len(near))
    axis = rng.integers(3, size=len(near))
    near[rows, axis] = choice[rows, rng.integers(2, size=len(near)), axis]
    near[rows, axis] += span[axis] * rng.uniform(-.01, .01, len(near))
    points[3::4] = near
    return np.column_stack((points, rng.uniform(0, min(2., .03*max(span)), BATCH)))


def flange_distance(points):
    """Independent nominal signed distance for field_flange, in millimetres."""
    x, y, z = points.T
    z = abs(z)
    r = np.hypot(x, y)
    bolt = np.hypot(abs(x)-15, abs(y)-15)
    # Distances to the four cylindrical wall families include the end circles.
    d = np.minimum.reduce([
        np.hypot(r-28, np.maximum(z-4, 0)), np.hypot(r-8, np.maximum(z-9, 0)),
        np.hypot(r-15, np.maximum(4-z, np.maximum(z-9, 0))),
        np.hypot(bolt-2.5, np.maximum(z-4, 0))])
    # Outside a flat cap's footprint, its rim already appears above.
    flange = (r >= 15) & (r <= 28) & (bolt >= 2.5)
    hub = (r >= 8) & (r <= 15)
    d = np.where(flange, np.minimum(d, abs(z-4)), d)
    d = np.where(hub, np.minimum(d, abs(z-9)), d)
    return np.where((flange & (z < 4)) | (hub & (z < 9)), -d, d)


def timed(fn, repeats):
    times = []
    fn()
    for _ in range(repeats):
        start = perf_counter()
        reply = fn()
        times.append(1000*(perf_counter()-start))
    return reply, median(times)


def compare(session, count, flange, repeats, block):
    gpu = session._gpu
    if gpu is None:
        raise ValueError("geometry exceeds fixed-point range")
    boxes = session.boxes
    values = probes(boxes)
    cells = _pack(values)

    def raw():
        return np.concatenate([gpu.dispatch(cells[i:i+gpu.capacity])
                               for i in range(0, len(cells), gpu.capacity)])

    masks, gpu_ms = timed(raw, 11)
    np.testing.assert_array_equal(masks, reference(boxes, values))
    # How much does the face hierarchy buy beyond a single enclosing box?
    root = np.array([[boxes[:, 0].min(axis=0), boxes[:, 1].max(axis=0)]])
    simple = reference(root, values)
    if np.any((simple != 0) & (masks == 0)):
        raise RuntimeError("lost a root exclusion")
    print(f"{len(boxes)} faces, {len(values)} masks matched, "
          f"{np.count_nonzero(masks)} separated vs {np.count_nonzero(simple)} root only, "
          f"prepacked GPU {gpu_ms:.3f} ms")

    if flange:
        truth = flange_distance(values[:, :3])
        if np.any((masks != 0) & (truth <= values[:, 3])):
            raise RuntimeError("flange geometry contradicts GPU result")
        print(f"analytic flange check: {np.count_nonzero(truth > values[:, 3])} above threshold")

    # Compare the mixed batch with an all-CPU replay at exactly the same f64 sites.
    p = values[:count]
    budget = 2_000_000_000
    both, mixed_ms = timed(lambda: session.batch(p, budget=budget), repeats)
    cpu, cpu_ms = timed(lambda: session.replay(p[:, :3], budget=budget), repeats)
    np.testing.assert_array_equal(both.rays, masks[:count])
    done = both.status == SEPARATED
    np.testing.assert_array_equal(done, both.rays != 0)
    np.testing.assert_array_equal(both.status[~done], cpu.status[~done])
    np.testing.assert_array_equal(both.distance[~done].view("<u8"), cpu.distance[~done].view("<u8"))
    if np.any(done & (cpu.status == ESTIMATE) & (cpu.distance <= p[:, 3])):
        raise RuntimeError("native estimate contradicts GPU result")
    if flange:
        valid = cpu.status == ESTIMATE
        np.testing.assert_allclose(cpu.distance[valid], truth[:count][valid], atol=1e-8, rtol=0)
    print(f"{count} queries: {done.sum()} separated, CPU replay "
          f"{(both.status == ESTIMATE).sum()} estimates, "
          f"{(both.status == UNDECIDED).sum()} undecided, "
          f"{(both.status == UNSUPPORTED).sum()} unsupported; "
          f"mixed {mixed_ms:.3f} ms / {both.cpu_work} units, "
          f"all native {cpu_ms:.3f} ms / {cpu.cpu_work} units")

    if session.planes is not None:
        from check_planes import compare_planes
        compare_planes(session, values, cpu, repeats, timed, block)

    # One partial group with a pre-cancelled job, then cancellation after dispatch.
    for replies in [(True,), (False, False, True)]:
        poll = iter(replies)
        try:
            session.batch(p[:1], budget=budget, cancelled=lambda: next(poll))
        except CancelledError:
            continue
        raise RuntimeError("cancellation ignored")
    if len(session.batch(p[:0], budget=0).rays):
        raise RuntimeError("unexpected result for empty batch")
    # The same point with an oversized threshold must always visit the worker.
    above_limit = p[:1].copy()
    above_limit[:, 3] = 32.
    replayed = session.batch(above_limit, budget=budget)
    np.testing.assert_array_equal(replayed.status, cpu.status[:1])
    np.testing.assert_array_equal(replayed.distance, cpu.distance[:1])
    for invalid in [-1., float("nan"), float("inf")]:
        above_limit[:, 3] = invalid
        try:
            session.batch(above_limit, budget=budget)
        except ValueError:
            continue
        raise RuntimeError("invalid radius accepted")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("worker", type=Path)
    parser.add_argument("step", type=Path)
    parser.add_argument("--flange", action="store_true", help="only for the field_flange fixture")
    parser.add_argument("--planes", action="store_true", help="also check signed plane projections")
    parser.add_argument("--block", action="store_true", help="check the AP203 block.stp fixture")
    parser.add_argument("--count", type=int, default=1025, help="native comparison size")
    parser.add_argument("--repeats", type=int, default=3, help="warm mixed and native repetitions")
    args = parser.parse_args()
    if not 1 <= args.count <= BATCH or args.repeats < 1:
        parser.error("count must be 1..65536 and repeats must be positive")
    device = get_default_device()
    print(device.adapter.info)
    check_edge_cases(device)
    print("edge cases and randomized hierarchy passed")
    with open_step(device, args.worker.resolve(), args.step, planes=args.planes or args.block) as session:
        compare(session, args.count, args.flange, args.repeats, args.block)


if __name__ == "__main__":
    main()
