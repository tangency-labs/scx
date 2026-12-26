# Written for solidcorex. Apache-2.0.
"""Independent flat scan and geometry checks for optional projection tiles."""
import numpy as np

from step_filter import ESTIMATE, PLANAR, LIMIT, SCALE, _pack


def reference(boxes, tiles, points):
    """Find the two smallest lower bounds over all faces, ignoring the tree."""
    safe = (np.abs(points) <= LIMIT / SCALE).all(axis=1)
    q = np.floor(points[safe] * SCALE).astype(np.int64)
    low = np.floor(boxes[:, 0] * SCALE).astype(np.int64)
    high = np.ceil(boxes[:, 1] * SCALE).astype(np.int64)
    best = np.full(len(q), 2**31, dtype=np.int64)
    second = best.copy()
    nearest = np.zeros(len(q), dtype=np.int64)
    for i, (a, b) in enumerate(zip(low, high, strict=True)):
        delta = abs(2*q + 1 - (a+b)) - (b-a+1)
        gap = np.maximum(0, delta.max(axis=1) // 2)
        nearest[gap < best] = i
        second = np.minimum(second, np.maximum(best, gap))
        best = np.minimum(gap, best)

    slots = np.zeros(len(q), dtype=np.uint32)
    for i, tile in enumerate(tiles):
        if not tile[0]:
            continue
        n, u = abs(tile[0])-1, tile[1]
        upper = np.maximum(high[i, n] - q[:, n], q[:, n]+1 - low[i, n])
        off = (q[:, n] > high[i, n]) | (q[:, n]+1 < low[i, n])
        rows = np.flatnonzero((nearest == i) & off & (upper < second))
        uv = (q[rows][:, [u, 3-u-n]] - tile[2:4]) // tile[4:6]
        valid = np.all((0 <= uv) & (uv < 16), axis=1)
        occupied = np.unpackbits(tile[6:].view("u1"), bitorder="little").reshape(16, 16)
        x, y = uv[valid].T
        slots[rows[valid][occupied[y, x] != 0]] = i+1
    result = np.zeros(len(points), dtype=np.uint32)
    result[safe] = slots
    return result


def block_truth(session, points, slots):
    """STEP Tools AP203 block.stp has half sizes (1.5, 2, 2.5) mm."""
    active = slots != 0
    if len(np.unique(slots[active])) != 6:
        raise RuntimeError("expected all six block faces")
    p = points[active]
    answer = session.distance(p, budget=0)
    half = np.array([1.5, 2., 2.5])
    # A selected row has exactly one nearest face with an interior foot.
    gaps = np.abs(p) - half
    index = gaps.argmax(axis=1)
    rows = np.arange(len(p))
    d = gaps[rows, index]
    gaps[rows, index] = -np.inf
    if np.any(gaps >= 0) or np.any(gaps.max(axis=1) >= d):
        raise RuntimeError("unexpected edge, corner or tie")
    normal = np.zeros_like(p)
    normal[rows, index] = np.sign(p[rows, index])
    projected = p.copy()
    projected[rows, index] = half[index] * normal[rows, index]
    np.testing.assert_array_equal(answer.normal, normal)
    np.testing.assert_array_equal(answer.projection, projected)
    np.testing.assert_array_equal(answer.distance, d)
    if not np.all((answer.bounds[:, 0] <= d) & (answer.bounds[:, 1] >= d)):
        raise RuntimeError("distance outside interval")
    # Medial axis, face, edge, corner and out-of-grid points must go back to the CPU.
    ties = [[0, 0, 0], [1.5, 0, 0], [1.5, 2, 0], [1.5, 2, 2.5], [LIMIT/SCALE + 1, 0, 0]]
    if np.any(session.distance(ties, budget=1_000_000).slot):
        raise RuntimeError("ambiguous block projection should have been replayed")


def compare_planes(session, values, cpu, repeats, timed, block):
    gpu = session._gpu
    cells = _pack(np.column_stack((values[:, :3], np.zeros(len(values)))))

    def raw():
        return np.concatenate([gpu.dispatch(cells[i:i+gpu.capacity], planes=True)
                               for i in range(0, len(cells), gpu.capacity)])

    slots, gpu_ms = timed(raw, 11)
    points = values[:, :3]
    expected = reference(session.boxes, session.planes["tiles"], points)
    np.testing.assert_array_equal(slots, expected)
    print(f"{len(slots)} plane slots matched, {np.count_nonzero(slots)} selected, "
          f"prepacked GPU {gpu_ms:.3f} ms")
    if block:
        block_truth(session, points, slots)
        print("block analytic projections, distances, normals and tie replay passed")

    count = len(cpu.status)
    reply, mixed_ms = timed(lambda: session.distance(points[:count], budget=2_000_000_000), repeats)
    chosen = reply.status == PLANAR
    np.testing.assert_array_equal(reply.slot, slots[:count])
    np.testing.assert_array_equal(chosen, reply.slot != 0)
    np.testing.assert_array_equal(reply.status[~chosen], cpu.status[~chosen])
    np.testing.assert_array_equal(reply.distance[~chosen].view("<u8"), cpu.distance[~chosen].view("<u8"))
    resolved = chosen & (cpu.status == ESTIMATE)
    np.testing.assert_allclose(reply.distance[resolved], cpu.distance[resolved], atol=1e-8, rtol=0)
    print(f"{count} queries: {chosen.sum()} projected, "
          f"{(reply.distance[chosen] < 0).sum()} negative, {resolved.sum()} also answered natively, "
          f"{count-chosen.sum()} replayed, mixed {mixed_ms:.3f} ms / {reply.cpu_work} units")
