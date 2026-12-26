# Written for solidcorex. Apache-2.0.
"""Threshold filter for a single raw STEP body. No tool or motion model."""
from concurrent.futures import CancelledError
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from struct import pack, unpack
from subprocess import PIPE, Popen

import numpy as np
import wgpu


# Power of two, so scaling a finite in-range binary64 coordinate is exact.
SCALE = 1024
LIMIT = 2**28
BATCH = 65_536
ESTIMATE, UNDECIDED, UNSUPPORTED, SEPARATED = range(4)


@dataclass
class Reply:
    """One status per input. Only ESTIMATE carries a numerical distance."""

    status: np.ndarray
    distance: np.ndarray
    rays: np.ndarray
    cpu_work: int


def _check(a, width):
    if a.ndim != 2 or a.shape[1] != width or len(a) > BATCH or not np.isfinite(a).all():
        raise ValueError(f"expected at most {BATCH} finite rows of width {width}")


def _tree(boxes):
    """One box per leaf, internal boxes are exact integer unions."""
    if (boxes.ndim != 3 or boxes.shape[1:] != (2, 3) or not 1 <= len(boxes) <= BATCH
            or not np.isfinite(boxes).all() or np.any(boxes[:, 0] > boxes[:, 1])):
        raise ValueError("invalid face enclosures")
    if np.any(np.abs(boxes) > LIMIT / SCALE):
        return None  # Disable screening for the entire snapshot.
    low = np.floor(boxes[:, 0] * SCALE).astype(np.int32)
    high = np.ceil(boxes[:, 1] * SCALE).astype(np.int32)
    rows = np.empty((2 * len(boxes) - 1, 8), dtype="<i4")

    def build(i, ids):
        a, b = low[ids].min(axis=0), high[ids].max(axis=0)
        end = i + 2 * len(ids) - 1
        rows[i] = (*a, end, *b, len(ids) == 1)
        if len(ids) > 1:
            axis = (b - a).argmax()
            ids = ids[np.argsort(low[ids, axis] + high[ids, axis], kind="stable")]
            mid = len(ids) // 2
            build(i + 1, ids[:mid])
            build(i + 2 * mid, ids[mid:])

    build(0, np.arange(len(boxes)))
    return rows


def _pack(values):
    """Out-of-grid queries carry radius -1, forcing CPU replay."""
    cells = np.zeros(values.shape, dtype="<i4")
    cells[:, 3] = -1
    valid = (np.abs(values[:, :3]) <= LIMIT / SCALE).all(axis=1)
    valid &= values[:, 3] <= 32767 / SCALE
    cells[valid, :3] = np.floor(values[valid, :3] * SCALE)
    cells[valid, 3] = np.ceil(values[valid, 3] * SCALE)
    return cells


class _Screen:
    def __init__(self, device, tree):
        self.device = device
        source = Path(__file__).with_name("filter.wgsl").read_text(encoding="utf-8")
        self.pipeline = device.create_compute_pipeline(
            layout="auto", compute={"module": device.create_shader_module(code=source),
                                    "entry_point": "main"})
        usage = wgpu.BufferUsage
        # Bound node visits per dispatch even if no subtree can be skipped.
        self.capacity = min(BATCH, 2**24 // len(tree))
        self.nodes = device.create_buffer_with_data(data=tree, usage=usage.STORAGE)
        self.points = device.create_buffer(
            size=16*self.capacity, usage=usage.STORAGE | usage.COPY_DST)
        self.masks = device.create_buffer(
            size=4*self.capacity, usage=usage.STORAGE | usage.COPY_SRC)
        self.staging = device.create_buffer(
            size=4*self.capacity, usage=usage.MAP_READ | usage.COPY_DST)

    def dispatch(self, cells):
        n = len(cells)
        if not 0 < n <= self.capacity:
            raise ValueError("invalid dispatch size")
        group = self.device.create_bind_group(
            layout=self.pipeline.get_bind_group_layout(0),
            entries=[{"binding": 0, "resource": {"buffer": self.nodes}},
                     {"binding": 1, "resource": {"buffer": self.points, "size": 16*n}},
                     {"binding": 2, "resource": {"buffer": self.masks}}])
        self.device.queue.write_buffer(self.points, 0, cells)
        encoder = self.device.create_command_encoder()
        compute = encoder.begin_compute_pass()
        compute.set_pipeline(self.pipeline)
        compute.set_bind_group(0, group)
        compute.dispatch_workgroups((n + 63) // 64)
        compute.end()
        encoder.copy_buffer_to_buffer(self.masks, 0, self.staging, 0, 4*n)
        self.device.queue.submit([encoder.finish()])
        self.staging.map_sync(wgpu.MapMode.READ, 0, 4*n)
        try:
            data = self.staging.read_mapped(0, 4*n, copy=True)
        finally:
            self.staging.unmap()
        return np.frombuffer(data, dtype="<u4")


def _read(stream, length):
    data = stream.read(length)
    if len(data) != length:
        raise RuntimeError("incomplete STEP worker response")
    return data


def _poll(cancelled):
    if cancelled is not None and cancelled():
        raise CancelledError()


class Session:
    """One worker owns the source throughout. Use open_step to construct."""

    def __init__(self, device, worker):
        self._worker = worker
        magic, n = unpack("<4sI", _read(worker.stdout, 8))
        if magic != b"SBF1" or not 1 <= n <= BATCH:
            raise ValueError("invalid STEP face header")
        self.boxes = np.frombuffer(_read(worker.stdout, 48*n), dtype="<f8").reshape(n, 2, 3)
        tree = _tree(self.boxes)
        self._gpu = None if tree is None else _Screen(device, tree)

    def replay(self, xyz, *, budget):
        """Query only the native field at the original binary64 positions."""
        points = np.asarray(xyz, dtype="<f8")
        _check(points, 3)
        n = len(points)
        self._worker.stdin.write(pack("<IQ", n, budget) + points.tobytes())
        self._worker.stdin.flush()
        work, = unpack("<Q", _read(self._worker.stdout, 8))
        data = np.frombuffer(_read(self._worker.stdout, 9*n), dtype=[("tag", "u1"), ("d", "<f8")])
        if np.any(data["tag"] > UNSUPPORTED) or work > budget:
            raise RuntimeError("invalid STEP worker response")
        return Reply(data["tag"], np.where(data["tag"] == ESTIMATE, data["d"], np.nan),
                     np.zeros(n, dtype="<u4"), work)

    def batch(self, xyzr, *, budget, cancelled=None):
        """Rows are original x, y, z and nonnegative threshold in local mm."""
        _poll(cancelled)
        if self._worker.stdin.closed:
            raise RuntimeError("STEP session closed")
        values = np.array(xyzr, dtype="<f8", order="C", copy=True)
        _check(values, 4)
        if (values[:, 3] < 0).any() or type(budget) is not int or not 0 <= budget < 2**64:
            raise ValueError("invalid threshold or CPU work budget")
        n = len(values)
        rays = np.zeros(n, dtype="<u4")
        if self._gpu is not None:
            cells = _pack(values)
            step = self._gpu.capacity
            for start in range(0, n, step):
                _poll(cancelled)
                rays[start:start+step] = self._gpu.dispatch(cells[start:start+step])
        _poll(cancelled)
        if np.any(rays > 63):
            raise RuntimeError("invalid GPU direction mask")
        status = np.full(n, SEPARATED, dtype="u1")
        distances = np.full(n, np.nan)
        work = 0
        pending = rays == 0
        if pending.any():
            reply = self.replay(values[pending, :3], budget=budget)
            status[pending] = reply.status
            distances[pending] = reply.distance
            work = reply.cpu_work
        _poll(cancelled)
        return Reply(status, distances, rays, work)


@contextmanager
def open_step(device, executable, path):
    """Tie the GPU upload and the fallback worker to one immutable snapshot."""
    with Popen([executable, path], stdin=PIPE, stdout=PIPE) as worker:
        try:
            yield Session(device, worker)
        finally:
            worker.stdin.close()
        if worker.wait():
            raise RuntimeError("STEP worker failed")
