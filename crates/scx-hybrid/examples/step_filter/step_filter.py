# Written for solidcorex. Apache-2.0.
"""Device filters for a single raw STEP body. No tool or motion model."""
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
ESTIMATE, UNDECIDED, UNSUPPORTED, SEPARATED, PLANAR = range(5)


@dataclass
class Reply:
    """One status per input. Only ESTIMATE carries a numerical distance."""

    status: np.ndarray
    distance: np.ndarray
    rays: np.ndarray
    cpu_work: int


@dataclass
class DistanceReply:
    """Only PLANAR rows have a bounded distance, projection and outward normal."""

    status: np.ndarray
    distance: np.ndarray
    bounds: np.ndarray
    slot: np.ndarray
    projection: np.ndarray
    normal: np.ndarray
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
        rows[i] = (*a, end, *b, ids[0] + 1 if len(ids) == 1 else 0)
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


class BudgetExhausted(RuntimeError):
    """No results returned. Row is the zero-based index in the original input."""

    def __init__(self, budget, used, row):
        self.budget, self.used, self.row = budget, used, row
        super().__init__(f"STEP replay budget {budget} exhausted at row {row}, charged {used}")


class _DeviceMismatch(RuntimeError):
    pass


def _known_cases():
    # Closed cube of six faces. Its centre misses every face by more than
    # the requested radius, but no ray can escape. Touching is never accepted.
    box = np.array([[-1., -1., -1.], [1., 1., 1.]])
    faces = []
    tiles = np.zeros((6, 14), dtype="<i4")
    for axis in range(3):
        for side in range(2):
            f = box.copy()
            f[:, axis] = box[side, axis]
            t = tiles[len(faces)]
            t[:6] = [(axis+1)*(2*side-1), (axis+1) % 3, -SCALE, -SCALE, SCALE//8, SCALE//8]
            # Leave the boundary tiles clear, mark the middle 14 by 14.
            t[6:] = [0x7ffe0000] + [0x7ffe7ffe]*6 + [0x7ffe]
            faces.append(f)
    faces = np.array(faces)
    m = LIMIT / SCALE
    r = 32767 / SCALE
    values = np.array([[0, 0, 0, .25], [1, 0, 0, 0], [2, 0, 0, 1],
                       [2-1/SCALE, 0, 0, 1], [2+1/SCALE, 0, 0, 1],
                       [1+3/SCALE, 1+4/SCALE, 0, 5/SCALE],
                       [1+r, 1+r, 1+r, r], [m, -m, m, r],
                       [m+1, 0, 0, 0], [-m, 0, 0, r+1],
                       [2, 0, 0, np.nextafter(1., 0.)],
                       [-2, 0, 0, 0], [2, 0, 0, 0], [0, -2, 0, 0],
                       [0, 2, 0, 0], [0, 0, -2, 0], [0, 0, 2, 0],
                       [.75, 0, .75, 0], [.99, 0, .95, 0],
                       [-.75, 0, 0, 0], [.75, 0, 0, 0], [0, -.75, 0, 0],
                       [0, .75, 0, 0], [0, 0, -.75, 0], [0, 0, .75, 0]])
    masks = [0, 0, 0, 0, 61, 0, 63, 63, 0, 0, 0, 62, 61, 59, 55, 47, 31] + [0]*8
    slots = [0]*19 + [1, 2, 3, 4, 5, 6]
    return faces, tiles, values, masks, slots


class _Screen:
    def __init__(self, device, tree, tiles=None):
        self.device = device
        source = Path(__file__).with_name("filter.wgsl").read_text(encoding="utf-8")
        if tiles is not None:
            source += Path(__file__).with_name("planes.wgsl").read_text(encoding="utf-8")
        module = device.create_shader_module(code=source)

        def compile_entry(entry):
            return device.create_compute_pipeline(
                layout="auto", compute={"module": module, "entry_point": entry})

        self.pipeline = compile_entry("main")
        usage = wgpu.BufferUsage
        if tiles is not None:
            self.projection = compile_entry("distance_slots")
        # Bound node visits per dispatch even if no subtree can be skipped.
        self.capacity = min(BATCH, 2**24 // len(tree))
        self.points = device.create_buffer(
            size=16*self.capacity, usage=usage.STORAGE | usage.COPY_DST)
        self.masks = device.create_buffer(
            size=4*self.capacity, usage=usage.STORAGE | usage.COPY_SRC)
        self.staging = device.create_buffer(
            size=4*self.capacity, usage=usage.MAP_READ | usage.COPY_DST)

        # Exercise the session's own pipelines and readback buffers before
        # installing the actual tree. Compare whole masks, not just yes/no.
        faces, checks, values, masks, slots = _known_cases()
        self._upload(_tree(faces), checks if tiles is not None else None)
        if not np.array_equal(self.dispatch(_pack(values)), masks):
            raise _DeviceMismatch("threshold startup test failed")
        if tiles is not None:
            values[:, 3] = 0
            if not np.array_equal(self.dispatch(_pack(values), planes=True), slots):
                raise _DeviceMismatch("projection startup test failed")
        self._upload(tree, tiles)

    def _upload(self, tree, tiles):
        usage = wgpu.BufferUsage.STORAGE
        self.nodes = self.device.create_buffer_with_data(data=tree, usage=usage)
        if tiles is not None:
            self.tiles = self.device.create_buffer_with_data(
                data=np.ascontiguousarray(tiles), usage=usage)

    def dispatch(self, cells, *, planes=False):
        n = len(cells)
        if not 0 < n <= self.capacity:
            raise ValueError("invalid dispatch size")
        entries = [{"binding": 0, "resource": {"buffer": self.nodes}},
                   {"binding": 1, "resource": {"buffer": self.points, "size": 16*n}},
                   {"binding": 2, "resource": {"buffer": self.masks}}]
        if planes:
            entries.append({"binding": 3, "resource": {"buffer": self.tiles}})
        pipeline = self.projection if planes else self.pipeline
        group = self.device.create_bind_group(
            layout=pipeline.get_bind_group_layout(0), entries=entries)
        self.device.queue.write_buffer(self.points, 0, cells)
        encoder = self.device.create_command_encoder()
        compute = encoder.begin_compute_pass()
        compute.set_pipeline(pipeline)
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

    def __init__(self, device, worker, planes):
        self._worker = worker
        magic, n = unpack("<4sI", _read(worker.stdout, 8))
        if (magic, n) != (b"SBN2", 0) and (
                magic != (b"SFP2" if planes else b"SBF2") or not 1 <= n <= BATCH):
            raise ValueError("invalid STEP face header")
        self.boxes = np.frombuffer(_read(worker.stdout, 48*n), dtype="<f8").reshape(n, 2, 3)
        tree = _tree(self.boxes) if n else None
        self.planes = None
        tiles = None
        if planes:
            self.planes = np.frombuffer(_read(worker.stdout, 64*n),
                                        dtype=[("tiles", "<i4", 14), ("offset", "<f8")])
            tiles = self.planes["tiles"]
        self._gpu = None
        self.disabled_reason = None
        if not n:
            self.disabled_reason = "face enclosure unavailable or trim outside domain"
        elif tree is None:
            self.disabled_reason = "geometry exceeds fixed-point range"
        else:
            try:
                self._gpu = _Screen(device, tree, tiles)
            except _DeviceMismatch as error:
                self.disabled_reason = str(error)

    def replay(self, xyz, *, budget):
        """Query only the native field at the original binary64 positions."""
        points = np.asarray(xyz, dtype="<f8")
        _check(points, 3)
        if type(budget) is not int or not 0 <= budget < 2**64:
            raise ValueError("invalid CPU work budget")
        n = len(points)
        self._worker.stdin.write(pack("<IQ", n, budget) + points.tobytes())
        self._worker.stdin.flush()
        tag, work = unpack("<BQ", _read(self._worker.stdout, 9))
        if tag == 1:
            row, = unpack("<I", _read(self._worker.stdout, 4))
            if row >= n:
                raise RuntimeError("invalid STEP exhaustion index")
            raise BudgetExhausted(budget, work, row)
        if tag != 0:
            raise RuntimeError("invalid STEP batch status")
        data = np.frombuffer(_read(self._worker.stdout, 9*n), dtype=[("tag", "u1"), ("d", "<f8")])
        if np.any(data["tag"] > UNSUPPORTED) or work > budget:
            raise RuntimeError("invalid STEP worker response")
        return Reply(data["tag"], np.where(data["tag"] == ESTIMATE, data["d"], np.nan),
                     np.zeros(n, dtype="<u4"), work)

    def _run(self, values, budget, cancelled, planes):
        if self._worker.stdin.closed:
            raise RuntimeError("STEP session closed")
        _check(values, 4)
        if (values[:, 3] < 0).any() or type(budget) is not int or not 0 <= budget < 2**64:
            raise ValueError("invalid threshold or CPU work budget")
        n = len(values)
        hits = np.zeros(n, dtype="<u4")
        if self._gpu is not None:
            cells = _pack(values)
            step = self._gpu.capacity
            for start in range(0, n, step):
                _poll(cancelled)
                hits[start:start+step] = self._gpu.dispatch(cells[start:start+step], planes=planes)
        _poll(cancelled)
        if np.any(hits > (len(self.boxes) if planes else 63)):
            raise RuntimeError("invalid GPU result")
        status = np.full(n, PLANAR if planes else SEPARATED, dtype="u1")
        distances = np.full(n, np.nan)
        work = 0
        pending = hits == 0
        if pending.any():
            try:
                reply = self.replay(values[pending, :3], budget=budget)
            except BudgetExhausted as error:
                row = int(np.flatnonzero(pending)[error.row])
                raise BudgetExhausted(budget, error.used, row) from None
            status[pending] = reply.status
            distances[pending] = reply.distance
            work = reply.cpu_work
        _poll(cancelled)
        return status, distances, hits, work

    def batch(self, xyzr, *, budget, cancelled=None):
        """Rows are original x, y, z and nonnegative threshold in local mm."""
        _poll(cancelled)
        values = np.array(xyzr, dtype="<f8", order="C", copy=True)
        return Reply(*self._run(values, budget, cancelled, False))

    def distance(self, xyz, *, budget, cancelled=None):
        """Try unique plane projections, then replay every other row."""
        _poll(cancelled)
        if self.planes is None:
            raise ValueError("open_step requires planes=True for distance batches")
        points = np.asarray(xyz, dtype="<f8")
        _check(points, 3)
        n = len(points)
        values = np.column_stack((points, np.zeros(n)))
        status, distance, slot, work = self._run(values, budget, cancelled, True)
        bounds = np.full((n, 2), np.nan)
        projection = np.full((n, 3), np.nan)
        normal = np.full((n, 3), np.nan)
        rows = np.flatnonzero(slot)
        faces = self.planes[slot[rows] - 1]
        direction = faces["tiles"][:, 0]
        axis = abs(direction) - 1
        if np.any((axis < 0) | (axis > 2)):
            raise RuntimeError("invalid GPU plane slot")
        # Each accepted row needs one f64 subtraction and an exact sign.
        d = (values[rows, axis] - faces["offset"]) * np.sign(direction)
        distance[rows] = d
        bounds[rows, 0] = np.nextafter(d, -np.inf)
        bounds[rows, 1] = np.nextafter(d, np.inf)
        projection[rows] = values[rows, :3]
        projection[rows, axis] = faces["offset"]
        normal[rows] = 0.
        normal[rows, axis] = np.sign(direction)
        _poll(cancelled)
        return DistanceReply(status, distance, bounds, slot, projection, normal, work)


@contextmanager
def open_step(device, executable, path, *, planes=False):
    """Tie the GPU upload and the fallback worker to one immutable snapshot."""
    # Keep a relative filename distinct from the worker benchmark switch.
    command = [executable, Path(path).absolute()]
    if planes:
        command.append("--planes")
    with Popen(command, stdin=PIPE, stdout=PIPE) as worker:
        try:
            yield Session(device, worker, planes)
        finally:
            worker.stdin.close()
        if worker.wait():
            raise RuntimeError("STEP worker failed")
