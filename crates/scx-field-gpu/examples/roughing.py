# Written for solidcorex. Apache-2.0.
"""Sampled vertical cutter preview. A missed sample does not establish clearance."""
from concurrent.futures import CancelledError
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from struct import pack
from threading import Lock

import wgpu

from host import Unsupported, work_per_point


@dataclass(frozen=True)
class Grid:
    """XY origin at the first displayed centre, top Z, positive spacings in mm."""

    width: int
    height: int
    layers: int
    halo: int
    x: float
    y: float
    top: float
    pitch: float
    step_down: float
    band: float  # Field units, not a spatial tolerance. Must exceed the f32 error for "inside" to hold.

    @property
    def shape(self):
        return self.width + 2 * self.halo, self.height + 2 * self.halo

    @property
    def count(self):
        w, h = self.shape
        return w * h * self.layers

    def __post_init__(self):
        if (any(type(n) is not int or not 1 <= n <= 65535
                for n in (self.width, self.height, self.layers))
                or type(self.halo) is not int or not 0 <= self.halo <= 32):
            raise ValueError("invalid grid or halo")
        if (self.count > 2**22
                or self.width * self.height * (2*self.halo + 1)**2 > 2**28):
            raise Unsupported("preview exceeds sample or footprint work cap")
        if (any(not isfinite(a) or abs(a) > 1e30 or 0 < abs(a) < 2**-126
                for a in (self.x, self.y, self.top, self.pitch, self.step_down, self.band))
                or self.pitch <= 0 or self.step_down <= 0 or self.band < 0):
            raise ValueError("invalid preview coordinates, step or band")

    def square(self, radius):
        if type(radius) is not int or not 0 <= radius <= self.halo:
            raise ValueError("radius in samples must fit the halo")
        return (2*radius + 1)**2

    def uniform(self, radius, start=0):
        self.square(radius)
        return pack("<4I6fII", self.width, self.height, self.layers, self.halo,
                    self.x, self.y, self.top, self.pitch, self.step_down, self.band, radius, start)


def slabs(grid, radius, sample):
    """Flatten XYZ so even a single large layer splits. Only the tail pads."""
    if sample:
        for start in range(0, grid.count, 65536):
            yield True, start, min(65536, grid.count - start)
    # Bound footprint submissions by both centre count and loop iterations.
    square = grid.square(radius)
    step = min(65536, 64 * (2**24 // (64 * square)))
    total = grid.width * grid.height
    for start in range(0, total, step):
        yield False, start, min(step, total - start)


class Roughing:
    """One trusted SCX shader and fixed grid. Reuse columns across radius changes."""

    def __init__(self, device, shader, grid):
        self.work_per_point = work_per_point(shader)
        self.device = device
        self._grid = grid
        self._active = Lock()
        self._resident = False
        suffix = Path(__file__).with_suffix(".wgsl").read_text(encoding="utf-8")
        module = device.create_shader_module(code=shader + "\n" + suffix)
        usage = wgpu.BufferUsage
        w, h = grid.shape
        self.size = 4 * (1 + grid.width * grid.height)
        self.uniform = device.create_buffer(size=48, usage=usage.UNIFORM | usage.COPY_DST)
        self.columns = device.create_buffer(size=w*h*8, usage=usage.STORAGE | usage.COPY_DST)
        self.output = device.create_buffer(
            size=self.size, usage=usage.STORAGE | usage.COPY_SRC | usage.COPY_DST)
        self.staging = device.create_buffer(size=self.size, usage=usage.MAP_READ | usage.COPY_DST)

        def stage(name):
            pipeline = device.create_compute_pipeline(
                layout="auto", compute={"module": module, "entry_point": name})
            group = device.create_bind_group(
                layout=pipeline.get_bind_group_layout(0),
                entries=[{"binding": i, "resource": {"buffer": buf}}
                         for i, buf in enumerate((self.uniform, self.columns, self.output), start=4)])
            return pipeline, group

        self._sample = stage("sample_columns")
        self._reduce = stage("footprint")

    def run(self, radius, *, refresh=False, budget=None, footprint_budget=None, cancelled=None):
        """Reserve the instance through readback, including cancellation callbacks."""
        if not self._active.acquire(blocking=False):
            raise RuntimeError("cutter preview already running on this instance")
        try:
            return self._run(radius, refresh, budget, footprint_budget, cancelled)
        finally:
            self._active.release()

    def _run(self, radius, refresh, budget, footprint_budget, cancelled):
        def poll():
            if cancelled is not None and cancelled():
                raise CancelledError()

        poll()
        grid = self._grid
        square = grid.square(radius)
        sample = refresh or not self._resident
        if sample and budget is not None:
            budget._admit(grid.count, self.work_per_point)
        if footprint_budget is not None:
            footprint_budget._admit(grid.width * grid.height, square)
        if sample:
            # Invalidate before any writes. A cancelled refresh must start over.
            self._resident = False
        queue = self.device.queue
        for field, start, count in slabs(grid, radius, sample):
            poll()
            encoder = self.device.create_command_encoder()
            if field and start == 0:
                encoder.clear_buffer(self.columns)
                encoder.clear_buffer(self.output, 0, 4)
            pipeline, group = self._sample if field else self._reduce
            compute = encoder.begin_compute_pass()
            compute.set_pipeline(pipeline)
            compute.set_bind_group(0, group)
            compute.dispatch_workgroups((count + 63) // 64)
            compute.end()
            last = not field and start + count == grid.width * grid.height
            if last:
                encoder.copy_buffer_to_buffer(self.output, 0, self.staging, 0, self.size)
            queue.write_buffer(self.uniform, 0, grid.uniform(radius, start))
            queue.submit([encoder.finish()])
            if cancelled is not None and not last:
                # At most one slab outstanding when a caller can cancel.
                queue.on_submitted_work_done_sync()
        self.staging.map_sync(wgpu.MapMode.READ)
        try:
            poll()
            words = self.staging.read_mapped(copy=True).cast("I")
        finally:
            self.staging.unmap()
        if words[0]:
            raise Unsupported("field failure in sampled grid")
        self._resident = True
        return words[1:]
