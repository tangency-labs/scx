# Written for solidcorex. Apache-2.0.
"""Sampled vertical cutter preview. A missed sample does not establish clearance."""
from concurrent.futures import CancelledError
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from struct import pack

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
    band: float  # Field units, not a spatial tolerance.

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

    def uniform(self, radius):
        if type(radius) is not int or not 0 <= radius <= self.halo:
            raise ValueError("radius in samples must fit the halo")
        return pack("<4I6fI4x", self.width, self.height, self.layers, self.halo,
                    self.x, self.y, self.top, self.pitch, self.step_down, self.band, radius)


class Roughing:
    """One trusted SCX shader and fixed grid. Reuse columns across radius changes."""

    def __init__(self, device, shader, grid):
        self.work_per_point = work_per_point(shader)
        self.device = device
        self._grid = grid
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

        def stage(name, width, height, depth=1):
            pipeline = device.create_compute_pipeline(
                layout="auto", compute={"module": module, "entry_point": name})
            group = device.create_bind_group(
                layout=pipeline.get_bind_group_layout(0),
                entries=[{"binding": i, "resource": {"buffer": buf}}
                         for i, buf in enumerate((self.uniform, self.columns, self.output), start=4)])
            return pipeline, group, (width + 7) // 8, (height + 7) // 8, depth

        self._sample = stage("sample_columns", w, h, grid.layers)
        self._reduce = stage("footprint", grid.width, grid.height)

    def run(self, radius, *, refresh=False, budget=None, cancelled=None):
        """Return row-major packed depths. Budget covers new field evaluations only."""
        def poll():
            if cancelled is not None and cancelled():
                raise CancelledError()

        poll()
        data = self._grid.uniform(radius)
        sample = refresh or not self._resident
        if sample and budget is not None:
            budget._admit(self._grid.count, self.work_per_point)
        encoder = self.device.create_command_encoder()
        if sample:
            self._resident = False
            encoder.clear_buffer(self.columns)
            encoder.clear_buffer(self.output, 0, 4)
        stages = (self._sample, self._reduce) if sample else (self._reduce,)
        for pipeline, group, x, y, z in stages:
            compute = encoder.begin_compute_pass()
            compute.set_pipeline(pipeline)
            compute.set_bind_group(0, group)
            compute.dispatch_workgroups(x, y, z)
            compute.end()
        encoder.copy_buffer_to_buffer(self.output, 0, self.staging, 0, self.size)
        poll()
        self.device.queue.write_buffer(self.uniform, 0, data)
        self.device.queue.submit([encoder.finish()])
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
