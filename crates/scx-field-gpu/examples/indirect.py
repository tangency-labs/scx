# Written for solidcorex. Apache-2.0.
"""Optional WebGPU control for fixed-cost field evaluation in logical order."""
from array import array
from concurrent.futures import CancelledError

import wgpu

from host import Batch, Preview, Unsupported


class QueuedPreview(Preview):
    """Explicitly select one reservation pass and one indirect pass per chunk."""

    def _compile(self, shader):
        if self.device.limits["max-storage-buffers-per-shader-stage"] < 3:
            raise Unsupported("queued preview requires three storage bindings")
        self.capacity = min(self.capacity, 65536)
        self.reserve = self.device.create_compute_pipeline(
            layout="auto", compute={"module": shader, "entry_point": "reserve"})
        self.pipeline = self.device.create_compute_pipeline(
            layout="auto", compute={"module": shader, "entry_point": "queued"})

    def batch(self, count, *, available=None):
        """Diagnostic access to the exact affordable prefix of a single chunk."""
        if not 0 < count <= self.capacity:
            raise Unsupported("invalid queued batch size")
        if available is None:
            available = count * self.work_per_point
        if type(available) is not int or not 0 <= available < 2**32:
            raise ValueError("chunk budget must fit in u32")
        chunk = QueuedBatch(self, count)
        chunk.initialize(available)
        return chunk


class QueuedBatch(Batch):
    """A single input range. Its reservation and stop word survive until read."""

    def _bind(self):
        device = self.preview.device
        usage = wgpu.BufferUsage
        self.job = device.create_buffer(
            size=256, usage=usage.STORAGE | usage.COPY_DST | usage.COPY_SRC)
        self.args = device.create_buffer(size=12, usage=usage.STORAGE | usage.INDIRECT)

        def group(pipeline, first, buffers):
            return device.create_bind_group(
                layout=pipeline.get_bind_group_layout(0),
                entries=[{"binding": i, "resource": {"buffer": buf}}
                         for i, buf in enumerate(buffers, first)])

        self.setup = group(self.preview.reserve, 2, (self.job, self.args))
        self.group = group(self.preview.pipeline, 0, (self.points, self.samples, self.job))

    def initialize(self, available):
        self.available = available
        self.preview.device.queue.write_buffer(self.job, 0, array("I", [self.count, available]))

    def request_stop(self):
        """Ordered before future submissions. The host must still poll cancellation."""
        self.preview.device.queue.write_buffer(self.job, 128, array("I", [1]))

    def dispatch(self):
        device = self.preview.device
        command = device.create_command_encoder()
        setup = command.begin_compute_pass()
        setup.set_pipeline(self.preview.reserve)
        setup.set_bind_group(0, self.setup)
        setup.dispatch_workgroups(1)
        setup.end()
        compute = command.begin_compute_pass()
        compute.set_pipeline(self.preview.pipeline)
        compute.set_bind_group(0, self.group)
        compute.dispatch_workgroups_indirect(self.args, 0)
        compute.end()
        device.queue.submit([command.finish()])

    def read(self):
        """Expose only the verified prefix. Reject stopped or invalid chunks."""
        state = self.preview.device.queue.read_buffer(self.job).cast("I")
        if state[32] == 1:
            raise CancelledError()
        if state[32]:
            raise Unsupported("device rejected a field sample")
        units = self.preview.work_per_point
        cutoff = min(self.count, self.available // units)
        if state[2] != cutoff or state[3] != cutoff * units:
            raise RuntimeError("device reservation disagrees with host")
        if not cutoff:
            return array("f")
        return self.preview.device.queue.read_buffer(self.samples, 0, cutoff * 4).cast("f")
