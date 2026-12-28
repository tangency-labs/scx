# Written for solidcorex. Apache-2.0.
"""Optional wgpu-py host for scx-field-gpu; no device initialization on import."""
from array import array
from concurrent.futures import CancelledError
from math import isfinite
from re import fullmatch

import wgpu


class Unsupported(Exception):
    """The selected f32 preview backend cannot evaluate this job."""


class Exhausted(Exception):
    """The next point would exceed the caller's work limit."""


_U64_MAX = (1 << 64) - 1


class Budget:
    """A mutable scx-num style work counter shared by successive jobs."""

    def __init__(self, limit):
        if type(limit) is not int or not 0 <= limit <= _U64_MAX:
            raise ValueError("expected a u64 work limit")
        self.limit = limit
        self.used = 0

    def _admit(self, count, units):
        if not count:
            return
        # Record through the first refused point, independent of chunk size.
        if self.limit != _U64_MAX:
            count = min(count, max(0, self.limit - self.used) // units + 1)
        self.used = min(_U64_MAX, self.used + count * units)
        if self.used > self.limit:
            raise Exhausted(f"work limit of {self.limit} units exceeded")


def work_per_point(shader):
    header = fullmatch(r"// scx-work-per-point: ([1-9][0-9]{0,3})", shader.partition("\n")[0])
    if not header or int(header[1]) > 2048:
        raise Unsupported("expected WGSL with SCX work metadata")
    return int(header[1])


class Preview:
    """Compile once and reuse across batches. Results are always estimates."""

    def __init__(self, device, shader):
        self.work_per_point = work_per_point(shader)
        self.device = device
        limits = device.limits
        if (limits["max-compute-workgroup-size-x"] < 64
                or limits["max-compute-invocations-per-workgroup"] < 64
                or limits["max-storage-buffers-per-shader-stage"] < 2):
            raise Unsupported("device lacks required compute or storage capability")
        self.capacity = min(limits["max-storage-buffer-binding-size"] // 16,
                            limits["max-buffer-size"] // 16,
                            limits["max-compute-workgroups-per-dimension"] * 64)
        if not self.capacity:
            raise Unsupported("no dispatch capacity")
        self._compile(device.create_shader_module(code=shader))

    def _compile(self, shader):
        self.pipeline = self.device.create_compute_pipeline(
            layout="auto",
            compute={"module": shader,
                     "entry_point": "main"})

    def sample(self, packed, *, budget=None, cancelled=None):
        """Take array('f') xyzw records. Split oversized jobs in input order."""
        if packed.typecode != "f" or packed.itemsize != 4 or len(packed) % 4:
            raise ValueError("expected four f32 values per point")

        def poll():
            if cancelled is not None and cancelled():
                raise CancelledError()

        poll()
        if budget is not None:
            budget._admit(len(packed) // 4, self.work_per_point)
        result = array("f")
        stride = min(self.capacity, 65536) * 4
        for start in range(0, len(packed), stride):
            poll()
            batch = self.batch(min(len(packed) - start, stride) // 4)
            chunk = memoryview(packed)[start:start + stride]
            if any(not isfinite(x) or 0 < abs(x) < 2**-126 for x in chunk):
                raise Unsupported("non-finite or subnormal input")
            batch.upload(chunk)
            poll()
            batch.dispatch()
            raw = batch.read()
            poll()
            if len(raw) != len(chunk) // 4:
                raise Exhausted("incomplete device reservation")
            if not all(map(isfinite, raw)):
                raise Unsupported("non-finite preview result")
            result.extend(raw)
        poll()
        return result

    def batch(self, count):
        if not 0 < count <= self.capacity:
            raise Unsupported("invalid batch size")
        return Batch(self, count)


class Batch:
    """Fixed-size storage reused to measure transfer and execution independently."""

    def __init__(self, preview, count):
        self.preview = preview
        self.count = count
        device = preview.device
        usage = wgpu.BufferUsage
        self.points = device.create_buffer(
            size=count * 16, usage=usage.STORAGE | usage.COPY_DST)
        self.samples = device.create_buffer(
            size=count * 4, usage=usage.STORAGE | usage.COPY_SRC)
        self._bind()

    def _bind(self):
        preview = self.preview
        self.group = preview.device.create_bind_group(
            layout=preview.pipeline.get_bind_group_layout(0),
            entries=[{"binding": i, "resource": {"buffer": buf}}
                     for i, buf in enumerate((self.points, self.samples))])

    def upload(self, packed):
        if memoryview(packed).nbytes != self.count * 16:
            raise ValueError("input size mismatch")
        self.preview.device.queue.write_buffer(self.points, 0, packed)

    def dispatch(self):
        device = self.preview.device
        command = device.create_command_encoder()
        compute = command.begin_compute_pass()
        compute.set_pipeline(self.preview.pipeline)
        compute.set_bind_group(0, self.group)
        compute.dispatch_workgroups((self.count + 63) // 64)
        compute.end()
        device.queue.submit([command.finish()])

    def read(self):
        return self.preview.device.queue.read_buffer(self.samples).cast("f")
