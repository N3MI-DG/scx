"""Optional wgpu-py host for scx-field-gpu; no device initialization on import."""
from array import array
from concurrent.futures import CancelledError
from math import isfinite

import wgpu


class Unsupported(Exception):
    """Route this workload to the CPU evaluator."""


class Preview:
    """Compile once and reuse across batches. Results are always estimates."""

    def __init__(self, device, shader):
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
        self.pipeline = device.create_compute_pipeline(
            layout="auto",
            compute={"module": device.create_shader_module(code=shader),
                     "entry_point": "main"})

    def sample(self, packed, *, cancelled=None):
        """Take array('f') xyzw records. Split oversized jobs in input order."""
        if packed.typecode != "f" or packed.itemsize != 4 or len(packed) % 4:
            raise ValueError("expected four f32 values per point")

        def poll():
            if cancelled is not None and cancelled():
                raise CancelledError()

        poll()
        result = array("f")
        stride = (min(self.capacity, 65536) if cancelled is not None else self.capacity) * 4
        for start in range(0, len(packed), stride):
            poll()
            batch = self.batch(min(len(packed) - start, stride) // 4)
            chunk = memoryview(packed)[start:start + stride]
            if any(not isfinite(x) or 0 < abs(x) < 2**-126 for x in chunk):
                raise Unsupported("non-finite or subnormal input")
            batch.upload(chunk)
            batch.dispatch()
            raw = batch.read()
            poll()
            if not all(map(isfinite, raw)):
                raise Unsupported("non-finite preview result")
            result.extend(raw)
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
        self.group = device.create_bind_group(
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
