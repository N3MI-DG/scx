"""Run with WGSL from the preview example on stdin. Requires wgpu-py."""
from array import array
from math import hypot, isfinite
from random import Random
from sys import stdin
from time import perf_counter

from wgpu.utils import get_default_device
from wgpu.utils.compute import compute_with_buffers


def expected(x, y, z):
    """Independent reference in world coordinates for the example graph."""
    r = hypot(x, y, z)
    q = abs(x - 2) - 1, abs(y) - 2, abs(z) - 1
    box = hypot(*(max(0, v) for v in q)) + min(0, max(q))
    return max(min(r - 1, box), 0.5 - hypot(x - 2, y, z), r - 3)


shader = stdin.read()
device = get_default_device()
print(device.adapter.info)
points = [(0, 0, 0), (-1, 0, 0), (1, 0, 0), (2, 0, 0),
          (2.5, 0, 0), (2, 1.5, 0), (3, 0, 0),
          (-1.00000001, 0, 0), (-0.99999999, 0, 0)]
rng = Random(4261)
for n in [9, 1025, 32769]:
    while len(points) < n:
        points.append(tuple(rng.uniform(-4, 4) for _ in range(3)))
    packed = array("f", (v for p in points for v in (*p, 0)))
    start = perf_counter()
    raw = compute_with_buffers({0: packed}, {1: (n, "f")}, shader, n=(n + 63) // 64)
    seconds = perf_counter() - start
    ref = [expected(*p) for p in points]
    errors = [abs(x - y) for x, y in zip(ref, raw[1], strict=True)]
    tolerance = 2e-6  # empirical threshold only for this fixed fixture
    if not all(isfinite(e) and e <= tolerance for e in errors):
        raise RuntimeError(f"unexpected deviation: {max(errors)}")
    near = sum(abs(x) <= tolerance for x in raw[1])
    print(f"{n} points, max error {max(errors):.3g} mm, "
          f"{near} near zero, host wall time {seconds * 1000:.2f} ms")
