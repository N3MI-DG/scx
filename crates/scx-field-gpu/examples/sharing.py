# Written for solidcorex. Apache-2.0.
"""Exercise shared arithmetic across repeated and distinct rigid placements."""
from argparse import ArgumentParser
from array import array
from struct import pack
from subprocess import check_output
from time import perf_counter

from wgpu.utils import get_default_device

from check import measure
from host import Preview
from indirect import QueuedPreview


def fixture(depth):
    # SCXF v2. Repeated sqrt(v * v) has the value |x| for depth >= 1.
    # Each multiplication reads the same child twice.
    nodes = [pack("<B", 8)]
    for _ in range(depth):
        last = len(nodes) - 1
        nodes.extend([pack("<BII", 14, last, last), pack("<BI", 18, last + 1)])
    child = len(nodes) - 1
    for offset in [-2., -2., 2.]:
        nodes.append(pack("<BI12d", 6, child, 1., 0., 0., 0., 1., 0.,
                          0., 0., 1., offset, 0., 0.))
    nodes.extend([pack("<BII", 3, child + 1, child + 2),
                  pack("<BII", 3, child + 4, child + 3)])
    return pack("<4sBII", b"SCFG", 2, len(nodes), len(nodes) - 1) + b"".join(nodes)


def main():
    parser = ArgumentParser()
    parser.add_argument("preview")
    parser.add_argument("--depth", type=int, choices=(7, 128), default=7)
    parser.add_argument("--queued", action="store_true")
    args = parser.parse_args()
    shader = check_output([args.preview, "--graph"], input=fixture(args.depth)).decode()
    device = get_default_device()
    backend = QueuedPreview if args.queued else Preview
    print(device.adapter.info)
    start = perf_counter()
    preview = backend(device, shader)
    elapsed = (perf_counter() - start) * 1000
    if preview.work_per_point != (2 * args.depth + 1) * 3 + 5:
        raise RuntimeError("inconsistent logical placement cost")
    print(f"source_bytes={len(shader.encode())} pipeline_ms={elapsed:.3f} "
          f"units={preview.work_per_point}")
    xs = [(i % 129 - 64) / 16 for i in range(65536)]
    packed = array("f", (v for x in xs for v in (x, 0., 0., 0.)))
    reference = [min(abs(x + 2), abs(x - 2)) for x in xs]
    measure(preview, packed, reference, 1e-4)


if __name__ == "__main__":
    main()
