# SCX field preview on WebGPU

`scx_field_gpu::compile(&graph)` emits a WGSL compute shader for a validated graph. The Rust library depends only on scx-field. Device initialization, dispatch and CPU fallback are host responsibilities.

## Host contract

Bind storage buffers at group 0 with the following layout.

| Binding | Access | Element | Bytes | Meaning |
| --- | --- | --- | ---: | --- |
| 0 | read | vec4<f32> | 16 | x, y, z in mm, then padding |
| 1 | read/write | f32 | 4 | Signed field sample in input order |

Bind exactly N records in each buffer. Skip empty jobs. Dispatch `main` with `ceil(N/64)` workgroups in X and one in Y and Z. Split jobs at device limits. The shader guards partial final groups.

The supported subset consists of spheres, boxes, rigid transforms and CSG union, intersection and difference. Translation follows rotation. The entire graph is checked, including unused nodes. External geometry and nonzero parameters that do not round to a normal f32 return Unsupported. Graphs larger than 256 nodes or with a subtree exceeding 2,048 expanded visits return Limit.

Use finite inputs close to the local origin, within f32 arithmetic range. Large translations can erase small features. A CSG sample need not be a Euclidean distance. Route unavailable devices, rejected shaders, external geometry and numerically ambiguous samples to a suitable CPU evaluator. Never base geometry certification on shader samples.

## Reproduction

From the SCX workspace root, run `cargo test -p scx-field-gpu` without any graphics hardware. For an optional adapter check in a Python environment with wgpu 0.33.0 installed, run

```sh
cargo run -q -p scx-field-gpu --example preview | python3 crates/scx-field-gpu/examples/check.py
```

The harness checks a rotated box joined to a sphere, minus a spherical void, intersected with an outer sphere. It compares output against an independent world-space reference, including the error from packing positions as f32. Its 0.000002 mm ambiguity band is specific to this small test. The script reports whole-call time including pipeline creation, transfer and readback. The first run can include driver startup. Verify the printed adapter before interpreting timings.

Software verification on Mesa llvmpipe OpenGL used 32,769 points with maximum observed deviation 0.000000563 mm. This leaves hardware throughput and CPU/GPU crossover unmeasured.
