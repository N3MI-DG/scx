# Direct implicit previews

`render::render(&plan, camera, &mut budget, &stop)` returns top-to-bottom
rows of depth and normal samples from an immutable CPU plan. The input stays
an expression graph. Rendering needs neither triangles nor a signed-distance
assumption. The orthographic camera uses square pixels. Its eye vector points
from the center of the volume toward the viewer. Up is the projection of +Z
onto the image, switching to +Y for an absolute normalized Z component above
0.999. Depth in millimetres starts at the near plane.

## Example

Run from the workspace root, using fresh output paths.

```sh
cargo build --locked --release -p scx-field-eval --example wing --example render
target/release/examples/wing target/wing.scxf
target/release/examples/render target/wing.scxf target/wing.ppm
target/release/examples/render target/wing.scxf target/plan.ppm 800 560 50 0 0 0 0 1 180 18 128
```

After the two file paths, optional arguments are width, height, three volume
center coordinates, three eye-vector components, view width, depth and
number of depth intervals. The CLI expects a self-contained SCXF graph. The
binary P6 image has one RGB triplet per pixel. Blue means a shaded crossing,
orange means material already occupied the near plane, gold marks a crossing
without a usable normal and dark pixels have no sampled hit. The API can
also render bound native providers with metered query support.

## Algorithm and limits

- Visit 8 by 8 pixel tiles in row-major order. Advance eight depth intervals
  at a time. Use the same affine calculation on slab corners and ray samples.
  With finite rounded coordinates, each component is monotone separately
  in column, row and depth. The corner extrema therefore enclose the samples.
- Specialize a self-contained tape for the closed slab and skip it only when
  its lower field bound is strictly positive. External providers use their
  bounds directly. An undecided or unavailable enclosure forces full sampling.
- Sample remaining rays in ordered batches. Refine the first sampled
  positive-to-negative bracket with ten bisections, then normalize the field
  gradient. The slab bound includes the previous batch’s final plane
  because the first bracket may start there.
- One unit per output pixel and one per visited slab are charged in addition
  to expression and provider work. Shared cancellation or exhaustion returns
  an error and discards the frame. The CLI sets a 4 billion unit budget.
  The API limits the frame to 4,194,304 pixels and 4,096 depth intervals.
- This is sampled preview evidence. A nonpositive sample may miss an earlier
  crossing. Thin intervals, tangent contacts and subpixel features may vanish.
  A discontinuity can change sign without a zero. No hit, depth or normal is
  a certificate. An undefined field sample aborts the frame. Increase depth
  sampling and pixel resolution independently when inspecting thin edges.
