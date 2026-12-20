# SCX field meshing

Pass a padded domain, maximum cell diagonal (mm), and a node budget to
`mesh`. The octree skips cells whose conservative intervals exclude zero.
Unknown intervals force subdivision. Active leaves share a depth so that
every crossing has four incident cells. The mesher bisects each crossing
once, reuses it across all incident cells, and fits a constrained vertex to
the available tangent planes. Without normals it uses a centroid, which
can round sharp edges. The field must remain stable throughout the call.

Use `Mesh::is_closed_preview` before displaying a mesh as closed. It rejects
empty data, unresolved cells, invalid indices, degenerate triangles,
inconsistent edge winding, open boundaries and disconnected vertex fans.
If it fails, inspect `unresolved`, refine with a smaller tolerance or pad
the domain for clipped surfaces. A budget failure yields no partial mesh.

Multiple roots per edge, enclosed subcell features, self-intersections and
component orientation still require independent checks. No indexed mesh
audit proves that every field feature was recovered. For a signed distance
provider with conservative bounds, `Mesh::surface_distance_bound` encloses
the maximum distance from any triangle point to the surface by querying
each triangle's enclosing box. This can overestimate the error and cannot
bound the reverse distance. General fields are unsupported for this query.

## Reproducing the checks

From the workspace root run

```sh
cargo test --locked -p scx-field-mesh -- --nocapture
cargo xtask layers
cargo run --locked --release -p scx-field-mesh --example mesh_bench
```

The benchmark measures extraction including allocation, excluding the
closure and error audits, after one warmup. It reports the median of 11
runs for a sphere of radius 1 mm in a 3 mm cube. The tests separately
report observed maximum vertex error and exercise all eight sharp box
corners, nested shell winding, hidden surfaces and malformed geometry.

On a shared Xeon Platinum 8573C cloud machine with concurrent builds and
Rust 1.100.0, four release invocations gave these ranges of medians.
Contention makes these indicative timings unsuitable as regression gates.

| Cell diagonal limit (mm) | Triangles | Nodes visited | Max measured vertex error (mm) | One-way upper bound rounded up (mm) | Median range (ms) |
| --- | --- | --- | --- | --- | --- |
| 0.36 | 1068 | 1353 | 0.010515 | 0.152742 | 1.84–10.22 |
| 0.18 | 4284 | 5641 | 0.002988 | 0.078394 | 34.97–47.58 |

## Two-way coverage

Use `mesh_with_bounds` for a fresh extraction with both directed bounds.
It requires a stable exact signed-distance definition, conservative intervals,
and IEEE binary64 with gradual underflow. The field-to-mesh direction covers
only the input domain. Every zero inside it must belong to a leaf that escaped
interval pruning. Unresolved cells cause failure. Each remaining leaf has a
vertex checked to lie inside its box and the manifold audit requires triangles
incident on every vertex. The largest outward-rounded leaf diagonal therefore
bounds the distance to a triangle for all such zeros, even hidden ones in a
mixed cell. The opposite direction uses whole-triangle interval enclosures
against the full field. Take the maximum as a Hausdorff upper bound only when
the entire surface is known to lie in the domain. Neither direction proves
topological equivalence. The bounds apply at extraction time. Calling
`BoundedMesh::into_mesh` discards the evidence before allowing edits.

For formulas with repeated coordinates, interval dependency may leave many
uniform-sign cells undecided. `mesh_refined` spends a caller-specified
additional query budget splitting those cells along successive axes, up to
48 bisections along each path. It removes an uncertainty only when the
subcells prove the same strict sign everywhere. Unknown, exhausted and
non-splittable cases remain visible. This step preserves preview triangles.
