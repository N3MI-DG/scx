# scx-field

The v1 prototype defines the shared graph and query interface for SCX issue [#167](https://github.com/tangency-labs/scx/issues/167). It has no runtime dependencies. The analytic fixtures use plain binary64 arrays for isolated testing. Review integration with SCX's own numeric types and interval arithmetic before promoting this format to a public compatibility contract.

Run `cargo test -p scx-field` from the prototype workspace.

## Semantics

- Coordinates are millimetres. Negative samples are interior, positive samples exterior. Only a signed-distance field gives distance magnitude by definition. The pointwise Boolean operators preserve sign semantics but can introduce degenerate zero sets. A zero alone does not prove a regular boundary or watertight solid.
- `Field::bounds` returns an enclosure over a closed box. Unknown bounds cannot exclude geometry. Fixture enclosures assume IEEE binary64 with gradual underflow, correctly rounded square root and ordinary nearest rounding. Overflows produce uncertainty. These are reference implementations without independent formal verification.
- A rigid node maps a local point to its parent with row-major rotation times column vector plus translation. Graph validation checks orthonormality to 1e-12 with positive determinant. This checks input plausibility only. Consumers computing certified distances must account for residual transform errors.
- An external node refers to one asset and revision. The application binds the graph to its asset namespace. The resolver is responsible for checking identity, availability and revision. A graph round trip preserves the reference alone.

## Prototype wire format

All multibyte fields are little endian. The header consists of ASCII SCXF, a single version byte 1, a u32 node count (1–65536) and u32 root index. Append records in graph order. Each record has a one-byte tag followed by its payload, without padding. IDs are zero-based u32 indices pointing to earlier records. A vector is three f64 components in X,Y,Z order.

| Tag | Operation | Payload in order |
| --- | --- | --- |
| 1 | Sphere | centre vector, f64 radius |
| 2 | Box | centre vector, half-length vector |
| 3 | Union | left ID, right ID |
| 4 | Intersection | left ID, right ID |
| 5 | Difference | left ID, right ID |
| 6 | Rigid | child ID, three rotation row vectors, translation vector |
| 7 | External | u64 asset ID, u64 revision |

Readers reject trailing bytes, forward references, malformed parameters and unsupported versions or tags. Keep graph resource limits separate from evaluation budgets. A valid DAG can still require large amounts of work when queried at multiple transforms.
