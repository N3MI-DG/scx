# Regional CPU evaluation

Use a regional tape when many nearby samples reference a larger closed-form
CSG expression. A small batch or a graph with little branching may be cheaper
to evaluate directly. The specialization owns its snapshot. Rebuild it after
changing parameters or the graph.

```rust
use scx_field::{Aabb, Error, Field, Graph, Node};
use scx_field_eval::Evaluator;
use scx_num::budget::{Budget, Stop};

fn local() -> Result<(), Error> {
    let source = Evaluator::new(&Graph {
        nodes: vec![Node::X, Node::Constant(2.), Node::Union(0, 1)],
        root: 2,
    }, None)?;
    let cell = Aabb { min: [-1.; 3], max: [1.; 3] };
    let mut budget = Budget::new(6);
    let stop = Stop::new();
    let tile = source.specialize(cell, &mut budget, &stop)?;
    assert_eq!(tile.instructions(), 1);
    assert_eq!(tile.sample_with([0.5; 3], &mut budget, &stop)?, 0.5);
    assert_eq!(budget.used(), 6);
    assert_eq!(tile.sample([3.; 3]), Err(Error::Invalid));
    Ok(())
}
```

## Contract and limitations

- The closed box restricts all subsequent queries, including batch points
  and child specializations. An escaped or nonfinite point invalidates
  the whole request. Study edits leave existing snapshots unchanged.
- The interval walk checks every source instruction. An undefined or
  unbounded intermediate means `Unknown`. An external reference means
  `Unsupported`, preserving the need to check revisions and charge native
  queries. Cancellation and exhaustion propagate independently.
- At min or max, only strict separation permits redirecting a slot.
  Subtraction may need an explicit negation. Touching ranges retain the
  Boolean so a tie preserves its signed zero and derivative semantics.
  A backwards pass keeps every surviving dependency, including shared
  subexpressions. A forward pass compacts slot numbers and frame indices.
- `Regional::range` encloses the traced output over this cell. The trace
  reuses SCX outward interval operations. For spheres and boxes it follows
  the CPU's scaled norm. With a nonzero maximum component, at least one
  normalized component has magnitude exactly one. The sum of the three
  rounded squares is in [1, 3]. The zero-scale case returns zero. This
  enclosure can be looser than the geometric bound in `Field::bounds`.
  It assumes standard binary64 rounding and gradual underflow. CPU branch
  choices must not be applied to reduced-precision device evaluation.
- Each specialization costs the original logical instructions once. Each
  subsequent metered query uses the same unit count as its unspecialized
  counterpart. Test the actual reduced size with `instructions()`. Sharing
  and cache hits do not change point admission.
- Regional reduction is independently implemented for SCX. The general
  technique is described in Matt Keeter's
  [Fidget article](https://www.mattkeeter.com/projects/fidget/).
  No Fidget dependency or implementation code is used.

## Reproduce

```sh
cargo test --locked -p scx-field-eval regional::
cargo run --locked --release -p scx-field-eval --example regional
```

The release example samples every point of a 32 × 32 × 64 integer grid
on the box difference fixture unioned with 128 spheres. Each grid is
partitioned into equal cubic tiles. The benchmark checks binary64 bits
against the full tape before timing. It rotates the three execution modes
for ten rounds and reports the median of the final nine, excluding graph
construction and point preparation. The fresh mode includes specialization
once per tile and sampling. The reuse mode holds all reduced tapes and
samples only. The full mode uses the same tile order and batch sizes.
No points are skipped.

One run on a shared Xeon Platinum 8573C host gave the following median
milliseconds per 65,536 points. Concurrent compiler jobs contended for CPU
time, so compare instruction counts first. Timings are illustrative only.
The full tape has 259 instructions per point.

| Tile edge | Tiles | Mean instructions | Full (ms) | Fresh (ms) | Reused (ms) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 1,024 | 22.8 | 2,113 | 904 | 220 |
| 8 | 128 | 59.6 | 1,133 | 334 | 357 |
| 16 | 16 | 157.1 | 1,224 | 863 | 823 |
