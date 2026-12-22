# Parameter derivatives for field studies

`Study::parameter_gradient_at` returns the current scalar field value and
one partial derivative per constant ID supplied to `Study::new`, in that
same order. The world point, coordinate frames and provider revisions
are held fixed. For example, differentiating the wing section with
respect to the tip twist returns millimetres per radian. Arbitrary
expressions may use other units.

The primal pass evaluates the current tape once. A reverse pass propagates
the root weight of one to the active operands. At each shared slot it
sums all incoming weights before continuing. Rigid placements preserve
the parameter weight because their transforms are fixed. All occurrences
of a constant, including those in different frames, contribute to its
single output entry. Work and scratch storage scale linearly with the
compiled tape size. The symbolic dependency mask is reused across
`Study::set` updates.

Each pass costs one work unit per tape instruction. The primal pass also
charges any provider queries against the same caller budget. Both passes
poll the supplied stop flag. Failure discards all partials.

- `Answer::Value((value, partials))` gives numerical estimates at this design.
- `Answer::Undecided` reports uncertainty with a node ID where known.
  Ambiguous active Boolean ties are undecided, even when two distinct
  operands happen to have matching derivatives. Union or intersection
  of a slot with itself uses that slot. A parameter-dependent absolute
  value at zero on an active branch is undecided. A parameter-dependent
  square root at zero may lose its domain after a small edit, so it
  remains undecided even under an inactive Boolean branch. A nonzero
  reverse weight that rounds to zero during scaling on a parameter path
  is undecided because later factors could amplify the lost value.
  For the same reason a product or quotient of nonzero values that rounds
  to zero in the primal pass is undecided at that node, even between fixed
  operands or on an inactive branch. Only the root is exempt, since no
  other node uses its value. Exact zero factors are unaffected.
- `QueryError` preserves hard failures including missing revisions, stop
  requests, defects and exhausted work.

These are derivatives of the mathematical operations estimated using
binary64 values. They have no certified error bound. Near ties, singular
points, underflow and cancellation can invalidate a local linear model.
Re-evaluate the objective and constraints after proposed updates.

## Wing fitting example

```sh
cargo run --release --locked -p scx-field-eval --example optimize
cargo test --locked -p scx-field-eval --lib study::
cargo test --locked -p scx-field-eval --example optimize --example wing
```

The example reuses the wing graph in `examples/wing/geometry.rs`. It fits
the sweep displacement, tip chord and twist to 18 synthetic observations
on both surfaces, constructed independently by forward rotation. The
objective is the sum of squared field residuals at those points. Each
iteration builds an 18 by 3 Jacobian, solves a least-squares step with
SCX's Householder QR and backtracks until the residual decreases inside
the design bounds. The fixture starts at 51 mm, 14 mm and −0.03 rad.
The regression checks recovery of 64 mm, 21 mm and 0.05 rad and failure
with a one-unit short budget. This checks local geometry fitting only.
Flight loads, stall, structural limits and global optimality require
separate analyses.
