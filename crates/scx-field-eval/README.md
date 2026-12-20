# SCX CPU field evaluator

Compile a validated graph once with `Evaluator::new`. The plan shares each
reachable node within its coordinate frame. Keep the provider alive while
using the plan. References are resolved afresh for each sample. Gradients
are spatial derivatives in the parent frame, with `Unknown` at ambiguous
Boolean ties and primitive singularities. No parameter derivatives are inferred.

`batch_cancellable` accepts up to 1,048,576 points, preserves input order,
and discards partial results on cancellation. Pure graphs process eight
points per packet with independent binary64 arithmetic. LLVM may vectorize
this code without unsafe intrinsics. External providers and short tails run
in scalar order. Failed packets retry in scalar order to report the earliest
error. The cancellation callback should observe a flag, since poll counts
depend on the execution path. Cancellation cannot interrupt a provider call.

`candidate_cells` returns input indices whose closed bounds might include
the requested level. It retains unknown and unsupported regions. This is a
broad-phase filter, never proof that a surface exists. Primitive enclosures
assume nearest binary64 rounding, gradual underflow, and correctly rounded
square root. Rigid pullbacks use outward-rounded `scx_num::interval::Ivl`
operations on the supplied matrix coefficients. Bounds refer to the
mathematical field, without allowance for manufacturing tolerance or
measurement error. Point samples alone do not certify clearance.

## Reproduce

Run from the repository root.

```sh
cargo test -p scx-field-eval
cargo xtask layers
cargo run --release -p scx-field-eval --example bench
cargo rustc -p scx-field-eval --release --lib -- --emit=asm
```

On an Intel Xeon Platinum 8573C with Rust 1.100.0, the default x86-64
release build emitted packed double division and square root instructions
(`divpd`, `sqrtpd`). One shared VM run on box minus sphere measured the
following wall times in nanoseconds per point. Other builds were running
concurrently. These figures illustrate the workload and are unsuitable as
performance gates.

| Points | Original batch | Current scalar calls | Current batch |
| ---: | ---: | ---: | ---: |
| 1 | 330.9 | 487.1 | 605.4 |
| 256 | 151.7 | 400.6 | 44.6 |
| 65,536 | 216.2 | 382.1 | 139.4 |

The original batch used a scalar tape with reusable scratch. Current scalar
calls allocate scratch per point. The benchmark includes output allocation
for batches and omits input generation and graph compilation for both.
