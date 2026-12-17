# 108. Reusing the NURBS Taylor products in a blend (PF840d)

Measured against `68e2f678`. This addresses part of the cost in
[the two orders of the peg rounds](../13-slower-than-solidcore.md). It does not change
the number of spans, the station solve, the tolerances or the fit mode.

## Work per surface evaluation

For degrees p and q, write M(a,b) = du^a dv^b. The partials use a M(a−1,b) and
b M(a,b−1). Both neighbours have already been computed in the existing summation
order. Keep one row and the preceding product in the current row. The first row
has no predecessor in u and the first column has none in v.

This takes (p+1)(q+1) products of powers, saving p(q+1)+(p+1)q evaluations.
For a bicubic that is 16 instead of 40. Two unused final powers also go away.
The row stores q+1 powers and q+1 optional products. A polynomial patch needs
only three coordinate sums because the point and its partials do not read the
weight series. Rational patches still accumulate and check the weight.

The products are kept before multiplication by the exponent. Changing the
association would change the interval rounding. Multiplication by a known
coefficient uses the same constant case as the general series product, including
the exact-zero rule. Only the retained orders need multiplying.

## Checks

The unit test compares every monomial and both partials to independent products
of powers, including the bits of both endpoints and the order held.
A separate local comparison compiled the old and new evaluators side by side.
It compared the point and both first partials in all three coordinates, including
all six coefficient intervals and the order. The 4,032 evaluations agreed bit
for bit. The grid used degrees (1,1), (1,3), (3,1), (2,2), (3,3), (5,4) and (7,6),
with and without weights, both approaches, all 36 pairs of orders and four inputs
per combination, including a home on the interior knot in both directions.

The 13 `report-peg-` rows of `t_fillets::fillets_corpus_progress` matched byte for
byte in `fillets_outcomes.txt`, including work, displayed volume and sampled status.
The checks reported 12 clean, one warning and no failures on both builds.

## Operation time

Release, Rust 1.100.0 on Linux x86-64, one CPU, nine paired runs per case with
alternating order. Temporary instrumentation timed only `scx_blend::blend_with`
in `scx_built_under`. Use `SCX_DIFFTEST_OPONLY=prove` and set `SCX_FILLETS_ONLY`
to `report-peg-` followed by the case below. Input reading, volume and the test
harness checks are outside the timer. The two time columns are medians. Savings
are the median of the paired fractions, with a 95% percentile bootstrap interval
from 10,000 resamples of the pairs. These are local timings, not instruction counts.

| Case | Before (ms) | After (ms) | Time saved | Work on both |
| --- | ---: | ---: | ---: | ---: |
| front-round-r1-5-then-concave-round-r3 | 658.91 | 646.83 | 1.97% (1.45–2.08%) | 12521 |
| front-round-then-concave-round-r2 | 611.12 | 601.29 | 1.69% (1.40–1.89%) | 12412 |
| concave-round-r3-then-front-round-r1-5 | 639.93 | 614.60 | 4.17% (3.60–4.51%) | 182037 |
| concave-round-then-front-round-r2 | 732.74 | 695.16 | 5.03% (4.91–5.49%) | 156943 |

This comparison is between two scx builds. The ratios to solidcore in the
original report have not been remeasured.

## Sample and corpus comparison

With `SCX_DIFFTEST_OPONLY=sample`, the change is smaller. An initial nine pairs
during other tests were noisy. Repeating after those tests with 25 pairs per case,
otherwise the same method, gave the following results.

| Case | Before (ms) | After (ms) | Time saved | Work on both |
| --- | ---: | ---: | ---: | ---: |
| front-round-r1-5-then-concave-round-r3 | 154.65 | 152.55 | 1.31% (1.02–1.69%) | 12867 |
| front-round-then-concave-round-r2 | 132.05 | 130.60 | 0.93% (0.61–1.15%) | 13240 |
| concave-round-r3-then-front-round-r1-5 | 267.63 | 266.19 | 0.67% (0.42–0.86%) | 183119 |
| concave-round-then-front-round-r2 | 251.28 | 249.27 | 0.72% (0.65–0.94%) | 155806 |

Without either filter or op-only mode, the 369 rows of `fillets_outcomes.txt`
matched byte for byte before and after within each of Prove, Defer and Sample.
Prove and Defer passed. The direct Sample run against the Prove count file
reported the same seven differences on both builds. In Prove the existing
`LoopsCross` on `3662-round-mirror-set-r0-5#2` (PF4380) remained on both builds.
