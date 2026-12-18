# 109. Sharing de Boor levels in curve deviation

Measured against `0c13efb6`. In a local profile of the 13 `report-peg-` cases
in Sample, `Net::blossom_into` accounted for about 5.6% of CPU time including
its callees. It used to start from the whole span for each Bezier control point.

## Which rows can be reused

For degree p on [s, e], control point i has the blossom arguments s repeated
p−i times, then e repeated i times. After r applications of s, rows 0 through
p−r are exactly the starting rows needed by point i = p−r for its e steps.

Keep that triangle in one buffer. Use the first i+1 rows of the output as
scratch for the e steps. Write the answer to row i, advance the s triangle
one level and copy its i live rows back. The next iteration cannot touch the
answer just written. The final copy writes point zero. Each mix still uses
the original level and knot indices, in the original argument order. In
particular, reversing the blossom arguments by symmetry would have changed
the rounding. Each point still has p levels of rounding in its bound.

Both buffers hold (p+1) rows, as before. Counting a mix of two rows as one,
the old work was p(p+1)²/2. The s triangle costs p(p+1)/2 and the e triangles
together cost p(p+1)(p+2)/6. This gives p(p+1)(p+5)/6, or 16 mixes instead
of 24 for a cubic and 50 instead of 90 for degree five. Single point reads
still take one triangle.

## Comparisons

The unit test rebuilds each point from fresh rows on both sides of a
double knot, with and without a weight coordinate. A separate local comparison
used the old and new implementations side by side. Both the pieces and single
points agreed bit for bit in 7,344 cases. These covered row widths 2 through 5,
degrees 1, 2, 3, 4, 5, 7, 9, 15 and 31, four unequal spans and 51 cuts per
span from the full span down to the midpoint.

A second comparison called `distance_by_span` on pairs of 3D curves with
64 and 65 control points, clamped uniform knots and points
`(i, i mod 5, 7i mod 13)` starting at zero. In the rational runs the weights
were `1 + (i mod 7)/8`. At degrees 1, 2, 3, 5, 7, 9, 15 and 31 all 1,756
span endpoints and bounds agreed bit for bit. For the cubic pair the median
paired saving in `distance` was 28% polynomial and 16% rational, in 21
alternating pairs of batches of 150 and 60 calls respectively. These local
timings overlapped a build. The operation timings below were taken separately.

## Peg rounds

Same [operation-only timer and paired method as 108](108-blend-taylor-products.md#operation-time),
Rust 1.100.0 release on Linux x86-64, one CPU. Set `SCX_FILLETS_ONLY` to
`report-peg-` followed by the case, with `SCX_DIFFTEST_OPONLY=prove` (11 pairs)
or `sample` (19 pairs). Times are medians in ms. Savings are medians of
the paired fractions with 95% bootstrap intervals. Work is the reported
count on both builds. The intervals for the front-first cases include zero.

| Mode | Case | Before | After | Time saved | Work |
| --- | --- | ---: | ---: | ---: | ---: |
| Prove | front-round-r1-5-then-concave-round-r3 | 638.95 | 640.61 | −0.17% (−0.33 to 0.08%) | 12521 |
| Prove | front-round-then-concave-round-r2 | 590.80 | 590.64 | 0.01% (−0.15 to 0.20%) | 12412 |
| Prove | concave-round-r3-then-front-round-r1-5 | 614.91 | 607.30 | 1.02% (0.95 to 1.29%) | 181957 |
| Prove | concave-round-then-front-round-r2 | 697.94 | 690.81 | 1.08% (0.84 to 1.26%) | 156996 |
| Sample | front-round-r1-5-then-concave-round-r3 | 156.72 | 156.72 | 0.00% (−0.11 to 0.06%) | 12896 |
| Sample | front-round-then-concave-round-r2 | 134.58 | 134.59 | −0.10% (−0.36 to 0.22%) | 13221 |
| Sample | concave-round-r3-then-front-round-r1-5 | 271.86 | 264.48 | 2.62% (2.37 to 2.91%) | 183342 |
| Sample | concave-round-then-front-round-r2 | 255.50 | 248.44 | 2.71% (2.55 to 2.87%) | 155848 |

Both builds are scx. This comparison does not update the ratios to solidcore.

## Corpus

With both filters off, all 369 rows of `fillets_outcomes.txt` matched byte
for byte between builds within each of Prove, Defer and Sample. Prove passed.
Defer failed the same count check on both builds for
`cov-fillet-exact-cylinders-touching-at-a-point-r1#3` (`unsupported geom_net`),
also seen in [main CI](https://github.com/tangency-labs/scx/actions/runs/50215650935/job/154870681165).
A direct Sample run against the Prove count file reported the same eight
differences on both builds, including that case. No count file was changed.
