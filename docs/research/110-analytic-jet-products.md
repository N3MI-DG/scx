# 110. Lifted coefficients and paired division in analytic surface enclosures

Measured against `27d93bb8`. A profile of the 13 `report-peg-` cases under
Sample had put about 14% of CPU time under `patch::Jet2` multiplication,
including its callees, on `0c13efb6`. The plane formula uses six products by
lifted axis coordinates, `Axes::at_in` uses nine and an arc rotates its
rational cosine and sine by four more, on the other side.

## Rounding and work

A lifted coefficient has exactly zero first and second partials. It need
only be constant in u and v, so the value may itself be an interval.
In a product of jets the terms multiplied by these zero partials involve
only the other jet's value and first partials. If their endpoints are finite,
each such product has signed zeros as its raw endpoints. Either sign widens
to the endpoints of `z = Ivl::checked(0.0, 0.0)`. This saves nine of the
15 interval products. The tests of the partials and of finiteness are new.
The full product rule remains for a product by zero with an infinite endpoint,
where the interval product must handle NaN.

The additions still widen. For example, writing t for the mixed partial
times the coefficient, the mixed component with the coefficient on the right
is ((t + z) + z) + z. With the coefficient on the left it is ((z + z) + z) + t.
Exchanging the operands to take just one of these paths could move a bound.

The rational arc formulas already ask for two quotients with the same divisor
through `Ring::div_pair`. Division for this jet is multiplication by a reciprocal.
Sharing the reciprocal saves one second-order reciprocal per pair, including
one interval division and the two powers of the reciprocal. Both products
retain their original operand order.

## Checks

The unit test compares both orders to the full product rule and paired division
to two divisions, by endpoint bits. A separate local comparison compiled the old
and new implementations side by side. It compared all six pairs of endpoint
bits for 151,875 products and 50,625 quotient pairs. The inputs included signed
zero, subnormals, maximum finite values, infinite endpoints and NaNs.

A second run evaluated a plane, cylinder, cone, torus and sphere through their
own generic formulas. At each of 25 by 25 lower corners (i/25, j/25) in
[0, 1)² the boxes had widths 0, 1e-14, 0.001, 0.05, 0.6 and 8. This exercises
the formulas continued outside an arc too. All 18,750 evaluations matched
by endpoint bits in each coordinate, including both orders of partials.

## Operation time

Same [operation-only timer and paired method as 108](108-blend-taylor-products.md#operation-time),
Rust 1.100.0 release on Linux x86-64, one CPU. Set `SCX_FILLETS_ONLY` to
`report-peg-` followed by the case, with `SCX_DIFFTEST_OPONLY=prove` (11 pairs)
or `sample` (19 pairs). Times are medians in ms. Savings are medians of
the paired fractions with 95% bootstrap intervals. Work is the count
on both builds. Both builds are scx.

| Mode | Case | Before | After | Time saved | Work |
| --- | --- | ---: | ---: | ---: | ---: |
| Prove | front-round-r1-5-then-concave-round-r3 | 648.61 | 597.10 | 8.00% (7.72 to 8.50%) | 12521 |
| Prove | front-round-then-concave-round-r2 | 600.94 | 554.45 | 7.86% (7.23 to 7.98%) | 12412 |
| Prove | concave-round-r3-then-front-round-r1-5 | 630.28 | 610.80 | 2.86% (2.14 to 3.59%) | 181957 |
| Prove | concave-round-then-front-round-r2 | 720.87 | 694.72 | 3.74% (3.64 to 4.01%) | 156996 |
| Sample | front-round-r1-5-then-concave-round-r3 | 158.55 | 140.80 | 11.16% (10.95 to 11.36%) | 12896 |
| Sample | front-round-then-concave-round-r2 | 136.94 | 121.57 | 10.90% (10.51 to 12.02%) | 13221 |
| Sample | concave-round-r3-then-front-round-r1-5 | 273.55 | 269.93 | 1.54% (1.23 to 1.77%) | 183342 |
| Sample | concave-round-then-front-round-r2 | 257.89 | 252.65 | 1.93% (1.84 to 2.18%) | 155848 |

## Corpus

With both filters off, all 369 rows of `fillets_outcomes.txt` matched byte
for byte between builds within each of Prove, Defer and Sample. Prove passed.
In Defer both builds failed the count check for
`cov-fillet-exact-cylinders-touching-at-a-point-r1#3` (`unsupported geom_net`).
Direct Sample against the Prove count file reported the same eight differences
on both builds. No count files changed.
