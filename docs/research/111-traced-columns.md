# 111. Evaluating columns while tracing a polynomial field

This follows [74 §53e](74-step6-idiom-prep.md) in `scx-ssi`. For each
interior vertex, `at_first_in` fixes the first parameter and forms a
one-dimensional polynomial. Then `root1` repeatedly asks `eval1_pair`
for its value and the value of its derivative. Both steps reuse the
arc's buffers.

## Work and rounding

For degrees p and q, a row has w = q + 1 entries. A level on m + 1 rows
pairs entry i with entry i + w for 0 ≤ i < mw. Zipping the net with
itself offset by w therefore computes all m output rows in one pass.
Alternating the two existing vectors keeps the input intact through each
pass. Starting in the output vector for odd p and the scratch vector for
even p leaves the last row in the output. For p = 0 the row is just copied.

For p > 0 this saves copying (p + 1)w coefficients in and w out. The
p(p + 1)w/2 mixes still use the same operands in the same order. The
tradeoff is space. The two vectors can retain larger intermediate rows.
At p = q = 5 the largest lengths in the column step total 30 + 24 doubles,
up from 36 + 6. This counts lengths, before any allocator rounding.

In the Newton evaluation, stop the general loop when each row has at most
four live entries. For four entries the three adjacent pairs give the
next three values, their two pairs give the next two, then one last mix
gives the value. Only the live prefix participates even if the buffer
contains the rest of a longer row. A row of length n still takes n(n − 1)/2
mixes. When both fit in four entries the input slices already hold
everything needed, saving both copies. Each mix remains `(1 - t) * a + t * b`.
The bracket, derivative coefficients, step and stopping rules are unchanged.

## Measurements against 69c430cf

A local check evaluated both steps together on 100 nets per degree pair
and 200 first parameters per net. For each row, sort independent random
values and subtract a random value between the ends. Reverse the rows'
coefficient order on alternate nets to exercise both slope signs.
The degrees were 0×3, 1×3, 2×5, 3×3, 4×5, 5×4, 5×5, 6×6, 8×8, 10×5
and 16×8. Both changes separately and together gave the same root
parameter and residual bits as the old code on all 220,000 vertices.

For whole calls, use `trace_silhouettes` on the NURBS images in
`scx-hlr/tests/freeform.rs`, viewed along (1, 1, 1). The bump and
small loop use the sheets and directions of their respective tests.
Compare the bits of the 3D and uv points, both knot vectors, parameter
ranges and deviations, plus loop flags and work. These matched on all
ten inputs.

Release binaries ran on the same logical CPU, alternating order over
24 pairs while other builds ran. Each case had one warm-up and five
timed traces. Times are medians of the five-call means. Savings are
the median of 1 − new/old within pairs, with a 95% bootstrap interval
from 10,000 resamples of the pairs. The point count includes all curves.

| Surface | Accuracy (mm) | Points | Work | Before (ms) | After (ms) | Time saved (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| sphere | 1e-3 | 1681 | 24 | 2.2313 | 2.0979 | 5.46 [4.32, 6.79] |
| sphere | 1e-6 | 20059 | 64 | 15.4946 | 14.4196 | 5.95 [5.14, 7.23] |
| cylinder | 1e-3 | 4 | 4 | 0.0938 | 0.0948 | -0.62 [-1.82, 0.82] |
| cylinder | 1e-6 | 4 | 4 | 0.0925 | 0.0931 | -0.88 [-1.93, 1.08] |
| torus | 1e-3 | 3124 | 48 | 4.6986 | 4.4403 | 5.26 [4.09, 5.82] |
| torus | 1e-6 | 44306 | 128 | 35.3978 | 32.4352 | 8.41 [7.62, 8.90] |
| bump | 1e-3 | 610 | 36 | 1.8596 | 1.8158 | 2.27 [1.68, 3.23] |
| bump | 1e-6 | 13529 | 56 | 14.1897 | 12.9837 | 8.81 [7.30, 9.39] |
| loop | 1e-3 | 75 | 97 | 1.1130 | 1.1143 | 0.07 [-1.18, 0.79] |
| loop | 1e-6 | 1255 | 97 | 3.1331 | 3.0083 | 2.96 [2.10, 5.69] |

The largest reductions were on the fine torus and bump. The cylinder
returned two segments with four points in total. Both intervals for it
include zero, as does that of the coarse loop.
