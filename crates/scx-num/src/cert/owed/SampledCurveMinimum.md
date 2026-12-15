Where the curve check reads tests 12 and 14 of an edge's NURBS curve (row PF4439;
`ShapeCheck::run_passing_in`, `ShapeCheck::failures_in`): under `Proofs::Sample` the least speed
and the least radius of curvature are the pin's sampled minimiser over the whole curve
(`GlobalPropertyAnalysis` with `MinimizeFirstDerivative` and `MinimizeRadiusOfCurvature`:
Brent minimisations from five guesses on each piece, the answers within the separation of the
best, `shape_check::sampled`), and each test reports at most one failure, as the pin's
`assert_valid_with` does. Under `Proofs::Prove` and `Proofs::Defer` each run between corner
knots is searched with certified enclosures (`Run::speed_test`, `Run::radius_test`), one
failure a run. Listing every failure on a defective edge of near cusps, the certified search
can run for minutes (the Fillet3 hairpin edges, 6 to 13 s a run over about 300 runs); the pin
reads each in about 27 ms.
A decision site (class `decision`): whether the edge fails test 12 or 14, and where, is read
from the samples; the edge is listed in the check's `unchecked` (`Findings::unchecked`). A least
between guesses that no Brent search reaches is missed, so a curve may pass that the certified
search fails.
Twin: scx-curve::shape_check::tests::sampled_tests_12_14_meet_the_certified_ones
Owed: the certified least speed and least radius over the curve (the run-by-run search), which
scx has under Prove; a re-run under `Proofs::Prove` replaces the samples.
