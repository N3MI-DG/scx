A stitch's reported gap of a joined curved pair under `Proofs::Defer` and `Proofs::Sample`
(row PF3498, SD393): after the join is decided against the coincidence (both directed
`curve_curve_gap`s within the allowance, which leaves a curved pair's bracket as wide as the
allowance), Prove searches both directed gaps again to `GAP_WIDTH` (1e-9) only to report the
gap (scx-stitch `edges::tightened`). The pin reports the gap of the edges it glues from its
sampled `CurveMaxDistanceBetween` (`heal::stitch::p2::Stitch::do_stitching_body`, the precise
check: 22 samples plus both curves' distinct knots, the largest refined by a local
maximise). The Sample arm (`scx_surface::sampled_curve_curve_gap`, `CurveGapSamples::Precise`)
does the same both ways, each distance that of the nearest point, and reports the larger, never
above the join's proved bound; where a sample cannot be read (a budget share run out, a
distance not finite) the join's proved bound is reported, as the Prove arm reports it where its
search ends short. The edge's accuracy is not taken from this gap (the join writes it from the
allowance), so nothing the body records rests on the estimate; the joined edge carries the
deferral. Owed: both directed `curve_curve_gap`s of the two sheet edges to `GAP_WIDTH`, which
needs the sheets, so only a re-run under Prove settles it.
Twin: scx-stitch::gap_tp::a_sampled_stitch_reports_each_conics_gap_and_owes_its_proof
