Whether a stitch joins a curved pair of sheet edges under `Proofs::Sample` (row PF3766; scx-stitch
`edges::join_test`). The pin decides it from its sampled `CurveMaxDistanceBetween`
(`heal::stitch::p2::Stitch::do_stitching_body`): the test edge's curve sampled onto the
lead's, a five-point check and then the precise one (22 samples plus both curves' distinct
knots, the largest refined by a local maximise), each stopping at its first distance past the
tolerance (`max_needed`). The Sample arm does the same (`scx_surface::sampled_curve_curve_gap`)
and, beyond the pin, the precise check the other way too, so it tests the symmetric gap the
Prove arm tests; within the allowance it joins with the larger precise gap, which is then the
gap reported (`Owed::JoinedGap`). Where a sample cannot be read (a budget share run out, a
distance not finite, a curve the foot search refuses) the pair is tested by the certified test:
a fallback, not a pin retry. Under `Proofs::Prove` and `Proofs::Defer` both directed
`curve_curve_gap`s are proved against the allowance (`edges::proved_test`), and two pieces of
one curve always are (their same-curve bound is closed form). A decision site (class
`decision`): the joined edge carries the mark, and a pair the sampled test did not join marks
the body.
Twin: scx-stitch::gap_tp::a_sampled_stitch_reports_each_conics_gap_and_owes_its_proof
Owed: both directed `curve_curve_gap`s of each pair tested against its allowance, which scx
has under Prove; a re-run under `Proofs::Prove` replaces the joins.
