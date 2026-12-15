An overlap of two curves taken as one at the pin's samples instead of proved (row PF4388;
`scx_curve::Curve::meetings_under`, its `sampled::read_overlap`). Every overlap that
`Curve::meetings` finds (nine points between two contacts within the reach, their feet in
order) is asked under `Proofs::Prove` and `Proofs::Defer` whether the path pairing its ends is
proved within the reach (`Curve::proved_along`); one it does not prove owes
`MeetingOverlapSampled`. On the stadium sweep those proofs were 22 to 31% of the op under
Sample. Under `Proofs::Sample` the overlap is read instead as the pin's
`global_coincidence_checker` reads it: the other curve's points over its stretch, at the larger
degree plus 3 even samples, against this curve's stretch (`curve_max_distance_between` with
`max_needed` the reach, `scx_curve::sampled_curve_curve_gap`). Within the reach the overlap owes
this kind; past it, it owes `MeetingOverlapSampled`, as Prove's failed proof gives: a certified
foot further than the reach from this curve's stretch is a point of the other's stretch that no
path within the reach pairs, so `proved_along` would not prove it either. The overlap is kept in
both cases, as under Prove. A decision site (class `decision`): the answer is recorded on
`Meetings::owed`, settled only by a re-run under Prove.
Twin: scx-curve::meetings::tests::an_overlap_read_at_the_pins_samples_skips_the_proof_under_sample_only
Owed: the overlap's paired path proved within the reach (`Curve::proved_along`), which Prove asks.
