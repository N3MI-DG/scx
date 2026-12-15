Whether two curves that run together over a long stretch end the search of their meetings,
decided at the pin's samples (row PF4388; `scx_curve::Curve::meetings_under`, its
`Search::gives_up_sampled`). Where the search of the proved places (`Curve::places_unless`) has
looked at 256 pairs of pieces without finishing, the overlaps are found, and under
`Proofs::Sample` one that spans more than `4 LEAF MAX_PAIRS` reaches and lies in both ranges ends
the search when the other curve's points over it, at the larger degree plus 3 even samples, lie
within the reach of this curve's stretch: the pin's `global_coincidence_checker` (its curve
intersector runs it where its tree search has not settled), its gap read by
`curve_max_distance_between` with `max_needed` the tolerance (`scx_curve::sampled_curve_curve_gap`).
The overlaps are then given unproved: `Curve::proved_along` is not asked of them. Under
`Proofs::Prove` and `Proofs::Defer` the path pairing the overlap is proved within the reach by
`Curve::proved_along` (`Search::gives_up`), which on the stadium sweep cost 12 to 25 ms an
overlap. A decision site (class `decision`): the answer (overlaps in place of the search's
proved places) is recorded on `Meetings::owed`, settled only by a re-run under Prove. A sampled
"no" leaves the search to run on, as under Prove, and owes nothing.
Twin: scx-curve::meetings::tests::a_long_overlap_read_at_the_pins_samples_ends_the_search_under_sample_only
Owed: the overlap's paired path proved within the reach (`Curve::proved_along`), which Prove asks.
