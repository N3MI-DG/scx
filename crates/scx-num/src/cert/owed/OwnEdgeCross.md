A NURBS edge of a face whose search against itself the loop test could not settle (row
`PF5138`; `scx_check::loops`, its `own` search, an `Undecided::LoopsCross` with one edge as
both `a` and `b`): under `Proofs::Sample` the edge is listed in `Findings::unchecked` with
this kind rather than undecided, its arm `scx_check::sampled::owed_own_edges`. The pin's loop
test (`solidcore::topology::face::assert_tests::loop_crosses_itself`, `AssertValid` face test
38) pairs two different edges of a loop and skips an edge used twice, and its curve tests ask
no self-crossing, so the pin asks nothing here and the pin method is `none` (as for
`CrossPairs`, PF4322). A proved crossing is a finding before the fork and stays one in every
mode.
Arms prove+sample: the Prove arm leaves the edge undecided (under `Proofs::Prove` and
`Proofs::Defer`). A decision site (class `decision`): the check's verdict on the body reads
it, settled only by a re-run under Prove.
Twin: scx-step::sc_d6_curve_warnings::the_part_s_own_edge_search_is_owed_under_sample_only
Owed: a certified answer for the edge against itself near a stationary or near-cusp point of
the curve (the D6 part's B-spline edge, slow and zero-speed points and near-kinks), where the
search's pieces never become monotone along an axis and the pair search ends at the precision
(tier L).
