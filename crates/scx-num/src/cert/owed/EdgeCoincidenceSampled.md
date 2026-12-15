Whether a section's curved piece that the Boolean's samples read along a face's boundary edge
runs along it, decided at the pin's samples (row PF4447, case 1391; `faceface::runs_along`,
`sampled::edge_coincides`). Where neither curve is a line or a circle the pair has no closed
form, and under `Proofs::Prove` and `Proofs::Defer` the piece and the edge's stretch between
the feet of its ends are proved within the edge's coincidence along a paired path
(`Curve::proved_along`): on 1391 (a flange's section along a bent tapered loft's rational
edge) that one proof was 43% of the operation. The pin never asks it there: its edge
intersector (`intersect_edges_mut`) runs `global_coincidence_checker`, which drops the curves'
ends on each other and reads the gap between the drops by `curve_max_distance_between` at the
larger degree plus 3 even samples with `max_needed` the tolerance
(`scx_curve::sampled_curve_curve_gap`), and `classify_edge_interval` then finds the piece's
midpoint already on the edge and returns early. Under `Proofs::Sample` the piece's two ends
within the reach of their feet and the edge's stretch, at those samples, within the reach of
the piece, read it along the edge. A sampled "no" leaves the piece to the proofs after the
paired path (the vertex ball's retry, the seam's halves, the proof that it leaves the edge), as
under Prove: a proof of the paired path implies the samples' "yes". A decision site (class
`decision`): the edge is recorded `Basis::Decided` on one of its pieces in the result, settled
only by a re-run of the feature under Prove.
Twin: scx-boolean::tests::vertex_ball::a_curve_within_an_edges_coincidence_is_read_along_it_at_the_pins_samples_under_sample_only
Owed: the paired path proved within the reach (`Curve::proved_along`), which Prove asks.
