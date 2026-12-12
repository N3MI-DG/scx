An edge's gap from its face, or a use's from its edge, that the check's certified search left
undecided (a bracket that straddles its allowance, or one the search could not narrow), decided
instead by the pin's sampled edge/face gap under `Proofs::Sample` (row `PF3509`): the largest
distance from the face's surface over 20 samples of the edge's curve (on a NURBS curve the ends
and centre of every knot span), each foot found by Newton from the last sample's
(`scx_surface::sampled_curve_surface_gap`), within the question's allowance. The pin's
`topology::edgeuse::p1::calc_max_edge_face_gap` (`SmEdgeuse::CalcMaxEdgeFaceGap`, its gap
function `heal::gap::GapFunction::max_gap_sample`), which solidcore's model check compares with
the edge's tolerance (test 4). The edge is listed in `Findings::unchecked` whenever the arm runs.
Arms prove+sample: the certified search is the Prove arm, and Prove mode leaves what it cannot
decide undecided, as before. Owed: the gap between samples is not
seen, and a sample's foot is a local one, so the distance may be over- or understated; a
certified bound narrow enough to decide at the allowance (headroom in the recorded accuracy, or
a closed form of the gap) would settle it.
