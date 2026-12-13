An edge's NURBS curve in a display plan under `Proofs::Sample` (`scx_tess::display_plan`, row
`PF3519`): its samples found by bisection, each segment split until its chord lies within the
tolerance of the curve at its quarter points and middle, is no longer than the faces and the
spec ask, and turns no more than the angle (above its sag floor) or a quarter turn (the pin's
`solidcore_tess::mesher::edges::bisect_at`). Owed: a bound on the curve's distance from each
chord between those points, as `Proofs::Prove` and `Proofs::Defer` prove it from interval
enclosures of the curve's first two derivatives (`scx_tess` `edge::nurbs`). The plan names each
such edge in `PlanStats::sampled_edges`; it is for drawing only.
