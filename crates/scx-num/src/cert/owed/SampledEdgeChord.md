An edge's curve in a display plan, or a free edge curve's samples, under `Proofs::Defer`
and `Proofs::Sample` (`scx_tess::display_plan`, `scx_tess::sample_edge_curve`, rows `PF3519`,
`PF3773` and `PF4335`; NURBS curves first, every curve kind since `PF4335`): a line divided
evenly into segments no longer than its faces' size (the pin's `edge_h`, the smaller
`mesher::size::face_size` of its faces, none for a plane; `mesher::edges::sample_edge_sized`),
any other curve's samples found by bisection, each segment split until its chord lies within
the tolerance of the curve at its quarter points and middle, is no longer than the faces and
the spec ask, and turns no more than the angle (above its sag floor) or a quarter turn (the
pin's `solidcore_tess::mesher::edges::bisect_at`). Each edge's samples are the one polyline
both its faces meet, and no refusal or route reads the chord: it only sets how finely the edge
is drawn. Owed: a bound on the curve's distance from each chord between those points, as
`Proofs::Prove` proves it from interval enclosures of the curve's first two derivatives
(`scx_tess` `edge::nurbs`) or a conic's closed form (`edge::conic`, `edge::open_conic`), and
for a line the proved faces' need its segments keep (`edge::line`), so only a plan of the same body under Prove settles it. The plan
names each such edge in `PlanStats::sampled_edges`; it is for drawing only.
Twin: scx-tess::display_plan::a_sampled_plan_names_its_sampled_edges
