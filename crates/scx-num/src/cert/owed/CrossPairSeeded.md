Where two plane curves of which neither has an implicit form meet (two Bézier curves, or a Bézier
curve and a flat conic arc; row PF4960, `scx_planar::crossings_under`, its arm in `scx-planar`
`cross/pair/sampled.rs`), found under `Proofs::Sample` as the pin's `global_curve_intersect`
finds them: both curves as NURBS curves, `scx_curve::Curve::meetings_under` under
`Proofs::Sample` (its own sampled arm `MeetingsSeeded`, the pin's seeded leaf search), the reach
the resolution. The pin gives no multiplicity: an end the two curves share to the bit is the
exact end meet the Prove arm gives (corner or tangent by exact orientations, curvatures
certified); any other point is one simple crossing where the Krawczyk operator over the box of
the point's parameters, widened by the resolution over each curve's speed there, proves exactly
one crossing in it, else a touch (multiplicity 2, not exact). A meeting the pin's seeds miss is
missed, two closer than the resolution are one, and a shallow crossing the small box cannot
prove is given as a touch.
Arms prove+sample: `cross::pair`'s certified isolation (box separation and the Krawczyk
operator on both parameters, PF4894) is the Prove arm and runs under `Proofs::Prove` and
`Proofs::Defer`. A decision site (class `decision`): which meets two curves have decides the
regions, imprints and visibility built from them, recorded on `Crossings::owed`, settled only by
a re-run under Prove.
Twin: scx-planar::cubic_pairs::the_pins_route_gives_the_same_meets_under_sample
Owed: every meet found and its multiplicity: the Prove arm's isolation.
