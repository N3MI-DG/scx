A patch's side met by the other patch at the pin's seeds instead of by the certified search
(row PF4388; `scx_ssi` general `rims::Work::search`, its `sampled::sides_seeded`). Every side
of each NURBS patch that may hold a rim is met with the other patch (`rims`, `rims_on`: the
rim stretches and rim points a patch pair's meeting curves start and end at). Under
`Proofs::Prove` and `Proofs::Defer` that is the certified curve-surface search
(`scx_surface::intersect_curve_ranged_under`), which finds every meeting. On the stadium sweep
the rims' searches were 18 to 19% of the op under Sample. Under `Proofs::Sample` the side is
met as the pin's `find_boundary_start_points_under` meets each iso boundary curve, by
`Surface::global_curve_intersect` (`surface_global_curve_intersect`): the coincidence check's
middle foot and the meetings by seeds from the surface's patches and the curve's pieces whose
boxes meet and Newton from each (`scx_surface::intersect_curve_ranged_seeded_under`). A
meeting no seed's Newton reaches is missed, so a rim point or stretch end may be missing. A
side is asked under Sample only inside the sampled arm of `MarchCert`, whose mark the caller
already keeps; this site's mark is not kept separately. A decision site (class `decision`).
Twin: scx-ssi::general::tests::rims::a_curved_side_met_by_the_pins_seeds_crosses_where_the_certified_search_finds_it
Owed: every meeting of the side with the other patch (the certified search, which Prove asks).
