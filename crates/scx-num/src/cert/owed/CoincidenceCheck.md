Whether an edge's curve lies on a face's NURBS surface, as the pin's coincidence check reads
it before any search (row PF3627; `scx_surface::intersect_curve_ranged`, `nurbs_hits`
`Search::coincident`, called from `scx_boolean` stage 2, `contact::ef`): under
`Proofs::Sample` the curve's middle is dropped to the surface as
`Surface::simple_coincidence_checker` drops it, by the global point solve with no bound
(`Surface::invert_sampled`: seeds from the surface's `PatchTree` and Newton), not by the
certified search; the check's other points are Newton from the last foot in either mode. The
answer picks the route: a curve read as lying on the surface is answered by its stretches
(`Owed::CoincidentRange`), any other is searched. Under `Proofs::Prove` and `Proofs::Defer`
the middle's foot is the certified global nearest (`nurbs_invert::invert`). A decision site
(class `decision`), recorded `Basis::Decided` on the result, settled only by a re-run of the
feature under Prove.
Twin: scx-boolean::nurbs::stage_two_feet_are_sampled_decisions_under_sample_only
The twin runs the NURBS Boolean cases under Prove, Defer and Sample.
Owed: none beyond the Prove arm, which scx has (the certified search for the middle's foot);
a re-run under `Proofs::Prove` replaces the sampled route.
