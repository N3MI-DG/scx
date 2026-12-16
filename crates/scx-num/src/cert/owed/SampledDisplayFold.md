A triangle of a display plan's analytic curved face under `Proofs::Sample`
(`scx_tess::display_plan`, row `PF4501`) that faces away from its surface (its normal against
the surface's at its middle) and is kept, held by its sag alone, as the pin's
`solidcore_tess::mesher::sag::refine` holds every triangle (`|(p - c) . n| <= tol`, no facing
check; the pin's display plan reads no fold and mends none). Over a ring chord on a thin tube
(SolidCraft's `issue_851` round, tube 0.001 on a ring of 21) the triangles across the tube face
away however finely they are cut. A decision site (class `decision`, its fork in `scx_tess`
`grid::Grids::folds` and, for a sampled NURBS or procedural grid, `grid::Grid::folds`, read by
`curved::sampled_bound` and `curved::refine`): the sampled arm keeps such a triangle where the
Prove arm fails it and refines, and mends no fold between two of a face's triangles either, the
face kept as its rounds leave it (PF4723: mended, a corner patch's whole triangulation was taken
again for each mend at SolidCraft's finest display step), so the triangles differ from the Prove arm's (and
from `Proofs::Defer`'s, which decides as Prove); no refusal reads it. The plan names each face
that kept one in `PlanStats::folds_held` and the site's mark in `PlanStats::folds_basis`
(`Basis::Decided`); `PlanStats::folds_owe` gives this kind. It is for drawing only.
Twin: scx-tess::defer_folds::a_thin_round_keeps_its_folds_under_sample_only
Owed: none beyond the Prove arm, which scx has (every triangle facing the surface, refined
until it does); a plan of the same body under `Proofs::Prove` or `Proofs::Defer` replaces it.
