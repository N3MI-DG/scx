A NURBS or procedural face in a display plan under `Proofs::Defer` and `Proofs::Sample`
(`scx_tess::display_plan`, row `PF4324`) whose sampled lattice lines were thinned to the
lattice cap (`MAX_GRID` crossings, the pin's `solidcore_tess::mesher::division::Division::thin`
and its `Cap::GridThinned`): its refinement adds at most the pin's `MAX_REFINE` points (20 000)
in the rounds the face is meshed in, then keeps the last triangulation as it is, its failing
triangles included, instead of refusing the face (the pin's `solidcore_tess::mesher::sag::refine`,
`Cap::Refine`). A helical pipe's wall winding many turns asks for millions of lattice points at
a fine chord; so capped it is drawn in bounded memory. The face is named in
`PlanStats::over_chord` with the sag measured over its triangles, and that sag (not the chord) is
its `Mesh::chord_bound` entry. Owed: a mesh of the face within the chord, which
`Proofs::Prove` makes from the proved lattice with no cap (as many points as the chord asks), so
only a plan of the same body under Prove settles it. The mesh is for drawing only.
Twin: scx-make::helix_tess::a_thinned_sampled_grid_is_capped_and_named
