A sampled face in a display plan under `Proofs::Defer` and `Proofs::Sample`
(`scx_tess::display_plan`): a NURBS or procedural face's sampled grid, its lattice lines thinned
to the lattice cap or not (row `PF4324`: `MAX_GRID` crossings, the pin's
`solidcore_tess::mesher::division::Division::thin` and its `Cap::GridThinned`), or an analytic
face read by its sampled bound (row `PF4476`). Its refinement adds at most the pin's
`MAX_REFINE` points (20 000) in the rounds the face is meshed in, then keeps the last
triangulation as it is, its failing and folded triangles included, instead of refusing the face
(the pin's `solidcore_tess::mesher::sag::refine`, `Cap::Refine`, which refuses no face and reads
no fold); as there, a failing triangle whose sides inside the face are all no longer than a
thousandth of the chord is kept unsplit. A helical pipe's wall winding many turns asks for
millions of lattice points at a fine chord, a sliver rim or a tiny round's wall a bound its
sampled reading never meets; so capped each is drawn, in bounded memory, and no face leaves the
display. The face is named in `PlanStats::over_chord` with the sag measured over its triangles,
and that sag (not the chord) is its `Mesh::chord_bound` entry. Owed: a mesh of the face within
the chord, which `Proofs::Prove` makes from the proved lattice or bound with no cap (as many
points as the chord asks), so only a plan of the same body under Prove settles it. The mesh is
for drawing only.
Twin: scx-make::helix_tess::a_thinned_sampled_grid_is_capped_and_named
