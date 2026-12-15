A face of a sampled display mesh (`scx_tess::display_mesh`, row `PF2598`): a NURBS or
procedural face held to the chord by its sag measured at each triangle's middle and its sides'
middles, along the surface normal there, with its lattice spaced by its bends read at 9 by 9
sample points of its box (the pin's `solidcore_tess::mesher::sag::refine` and
`mesher::size::face_size`). Owed: a bound on the surface's distance from each triangle between
those points, as `scx_tess::plan` proves it from enclosures of the net's second partials. The
mesh is for drawing on screen only: it is a `DisplayMesh`, never a `Mesh`, so it reaches no
export, mass or check.

The same site keeps as creases only the net's C0 knot lines the surface folds across (its normal
turning past the display's turning bound at a sample point along the line, read from the
one-sided partials) or is not continuous across (row `PF4450`): the pin's display mesher has no
crease pass. A line dropped there is meshed across like any other place, held by the same sag
measured; the proof owed is the same bound, now also across those lines.
