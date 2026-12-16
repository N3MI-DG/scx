A projected curve's image on a surface with no closed form for it (row `IN4b`, the
pin's `surface::surface::create_parallel_projection_curves`): the curve is swept both
ways along the direction and the sweep is intersected with the surface by the general
intersector, each branch traced to the resolution's approximation length, then
re-traced by the pin's Hermite cubic spans within the caller's tolerance (the pin's
`approx_tol_3d`, `scx_ssi::general::refit`, PF4627; the traced branch where the spans
do not pass), and the branch is cut to the face by the sampled trim. Owed: the
refit's sampled span test and its point solve beside a touch (as [`Owed::TracedSpan`]
and [`Owed::TangentContact`] owe them), and the trim's bound ([`Owed::ProjectTrim`])
on the branch.
