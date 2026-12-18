Whether a blend's size fits its faces, read from the feet of the fit's balls on NURBS supports
(row PF3745; `scx_blend::fit::fit_feet`, the fits of `insert`: corners, faces and the reaching
face): under `Proofs::Sample` each foot the fit drops (`ball_through`'s drops of a point and of
a ball's centre on a support) is the pin's global point solve, `Surface::global_point_solve`
reached through the fit's `drop_point` (`fit_size::ball_touching`), in scx's form
`Surface::invert_in_arm` (seeds from the surface's `PatchTree`, Newton from each, no region
bounded). A foot may then be a local nearest only, so the size the fit names (and whether the
blend is refused as too large) is the pin's sampled answer; under `Proofs::Prove` and
`Proofs::Defer` the certified search (`Surface::invert`) finds the global nearest. One fork
a fit, decided up front on whether any of its balls' supports is NURBS (every other kind
answers in closed form or by the certified search alike). A decision site (class `decision`):
the size decides what is built, recorded `Basis::Decided` on the result, settled only by a
re-run of the feature under Prove.
Twin: scx-blend::fit::tests::a_ball_s_centre_follows_its_sheet_in_every_mode
The twin runs a fit's fork through a ball's centre drops under Prove, Defer and Sample, with and without a NURBS support;
scx-surface's `a_sampled_foot_near_the_surface_is_the_certified_one` holds the foot itself.
Other users of the fits' feet (`room_on_asked_faces`' edge fit, `taken_whole`, the ball gap)
run the certified feet in every mode.
Owed: none beyond the Prove arm, which scx has (the certified branch and bound); a re-run
under `Proofs::Prove` replaces the sampled feet.
