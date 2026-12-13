Whether a vertex lies on a face of the other operand, read from its foot on the face's NURBS
surface (row PF3627; `scx_boolean` stage 2, `contact::vf`): under `Proofs::Sample` the foot
is the pin's global point solve, `Surface::global_point_solve` (`SurfPtGlobalSolver::solve`:
a rough guess from the control net, a local Newton solve from it, and up to `MAX_NET_STARTS`
more starts from other local minima of the net where that foot lies off the surface,
#22991), in scx's form `Surface::invert_sampled` (seeds from the surface's `PatchTree`,
Newton from each, no region bounded). The foot may then be a local nearest only, so the
vertex read as apart from the face (foot farther than the reach) is the pin's sampled
answer; under `Proofs::Prove` and `Proofs::Defer` the certified search
(`nurbs_invert::invert_gapped`) finds the global nearest. A decision site (class
`decision`): whether a contact is made decides topology, recorded `Basis::Decided` on the
result, settled only by a re-run of the feature under Prove.
Twin: scx-boolean::nurbs::stage_two_feet_are_sampled_decisions_under_sample_only
The twin runs the NURBS Boolean cases under Prove, Defer and Sample; scx-surface's
`a_sampled_foot_near_the_surface_is_the_certified_one` holds the foot itself.
Owed: none beyond the Prove arm, which scx has (the certified branch and bound); a re-run
under `Proofs::Prove` replaces the sampled foot.
