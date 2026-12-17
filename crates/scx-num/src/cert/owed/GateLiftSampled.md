An offset's gate (`scx-offset` `join::pairs_asked`, row PF4905): whether two faces of the moved
body pass through each other, the crossing that refuses the move as a change of topology. Each
band the crossing search lays along a shared edge reads how far each face's trim lies from the
edge (`scx_check` `gaps::trim_bound`): where the records are under the use's allowance its lift
is measured. Under `Proofs::Sample`, on a costly use (a NURBS curve, or a NURBS or procedural
surface), the lift is read by the pin's trim samples (`scx_surface::pcurve_trim_seen_gap`,
doubled, as `gaps::sampled_use` reads it, the pin's `topology::edgeuse::p3::sampled_trim_gap`)
where that is within the allowance; otherwise, and under `Proofs::Prove` and `Proofs::Defer`,
by the certified `pcurve_edge_gap` search as before. Taken only where the body has a costly
curve edge, decided up front. The pin has no such gate: it moves the faces and checks the result
at level 2, which reads the edge's tolerance and, with "Certify geometry" off, samples its trims.
A decision site (class `decision`): the build-or-refuse decision is recorded `Basis::Decided` on
the result, settled only by a re-run of the feature under Prove.
Twin: scx-offset::curved_corners::the_seam_pin_gate_reads_trim_lifts_by_samples_under_sample_only
Owed: the certified lift of each such use (`pcurve_edge_gap` to a quarter of the zone), which
scx has under Prove; a re-run under `Proofs::Prove` decides it (seam pin alone -0.2: about 47G
instructions op only under Prove against about 2.2G under Sample).
