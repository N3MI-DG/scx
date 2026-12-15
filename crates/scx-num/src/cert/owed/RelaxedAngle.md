A face in a display plan under `Proofs::Sample` (`scx_tess::display_plan`, row `PF3222`)
whose turning bound was relaxed. Either it is bounded by more than `MAX_ANGLE_BOUNDARY` (4096)
segments, or it shares a curved edge with such a face. Its curved edges are sampled again under
`TessSpec::relaxed`, the angle doubled a level at a time and dropped from `MAX_RELAX` (4) or past
half a turn. The face then meshes under the same relaxed rules (the pin's
`solidcore_tess::mesher::relax_crowded_faces` with `size::Turn::relaxed`). The chord still
holds. A decision site (class `decision`, its fork in `scx_tess` `wire::wire_levels_for`,
asked only where the spec asks an angle and a meshed face is crowded): the sampled arm
chooses which faces keep the asked angle, so the triangles differ from the Prove arm's, which
keeps it on every face (as `Proofs::Defer` does); no refusal reads it. The plan names each
such face in `PlanStats::relaxed_faces` and the site's mark in `PlanStats::relaxed_basis`
(`Basis::Decided`), and `PlanStats::relaxed_owe` gives this kind. It is for drawing only.
Twin: scx-tess::sc_b27_display::a_face_crowded_with_holes_gets_a_coarser_angle_and_bounded_work
Owed: none beyond the Prove arm, which scx has (the asked angle on every edge and triangle);
a plan of the same body under `Proofs::Prove` or `Proofs::Defer` replaces it.
