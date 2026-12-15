A face in a display plan under `Proofs::Sample` (`scx_tess::display_plan`, row `PF3222`)
whose turning bound was relaxed. Either it is bounded by more than `MAX_ANGLE_BOUNDARY` (4096)
segments, or it shares a curved edge with such a face. Its curved edges are sampled again under
`TessSpec::relaxed`, the angle doubled a level at a time and dropped from `MAX_RELAX` (4) or past
half a turn. The face then meshes under the same relaxed rules (the pin's
`solidcore_tess::mesher::relax_crowded_faces` with `size::Turn::relaxed`). The chord still
holds. Owed: the asked angle on those edges and triangles, as `Proofs::Prove` and
`Proofs::Defer` keep it on every face. The plan names each such face in
`PlanStats::relaxed_faces`, and `PlanStats::relaxed_owe` gives this kind. It is for drawing
only.
