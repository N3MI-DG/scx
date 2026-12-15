A NURBS or procedural face in a display plan under `Proofs::Defer` and `Proofs::Sample`
(`scx_tess::display_plan`, row `PF4310` lever (b)) whose sampled grid's triangles are held to
the chord by the sag measured at their middles and at each inner side's middle alone, as the
pin's `solidcore_tess::mesher::sag::refine` reads a side (`sag_of`: one read at the mean of its
ends' parameters against the mean of its corners' surface points; its display path's
`solidcore_tess::mesher::cdt::refine_sag` reads a side the same way), not at its quarters too.
The middle sees the whole of a side's sag where the surface is its second-order form along it;
where the bend gathers toward one end of a side (PF2912: a side whose middle reads 0.095 rising
to 0.129 at seven tenths of its length) the quarters see more, so a triangle may be kept with a
side past the chord there. Owed: the sag read at the quarters as well (the Prove arm,
`sampled::SIDE_AT`, which `display_mesh` reads), and in the end a chord proved over each
triangle, which only a plan of the same body under `Proofs::Prove` settles. The mesh is for drawing only; the plan's mark is
`PlanStats::side_middle_basis`.
Twin: scx-tess::display_plan::a_sampled_plans_sides_are_read_at_their_middles
