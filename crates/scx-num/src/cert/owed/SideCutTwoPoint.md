The cut of a side-face turn's large round by the small round's side face (row PF4526;
`turn::net_side_turn`, `turn::sampled::side_cut`, `scx_ssi::two_point::between_points`), traced
between its two given ends as the pin traces its `SM_FE_FILLET_X_SIDE_FACE` edge
(`calc_fillet_int_side_face_with_context_and_error_info`, `fillet_geom/p5.rs`, over
`srf_srf_intersection_with_context`'s two-point intersection, `two_pnts_intersection`): under
`Proofs::Sample` the curve starts at the small side rail's meeting with the large round and
ends at the large side rail's end, each dropped onto both surfaces and kept as given, the
spans between stepped by the pin's `TraceCurve` and taken by its span samples, the end landed
on as a through point (`test_point_with`); the ends within `100 approx_tol` of the given points,
as the pin checks them. That arm runs only where the march (`rib_march::between`, each end
solved onto both surfaces within `reach`) declines: where the march builds, its cut is kept
under every mode, as before (a cut kept at given ends a hair off the crossing bends tighter
than the tolerance over its short length, which the Full check's sampled shape readings mark).
Under `Proofs::Prove` and `Proofs::Defer` the march's decline refuses as before. The round
meets the side face at a grazing angle beside the sharp edge (the plate turning `k` degrees
there), so a sampled rail standing `e` off the side face puts the solved end about `e / sin k`
away: past `reach` at `k` of 1 and 3 degrees (plate-sweep `(1, 0.01, 0.2)`,
`(3, 0.1, 0.2)`), where the pin builds. A decision site (class `decision`): the rib's ends decide
the faces' trims, recorded `Basis::Decided` on the rib, settled only by a re-run under Prove.
Twin: scx-blend::join_across_leaning_side_edge::a_grazing_side_turn_builds_under_sample_at_the_pins_volume
Owed: a certified end correction at grazing angles (each end solved onto both surfaces with a
proved bound on its move from the given point, and the rails trimmed to it), which would let
Prove take the march's place here.
