The exact coincidence certificate of two NURBS faces' surfaces as the boolean asks it (row
PF4645; `scx_nurbs_surface::coincide::within_budget`, read by `scx_ssi::analytic` for a
face pair's closed form): under `Proofs::Sample` the proof spends at most the pin's
`MAX_EXACT_WORK` (16384 units: one per Bézier piece decomposed exactly, one per grid cell
restricted exactly, over all candidate maps), as the pin's `base_coincidence_check` asks it
(`certify_nurbs_full_coincidence_cancellable`, `BooleanQuestion`, pin #32774). Past it the pair
is not certified one surface, and the boolean reads it by its general method, as the pin falls
back to its tolerance checks. Under `Proofs::Prove` and `Proofs::Defer` the proof has no
budget. Only a pair that keeps matching cell after cell gets near the budget: the proof stops
at the first cell that is not identical. A decision site (class `decision`): whether the pair
is one surface decides the faces' trims, recorded `Basis::Decided`, settled only by a re-run
under Prove.
Twin: scx-ssi::analytic::coincide_budget_tests::a_coincidence_past_the_budget_is_read_by_the_general_method_under_sample
Owed: the certificate past the budget (or a bound on the exact work a coincident pair needs),
which would let Sample keep the proof whole.
