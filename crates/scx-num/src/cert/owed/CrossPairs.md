The face pairs a per-feature check left unasked under `Proofs::Defer` or `Proofs::Sample`
(row PF3765, ruled 12-13): a check at `Scope::Feature` in a cx that does not prove
(`scx_check::check_since`, `check_edit`, `check`, and `scx_check::check_feature`, which
SolidCraft calls after each feature) asks whether two faces cross or two shells touch only
for the pairs with a face the feature made or changed (`scx_check::pairs_since`), or for
none (`check`, `check_edit`). Every other pair whose boxes meet is left unasked: it is not
taken as checked, and each face of such a pair is listed in `Findings::unchecked` with this
kind, so `Findings::is_proved` is false. A pair the operation's own cross proof names as
`Met` (the op asked it), or the tube lemma decides, is decided and not listed. A pair it names
as `Inherited` stands on the operand's own check having passed it, which under Defer and
Sample owed its pairs rather than asking them, so it is owed and listed too. The pin asks no face-pair question at any
check level (its `CheckLevel::All` has none), so there is no pin method and no parity debt:
under `Proofs::Prove`, `check_feature` asks every pair (`Scope::Full`).
Owed: the face-pair part of `Scope::Full` (`scx_check::faces_cross`) on the pairs of the
listed faces, after which the body is proved not to cross itself as `Scope::Full` proves it.
Twin: scx-check::check_feature::a_deferred_feature_check_owes_the_untouched_pairs
