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
Under `Proofs::Sample` (only), a pair the check does ask and cannot settle (its crossing search
left `FacesCross`, `ShellsTouch`, `SsiRefused` or `FacesTangent` undecided: unresolved, stalled,
spent or at the allowance) is owed the same way rather than undecided, at any scope that asks
pairs (`Scope::Full` too), row PF4322 (Brett 12-15): each of its faces is listed with this kind
and nothing about the pair is reported as checked. A proved crossing stays a finding in every
mode; Prove and Defer leave an unsettled pair undecided as before. That reader is a mode reader
in `scx_check`'s `checked` (site lint L3), not a second fork; its test is
scx-boolean's `interference::a_crevice_pair_the_check_cannot_settle_is_owed_under_sample_only`.
A blend's room check owes it too, in every mode (`scx_blend`'s `room::breaks`, row PF7422): a
round run on past its edge's end grows a wall beside it, and a pair of that wall and a face near
it that the crossing test could not settle is noted on the wall, which is not proved clear.
Under Prove a check of an edit owes it where it goes by an earlier result that left pairs out (issue #2468):
`check_since` lists the faces of each pair of two faces the edit left alone that no check before has asked, and
`check_edit`, which asks no pair, those of a pair the earlier result had open or wrong and the edit touched.
Owed: the face-pair part of `Scope::Full` (`scx_check::faces_cross`) on the pairs of the
listed faces, after which the body is proved not to cross itself as `Scope::Full` proves it.
Twin: scx-check::check_feature::a_deferred_feature_check_owes_the_untouched_pairs
