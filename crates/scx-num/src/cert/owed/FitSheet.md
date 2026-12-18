A fit ball's foot on the continuing sheet (row PF5557; `scx_blend::fit::ball_through`, its
drops through `fit::foot_from`): the centre of a ball through a boundary point, at each trial
radius after the first, is dropped on the other face's NURBS or procedural surface from the
last foot, as the pin's fit drops it (`fit_size::ball_touching` passing `guess_uv` to
`Surface::drop_point`, `drop_point_from`): Newton from the last foot, kept where the pin's
`drop_result_verdict` (plus scx's second-order test, docs/12 `drop-verdict-takes-a-saddle`)
calls it a foot. The route is chosen before the search from the surface's kind. The foot so
found is a local foot on the sheet the ball touched at the last radius, not the global
nearest: the nearest can jump to another sheet (a blade's flank to its tip) where the
touching function is not continuous, so the global nearest is not what is wanted.
Pending (no Prove arm): `Proofs::Prove` and `Proofs::Defer` run the same drop and the fit's
result carries this debt. Owed: a bound on the contact of the ball with the continuing sheet
(an enclosure of the ball's least distance to the sheet's patch about the last foot, and of
the radius where it equals the offset), replacing the local Newton's verdict.
Twin: scx-blend::fit::tests::a_ball_s_centre_follows_its_sheet_in_every_mode
