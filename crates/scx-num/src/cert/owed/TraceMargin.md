A curve the general intersector's field route traces against an analytic side under the march's
sampled arm (`DecisionSite::MarchCert`, `Proofs::Sample`; row PF3663): a vertex whose foot on
the field side lies just past that side's extent is read as on the face, as the pin's trace
reads it (`trace2d::Emit::point_at`: the foot's margin in the domain, each way over the
domain's width, at least -1e-12). A curve running along a rim at rounding distance then stays
one branch instead of leaving and re-entering the face at every vertex whose foot wobbles
across the rim. The point read so may lie past the face by up to 1e-12 of its extent's width,
and the branch may run on past the rim by that much. NURBS field sides keep the certified
reading (a foot past a NURBS side clamps to its domain, `past_end`). Under `Proofs::Prove` and
`Proofs::Defer` only a foot inside the extent is inside.
Owed: a proof that each point read inside by the margin is within the trace's bound of the
face's boundary, or the certified reading (a re-run under `Proofs::Prove`).
