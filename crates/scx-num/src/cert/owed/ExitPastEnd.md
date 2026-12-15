Where a round's march runs on past its edge's end and the end station of a span there cannot be
proved (row PF4311; `Tracer::exit_tracked`, the station of the span's last knot,
`Tracer::knot_station`): under `Proofs::Sample` such a span is read as holding no exit and the
leg runs out there; the plan's End then cuts the round on its plane, which lies before the span.
F21 on F20's chamfers: the forward leg of edge 132's round, past the edge's end at t 18.5655,
nears a limit point of the sections at t 18.6452458, and the proof of its last Newton knot's
station (row PF4119) is singular there (`Station` `Undecided`, residual about 0.37). Its rail on
the chamfer F54 already stands on F54's corner with the next chamfer, the pin's rail end. The pin
traces its rails as the SSI of the offset supports, extended past their domains
(`FilletIntersector::compute_next_point` through `c4_trace`, `FilletSolver::domain_extension`):
it has no spine parameter and so no limit point and no station proof, and its End at the corner
cuts the round on the square plane there. Under `Proofs::Prove` and `Proofs::Defer` the station
is proved or the run refuses, as before. A decision site (class `decision`): that no rail leaves
its face over such a span is read without a proof, recorded `Basis::Decided` on the faces built
from the run.
Twin: scx-blend::hell_rim_chamfer::f21_rounds_the_chamfers_inner_rim_on_the_new_f20
Owed: a certified station at the span's end past the edge's end near a limit point of the
sections (or a certified reading that no rail leaves its face over that span); a re-run under
`Proofs::Prove` refuses where neither holds.
