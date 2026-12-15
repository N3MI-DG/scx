Whether a round whose rail is off its face at the edge's middle (`Overflow::Off`), and whose
roll is not built, overflows that face between the edge's ends (row `PF4488`; the pin's
`rails_fit_their_faces_judged_with_ops` and `side_edge_ends` in `choose_cliff_overflow`;
`scx_blend::off_judge::judged`), read under `Proofs::Sample` to refuse the overflow by the
pin's class (`InsertError::NoRoom`, then named too large where the edge's rails name a fit)
before the crease trim. The rails are read at 33 even stations of each edge (the ball's
sections as Newton leaves them) and each foot told against its face; a run off the face
between the ends overflows; a run off at an end is found by halving between stations, and the
face's edge nearest the crossing (by 64 chords of each edge) says whether it is a side edge at
that end, which the corner there trims (the pin builds a square pyramid's apex chamfer so). A
run off the face shorter than a station's step is not seen, and a crossing near two edges may
be read at the wrong one. A convex round's rail nowhere on its face (a closed edge's too, row
`PF4475`) is refused as into the material (`InsertError::IntoMaterial`, the pin's
`RoundIntoMaterial`) where the face's edge nearest its foot at the station nearest the edge's
middle (by the same chords) is concave; a foot nearer another edge than the pin's exact drop
says may be read at the wrong one.
A decision site (class `decision`): the judgement decides whether the feature is refused,
recorded `Basis::Decided`, settled only by a re-run under Prove.
Arms pending: no certified arm yet; under `Proofs::Prove` and `Proofs::Defer` the crease trim
goes on as before.
Owed: the leave classification certified for an Off chain, as the trace certifies a traced
rail's leaves (`leave::leaves`): each rail's crossings of its face's boundary bracketed and
proved, from end to end.
Twin: scx-blend::overflow_no_room::a_notched_floor_refuses_its_inside_chamfer_too_large_under_sample
