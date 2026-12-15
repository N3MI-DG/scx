Where a round's rail leaves its face in a traced span (row PF4301; `Tracer::exit_tracked`, the
march's exit search of each span whose cell is not proved inside the face): under
`Proofs::Sample` the rail's feet are read at the span's quarters, on its Hermite interpolant,
and at its end station, each by the point-in-face test (`Tracer::sampled_exit`). The first
foot read off the face is solved as a station and read again; held within the tolerance of the
boundary it is on the face (`Track`, `Tracer::held_on_face`), else the rail leaves in that
quarter and the certified search reads that quarter alone, at the whole span's cell depth
(`Tracer::first_exit`, row PF4353): the exit is bracketed as under Prove. Only which spans hold
an exit is read from the samples. The pin traces its rails on the extended supports and classifies
each against the face's boundaries after the trace (`classify_rail`, its
`curve_on_classify_cached`); scx keeps the exit inside the march, and this arm is its own
faster sampled read of it (the 12-15 rule: Sample mode is for speed). Under `Proofs::Prove`
and `Proofs::Defer` the certified search runs: the span's sub-cells, each proved by a
Krawczyk box (`Blend::rail_cells`), classified against the face down to three halvings
(`Tracer::first_exit`). On a small round whose rail runs near its own spine edge every cell
meets that edge, and the certified search halves every span to the floor: on the r 0.1
torus-cone touch-start round it was 87% of the op; this arm takes that op from 10.6G to
2.35G instructions (the pin 4.57G). A decision site (class `decision`): which
spans keep the rail on its face, and where it leaves, is read from the samples, recorded
`Basis::Decided` on the faces built from the run. A rail that leaves and returns between two
samples is read as staying on the face.
Twin: scx-blend::trace::tests::sampled_exits_meet_the_certified_ones
Owed: the certified per-span exit (`Tracer::first_exit`: proved sub-cells classified against
the face), which scx has under Prove; a re-run under `Proofs::Prove` replaces the samples.
