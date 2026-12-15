Where two curves meet, under `Proofs::Sample` found as the pin's sampled curve-curve intersector
finds them instead of by the certified search (row PF4563; `scx_curve::Curve::meetings_under`,
its `meetings::seeded::route`). Where one curve is a NURBS curve, each curve is cut into the
pin's curve-cache leaves (hull breaks, halved while a leaf turns more than 15 degrees), leaves
whose boxes meet within the reach are paired (`SM_SO_INTERSECTION_TEST`), and each pair is
solved as `SmCCIGlobalSolver::LocalSolve` solves it: the chords decide whether one meeting only
is possible, ends meeting past the chords' crossing are taken, each end of a curve is dropped on
the other leaf, and the pin's guesses are polished to the curves' nearest approach and kept by
its `filter_solution`. Where one pair is all and its meeting crosses clearly (within a thousandth
of the reach, or at more than 20 degrees), no overlap is searched for (the pin's one-leaf exit);
otherwise the overlaps are the certified search's, read as `OverlapReadSampled` reads them. A
meeting no guess's polish reaches is missed, and two meetings within the reach of each other are
given as one. Under `Proofs::Prove` and `Proofs::Defer` the proved places (`Curve::proved_places`)
bound every meeting. A decision site (class `decision`): which meetings two curves have decides
rims, trims and topology; the answer's `Meetings::owed` carries the kind (an overlap read at
samples owes its own kind instead), settled only by a re-run under Prove.
Twin: scx-curve::meetings::tests::the_pins_seeds_find_the_crossings_the_certified_search_proves_under_sample_only
Owed: every meeting bounded by proved places (`Curve::proved_places`), which Prove asks.
