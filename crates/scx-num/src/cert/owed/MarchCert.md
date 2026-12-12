A traced branch whose spans the pin's marcher does not prove (research 105 §8.1, row PF3302;
research 99 §9.1a option (c)): under `Proofs::Sample` the march keeps its marched vertices,
adds no knot-line, turn or middle vertices, and samples each span's error, as the pin's
`SurfaceIntersector::trace_curve` steps along a branch by sampled points; under
`Proofs::Prove` scx's marcher certifies every span. A decision site (class `decision`): which
branches there are, and where they split, end and join, is the pin's sampled answer, recorded
`Basis::Decided` on what it makes, and only a re-run of the feature under Prove settles it.
Twin: scx-brep::op::tests::a_decision_fork_marks_its_result (the constructed site of PF3301;
PF3302's own twin replaces it when the march forks).
Owed: none beyond the Prove arm, which scx has (the certified march); a re-run under
`Proofs::Prove` replaces the sampled branches.
Unused: no library code forks it until PF3302 wires `scx_ssi::general::intersect`; the
plumbing's constructed twin site (row PF3301) names it in test code only.
