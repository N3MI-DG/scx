A traced branch whose spans the pin's marcher does not prove (research 105 §8.1, row PF3302;
research 99 §9.1a option (c), research 104 SP-S3): under `Proofs::Sample` the march keeps its
marched vertices and its knot-line and turn cuts, and takes each span by the pin's span test
(`SurfaceIntersector::test_span_accuracy`: five inner samples within the tolerance of both
surfaces and of the intersection, and a tangent turn of at most 20 degrees), halving a span
it rejects as the pin halves a step, in place of the residual enclosure and the Krawczyk test;
under `Proofs::Prove` and `Proofs::Defer` scx's marcher certifies every span. A decision site
(class `decision`): which branches there are, and where they split, end and join, is the
pin's sampled answer, recorded `Basis::Decided` on what it makes, and only a re-run of the
feature under Prove settles it.
Twin: scx-boolean::march_cert::the_march_decides_its_spans_under_sample_only
The fork is the Boolean's face-face stage (`scx_ssi::general::intersect_crossing_under`), and
its arm reaches every march that stage runs, the field route's included; the
other callers of the march (the blend, offset and sweep crossings, the rim and tangent routes)
run the Prove arm in every mode. The plumbing's constructed site stays in
scx-brep::sample_sites::a_decision_fork_marks_its_result.
Owed: none beyond the Prove arm, which scx has (the certified march); a re-run under
`Proofs::Prove` replaces the sampled branches.
