A round's or chamfer's rails traced by the pin's sampled trace because the caller samples (row
PF3742; research 105): under `Proofs::Sample` every blend trace the plan runs marches its
stations in `f64` (`Blend::rail_knot_sampled`, the pin's `sm_GnSolveStation` march in
`blend::fillet_solver`) and takes each span by the pin's sampled accuracy
(`Blend::rail_span_sampled`, `FilletIntersector::test_span_accuracy`), in place of the
certified rail knots (an interval Taylor series and a Krawczyk box test) and span series;
the net is the pin's sampled fit (`Blend::to_nurbs_sampled`), as [`Owed::TraceContraction`]'s
and [`Owed::TraceAtSeam`]'s. Under `Proofs::Prove` and `Proofs::Defer` the certified march
runs, unchanged. A decision site (class `decision`): where the rails leave their faces, cross,
close or end is read from the sampled march, recorded `Basis::Decided` on the faces built from
the run, and only a re-run of the feature under Prove settles it. A run already traced sampled
for its own reason (a seam, a contracted box test, an earlier round's net) keeps that kind.
Twin: scx-blend::slant_rim::a_round_is_traced_by_samples_under_sample_only
The fork is the trace's run (`trace::run`, the one place a plan's tracer is made); traces
asked outside a plan (`trace`, the band cut's sections, contacts) run the Prove arm in every
mode. Its `when` also keeps the certified march, decided from the link before it is traced,
for a run scx finishes by a certified step the sampled march does not feed: toward an end
where its faces meet tangentially (`Tracer::vanishes`, closed by the certified closing piece
of research 80 `BL52d`), into a corner (another asked edge's blend at an end that is no join),
on past a net's open end (the PF997 lens cuts that net, proved). It is asked once per chain:
where any link of a chain is kept certified so is every link, so that no sampled net is
joined to a certified one.
Owed: none beyond the Prove arm, which scx has (the certified march); a re-run under
`Proofs::Prove` replaces the sampled rails.
