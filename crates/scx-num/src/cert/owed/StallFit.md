A blend whose trace is the pin's sampled one (decision site `SampledTrace`) and is refused
`Stalled` or `Rail` (row PF3955, `scx-blend` `insert`): under `Proofs::Sample` the refusal is
named by the fit the pin asks before any run is traced (`fit_of_end_past_side_edges`): too
large where an End's rail runs past its side edge at a smaller ball than the asked one. The
sampled trace's route is the probes', never the centre curve the certified pieces may choose,
so it can stall where a certified trace would reach that same refusal. Under `Proofs::Prove`
and `Proofs::Defer` the trace's own refusal stands. A decision site (class `decision`): only a
refusal is renamed, never a build; a re-run under Prove settles it.
Twin: scx-difftest::t_fillets::a_sampled_trace_that_stalls_is_refused_by_the_pins_past_side_fit
Owed: the certified trace (pieces proved, the route chosen by them), which scx has under Prove;
a re-run under `Proofs::Prove` decides it.
