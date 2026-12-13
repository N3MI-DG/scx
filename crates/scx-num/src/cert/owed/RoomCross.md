A blend's room check (row BL40, `scx-blend` `room::breaks`; row PF3871): whether a new face of
the blended body crosses a face it shares no vertex with (or one across a partner round), the
crossing that refuses the blend as `blend_breaks_through`. Under `Proofs::Sample` those pairs
are asked with the general intersector's sampled march (each traced branch's spans taken by
the pin's span test, as `SurfaceIntersector::trace_curve` takes them, none proved:
`scx_ssi::general::March::sampled`), so a crossing found or missed is what those samples read.
The pin has no room check at all: it builds such a blend unchecked; its marcher is the nearest
pin method. Under `Proofs::Prove` and `Proofs::Defer` every span is proved, as before. A
decision site (class `decision`): the build-or-refuse decision is recorded `Basis::Decided` on
the result, settled only by a re-run of the feature under Prove.
Twin: scx-blend::hollow::the_room_check_is_a_sampled_decision_under_sample_only
Owed: the certified crossing test (every traced span proved), which scx has under Prove; a
re-run under `Proofs::Prove` decides it.
