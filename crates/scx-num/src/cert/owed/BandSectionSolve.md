How a convex blend's band check reads the ball's section at each of its stations (row PF3746;
`scx_blend`'s `band_cut::sections_read`, inside either arm of `DecisionSite::PointClass`; the
pin's `BandCutsThePart`): under `Proofs::Sample` each station's section is the pin's `f64`
section solve, `ball_section_at` (the edge's point dropped on each face, Newton on the ball's
system from there, the guess's contacts where a drop finds none; in scx
`trace::ball_regular::section_at`), on the blend the trace builds once for the edge, and where
that section takes all of the part between its rails it is solved again from the neighbouring
station's section and the one nearer the edge judged (the pin's `keeps_material_nearest`,
T-4812). Under `Proofs::Prove` and `Proofs::Defer` each station is the trace's first station
there read without its proof (`trace::sections_along`, row PF3811). Newton's root may be
another section in the station's plane than the band's own, so whether a station keeps
material, and so whether the blend is refused as cutting the part, is the pin's sampled answer.
A decision site (class `decision`): the refusal decides the result, recorded `Basis::Decided`
on it, settled only by a re-run of the feature under Prove. The judgement itself (32 stations)
still owes `BandCutSections` in every mode.
Twin: scx-blend::band_cut::the_band_sections_are_sampled_decisions_under_sample_only
Owed: none beyond the Prove arm, which scx has (the trace's first station at each station, its
root unproved since PF3811 as the judgement is sampled in every mode); a re-run under
`Proofs::Prove` replaces the sampled sections.
