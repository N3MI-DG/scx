Where a stepped mitre's split net's rail on its side face meets the kept face (row PF3833;
`turn::stepped_mitre`, rows PF528, PF1192, PF3781): under `Proofs::Sample` the meeting is
found as the pin's `rail_crossing_nearest` finds it, by `Surface::global_curve_intersect`'s
seeds and Newton (`scx_surface::intersect_curve_seeded`, the search of row PF3756), not by the
certified curve-surface search; under `Proofs::Prove` and `Proofs::Defer` the certified search
isolates every meeting as before. On hell.sc F21 the rail meets the kept round a few mrad from
tangent (F20's chamfer faces fold by 6.7e-3 rad at the rib), where the certified search took
half of the op under Sample. A meeting no seed's Newton reaches is missed (the turn then
refuses `Apart`, as where there is none). A decision site (class `decision`): the meeting
places the cut's and the seam's end, recorded `Basis::Decided` on the seam rib, settled only
by a re-run of the feature under Prove.
Twin: scx-blend::stepped_chamfers::the_chamfer_chain_over_the_fold_under_sample_meets_the_rail_as_under_prove
Owed: every meeting of the rail with the kept face isolated (the certified search), which scx
has under Prove; a re-run under `Proofs::Prove` replaces the meeting.
