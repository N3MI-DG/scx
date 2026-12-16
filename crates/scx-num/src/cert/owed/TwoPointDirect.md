The route a turn mitre of two nets is found by, chosen up front (rows PF4598, PF4656;
`scx_blend::turn::net_mitre`, `turn::sampled::pin_route`): under `Proofs::Sample` the pin's
route. Its section mitre takes two circle-section rounds on one plane only where their other
faces stand square to it (the pin's `upright_round` gate in `section_pair`); the pairs it
turns away go to its two-point trace between the side point and the shared rails' crossing
(`turn::two_point_or_marched`, the site `MitreTwoPointTrace`, whose basis the rib carries)
with no certified intersector before it, and to the general intersector
(`turn::traced_mitre`) only where the trace finds no rib, as the pin's `two_pnts_intersection`
falls back to its `srf_srf` intersection. Nothing is retried. Other turns keep the certified
intersector first: the ported trace leaves a kinked rib where two nets meet nearly tangent at
their rails' crossing (blend-track 18653's tilted crease, built clean by the intersector's
branch re-traced by the pin's spans, PF4442). Under `Proofs::Prove` and
`Proofs::Defer` the section mitre takes every such pair, proved or refused (the upright gate
there lost 12 of 23 builds on the leaning plate, PF4524), and the others go to the certified
intersector first, its refusal falling back to the march (RD48, `Owed::ScxRetry`). On the
leaning plate the gate builds the pin's volumes under Sample where the section mitre's ends
miss (Prove refuses those), and the certified attempt cost Sample several times the pin's
instructions where the trace builds the rib anyway. A decision site (class `decision`): the
route decides which rib trims the two faces, recorded `Basis::Decided` on a traced rib by the
trace's site, settled only by a re-run of the feature under Prove.
Twin: scx-blend::join_across_leaning_side_edge::under_sample_a_leaning_turn_takes_the_pins_trace_not_the_section_mitre
Owed: the rib certified on both nets to the tolerance where the trace builds it, and the
section mitre's ends found where the other faces lean, which would let Sample take Prove's
route at no cost to the pin's ribs.
