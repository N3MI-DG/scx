A use's pcurve-to-edge gap in the model check (`scx_check` gaps, `sampled_use`) read under
`Proofs::Sample` by the pin's trim samples instead of the certified search (row `PF4440`): on a
costly pair (a NURBS curve, or a NURBS or procedural surface), the largest distance seen between
the pcurve's image on the face's surface and the edge's curve at the ends of equal pieces of the
use's interval and of every knot span of the pcurve and the curve
(`scx_surface::pcurve_trim_seen_gap`), doubled, within the use's allowance, makes the use clean,
and the edge is listed in `Findings::unchecked` owing this kind. A use not seen, or seen past
its allowance, is searched by the certified `pcurve_edge_gap` as under Prove. The pin's
`topology::edgeuse::p3::sampled_trim_gap` (with its `trim_gap_parameters`), which solidcore's
check takes with "Certify geometry" off. Prove and Defer keep the certified search, so the
sampled arm runs only where Sample asks for it.
Owed: the gap between samples is not seen, so the distance may be understated; the certified
`pcurve_edge_gap` over each span of the use's pcurve against its edge and surface, within the
allowance, would settle it (the Prove arm, which is the cost the arm skips).
Twin: scx-step::sc_b18_step::a_seam_vertex_on_a_fitted_edge_across_a_closed_spline_start_passes_the_sampled_full_check
