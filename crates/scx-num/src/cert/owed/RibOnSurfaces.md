A rib marched from a tangent end, its gap from both surfaces stated from the march (row
PF1081; `scx_blend` `geom`, `Ctx::marched_rib`): where a round ends on a face it touches at
the rib's end, the rib is marched from that end (`rib_march::from_tangent_end`), and each
marched point is dropped onto both surfaces within the tolerance. Under `Proofs::Prove`
`on_surfaces` proves the rib's same-parameter gap to each surface along its pcurve
(`pcurve_edge_gap`) and records `Certified { CurveOnSurfaces }` (row PF1001; a rib not
proved within the tolerance stays `Sampled { RibTangentEnd }`). Under `Proofs::Defer` and
`Proofs::Sample` the proof is skipped and the march's own gap, the largest drop seen at its
points, is recorded `Deferred { RibOnSurfaces }`: the pin's `tangent_end_rib_with` checks
only those points and proves nothing between them. The rib, its pcurves and the body are
the same in every mode; no decision, route or refusal reads the record. A bound site (class
`bound(in_place)`): the curve and both pcurves are on the body.
Twin: scx-blend::bend_ends::a_tangent_end_rib_is_stated_under_defer_and_sample
Owed: `pcurve_edge_gap` of the rib's curve against each of its uses' pcurves and surfaces,
to the tolerance, as `on_surfaces` runs it under Prove; proved within it, the record is
`Certified { CurveOnSurfaces }`, its bound the larger upper end; otherwise
`Sampled { RibTangentEnd }`, as Prove records it.
