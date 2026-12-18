Whether the two faces across an edge meet tangentially, where a face of the edge has neither a
closed-form normal field nor a NURBS net to read through its use (a draft wall, a sweep, an
offset), so the edge-angle proof (`scx_bodyq::tangent_all_along`) cannot read it (row `PF5574`).
The Sample arm, `scx_bodyq::tangent_sampled`, is the pin's: SolidCraft's solidcore kernel
`smooth_edges::join` compares the two faces' normals at their uses' pcurve points at the middles
of 8 equal spans of the edge's parameter and at its two ends; an edge pick
(`scx_bodyq::pick_by_points` with a smooth angle) passes over a tied edge it reads tangent. A
crease that opens only between stations reads tangent. Owed: a whole-edge enclosure of a
procedural face's normal along its use, so `tangent_all_along` proves these edges as it does
analytic and NURBS ones. No Prove arm yet: pending.
