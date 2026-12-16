A trace of the general intersector's march that is not walked because the point its first step
lies on is on an arc the march has already found (row PF2941, a slot loft to a circle shelled 1
thick open at its bottom: two walls' Ruled-extended offsets touch near tangentially below the
open bottom, and the first step along one of a survey node's directions converges onto
another direction's arc, then walks into that arc's used seeds and stalls). The pin's trace
drops a trace whose second point (its first step, or the first after a corner) lies on a curve
already found (`trace_curve_with`, `point_count == 0`): `is_point_on_curve`, the curve point
within `this_approx_tol_3d`, or within ten times that where the surfaces do not part between
the two points (`is_point_on_curve_gap_checked`); a step clipped at a domain side is dropped
only when the span's middle is on the curve too. The Sample arm reads that test at the first
step of every walk (from a crossing node, a rim seed or an interior seed) against the spans of
the arcs found so far, with the march's coincidence for the tolerance. The Prove arm is
pending: Prove takes the sampled arm too, and the march's answer owes this code,
at a start point and at a node's first step. A walk from a seed runs the test under Sample
only: a seed off every found curve whose first step runs onto one's end where the surfaces are
near tangent starts a curve of its own (a twisted strip and its copy turned 89.9 degrees, which
the pin refuses), so Prove walks it.
Owed: that the arc the step lies on is the one already found (an enclosure of the intersection
about the step holding one curve only), so no branch is dropped.
