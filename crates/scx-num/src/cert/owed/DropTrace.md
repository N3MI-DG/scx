A curve dropped onto a NURBS or procedural face (a revolution, a spindle torus's apple or
lemon), where no closed-form foot exists (row `PF4267`): `scx_surface::trace_drop` marches the
drop as the pin's `DropAndTrimCurve` does (`SurfaceDropCurve::next_point`,
`span_deviation`, `trace_curve_base`): each foot by a local solve from the previous one, its
uv derivative the foot's own (the pin projects the curve's tangent onto the tangent plane,
exact only for a curve on the surface), and each span accepted where the surface
points at five inner parameters of its uv Hermite span, and the 3-D span itself, lie within
the approximation tolerance of the foot of the curve's point there. Nothing between the
samples is read, and a local solve may settle on a foot that is not the nearest.
`scx_boolean::trim_by_dropped_curves` runs it in every mode (on main the drop refused
`NeedsFitter`; the pin builds it) and records it on the result.
Owed: a certified fit of the drop against a certified foot, as `scx_surface::fit_drop` gives
the kinds with a closed foot: an enclosure of the nearest foot over each span (a certified
inversion with its gap, `nurbs_invert`), so each span's distance from the true drop is
bounded, not sampled.
