The normal at a pole of a NURBS surface where the certified limit cannot be read (row
`ph2-foot-seed-3`, `scx_nurbs_surface::NurbsSurface::pole_normal_or_mean`): every term of
`S_u × S_v`'s expansion to order three may vanish there (`CollapseCause::HighOrderPole`, a pole of
higher order or one the enclosure cannot separate from zero). The pin's
`Surface::evaluate_normal_at_singularity` (p5) is ported for it: the normalised sum of 17 unit
normals on the iso line a hundredth of the domain off the pole, at parameters `i / 17` of its
range. Where the partial across the collapsed line vanishes too (`|S|^2 < EFF_ZERO_SQ`, the pin's
`Both`: a cone's apex) there is no mean, as in the pin. The sum is read at samples: a surface whose
normal turns between them, or a pole where the mean is not the limit (one whose limit depends on
the direction of approach and whose across partial does not quite vanish), is not seen.
Arms pending: the certified limit (`NurbsSurface::pole_normal`) answers first in every mode; the
mean runs only where it refuses `HighOrderPole`, under every mode (Prove softened, marked), and
its answer is never reported as the limit. Taken by `scx_bodyq::TrimmedFace::sample`.
Twin: scx-nurbs-surface::collapse::tests::a_pole_of_order_four_takes_the_pins_mean_normal
Owed: the limit to the order where its first term is certified not to vanish (the partials to
that order enclosed on the piece the approach points into, as `pole_normal` does to order
three), or a typed refusal where every term vanishes (no normal at the pole).
