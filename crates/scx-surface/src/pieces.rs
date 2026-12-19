// Written for solidcorex. Apache-2.0.
//! A surface's NURBS form over a uv box as Bézier pieces about a point, each with one bound of
//! its coefficients' error: the pin's `surface::distance_bound::pieces_about` (#32523, PF5753),
//! which the Forms clearance proof (`scx-forms-clearance`) encloses a face's points with.
//!
//! A NURBS or procedural surface's pieces are its own (or its net's) Bézier patches over the
//! spans that meet the box, cut to it ([`BezierPatch::clipped`]), every coefficient's error
//! carried by the certified extraction ([`scx_nurbs_surface::bezier`]); a procedural surface's
//! net is off its definition by its pad ([`crate::Procedural::net_pad`]), the slack returned.
//! An analytic kind's pieces are its exact rational image over the box ([`Surface::to_nurbs`],
//! the same uv), whose control data are rounded: [`analytic_error`] bounds that.

use scx_curve::arcs::Arcs;
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::bezier::{Patch, patches, up};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::hull::BezierPatch;
use crate::nurbs_invert::shifted;
use crate::surface::Surface;
use crate::to_nurbs::admit;

/// One Bézier piece of a surface's form about a point: the pin's `distance_bound::Piece`
/// without its distance bound.
#[derive(Clone, Debug, PartialEq)]
pub struct FormPiece {
    /// The degrees in `u` and `v`.
    pub degrees: [usize; 2],
    /// The homogeneous control points about the point, `[X W - p W, Y W - p W, Z W - p W, W]`,
    /// row `i` along `u`, `v` fastest (index `i (q + 1) + j`).
    pub controls: Vec<[f64; 4]>,
    /// The bound on every coordinate's error against the exact form: the extraction's, the
    /// translation's and, for an analytic kind, its control data's rounding.
    pub error: f64,
    /// The piece's rectangle in the surface's parameters, `[u0, u1, v0, v1]`.
    pub uv: [f64; 4],
}

impl FormPiece {
    /// The box of its Euclidean control points, each coordinate widened by the error a quotient
    /// of coefficients within [`FormPiece::error`] can carry
    /// ([`scx_num::certified::quotient_error`]): with positive weights every point of the
    /// piece is in it. `None` for weights not proved positive or a box not finite.
    #[must_use]
    pub fn widened_box(&self) -> Option<([f64; 3], [f64; 3])> {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        let mut size = 0.0_f64;
        let mut least = f64::INFINITY;
        for &[x, y, z, w] in &self.controls {
            least = least.min(w);
            for (k, v) in [x / w, y / w, z / w].into_iter().enumerate() {
                size = size.max(v.abs());
                if let (Some(l), Some(h)) = (lo.get_mut(k), hi.get_mut(k)) {
                    *l = l.min(v);
                    *h = h.max(v);
                }
            }
        }
        let widen = scx_num::certified::quotient_error(self.error, least, size)?;
        let finite = widen.is_finite() && lo.iter().chain(&hi).all(|v| v.is_finite());
        finite.then(|| (lo.map(|l| l - widen), hi.map(|h| h + widen)))
    }
}

/// One direction of an analytic kind's image: a length, or an angle whose arcs span `span` of
/// the parameter (which runs over `lo..hi`).
#[derive(Clone, Copy)]
enum Along {
    Length,
    Angle { span: f64, lo: f64, hi: f64 },
}

impl Along {
    /// How far the image's arc parameter `tau` at a knot can be from the kind's own at the same
    /// parameter `t` (0 for a length). The kind evaluates `tau = (t - m) a` with its span's
    /// middle `m` and rate `a = 2 tan(pi / 8) / L` rounded; the image puts `+-tan(pi / 8)` at
    /// a break `k L` (rounded too) and the rounded `tau` elsewhere. `m` and `k L` are each
    /// within `eps |t|`-ish of their exact values, so the two differ by at most
    /// `4 eps (a (max |t| + 2 L) + 1)`, which covers both and the rate's own rounding. Inside a
    /// knot span both are affine in `t`, so no point between knots is off by more than at its
    /// ends. The image is one arc over its whole interval: `pieces_about` cuts the box at
    /// every break inside it (an image run on past a break has the arc before's weights,
    /// whose slope is the opposite of the kind's there).
    fn tau_shift(self) -> f64 {
        match self {
            Self::Length => 0.0,
            Self::Angle { span, lo, hi } => {
                // `2 tan(pi / 8) = 0.828..`, rounded up
                let rate = 0.83 / span;
                4.0 * f64::EPSILON * (rate * (lo.abs().max(hi.abs()) + 2.0 * span) + 1.0)
            }
        }
    }
}

/// The bound of an analytic image's homogeneous coefficients' error against the exact
/// surface's at the same uv: for the point coordinates and for the weights. scx's own bound
/// (not the pin's `gamma_32 (2 net + far)`, whose derivation does not carry over to this
/// construction); `far` is the kind's frame origin's largest coordinate and `scale` the sizes
/// the kind's formula adds before they can cancel: a plane's `max |u| + max |v|`, a
/// cylinder's `r + max |h|`, a cone's `r + |k| max |h| + max |h|`, a sphere's `r`, a torus's
/// `R + r` (t2 12-19: a torus `R + r cos v` or a cone `r + k h` near zero over a short patch
/// leaves every control near the frame origin, so the net's own size does not bound the
/// rounding).
///
/// **Rounding.** The image's control point is the kind's formula `O + f D + g Z (+ h A)` at
/// the directions' control values ([`crate::to_nurbs`]), its weight the product of theirs.
/// Each angle's control values are the unit circle's blossom `(c, s, w)`, `w = 1 + x y`,
/// `(c, s) = ((1 - x y) / w, (x + y) / w)` turned to the arc's middle, for `|x|, |y| <=
/// tan(pi / 8)`: `|(c, s)| <= sqrt 2` (reached at `x = -y = tan(pi / 8)`), `w <= 1.18`, each
/// within `gamma_6 sqrt 2` of the exact blossom of the rounded `x, y`. A homogeneous coordinate
/// is at most four products of at most three such factors, whose absolute sum is at most
/// `w_max (far + 4 scale)` (`(|c| + |s|) <= 2`, `w_max <= 1.38`), each term within `gamma_24`
/// of its exact value: so within `gamma_24 1.38 (far + 4 scale) <= gamma_64 (2 far + 8 scale)`,
/// plus `gamma_6 net` for the weight's product. A weight is within `gamma_5 w`.
///
/// **Parameter.** The blossom's `x, y` are not the kind's own `tau` at the knots
/// ([`Along::tau_shift`], `d` a direction): the circle's homogeneous coefficients `(1 - x y,
/// x + y, 1 + x y)` move by at most `(1 + tan(pi / 8)) 2 d < 2.84 d` with them, the weight's
/// by `0.83 d`, so a point coordinate by at most `2.84 d 1.18 2 (far + scale) < 8 d (far +
/// scale)` a direction, and a weight by `d` (its other factor at most 1.18).
fn analytic_error(net: &NurbsSurface<3>, far: f64, scale: f64, dirs: [Along; 2]) -> (f64, f64) {
    let size = net_size(net);
    let heaviest = net.weights().map_or(1.0, |w| {
        w.points().iter().fold(0.0_f64, |m, x| m.max(x.abs()))
    });
    let shift = dirs[0].tau_shift() + dirs[1].tau_shift();
    let points = gamma(64) * (size + 2.0 * far + 8.0 * scale) + 8.0 * shift * (far + scale);
    let weights = gamma(64) * heaviest + 2.0 * shift;
    (up(points), up(weights))
}

/// The largest homogeneous coordinate of a net: weighted points and weights (1 for a
/// polynomial net).
fn net_size(n: &NurbsSurface<3>) -> f64 {
    let largest = |m: f64, p: &[f64; 3]| p.iter().fold(m, |m, x| m.max(x.abs()));
    match (n.weighted_points(), n.weights()) {
        (Some(wp), Some(w)) => {
            let points = wp.points().iter().fold(0.0, largest);
            w.points().iter().fold(points, |m, x| m.max(x.abs()))
        }
        _ => n.points().points().iter().fold(1.0, largest),
    }
}

impl Surface {
    /// The surface's NURBS form over `uv` as Bézier pieces about `origin` (module docs), and the
    /// slack every distance from them is to lose (a procedural net's pad from its definition;
    /// 0 for the others). The pin's `pieces_about` with its `measurable`: `None` where the
    /// surface has no form over `uv` (an analytic kind's image refused, no span of a net meets
    /// it), or a piece has a weight not positive or a value not finite.
    #[must_use]
    pub fn pieces_about(&self, uv: &Extent2d, origin: Point3) -> Option<(Vec<FormPiece>, f64)> {
        let (made, slack, (form, form_w)): (Vec<Patch>, f64, (f64, f64)) = match self {
            Self::Nurbs(_) | Self::Procedural(_) => {
                let pad = match self {
                    Self::Procedural(p) => p.net_pad(),
                    _ => 0.0,
                };
                let over = self.bezier_patches_over(uv)?;
                let clipped = over.iter().filter_map(|p| p.clipped(uv));
                (
                    clipped.map(BezierPatch::into_patch).collect(),
                    pad,
                    (0.0, 0.0),
                )
            }
            Self::Plane(_)
            | Self::Cylinder(_)
            | Self::Cone(_)
            | Self::Sphere(_)
            | Self::Torus(_) => {
                let (lo_u, hi_u) = (uv.x_min(), uv.x_max());
                let (lo_v, hi_v) = (uv.y_min(), uv.y_max());
                let most = |a: f64, b: f64| a.abs().max(b.abs());
                let (o, scale, arcs): (Point3, f64, [Option<Arcs>; 2]) = match self {
                    Self::Plane(k) => (
                        k.frame().origin(),
                        most(lo_u, hi_u) + most(lo_v, hi_v),
                        [None, None],
                    ),
                    Self::Cylinder(k) => (
                        k.frame().origin(),
                        k.radius().mm() + most(lo_v, hi_v),
                        [Some(k.arcs()), None],
                    ),
                    Self::Cone(k) => {
                        let h = most(lo_v, hi_v);
                        (
                            k.frame().origin(),
                            k.radius().mm() + k.slope().abs() * h + h,
                            [Some(crate::cone::U), None],
                        )
                    }
                    Self::Sphere(k) => (
                        k.frame().origin(),
                        k.radius().mm(),
                        [Some(crate::sphere::U), Some(crate::sphere::V)],
                    ),
                    Self::Torus(k) => (
                        k.frame().origin(),
                        k.major().mm() + k.minor().mm(),
                        [Some(crate::torus::TURN); 2],
                    ),
                    Self::Nurbs(_) | Self::Procedural(_) => return None,
                };
                // The whole box must fit the image the converter makes of it (one turn, the
                // cylinder's slack for its coordinates' rounding, a cone's apex side), checked
                // before any break is enumerated: a box of many turns would otherwise be cut
                // into as many images as its breaks, each one admitted (t2 zzFV).
                let reaches = match self {
                    Self::Plane(_) => crate::Plane::REACHES,
                    Self::Cylinder(k) => k.reaches(uv),
                    Self::Cone(k) => k.reaches(uv),
                    Self::Sphere(_) => crate::Sphere::REACHES,
                    Self::Torus(_) => crate::Torus::REACHES,
                    Self::Nurbs(_) | Self::Procedural(_) => return None,
                };
                admit(ParamAxis::U, uv.x_interval(), reaches[0]).ok()?;
                admit(ParamAxis::V, uv.y_interval(), reaches[1]).ok()?;
                // The box is cut at every break strictly inside it, in each angular direction, so
                // each image is one arc a direction by the kind's own formula. Over the whole box
                // `to_nurbs` lets an end a few ulps past a break run on the arc before it (its
                // sliver policy): the point is as exact, but that arc's weight has the opposite
                // slope to the kind's at the break, so `W` differs from the kind's by `4 b a d`,
                // first order in the overrun `d` (t2 zzFR). An image with another span is
                // declined.
                let cuts = |a: Option<Arcs>, lo: f64, hi: f64| -> Option<Vec<f64>> {
                    let mut c = vec![lo];
                    if let Some(a) = a {
                        c.extend(a.breaks(lo, hi)?);
                    }
                    c.push(hi);
                    Some(c)
                };
                let (us, vs) = (cuts(arcs[0], lo_u, hi_u)?, cuts(arcs[1], lo_v, hi_v)?);
                let along = |a: Option<Arcs>, lo: f64, hi: f64| {
                    a.map_or(Along::Length, |a| Along::Angle {
                        span: a.span(),
                        lo,
                        hi,
                    })
                };
                let far = o.x.abs().max(o.y.abs()).max(o.z.abs());
                let (mut made, mut form) = (Vec::new(), (0.0_f64, 0.0_f64));
                for u in us.windows(2) {
                    for v in vs.windows(2) {
                        let (&[u0, u1], &[v0, v1]) = (u, v) else {
                            return None;
                        };
                        let image = self
                            .to_nurbs(&Extent2d::from_bounds(u0, v0, u1, v1)?)
                            .ok()?;
                        for (axis, a) in [(ParamAxis::U, arcs[0]), (ParamAxis::V, arcs[1])] {
                            let knots = image.knots(axis);
                            let (first, last) = (knots.first()?, knots.last()?);
                            if a.is_some() && knots.iter().any(|t| t != first && t != last) {
                                return None;
                            }
                        }
                        let dirs = [along(arcs[0], u0, u1), along(arcs[1], v0, v1)];
                        let (e, w) = analytic_error(&image, far, scale, dirs);
                        form = (form.0.max(e), form.1.max(w));
                        made.extend(patches(&image));
                    }
                }
                (made, 0.0, form)
            }
        };
        if made.is_empty() {
            return None;
        }
        let o = [origin.x, origin.y, origin.z];
        let reach = o.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        // the form's error in `H` and in `W`, carried through the translation `H - p W` (the
        // pin's `form_err (1 + |p|) (1 + gamma_2)`, with the weights' own bound for `W`)
        // The one error a piece carries bounds its weights' too (`quotient_error` reads it for
        // both), so it is at least the weights' own.
        let carried = up((form.max(form_w) + form_w * reach) * (1.0 + gamma(2)));
        let mut out = Vec::with_capacity(made.len());
        for patch in &made {
            let moved = shifted(patch, origin);
            let mut error = 0.0_f64;
            let mut controls = Vec::with_capacity(moved.len());
            for (h, e) in &moved {
                error = e.iter().fold(error, |m, x| m.max(*x));
                let finite = h.iter().all(|x| x.is_finite());
                if !(finite && h[3] > 0.0) {
                    return None;
                }
                controls.push(*h);
            }
            let error = up(error + carried);
            if !error.is_finite() {
                return None;
            }
            out.push(FormPiece {
                degrees: [patch.degrees.0, patch.degrees.1],
                controls,
                error,
                uv: [patch.lo.x, patch.hi.x, patch.lo.y, patch.hi.y],
            });
        }
        Some((out, slack))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cone, Cylinder, Sphere, Torus};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    fn far_frame() -> Frame {
        Frame::new(
            Point3::new(4.0e4, -3.0e4, 2.5e4),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// The pieces' point at `(s, t)` of the unit square, about the origin given.
    fn point(piece: &FormPiece, s: f64, t: f64) -> [f64; 3] {
        let [p, q] = piece.degrees;
        let bern = |n: usize, i: usize, x: f64| -> f64 {
            let mut c = 1.0;
            for k in 0..i {
                c = c * (n - k) as f64 / (k + 1) as f64;
            }
            c * scx_num::fmath::powi(x, i as i32) * scx_num::fmath::powi(1.0 - x, (n - i) as i32)
        };
        let mut h = [0.0; 4];
        for i in 0..=p {
            for j in 0..=q {
                let b = bern(p, i, s) * bern(q, j, t);
                let c = piece.controls[i * (q + 1) + j];
                for k in 0..4 {
                    h[k] += b * c[k];
                }
            }
        }
        [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
    }

    /// A cylinder, a sphere and a torus 5e4 mm out, their pieces about a point near them: every
    /// piece's points are on the exact surface (its closed-form distance) within what the
    /// pieces' error allows a point to be off, and their boxes hold them; the uv rectangles
    /// tile the box asked for.
    #[test]
    fn analytic_pieces_lie_on_their_surface_within_their_error() {
        let f = far_frame();
        let mm = Length::from_mm;
        let surfaces: Vec<(Surface, Extent2d)> = vec![
            (
                Surface::Cylinder(Cylinder::new(f, mm(12.5), Sense::Forward).unwrap()),
                Extent2d::from_bounds(0.3, -7.0, 5.9, 11.0).unwrap(),
            ),
            (
                Surface::Sphere(Sphere::new(f, mm(9.0), Sense::Forward).unwrap()),
                Extent2d::from_bounds(0.1, 0.05, 0.9, 0.95).unwrap(),
            ),
            (
                Surface::Torus(Torus::new(f, mm(20.0), mm(4.0), Sense::Forward).unwrap()),
                Extent2d::from_bounds(0.1, 0.2, 0.95, 0.9).unwrap(),
            ),
        ];
        let about = f.origin() + Vec3::new(30.0, -20.0, 5.0);
        for (s, uv) in &surfaces {
            let (pieces, slack) = s.pieces_about(uv, about).unwrap();
            assert_eq!(slack, 0.0);
            let area: f64 = pieces
                .iter()
                .map(|p| (p.uv[1] - p.uv[0]) * (p.uv[3] - p.uv[2]))
                .sum();
            let want = (uv.x_max() - uv.x_min()) * (uv.y_max() - uv.y_min());
            assert!((area - want).abs() <= 1e-12 * want, "{area} {want}");
            for piece in &pieces {
                assert!(piece.error > 0.0 && piece.error < 1e-6, "{}", piece.error);
                let least = piece
                    .controls
                    .iter()
                    .map(|c| c[3])
                    .fold(f64::INFINITY, f64::min);
                let size = 1.0e3;
                let allowed = scx_num::certified::quotient_error(piece.error, least, size)
                    .unwrap_or_else(|| panic!("{s:?} {} {least} {:?}", piece.error, piece.uv))
                    * 2.0;
                let (lo, hi) = piece.widened_box().unwrap();
                for (a, b) in [(0.0, 0.0), (0.5, 0.25), (1.0, 0.7), (0.3, 1.0)] {
                    let p = point(piece, a, b);
                    for k in 0..3 {
                        assert!(lo[k] <= p[k] && p[k] <= hi[k]);
                    }
                    let x = about + Vec3::new(p[0], p[1], p[2]);
                    let off = match s {
                        Surface::Cylinder(c) => {
                            let r = x - c.frame().origin();
                            let axis = c.frame().z().as_vec();
                            ((r - axis * r.dot(axis)).length() - 12.5).abs()
                        }
                        Surface::Sphere(c) => ((x - c.frame().origin()).length() - 9.0).abs(),
                        Surface::Torus(c) => {
                            let r = x - c.frame().origin();
                            let axis = c.frame().z().as_vec();
                            let along = r.dot(axis);
                            let across = (r - axis * along).length() - 20.0;
                            ((across * across + along * along).sqrt() - 4.0).abs()
                        }
                        _ => unreachable!(),
                    };
                    // (the closed form's own rounding at 5e4 mm: some 1e-11 mm)
                    assert!(off <= allowed + 1e-10, "{off:e} {allowed:e}");
                }
            }
        }
    }

    /// A NURBS surface's pieces over a box inside one span are that span's patch cut to it,
    /// with no form error added; past its spans there are none.
    #[test]
    fn a_nets_pieces_are_its_patches_cut_to_the_box() {
        let plane = Surface::Cylinder(
            Cylinder::new(Frame::WORLD, Length::from_mm(3.0), Sense::Forward).unwrap(),
        );
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 2.0).unwrap();
        let n = plane.to_nurbs(&uv).unwrap();
        let s = Surface::Nurbs(std::sync::Arc::new(n));
        let inner = Extent2d::from_bounds(0.25, 0.5, 0.75, 1.5).unwrap();
        let (pieces, slack) = s.pieces_about(&inner, Point3::ORIGIN).unwrap();
        assert_eq!(slack, 0.0);
        assert_eq!(pieces.len(), 1);
        assert_eq!(pieces[0].uv, [0.25, 0.75, 0.5, 1.5]);
        assert!(pieces[0].error < 1e-13, "{}", pieces[0].error);
        let p = point(&pieces[0], 0.5, 0.5);
        let r = (p[0] * p[0] + p[1] * p[1]).sqrt();
        assert!((r - 3.0).abs() < 1e-12, "{r}");
        let past = Extent2d::from_bounds(5.0, 5.0, 6.0, 6.0).unwrap();
        assert!(s.pieces_about(&past, Point3::ORIGIN).is_none());
    }
    /// The piece of `s` over `uv` about the origin (one only) holds the kind's own points at the
    /// corners of `uv`, and `extra` (points that are the kind's exact ones, found otherwise).
    fn holds_its_corners(s: &Surface, uv: &Extent2d, extra: &[[f64; 3]]) {
        let (pieces, _) = s.pieces_about(uv, Point3::ORIGIN).unwrap();
        let (lo, hi) = pieces
            .iter()
            .filter_map(FormPiece::widened_box)
            .reduce(|(a, b), (c, d)| {
                (
                    [a[0].min(c[0]), a[1].min(c[1]), a[2].min(c[2])],
                    [b[0].max(d[0]), b[1].max(d[1]), b[2].max(d[2])],
                )
            })
            .unwrap();
        let corners = [
            (uv.x_min(), uv.y_min()),
            (uv.x_min(), uv.y_max()),
            (uv.x_max(), uv.y_min()),
            (uv.x_max(), uv.y_max()),
        ];
        let own = corners
            .iter()
            .map(|&(u, v)| s.point(scx_num::vector2d::Point2::new(u, v)).to_array());
        for p in own.chain(extra.iter().copied()) {
            for k in 0..3 {
                assert!(lo[k] <= p[k] && p[k] <= hi[k], "{s:?} {p:?} {lo:?} {hi:?}");
            }
        }
    }

    /// t2's repro (12-19): a ring torus with `R + r cos v` near zero over a short patch, every
    /// control near the frame origin while `R` and `r` are 1e5. The point at `u = 0` and the
    /// upper `v` has `x = 0.12500000016000001` (t2's 60-digit evaluation of the rational arc,
    /// `tau = 8 (sqrt 2 - 1)(v - 0.625)`, `cos = -(1 - tau^2 - 2 tau) / (sqrt 2 (1 + tau^2))`),
    /// above the old bound's box (0.12500000013103274).
    #[test]
    fn a_torus_whose_radii_cancel_holds_its_points() {
        let mm = Length::from_mm;
        let t = Torus::new(Frame::WORLD, mm(100_000.125), mm(100_000.0), Sense::Forward).unwrap();
        let uv = Extent2d::from_bounds(0.0, 0.5, 0.01, 0.500_000_01).unwrap();
        holds_its_corners(
            &Surface::Torus(t),
            &uv,
            &[[0.125_000_000_160_000_01, 0.0, 0.0]],
        );
    }

    /// t2's repro (12-19): a cone near a plane (half-angle `pi / 2 - 1e-6`) whose `r + k h` is
    /// near zero over a short patch. At `u = 0` and the upper `v` the point's `x` is
    /// `k h + r` with one rounding (a fused multiply-add), within an ulp of 1e-3 of the exact value,
    /// which the old bound's box missed by 4.6e-12.
    #[test]
    fn a_cone_whose_radius_and_height_cancel_holds_its_points() {
        let mm = Length::from_mm;
        let half = std::f64::consts::FRAC_PI_2 - 1e-6;
        let c = Cone::new(Frame::WORLD, mm(100_000.0), half, Sense::Forward).unwrap();
        let v = -0.099_999_999;
        let x = scx_num::eft::fma(c.slope(), v, 100_000.0);
        let uv = Extent2d::from_bounds(0.0, -0.099_999_999_5, 0.01, v).unwrap();
        holds_its_corners(&Surface::Cone(c), &uv, &[[x, 0.0, v]]);
    }

    /// t2's repro (12-19): a unit cylinder's quarter that starts at its 10432nd break, where the
    /// image puts the axis exactly and the cylinder's own `tau` (from the rounded span middle)
    /// is 2e-12 off it: its point at `(u0, 0)` has `y = -2.1e-12`, below the old bound's box.
    #[test]
    fn a_quarter_far_along_the_turns_holds_the_cylinders_own_points() {
        let c = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let u0 = 10432.0 * c.arcs().span();
        let uv = Extent2d::from_bounds(u0, 0.0, u0 + 0.25, 1.0).unwrap();
        let s = Surface::Cylinder(c);
        let y = s.point(scx_num::vector2d::Point2::new(u0, 0.0)).y;
        assert!(y < -1e-12, "{y:e}");
        holds_its_corners(&s, &uv, &[]);
    }

    /// t2's repros (zzFR): a box whose end runs a few ulps past a break. `to_nurbs` over it would
    /// run the arc before on to that end, whose weight there differs from the kind's by
    /// `4 b a d`; cut at the break, the piece at that end is the kind's next arc, and its
    /// corner control's `W` is the kind's `1 + tau^2` within the piece's error, at a trailing
    /// and at a leading end, as its points are within its box. The second frame is far from
    /// the origin with a small radius, where the cylinder's `to_nurbs` allows more slack.
    #[test]
    fn an_end_just_past_a_break_has_the_kinds_own_weight() {
        const B: f64 = 0.414_213_562_373_095_05;
        for (frame, r, k, d) in [
            (Frame::WORLD, 1.0, 10432.0, 2e-10),
            (far_frame(), 1e-5, 4.0, 4e-10),
        ] {
            let c = Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
            let span = c.arcs().span();
            let at = k * span;
            let s = Surface::Cylinder(c);
            // (the end, the box, the middle of the kind's arc that holds the end)
            for (end, (u0, u1), middle) in [
                (at + d, (at - 0.1 * r, at + d), at + 0.5 * span),
                (at - d, (at - d, at + 0.1 * r), at - 0.5 * span),
            ] {
                let uv = Extent2d::from_bounds(u0, 0.0, u1, 0.001 * r).unwrap();
                holds_its_corners(&s, &uv, &[]);
                let (pieces, _) = s.pieces_about(&uv, Point3::ORIGIN).unwrap();
                let tau = (end - middle) * (2.0 * B / span);
                let kind = 1.0 + tau * tau;
                let mut seen = false;
                for piece in &pieces {
                    let [p, q] = piece.degrees;
                    let row = if piece.uv[0] == end {
                        0
                    } else if piece.uv[1] == end {
                        p
                    } else {
                        continue;
                    };
                    for j in [0, q] {
                        let w = piece.controls[row * (q + 1) + j][3];
                        assert!(
                            (w - kind).abs() <= piece.error,
                            "{r} {end}: {w} {kind} {:e}",
                            piece.error
                        );
                    }
                    seen = true;
                }
                assert!(seen, "{r} {end}");
            }
        }
    }

    /// t2's repro (zzFV): a box wider than the converter admits is declined whole, before any
    /// break is enumerated, as `to_nurbs` refuses it: two turns of a torus each way, a cylinder's
    /// turn and a half, and a cone's box across its apex.
    #[test]
    fn a_box_the_converter_refuses_has_no_pieces() {
        let torus = Surface::Torus(
            Torus::new(
                Frame::WORLD,
                Length::from_mm(5.0),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let cylinder = Surface::Cylinder(
            Cylinder::new(Frame::WORLD, Length::from_mm(4.0), Sense::Forward).unwrap(),
        );
        let turn = 2.0 * core::f64::consts::PI * 4.0;
        let cone = Surface::Cone(
            Cone::new(Frame::WORLD, Length::from_mm(2.0), 0.5, Sense::Forward).unwrap(),
        );
        for (s, uv) in [
            (&torus, Extent2d::from_bounds(0.0, 0.0, 2.0, 2.0).unwrap()),
            (
                &torus,
                Extent2d::from_bounds(0.0, 0.0, 0.5, 1024.0).unwrap(),
            ),
            (
                &cylinder,
                Extent2d::from_bounds(-0.25 * turn, 0.0, 1.25 * turn, 1.0).unwrap(),
            ),
            (&cone, Extent2d::from_bounds(0.0, -10.0, 0.5, 1.0).unwrap()),
        ] {
            assert!(s.to_nurbs(&uv).is_err(), "{uv:?}");
            assert!(s.pieces_about(&uv, Point3::ORIGIN).is_none(), "{uv:?}");
        }
    }

    /// A whole turn of a cylinder far from the origin, its ends rounded a little past the turn
    /// as a face's box from far points is: admitted with the converter's slack, cut at its
    /// breaks into one piece per quarter.
    #[test]
    fn a_far_single_turn_is_admitted_with_the_converters_slack() {
        let c = Cylinder::new(far_frame(), Length::from_mm(3.0), Sense::Forward).unwrap();
        let turn = 4.0 * c.arcs().span();
        let (u0, u1) = (0.5 * c.arcs().span(), 0.5 * c.arcs().span() + turn);
        let s = Surface::Cylinder(c);
        let long = u1 + 64.0 * f64::EPSILON * 4.0e4;
        let uv = Extent2d::from_bounds(u0, 0.0, long, 2.0).unwrap();
        assert!(s.to_nurbs(&uv).is_ok());
        let (pieces, _) = s.pieces_about(&uv, Point3::ORIGIN).unwrap();
        assert!((5..=6).contains(&pieces.len()), "{}", pieces.len());
        holds_its_corners(&s, &uv, &[]);
    }
}
