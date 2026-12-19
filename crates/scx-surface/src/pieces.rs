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

use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::NurbsSurface;
use scx_nurbs_surface::bezier::{Patch, patches, up};

use crate::hull::BezierPatch;
use crate::nurbs_invert::shifted;
use crate::surface::Surface;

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

/// The bound of an analytic image's homogeneous coefficients' error against the exact
/// surface's: `gamma_512 (net + far)`, `net` the image's largest homogeneous coordinate and
/// `far` the kind's frame origin's largest coordinate. scx's own bound (not the pin's
/// `gamma_32 (2 net + far)`, whose derivation does not carry over to this construction):
///
/// The image's control point is the kind's formula `O + f D + g Z (+ h A)` at the directions'
/// control values ([`crate::to_nurbs`]), its weight the product of theirs. Each angle's control
/// values `(c, s, w)` are the blossom of the unit circle at `tau` values that are themselves
/// exact parameters of an exact arc ([`scx_curve::arcs::Arcs::bezier`]): `a = (1 - x y) / w`,
/// `b = (x + y) / w`, `w = 1 + x y` round within `gamma_3` each, the turn to the arc's middle
/// (a rounded unit vector, `1 +- eps` long) within `gamma_3` more, so `c` and `s` are within
/// `gamma_6 (|a| + |b|) <= gamma_6 sqrt(2) |(a, b)|`, `|(a, b)| <= 1 + tan^2(pi / 8) < 1.18`, of
/// the exact arc's; the weight within `gamma_2` (two angles: their product, `gamma_5`). A
/// point's coordinate is a sum of at most four products of at most three factors (a torus:
/// `(R + r c_v)(c_u X + s_u Y) + r s_v Z`), within `gamma_7` of its terms' absolute sum, which
/// is at most `|O_k| + 3 |P - O|` (orthonormal `D`, `Z`, `A`; `|P - O|` the Euclidean length);
/// the values' own error adds at most `gamma_12 3 |P - O|` (two angles' factors). With
/// `|P - O| <= sqrt(3) (max |P_k| + far)`, `w max |P_k| <= net` and `w <= 1.38`, a homogeneous
/// coefficient `w P_k` is within `w (gamma_7 far + gamma_19 3 sqrt(3) (max |P_k| + far)) +
/// gamma_6 net <= gamma_19 (10 net + 14 far) + gamma_6 net <= gamma_512 (net + far)` of the
/// exact one, with room for the steps this counts loosely. A plane is the case of no angle.
///
/// The weights are bounded on their own, `gamma_512 max w` (each within `gamma_5 w` above):
/// the translation multiplies a weight's error by the origin's distance, and a bound in units
/// of `net + far` there would grow with the square of the coordinates. Returns the bound of the
/// point coordinates' and of the weights' error.
fn analytic_error(net: &NurbsSurface<3>, origin: Point3) -> (f64, f64) {
    let size = net_size(net);
    let far = origin.x.abs().max(origin.y.abs()).max(origin.z.abs());
    let heaviest = net.weights().map_or(1.0, |w| {
        w.points().iter().fold(0.0_f64, |m, x| m.max(x.abs()))
    });
    (up(gamma(512) * (size + far)), up(gamma(512) * heaviest))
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
                let frame_origin = match self {
                    Self::Plane(k) => k.frame().origin(),
                    Self::Cylinder(k) => k.frame().origin(),
                    Self::Cone(k) => k.frame().origin(),
                    Self::Sphere(k) => k.frame().origin(),
                    Self::Torus(k) => k.frame().origin(),
                    Self::Nurbs(_) | Self::Procedural(_) => return None,
                };
                let image = self.to_nurbs(uv).ok()?;
                let form = analytic_error(&image, frame_origin);
                (patches(&image), 0.0, form)
            }
        };
        if made.is_empty() {
            return None;
        }
        let o = [origin.x, origin.y, origin.z];
        let reach = o.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        // the form's error in `H` and in `W`, carried through the translation `H - p W` (the
        // pin's `form_err (1 + |p|) (1 + gamma_2)`, with the weights' own bound for `W`)
        let carried = up((form + form_w * reach) * (1.0 + gamma(2)));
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
    use crate::{Cylinder, Sphere, Torus};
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
}
