// Written for solidcorex. Apache-2.0.
//! Whether a rounded offset's tube about an edge is regular (the pin's
//! `query::tangent_edge::tube_regularity`, #13685).
//!
//! A rounded offset fills the gap where the faces' offsets part across a convex edge `c(t)`
//! with the tube of radius `d` about it: the points `c + d u` for `u` on the arc between the
//! two faces' unit normals, turned to the offset's side. That sweep is regular where
//! `1 - d (u . k) > 0`, `k = (c'' - (c'' . c') c' / |c'|^2) / |c'|^2` the curvature vector (no
//! Frenet frame: `k` is defined, and small, where the edge is straight), and folds over
//! itself past it.
//!
//! **One piece.** On a piece of `t` (never across a knot of the curve), `c'` and `c''` are
//! enclosed by the curve's jet over the piece, on a NURBS curve met with the ranges of their
//! Taylor models at the piece's middle ([`Edge::turn`]: the exact jet there, and a remainder
//! that is zero past a polynomial piece's degree), as the pin's `curve_derivs_over` takes the
//! span's Taylor polynomial at the middle; the normals are from the faces ([`Side::normal_over`]: a field's closed form, a NURBS face's use).
//! `max over the arc of u . k` is bounded:
//!
//! - from above by `|k|` (every unit `u` has `u . k <= |k|`), which needs no normals: a piece
//!   whose normals are not read keeps it, with no lower bound;
//! - where the normals are within rounding of one line (`1 - g^2`, `g = u_a . u_c`, not proved
//!   positive): if `g` is proved positive the arc is short, and its ends plus
//!   `|k| sqrt(1 - g^2)` bound it from above; else (the normals near opposite, the arc near a
//!   half circle) only `|k|` does; from below by the ends;
//! - otherwise `k`'s projection on the arc's plane is `alpha u_a + beta u_c`: where both are
//!   proved positive its direction is inside the arc, and `|k_p|` bounds the maximum from
//!   below; where one is proved negative it is outside, and the ends bound it from above;
//!   the ends always bound it from below.
//!
//! A piece whose lower bound times `d` is at least 1 folds; one whose upper bound times `d`
//! is below 1 is regular; any other is halved, at most [`MAX_TUBE_HALVINGS`] times and to at
//! most [`MAX_TUBE_PIECES`] pieces an edge (the pin's), and is undecided past them. A piece
//! whose speed is not proved non-zero has no bound and is halved likewise.
//!
//! **The largest regular radius.** With `L` the largest lower bound over the pieces proved
//! to fold, no radius past `U = 1 / L` is regular, and `U <= d`; the same decision is run at
//! `U (1 - 2^-j)` for `j` = 8 down to 1, and the first proved regular is named, none if none
//! is (the pin's sizing). It names only the tube: other defects can appear at or near it.
//!
//! **Not the pin's.** A blend face's normal is read on its exact placed net, so no margin
//! between a blend's definition and its net widens the bounds (the pin's `Margin`): scx's
//! blend surface is the net. The normals over a piece are a Taylor model's range, not an
//! interval evaluation at the piece's box.

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::{Definition, Surface};

use crate::along::{Edge, Faces, Field, Side, Tm};
use crate::error::{BodyqError, BodyqRefusal};

/// Halvings of one piece [`tube_regularity`] makes before leaving it undecided (the pin's).
pub const MAX_TUBE_HALVINGS: u32 = 16;

/// Pieces [`tube_regularity`] decides on one edge: past it the rest are undecided (the
/// pin's).
pub const MAX_TUBE_PIECES: usize = 4096;

/// The answer of [`tube_regularity`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum TubeRegularity {
    /// The tube is proved regular all along the edge.
    Regular,
    /// It folds over itself somewhere along the edge.
    Folds {
        /// The largest tube radius proved regular (module docs), `None` where none of the
        /// sizes tried is.
        largest: Option<f64>,
    },
    /// Neither proved regular nor proved to fold: a piece is undecided past the halvings,
    /// or the edge is not between two faces with a solid on one side.
    NotCertified,
}

/// What one run of the decision found.
enum Run {
    Regular,
    /// A fold, and the largest lower bound of `max u . k` over the pieces proved to fold.
    Folds(f64),
    Undecided,
}

/// Whether the tube of radius `d` a rounded offset caps `edge` with is regular (module
/// docs): the sweep of `c + d u`, `u` on the arc between the two faces' normals out of the
/// body's solid where `outward`, into it otherwise.
///
/// Where the arc cannot be read (the edge is not between two faces with a solid on exactly
/// one side, or its faces' normals cannot be read) the decision runs on the curvature alone:
/// every unit `u` has `u . k <= |k|`, so `d |k| < 1` all along proves the tube regular in
/// every direction, whatever the faces (the pin's #25823). Nothing proves a fold there, so
/// such an edge is [`TubeRegularity::Regular`] or [`TubeRegularity::NotCertified`].
///
/// # Errors
///
/// [`BodyqRefusal::NoEntity`] for an edge the body does not hold, and
/// [`BodyqRefusal::BadOption`] for a `d` that is not finite and positive; the budget's and
/// the stop's. An edge with no curve is [`TubeRegularity::NotCertified`], not an error.
pub fn tube_regularity(
    body: &Brep,
    edge: EdgeId,
    d: f64,
    outward: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<TubeRegularity, BodyqError> {
    if !(d.is_finite() && d > 0.0) {
        return Err(BodyqError::Refused(BodyqRefusal::BadOption { name: "d" }));
    }
    let Some(e) = body.edge(edge) else {
        return Err(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(edge),
        }));
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(TubeRegularity::NotCertified);
    };
    // The edge alone, for the decision on its curvature (no faces are read from it).
    let bare = Edge::across(curve, interval.min(), interval.max(), Faces::Same);
    let curvature_only = |budget: &mut Budget| {
        let tube = Tube {
            edge: &bare,
            sides: None,
            sigma: 1.0,
            pieces: bare.pieces(),
        };
        tube.decide(d, budget, stop)
    };
    let Some(first) = e.fins().next() else {
        return curvature_only(budget);
    };
    // The normals are read coherent with the first face's natural normal, which points into
    // its front: out of the solid where the back is solid.
    let Some(face) = body.face(first.face) else {
        return curvature_only(budget);
    };
    let solid = |side: FaceSide| {
        body.shell(face.record().side(side))
            .and_then(|s| body.region(s.record().region))
            .is_some_and(scx_brep::Region::is_solid)
    };
    let out = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => 1.0,
        (true, false) => -1.0,
        _ => return curvature_only(budget),
    };
    let sigma = if outward { out } else { -out };
    let Ok(along) = Edge::of(body, edge) else {
        return curvature_only(budget);
    };
    let owned: [Side<'_>; 2];
    let sides: [&Side<'_>; 2] = match &along.faces {
        Faces::Same => {
            let Some(f) = Field::natural(face.surface()) else {
                return curvature_only(budget);
            };
            owned = [Side::Field(f), Side::Field(f)];
            let [a, b] = &owned;
            [a, b]
        }
        Faces::Two(f) => {
            let [fa, fb] = **f;
            owned = [Side::Field(fa), Side::Field(fb)];
            let [a, b] = &owned;
            [a, b]
        }
        Faces::Uses { sides, .. } => {
            let [a, b] = &**sides;
            [a, b]
        }
    };
    let tube = Tube {
        edge: &along,
        sides: Some(sides),
        sigma,
        pieces: pieces(&along, sides),
    };
    // A circle between two surfaces turned about its axis: `max u . k` is one value all along
    // it, enclosed at points of the edge ([`Tube::circle_bounds`]); the tube is regular where
    // `(d + tol) max u . k < 1`, kept a tolerance clear of the pinch, and folds where
    // `d max u . k >= 1`, both decided in rounded interval arithmetic (the pin's #33291).
    let faces: Vec<_> = e.fins().map(|f| f.face).collect();
    if let [fa, fc] = faces[..]
        && let (Some(fa), Some(fc)) = (body.face(fa), body.face(fc))
        && let Some((lo, hi)) = tube.circle_bounds(fa.surface(), fc.surface(), body)
    {
        stop.check()?;
        let tol = Ivl::from(body.resolution().zone().mm());
        if ((Ivl::from(d) + tol) * Ivl::from(hi)).hi < 1.0 {
            return Ok(TubeRegularity::Regular);
        }
        if (Ivl::from(d) * Ivl::from(lo)).lo >= 1.0 {
            return Ok(TubeRegularity::Folds {
                largest: largest_clear(hi, tol.lo),
            });
        }
    }
    tube.decide(d, budget, stop)
}

/// The axis of `surface` where it is turned about a line (a plane square to it, a cylinder,
/// a cone, a sphere, a torus or a surface of revolution): a point of it, its unit direction,
/// and whether the surface is a plane (whose normal through its origin is an axis, as is any
/// line parallel to it); `None` for any other surface, a blend's included (the pin's
/// `tangent_edge::revolution_axis`, #33291).
fn revolution_axis(surface: &Surface) -> Option<(Vec3, Vec3, bool)> {
    let frame = |f: &scx_num::frame::Frame, plane| {
        Some((
            f.origin() - scx_num::vector3d::Point3::ORIGIN,
            *f.z(),
            plane,
        ))
    };
    match surface {
        Surface::Plane(p) => frame(p.frame(), true),
        Surface::Cylinder(c) => frame(c.frame(), false),
        Surface::Cone(c) => frame(c.frame(), false),
        Surface::Sphere(s) => frame(s.frame(), false),
        Surface::Torus(t) => frame(t.frame(), false),
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => Some((
                r.origin() - scx_num::vector3d::Point3::ORIGIN,
                *r.axis(),
                false,
            )),
            _ => None,
        },
        _ => None,
    }
}

/// Whether `curve` is an exact circle about the line through `o` along the unit `a` (the
/// pin's `tangent_edge::exact_circle_about`, #33435): a circle whose centre is on the line and
/// whose plane is square to it, or a NURBS curve that is one piece by piece, of degree 2 in
/// Bezier form (its end knots tripled, each inner knot doubled), each span a circular arc in
/// its rational quadratic form: its ends at one distance `rho` from the axis in one plane square
/// to it, its middle control point where the ends' tangents meet and its middle weight
/// `cos(theta / 2)` of the ends' (`theta` the arc's turn), each to `1e-10` of the radius (plus
/// the rounding of its coordinates). Such a curve is the circle (up to the rounding of its
/// data), its curvature `1 / rho` everywhere; anything else (a fit, a raised degree, a
/// polynomial curve) is not taken.
fn exact_circle_about(curve: &Curve, o: Vec3, a: Vec3) -> bool {
    match curve {
        Curve::Circle(c) => {
            let f = c.frame();
            let off = (f.origin() - scx_num::vector3d::Point3::ORIGIN) - o;
            let rho = c.radius().mm();
            let eps = 1e-10 * rho + 8.0 * f64::EPSILON * (off + o).length();
            (off - a * off.dot(a)).length() <= eps && (*f.z()).cross(a).length() <= 1e-10
        }
        Curve::Nurbs(n) => exact_nurbs_circle_about(n, o, a),
        _ => false,
    }
}

/// [`exact_circle_about`] for a NURBS curve.
fn exact_nurbs_circle_about(cn: &scx_nurbs::NurbsCurve<3>, o: Vec3, a: Vec3) -> bool {
    let (pts, u) = (cn.points(), cn.knots());
    let n = pts.len();
    if cn.degree() != 2 || n < 3 || n % 2 == 0 || u.len() != n + 3 {
        return false;
    }
    // knots repeated exactly: compared as they are
    #[allow(clippy::float_cmp)]
    let same = |i: usize, j: usize| u.get(i).is_some_and(|x| Some(x) == u.get(j));
    // the ends' knots tripled (clamped) and the inner ones doubled: each span its own arc
    if !(same(0, 1) && same(1, 2) && same(n, n + 1) && same(n + 1, n + 2)) {
        return false;
    }
    let spans = (n - 1) / 2;
    if (1..spans).any(|i| !same(1 + 2 * i, 2 + 2 * i)) {
        return false;
    }
    let weights = cn.weights();
    let point = |j: usize| -> Option<(Vec3, f64)> {
        let w = match weights {
            Some(ws) => *ws.get(j)?,
            None => 1.0,
        };
        if !(w.is_finite() && w > 0.0) {
            return None;
        }
        let [x, y, z] = *pts.get(j)?;
        Some((Vec3::new(x, y, z), w))
    };
    let Some((first, _)) = point(0) else {
        return false;
    };
    let off = first - o;
    let height = off.dot(a);
    let rho = (off - a * height).length();
    if !(rho.is_finite() && rho > 0.0) {
        return false;
    }
    // the circle's own scale, with the rounding of its coordinates (not its distance along
    // the axis from `o`, which any point of the axis may be)
    let eps = 1e-10 * rho + 8.0 * f64::EPSILON * first.length();
    let centre = o + a * height;
    for i in 0..spans {
        let (Some((p0, w0)), Some((p1, w1)), Some((p2, w2))) =
            (point(2 * i), point(2 * i + 1), point(2 * i + 2))
        else {
            return false;
        };
        let (r0, r2) = (p0 - centre, p2 - centre);
        // the ends on the circle, in its plane, the middle point in it too
        let on = |r: Vec3| (r.length() - rho).abs() <= eps && r.dot(a).abs() <= eps;
        if !on(r0) || !on(r2) || ((p1 - o).dot(a) - height).abs() > eps {
            return false;
        }
        // the middle point where the ends' tangents meet
        if (p1 - p0).dot(r0).abs() > eps * rho || (p1 - p2).dot(r2).abs() > eps * rho {
            return false;
        }
        // its weight cos(theta / 2) of the ends' (theta < pi for a Bezier arc)
        let cos_theta = r0.dot(r2) / (rho * rho);
        if cos_theta.partial_cmp(&-1.0) != Some(core::cmp::Ordering::Greater) {
            return false;
        }
        let half = ((1.0 + cos_theta) / 2.0).max(0.0).sqrt();
        if (w1 / (w0 * w2).sqrt() - half).abs() > 1e-10 {
            return false;
        }
    }
    true
}

/// The largest radius `r` proved to keep a tube a tolerance `tol` clear of its fold where
/// `max u . k <= hi`: `(r + tol) hi < 1` in rounded interval arithmetic; `None` for none (the
/// pin's `tangent_edge::largest_clear`, #33291).
fn largest_clear(hi: f64, tol: f64) -> Option<f64> {
    if !(hi.is_finite() && hi > 0.0) {
        return None;
    }
    let mut r = (Ivl::from(1.0) / Ivl::from(hi)).lo - tol;
    for _ in 0..64 {
        if r.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        if ((Ivl::from(r) + Ivl::from(tol)) * Ivl::from(hi)).hi < 1.0 {
            return Some(r);
        }
        // a few units in the last place down
        r -= r * 4.0 * f64::EPSILON;
    }
    None
}

/// The edge's first pieces: cut at its curve's knots and its faces' pcurves'.
fn pieces(edge: &Edge<'_>, sides: [&Side<'_>; 2]) -> Vec<(f64, f64)> {
    let mut cuts: Vec<f64> = edge.pieces().iter().map(|&(lo, _)| lo).collect();
    for s in sides {
        if let Side::Net(n) = s {
            cuts.extend(n.knots(edge.lo, edge.hi));
        }
    }
    cuts.push(edge.hi);
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    cuts.windows(2)
        .filter_map(|w| match w {
            [a, b] => Some((*a, *b)),
            _ => None,
        })
        .collect()
}

/// `v` cut to the range of `m`, both enclosures of one vector. An end of `v` that is NaN (a
/// jet not read) gives way to `m`'s; were they disjoint, `v` is kept.
fn meet(v: Vec3<Ivl>, m: &Vec3<Tm>) -> Vec3<Ivl> {
    let cut = |x: Ivl, t: &Tm| {
        let r = t.range();
        let (lo, hi) = (x.lo.max(r.lo), x.hi.min(r.hi));
        if lo <= hi { Ivl::new(lo, hi) } else { x }
    };
    Vec3::new(cut(v.x, &m.x), cut(v.y, &m.y), cut(v.z, &m.z))
}

/// One edge's tube, read for the decision.
struct Tube<'e, 'a> {
    edge: &'e Edge<'a>,
    /// The two faces, `None` where the arc is not read: the decision on `|k|` alone.
    sides: Option<[&'e Side<'a>; 2]>,
    /// The normals' sign to the tube's side.
    sigma: f64,
    pieces: Vec<(f64, f64)>,
}

impl Tube<'_, '_> {
    /// The decision at radius `d` and, where the tube folds, the largest radius proved
    /// regular (module docs).
    fn decide(
        &self,
        d: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<TubeRegularity, BodyqError> {
        let least = match self.run(d, false, budget, stop)? {
            Run::Regular => return Ok(TubeRegularity::Regular),
            Run::Undecided => return Ok(TubeRegularity::NotCertified),
            Run::Folds(least) => least,
        };
        // `upper = 1 / least` bounds every regular radius from above, so the first of
        // `upper (1 - 2^-j)`, j = 8 down to 1, the decision proves regular is named.
        let upper = 1.0 / least;
        let mut largest = None;
        if upper.is_finite() && upper > 0.0 {
            for j in (1..=8u32).rev() {
                let r = upper * (1.0 - 1.0 / f64::from(1u32 << j));
                if r < d && matches!(self.run(r, true, budget, stop)?, Run::Regular) {
                    largest = Some(r);
                    break;
                }
            }
        }
        Ok(TubeRegularity::Folds { largest })
    }

    /// The decision at radius `d` (module docs). With `regular_only` it asks only whether
    /// the tube is proved regular, and stops at the first piece that folds or is undecided.
    fn run(
        &self,
        d: f64,
        regular_only: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Run, BodyqError> {
        let di = Ivl::from(d);
        let (mut folds, mut undecided, mut count) = (false, false, 0usize);
        let mut least = f64::NEG_INFINITY;
        let mut stack: Vec<(f64, f64, u32)> =
            self.pieces.iter().rev().map(|&(a, z)| (a, z, 0)).collect();
        while let Some((a, z, depth)) = stack.pop() {
            // The first pieces spend the same budget as halving makes: an edge cut into more
            // than [`MAX_TUBE_PIECES`] is undecided past it (the pin's, #25823).
            if count == MAX_TUBE_PIECES {
                undecided = true;
                break;
            }
            stop.check()?;
            budget.charge(1)?;
            count += 1;
            match self.bounds(a, z) {
                Some((lo, _)) if (di * Ivl::from(lo)).lo >= 1.0 => {
                    if regular_only {
                        return Ok(Run::Undecided);
                    }
                    folds = true;
                    least = least.max(lo);
                }
                Some((_, hi)) if (di * Ivl::from(hi)).hi < 1.0 => {}
                _ => {
                    let m = 0.5 * (a + z);
                    if depth < MAX_TUBE_HALVINGS
                        && count + stack.len() + 2 <= MAX_TUBE_PIECES
                        && a < m
                        && m < z
                    {
                        stack.push((m, z, depth + 1));
                        stack.push((a, m, depth + 1));
                    } else if regular_only {
                        return Ok(Run::Undecided);
                    } else {
                        undecided = true;
                    }
                }
            }
        }
        Ok(if folds {
            Run::Folds(least)
        } else if undecided {
            Run::Undecided
        } else {
            Run::Regular
        })
    }

    /// Where the edge is an arc of a circle on two surfaces turned about the circle's axis
    /// (a plane square to it, a coaxial cylinder, cone, sphere, torus or surface of revolution;
    /// not two planes), the enclosure `(lo, hi)` of `max over the arc of u . k`, which is then
    /// one value all along the edge; `None` otherwise (the pin's
    /// `tangent_edge::circle_tube_bounds`, #33291). Every point of such an edge is every other
    /// turned about the axis, the normals and the curvature vector with it, so the value is
    /// `cos(theta) / rho` everywhere (`rho` the edge's distance from the axis, `theta` the least
    /// angle between the arc and the direction to the axis). It is enclosed at the edge's ends,
    /// quarters and middle by [`Tube::bounds`] over each single point, and the enclosures are
    /// joined (the lowest lower end, the highest upper end). The bound over pieces of the edge
    /// is wider by the pieces' width, and proved only part of a rim's radius.
    fn circle_bounds(&self, a: &Surface, c: &Surface, body: &Brep) -> Option<(f64, f64)> {
        let (sa, sc) = (revolution_axis(a)?, revolution_axis(c)?);
        // the axis: of the surface that is not a plane (two planes make a line, not a circle)
        let ((o, axis, _), other) = match (sa.2, sc.2) {
            (true, true) => return None,
            (true, false) => (sc, sa),
            _ => (sa, sc),
        };
        let tol = body.resolution().zone().mm().max(1e-12);
        let parallel = axis.cross(other.1).length() <= 1e-12;
        let off = other.0 - o;
        let on_axis = (off - axis * off.dot(axis)).length() <= tol;
        // a plane's normal only needs to be along the axis; another surface's axis is the
        // same line
        if !parallel || (!other.2 && !on_axis) {
            return None;
        }
        // the symmetry holds of the edge's curve only where it is an exact circle about the
        // axis; a B-spline fitted to a circle (an imported part's) has its curvature move
        // between the points read, and is decided piece by piece instead (the pin's #33435)
        if !exact_circle_about(self.edge.curve, o, axis) {
            return None;
        }
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for j in 0..=4u32 {
            let s = self.edge.lo + (self.edge.hi - self.edge.lo) * f64::from(j) / 4.0;
            let (l, h) = self.bounds(s, s)?;
            lo = lo.min(l);
            hi = hi.max(h);
        }
        // (a lower end of minus infinity: the normals not read, no fold proved)
        hi.is_finite().then_some((lo, hi))
    }

    /// `[lower, upper]` of `max over the arc of u . k` on `[a, z]` (module docs): `None`
    /// where the curve's derivatives are not enclosed or its speed is not proved non-zero;
    /// `(-inf, |k|)` where the normals are not read there.
    fn bounds(&self, a: f64, z: f64) -> Option<(f64, f64)> {
        let one = Ivl::from(1.0);
        // c' and c'' over the piece: the jet over the whole piece, and on a NURBS curve met
        // with their Taylor models' ranges at the middle (the pin's `curve_derivs_over`, the
        // span's Taylor polynomial at the middle). Both enclose them. A NURBS jet's basis
        // form alone grows with the control points' size and is too wide to prove the speed
        // non-zero on a long span (PF2433); a conic's jet is its closed form, and the model
        // is no narrower there.
        let jet = self
            .edge
            .curve
            .jet_over::<Ivl, 2>(Ivl::new(a, z), Approach::Above);
        let [mut c1, mut c2] = jet.d;
        if let Curve::Nurbs(_) = self.edge.curve
            && let Some((m1, m2)) = self.edge.turn(a, z)
        {
            c1 = meet(c1, &m1);
            c2 = meet(c2, &m2);
        }
        let speed2 = c1.dot(c1);
        if !speed2.is_positive() {
            return None;
        }
        // k = (c'' - (c'' . c') c' / |c'|^2) / |c'|^2
        let inv = one / speed2;
        let kv = (c2 - c1 * (c2.dot(c1) * inv)) * inv;
        let kmag = kv.dot(kv).sqrt();
        if !kmag.hi.is_finite() {
            return None;
        }
        let unbounded_below = Some((f64::NEG_INFINITY, kmag.hi));
        let Some([sa, sc]) = self.sides else {
            return unbounded_below;
        };
        let pd = self.edge.piece(a, z);
        let (Some(na), Some(nc)) = (
            sa.normal_over(pd.as_ref(), a, z),
            sc.normal_over(pd.as_ref(), a, z),
        ) else {
            return unbounded_below;
        };
        let sigma = Ivl::from(self.sigma);
        let (ua, uc): (Vec3<Ivl>, Vec3<Ivl>) = (na * sigma, nc * sigma);
        let (ea, ec) = (ua.dot(kv), uc.dot(kv));
        let g = ua.dot(uc);
        let det = one - g * g;
        let ends_lo = ea.lo.max(ec.lo);
        let ends_hi = ea.hi.max(ec.hi);
        let capped = |lo: f64, hi: f64| Some((lo, hi.min(kmag.hi)));
        if !det.is_positive() {
            if g.lo > 0.0 {
                // The arc is within rounding of a point: its ends bound it, plus |k| for the
                // rest.
                let rest = Ivl::from(kmag.hi) * Ivl::from(det.hi.max(0.0)).sqrt();
                return capped(ends_lo, (Ivl::from(ends_hi.max(0.0)) + rest).hi);
            }
            // The normals near opposite: the arc is near a half circle, and may hold k's
            // direction.
            return capped(ends_lo, kmag.hi);
        }
        // k_p = alpha u_a + beta u_c, its direction inside the arc where both are positive.
        let alpha = (ea - g * ec) / det;
        let beta = (ec - g * ea) / det;
        if alpha.lo > 0.0 && beta.lo > 0.0 {
            let kp = Ivl::from((alpha * ea + beta * ec).lo.max(0.0)).sqrt();
            capped(kp.lo.max(ends_lo), kmag.hi)
        } else if alpha.hi < 0.0 || beta.hi < 0.0 {
            capped(ends_lo, ends_hi)
        } else {
            capped(ends_lo, kmag.hi)
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    //! The pin's `tube_initial_spans_spend_the_piece_budget` (#25823).
    use std::sync::Arc;

    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// A cubic B-spline on a quarter circle r 10 about `(40, 10, 0)`, eight unit spans (PF2433):
    /// the tube of radius 1 is regular (`d |k|` about 0.1), decided with at most one halving a
    /// span (about 20 pieces). The jet over a whole span at once (its basis form grows with the
    /// control points' distance from the origin) took over 500, and an edge of a few hundred
    /// spans ran out of pieces.
    #[test]
    fn a_long_cubic_spans_tube_is_decided_without_halving() {
        let spans = 8usize;
        #[allow(clippy::cast_precision_loss)]
        let points: Vec<[f64; 3]> = (0..spans + 3)
            .map(|i| {
                let a = std::f64::consts::FRAC_PI_2 * i as f64 / (spans + 2) as f64;
                [
                    40.0 + 10.0 * scx_num::fmath::cos(a),
                    10.0 + 10.0 * scx_num::fmath::sin(a),
                    0.0,
                ]
            })
            .collect();
        let mut knots = vec![0.0; 4];
        #[allow(clippy::cast_precision_loss)]
        knots.extend((1..spans).map(|i| i as f64));
        #[allow(clippy::cast_precision_loss)]
        knots.extend([spans as f64; 4]);
        let curve = Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap(),
        ));
        #[allow(clippy::cast_precision_loss)]
        let edge = Edge::across(&curve, 0.0, spans as f64, Faces::Same);
        let tube = Tube {
            edge: &edge,
            sides: None,
            sigma: 1.0,
            pieces: edge.pieces(),
        };
        assert_eq!(tube.pieces.len(), spans);
        let mut budget = Budget::unlimited();
        let run = tube.run(1.0, false, &mut budget, &Stop::new()).unwrap();
        assert!(matches!(run, Run::Regular));
        // At most one halving a span.
        assert!(budget.used() <= 3 * spans as u64, "{}", budget.used());
    }

    /// A straight line has zero curvature, so every visited span certifies at radius 1.
    /// Exactly the budget can certify the whole line; an extra first span is left undecided,
    /// in the sizing runs that ask only for regularity too.
    #[test]
    fn first_spans_spend_the_piece_budget() {
        let line = Curve::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
                None,
            )
            .unwrap(),
        ));
        let edge = Edge::across(&line, 0.0, 1.0, Faces::Same);
        for spans in [MAX_TUBE_PIECES, MAX_TUBE_PIECES + 1] {
            #[allow(clippy::cast_precision_loss)]
            let cuts: Vec<f64> = (0..=spans).map(|i| i as f64 / spans as f64).collect();
            let tube = Tube {
                edge: &edge,
                sides: None,
                sigma: 1.0,
                pieces: cuts.windows(2).map(|w| (w[0], w[1])).collect(),
            };
            for regular_only in [false, true] {
                let run = tube
                    .run(1.0, regular_only, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
                if spans == MAX_TUBE_PIECES {
                    assert!(matches!(run, Run::Regular));
                } else {
                    assert!(matches!(run, Run::Undecided));
                }
            }
        }
    }

    /// A circle at height 4 about the z axis, radius `r`, as a `Curve::Circle` over
    /// `from..to` degrees and as its NURBS form (rational quadratic arcs).
    fn circle(z: f64, r: f64, from: f64, to: f64) -> (Curve, Curve) {
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_num::vector3d::Point3;
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let c = Curve::Circle(
            scx_curve::Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap(),
        );
        let over = Extent1d::new(from.to_radians(), to.to_radians()).unwrap();
        let n = Curve::Nurbs(c.nurbs_form(over).unwrap().curve);
        (c, n)
    }

    /// The pin's `a_fitted_circle_is_not_taken_as_an_exact_one` (#33435): a circle as a conic
    /// (rational quadratic arcs) is an exact circle about its axis; the circle about another
    /// axis is not; the gate is the circle's wherever the axis is read from; a middle point off
    /// the tangents by 1e-7 of the radius, unclamped knots and a polynomial curve on the same
    /// control points are not circles.
    #[test]
    fn a_fitted_circle_is_not_taken_as_an_exact_one() {
        let (o, a) = (Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        for (from, to) in [(0.0, 360.0), (0.0, 90.0), (30.0, 250.0)] {
            let (c, n) = circle(4.0, 2.0, from, to);
            for curve in [&c, &n] {
                assert!(exact_circle_about(curve, o, a), "{from}..{to}");
                // the same circle about another axis is not this one
                assert!(
                    !exact_circle_about(curve, Vec3::new(0.1, 0.0, 0.0), a),
                    "{from}..{to}"
                );
                assert!(
                    !exact_circle_about(curve, o, Vec3::new(0.0, 0.6, 0.8)),
                    "{from}..{to}"
                );
            }
        }
        // the axis read through another of its points, and the circle far along it
        let (_, n) = circle(4.0, 2.0, 0.0, 90.0);
        assert!(exact_circle_about(&n, Vec3::new(0.0, 0.0, 10000.0), a));
        let (c_far, n_far) = circle(10000.0, 1.0, 0.0, 90.0);
        assert!(exact_circle_about(&c_far, o, a));
        assert!(exact_circle_about(&n_far, o, a));
        let Curve::Nurbs(far) = &n_far else {
            unreachable!()
        };
        let rebuilt = |points: Vec<[f64; 3]>, knots: Vec<f64>, weights: Option<Vec<f64>>| {
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, weights).unwrap(),
            ))
        };
        let w = far.weights().map(<[f64]>::to_vec);
        // its middle control point moved off the tangents by 1e-7 of the radius
        let mut moved = far.points().to_vec();
        moved[1][1] += 1e-7;
        assert!(!exact_circle_about(
            &rebuilt(moved, far.knots().to_vec(), w.clone()),
            o,
            a
        ));
        // a quarter circle's data on unclamped knots is another curve
        assert_eq!(far.points().len(), 3, "one Bezier span");
        assert!(!exact_circle_about(
            &rebuilt(
                far.points().to_vec(),
                vec![-2.0, -1.0, 0.0, 1.0, 2.0, 3.0],
                w
            ),
            o,
            a
        ));
        // a polynomial curve on the same control points (a fit of the circle without its
        // weights): near the circle, its curvature moving along it
        let (_, whole) = circle(4.0, 2.0, 0.0, 360.0);
        let Curve::Nurbs(whole) = &whole else {
            unreachable!()
        };
        assert!(!exact_circle_about(
            &rebuilt(whole.points().to_vec(), whole.knots().to_vec(), None),
            o,
            a
        ));
    }

    /// The pin's `a_fitted_circles_curvature_peaks_between_the_points_the_closed_form_reads`
    /// (#33435), its gate half: a cubic B-spline near a circle about the axis (the kind of
    /// edge an imported part carries) is not taken as the circle, so its tube is decided piece
    /// by piece, not by the five-point closed form.
    #[test]
    fn a_fitted_circle_goes_to_the_certificate() {
        let points: Vec<[f64; 3]> = (0..=8)
            .map(|i| {
                let t = std::f64::consts::FRAC_PI_4 * f64::from(i);
                [
                    2.0 * scx_num::fmath::cos(t),
                    2.0 * scx_num::fmath::sin(t),
                    4.0,
                ]
            })
            .collect();
        let knots = vec![
            0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 6.0, 6.0, 6.0,
        ];
        let fit = Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap(),
        ));
        assert!(!exact_circle_about(
            &fit,
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0)
        ));
    }
}
