// Written for solidcorex. Apache-2.0.
//! Point welds at the resolution (PF2785, W2-1; Brett's sub-resolution ruling (a), (c)).
//!
//! Two solids a union joins that overlap by less than the resolution are one solid exactly,
//! through a neck `2 sqrt(2 R o)` across (`R` the pair's relative radius of curvature, `o` the
//! overlap): two balls of radius 5 overlapping by 1e-6 meet in a circle 2.2e-3 across. The
//! closed forms' one tangency rule (`scx_ssi::analytic`'s module docs) reads every lens no
//! deeper than the tolerance as one touch at its deepest point, so stage 4 would write a touch
//! there and the union would be two solids meeting at a point. What is under the resolution
//! there is the lens inside and the crevice outside, which the ruling's (a) closes.
//!
//! So where a union's pair is such a touch and the solids overlap there (`o` past rounding),
//! the pair is asked again on its two surfaces moved out of their material by half the reach
//! each (the tolerance within which the closed forms read two places as one,
//! [`Operands::coincidence`]): those cross by `o` plus the reach, past it, along one closed
//! curve, the weld, half the reach off each surface. Stage 4 takes that curve as the pair's
//! section in place of the touch, cut where it passes a seam of either face (a ball's pole
//! under the touch: [`crate::faceface`]'s `weld_seams`). The pieces of the two faces on the
//! touch's side of it (the lens and the crevice about it, every point within the reach of the
//! other surface) are in the other operand (`classify::welded`, which floods the band from
//! the curve and refuses it where it reaches the face's boundary), and those outside are as
//! before: the result is one solid, its faces meeting along the weld where they part by the
//! reach, the crevice closed at the resolution, its volume the exact union's and a band half
//! the reach deep round the neck. The weld's edge records its distance off each surface
//! ([`Weld::off`]): half the reach, exactly, since the moved surfaces are the faces' parallel
//! offsets, within the closed form's rounding; nothing is sampled.
//!
//! What is asked: a ball and a plane or two balls, read with the exact distance their own
//! kind has, each convex toward the other where they touch (a ball from outside; a plane
//! either way), and the moved pair answered by one circle crossing. Only those pairs cross in
//! a conic about a point touch once moved: a ball on a rod, two crossed rods or a ring
//! standing on a plate cross in a quartic, so a cylinder or a torus is not moved at all.
//! Anything else keeps its touch: a gap or an exact touch (`o` at or under
//! rounding: two solids exactly), a lens the resolution deep or deeper (welded strictly under
//! it), and every selection that is not a union's, including a union selected from a shared
//! merge (no pinch is read there; two solids meeting at the point, as before).
//!
//! Under the resolution, never refused (PF3421, Brett's 12-12 sub-resolution rule): a weld
//! whose circle runs across a ball's seam and back within the coincidence of it is held at
//! the touch, the neck removed, named and recorded ([`Welded::Held`]); one whose circle
//! crosses the two balls' seams less than the reach apart is built, the circle's piece between
//! the crossings gone into one point, named and recorded (`faceface`'s `weld_seams`). A
//! plane on a torus's outer half (PF3553), which cannot be moved into a conic, is held the
//! same way, the neck bounded by the ball that holds the torus at the touch ([`torus_ball`]);
//! a neck reaching a rim of either face is refused as a clipped weld is. So is a plane face
//! whose extent clips that touch out while its rim comes within the neck's reach
//! ([`clipped_torus_touch`]): the torus crosses the face beside it under the resolution.
//! Refused by name ([`BooleanRefusal::ThinnerThanResolution`]; PF3939 owes them, each with no
//! case yet built clean): a weld whose curve a face's extent clips or whose band reaches a
//! boundary of its face (W2-2 offsets the body there), and welds whose bands meet ([`apart`]:
//! each band is marked alone, never chained through another).

use scx_brep::{Face, FaceId, FaceSide};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_ssi::analytic::{Contact, Intersection};
use scx_surface::{Closed, Surface, UvMap};

use crate::error::{BooleanError, BooleanRefusal};
use crate::geom::Operands;

/// Whether a union welds two solids whose surfaces stand apart at the touch by less than the
/// resolution (the gap side of the 12-10 sub-resolution ruling (a)). The moved surfaces cross
/// there too, by the reach less the gap, and the same curve and band close the gap. Off: the
/// gap side is not yet approved, so gaps and exact touches stay two solids.
const WELD_GAPS: bool = false;

/// A turn less the rounding of a closed conic's span.
const FULL_TURN: f64 = core::f64::consts::TAU - 1e-9;

/// A union's touch read as a weld (module docs).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Weld {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// The touch the weld replaces: the deepest point of the lens.
    pub(crate) at: Point3,
    /// How far the solids overlap there (below 0 across a gap, [`WELD_GAPS`]).
    pub(crate) depth: f64,
    /// How far the weld's curve stands off `a`'s surface, then `b`'s: half the reach each by
    /// construction, with the rounding of the closed form (a bound, [`weld`]).
    pub(crate) off: [f64; 2],
    /// How far the weld's curve reaches from `at`: the band's radius.
    pub(crate) radius: f64,
    /// A bound on the rounding of [`Weld::radius`]: the closed form's and the frames' (the
    /// curve's standoff rounding) and that of the arithmetic reading the radius from them.
    pub(crate) rounding: f64,
}

impl Weld {
    /// An upper bound on the area of the crevice the weld closes (PF2819 plan A, the 12-10
    /// sub-resolution ruling (d)), in mm²: `pi (radius + |depth| + rounding)^2`, with the
    /// product's rounding. `at` is the lens's deepest point, inside each solid by up to
    /// `|depth|`, so its foot on either face's plane or ball lies within `|depth|` of it, and
    /// every point of the band within [`Weld::radius`] (its rounding [`Weld::rounding`]
    /// added) of `at`: within `radius + |depth| + rounding` of the foot, by the triangle
    /// inequality. The part of a plane or a ball within a distance `r` of one of its points
    /// is at most `pi r^2` in area (a disc on a plane; on a ball a cap, whose area is `pi`
    /// times the square of its chord from the pole to the rim, Archimedes). Measured from
    /// `at` itself the cap can be larger than `pi radius^2` (weld-review-5 (c)): a point
    /// `delta` inside a ball of radius `R` sees a cap of chord² `(r² - delta²) R / (R -
    /// delta)`. The gap the weld closes there is under the reach, so this times the
    /// resolution bounds the volume it adds.
    pub(crate) fn area(&self) -> f64 {
        let r = self.radius + self.depth.abs() + self.rounding;
        // Eight roundings: the sum's two (twice, squared), the product's three and `PI`'s own
        // (the f64 below pi).
        core::f64::consts::PI * r * r * (1.0 + scx_num::certified::gamma(8))
    }
}

/// The exact distance from `p` to `s`, positive out of `face`'s material, and whether `s`
/// curves away from the outside there (convex toward it). `None` for any kind but a plane and
/// a sphere: only those pairs cross in a conic about a point touch once moved (a plane and a
/// ball, two balls); a cylinder's or a torus's does not (a ball on a rod, two crossed rods, a
/// ring standing on a plate cross in a quartic), so they are not moved at all.
fn outside(face: Face<'_>, s: &Surface, p: Point3) -> Option<(f64, bool)> {
    // The surface's normal points out of the material where the face's front is void.
    let out = if face.shell(FaceSide::Front).region().is_solid() {
        -1.0
    } else {
        1.0
    };
    match s {
        Surface::Plane(k) => {
            let f = k.frame();
            Some((out * (p - f.origin()).dot(f.z().as_vec()), true))
        }
        Surface::Sphere(k) => {
            let f = k.frame();
            let d = (p - f.origin()).length() - k.radius().mm();
            let sense = out * k.sense().sign();
            Some((sense * d, sense > 0.0))
        }
        // PF3553: a torus's distance is the tube's about its core circle's nearest point; it
        // curves away from the outside in both directions only on its outer half (farther
        // from the axis than the core circle), where the tube and the parallel both bend
        // away from the normal. A torus is never moved ([`Welded::Held`] instead).
        Surface::Torus(k) => {
            let (rho, z) = torus_place(k, p);
            let d = scx_num::fmath::hypot(rho - k.major().mm(), z) - k.minor().mm();
            let sense = out * k.sense().sign();
            Some((sense * d, sense > 0.0 && rho > k.major().mm()))
        }
        _ => None,
    }
}

/// `p`'s distance from the axis of `k` and its height along it.
fn torus_place(k: &scx_surface::Torus, p: Point3) -> (f64, f64) {
    let f = k.frame();
    let q = p - f.origin();
    let z = q.dot(f.z().as_vec());
    ((q - f.z().as_vec() * z).length(), z)
}

/// PF3553: the radius of the ball about the point `at` of the torus `k`'s outer half that
/// holds the torus there: the torus is the core circle swept by a ball of its minor radius,
/// and every core point stands the same distance from the point of the axis where `at`'s
/// normal meets it, so the torus lies inside the ball about that point of radius that
/// distance plus the minor radius, tangent to it at `at` (Meusnier's sphere of the
/// parallel). `None` where the normal runs parallel to the axis (no such point).
fn torus_ball(k: &scx_surface::Torus, at: Point3) -> Option<f64> {
    let (rho, z) = torus_place(k, at);
    let (big, small) = (k.major().mm(), k.minor().mm());
    // The normal's share across the axis, `cos phi` of the tube angle.
    let across = (rho - big) / scx_num::fmath::hypot(rho - big, z);
    (across > 0.0).then(|| small + big / across)
}

/// PF3553: whether a rim edge of `face` (one its loops use once: a seam, used twice, is not a
/// rim) may come within `reach` of `p`: closed form for a line (the segment's distance) and a
/// circle (the whole circle's, no farther than its arc's); `true` for any other curve, which
/// is not read. `body` is the face's operand. With `tube` (a segment and a reach), a line
/// must also come within that reach of the segment ([`neck_tube`]).
fn rim_within(
    body: &scx_brep::Brep,
    face: Face<'_>,
    p: Point3,
    reach: f64,
    tube: Option<([Point3; 2], f64)>,
) -> bool {
    let mut uses: Vec<scx_brep::EdgeId> = face
        .loops()
        .flat_map(|l| l.uses().map(|u| u.record().edge))
        .collect();
    uses.sort_unstable();
    let seams: Vec<scx_brep::EdgeId> = uses
        .array_windows::<2>()
        .filter(|[x, y]| x == y)
        .map(|[e, _]| *e)
        .collect();
    uses.dedup();
    uses.into_iter()
        .filter(|e| !seams.contains(e))
        .filter_map(|e| body.edge(e))
        .any(|e| match e.shape() {
            scx_brep::EdgeShape::Collapsed => false,
            scx_brep::EdgeShape::Curve { curve, interval } => match curve {
                scx_curve::Curve::Line(_) => {
                    let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
                    let ab = b - a;
                    let t = ((p - a).dot(ab) / ab.dot(ab)).clamp(0.0, 1.0);
                    let t = if t.is_finite() { t } else { 0.0 };
                    (a + ab * t).distance(p) <= reach
                        && tube.is_none_or(|(seg, r)| segments_apart([a, b], seg) <= r)
                }
                scx_curve::Curve::Circle(c) => {
                    let f = c.frame();
                    let q = p - f.origin();
                    let h = q.dot(f.z().as_vec());
                    let rho = (q - f.z().as_vec() * h).length();
                    scx_num::fmath::hypot(h, rho - c.radius().mm()) <= reach
                }
                _ => true,
            },
        })
}

/// PF3553: the neck of a plane overlapping the torus `k`'s outer half by `deep` at its
/// deepest point `at`, with its rounding: the neck lies inside the ball that holds the torus
/// at `at` ([`torus_ball`], radius `rho`), whose cap that deep is within `sqrt(2 rho deep)` of
/// `at`, a bound from the closed forms (nothing is sampled); and, for a plane face's line rims,
/// within the tube about the core arc ([`neck_tube`]), the ball being loose across the tube.
#[derive(Debug, Clone, Copy)]
struct Neck {
    /// The ball's bound, `sqrt(2 rho deep)`.
    radius: f64,
    /// The rounding of the lengths read.
    rounding: f64,
    /// The tube's segment and reach, with their rounding.
    tube: Option<([Point3; 2], f64)>,
}

impl Neck {
    /// `None` where no ball holds the torus at `at` (the normal along the axis).
    fn of(faces: [Face<'_>; 2], k: &scx_surface::Torus, at: Point3, deep: f64) -> Option<Self> {
        let rho = torus_ball(k, at)?;
        let radius = (2.0 * rho * deep).sqrt();
        let inf = at.x.abs().max(at.y.abs()).max(at.z.abs()) + radius;
        let rounding = crate::guard::feet_rounding(faces, Point3::new(inf, inf, inf));
        // The rounding of `rho`, the depth and the root: a few roundings of the lengths read.
        let rounding = rounding + scx_num::certified::gamma(16) * (rho + radius + inf);
        let tube = neck_tube(faces, k, deep).map(|(seg, r)| {
            (
                seg,
                r + rounding + scx_num::certified::gamma(16) * (r + inf),
            )
        });
        Some(Self {
            radius,
            rounding,
            tube,
        })
    }

    /// Whether a rim of `face` (of the operand `body`) may come within the neck about `at`:
    /// within the ball's bound, and a plane face's line rim within the tube's too.
    fn reaches_rim(&self, body: &scx_brep::Brep, face: Face<'_>, at: Point3) -> bool {
        let tube = self
            .tube
            .filter(|_| matches!(face.surface(), Surface::Plane(_)));
        rim_within(body, face, at, self.radius + self.rounding, tube)
    }
}

/// PF3553: the neck of a plane overlapping the torus `k`'s outer half by `deep` (the depth
/// plus the reach, as the moved surfaces cross) at its deepest point `at` ([`Neck`]): its
/// ball's bound and rounding. `None` where no ball holds the torus there.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] where a rim of either face comes within the
/// neck's reach (a block's edge within the band of the touch): the torus crosses the face
/// beyond that rim within the resolution too, which a held touch keeps (`ShellsTouch`), as
/// for a ball's clipped circle. Refused as that is until the crossing is read too (PF3939).
fn torus_neck(
    ops: Operands<'_>,
    [fa, fb]: [Face<'_>; 2],
    k: &scx_surface::Torus,
    at: Point3,
    deep: f64,
) -> Result<Option<(f64, f64)>, BooleanError> {
    let Some(neck) = Neck::of([fa, fb], k, at, deep) else {
        return Ok(None);
    };
    if [(ops.a, fa), (ops.b, fb)]
        .into_iter()
        .any(|(body, f)| neck.reaches_rim(body, f, at))
    {
        return Err(BooleanError::Refused(
            BooleanRefusal::ThinnerThanResolution {
                faces: [fa.id(), fb.id()],
            },
        ));
    }
    Ok(Some((neck.radius, neck.rounding)))
}

/// PF3553: the tube about the core circle's arc that holds a plane's neck on a torus, a second
/// bound beside the ball's (which is loose across the tube: its radius is the parallel's,
/// `small + big / s`, where the tube bends by `small`). With `w` the plane's unit normal
/// pointing from the torus's centre out through the touch, `s` its share across the axis and
/// `e_r` that share's direction, the core point `c0 = big e_r` is the one nearest the plane,
/// and a core point `theta` round from it lies `big s (1 - cos theta)` farther. A point of the
/// plane within `small + delta` of the core circle (in the torus grown by `delta`, the neck
/// being `deep = depth + delta` deep) is within that of a core point at most `deep` farther
/// than `c0`, so `|theta| <= theta_m`, `1 - cos theta_m = deep / (big s)`; and its distance
/// across from that point's foot is at most `sqrt((small + delta)^2 - (small - depth)^2) <=
/// sqrt(deep (2 small + deep))`. The arc lies within its sagitta `deep / s` of its chord, and
/// the feet are a projection (no farther apart), so the neck lies within `sqrt(deep (2 small +
/// deep)) + deep / s` of the chord's feet on the plane: that segment and that reach. `None`
/// with no plane face, the normal along the axis, or the arc reaching round past a quarter turn.
/// Closed forms; nothing is sampled.
fn neck_tube(
    faces: [Face<'_>; 2],
    k: &scx_surface::Torus,
    deep: f64,
) -> Option<([Point3; 2], f64)> {
    let plane = faces.iter().find_map(|f| match f.surface() {
        Surface::Plane(p) => Some(*p.frame()),
        _ => None,
    })?;
    let (n, p0) = (plane.z().as_vec(), plane.origin());
    let f = k.frame();
    let (o, axis) = (f.origin(), f.z().as_vec());
    // `w` points from the torus's centre out through the touch: the plane lies along it.
    let w = if n.dot(p0 - o) >= 0.0 { n } else { n * -1.0 };
    let radial = w - axis * w.dot(axis);
    let s = radial.length();
    if s.is_nan() || s <= 0.0 {
        return None;
    }
    let (big, small) = (k.major().mm(), k.minor().mm());
    let e_r = radial * (1.0 / s);
    let e_t = axis.cross(e_r);
    let cos_m = 1.0 - deep / (big * s);
    if cos_m.is_nan() || cos_m <= 0.0 {
        return None;
    }
    let sin_m = (1.0 - cos_m * cos_m).sqrt();
    let foot = |c: Point3| c - n * n.dot(c - p0);
    let end = |side: f64| foot(o + e_r * (big * cos_m) + e_t * (side * big * sin_m));
    Some((
        [end(-1.0), end(1.0)],
        (deep * (2.0 * small + deep)).sqrt() + deep / s,
    ))
}

/// The distance between the segments `[a, b]` and `[c, d]`: the closed form (the nearest
/// parameters of the two lines, each clamped to its segment and the other re-read from it).
fn segments_apart([a, b]: [Point3; 2], [c, d]: [Point3; 2]) -> f64 {
    let (u, v, r) = (b - a, d - c, a - c);
    let (uu, vv, uv, ur, vr) = (u.dot(u), v.dot(v), u.dot(v), u.dot(r), v.dot(r));
    let clamp = |x: f64| {
        if x.is_finite() {
            x.clamp(0.0, 1.0)
        } else {
            0.0
        }
    };
    let det = uu * vv - uv * uv;
    // Ericson, Real-Time Collision Detection 5.1.9: the nearest `sa` of the lines (any, for
    // parallel ones), its `tc`; where `tc` leaves its segment, clamped and `sa` re-read.
    let sa = if det > 0.0 {
        clamp((uv * vr - vv * ur) / det)
    } else {
        0.0
    };
    let t = (vr + uv * sa) / vv;
    let (sa, tc) = if (0.0..=1.0).contains(&t) {
        (sa, t)
    } else {
        let tc = clamp(t);
        (clamp((uv * tc - ur) / uu), tc)
    };
    (a + u * sa).distance(c + v * tc)
}

/// PF3553: a plane face and a torus face whose touch is clipped off the plane face, where the
/// plane overlaps the torus's outer half past rounding and under the resolution: the face's
/// extent clipped out the touch at the deepest point (a block whose rim stands just beside
/// the touch), while the face may still cross the lens about it. The deepest point is the
/// torus's farthest along the plane face's inward normal `w`: its core circle's point
/// `big e_r` (`e_r` the unit radial part of `w`) moved `small w`, read with [`outside`]'s
/// exact distances as the touch is. The torus, the plane face, the deepest point, the depth
/// and the feet's rounding there, and whether the plane face is `a`'s; `None` for any other
/// pair or depth.
///
/// perf: a few closed-form lengths per plane-torus pair answered empty or with a touch left off
/// the faces.
fn clipped_dip<'f>(
    ops: Operands<'_>,
    faces: [Face<'f>; 2],
) -> Option<(scx_surface::Torus, Face<'f>, Point3, f64, f64, bool)> {
    let [fa, fb] = faces;
    let (sa, sb) = (fa.surface(), fb.surface());
    let (k, flat, plane, flat_a) = match (sa, sb) {
        (Surface::Torus(k), Surface::Plane(p)) => (*k, fb, p, false),
        (Surface::Plane(p), Surface::Torus(k)) => (*k, fa, p, true),
        _ => return None,
    };
    // Into the plane face's material: its normal points out where its front is void.
    let into = if flat.shell(FaceSide::Front).region().is_solid() {
        1.0
    } else {
        -1.0
    };
    let w = plane.frame().z().as_vec() * into;
    let f = k.frame();
    let axis = f.z().as_vec();
    let radial = w - axis * w.dot(axis);
    let s = radial.length();
    if s.is_nan() || s <= 0.0 {
        return None;
    }
    let at = f.origin() + radial * (k.major().mm() / s) + w * k.minor().mm();
    let ((da, ca), (db, cb)) = (outside(fa, sa, at)?, outside(fb, sb, at)?);
    let depth = -(da + db);
    let rounding = crate::guard::feet_rounding(faces, at);
    (ca && cb && depth > rounding && depth < ops.a.resolution().zone().mm())
        .then_some((k, flat, at, depth, rounding, flat_a))
}

/// PF3553 (seam-subres-review-1): a union's plane face and torus face answered empty at a
/// touch clipped off the face ([`clipped_dip`]). The face still crosses the lens about the
/// touch wherever its rim comes within the neck's reach, and the torus crosses the block's
/// side face there too: built, the union was two solids meeting at a vertex
/// (`VertexNotManifold`) with no warning. Read as the touch on the face is ([`torus_neck`]:
/// refused `ThinnerThanResolution` where a rim is within the reach, PF3939 owing the build); a
/// face whose rim stays out of the reach is apart from the lens, as answered.
///
/// perf: a rim walk only where the pair overlaps under the resolution.
fn clipped_torus_touch(
    ops: Operands<'_>,
    faces: [Face<'_>; 2],
    acc: [Option<Accuracy>; 2],
) -> Result<(), BooleanError> {
    let Some((k, _, at, depth, _, _)) = clipped_dip(ops, faces) else {
        return Ok(());
    };
    let gap = 0.5 * ops.coincidence(acc[0], acc[1]);
    torus_neck(ops, faces, &k, at, depth + 2.0 * gap).map(|_| ())
}

/// PF3553 (seam-subres-fix-2): the deepest point of a plane face and a torus face whose
/// touch is clipped off the plane face, by the closed forms (answered empty) or by stage 4's
/// place reading (the touch on or just past the face's rim) ([`clipped_dip`]), where the lens
/// about it, past
/// what the operands cannot tell apart (the feet's rounding and the faces' accuracies `acc`),
/// reaches into the plane face: a rim of that face comes within the lens's own neck
/// ([`Neck`], `deep` the depth with that rounding and those accuracies, not the reach a
/// union's weld moves the surfaces by). The section's touch reading leaves that piece of the
/// lens out as it leaves out the whole lens of a touch on the face, so it is named and
/// recorded as that is (`removed::lenses`, the 12-12 sub-resolution ruling: gone, never
/// silently); a union refuses first ([`clipped_torus_touch`]). The lens is convex (the outer
/// half curves away from the plane both ways), so with its middle off the face it meets the
/// face only across a rim. `None` where it stays off the face.
///
/// perf: a rim walk per such plane-torus pair that overlaps under the resolution.
pub(crate) fn clipped_torus_lens(
    ops: Operands<'_>,
    faces: [Face<'_>; 2],
    acc: [Option<Accuracy>; 2],
) -> Option<Point3> {
    let (k, flat, at, depth, rounding, flat_a) = clipped_dip(ops, faces)?;
    let own: f64 = acc.iter().flatten().map(|a| a.length().mm()).sum();
    if depth <= rounding + own {
        return None;
    }
    let neck = Neck::of(faces, &k, at, depth + rounding + own)?;
    let body = if flat_a { ops.a } else { ops.b };
    neck.reaches_rim(body, flat, at).then_some(at)
}

/// What [`weld`] makes of a union's touch.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Welded {
    /// No weld: the touch is as it was (no overlap under the resolution, or a pair the weld
    /// does not move).
    No,
    /// The weld's curve takes the touch's place.
    Weld(Weld),
    /// The solids overlap under the resolution, but the weld's band cannot be built on these
    /// faces (PF3421, Brett's 12-12 sub-resolution rule: removed with a warning, never
    /// refused): its circle runs across a ball's seam within the coincidence of it
    /// ([`grazes_seam`]). The touch is kept, the two solids
    /// meeting at the point (the 12-12 ruling's (b): leftovers touching at a vertex build
    /// valid and warn), and the neck under the resolution that joined them is removed: the
    /// build names the pieces about the touch and records the weld's band
    /// ([`Weld::area`], `Removal::Collapsed`, as a dip's lens at a point, PF3435). Decided
    /// here from the closed form, before the pair's answer is written; not a retry.
    Held(Weld),
}

/// The weld that takes the place of the pair's touch in `answer`, with the answer it gives
/// (the weld's curve, crossing, `near` its gap), or `answer` as it is with no weld or a weld
/// held at the touch ([`Welded`], module docs). `ua` and `ub` are the faces' uv boxes, `acc`
/// their accuracies where they meet.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] where a face's surface cannot be moved, or the
/// weld's curve is clipped by a face's extent (its band reaches the face's boundary); the
/// moved surfaces' and the closed forms' errors.
pub(crate) fn weld(
    ops: Operands<'_>,
    faces: [Face<'_>; 2],
    [ua, ub]: [&scx_num::extent2d::Extent2d; 2],
    acc: [Option<Accuracy>; 2],
    answer: Intersection,
) -> Result<(Intersection, Welded), BooleanError> {
    let Intersection::Pieces { curves, points } = &answer else {
        if matches!(answer, Intersection::Empty) {
            clipped_torus_touch(ops, faces, acc)?;
        }
        return Ok((answer, Welded::No));
    };
    let [p] = points.as_slice() else {
        return Ok((answer, Welded::No));
    };
    if !curves.is_empty() || p.contact != Contact::Tangent {
        return Ok((answer, Welded::No));
    }
    let at = p.point;
    let [fa, fb] = faces;
    let (sa, sb) = (fa.surface(), fb.surface());
    if matches!((sa, sb), (Surface::Plane(_), Surface::Plane(_))) {
        return Ok((answer, Welded::No));
    }
    let (Some((da, ca)), Some((db, cb))) = (outside(fa, sa, at), outside(fb, sb, at)) else {
        return Ok((answer, Welded::No));
    };
    // The sum of the two distances is constant along the common normal through the touch,
    // so the overlap there is read exactly at the touch the closed form gives.
    let depth = -(da + db);
    // Strictly under the resolution (12-11 review): a lens the resolution deep keeps its
    // touch, as the pin keeps a gap of exactly the resolution open.
    let res = ops.a.resolution().zone().mm();
    let rounding = crate::guard::feet_rounding(faces, at);
    let overlap = depth > rounding;
    // The gap side: solids apart by under the resolution, welded across the gap. Off until
    // approved ([`WELD_GAPS`]).
    let gap_side = WELD_GAPS && depth < -rounding && -depth < res;
    if !(ca && cb) || !(overlap || gap_side) || depth >= res {
        return Ok((answer, Welded::No));
    }
    let gap = 0.5 * ops.coincidence(acc[0], acc[1]);
    // PF3553 (Brett's 12-12 sub-resolution rule): a plane and a torus overlapping under the
    // resolution at a touch on the torus's outer half. Moved, they cross in a spiric oval,
    // not a conic, so no band is welded: the touch is held, the two solids meeting at the
    // point, and the neck under the resolution removed, named and recorded
    // ([`Welded::Held`]), as a weld the faces cannot hold. The neck lies inside the ball
    // that holds the torus at the touch ([`torus_ball`], radius `rho`), whose cap past the
    // plane moved out by the reach (`depth + 2 gap` deep, as the moved surfaces cross) is
    // within `sqrt(2 rho (depth + 2 gap))` of the touch: the band's radius, a bound from the
    // closed forms (nothing is sampled). A ball on a torus is not read (the two balls' lens
    // has no such cap): its touch stays as before.
    // perf: one closed-form bound per plane-torus touch of a union that overlaps under the
    // resolution; none elsewhere.
    let torus_plane = match (sa, sb) {
        (Surface::Torus(k), Surface::Plane(_)) | (Surface::Plane(_), Surface::Torus(k)) => Some(k),
        _ => None,
    };
    if let Some(k) = torus_plane {
        let Some((radius, rounding)) = torus_neck(ops, faces, k, at, depth + 2.0 * gap)? else {
            return Ok((answer, Welded::No));
        };
        let weld = Weld {
            faces: [fa.id(), fb.id()],
            at,
            depth,
            off: [gap + rounding; 2],
            radius,
            rounding,
        };
        return Ok((answer, Welded::Held(weld)));
    }
    let moved = |face: Face<'_>, s: &Surface, uv: &scx_num::extent2d::Extent2d| {
        let out = if face.shell(FaceSide::Front).region().is_solid() {
            -1.0
        } else {
            1.0
        };
        let (m, map): (Surface, UvMap) = match s {
            Surface::Plane(k) => k
                .offset(Length::from_mm(out * gap))
                .map(|(k, m)| (Surface::Plane(k), m)),
            Surface::Sphere(k) => k
                .offset(Length::from_mm(out * gap))
                .map(|(k, m)| (Surface::Sphere(k), m)),
            _ => return Ok(None),
        }
        .map_err(|_| {
            BooleanError::Refused(BooleanRefusal::ThinnerThanResolution {
                faces: [fa.id(), fb.id()],
            })
        })?;
        let box_ = scx_num::extent2d::Extent2d::hull([map.apply(uv.min()), map.apply(uv.max())]);
        Ok::<_, BooleanError>(box_.map(|b| (m, b)))
    };
    let (Some((ma, ea)), Some((mb, eb))) = (moved(fa, sa, ua)?, moved(fb, sb, ub)?) else {
        return Ok((answer, Welded::No));
    };
    let Closed::Solved(Intersection::Pieces {
        curves: mut moved_curves,
        points: moved_points,
    }) = ops.closed_form(
        [&ma, &mb],
        [&ea, &eb],
        acc[0],
        acc[1],
        // Moved surfaces: the faces' rims are not on them.
        scx_ssi::analytic::Rims::default(),
    )?
    else {
        return Ok((answer, Welded::No));
    };
    // The moved surfaces read tangent too (or answer more than one curve): the touch as it
    // was.
    if !moved_points.is_empty() || moved_curves.len() != 1 {
        return Ok((answer, Welded::No));
    }
    let Some(mut c) = moved_curves.pop() else {
        return Ok((answer, Welded::No));
    };
    if c.contact != Contact::Transversal {
        return Ok((answer, Welded::No));
    }
    // The circle's own frame and radius: the band's radius is read from them. A plane and a
    // ball, or two balls, cross in a circle or not at all.
    let (frame, semi, circle) = match &c.curve {
        scx_curve::Curve::Circle(k) => (*k.frame(), k.radius().mm(), *k),
        _ => return Ok((answer, Welded::No)),
    };
    // The farthest the circle reaches from `at`: with `h` the height of `at` over the circle's
    // plane and `rho` its distance from the circle's axis, no point of a circle of radius
    // `semi` is farther than `hypot(h, rho + semi)`.
    let d = at - frame.origin();
    let h = d.dot(frame.z().as_vec());
    let rho = (d - frame.z().as_vec() * h).length();
    let radius = scx_num::fmath::hypot(h, rho + semi);
    // The circle lies on both moved surfaces, and a plane or a ball moved `gap` along its
    // normal is its parallel offset ([`outside`] admits no other kind), every point of which stands exactly `gap` off the face's own surface. So the
    // distance off each face is `gap` within the rounding of the closed form and of the
    // moved frames, at coordinates no larger than `at`'s plus `radius`: a bound, not a
    // measure (PF2785; no sample is taken).
    let inf = at.x.abs().max(at.y.abs()).max(at.z.abs()) + radius;
    let rounding = crate::guard::feet_rounding(faces, Point3::new(inf, inf, inf));
    let off = [gap + rounding; 2];
    // The radius's rounding: the circle's placement (its frame and radius, within the
    // closed form's `rounding`) and the 16 or so roundings reading `h`, `rho` and their
    // hypot from them, each relative to a length under `|d| + semi + radius`.
    let radius_rounding = rounding + scx_num::certified::gamma(16) * (d.length() + semi + radius);
    let weld = Weld {
        faces: [fa.id(), fb.id()],
        at,
        depth,
        off,
        radius,
        rounding: radius_rounding,
    };
    // A circle clipped by a face's extent: the band reaches the face's boundary, where the
    // other solid may cross a third face within the resolution too (a ball's touch a few
    // thousandths from a block's top edge dips under its side face by up to 4e-6): held at
    // the touch, the result keeps that crossing and fails the full check (`ShellsTouch`).
    // Refused as before until that crossing is read too (PF3939).
    if c.span.length() < FULL_TURN {
        return Err(BooleanError::Refused(
            BooleanRefusal::ThinnerThanResolution {
                faces: [fa.id(), fb.id()],
            },
        ));
    }
    // A circle running across a ball's seam within the coincidence of it leaves a sliver of
    // the face between them thinner than that, which the band cannot hold; one passing a
    // ball's pole within the pole zone (the resolution's zone plus the reach, as
    // `faceface`'s `beside_pole` reads it) where the band cannot pass it ([`passes_pole`],
    // PF3970, PF3997). Either way the touch is held, the neck removed ([`Welded::Held`]).
    // perf: per ball face of the pair, one closed-form test per seam edge and per pole
    // vertex (a few products and a square root each), only where a weld is made.
    let pole_zone = res + 2.0 * gap;
    // The allowance the body's check gives a vertex of the circle against the pole's: the
    // zone, or the circle's own record where that is wider (`c.near` below).
    let coincident = res.max(gap + rounding);
    // The pcurve fit's tolerance: an end of a use within it of a ball's axis is taken to the
    // pole (`scx_surface`'s pole stretch fade), so a circle is cut at a pole only where its
    // point nearest the pole stands within it of the ball's axis ([`passes_pole`]).
    let approx = ops.a.resolution().approx().mm();
    if [(ops.a, fa), (ops.b, fb)].into_iter().any(|(body, f)| {
        grazes_seam(body, f, &circle, (2.0 * gap, None))
            || passes_pole(
                body,
                f,
                &circle,
                (pole_zone, 2.0 * gap),
                (approx, coincident, radius_rounding),
            )
    }) {
        return Ok((answer, Welded::Held(weld)));
    }
    c.near = Length::from_mm(gap + rounding);
    c.pcurves = [None, None];
    Ok((
        Intersection::Pieces {
            curves: vec![c],
            points: Vec::new(),
        },
        Welded::Weld(weld),
    ))
}

/// Whether the weld's `circle` runs across a seam of `face` (a ball's) and back within
/// `reach` of the seam's half-plane: the piece of the face between the circle's stretch past
/// the seam and the seam is then a sliver no wider than `reach`, which the weld's band
/// cannot hold (PF3421: a ball's seam grazing the weld's circle, `thin_lens`'s
/// `a_weld_grazing_a_seam_...`; it was refused as thinner than the resolution when the band
/// was flooded). Closed form, as [`seam_crossings`]: with the circle `c + U cos t + V sin t`
/// and the seam's half-plane normal `n` through the ball's centre `o`, the circle's signed
/// distance from the plane is `d + a cos t + b sin t` (`a = n.U`, `b = n.V`, `d = n.(c -
/// o)`), between `d - h` and `d + h` (`h = hypot(a, b)`): where `|d| < h` it crosses the plane
/// and its stretch on the far side from `c` reaches `h - |d|` past it, at `t = atan2(b, a)`
/// (or opposite). Only where that farthest point lies on the seam's side of the axis (the
/// seam is a meridian, a half of the plane's trace).
///
/// With `touch` (`Some(rounding)`), a circle that comes within `reach` of the plane without
/// crossing it (`|d| - h <= reach`) grazes it too, and a farthest point on the axis to
/// `rounding` counts as on the seam's side: a circle passing a pole along the seam's meridian
/// (tangent to its plane there, or nearly) runs within the reach of the seam for a stretch
/// `sqrt(2 r reach)` long either way, and which side of the plane it lies on, and so which
/// of the pieces at the pole the band holds, is decided by rounding (PF3997 review 2: the
/// lens family at azimuth `pi / 2` built in one operand order and was refused in the other).
/// [`passes_pole`] asks it so of a circle the hold before PF3997 held.
///
/// A face of any other kind, or a ball's face with no seam: false. `body` is the face's
/// operand.
fn grazes_seam(
    body: &scx_brep::Brep,
    face: Face<'_>,
    circle: &scx_curve::Circle,
    (reach, touch): (f64, Option<f64>),
) -> bool {
    use scx_num::fmath;
    let Surface::Sphere(sphere) = face.surface() else {
        return false;
    };
    let f = sphere.frame();
    let (o, z) = (f.origin(), f.z().as_vec());
    let c = circle.frame().origin();
    let u = circle.point(0.0) - c;
    let v = circle.point(0.5 * core::f64::consts::PI) - c;
    seam_mids(body, face).into_iter().any(|mid| {
        let q = mid - o;
        let radial = q - z * q.dot(z);
        let Some(n) = z.cross(radial).normalized() else {
            return false;
        };
        let n = n.as_vec();
        let (a, b, d) = (n.dot(u), n.dot(v), n.dot(c - o));
        let h = fmath::hypot(a, b);
        let crosses = d.abs() < h && h - d.abs() <= reach;
        let touches = touch.is_some() && (d.abs() - h).abs() <= reach;
        if !h.is_finite() || !(crosses || touches) {
            return false;
        }
        // The farthest point past the plane (nearest it, where it does not cross), on the
        // side away from `c`.
        let t = fmath::atan2(b, a) + if d > 0.0 { core::f64::consts::PI } else { 0.0 };
        let side = (circle.point(t) - o).dot(radial) / radial.length();
        side > -touch.unwrap_or(0.0) && (side > 0.0 || touch.is_some())
    })
}

/// Whether the weld's `circle` passes within `zone` of a pole of `face` (a ball's) that the
/// face holds (the vertex of a collapsed edge it uses) where the band cannot pass it
/// (PF3970, narrowed by PF3997). With the circle's centre `c`, axis `z` and radius `r`, a
/// point `q` stands `hypot(h, rho - r)` from it (`h = z.(q - c)`, `rho` its distance from
/// the axis): closed form, no sampling. Within the zone the circle is cut at the pole's foot
/// (`faceface`'s `beside_pole`), and each arc reaching the pole is written with its `u`
/// held over the stretch at the pole, as the body's check holds it (`pole_check`; the
/// pcurve fit's pole stretch, PF3997), so the weld builds one clean solid through or beside
/// the pole, the cut's vertex merged with the pole's or not. The band fails only where
/// - the pole lies inside the circle as the ball's centre sees it (nearer the axis than the
///   rim's foot on the pole's sphere, `r R / hypot(k, r)` with `k` the circle's plane's
///   height over the centre, past `rounding`; the circle is off the ball by the weld's gap,
///   so `rho < r` alone reads a pole on the rim's foot as inside): the cap the weld removes
///   holds the pole within the zone of its rim, and the pieces about it are not split
///   apart there (the band's flood runs out along the seam, a refusal, or the loops close
///   wrong; nearpole probes at 0.999 and 0.9999 of the weld radius);
/// - the circle crosses the face's seam within `zone` of the pole while its cut stands past
///   `coincident` from the pole's vertex (not merged with it): the seam between the pole and
///   the crossing is a stub within the zone, which the band's flood reads past its box;
/// - the hold before PF3997 held it (the pole within `coincident` of the circle or inside
///   it, `rho <= r`, or the face's seam crossed anywhere), and
///   - the circle's point nearest the pole (where it is cut) stands from the ball's axis
///     past `approx` (the resolution's approximation tolerance, the pcurve fit's) less
///     `rounding`. Each arc's use is fitted with its end at the cut; an end within the fit's
///     tolerance of the axis is taken to the pole on the meridian it leaves by
///     (`scx_surface`'s pole stretch fade), so the use's end is the pole's vertex with no
///     move and the body's check reads it as it reads any use through the pole. Past the
///     tolerance the end keeps its own `u` and `v` and the writer moves it onto the pole's
///     vertex, widening the use's bound by its spans' box, past the stretch the check holds
///     (PF3997 review 2: a dog-leg read at R 0.5 in the frames moved far from the origin,
///     the end 4.8e-6 to 4.97e-6 off the axis read past the tolerance by the frame's
///     rounding); or
///   - the circle grazes or touches the face's seam's plane within `reach` with its point
///     nearest the plane on the seam's side or on the axis ([`grazes_seam`] with `touch`):
///     passing the pole along the seam's meridian, the side it lies on is rounding's.
///
///   The circle stands the weld's gap off the ball, so a pole held by neither stands within
///   `hypot(gap, approx)` of it (`res / sqrt 2` at the gap `res / 2`), the reach the review
///   probe built clean in every frame.
///
/// Otherwise the weld is built. A face of any other kind, or a ball's face with no pole:
/// false. `body` is the face's operand.
fn passes_pole(
    body: &scx_brep::Brep,
    face: Face<'_>,
    circle: &scx_curve::Circle,
    (zone, reach): (f64, f64),
    (approx, coincident, rounding): (f64, f64, f64),
) -> bool {
    let Surface::Sphere(sphere) = face.surface() else {
        return false;
    };
    let f = circle.frame();
    let (c, z) = (f.origin(), f.z().as_vec());
    let r = circle.radius().mm();
    let (o, axis) = (sphere.frame().origin(), sphere.frame().z().as_vec());
    let k = (c - o).dot(z);
    let near: Vec<NearPole> = face
        .loops()
        .flat_map(|l| l.uses().map(|u| u.record().edge))
        .filter_map(|e| body.edge(e))
        .filter(|e| matches!(e.shape(), scx_brep::EdgeShape::Collapsed))
        .filter_map(|e| body.vertex(e.ends()[0]))
        .filter_map(|v| {
            let q = v.point() - c;
            let h = q.dot(z);
            let rho = (q - z * h).length();
            let d = scx_num::fmath::hypot(h, rho - r);
            // The rim's foot on the pole's sphere about the ball's centre (along the ray
            // from it), its distance from the axis.
            let foot = r * (v.point() - o).length() / scx_num::fmath::hypot(k, r);
            // The circle's point nearest the pole (where `weld_seams` cuts it), its distance
            // from the ball's axis; none where the pole is on the circle's axis.
            let off = if rho > 0.0 {
                let w = c + (q - z * h) * (r / rho) - o;
                (w - axis * w.dot(axis)).length()
            } else {
                f64::INFINITY
            };
            (d <= zone).then_some(NearPole {
                d,
                rho,
                inside: foot - rho,
                off,
                pole: v.point(),
            })
        })
        .collect();
    if near.is_empty() {
        return false;
    }
    let span = scx_num::extent1d::Extent1d::new(0.0, core::f64::consts::TAU);
    let crossings: Vec<Point3> = span.map_or_else(Vec::new, |span| {
        seam_mids(body, face)
            .into_iter()
            .filter_map(|mid| {
                let (o, a) = (sphere.frame().origin(), sphere.frame().z().as_vec());
                let q = mid - o;
                let radial = q - a * q.dot(a);
                let ts = seam_crossings(circle, span, sphere, mid)?;
                Some(
                    ts.into_iter()
                        .map(|t| circle.point(t))
                        .filter(|p| (*p - o).dot(radial) > 0.0)
                        .collect::<Vec<_>>(),
                )
            })
            .flatten()
            .collect()
    });
    // As before PF3997: the pole within the coincidence of the circle, inside it, or the
    // seam crossed anywhere.
    let before = near.iter().any(|n| n.d <= coincident || n.rho <= r)
        || grazes_seam(body, face, circle, (f64::INFINITY, None));
    near.iter().any(|n| {
        n.inside > rounding
            || (n.d > coincident && crossings.iter().any(|x| x.distance(n.pole) <= zone))
    }) || (before
        && (near.iter().any(|n| n.off + rounding > approx)
            || grazes_seam(body, face, circle, (reach, Some(rounding)))))
}

/// A pole of the face within the zone of the weld's circle ([`passes_pole`]).
struct NearPole {
    /// Its distance from the circle.
    d: f64,
    /// Its distance from the circle's axis.
    rho: f64,
    /// How far it lies inside the rim's foot on its sphere (negative outside).
    inside: f64,
    /// How far the circle's point nearest it stands from the ball's axis.
    off: f64,
    /// The pole.
    pole: Point3,
}

/// The middle of each seam of `face` (an edge both of whose uses are the face's), for the
/// closed forms that read a seam's half-plane from it.
fn seam_mids(body: &scx_brep::Brep, face: Face<'_>) -> Vec<Point3> {
    let mut uses: Vec<scx_brep::EdgeId> = face
        .loops()
        .flat_map(|l| l.uses().map(|u| u.record().edge))
        .collect();
    uses.sort_unstable();
    uses.array_windows::<2>()
        .filter(|[x, y]| x == y)
        .filter_map(|[e, _]| match body.edge(*e)?.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
            scx_brep::EdgeShape::Collapsed => None,
        })
        .collect()
}

/// Refuses welds whose bands meet or come within `zone` of each other: each weld's
/// classification marks its own band alone, so bands that meet would be chained through
/// each other; read once, from where the stage put them.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] on the first weld's pair whose band meets
/// another's.
pub(crate) fn apart(welds: &[Weld], zone: f64) -> Result<(), BooleanError> {
    for (i, w) in welds.iter().enumerate() {
        for v in welds.get(i + 1..).unwrap_or_default() {
            if w.at.distance(v.at) <= w.radius + v.radius + zone {
                return Err(BooleanError::Refused(
                    BooleanRefusal::ThinnerThanResolution { faces: w.faces },
                ));
            }
        }
    }
    Ok(())
}

/// The parameters at which `circle` passes the half-plane of the seam `edge` of `sphere`
/// (closed form, no sampling): a ball's seam is a meridian, the trace on the ball of the
/// half-plane through its axis toward the seam, and the foot of a point on the ball keeps that
/// half-plane (the foot runs along the ray from the centre). So where the weld's circle
/// crosses that plane, on the seam's side of the axis, its foot crosses the seam. With the
/// circle `c + U cos t + V sin t` (its frame's centre and the points at `0` and a quarter turn)
/// and the plane's normal `n` through the centre `o`, that is `a cos t + b sin t = -d` with
/// `a = n.U`, `b = n.V` and `d = n.(c - o)`: none, or the two roots `atan2(b, a) +- acos(-d /
/// hypot(a, b))`, equal where the circle grazes the plane. Each is returned in `span`. Which half-plane is the
/// seam's is read at the edge's middle, off the axis; a root on the other half is far from the
/// edge, and the caller's foot on the edge (which proves each crossing) drops it. `None` where
/// the edge's middle lies on the axis (a seam is a meridian, so never).
pub(crate) fn seam_crossings(
    circle: &scx_curve::Circle,
    span: scx_num::extent1d::Extent1d,
    sphere: &scx_surface::Sphere,
    edge_mid: Point3,
) -> Option<Vec<f64>> {
    use scx_num::fmath;
    let f = sphere.frame();
    let (o, z) = (f.origin(), f.z().as_vec());
    let q = edge_mid - o;
    let radial = q - z * q.dot(z);
    let n = z.cross(radial).normalized()?.as_vec();
    let c = circle.frame().origin();
    let u = circle.point(0.0) - c;
    let v = circle.point(0.5 * core::f64::consts::PI) - c;
    let (a, b, d) = (n.dot(u), n.dot(v), n.dot(c - o));
    let h = fmath::hypot(a, b);
    if !h.is_finite() || h <= 0.0 || d.abs() > h {
        return Some(Vec::new());
    }
    let mid = fmath::atan2(b, a);
    let w = fmath::acos((-d / h).clamp(-1.0, 1.0));
    let into = |t: f64| {
        let turns = ((span.min() - t) / core::f64::consts::TAU).ceil();
        t + turns * core::f64::consts::TAU
    };
    Some(vec![into(mid - w), into(mid + w)])
}
