// Written for solidcorex. Apache-2.0.
//! A cone and a cylinder read as one touch along the generator they share, a crescent under
//! the resolution between them and the rest of their section (PF3410, PF3990;
//! [`scx_ssi::analytic::crescent_generator`]). Stage 2 places a rim's touch on the generator
//! ([`rim_touch`]), stage 4 answers the pair with it and keeps the reading
//! ([`FaceFace::crescents`](crate::faceface::FaceFace)), and the build names what the
//! selection leaves out along it ([`spans`]): one reading ([`read`]), over the faces' own
//! extents and at the pair's coincidence ([`pair_accuracy`]), for all three.

use scx_brep::{Edge, Face, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::consts::EPS_REL;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_ssi::analytic::{Contact, SharedGenerator};
use scx_surface::{Contact as HitContact, CurveSurfaceHit, Surface};

use crate::contact::{Touched, pair_accuracy};
use crate::error::BooleanError;
use crate::faceface::FaceFace;
use crate::geom::{Operands, Side};

/// Whether `a` and `b` are a cone and a cylinder, either way round.
pub(crate) fn cone_cylinder(a: &Surface, b: &Surface) -> bool {
    matches!(
        (a, b),
        (Surface::Cone(_), Surface::Cylinder(_)) | (Surface::Cylinder(_), Surface::Cone(_))
    )
}

/// The generator `a`'s face and `b`'s share where the closed form reads them as one touch
/// along it at the coincidence `reach`.
pub(crate) fn read([a, b]: [Face<'_>; 2], reach: f64) -> Option<SharedGenerator> {
    if !cone_cylinder(a.surface(), b.surface()) {
        return None;
    }
    scx_ssi::analytic::crescent_generator(
        (a.surface(), &a.uv_box()?),
        (b.surface(), &b.uv_box()?),
        Length::from_mm(reach),
    )
}

/// Where the circle edge `ed` of `side`, touching the face `other` at `t`, meets the
/// generator one of its own faces shares with `other` ([`read`]). The intersector reads the
/// edge's two crossings with `other`, on the generator and on the rest of the pair's quartic,
/// as one touch between them (the edge lies in the crescent there, within a few 1e-11 of
/// `other`), but the pair's answer, the generator, ends where it meets the edge, so the
/// touch is placed there ([`on_rim`]). `None` for any other edge or pair, and where the edge
/// ends short of the generator: the touch stays where it was found.
///
/// # Errors
///
/// [`pair_accuracy`]'s.
// perf: the pair's accuracy, its class and the rest's spans, once per tangent hit of a circle
// edge of a cone or cylinder on the other.
pub(crate) fn rim_touch(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    ed: Edge<'_>,
    other: Face<'_>,
    (curve, interval, t): (&Curve, Extent1d, f64),
    over: &Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<CurveSurfaceHit>, BooleanError> {
    let Curve::Circle(c) = curve else {
        return Ok(None);
    };
    for fin in ed.fins() {
        let Some(own) = ops.of(side).face(fin.face) else {
            continue;
        };
        if !cone_cylinder(own.surface(), other.surface()) {
            continue;
        }
        // A face stage 2 does not hold is in no pair of stage 4's.
        let (Some(mine), Some(theirs)) = (
            touched.parts(side, own.id()),
            touched.parts(side.other(), other.id()),
        ) else {
            continue;
        };
        let faces = match side {
            Side::A => [(own, mine), (other, theirs)],
            Side::B => [(other, theirs), (own, mine)],
        };
        let [pa, pb] = pair_accuracy(ops, faces, budget, stop)?;
        let reach = ops.coincidence(pa, pb);
        let Some(line) = read(faces.map(|f| f.0), reach) else {
            continue;
        };
        let Some(t) = on_rim(&line, c, interval, t, reach) else {
            continue;
        };
        let point = c.point(t);
        let uv = match other.surface() {
            Surface::Cone(k) => k.invert(point, Some(over)).foot().at,
            Surface::Cylinder(k) => k.invert(point, Some(over)).foot().at,
            _ => continue,
        };
        return Ok(Some(CurveSurfaceHit::Point {
            t,
            uv,
            point,
            contact: HitContact::Tangent,
        }));
    }
    Ok(None)
}

/// The parameter in `interval` where the shared generator `line` meets the circle `c`, for a
/// touch at `t` on the crescent beside it (no farther off the generator than its widest chord,
/// to the coincidence `reach`): the generator's crossing with the circle's plane, on the
/// circle within `reach`, at the turn of its angle that lies inside `interval`, the nearest
/// to `t` of several. Where none does, the end of the interval the generator runs through to
/// the rounding ([`through`], PF3990: a rim whose end vertex lies on the generator). An edge
/// that ends short of the generator, by however little, does not meet it.
pub(crate) fn on_rim(
    line: &SharedGenerator,
    c: &Circle,
    interval: Extent1d,
    t: f64,
    reach: f64,
) -> Option<f64> {
    let w = c.point(t) - line.apex;
    if (w - line.d * w.dot(line.d)).length() > line.wide.mm() + reach {
        return None;
    }
    let f = c.frame();
    let den = line.d.dot(f.z().as_vec());
    if den == 0.0 {
        return None;
    }
    let x = line.apex + line.d * ((f.origin() - line.apex).dot(f.z().as_vec()) / den);
    let w = x - f.origin();
    let angle = fmath::atan2(
        w.dot(f.y().as_vec()) * c.sense().sign(),
        w.dot(f.x().as_vec()),
    );
    let tau = core::f64::consts::TAU;
    let near = angle + ((t - angle) / tau).round() * tau;
    let nearest = |s: &f64, r: &f64| (s - t).abs().total_cmp(&(r - t).abs());
    let s = [near - tau, near, near + tau]
        .into_iter()
        .filter(|s| (interval.min()..=interval.max()).contains(s))
        .min_by(nearest)
        .or_else(|| {
            [interval.min(), interval.max()]
                .into_iter()
                .filter(|&end| through(line, c, end))
                .min_by(nearest)
        })?;
    (c.point(s).distance(x) <= reach).then_some(s)
}

/// Whether the generator `line` runs through the point of the circle `c` at `end` as far as
/// the stored numbers can tell: its crossing `x` with the circle's plane stands off that point
/// along the circle by no more than the rounding of evaluating both. The displacement is read
/// as a length along the tangent there, on the same half of the circle, so no angle and no
/// turn of one is rounded. An end short of the generator by more is short, and so is one
/// where the bound itself passes the numeric zero of its size ([`EPS_REL`]): the generator
/// meets the plane too flat, or its direction is too poorly held, to say.
///
/// The bound, first order steps each taken up to a whole `gamma_n`: with `q = o - apex`,
/// `run = q . z / d . z` and `x = apex + run d`,
/// - `o` as stored `gamma_4 |o|`, `z` as stored `gamma_4`, so `q . z` is held to the apex's
///   and `o`'s and `gamma_10 |q|`, and `d . z` to `d`'s and `gamma_8`;
/// - `run` to those over what is left of `|d . z|`, and its division;
/// - `x` to the apex's, `|run|` times `d`'s, `run`'s, and `gamma_4 (|apex| + |run|)`;
/// - the circle's point to `gamma_4 |o|`, its axes, radius, sine and cosine and their
///   products and sums `gamma_16 r`, and `end` as stored `gamma_4 |end| r`;
/// - their difference and its part along the tangent to `gamma_16` of itself.
fn through(line: &SharedGenerator, c: &Circle, end: f64) -> bool {
    let f = c.frame();
    let (o, z, r) = (f.origin(), f.z().as_vec(), c.radius().mm());
    let size = |p: Point3| p.to_vec().length();
    let q = o - line.apex;
    let den = line.d.dot(z);
    let run = q.dot(z) / den;
    let x = line.apex + line.d * run;
    let e = c.point(end);
    let arm = e - o;
    if (x - o).dot(arm) <= 0.0 {
        return false;
    }
    let off = line.off.mm();
    let err_den = line.turn + gamma(8);
    let left = den.abs() - err_den;
    if left <= 0.0 {
        return false;
    }
    let err_run = (off + gamma(4) * size(o) + gamma(10) * q.length() + run.abs() * err_den) / left
        + gamma(1) * run.abs();
    let err_x = off + run.abs() * line.turn + err_run + gamma(4) * (size(line.apex) + run.abs());
    let err_e = gamma(4) * size(o) + (gamma(16) + gamma(4) * end.abs()) * r;
    let by = x - e;
    let slip = err_x + err_e + gamma(16) * by.length();
    let along = by.dot(z.cross(arm)) / r;
    slip <= EPS_REL * (1.0 + size(o) + r) && along.abs() <= slip
}

/// The stretches of a pair's shared generator its faces touch along beside a crescent wider
/// than the slack.
pub(crate) struct Spans<'a> {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    pub(crate) line: &'a SharedGenerator,
    /// The connected stretches, as runs from the generator's `apex` along `d`, in order.
    pub(crate) runs: Vec<Extent1d>,
}

/// Each pair of `ff.crescents` whose crescent is wider than the slack, with the stretches of
/// its generator the faces touch along: its tangent sections on the generator, and the edges
/// of either operand's two walls lying on the other's along it (a seam on the ruling, where
/// stage 4 reads the edge and keeps no section, PF3990). Pieces that meet or overlap, the two
/// operands' seams lying on one another among them, are one stretch.
///
/// perf: nothing without such a pair; else one pass over the sections and the lying pieces.
pub(crate) fn spans<'a>(ops: Operands<'_>, ff: &'a FaceFace) -> Vec<Spans<'a>> {
    let wide = |line: &SharedGenerator| line.wide.mm() > 0.0;
    ff.crescents
        .iter()
        .filter(|(_, (line, _))| wide(line))
        .filter_map(|(&faces, (line, reach))| {
            let mut runs: Vec<[f64; 2]> = ff
                .sections
                .iter()
                .filter(|s| s.faces == faces && s.contact == Contact::Tangent)
                .filter_map(|s| along(line, &s.curve, s.t, *reach))
                .collect();
            for l in &ff.lying {
                let Some(ed) = ops.of(l.side).edge(l.edge) else {
                    continue;
                };
                let [mine, theirs] = match l.side {
                    Side::A => faces,
                    Side::B => [faces[1], faces[0]],
                };
                if l.face != theirs || !ed.fins().any(|f| f.face == mine) {
                    continue;
                }
                if let scx_brep::EdgeShape::Curve { curve, .. } = ed.shape() {
                    runs.extend(along(line, curve, l.t, *reach));
                }
            }
            let runs = joined(runs, *reach);
            (!runs.is_empty()).then_some(Spans { faces, line, runs })
        })
        .collect()
}

/// The connected stretches of `runs`, in order: pieces no more than `reach` apart are one.
pub(crate) fn joined(mut runs: Vec<[f64; 2]>, reach: f64) -> Vec<Extent1d> {
    runs.sort_by(|p, q| p[0].total_cmp(&q[0]));
    let mut out: Vec<[f64; 2]> = Vec::with_capacity(runs.len());
    for [lo, hi] in runs {
        match out.last_mut() {
            Some(last) if lo <= last[1] + reach => last[1] = last[1].max(hi),
            _ => out.push([lo, hi]),
        }
    }
    out.into_iter()
        .filter_map(|[lo, hi]| Extent1d::new(lo, hi))
        .collect()
}

/// The stretch of the generator `line` the straight `curve` runs along over `t`, both its ends
/// within `reach` of it.
pub(crate) fn along(
    line: &SharedGenerator,
    curve: &Curve,
    t: Extent1d,
    reach: f64,
) -> Option<[f64; 2]> {
    if !matches!(curve, Curve::Line(_)) {
        return None;
    }
    let mut runs = [0.0; 2];
    for (run, t) in runs.iter_mut().zip([t.min(), t.max()]) {
        let w = curve.point(t) - line.apex;
        *run = w.dot(line.d);
        if (w - line.d * *run).length() > reach {
            return None;
        }
    }
    let [p, q] = runs;
    Some([p.min(q), p.max(q)])
}
