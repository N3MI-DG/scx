// Written for solidcorex. Apache-2.0.
//! Whether one extension parameter past a side is one distance all along it
//! ([`distance_is_uniform`]; the pin's `Surface::distance_is_uniform`,
//! `surface/extend/uniform.rs`).
//!
//! [`super::extend_by_distance`] solves one parameter so that the length across the side at its
//! middle is the distance. The new edge is that distance from the old one all along, across the
//! surface, exactly when the rows across the side are one row moved and are the surface's
//! shortest paths from the side, square to it. Where they are not, the caller grows its trim by
//! the side's geodesic offset instead: this only picks the shorter way to the same answer.
//!
//! Against the pin: a sphere, torus or cone is itself under every continuation here, so its
//! generators are uniform in all of them (the pin's Natural only, its mirrors being of
//! stretched rows); a revolution's or extrusion's exact form is also read as a B-spline's is, so a
//! right cylinder revolved is uniform round its axis too.

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{Boundary, NurbsSurface, ParamAxis, SideRows, square_to};

use super::{ContinueAs, form_box, run_on};
use crate::procedural::{Definition, Revolution};
use crate::{Result, Surface};

/// Whether `distance`, as [`super::extend_by_distance`] meets it at the middle of `side` of the
/// face box `dom`, is met all along it, continued as `how` says (module docs):
///
/// - a plane or cylinder: every side; a cone, sphere or torus: along its generators (the `v`
///   sides), not round its axis, whose parallels differ in radius;
/// - a B-spline: where the rows across the side are translates of one another, square to the
///   direction they are moved in, proved exactly on the net
///   ([`SideRows::is_square_translates`]);
/// - an extrusion: every side where its generator's own net is square to the extrusion, proved
///   exactly, or where its exact form is uniform as a B-spline;
/// - a revolution: along its generator, Natural, where the stretch it is run on by keeps to a
///   meridian so nearly that the distance is met to what it is solved to ([`super::ACROSS_STOP`]);
///   else where its exact form is uniform as a B-spline;
/// - an offset: where its base is, which it is extended by (the pin says no, and measures it at
///   the middle where its trim does not build);
/// - any other kind: no.
///
/// It errs only towards "no".
///
/// # Errors
///
/// Those of a revolution's or extrusion's exact form.
pub fn distance_is_uniform(
    surface: &Surface,
    dom: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
) -> Result<bool> {
    let along_generator = matches!(side, Boundary::VMin | Boundary::VMax);
    let rows = |n: &NurbsSurface<3>| SideRows::of(n, side).is_ok_and(|r| r.is_square_translates());
    Ok(match surface {
        Surface::Plane(_) | Surface::Cylinder(_) => true,
        Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => along_generator,
        Surface::Nurbs(n) => rows(n),
        Surface::Procedural(p) => match p.definition() {
            Definition::Extrusion(e) => {
                e.generator_nurbs()
                    .is_some_and(|c| square_to(c.points(), e.along().to_array()))
                    || rows(&p.to_nurbs(&form_box(p.domain(), dom))?)
            }
            Definition::Revolution(r) => {
                (along_generator
                    && how == ContinueAs::Natural
                    && on_meridian(r, dom, side, distance))
                    || rows(&p.to_nurbs(&form_box(p.domain(), dom))?)
            }
            // Rows moved along a line or turned round an axis, square to it, stay so moved a
            // distance along the normal, which lies in their own planes.
            Definition::Offset(o) => distance_is_uniform(o.base(), dom, side, distance, how)?,
            _ => false,
        },
    })
}

/// Whether revolution `r`'s generator, run on by `distance` past `side` of the box `dom`, keeps
/// to a meridian: whether the new parallel is `distance` from the old one across the surface, to
/// [`super::ACROSS_STOP`] of it.
///
/// The turned copies of the generator all run `distance` from the old parallel to the new; the
/// way between them is a meridian's, shorter by what the generator turns round the axis. Take the
/// half-plane of the axis through the generator's point on the old parallel, `x` the distance out
/// in it and `y` the distance off it. The generator moves round the axis at `|x y' - y x'| / r`,
/// `r >= x` its own distance out, which is at most `|y'| + |y| / x` times its speed. Over the
/// stretch run on that comes to at most `V + Y distance / X`: `V` the way `y` goes in all, `Y` its
/// largest value and `X` the least `x`, each read on the stretch's control points (positive
/// weights: a coordinate goes no further than its control points' do). So a small parallel's own
/// direction is what the lean is measured by, not a plane chosen for the whole generator.
///
/// The generator is put in the coordinates out, off and along the axis before it is run on and
/// cut ([`Revolution::generator_in`]), so what it leans is not lost beside where it stands, and
/// what rounding can still hide of each is charged ([`hidden`]): an answer it hides, or a stretch
/// that comes to the axis, is no.
fn on_meridian(r: &Revolution, dom: Extent2d, side: Boundary, distance: f64) -> bool {
    let high = side == Boundary::VMax;
    let v = dom.y_interval();
    let from = if high { v.max() } else { v.min() };
    // any direction square to the axis serves the proof: the one through the rim is the closest
    let axis = r.axis().as_vec();
    let world = [Vec3::X, Vec3::Y, Vec3::Z];
    let Some((plain, _)) = r.generator_in(world, world) else {
        return false;
    };
    let Ok(rim) = plain.point(from, Approach::Above) else {
        return false;
    };
    let Some(out) = r.radial(Vec3::from_array(rim)).normalized() else {
        return false;
    };
    let out = out.as_vec();
    let across = r.axis().cross(out);
    // each coordinate of a cross product or a projection by the products it is a sum of
    let (a, o) = (axis.to_array().map(f64::abs), out.to_array().map(f64::abs));
    let round = Vec3::new(
        a[1] * o[2] + a[2] * o[1],
        a[2] * o[0] + a[0] * o[2],
        a[0] * o[1] + a[1] * o[0],
    );
    let whole = Vec3::new(1.0, 1.0, 1.0);
    let Some((c, size)) = r.generator_in([out, across, axis], [whole, round, whole]) else {
        return false;
    };
    // at least the distance: a longer stretch can only turn more, and to a hundredth is read
    // where the coordinates' rounding would hide a finer place
    let ask = [1.01 * distance, 0.01 * distance];
    // a generator that cannot be run on so far is not grown so either: the longer way says why
    let Ok(run) = run_on(&c, ParamAxis::V, v, high, v.length(), ask) else {
        return false;
    };
    let Some(Ok(piece)) = Extent1d::new(from.min(run.param), from.max(run.param))
        .map(|stretch| run.longer.trimmed(stretch))
    else {
        return false;
    };
    let Some(slack) = hidden(&c, &run.longer, &piece, size) else {
        return false;
    };
    // a stretch whose points round together shows no lean, and is not the distance
    let read: f64 = piece
        .points()
        .iter()
        .zip(piece.points().iter().skip(1))
        .map(|(&a, &b)| Point3::from_array(b).distance(Point3::from_array(a)))
        .sum();
    if read < distance {
        return false;
    }
    let goes: f64 = piece
        .points()
        .iter()
        .zip(piece.points().iter().skip(1))
        .map(|(a, b)| (b[1] - a[1]).abs() + 2.0 * slack[1])
        .sum();
    let most = piece
        .points()
        .iter()
        .fold(0.0_f64, |m, p| m.max(p[1].abs()))
        + slack[1];
    let least = piece
        .points()
        .iter()
        .fold(f64::INFINITY, |m, p| m.min(p[0]))
        - slack[0];
    least > 0.0 && goes * least + most * distance <= super::ACROSS_STOP * distance * least
}

/// How far rounding can have moved each coordinate of the control points of `piece`, cut from
/// `longer`, `c` run on: `size` bounds what `c`'s control points were formed from. Each step is a
/// weighted mean of the last one's points in one coordinate (a coordinate that is 0 throughout
/// stays 0), taken past the end of a span at most as far as the longer curve's last span is long
/// beside `c`'s, and divided by a weight. `None` where a weight is not positive.
fn hidden(
    c: &NurbsCurve<3>,
    longer: &NurbsCurve<3>,
    piece: &NurbsCurve<3>,
    size: [f64; 3],
) -> Option<[f64; 3]> {
    let weights = || {
        [c, longer, piece]
            .into_iter()
            .filter_map(NurbsCurve::weights)
    };
    let (light, heavy) = weights()
        .flatten()
        .fold((1.0_f64, 1.0_f64), |(l, h), &w| (l.min(w), h.max(w)));
    if !(light > 0.0 && heavy.is_finite()) {
        return None;
    }
    let shortest = |n: &NurbsCurve<3>| {
        n.knots()
            .iter()
            .zip(n.knots().iter().skip(1))
            .map(|(a, b)| b - a)
            .filter(|&w| w > 0.0)
            .fold(f64::INFINITY, f64::min)
    };
    let (was, now) = (c.domain(), longer.domain());
    let past = (was.min() - now.min()).max(now.max() - was.max()).max(0.0);
    let degree = c.degree() as f64;
    let grows = fmath::powf(1.0 + 2.0 * past / shortest(c), degree) * heavy / light;
    let units = 16.0 * (degree + 1.0) * f64::EPSILON * grows;
    let mut most = size;
    for p in longer.points().iter().chain(piece.points()) {
        for (m, x) in most.iter_mut().zip(p) {
            *m = m.max(x.abs());
        }
    }
    Some(most.map(|m| m * units))
}
