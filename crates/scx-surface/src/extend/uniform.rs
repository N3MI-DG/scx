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
use scx_num::vector3d::{Point3, Vec3};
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
/// direction is what the lean is measured by, not a plane chosen for the whole generator. An
/// answer the coordinates' rounding hides, or a stretch that comes to the axis, is no.
fn on_meridian(r: &Revolution, dom: Extent2d, side: Boundary, distance: f64) -> bool {
    let Some(c) = r.generator_nurbs() else {
        return false;
    };
    let high = side == Boundary::VMax;
    let v = dom.y_interval();
    // at least the distance: a longer stretch can only turn more, and to a hundredth is read
    // where the coordinates' rounding would hide a finer place
    let ask = [1.01 * distance, 0.01 * distance];
    // a generator that cannot be run on so far is not grown so either: the longer way says why
    let Ok(run) = run_on(&c, ParamAxis::V, v, high, v.length(), ask) else {
        return false;
    };
    let from = if high { v.max() } else { v.min() };
    let Some(Ok(piece)) = Extent1d::new(from.min(run.param), from.max(run.param))
        .map(|stretch| run.longer.trimmed(stretch))
    else {
        return false;
    };
    if piece
        .weights()
        .is_some_and(|w| w.iter().any(|&x| x.is_nan() || x <= 0.0))
    {
        return false;
    }
    let radial: Vec<Vec3> = piece
        .points()
        .iter()
        .map(|&p| r.radial(Point3::from_array(p) - r.origin()))
        .collect();
    // a stretch whose points round together shows no lean, and is not the distance
    let read: f64 = piece
        .points()
        .iter()
        .zip(piece.points().iter().skip(1))
        .map(|(&a, &b)| (Point3::from_array(b) - Point3::from_array(a)).length())
        .sum();
    if read < distance {
        return false;
    }
    let rim = if high { radial.first() } else { radial.last() };
    let Some(out) = rim.and_then(|q| q.normalized()) else {
        return false;
    };
    let out = out.as_vec();
    let across = r.axis().cross(out);
    let off: Vec<f64> = radial.iter().map(|q| q.dot(across)).collect();
    let goes: f64 = off
        .iter()
        .zip(off.iter().skip(1))
        .map(|(a, b)| (b - a).abs())
        .sum();
    let most = off.iter().fold(0.0_f64, |m, y| m.max(y.abs()));
    let least = radial.iter().fold(f64::INFINITY, |m, q| m.min(q.dot(out)));
    least > 0.0 && goes * least + most * distance <= super::ACROSS_STOP * distance * least
}
