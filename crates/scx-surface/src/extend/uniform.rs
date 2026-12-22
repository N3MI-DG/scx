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

use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{Boundary, NurbsSurface, SideRows, square_to};

use super::{ContinueAs, form_box};
use crate::procedural::{Definition, Revolution};
use crate::{Result, Surface};

/// How far a generator's control points may lie off a meridian plane, over the generator's own
/// size (the pin's `ANALYTIC_TOL_SCALE * EFF_ZERO`, which it takes of `1 + size` with the size read
/// from the origin: far out that lets a ruling skew to the axis by).
const PLANAR: f64 = 1e-10;

/// The most a leg of the generator's control polygon may lean out of the meridian plane, as a
/// sine: a step along a line leaning by `t` moves the edge short by `t^2 / 2` of it, here below a
/// rounding.
const LEAN: f64 = 1e-8;

/// Whether the distance [`super::extend_by_distance`] meets at the middle of `side` of the face
/// box `dom` is met all along it, continued as `how` says (module docs):
///
/// - a plane or cylinder: every side; a cone, sphere or torus: along its generators (the `v`
///   sides), not round its axis, whose parallels differ in radius;
/// - a B-spline: where the rows across the side are translates of one another, square to the
///   direction they are moved in, proved exactly on the net
///   ([`SideRows::is_square_translates`]);
/// - an extrusion: every side where its generator's own net is square to the extrusion, proved
///   exactly, or where its exact form is uniform as a B-spline;
/// - a revolution: along its generator, Natural, where that lies on a meridian plane; else
///   where its exact form is uniform as a B-spline;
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
                (along_generator && how == ContinueAs::Natural && on_meridian(r))
                    || rows(&p.to_nurbs(&form_box(p.domain(), dom))?)
            }
            // Rows moved along a line or turned round an axis, square to it, stay so moved a
            // distance along the normal, which lies in their own planes.
            Definition::Offset(o) => distance_is_uniform(o.base(), dom, side, how)?,
            _ => false,
        },
    })
}

/// Whether revolution `r`'s generator lies on a half-plane of its axis, so its turned copies
/// are the surface's meridians, square to the parallels. Read from the axis and over the
/// generator's own size, so where the two stand together changes nothing but the rounding of
/// their coordinates; where that is not small beside the generator the answer is no.
fn on_meridian(r: &Revolution) -> bool {
    let Some(c) = r.generator_nurbs() else {
        return false;
    };
    let points: Vec<Point3> = c.points().iter().map(|&p| Point3::from_array(p)).collect();
    let Some(&first) = points.first() else {
        return false;
    };
    let size = points.iter().fold(0.0_f64, |m, p| m.max(p.distance(first)));
    let Some(out) = r.half_plane(&c, PLANAR * size) else {
        return false;
    };
    let across = r.axis().cross(out);
    points
        .iter()
        .zip(points.iter().skip(1))
        .all(|(&p, &q)| (q - p).dot(across).abs() <= LEAN * p.distance(q))
}
