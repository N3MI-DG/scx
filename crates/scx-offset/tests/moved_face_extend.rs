// Written for solidcorex. Apache-2.0.
//! A face moved onto a surface the move extends past the end of the surface it was offset
//! from (the pin's #34216, solidcore#34110): the outer wall of a solid revolved from a
//! parabola arc, moved in, reaches the two planes either end only along the offset's
//! extension past the arc's ends, and the move builds there (the pin refused it as having
//! moved no face before #34216). Moved out, the offset is trimmed inside the arc by the same
//! planes. Both against the volume of the exact offset meridian's solid of revolution.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Turn, Wall};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_planar::{Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The region `(2,0)-(4,2)-(2,4)` (a parabola arc, its control points), then lines through
/// `(1,4)` and `(1,0)` back, revolved a full turn about `y`: the arc's wall and its face.
fn body() -> (Brep, FaceId) {
    let segs = vec![
        Segment::conic(p(2.0, 0.0), p(4.0, 2.0), p(2.0, 4.0), 1.0).unwrap(),
        Segment::line(p(2.0, 4.0), p(1.0, 4.0)),
        Segment::line(p(1.0, 4.0), p(1.0, 0.0)),
        Segment::line(p(1.0, 0.0), p(2.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let axis = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let made =
        scx_make::revolve(&region, &axis, Turn::Full, &mut PlainCx::new().cx(&doc())).unwrap();
    let Wall::Face(wall) = made.faces.walls[0][0] else {
        panic!("the arc's wall is one face: {:?}", made.faces.walls[0][0]);
    };
    (made.body, wall)
}

/// The volume of the body with the arc's wall moved out by `d` (in for `d < 0`): the arc
/// `x(t) = 2 + 4t(1 - t)`, `y(t) = 4t` has the offset meridian
/// `X = x + d / s`, `Y = y + d (2t - 1) / s`, `s = sqrt(1 + (2t - 1)^2)`, and the solid is
/// `pi * integral (X^2 - 1) dY` between `y = 0` and `y = 4`. Moved out, the offset meridian
/// crosses both planes inside `[0, 1]`; moved in, it stops short of them, and the face's
/// surface goes on as itself: the offset of the same parabola continued past `t = 0` and
/// `t = 1` to the planes (scx's Natural continuation, `crate::margin`, "Where offsets
/// part": an unmoved neighbour parts nothing). Either way the parameter range runs between
/// the two roots of `Y(t) = 0` and `Y(t) = 4`.
fn exact_volume(d: f64) -> f64 {
    let eval = |t: f64| -> (f64, f64, f64) {
        let u = 2.0 * t - 1.0;
        let s = (1.0 + u * u).sqrt();
        let x = 2.0 + 4.0 * t * (1.0 - t) + d / s;
        let y = 4.0 * t + d * u / s;
        let dy = 4.0 + 2.0 * d / (s * s * s);
        (x, y, dy)
    };
    let simpson = |a: f64, b: f64, n: u32| -> f64 {
        let h = (b - a) / f64::from(n);
        let mut sum = 0.0;
        for i in 0..=n {
            let (x, _, dy) = eval(a + f64::from(i) * h);
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            sum += w * (x * x - 1.0) * dy;
        }
        PI * sum * h / 3.0
    };
    let solve_y = |target: f64, mut t: f64| -> f64 {
        for _ in 0..40 {
            let (_, y, dy) = eval(t);
            t -= (y - target) / dy;
        }
        t
    };
    let (a, b) = (solve_y(0.0, 0.0), solve_y(4.0, 1.0));
    let (s1, s2) = (simpson(a, b, 500), simpson(a, b, 1000));
    assert!((s1 - s2).abs() < 1e-8, "oracle: {s1} vs {s2}");
    s2
}

#[test]
fn the_revolved_arc_has_its_closed_form_volume() {
    let (b, _) = body();
    let got = vol(&b);
    let want = 24.8 * PI;
    assert!((got - want).abs() < 1e-6, "{got} vs {want}");
}

/// solidcore#34110: the arc's wall moved in by 0.25 is continued past both its ends to meet
/// the planes `y = 0` and `y = 4` (59.769971152), and moved out by 0.25 is trimmed by them
/// (97.737589613); each one Full-clean solid of the exact offset's volume. The pin builds
/// the same move out (97.737589012) and continues the move in Ruled, along the offset's end
/// tangents (two cone frusta, 59.780173447, `bug:offset-face-continued-ruled-past-unmoved-neighbour`).
#[test]
fn a_revolved_arcs_wall_moved_either_way_meets_the_planes_at_its_ends() {
    for d in [-0.25_f64, 0.25] {
        let (b, wall) = body();
        let done = with_cx(|cx| offset_faces(&b, &[(wall, Length::from_mm(d))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        let r = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
        assert!(
            r.is_clean() && r.class == Class::Solid && r.undecided.is_empty(),
            "d {d}: {r:?}"
        );
        assert_eq!(done.body.lumps().count(), 1, "d {d}");
        let (got, want) = (vol(&done.body), exact_volume(d));
        assert!(
            (got - want).abs() < 1e-4,
            "d {d}: volume {got:.9} vs exact {want:.9} ({:.3e})",
            (got - want).abs()
        );
    }
}
