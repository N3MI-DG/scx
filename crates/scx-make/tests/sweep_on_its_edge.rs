// Written for solidcorex. Apache-2.0.
//! A closed profile turned about one of its own edges (PF1530, pin #24082
//! `hole_touches_the_floor_of_a_swept_groove`): a half disc runs along a line, then a quarter
//! arc whose axis is the half disc's diameter. The diameter lies on the axis and sweeps
//! nothing; the half circle's ends turn in place there, and its wall is a quarter sphere.
//! A profile that crosses the axis builds too: the bend cut names each piece of the arc past
//! the axis (PF4794, the pin's `halves_across`).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Path, PathFrame, Piece, Shape, Wall, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

const PLAIN: PathFrame = PathFrame::Shaped(Shape::PLAIN);

fn doc() -> Document {
    Document::default()
}

/// The half disc's radius, the arc's radius and the straight run's length.
const R: f64 = 4.0;
const RUN: f64 = 6.0;

/// The pin's path in the profile's frame: `RUN` along `+z` from the origin, then a quarter
/// turn of radius `R` about the line `y = R, z = RUN` (along `-x`), towards `+y`.
fn path() -> Path {
    let pieces = [
        Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, RUN),
        },
        Piece::Arc {
            centre: Point3::new(0.0, R, RUN),
            axis: UnitVec3::checked(Vec3::new(-1.0, 0.0, 0.0)).unwrap(),
            start: Point3::new(0.0, 0.0, RUN),
            angle: FRAC_PI_2,
        },
    ];
    Path::new(&pieces, doc().resolution()).unwrap()
}

/// The frame at the path's start: along `+z`, profile x along `+x`, y along `+y`.
fn frame() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

/// The lower half of the disc of radius `R` about `(0, top)`, its bottom point at
/// `(0, top - R)`, closed on its diameter `y = top`.
fn half_disc(top: f64) -> Region {
    let (a, b) = (Point2::new(R, top), Point2::new(-R, top));
    Region::new(
        vec![
            Segment::Arc {
                centre: Point2::new(0.0, top),
                start: b,
                end: a,
                sense: Sense::Forward,
            },
            Segment::line(a, b),
        ],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

fn measured(b: &Brep) -> (f64, f64) {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (m.volume, m.area)
}

/// `scx_check` at import scope: a clean solid.
fn checked(b: &Brep) {
    let d = doc();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&d);
    let report = scx_check::check(b, cx, scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
}

/// The pin's groove (#24082), one half disc: on the straight run a half cylinder,
/// `pi R^2 RUN / 2`; on the quarter turn the half disc spins 90 degrees about its diameter,
/// a quarter ball, `pi R^3 / 3`. The area: the half cylinder's curved wall `pi R RUN` and flat
/// wall `2 R RUN`, the quarter sphere `pi R^2`, and two half-disc caps `pi R^2 / 2` each.
/// The diameter sweeps no face on the turn.
#[test]
fn a_half_disc_turned_about_its_diameter_ends_in_a_quarter_ball() {
    let made = sweep(
        &half_disc(R),
        &frame(),
        &path(),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let (volume, area) = measured(&made.body);
    let want = PI * R * R * RUN / 2.0 + PI * R * R * R / 3.0;
    assert!(
        (volume - want).abs() <= 1e-9 * want,
        "volume {volume} vs {want}"
    );
    let want = PI * R * RUN + 2.0 * R * RUN + PI * R * R + PI * R * R;
    assert!((area - want).abs() <= 1e-9 * want, "area {area} vs {want}");
    checked(&made.body);
    // the arc piece's walls: the half circle's quarter sphere, the diameter on the axis
    let walls = &made.faces.walls[1][0];
    let Wall::Face(ball) = walls[0] else {
        panic!("{:?}", walls[0]);
    };
    let surface = made.body.face(ball).unwrap().surface();
    assert!(matches!(surface, Surface::Sphere(_)), "{surface:?}");
    assert!(matches!(walls[1], Wall::OnAxis), "{:?}", walls[1]);
}

/// The half disc lifted past the axis by a tenth: its diameter and the arc's two tips lie past
/// the arc's axis. The pin builds it (12 faces); so does scx, the arc's wall the pin's three
/// pieces (the near part and each tip).
#[test]
fn a_half_disc_past_the_axis_names_both_tips_of_its_arc() {
    let lift: f64 = 0.1;
    let made = sweep(
        &half_disc(R + lift),
        &frame(),
        &path(),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    checked(&made.body);
    assert_eq!(made.body.faces().count(), 12);
    let Wall::Pieces(pieces) = &made.faces.walls[1][0][0] else {
        panic!("{:?}", made.faces.walls[1][0]);
    };
    assert_eq!(pieces.len(), 3, "{pieces:?}");
    // At `x` the profile is `y` in `[R + lift - s, R + lift]`, `s = sqrt(R^2 - x^2)`: `u = y - R`
    // from `a = lift - s` to `lift`. The run sweeps `RUN s`. While `a < 0` the near part
    // turns a quarter disc `pi a^2 / 4` and the far part turns back inside the run. Past
    // `|x| = x0` (`s < lift`) all of it is past the axis: the quarter annulus from `a` to `lift`
    // pokes out of the run where `r cos(theta) < a`.
    let x0 = (R * R - lift * lift).sqrt();
    let run = RUN * PI * R * R / 2.0;
    let near = PI / 4.0
        * ((2.0 * R * R * x0 - 2.0 * x0 * x0 * x0 / 3.0)
            - 2.0 * lift * (x0 * lift + R * R * scx_num::fmath::asin(x0 / R))
            + lift * lift * 2.0 * x0);
    let out = |x: f64| {
        let c = lift - (R * R - x * x).max(0.0).sqrt();
        let th = scx_num::fmath::acos((c / lift).min(1.0));
        let rim = (lift * lift - c * c).max(0.0);
        c * rim.sqrt() / 2.0 - c * c * th / 2.0 + rim * (FRAC_PI_2 - th) / 2.0
    };
    // `x = R - t^2` takes the square root off the end
    let t1 = (R - x0).sqrt();
    let n = 20_000;
    let h = t1 / f64::from(n);
    let g = |t: f64| out(R - t * t) * 2.0 * t;
    let inner: f64 = (1..n)
        .map(|i| f64::from(if i % 2 == 1 { 4 } else { 2 }) * g(f64::from(i) * h))
        .sum();
    let tips = 2.0 * (g(0.0) + g(t1) + inner) * h / 3.0;
    let want = run + near + tips;
    let (volume, _) = measured(&made.body);
    assert!(
        (volume - want).abs() <= 1e-9 * want,
        "volume {volume} vs {want}"
    );
}
