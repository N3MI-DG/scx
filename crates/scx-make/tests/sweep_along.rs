// Written for solidcorex. Apache-2.0.
//! `sweep` by laws along a smooth path (task CO31): the walls on the procedural path sweep,
//! judged against closed forms. A section whose centroid stays on the path sweeps the
//! integral of its area along the path (Pappus, the section square to the path): a square
//! tube narrowing round a quarter bend, a frustum, and a twisted square prism (its every
//! section the same square, Cavalieri). Each body is checked for structure (two fins of
//! opposite senses on every edge, the fronts outside) and by the BR8 oracle, and each
//! refusal by its typed error.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, FaceSide};
use scx_make::{LawFault, MakeError, Orientation, Path, PathFrame, Piece, Refusal, Shape, sweep};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn path(pieces: &[Piece]) -> Path {
    Path::new(pieces, doc().resolution()).unwrap()
}

fn shaped(twist: f64, end_scale: f64) -> PathFrame {
    PathFrame::Shaped(Shape {
        twist,
        end_scale,
        ..Shape::PLAIN
    })
}

fn square(h: f64) -> Vec<Segment> {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let c = [q(-h, -h), q(h, -h), q(h, h), q(-h, h)];
    (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

/// The quarter turn of radius 30 about z from `(30, 0, 0)`.
fn bend() -> Path {
    path(&[Piece::Arc {
        centre: p(0.0, 0.0, 0.0),
        axis: UnitVec3::Z,
        start: p(30.0, 0.0, 0.0),
        angle: FRAC_PI_2,
    }])
}

fn bend_start() -> Frame {
    Frame::new(p(30.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap()
}

fn up(len: f64) -> Path {
    path(&[Piece::Line {
        from: p(0.0, 0.0, 0.0),
        to: p(0.0, 0.0, len),
    }])
}

fn base() -> Frame {
    Frame::new(p(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap()
}

/// Every edge between two faces in opposite senses, every face's front outside and back
/// in the solid, two shells (the solid's and the void's around it), the BR8 oracle silent.
fn assert_closed(b: &Brep) {
    assert_eq!(b.shells().len(), 2);
    for e in b.edges() {
        let f: Vec<_> = e.fins().collect();
        assert_eq!(f.len(), 2, "{:?}", e.id());
        assert_ne!(f[0].sense, f[1].sense, "{:?}", e.id());
    }
    for face in b.faces() {
        assert!(!face.shell(FaceSide::Front).region().is_solid());
        assert!(face.shell(FaceSide::Back).region().is_solid());
    }
    // Within the resolution's approximation: a straight twisted sweep is a screw (PF1756),
    // whose vertex paths are its net's rows, within `approx` of the walls' definition.
    let tol = Tolerance::default();
    let bad = violations(&b.edit(), tol);
    assert!(bad.is_empty(), "{bad:?}");
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// Within `1e-7` of `want` relatively: the walls' nets are within the resolution's
/// approximation tolerance (`5e-6` mm) of the law, a relative `1e-7` of these bodies.
fn assert_near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs(),
        "{what}: {got} vs {want}"
    );
}

fn procedural_faces(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .count()
}

/// The square of half-width 9 with a hole of half-width 7, round a quarter bend of radius
/// 30, scaled to 6/9 by the end (the hole with it): the section's half-width is
/// `h = 9 - 6 theta / pi` and its area `4 h^2 (1 - 49 / 81) = 128 h^2 / 81`, its centroid on
/// the path, so the volume is `30 * 128 / 81 * int_0^{pi/2} h^2 d theta`, the integral
/// `(pi / 6) (9^3 - 6^3) / 3 = 28.5 pi`: `109440 pi / 81`.
#[test]
fn a_square_tube_scaled_round_a_bend_has_its_closed_form_volume() {
    let r = region(square(9.0), vec![square(7.0)]);
    let made = sweep(
        &r,
        &bend_start(),
        &bend(),
        &shaped(0.0, 6.0 / 9.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let b = &made.body;
    assert_closed(b);
    assert_eq!(b.faces().len(), 10);
    assert_eq!(procedural_faces(b), 8);
    assert_eq!(made.faces.walls.len(), 1);
    assert_eq!(made.faces.walls[0].len(), 2);
    assert!(made.faces.start.len() == 1 && made.faces.end.len() == 1);
    assert_near(measure(b).volume, 109_440.0 * PI / 81.0, "volume");
}

/// A circle of radius 3 along 20 mm, scaled to a half by the end: the frustum, its volume
/// `pi L (r0^2 + r0 r1 + r1^2) / 3` and its area the cone's band `pi (r0 + r1) s`, `s` the
/// slant, and the two disks.
#[test]
fn a_scaled_circle_along_a_line_is_the_frustum() {
    let r = region(
        vec![Segment::circle(Point2::new(0.0, 0.0), 3.0, Sense::Forward)],
        Vec::new(),
    );
    let made = sweep(
        &r,
        &base(),
        &up(20.0),
        &shaped(0.0, 0.5),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let b = &made.body;
    assert_closed(b);
    assert_eq!(b.faces().len(), 3);
    let (r0, r1, l) = (3.0_f64, 1.5_f64, 20.0_f64);
    let m = measure(b);
    assert_near(
        m.volume,
        PI * l * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0,
        "volume",
    );
    let slant = (l * l + (r0 - r1) * (r0 - r1)).sqrt();
    assert_near(
        m.area,
        PI * (r0 + r1) * slant + PI * (r0 * r0 + r1 * r1),
        "area",
    );
}

/// A square turned a quarter turn along 40 mm: every section is the same square, so the
/// volume is the prism's, `100 * 40`.
#[test]
fn a_twisted_square_has_the_prism_volume() {
    let r = region(square(5.0), Vec::new());
    let made = sweep(
        &r,
        &base(),
        &up(40.0),
        &shaped(FRAC_PI_2, 1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_closed(&made.body);
    assert_eq!(procedural_faces(&made.body), 4);
    assert_near(measure(&made.body).volume, 4000.0, "volume");
}

/// The twisted square at each accuracy: its walls' net rows stand off the walls by the nets'
/// bound (within the document's net goal, row PF3083), and its uses record that, so the
/// volume's stated error holds the closure's tube at every accuracy asked (SD252): it still
/// covers the prism's 4000, and never falls below the tube.
#[test]
fn a_twisted_square_s_error_covers_the_prism_at_each_accuracy() {
    let r = region(square(5.0), Vec::new());
    let made = sweep(
        &r,
        &base(),
        &up(40.0),
        &shaped(FRAC_PI_2, 1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let want = 4000.0;
    for acc in [1e-6, 1e-9] {
        let m = mass(
            &made.body,
            &MassSpec::new(RelAccuracy::new(acc).unwrap()),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let miss = (m.volume - want).abs();
        assert!(miss <= acc * want, "{acc:e}: {} against {want}", m.volume);
        assert!(
            miss <= m.error.volume.max(1e-13 * want),
            "{acc:e}: miss {miss:e} not covered by the error {:e}",
            m.error.volume
        );
        assert!(m.error.volume >= 1e-8, "{acc:e}: the tube is in the error");
    }
}

#[test]
fn a_profile_reaching_the_axis_is_refused_by_name() {
    // (a helix piece is skinned: `sweep_skin.rs`)
    // a square of half-width 9 grown to 4 times reaches past the bend's axis
    let r = region(square(9.0), Vec::new());
    let e = sweep(
        &r,
        &bend_start(),
        &bend(),
        &shaped(0.0, 4.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert!(
        matches!(e, MakeError::Refused(Refusal::TightArc { piece: 0, .. })),
        "{e:?}"
    );
}

/// Any curve as a section (PF1045): an ellipse of semi-axes 4 and 3 (two halves), and a
/// region of a line and a cubic, each twisted a quarter turn up a line 40 long: every
/// section the same shape (Cavalieri), so the volume is its area times 40 (the cubic's area
/// by Green, `-int y dx` round it). With the ellipse scaled to
/// 1/2 by the end, its area goes as `(1 - t / 2)^2`: `40 pi 12 (1 - 1/2 + 1/12)`.
#[test]
fn any_curve_sweeps_as_a_section() {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let half = |a: Point2, b: Point2| {
        Segment::ellipse(
            q(0.0, 0.0),
            scx_num::vector2d::Vec2::new(4.0, 0.0),
            0.75,
            [a, b],
            Sense::Forward,
        )
    };
    let ellipse = vec![
        half(q(4.0, 0.0), q(-4.0, 0.0)),
        half(q(-4.0, 0.0), q(4.0, 0.0)),
    ];
    let (a, c1, c2, b) = (q(3.0, -1.0), q(2.0, 4.0), q(-2.0, 4.0), q(-3.0, -1.0));
    let lens = vec![Segment::line(b, a), Segment::cubic(a, c1, c2, b)];
    // -int y dx along the cubic from a to b; the line along y = -1, from b to a, adds 6.
    let cubic_area = {
        // Simpson's rule on 2000 cells: the integrand is a quintic, far inside its error.
        let f = |t: f64| {
            let m = 1.0 - t;
            let y =
                m * m * m * a.y + 3.0 * m * m * t * c1.y + 3.0 * m * t * t * c2.y + t * t * t * b.y;
            let dx =
                3.0 * (m * m * (c1.x - a.x) + 2.0 * m * t * (c2.x - c1.x) + t * t * (b.x - c2.x));
            -y * dx
        };
        let n = 2000;
        let h = 1.0 / f64::from(n);
        let mut s = 0.0;
        for i in 0..n {
            let t = f64::from(i) * h;
            s += h / 6.0 * (f(t) + 4.0 * f(t + 0.5 * h) + f(t + h));
        }
        s + 6.0
    };
    for (what, outer, want, scale) in [
        ("ellipse", ellipse.clone(), 40.0 * PI * 12.0, 1.0),
        ("cubic", lens, 40.0 * cubic_area, 1.0),
        (
            "scaled ellipse",
            ellipse,
            40.0 * PI * 12.0 * (1.0 - 0.5 + 1.0 / 12.0),
            0.5,
        ),
    ] {
        let made = sweep(
            &region(outer, Vec::new()),
            &base(),
            &up(40.0),
            &shaped(FRAC_PI_2, scale),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_closed(&made.body);
        assert_near(measure(&made.body).volume, want, what);
    }
}

/// SolidCraft's least crossing angle of a parallel profile, 5 degrees.
const FIVE_DEGREES: f64 = 5.0 * PI / 180.0;

fn oriented(orientation: Orientation, twist: f64) -> PathFrame {
    PathFrame::Shaped(Shape {
        orientation,
        twist,
        end_scale: 1.0,
    })
}

/// A parallel square (half-width 5) moved along a slanted line rising 40: every section
/// is the square in a plane `z = c`, so the volume is Cavalieri's, `100 * 40`, whichever
/// way the profile's plane faces and however it twists about its normal (PF1044). Untwisted
/// it is the pin's linear sweep (PF4240): the walls are planes, not procedural; twisted they
/// are the procedural walls.
#[test]
fn a_parallel_square_along_a_slanted_line_is_the_oblique_prism() {
    let slant = path(&[Piece::Line {
        from: p(0.0, 0.0, 0.0),
        to: p(10.0, 0.0, 40.0),
    }]);
    let parallel = Orientation::Parallel {
        least_crossing: FIVE_DEGREES,
    };
    let facing_back = Frame::new(p(0.0, 0.0, 0.0), -Vec3::Z, Vec3::X).unwrap();
    for (plane, twist) in [(base(), 0.0), (base(), FRAC_PI_2), (facing_back, 0.0)] {
        let made = sweep(
            &region(square(5.0), Vec::new()),
            &plane,
            &slant,
            &oriented(parallel, twist),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let b = &made.body;
        assert_closed(b);
        let planes = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .count();
        if twist == 0.0 {
            assert_eq!((procedural_faces(b), planes), (0, 6));
        } else {
            assert_eq!((procedural_faces(b), planes), (4, 2));
        }
        assert_eq!(made.faces.walls[0][0].len(), 4);
        assert_near(measure(b).volume, 4000.0, "volume");
    }
}

/// PF4644: a parallel circle of radius 20 moved down the slant from `(40, 0, 40)` to
/// `(0, 0, 8)` (SolidCraft's two sweeps of one circle) is the pin's linear sweep: its wall is
/// the oblique extrusion of the circle's exact form (`create_linear_sweep`), one rational
/// net of 9 by 2 points (the circle's four quarter arcs by the line), not a procedural wall
/// fitted to the resolution. Every section is the circle in a plane `z = c`, so the volume is
/// `400 pi 32` (Cavalieri).
#[test]
fn a_parallel_circle_along_a_slanted_line_is_its_exact_oblique_extrusion() {
    let top = p(40.0, 0.0, 40.0);
    let slant = path(&[Piece::Line {
        from: top,
        to: p(0.0, 0.0, 8.0),
    }]);
    let circle = Segment::circle_seamed_at(
        Point2::new(0.0, 0.0),
        20.0,
        Point2::new(20.0, 0.0),
        Sense::Forward,
    )
    .unwrap();
    let made = sweep(
        &region(vec![circle], Vec::new()),
        &Frame::new(top, Vec3::Z, Vec3::X).unwrap(),
        &slant,
        &oriented(
            Orientation::Parallel {
                least_crossing: 0.0,
            },
            0.0,
        ),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let b = &made.body;
    assert_closed(b);
    assert_eq!(procedural_faces(b), 0);
    let nets: Vec<[usize; 2]> = b
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Nurbs(n) => {
                assert!(n.weights().is_some(), "a rational net");
                let mut k = [n.knots(ParamAxis::U).len(), n.knots(ParamAxis::V).len()];
                k.sort_unstable();
                Some(k)
            }
            _ => None,
        })
        .collect();
    // knots: the line's degree-1 pair, the circle's quarter arcs (2 + 2 * 4 + 2)
    assert_eq!(nets, [[4, 12]]);
    assert_near(measure(b).volume, PI * 400.0 * 32.0, "volume");
}

/// A parallel square (half-width 5) in the plane `y = 0` moved 60 degrees round the bend
/// (radius 30 about z, from `(30, 0, 0)`): the path crosses the plane at 30 degrees and more,
/// every section is the square in a plane `y = c`, so the volume is the square's area times
/// the rise in `y`, `100 * 30 sin 60` (Cavalieri), with a twist too.
#[test]
fn a_parallel_square_round_an_arc_has_cavalieri_s_volume() {
    let arc = path(&[Piece::Arc {
        centre: p(0.0, 0.0, 0.0),
        axis: UnitVec3::Z,
        start: p(30.0, 0.0, 0.0),
        angle: PI / 3.0,
    }]);
    let parallel = Orientation::Parallel {
        least_crossing: FIVE_DEGREES,
    };
    for twist in [0.0, PI] {
        let made = sweep(
            &region(square(5.0), Vec::new()),
            &bend_start(),
            &arc,
            &oriented(parallel, twist),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_closed(&made.body);
        assert_near(
            measure(&made.body).volume,
            3000.0 * 3.0_f64.sqrt() / 2.0,
            "volume",
        );
    }
    // past 60 degrees the path runs along the plane by the end of a quarter turn: the
    // least crossing is refused, named where it fails
    let e = sweep(
        &region(square(5.0), Vec::new()),
        &bend_start(),
        &bend(),
        &oriented(parallel, 0.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::Law(LawFault::Crossing { .. }))
        ),
        "{e:?}"
    );
}

/// A square (half-width 5) kept upright to `(0, 1, 1)` round the quarter bend: each
/// section is the square square to the path, its centroid on it, turned in its plane, so
/// the volume is Pappus's, `100 * 30 pi / 2` (PF1044).
#[test]
fn an_upright_square_round_a_bend_has_pappus_s_volume() {
    let along = Vec3::new(0.0, 1.0, 1.0).normalized().unwrap();
    let made = sweep(
        &region(square(5.0), Vec::new()),
        &bend_start(),
        &bend(),
        &oriented(
            Orientation::Direction {
                along,
                least_sine: 1e-3,
            },
            0.0,
        ),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_closed(&made.body);
    assert_eq!(procedural_faces(&made.body), 4);
    assert_near(measure(&made.body).volume, 1500.0 * PI, "volume");
    // a direction the path runs along is refused by name
    let e = sweep(
        &region(square(5.0), Vec::new()),
        &bend_start(),
        &bend(),
        &oriented(
            Orientation::Direction {
                along: UnitVec3::Y,
                least_sine: 1e-3,
            },
            0.0,
        ),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::Law(LawFault::AlongDirection { .. }))
        ),
        "{e:?}"
    );
}

/// A general section under a parallel carry: an ellipse of semi-axes 4 and 3 (two halves)
/// moved along the slanted line rising 40, its plane facing back along it: every section is
/// the ellipse in a plane `z = c`, so the volume is `12 pi * 40` (Cavalieri). Facing back,
/// the ellipse's walls run with its loop, as a line's or an arc's do (PF1044 with PF1045;
/// facing forward takes the walls `any_curve_sweeps_as_a_section` builds).
#[test]
fn a_parallel_ellipse_facing_back_is_the_oblique_cylinder() {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let half = |a: Point2, b: Point2| {
        Segment::ellipse(
            q(0.0, 0.0),
            scx_num::vector2d::Vec2::new(4.0, 0.0),
            0.75,
            [a, b],
            Sense::Forward,
        )
    };
    let ellipse = vec![
        half(q(4.0, 0.0), q(-4.0, 0.0)),
        half(q(-4.0, 0.0), q(4.0, 0.0)),
    ];
    let slant = path(&[Piece::Line {
        from: p(0.0, 0.0, 0.0),
        to: p(10.0, 0.0, 40.0),
    }]);
    let parallel = Orientation::Parallel {
        least_crossing: FIVE_DEGREES,
    };
    let facing_back = Frame::new(p(0.0, 0.0, 0.0), -Vec3::Z, Vec3::X).unwrap();
    let made = sweep(
        &region(ellipse, Vec::new()),
        &facing_back,
        &slant,
        &oriented(parallel, FRAC_PI_2),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_closed(&made.body);
    assert_near(measure(&made.body).volume, 40.0 * PI * 12.0, "volume");
}

/// The plain sweep carries a profile tilted at the path's start from where it lies (PF1046,
/// the pin's `sweep_along_segments`): a square (half-width 5) tilted 45 degrees about x, at
/// the start of a line rising 40, sweeps every plane `z = c` in its shadow, `100 cos 45`, so
/// the volume is `4000 cos 45` (Cavalieri), facing either way; the same square square to the
/// line but 20 off it in the start's plane is moved in it to the start, the prism `4000`.
#[test]
fn a_plain_profile_off_the_start_is_carried_from_where_it_lies() {
    let tilt = Vec3::new(0.0, -1.0, 1.0).normalized().unwrap().as_vec();
    for (plane, want) in [
        (
            Frame::new(p(0.0, 0.0, 0.0), tilt, Vec3::X).unwrap(),
            4000.0 * FRAC_1_SQRT_2,
        ),
        (
            Frame::new(p(0.0, 0.0, 0.0), -tilt, Vec3::X).unwrap(),
            4000.0 * FRAC_1_SQRT_2,
        ),
        (
            Frame::new(p(20.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
            4000.0,
        ),
    ] {
        let made = sweep(
            &region(square(5.0), Vec::new()),
            &plane,
            &up(40.0),
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_closed(&made.body);
        assert_near(measure(&made.body).volume, want, "volume");
    }
    // a profile whose plane holds the line: its walls are flat, refused where the path
    // starts
    let e = sweep(
        &region(square(5.0), Vec::new()),
        &Frame::new(p(0.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
        &up(40.0),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::Law(LawFault::Crossing { .. }))
        ),
        "{e:?}"
    );
}

/// Round an arc a profile drawn off the path in a plane through its start is moved in its
/// plane to the start and turns about the arc's axis: a square (half-width 5) square to the
/// quarter bend of radius 30 but centred 5 farther out has Pappus's volume
/// `100 * 35 pi / 2`. One straddling the axis (reaching 7 on the path's side and 3 past it)
/// would sweep back through itself turned whole (the pin's route from where it lies refused it
/// as a crossing law, PF1046); the bend being the whole path, it sweeps by its two sides
/// (PF3238): a quarter turn of the square's first moment about the axis,
/// `10 (49 + 9) / 2 = 290`, so `145 pi`.
#[test]
fn a_plain_profile_off_an_arc_turns_about_its_axis() {
    let made = sweep(
        &region(square(5.0), Vec::new()),
        &Frame::new(p(35.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
        &bend(),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_closed(&made.body);
    assert_near(measure(&made.body).volume, 1750.0 * PI, "volume");
    let made = sweep(
        &region(square(5.0), Vec::new()),
        &Frame::new(p(2.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
        &bend(),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_near(measure(&made.body).volume, 145.0 * PI, "straddling volume");
}

/// PF2461 (check-walls-4) on a region's procedural walls: a square (half-width 2) tilted
/// `0.1` from the quarter bend's tangent at its start is carried from where it lies on the
/// plain procedural walls (PF1046). Its walls are fitted within a few `1e-6` of their
/// definitions; where two neighbours' pads alone leave no band along the crease they share,
/// the bands there read the walls' definitions, whose points are the faces' (scx-check
/// `band` module doc, "Procedural definitions"). Since SD25 they are certified close enough
/// that the pads decide every crease, and the check finds nothing. (The tilted
/// chain's walls round a bend, which drove this before, are now exact revolutions, SD55.)
#[test]
fn a_tilted_square_s_procedural_walls_are_banded_on_their_definitions() {
    let n = Vec3::new(0.0, 1.0, 0.1).normalized().unwrap().as_vec();
    let made = sweep(
        &region(square(2.0), Vec::new()),
        &Frame::new(p(30.0, 0.0, 0.0), n, Vec3::X).unwrap(),
        &bend(),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_closed(&made.body);
    let pads: Vec<f64> = made
        .body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Procedural(p) => Some(p.bound()),
            _ => None,
        })
        .collect();
    // the walls' fits, certified within the aim `5e-6` of their definitions: since the path's
    // jets run to order 4 (SD25) all four lie within `1.4e-6`, so neighbours' pads now leave a
    // band along their creases (`band::pads_leave_no_band` false) and the check decides them
    // on the pads; the bands on the definitions are reached by the framed chains' twist and
    // upright walls (`sweep_open::a_framed_chain_s_walls_round_the_quarter_turn_...`)
    let [a, b, c, d] = <[f64; 4]>::try_from(pads).unwrap();
    for x in [a, b, c, d] {
        assert!(x <= 5e-6, "{x:e}");
    }
    let found = scx_check::check(
        &made.body,
        &mut PlainCx::new().cx(&doc()),
        scx_check::Scope::Full,
    )
    .unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
}

/// Row PF2671: the square of half-width 5 twisted a quarter turn round the quarter bend of
/// radius 30 (`tw`, research 88 "sweep-fit-cost-4 slice 1"): Cavalieri's `100 * 15 pi`. Its
/// walls are fitted within the net goal, a third of the zone, of their definitions, so every
/// wall's accuracy on its net (its own plus twice the pad) stays under the allowance and the
/// full check decides every pair clean (row PF3083: fitted within half the zone, the third
/// wall's pad was 4.65e-6 and its pairs with the two caps stayed refused, `SsiRefused` for
/// the procedural operand).
#[test]
fn a_twisted_square_round_a_bend_is_decided_by_the_full_check() {
    let made = sweep(
        &region(square(5.0), Vec::new()),
        &bend_start(),
        &bend(),
        &shaped(FRAC_PI_2, 1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_closed(&made.body);
    assert_near(measure(&made.body).volume, 100.0 * 15.0 * PI, "tw");
    let found = scx_check::check(
        &made.body,
        &mut PlainCx::new().cx(&doc()),
        scx_check::Scope::Full,
    )
    .unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
}

/// A circle of radius `r` about the plane's origin.
fn disc(r: f64) -> Region {
    region(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        Vec::new(),
    )
}

/// PF2805: a path that leaves and comes back `d` behind its start (cs-review-1's back-loop:
/// up 10, a half turn of radius 5, down past the start, a quarter turn, and back across
/// behind it). A disc of radius `r < d` square to the path clears itself and is built; turned
/// 60 degrees about the binormal it sticks out behind its start cap by `r sin 60 > d - r`
/// into the returning tube (the pin builds that body, which Full finds crossing itself), and
/// is refused, at the start and at the return.
#[test]
fn an_oblique_profile_that_would_meet_itself_where_the_path_comes_back_is_refused() {
    for (r, d) in [(0.5_f64, 0.55_f64), (1.0, 1.1)] {
        let y = -d;
        let back = path(&[
            Piece::Line {
                from: p(0.0, 0.0, 0.0),
                to: p(0.0, 10.0, 0.0),
            },
            Piece::Arc {
                centre: p(5.0, 10.0, 0.0),
                axis: -UnitVec3::Z,
                start: p(0.0, 10.0, 0.0),
                angle: PI,
            },
            Piece::Line {
                from: p(10.0, 10.0, 0.0),
                to: p(10.0, y + 5.0, 0.0),
            },
            Piece::Arc {
                centre: p(5.0, y + 5.0, 0.0),
                axis: -UnitVec3::Z,
                start: p(10.0, y + 5.0, 0.0),
                angle: FRAC_PI_2,
            },
            Piece::Line {
                from: p(5.0, y, 0.0),
                to: p(-10.0, y, 0.0),
            },
        ]);
        for theta in [0.0_f64, 60.0] {
            let th = theta.to_radians();
            let plane = Frame::new(
                p(0.0, 0.0, 0.0),
                Vec3::new(fmath::sin(th), fmath::cos(th), 0.0),
                Vec3::Z,
            )
            .unwrap();
            let got = sweep(
                &disc(r),
                &plane,
                &back,
                &PathFrame::Shaped(Shape::PLAIN),
                &mut PlainCx::new().cx(&doc()),
            );
            if theta == 0.0 {
                assert_closed(&got.unwrap().body);
                continue;
            }
            let e = got.unwrap_err();
            let MakeError::Refused(Refusal::MeetsItself { first, second }) = e else {
                panic!("r {r}: {e:?}");
            };
            assert!(first < 0.05 && second > 0.75, "r {r}: {first} {second}");
        }
    }
}

/// PF2805 lets through what keeps clear: a disc carried 350 degrees round one arc (its end
/// caps 1.7 apart, under the two reaches, but each section of one arc crosses every other's
/// plane one way), and a U-turn whose runs lie 8 apart, both turned well off square.
#[test]
fn an_oblique_profile_round_a_near_ring_or_a_u_turn_is_built() {
    let th = 60.0_f64.to_radians();
    let ring = path(&[Piece::Arc {
        centre: p(0.0, 0.0, 0.0),
        axis: UnitVec3::Z,
        start: p(10.0, 0.0, 0.0),
        angle: 350.0_f64.to_radians(),
    }]);
    let plane = Frame::new(
        p(10.0, 0.0, 0.0),
        Vec3::new(fmath::sin(th), fmath::cos(th), 0.0),
        Vec3::Z,
    )
    .unwrap();
    let made = sweep(
        &disc(1.5),
        &plane,
        &ring,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_closed(&made.body);
    let u_turn = path(&[
        Piece::Line {
            from: p(0.0, 0.0, 0.0),
            to: p(20.0, 0.0, 0.0),
        },
        Piece::Arc {
            centre: p(20.0, 4.0, 0.0),
            axis: UnitVec3::Z,
            start: p(20.0, 0.0, 0.0),
            angle: PI,
        },
        Piece::Line {
            from: p(20.0, 8.0, 0.0),
            to: p(0.0, 8.0, 0.0),
        },
    ]);
    // 80 degrees r 0.6 lies at `kappa R / a` 0.86, past the local window's reach (PF2825)
    for (theta, r) in [(70.0_f64, 1.0), (80.0, 0.6)] {
        let th = theta.to_radians();
        let plane = Frame::new(
            p(0.0, 0.0, 0.0),
            Vec3::new(fmath::cos(th), fmath::sin(th), 0.0),
            Vec3::Z,
        )
        .unwrap();
        let made = sweep(
            &disc(r),
            &plane,
            &u_turn,
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_closed(&made.body);
    }
}

/// PF3578 (tilt-review-1 F1): a 2 x 2 rectangle (y 10 to 12, z -1 to 1 in the plane x = 30)
/// in a plane holding the quarter bend's tangent at its start, as the plane `x = 30` with its
/// normal `+x` or `-x` (its axes swapped), the bend about `+z` or `-z`. The arc carries each
/// point `q` across the plane at the rate `n . (k x q)`, of one sign over the rectangle:
/// against the normal for `(+x, +z)` and `(-x, -z)`, which the procedural walls must run with
/// their loops for (decided from that sign, as the exact walls mirror such a region, PF3080);
/// the start's tangent lies in the plane, so it cannot tell. The volume is the rate's
/// integral over the quarter turn, `(pi / 2) 4 . 11 = 22 pi`, whichever way.
#[test]
fn an_oblique_region_carried_against_its_plane_s_normal_round_a_bend_faces_out() {
    let k = |axis: Vec3| {
        path(&[Piece::Arc {
            centre: p(0.0, 0.0, 0.0),
            axis: axis.normalized().unwrap(),
            start: p(30.0, 0.0, 0.0),
            angle: FRAC_PI_2,
        }])
    };
    let q = |x: f64, y: f64| Point2::new(x, y);
    let polygon = |c: [Point2; 4]| {
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    // in (y, z) with normal +x; in (z, y) with normal -x
    let yz = (
        Frame::new(p(30.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
        polygon([q(10.0, -1.0), q(12.0, -1.0), q(12.0, 1.0), q(10.0, 1.0)]),
    );
    let zy = (
        Frame::new(p(30.0, 0.0, 0.0), -Vec3::X, Vec3::Z).unwrap(),
        polygon([q(-1.0, 10.0), q(-1.0, 12.0), q(1.0, 12.0), q(1.0, 10.0)]),
    );
    for (name, (frame, outer)) in [("yz", yz), ("zy", zy)] {
        for axis in [Vec3::Z, -Vec3::Z] {
            let made = sweep(
                &region(outer.clone(), Vec::new()),
                &frame,
                &k(axis),
                &PathFrame::Shaped(Shape::PLAIN),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap_or_else(|e| panic!("{name} {axis:?}: {e:?}"));
            assert_closed(&made.body);
            let check = scx_check::check(
                &made.body,
                &mut PlainCx::new().cx(&doc()),
                scx_check::Scope::Full,
            )
            .unwrap();
            assert!(check.list.is_empty(), "{name} {axis:?}: {check:?}");
            assert_near(measure(&made.body).volume, 22.0 * PI, name);
        }
    }
}

/// PF3673: the rectangle `[-1, 3] x [-2, 2]` (its centroid 1 off the path) swept up 10 along z
/// and on round a quarter arc of radius 10 (centre `(10, 0, 10)`, about y), twisted a quarter
/// turn or scaled to a half, drawn facing along the path or back against it. At the joint the
/// frame starts to turn, so a point off the path moves along the path at `1 - a / 10` of its
/// rate there (`a` its distance towards the arc's centre) while the twist and the scale run on
/// at theirs: each vertex's path turns a corner at the joint, and its edge is cut there (it
/// failed Full `CurveShape` `Kink` at 10 as one edge). The volume is `int A (1 - a_c / 10)`
/// over the arc, `A` the section's area and `a_c` its centroid's distance towards the centre:
/// twisted, `a_c = cos(pi s / 2 L)` and `A = 16`; scaled by `k = 1 - s / 2 L`, `A = 16 k^2` and
/// `a_c = k`; `L = 10 + 5 pi`.
#[test]
fn a_law_swept_profile_turns_its_vertex_paths_at_a_line_arc_joint() {
    let up_and_over = path(&[
        Piece::Line {
            from: p(0.0, 0.0, 0.0),
            to: p(0.0, 0.0, 10.0),
        },
        Piece::Arc {
            centre: p(10.0, 0.0, 10.0),
            axis: UnitVec3::Y,
            start: p(0.0, 0.0, 10.0),
            angle: FRAC_PI_2,
        },
    ]);
    let q = |x: f64, y: f64| Point2::new(x, y);
    let c = [q(-1.0, -2.0), q(3.0, -2.0), q(3.0, 2.0), q(-1.0, 2.0)];
    let rect = region(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
        Vec::new(),
    );
    let l = 10.0 + 5.0 * PI;
    let x0 = 10.0 / l;
    let twisted =
        160.0 + 16.0 * (5.0 * PI - 0.1 * (2.0 * l / PI) * (1.0 - fmath::sin(5.0 * PI / l)));
    let scaled = 16.0 * l * 7.0 / 12.0
        - 1.6 * (l / 2.0) * (fmath::powi(1.0 - x0 / 2.0, 4) - fmath::powi(0.5, 4));
    let back = Frame::new(p(0.0, 0.0, 0.0), -Vec3::Z, Vec3::X).unwrap();
    for (facing, plane) in [("along", base()), ("back", back)] {
        for (law, frame, want) in [
            ("twisted", shaped(FRAC_PI_2, 1.0), twisted),
            ("scaled", shaped(0.0, 0.5), scaled),
        ] {
            let name = format!("{law} facing {facing}");
            let made = sweep(
                &rect,
                &plane,
                &up_and_over,
                &frame,
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
            let b = &made.body;
            assert_closed(b);
            // four walls and two caps; each vertex's path two edges, cut at the joint
            assert_eq!(b.faces().len(), 6, "{name}");
            assert_eq!(b.vertices().len(), 12, "{name}");
            assert_eq!(b.edges().len(), 16, "{name}");
            let check = scx_check::check(b, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full)
                .unwrap();
            assert!(check.list.is_empty(), "{name}: {check:?}");
            assert!(check.undecided.is_empty(), "{name}: {:?}", check.undecided);
            assert_near(measure(b).volume, want, &name);
        }
    }
}

/// A plain profile off the path, in the plane the path runs in all the way (PF5046, the pin
/// adapter's `in_path_plane_check`, #29057; SolidCraft's
/// `a_profile_off_the_path_in_the_paths_own_plane_is_refused`): carried along the path it
/// stays in that plane and sweeps no volume, refused `LawFault::InPathPlane`. The 8 x 8
/// square at `x` 50 to 58 of the `xz` plane, round the whole circle of radius 30 about `y`
/// (two half turns) and up a line along `z` from the origin. A profile the path starts in
/// keeps `LawFault::Crossing`, as the pin's `turning_check` answers it first: the square
/// moved onto the circle's start, and the square centred on the line's start.
#[test]
fn a_profile_off_the_path_in_the_paths_own_plane_is_refused_in_that_plane() {
    let xz = Frame::new(p(0.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let square_at = |x0: f64, z0: f64| {
        let q = |x: f64, z: f64| Point2::new(x0 + x, z0 + z);
        let c = [q(0.0, -4.0), q(8.0, -4.0), q(8.0, 4.0), q(0.0, 4.0)];
        region(
            (0..4)
                .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
                .collect(),
            Vec::new(),
        )
    };
    let half = |from: f64| Piece::Arc {
        centre: p(0.0, 0.0, 0.0),
        axis: UnitVec3::Y,
        start: p(from, 0.0, 0.0),
        angle: PI,
    };
    let circle = path(&[half(30.0), half(-30.0)]);
    let fault = |profile: &Region, along: &Path| match sweep(
        profile,
        &xz,
        along,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    ) {
        Err(MakeError::Refused(Refusal::Law(f))) => f,
        other => panic!("{other:?}"),
    };
    let off = square_at(50.0, 0.0);
    assert_eq!(fault(&off, &circle), LawFault::InPathPlane);
    assert_eq!(fault(&off, &up(40.0)), LawFault::InPathPlane);
    assert!(
        matches!(
            fault(&square_at(26.0, 0.0), &circle),
            LawFault::Crossing { .. }
        ),
        "the circle starts in the square"
    );
    assert!(
        matches!(
            fault(&square_at(-4.0, 0.0), &up(40.0)),
            LawFault::Crossing { .. }
        ),
        "the line starts in the square"
    );
}
