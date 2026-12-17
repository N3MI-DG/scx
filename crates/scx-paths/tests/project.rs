// Written for solidcorex. Apache-2.0.
//! `project_onto_face` (`PT41`) judged against closed forms: a line over a block's top is itself
//! cut where the face ends, a circle projected along the normal is its own circle, the rulings
//! of a cylinder are at the radius.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_bodyq::OnFace;
use scx_brep::Document;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::project_onto_face as project_with;
use scx_paths::{ProjectCause, Projection};
use scx_planar::Segment;
use scx_testkit::bodies::made::{block, cylinder, sphere};

/// Where an image leaves the face is placed within the body's coincidence.
const TRIM: f64 = 1e-4;

fn doc() -> Document {
    Document::default()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn length(p: &OnFace) -> f64 {
    let (a, b) = (p.extent.min(), p.extent.max());
    match &p.curve {
        Curve::Line(l) => l.point(b).distance(l.point(a)),
        Curve::Circle(c) => c.radius().mm() * (b - a),
        other => panic!("{other:?}"),
    }
}

/// The projection with the budget and stop of no limit.
fn project_onto_face(
    body: &scx_brep::Brep,
    at: Point3,
    frame: &Frame,
    segs: &[Segment],
    direction: Vec3,
) -> Result<Projection, ProjectCause> {
    project_with(
        body,
        at,
        frame,
        segs,
        direction,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn cube() -> scx_brep::Brep {
    block(
        &Frame::WORLD,
        [10.0, 10.0, 10.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body
}

#[test]
fn a_line_over_the_top_is_cut_where_the_face_ends() {
    // The sketch plane z = 20, the line from x = -5 to x = 5 at y = 5, projected down onto the
    // top (z = 10, x and y in 0 to 10): the part with x in 0 to 5 lands on it.
    let sketch = frame([0.0, 0.0, 20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let segs = [Segment::line(Point2::new(-5.0, 5.0), Point2::new(5.0, 5.0))];
    let r = project_onto_face(
        &cube(),
        Point3::new(5.0, 5.0, 10.0),
        &sketch,
        &segs,
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    assert_eq!(r.pieces.len(), 1);
    assert!(
        (length(&r.pieces[0]) - 5.0).abs() < TRIM,
        "{}",
        length(&r.pieces[0])
    );
    // The top's edges are lines in uv: the cut is exact (row `IN4b`), no longer sampled.
    assert!(
        matches!(r.pieces[0].basis, Basis::Certified(c) if c.claim == Claim::CutAtBoundary),
        "{:?}",
        r.pieces[0].basis
    );
    let Curve::Line(l) = &r.pieces[0].curve else {
        panic!("a line")
    };
    let (p, q) = (
        l.point(r.pieces[0].extent.min()),
        l.point(r.pieces[0].extent.max()),
    );
    assert!((p.z - 10.0).abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    assert!(
        p.x.min(q.x).abs() < TRIM && (p.x.max(q.x) - 5.0).abs() < TRIM,
        "{p:?} {q:?}"
    );
}

#[test]
fn a_line_that_misses_the_face_is_empty_and_the_rest_are_named() {
    let sketch = frame([0.0, 0.0, 20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let off = [Segment::line(
        Point2::new(20.0, 5.0),
        Point2::new(30.0, 5.0),
    )];
    let down = Vec3::new(0.0, 0.0, -1.0);
    let at = Point3::new(5.0, 5.0, 10.0);
    assert_eq!(
        project_onto_face(&cube(), at, &sketch, &off, down).unwrap_err(),
        ProjectCause::Empty
    );
    let on = [Segment::line(Point2::new(1.0, 5.0), Point2::new(2.0, 5.0))];
    assert_eq!(
        project_onto_face(&cube(), at, &sketch, &on, Vec3::new(0.0, 0.0, 0.0)).unwrap_err(),
        ProjectCause::Input
    );
    assert_eq!(
        project_onto_face(&cube(), at, &sketch, &[], down).unwrap_err(),
        ProjectCause::Input
    );
    assert_eq!(
        project_onto_face(&cube(), Point3::new(50.0, 5.0, 10.0), &sketch, &on, down).unwrap_err(),
        ProjectCause::NoFace
    );
    let ell = [Segment::ellipse(
        Point2::new(5.0, 5.0),
        Vec2x(2.0),
        0.5,
        [Point2::new(7.0, 5.0), Point2::new(5.0, 6.0)],
        Sense::Forward,
    )];
    assert_eq!(
        project_onto_face(&cube(), at, &sketch, &ell, down).unwrap_err(),
        ProjectCause::Segment
    );
}

#[allow(non_snake_case)]
fn Vec2x(x: f64) -> scx_num::vector2d::Vec2 {
    scx_num::vector2d::Vec2::new(x, 0.0)
}

#[test]
fn a_circle_projected_along_the_normal_is_itself() {
    let sketch = frame([0.0, 0.0, 20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let segs = [Segment::circle(Point2::new(5.0, 5.0), 3.0, Sense::Forward)];
    let r = project_onto_face(
        &cube(),
        Point3::new(5.0, 5.0, 10.0),
        &sketch,
        &segs,
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    let total: f64 = r.pieces.iter().map(length).sum();
    assert!(
        (total - core::f64::consts::TAU * 3.0).abs() < 1e-9,
        "{total}"
    );
    // Half of it hangs off the face: a circle of radius 3 about (9, 5) leaves the top at x = 10.
    let segs = [Segment::circle(Point2::new(9.0, 5.0), 3.0, Sense::Forward)];
    let r = project_onto_face(
        &cube(),
        Point3::new(5.0, 5.0, 10.0),
        &sketch,
        &segs,
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    // The chord x = 10 cuts the circle at an angle t with cos t = 1/3: the arc inside is 2 pi - 2 acos(1/3)... of radius 3.
    let want = 3.0 * (core::f64::consts::TAU - 2.0 * scx_num::fmath::acos(1.0 / 3.0));
    let total: f64 = r.pieces.iter().map(length).sum();
    assert!((total - want).abs() < TRIM, "{total} vs {want}");
}

#[test]
fn a_line_parallel_to_a_cylinder_s_axis_lands_on_its_rulings() {
    // Radius 3, height 7 about the Z axis. The line x = 10, y = 1, z in -2 to 5, projected along -X:
    // it lands on the rulings at x = +-sqrt(8), cut to z in 0 to 5 (off the seam at angle 0).
    let can = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap()
    .body;
    let sketch = frame([10.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    // The sketch plane is x = 10 with x' = Y and y' = Z.
    let segs = [Segment::line(Point2::new(1.0, -2.0), Point2::new(1.0, 5.0))];
    let r = project_onto_face(
        &can,
        Point3::new(0.0, 3.0, 3.0),
        &sketch,
        &segs,
        Vec3::new(-1.0, 0.0, 0.0),
    )
    .unwrap();
    for p in &r.pieces {
        assert!((length(p) - 5.0).abs() < TRIM, "{}", length(p));
        let Curve::Line(l) = &p.curve else {
            panic!("a line")
        };
        for t in [p.extent.min(), p.extent.max()] {
            let q = l.point(t);
            assert!(
                ((q.x * q.x + q.y * q.y).sqrt() - 3.0).abs() < 1e-9
                    && q.z > -TRIM
                    && q.z < 5.0 + TRIM,
                "{q:?}"
            );
        }
    }
    assert_eq!(r.pieces.len(), 2, "a ruling each side");
}

/// PF1489: the projection spends the caller's budget and polls the caller's stop, in the
/// inversions that find the face as in the projection itself.
#[test]
fn a_spent_budget_or_a_set_stop_ends_the_projection() {
    let sketch = frame([0.0, 0.0, 20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let segs = [Segment::line(Point2::new(-5.0, 5.0), Point2::new(5.0, 5.0))];
    let (at, down) = (Point3::new(5.0, 5.0, 10.0), Vec3::new(0.0, 0.0, -1.0));
    let spent = project_with(
        &cube(),
        at,
        &sketch,
        &segs,
        down,
        &mut Budget::new(0),
        &Stop::new(),
    );
    assert!(
        matches!(
            spent,
            Err(ProjectCause::Body(scx_bodyq::BodyqError::Exhausted { .. }))
        ),
        "{spent:?}"
    );
    let stop = Stop::new();
    stop.set();
    let stopped = project_with(
        &cube(),
        at,
        &sketch,
        &segs,
        down,
        &mut Budget::unlimited(),
        &stop,
    );
    assert!(
        matches!(
            stopped,
            Err(ProjectCause::Body(scx_bodyq::BodyqError::Cancelled))
        ),
        "{stopped:?}"
    );
}

/// The sphere of `r` about `c`, its poles on Z and its seam the meridian through +X.
fn ball(c: [f64; 3], r: f64) -> scx_brep::Brep {
    let f = frame(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    sphere(&f, Length::from_mm(r), &doc()).unwrap().body
}

/// Every piece's points lie on the sphere of `rad` about `c` and above the sketch curve they
/// were dropped from (`on_drop`, zero on the image), and the pieces on each half (the line of
/// projection meets the sphere twice, and the projection keeps both, as the cylinder's rulings
/// above) together reach x from `x[0]` to `x[1]`.
fn lands_on_ball(
    r: &Projection,
    c: [f64; 3],
    rad: f64,
    on_drop: impl Fn(Point3) -> f64,
    x: [f64; 2],
) {
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in &r.pieces {
        let (a, b) = (p.extent.min(), p.extent.max());
        for i in 0..=32 {
            let q = p.curve.point(a + (b - a) * f64::from(i) / 32.0);
            let d = Vec3::new(q.x - c[0], q.y - c[1], q.z - c[2]).length();
            assert!(
                (d - rad).abs() < TRIM,
                "{q:?} off the sphere by {}",
                d - rad
            );
            assert!(on_drop(q).abs() < TRIM, "{q:?} off the projected curve");
            let half = usize::from(q.z > c[2]);
            lo[half] = lo[half].min(q.x);
            hi[half] = hi[half].max(q.x);
        }
    }
    for half in 0..2 {
        assert!(
            (lo[half] - x[0]).abs() < TRIM && (hi[half] - x[1]).abs() < TRIM,
            "half {half}: x in {} to {}",
            lo[half],
            hi[half]
        );
    }
}

/// PF2723: the point that picks the face is a sphere's pole, where its seam meets the collapsed
/// edge and the foot's uv lies on the face's boundary. The face is still the one at the point,
/// and a line across the pole (in the seam's meridian plane) lands on it.
#[test]
fn a_line_across_a_sphere_s_pole_picked_at_the_pole_lands() {
    let sketch = frame([0.0, 0.0, 50.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let segs = [Segment::line(
        Point2::new(-10.0, 0.0),
        Point2::new(10.0, 0.0),
    )];
    let r = project_onto_face(
        &ball([0.0; 3], 20.0),
        Point3::new(0.0, 0.0, 20.0),
        &sketch,
        &segs,
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    lands_on_ball(&r, [0.0; 3], 20.0, |q| q.y, [-10.0, 10.0]);
}

/// PF4627 (SolidCraft sc-911 G33, `project_to_surface_along_the_curves_sketch`): the same
/// line dropped onto the sphere of 20 is a path. The fitter's image is the pin's Hermite cubic
/// spans within its tolerance (a millionth of the body's size), a few spans per piece as the
/// pin's (2 to 6, its quadratic arcs and cubics), not the traced branch's thousands, which
/// `curve_segs` refused as over 1000 spans. Each span stays on the sphere within that
/// tolerance, and the pieces reach the line's ends.
#[test]
fn a_line_dropped_onto_a_sphere_is_a_path_of_few_spans() {
    let sketch = frame([0.0, 0.0, 50.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let segs = [Segment::line(
        Point2::new(-10.0, 0.0),
        Point2::new(10.0, 0.0),
    )];
    let r = project_onto_face(
        &ball([0.0; 3], 20.0),
        Point3::new(0.0, 0.0, 20.0),
        &sketch,
        &segs,
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    // the body's size is its box's diagonal, 40 sqrt 3
    let tol = 40.0 * 3f64.sqrt() * 1e-6;
    assert!(!r.pieces.is_empty());
    for p in &r.pieces {
        let path = scx_paths::curve_segs(
            &p.curve,
            [p.extent.min(), p.extent.max()],
            doc().resolution(),
        )
        .unwrap();
        assert!(path.len() <= 16, "{} spans", path.len());
        let (a, b) = (p.extent.min(), p.extent.max());
        for i in 0..=256 {
            let q = p.curve.point(a + (b - a) * f64::from(i) / 256.0);
            let off = (q.to_vec().length() - 20.0).abs();
            assert!(
                off <= tol && q.y.abs() <= tol,
                "{q:?} off the sphere by {off}"
            );
        }
    }
    lands_on_ball(&r, [0.0; 3], 20.0, |q| q.y, [-10.0, 10.0]);
}

/// PF5142 (SolidCraft `three_d_sketch_curves`): the line from (-10, 0) to (10, 0) on a sketch at
/// z = 50 dropped onto the sphere of 20 is one connected run over each side, the arc of the
/// great circle in y = 0 from x = -10 to 10 (z = +-sqrt(400 - x^2)). The fitter's spans keep
/// within its tolerance of the sphere, not within the face's accuracy (their middles sit
/// 1.5e-5 inside), and are on the face to that tolerance, as the pin trims its projected
/// curves: before, each span's middle read as off the face, and the image came in a piece
/// per span, ten to a side, that did not meet.
#[test]
fn a_line_dropped_onto_a_sphere_is_one_run_a_side() {
    let sketch = frame([0.0, 0.0, 50.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let segs = [Segment::line(
        Point2::new(-10.0, 0.0),
        Point2::new(10.0, 0.0),
    )];
    let r = project_onto_face(
        &ball([0.0; 3], 20.0),
        Point3::new(0.0, 0.0, 20.0),
        &sketch,
        &segs,
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    // the fitter's tolerance: a millionth of the body's size, its box's diagonal 40 sqrt 3
    let tol = 40.0 * 3f64.sqrt() * 1e-6;
    let ends: Vec<[Point3; 2]> = r
        .pieces
        .iter()
        .map(|p| [p.curve.point(p.extent.min()), p.curve.point(p.extent.max())])
        .collect();
    // the pieces that meet end to end (within the tolerance) as runs, each its two free ends
    let mut runs: Vec<Vec<usize>> = Vec::new();
    for i in 0..ends.len() {
        let meets = |j: usize| {
            ends[i]
                .iter()
                .any(|a| ends[j].iter().any(|b| a.distance(*b) <= tol))
        };
        let joined: Vec<usize> = (0..runs.len())
            .filter(|&k| runs[k].iter().any(|&j| meets(j)))
            .collect();
        let mut run = vec![i];
        for &k in joined.iter().rev() {
            run.extend(runs.remove(k));
        }
        runs.push(run);
    }
    assert_eq!(
        runs.len(),
        2,
        "{} pieces in {} runs",
        ends.len(),
        runs.len()
    );
    let top = 300f64.sqrt();
    for run in &runs {
        // a run's x reaches -10 and 10 at the line's ends, on one side of the sphere
        let all: Vec<Point3> = run.iter().flat_map(|&i| ends[i]).collect();
        let side = all[0].z.signum();
        assert!(all.iter().all(|q| q.z.signum() == side), "{all:?}");
        for x in [-10.0, 10.0] {
            assert!(
                all.iter()
                    .any(|q| (q.x - x).abs() <= tol && (q.z.abs() - top).abs() <= tol),
                "no end at x = {x}: {all:?}"
            );
        }
    }
    lands_on_ball(&r, [0.0; 3], 20.0, |q| q.y, [-10.0, 10.0]);
}

/// PF5263 (SolidCraft `three_d_sketch_curves`, as SolidCraft reads the projection): the pieces
/// over the top of the sphere (the side the drop meets first) chain end to end, each joint within
/// a millionth of the body's box diagonal (SolidCraft's join), into one run from x = -10 to 10;
/// its ends are the line's ends dropped onto the sphere, (+-10, 0, sqrt 300), and its curves stay
/// on the top of the sphere in y = 0, both within SolidCraft's 40e-6 (a millionth of the
/// sphere's 40 mm box).
#[test]
fn a_line_dropped_onto_a_sphere_chains_over_the_top_to_its_dropped_ends() {
    let sketch = frame([0.0, 0.0, 50.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let segs = [Segment::line(
        Point2::new(-10.0, 0.0),
        Point2::new(10.0, 0.0),
    )];
    let r = project_onto_face(
        &ball([0.0; 3], 20.0),
        Point3::new(0.0, 0.0, 20.0),
        &sketch,
        &segs,
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    let join = 40.0 * 3f64.sqrt() * 1e-6;
    let tol = 40.0 * 1e-6;
    let top = 300f64.sqrt();
    // the top's pieces: their middles above the equator (the far side is hidden behind them)
    let mut left: Vec<[Point3; 2]> = r
        .pieces
        .iter()
        .filter(|p| p.curve.point(0.5 * (p.extent.min() + p.extent.max())).z > 0.0)
        .map(|p| [p.curve.point(p.extent.min()), p.curve.point(p.extent.max())])
        .collect();
    assert!(
        !left.is_empty(),
        "{} pieces, none on the top",
        r.pieces.len()
    );
    let count = left.len();
    // chain from one piece, joining at either end, until none meets
    let mut chain = left.remove(0);
    while let Some(k) = left.iter().position(|e| {
        e.iter()
            .any(|q| q.distance(chain[0]) <= join || q.distance(chain[1]) <= join)
    }) {
        let e = left.remove(k);
        if e[0].distance(chain[1]) <= join {
            chain[1] = e[1];
        } else if e[1].distance(chain[1]) <= join {
            chain[1] = e[0];
        } else if e[1].distance(chain[0]) <= join {
            chain[0] = e[0];
        } else {
            chain[0] = e[1];
        }
    }
    assert!(
        left.is_empty(),
        "{count} top pieces, {} not in the chain",
        left.len()
    );
    for e in chain {
        assert!(
            (e.x.abs() - 10.0).abs() < tol && e.y.abs() < tol && (e.z - top).abs() < tol,
            "{chain:?}"
        );
    }
    assert!((chain[0].x + chain[1].x).abs() < tol, "{chain:?}");
    for p in r
        .pieces
        .iter()
        .filter(|p| p.curve.point(0.5 * (p.extent.min() + p.extent.max())).z > 0.0)
    {
        let (a, b) = (p.extent.min(), p.extent.max());
        for i in 0..=32 {
            let q = p.curve.point(a + (b - a) * f64::from(i) / 32.0);
            let d = Vec3::new(q.x, q.y, q.z).length();
            assert!(
                (d - 20.0).abs() < tol && q.y.abs() < tol && q.z >= top - tol,
                "{q:?}"
            );
        }
    }
}

/// PF2723, the second shape: cubic pieces across the pole of a sphere off the origin, picked at
/// that pole. Each piece's image lies above its own sketch curve: checked through the cubic's
/// y at the image's x (its x runs one way along each piece).
#[test]
fn cubics_across_an_offset_sphere_s_pole_picked_at_the_pole_land() {
    let sketch = frame([0.0, 0.0, 40.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = [
        Segment::cubic(p(0.0, 0.0), p(3.4, 3.0), p(6.9, 6.1), p(10.0, 5.0)),
        Segment::cubic(p(10.0, 5.0), p(13.6, 3.8), p(16.7, -2.9), p(20.0, -3.0)),
        Segment::cubic(p(20.0, -3.0), p(23.1, -3.1), p(26.4, 2.8), p(30.0, 4.0)),
        Segment::cubic(p(30.0, 4.0), p(33.2, 5.1), p(36.6, 2.5), p(40.0, 0.0)),
    ];
    let r = project_onto_face(
        &ball([20.0, 0.0, 0.0], 30.0),
        Point3::new(20.0, 0.0, 30.0),
        &sketch,
        &segs,
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    // Each image point's (x, y) is a point of the sketch: its distance to the nearest cubic,
    // found from 200 samples of each and then a ternary search about the best (the squared
    // distance is unimodal that near).
    let at = |s: &Segment, t: f64| {
        let Segment::Cubic { start, c1, c2, end } = *s else {
            unreachable!()
        };
        let m = 1.0 - t;
        let b = [m * m * m, 3.0 * m * m * t, 3.0 * m * t * t, t * t * t];
        Point2::new(
            b[0] * start.x + b[1] * c1.x + b[2] * c2.x + b[3] * end.x,
            b[0] * start.y + b[1] * c1.y + b[2] * c2.y + b[3] * end.y,
        )
    };
    let drop = |q: Point3| {
        let d = |s: &Segment, t: f64| {
            let c = at(s, t);
            Point2::new(q.x, q.y).distance(c)
        };
        segs.iter()
            .map(|s| {
                let k = (0..=200)
                    .min_by(|&i, &j| {
                        d(s, f64::from(i) / 200.0).total_cmp(&d(s, f64::from(j) / 200.0))
                    })
                    .unwrap();
                let (mut lo, mut hi) = (
                    (f64::from(k) - 1.0).max(0.0) / 200.0,
                    (f64::from(k) + 1.0).min(200.0) / 200.0,
                );
                for _ in 0..100 {
                    let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                    if d(s, m1) < d(s, m2) {
                        hi = m2;
                    } else {
                        lo = m1;
                    }
                }
                d(s, 0.5 * (lo + hi))
            })
            .fold(f64::INFINITY, f64::min)
    };
    lands_on_ball(&r, [20.0, 0.0, 0.0], 30.0, drop, [0.0, 40.0]);
}
