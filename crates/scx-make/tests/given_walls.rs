// Written for solidcorex. Apache-2.0.
//! The walls of a profile holding a segment as several pieces (PF6690): each operation answers
//! with one place for every segment given, so the segment after the split one still finds its own
//! wall. Each wall is checked by the points of the segment it is named for, each solid by the
//! full check and its volume by the profile's area (Pappus's theorem for the turn).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::{
    Path, PathFrame, Piece, Screw, ScrewAxis, Shape, Span, Turn, Wall, extrude, extrude_joined,
    extrude_sheet, prism, revolve, screw, sweep,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};

const FROM: f64 = 0.8;
const SWEEP: f64 = 4.0;
const MOVED: f64 = 2.5e-7;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn plain() -> Frame {
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    Frame::new(Point3::ORIGIN, z, x).unwrap()
}

/// An arc of the ellipse `a` by `b` about `(cx, 0)` over more than a half turn, one of its ends
/// `MOVED` off the line it meets, then four lines round to its start; `turned`, all of it the
/// other way.
fn outline(cx: f64, [a, b]: [f64; 2], turned: bool) -> Vec<Segment> {
    let at = |t: f64, off: f64| {
        let (sin, cos) = fmath::sin_cos(t);
        let normal = Vec2::new(b * cos, a * sin).normalized().unwrap();
        p(cx + a * cos, b * sin) + *normal * off
    };
    let (start, end) = (at(FROM, 0.0), at(FROM + SWEEP, 0.0));
    let major = Vec2::new(a, 0.0);
    let arc = Segment::ellipse(p(cx, 0.0), major, b / a, [start, end], Sense::Forward);
    let (from, to) = if turned {
        (end, at(FROM, MOVED))
    } else {
        (at(FROM + SWEEP, MOVED), start)
    };
    let corners = [
        from,
        p(cx + 1.0, -5.0),
        p(cx + 12.0, -5.0),
        p(cx + 12.0, 6.0),
        to,
    ];
    let mut out = vec![arc];
    out.extend(corners.windows(2).map(|w| Segment::line(w[0], w[1])));
    if turned {
        out = out.iter().rev().map(Segment::reversed).collect();
    }
    out
}

/// The region of `given`, which must hold one segment more than it was given.
fn split(given: &[Segment]) -> Region {
    let region = Region::new(given.to_vec(), Vec::new(), Document::default().resolution()).unwrap();
    assert_eq!(region.outer().segments().len(), given.len() + 1);
    region
}

fn solid(b: &Brep) {
    let doc = Document::default();
    let class = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
}

fn volume(b: &Brep, want: f64) {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let got = mass(b, &spec, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .volume;
    assert!((got - want).abs() <= 1e-7 * want, "{got} vs {want}");
}

/// Each of `given`'s segments, lifted by `lift` at some of its points, lies on the faces named
/// for it, within the resolution, and the faces of no two segments are one.
fn named(b: &Brep, walls: &[Vec<FaceId>], given: &[Segment], lift: impl Fn(Point2) -> Point3) {
    assert_eq!(walls.len(), given.len());
    let mut all = Vec::new();
    for (faces, s) in walls.iter().zip(given) {
        assert!(!faces.is_empty());
        for f in faces {
            assert!(!all.contains(f));
            all.push(*f);
        }
        for k in 1..8 {
            let q = lift(s.point_at(f64::from(k) / 8.0));
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let near = scx_bodyq::closest_to_point(b, faces, &[], q, &mut budget, &stop);
            let off = near.unwrap().unwrap().distance.mm();
            assert!(off <= 2e-6, "{s:?} at {k}: {off}");
        }
    }
}

/// The arc's wall is one face, whichever way the outline was given, for an ellipse whose joint
/// moves its curvature little and for one a hundredth of a millimetre long whose joint moves it
/// by far more than walls that are joined for their curvature may differ. A sheet is the same.
#[test]
fn an_extrusion_has_one_wall_for_each_segment_given() {
    let doc = Document::default();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(7.0));
    for axes in [[10.0, 0.2], [0.01, 0.0002]] {
        for turned in [false, true] {
            let given = outline(0.0, axes, turned);
            let region = split(&given);
            let lift = |q: Point2| Point3::new(q.x, q.y, 3.0);
            for joined in [false, true] {
                let mut plain_cx = PlainCx::new();
                let cx = &mut plain_cx.cx(&doc);
                let made = if joined {
                    extrude_joined(&region, &[vec![false; 5]], &plain(), span, cx)
                } else {
                    extrude(&region, &plain(), span, cx)
                }
                .unwrap();
                solid(&made.body);
                volume(&made.body, 7.0 * region.area());
                assert_eq!(made.body.faces().count(), 7);
                let walls: Vec<_> = made.faces.walls[0].iter().map(|&f| vec![f]).collect();
                named(&made.body, &walls, &given, lift);
            }
            let made = prism(
                core::slice::from_ref(&region),
                &plain(),
                span,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap();
            let walls: Vec<_> = made.faces.solids[0].walls[0]
                .iter()
                .map(|&f| vec![f])
                .collect();
            named(&made.body, &walls, &given, lift);

            let chain = Polycurve::new(given.clone(), doc.resolution()).unwrap();
            let made = extrude_sheet(&chain, &plain(), span, &mut PlainCx::new().cx(&doc)).unwrap();
            let walls: Vec<_> = made.faces.walls.iter().map(|&f| vec![f]).collect();
            assert_eq!(made.body.faces().count(), 5);
            named(&made.body, &walls, &given, lift);
        }
    }
}

/// The region turned about a line beside it, whole and in part: the volume is the area times
/// the way of its centroid (Pappus).
#[test]
fn a_revolve_has_a_place_for_each_segment_given() {
    let doc = Document::default();
    for turned in [false, true] {
        let given = outline(20.0, [10.0, 0.2], turned);
        let region = split(&given);
        let moment = {
            // the first moment about the axis, by Green's theorem over the given outline
            let n = 20_000;
            let mut m = 0.0;
            for s in &given {
                for k in 0..n {
                    let q = |k: i32| s.point_at(f64::from(k) / f64::from(n));
                    let (u, v) = (q(k), q(k + 1));
                    m += (v.y - u.y) * (u.x * u.x + u.x * v.x + v.x * v.x) / 6.0;
                }
            }
            m.abs()
        };
        for turn in [Turn::Full, Turn::Partial { from: 0.0, to: 1.5 }] {
            let made = revolve(&region, &plain(), turn, &mut PlainCx::new().cx(&doc)).unwrap();
            solid(&made.body);
            let angle = if turn == Turn::Full { TAU } else { 1.5 };
            volume(&made.body, angle * moment);
            let walls: Vec<_> = made.faces.walls[0].iter().map(Wall::faces).collect();
            let (sin, cos) = fmath::sin_cos(0.7);
            named(&made.body, &walls, &given, |q| {
                Point3::new(q.x * cos, q.y, -q.x * sin)
            });
        }
    }
}

/// Screwed about the same line.
#[test]
fn a_screw_has_a_place_for_each_segment_given() {
    let doc = Document::default();
    let motion = Screw {
        pitch: 20.0,
        turns: 0.5,
        law: Vec::new(),
    };
    for turned in [false, true] {
        let given = outline(20.0, [10.0, 0.2], turned);
        let region = split(&given);
        let made = screw(
            &region,
            &plain(),
            ScrewAxis::of(&plain()),
            &motion,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        solid(&made.body);
        named(&made.body, &made.faces.walls[0], &given, |q| {
            Point3::new(q.x, q.y, 0.0)
        });
    }
}

/// Swept straight and then round a quarter turn: each piece of the path has a place for each
/// segment. The volume is the area times the way of its centroid, which the bend's own first
/// moment gives.
#[test]
fn a_sweep_has_a_place_for_each_segment_given_on_every_piece_of_its_path() {
    let doc = Document::default();
    let (up, rho) = (Point3::new(0.0, 0.0, 10.0), 40.0);
    let path = [
        Piece::Line {
            from: Point3::ORIGIN,
            to: up,
        },
        Piece::Arc {
            centre: Point3::new(rho, 0.0, 10.0),
            axis: Vec3::new(0.0, 1.0, 0.0).normalized().unwrap(),
            start: up,
            angle: core::f64::consts::FRAC_PI_2,
        },
    ];
    let path = Path::new(&path, doc.resolution()).unwrap();
    for turned in [false, true] {
        let given = outline(0.0, [10.0, 0.2], turned);
        let region = split(&given);
        let made = sweep(
            &region,
            &plain(),
            &path,
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        solid(&made.body);
        assert_eq!(made.faces.walls.len(), 2);
        for (k, piece) in made.faces.walls.iter().enumerate() {
            let walls: Vec<_> = piece[0].iter().map(Wall::faces).collect();
            let (sin, cos) = fmath::sin_cos(0.7);
            named(&made.body, &walls, &given, |q| {
                if k == 0 {
                    Point3::new(q.x, q.y, 5.0)
                } else {
                    let r = rho - q.x;
                    Point3::new(rho - r * cos, q.y, 10.0 + r * sin)
                }
            });
        }
    }
}
