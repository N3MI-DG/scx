// Written for solidcorex. Apache-2.0.
//! A helix as an exact path segment (PF5848, `PathSeg::Helix`).
//!
//! Before PF5848 `scx_paths` dropped a `scx_make::Piece::Helix` held in a
//! `PathPiece::Exact`: `exact_seg` returned `None` for it and `PointPath::points`, `segs`,
//! `PathPiece::reversed` and `spans` filtered it out. On main (affb1f1b81) a helix-only path
//! was refused `PathSweepCause::Segments(0)` (`path_sweep.rs` `swept`); a helix first or last
//! lost the helix from the segments (placement, skin and points) while `pieces()` kept it for
//! the exact walls; a reversed exact helix vanished (`Segs([])`).
//!
//! The truths are closed forms. A helix of radius `r` rising `c` per radian through the turn
//! `phi` is `phi sqrt(r^2 + c^2)` long; a circle of area `A` centred on the path and carried
//! square to it by the rotation-minimising frame sweeps `A L` (Pappus: the centroid runs the
//! path's length, the section square to it). A helix keeps its hand run either way round: the
//! sign of `(t0 x t1) . t2` for three nearby unit tangents is the torsion's, `c / (r^2 + c^2)`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::expect_used)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{PathFrame, Piece, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_paths::{
    Caused, PathPiece, PathSeg, PathSweepCause, PathSwept, PointPath, SpaceBezier, sweep_point_path,
};
use scx_planar::{Region, Segment};

/// The helix of the design note (gap 2 (c)): radius 5, pitch 4, two turns about z from
/// (5, 0, 0), right-handed.
const R: f64 = 5.0;
const PITCH: f64 = 4.0;
const TURNS: f64 = 2.0;

fn rise() -> f64 {
    PITCH / TAU
}

/// Its length, `2 * 2 pi * sqrt(25 + (4 / 2 pi)^2)`.
fn helix_length() -> f64 {
    TURNS * TAU * (R * R + rise() * rise()).sqrt()
}

fn helix() -> Piece {
    Piece::Helix {
        centre: Point3::ORIGIN,
        axis: UnitVec3::Z,
        start: Point3::new(R, 0.0, 0.0),
        angle: TURNS * TAU,
        rise: rise(),
    }
}

/// The helix's point and unit tangent at the turn `phi` from its start.
fn on_helix(phi: f64) -> (Point3, Vec3) {
    let (s, c) = scx_num::fmath::sin_cos(phi);
    let p = Point3::new(R * c, R * s, rise() * phi);
    let t = Vec3::new(-R * s, R * c, rise())
        .normalized()
        .unwrap()
        .as_vec();
    (p, t)
}

fn doc() -> Document {
    Document::default()
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

fn close(got: Point3, want: Point3, tol: f64, what: &str) {
    assert!(
        got.distance(want) <= tol,
        "{what}: got {got:?}, want {want:?}"
    );
}

fn circle(r: f64) -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

/// The plane at `at` with unit normal `n`.
fn plane(at: Point3, n: Vec3) -> Frame {
    let hint = if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    Frame::new(at, n, hint).unwrap()
}

fn sweep(path: &PointPath, plane: &Frame) -> Result<PathSwept, PathSweepCause> {
    run(|cx| {
        sweep_point_path(
            &circle(1.0),
            plane,
            path,
            &PathFrame::Shaped(Shape::PLAIN),
            cx,
            &mut Budget::unlimited(),
        )
        .map(|m| m.faces)
    })
}

/// The sweep's body and what it says of itself.
fn swept(path: &PointPath, plane: &Frame) -> (Brep, PathSwept) {
    run(|cx| {
        sweep_point_path(
            &circle(1.0),
            plane,
            path,
            &PathFrame::Shaped(Shape::PLAIN),
            cx,
            &mut Budget::unlimited(),
        )
        .map(|m| (m.body, m.faces))
    })
    .unwrap()
}

/// The body is one solid with nothing found by the Full check.
fn full(body: &Brep) {
    let d = doc();
    let mut plain = scx_brep::op::PlainCx::new();
    let report = scx_check::check(body, &mut plain.cx(&d), scx_check::Scope::Full).unwrap();
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{:?} {:?}",
        report.list,
        report.undecided
    );
    assert_eq!(report.class, scx_check::Class::Solid);
}

/// The sign of the torsion of `seg` near its start: `(t0 x t1) . t2` for the unit tangents
/// a hundredth and two hundredths of the way along.
fn hand(seg: &PathSeg) -> f64 {
    let t = |f: f64| seg.along(f).unwrap().1;
    t(0.0).cross(t(0.01)).dot(t(0.02)).signum()
}

/// One helix as an exact piece: its segment is the helix, its points run from its start to
/// its end, its length is the closed form.
#[test]
fn an_exact_helix_is_a_helix_segment() {
    let path = PointPath {
        pieces: vec![PathPiece::Exact(vec![helix()])],
    };
    let segs = path.segs().unwrap();
    assert_eq!(segs.len(), 1, "main: 0, the helix dropped");
    let seg = segs[0];
    assert!(matches!(seg, PathSeg::Helix { .. }), "{seg:?}");
    close(seg.start(), on_helix(0.0).0, 1e-12, "start");
    close(seg.end(), on_helix(TURNS * TAU).0, 1e-12, "end");
    near(seg.length().unwrap(), helix_length(), 1e-14, "length");
    let (t0, t1) = seg.tangents().unwrap();
    assert!((t0 - on_helix(0.0).1).length() < 1e-12, "{t0:?}");
    assert!((t1 - on_helix(TURNS * TAU).1).length() < 1e-12, "{t1:?}");
    // a fifth of the way by length is a fifth of the turn
    let (p, t) = seg.along(0.2).unwrap();
    let (q, u) = on_helix(0.2 * TURNS * TAU);
    close(p, q, 1e-12, "a fifth along");
    assert!((t - u).length() < 1e-12, "{t:?}");
    // the curvature r / (r^2 + c^2), toward the axis
    let (k0, _) = seg.curvatures().unwrap();
    let want = R / (R * R + rise() * rise());
    assert!((k0 - Vec3::new(-want, 0.0, 0.0)).length() < 1e-14, "{k0:?}");
    // right-handed (the rise is along the axis it turns about)
    assert_eq!(hand(&seg), 1.0);
    // the points start and end where the helix does, every one on it
    let pts = path.points();
    close(pts[0], on_helix(0.0).0, 1e-12, "first point");
    close(*pts.last().unwrap(), seg.end(), 1e-12, "last point");
    for q in &pts {
        let radius = (q.x * q.x + q.y * q.y).sqrt();
        assert!((radius - R).abs() < 1e-9, "{q:?}");
    }
    assert!(pts.len() > 100, "{} points", pts.len());
    // and back to the pieces it came from
    assert_eq!(path.pieces().unwrap(), vec![helix()]);
}

/// A circle r = 1 along the helix, handed to `scx_make::sweep` as `Piece::Helix`: the tube,
/// its volume `pi L` (Pappus on the rotation-minimising frame). Main refused it
/// `Segments(0)`.
#[test]
fn a_circle_along_a_helix_sweeps_pi_l() {
    let path = PointPath {
        pieces: vec![PathPiece::Exact(vec![helix()])],
    };
    let (start, t0) = on_helix(0.0);
    let (body, faces) = swept(&path, &plane(start, t0));
    full(&body);
    // the exact route: `scx_make::sweep` along `Piece::Helix`, whose helix walls are its own
    // skin (`sweep_controlled`, Sampled `PathSkin`), not `scx_paths`' skin of segments
    assert_eq!(
        faces.basis,
        Some(Basis::Sampled {
            owed: Owed::PathSkin
        })
    );
    assert_eq!(
        faces.stations, 0,
        "scx_make's route, not the segments' skin"
    );
    near(volume(&body), PI * helix_length(), 1e-8, "pi L");
    // the stations: the start's section at the start, the middle's and the end's on the
    // helix where their fractions say, each square to the helix there
    let fraction = [0.0, faces.middle, 1.0];
    for (k, placed) in faces.placed.iter().enumerate() {
        let (p, t) = on_helix(fraction[k] * TURNS * TAU);
        close(placed.place(start), p, 1e-9, "station");
        assert!((placed.apply(t0) - t).length() < 1e-9, "station {k} square");
    }
}

/// The helix first, then a line on along its end tangent: both segments, in order, and the
/// tube's volume `pi (L + 10)`.
#[test]
fn a_helix_first() {
    let (end, t1) = on_helix(TURNS * TAU);
    let path = PointPath {
        pieces: vec![PathPiece::Exact(vec![
            helix(),
            Piece::Line {
                from: end,
                to: end + t1 * 10.0,
            },
        ])],
    };
    let segs = path.segs().unwrap();
    assert_eq!(segs.len(), 2, "main: 1, the helix dropped");
    assert!(matches!(segs[0], PathSeg::Helix { .. }));
    close(segs[0].end(), segs[1].start(), 1e-12, "joint");
    close(
        *path.points().first().unwrap(),
        on_helix(0.0).0,
        1e-12,
        "first point",
    );
    let total: f64 = segs.iter().map(|s| s.length().unwrap()).sum();
    near(total, helix_length() + 10.0, 1e-14, "length");
    let (start, t0) = on_helix(0.0);
    let (body, faces) = swept(&path, &plane(start, t0));
    full(&body);
    near(
        volume(&body),
        PI * (helix_length() + 10.0),
        1e-8,
        "pi (L + 10)",
    );
    close(faces.placed[2].place(start), end + t1 * 10.0, 1e-9, "end");
}

/// A line, then the helix on from its end, last: the tube's volume `pi (10 + L)`.
#[test]
fn a_helix_last() {
    let (start, t0) = on_helix(0.0);
    let from = start - t0 * 10.0;
    let path = PointPath {
        pieces: vec![PathPiece::Exact(vec![
            Piece::Line { from, to: start },
            helix(),
        ])],
    };
    let segs = path.segs().unwrap();
    assert_eq!(segs.len(), 2, "main: 1, the helix dropped");
    assert!(matches!(segs[1], PathSeg::Helix { .. }));
    let end = on_helix(TURNS * TAU).0;
    close(*path.points().last().unwrap(), end, 1e-12, "last point");
    let (body, faces) = swept(&path, &plane(from, t0));
    full(&body);
    near(
        volume(&body),
        PI * (helix_length() + 10.0),
        1e-8,
        "pi (10 + L)",
    );
    close(faces.placed[2].place(from), end, 1e-9, "end");
}

/// The helix reversed runs from its end to its start, keeps its hand and its length, and
/// reversed again is the helix as given (main: `Segs([])`, the helix gone).
#[test]
fn a_helix_reversed_twice() {
    let piece = PathPiece::Exact(vec![helix()]);
    let back = piece.clone().reversed();
    let back_segs = PointPath {
        pieces: vec![back.clone()],
    }
    .segs()
    .unwrap();
    assert_eq!(back_segs.len(), 1, "main: 0, the helix dropped");
    let b = back_segs[0];
    let (end, t1) = on_helix(TURNS * TAU);
    close(b.start(), end, 1e-12, "back start");
    close(b.end(), on_helix(0.0).0, 1e-9, "back end");
    assert!(
        (b.tangents().unwrap().0 + t1).length() < 1e-12,
        "back faces back"
    );
    near(b.length().unwrap(), helix_length(), 1e-14, "back length");
    assert_eq!(hand(&b), 1.0, "a helix keeps its hand run back");
    // the same screw: about -z, rising along it
    let PathPiece::Segs(_) = &back else {
        panic!("{back:?}")
    };
    let pieces = PointPath {
        pieces: vec![back.clone()],
    }
    .pieces()
    .unwrap();
    let [
        Piece::Helix {
            axis, angle, rise, ..
        },
    ] = pieces[..]
    else {
        panic!("{pieces:?}")
    };
    assert_eq!(axis, -UnitVec3::Z);
    assert_eq!((angle, rise), (TURNS * TAU, PITCH / TAU));
    // round again
    let again = PointPath {
        pieces: vec![back.clone().reversed()],
    }
    .segs()
    .unwrap();
    let PathSeg::Helix { .. } = again[0] else {
        panic!("{again:?}")
    };
    let seg = PointPath {
        pieces: vec![piece],
    }
    .segs()
    .unwrap()[0];
    for f in [0.0, 0.3, 0.75, 1.0] {
        let (p, t) = seg.along(f).unwrap();
        let (q, u) = again[0].along(f).unwrap();
        close(q, p, 1e-9, "twice reversed");
        assert!((t - u).length() < 1e-9, "twice reversed tangent at {f}");
    }
    // swept back from its end, the same tube
    let path = PointPath { pieces: vec![back] };
    let (body, _) = swept(&path, &plane(end, t1 * -1.0));
    near(volume(&body), PI * helix_length(), 1e-8, "pi L back");
}

/// The helix, then a cubic span on from its end: free-form, so the skin (Sampled
/// `PathSkin`) carries the circle along both, by the turn rule's stations (the pin has no
/// helix span to place by). The tube's volume is `pi` times the path's length; it starts at
/// the helix's start and ends at the span's end.
#[test]
fn a_helix_and_a_span_take_the_skin() {
    let (end, t1) = on_helix(TURNS * TAU);
    let span = SpaceBezier::cubic([
        end,
        end + t1 * 3.0,
        end + t1 * 6.0 + Vec3::new(2.0, 0.0, 0.0),
        end + t1 * 9.0 + Vec3::new(3.0, 0.0, 1.0),
    ])
    .unwrap();
    let path = PointPath {
        pieces: vec![
            PathPiece::Exact(vec![helix()]),
            PathPiece::Segs(vec![PathSeg::Bezier(span)]),
        ],
    };
    let segs = path.segs().unwrap();
    assert_eq!(segs.len(), 2, "main: 1, the helix dropped");
    let length = helix_length() + span.length().unwrap();
    let (start, t0) = on_helix(0.0);
    let (body, faces) = swept(&path, &plane(start, t0));
    full(&body);
    assert_eq!(
        faces.basis,
        Some(Basis::Sampled {
            owed: Owed::PathSkin
        })
    );
    assert!(faces.stations > 2 * 360, "{} stations", faces.stations);
    near(volume(&body), PI * length, 1e-3, "pi (L + span)");
    close(faces.placed[0].place(start), start, 1e-9, "start");
    close(faces.placed[2].place(start), span.end(), 1e-6, "end");
    // the middle station on the helix, where its fraction of the length says
    let phi = faces.middle * length / helix_length() * TURNS * TAU;
    assert!(phi < TURNS * TAU, "{phi}");
    close(
        faces.placed[1].place(start),
        on_helix(phi).0,
        1e-6,
        "middle",
    );
}

/// A profile leaning on the helix on the skin is refused by name: the guard holding its
/// sections apart has no helix stretch (as the exact sweep's has none).
#[test]
fn a_leaning_profile_on_a_helix_skin_is_refused_by_name() {
    let (end, t1) = on_helix(TURNS * TAU);
    let span = SpaceBezier::cubic([end, end + t1 * 3.0, end + t1 * 6.0, end + t1 * 9.0]).unwrap();
    let path = PointPath {
        pieces: vec![
            PathPiece::Exact(vec![helix()]),
            PathPiece::Segs(vec![PathSeg::Bezier(span)]),
        ],
    };
    let (start, t0) = on_helix(0.0);
    let lean = (t0 + Vec3::new(0.0, 0.0, -0.5))
        .normalized()
        .unwrap()
        .as_vec();
    let e = sweep(&path, &plane(start, lean)).unwrap_err();
    assert_eq!(e, PathSweepCause::HelixOblique { piece: 0 });
    assert_eq!(e.name(), "helix_oblique");
}
