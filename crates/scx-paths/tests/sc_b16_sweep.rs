// Written for solidcorex. Apache-2.0.
//! SolidCraft's path-sweep tests (PF3018 batch B16): `crates/kernel-solidcore/src/sweep_path.rs`
//! (polylines in space, the slanted profile at every mitre, the frustum of an end scale, the
//! twist, the parallel and direction orientations) and `crates/kernel-solidcore/src/
//! sweep_rails_tests.rs` (guide rails), restated on `sweep_point_path` and
//! `sweep_point_path_open`, each judged against its closed form.
//!
//! The application measured on meshes (tolerances of 2e-3 to 3e-2); scx measures the exact
//! walls, so the closed forms are held tighter where the walls are exact (lines and arcs) and to
//! the application's bound where they are a skin through stations (Sampled, `Owed::PathSkin`).
//! Removed from the application's tests, on purpose: the counts of union operands of
//! `a_rail_along_a_dense_polyline_joins_its_runs_in_a_balanced_union` (the application's
//! SMLib wrapper's instrumentation, not geometry), and the "three rails" and "rails with a twist
//! or scale" refusals of `rails_the_sweep_cannot_follow_are_refused` (a `PathFrame` cannot hold
//! either: `Rails` is one or two, rails and a `Shape` are separate variants).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods // closed forms in std's libm; the tested paths use fmath
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::{
    LawFault, MakeError, Orientation, PathFrame, Rail, RailFault, RailFit, Rails, Refusal, Shape,
};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_paths::{
    PathPiece, PathSeg, PathSweepCause, PointPath, SpaceBezier, sweep_point_path,
    sweep_point_path_open,
};
use scx_planar::{Polycurve, Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn unit(v: Vec3) -> UnitVec3 {
    v.normalized().unwrap()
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

fn sheet_area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want} (relative {rel:e})"
    );
}

/// The body is one valid solid (`Class::Sheet` for a sheet).
fn checked(body: &Brep, class: scx_check::Class) {
    let d = doc();
    let mut plain = scx_brep::op::PlainCx::new();
    let report = scx_check::check(body, &mut plain.cx(&d), scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, class);
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

fn circle(r: f64) -> Region {
    region(
        vec![Segment::circle(p2(0.0, 0.0), r, Sense::Forward)],
        vec![],
    )
}

fn square_loop(h: f64) -> Vec<Segment> {
    let c = [(-h, -h), (h, -h), (h, h), (-h, h)];
    (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(p2(a.0, a.1), p2(b.0, b.1))
        })
        .collect()
}

fn square(h: f64) -> Region {
    region(square_loop(h), vec![])
}

/// SolidCraft's `Plane::XY`.
fn xy() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

/// The plane at `at` square to `t` (SolidCraft's `Plane::from_normal`).
fn from_normal(at: Point3, t: Vec3) -> Frame {
    let hint = if t.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    Frame::new(at, t, hint).unwrap()
}

fn polyline(points: Vec<Point3>) -> PointPath {
    PointPath {
        pieces: vec![PathPiece::Polyline(points)],
    }
}

fn segs(s: Vec<PathSeg>) -> PointPath {
    PointPath {
        pieces: vec![PathPiece::Segs(s)],
    }
}

/// The z axis from 0 to `h`, one line.
fn up(h: f64) -> PointPath {
    segs(vec![PathSeg::Line {
        a: Point3::ORIGIN,
        b: p3(0.0, 0.0, h),
    }])
}

fn shaped(orientation: Orientation, twist: f64, end_scale: f64) -> PathFrame {
    PathFrame::Shaped(Shape {
        orientation,
        twist,
        end_scale,
    })
}

const PLAIN: PathFrame = PathFrame::Shaped(Shape::PLAIN);

fn solid_by(
    region: &Region,
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
) -> Result<Brep, PathSweepCause> {
    run(|cx| {
        sweep_point_path(region, plane, path, frame, cx, &mut Budget::unlimited()).map(|m| m.body)
    })
}

fn sheet_by(
    chain: &Polycurve,
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
) -> Result<Brep, PathSweepCause> {
    run(|cx| {
        sweep_point_path_open(chain, plane, path, frame, cx, &mut Budget::unlimited())
            .map(|m| m.body)
    })
}

fn chain(s: Vec<Segment>) -> Polycurve {
    Polycurve::new(s, doc().resolution()).unwrap()
}

/// A polyline rail (a degree 1 NURBS curve through the points); two points are a line.
fn rail(at: &[Point3]) -> Rail {
    if let [from, to] = *at {
        return Rail::Line { from, to };
    }
    let n = at.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    let points = at.iter().map(|q| [q.x, q.y, q.z]).collect();
    let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
    Rail::Nurbs(Arc::new(c))
}

fn railed(rails: Rails, fit: RailFit) -> PathFrame {
    PathFrame::Railed { rails, fit }
}

/// Points along every edge curve of `b`, `n` a curve.
fn edge_points(b: &Brep, n: u32) -> Vec<Vec<Point3>> {
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => Some(
                (0..=n)
                    .map(|i| {
                        curve
                            .point(interval.min() + interval.length() * f64::from(i) / f64::from(n))
                    })
                    .collect(),
            ),
            EdgeShape::Collapsed => None,
        })
        .collect()
}

/// The box of `b`'s edges, by points along them.
fn edge_box(b: &Brep) -> (Point3, Point3) {
    let mut lo = p3(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = p3(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for q in edge_points(b, 400).into_iter().flatten() {
        lo = p3(lo.x.min(q.x), lo.y.min(q.y), lo.z.min(q.z));
        hi = p3(hi.x.max(q.x), hi.y.max(q.y), hi.z.max(q.z));
    }
    (lo, hi)
}

fn polyline_length(p: &[Point3]) -> f64 {
    p.windows(2).map(|w| w[0].distance(w[1])).sum()
}

/// SolidCraft's `sweeps_along_3d_paths` (`sweep_path.rs`): a circle of radius 2 along a
/// 41-point polyline on a quarter of a helix-like curve, mitred at each point, is
/// `area x length` (a mitre loses on the inside what it gains on the outside); a wall per line
/// and two caps. A holed square (6 x 6 less 2 x 2) along an L of two 20 mm legs is
/// `32 x 40`. A path of one point, or with a point not finite, is refused.
#[test]
fn sweeps_along_3d_paths() {
    let path: Vec<Point3> = (0..=40)
        .map(|i| {
            let t = f64::from(i) / 40.0 * FRAC_PI_2;
            p3(30.0 * t.sin(), 30.0 * (1.0 - t.cos()), 10.0 * t)
        })
        .collect();
    let len = polyline_length(&path);
    let plane = from_normal(path[0], path[1] - path[0]);
    let b = solid_by(&circle(2.0), &plane, &polyline(path), &PLAIN).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(measure(&b).volume, PI * 4.0 * len, 1e-6, "tube volume");
    assert_eq!(
        b.faces().len(),
        40 + 2,
        "a wall along each line and two caps"
    );
    let ell = polyline(vec![
        Point3::ORIGIN,
        p3(0.0, 0.0, 20.0),
        p3(20.0, 0.0, 20.0),
    ]);
    let holed = region(
        square_loop(3.0),
        vec![
            square_loop(1.0)
                .iter()
                .rev()
                .map(Segment::reversed)
                .collect(),
        ],
    );
    let b = solid_by(&holed, &xy(), &ell, &PLAIN).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(measure(&b).volume, 32.0 * 40.0, 1e-9, "holed L volume");
    let one = solid_by(&holed, &xy(), &polyline(vec![Point3::ORIGIN]), &PLAIN);
    assert!(one.is_err(), "{one:?}");
    let nan = solid_by(
        &holed,
        &xy(),
        &polyline(vec![Point3::ORIGIN, p3(f64::NAN, 0.0, 0.0)]),
        &PLAIN,
    );
    assert!(nan.is_err(), "{nan:?}");
}

/// SolidCraft's `a_slanted_profile_meets_itself_at_every_mitre` (`sweep_path.rs`): a 4 x 4
/// square drawn flat on the XY plane, swept along a polyline rising steeply from it
/// (`(10 sin 0.2 i, 0, i)`, i = 0 to 20) whose lines are shorter than the slant: each line's
/// walls reach both its mitres, so the volume is the section square to the path times its
/// length, `16 cos(slant) L` (a line carried short of a mitre leaves a notch).
#[test]
fn a_slanted_profile_meets_itself_at_every_mitre() {
    let path: Vec<Point3> = (0..=20)
        .map(|i| p3((f64::from(i) * 0.2).sin() * 10.0, 0.0, f64::from(i)))
        .collect();
    let len = polyline_length(&path);
    let slant = unit(path[1] - path[0]).z;
    let b = solid_by(&square(2.0), &xy(), &polyline(path), &PLAIN).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(
        measure(&b).volume,
        16.0 * slant * len,
        1e-6,
        "slanted volume",
    );
}

/// SolidCraft's `scaled_sweep_is_a_frustum` (`sweep_path.rs`): a circle of radius 10 swept 40
/// up a line to an end scale of a half is the cone frustum, its volume and lateral area
/// analytic; its end cap is the circle of radius 5; the sheet sweep of the circle's curve is
/// the lateral face alone.
#[test]
fn scaled_sweep_is_a_frustum() {
    let (big, h, k) = (10.0, 40.0, 0.5);
    let small = big * k;
    let frame = shaped(Orientation::Perpendicular, 0.0, k);
    let b = solid_by(&circle(big), &xy(), &up(h), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    let m = measure(&b);
    let volume = PI * h * (big * big + big * small + small * small) / 3.0;
    let lateral = PI * (big + small) * (h * h + (big - small).powi(2)).sqrt();
    let caps = PI * (big * big + small * small);
    near(m.volume, volume, 1e-6, "frustum volume");
    near(m.area - caps, lateral, 1e-6, "frustum lateral area");
    let top = edge_points(&b, 400)
        .into_iter()
        .flatten()
        .filter(|q| (q.z - h).abs() < 1e-6)
        .map(|q| q.x.hypot(q.y))
        .fold(0.0, f64::max);
    assert!((top - small).abs() < 1e-6, "end radius {top}");
    let rim = chain(vec![Segment::circle(p2(0.0, 0.0), big, Sense::Forward)]);
    let sheet = sheet_by(&rim, &xy(), &up(h), &frame).unwrap();
    checked(&sheet, scx_check::Class::Sheet);
    near(sheet_area(&sheet), lateral, 1e-6, "sheet lateral area");
}

/// The angles about the z axis at which `b`'s edges cross the plane at height `z`.
fn corner_angles(b: &Brep, z: f64) -> Vec<f64> {
    let mut out = Vec::new();
    for e in edge_points(b, 4000) {
        for w in e.windows(2) {
            let (a, c) = (w[0], w[1]);
            if (a.z - z) * (c.z - z) <= 0.0 && (a.z - c.z).abs() > 1e-9 {
                let t = (z - a.z) / (c.z - a.z);
                let (x, y) = (a.x + (c.x - a.x) * t, a.y + (c.y - a.y) * t);
                out.push(y.atan2(x));
            }
        }
    }
    out
}

/// SolidCraft's `twisted_sweep_turns_in_proportion` (`sweep_path.rs`): a 10 x 10 square swept
/// 40 up a line with a quarter turn of twist: the section a quarter, half and all the way up is
/// turned by that share of the twist (its corners, at 45 degrees and every quarter turn on,
/// turned with it), right hand about the path, and the volume is the prism's, 4000. One wall a
/// side and two caps.
#[test]
fn twisted_sweep_turns_in_proportion() {
    let (h, twist) = (40.0, 90f64.to_radians());
    let b = solid_by(
        &square(5.0),
        &xy(),
        &up(h),
        &shaped(Orientation::Perpendicular, twist, 1.0),
    )
    .unwrap();
    checked(&b, scx_check::Class::Solid);
    near(measure(&b).volume, 100.0 * h, 1e-6, "twisted prism volume");
    let off = |a: f64, want: f64| {
        let d = (a - want).rem_euclid(FRAC_PI_2);
        d.min(FRAC_PI_2 - d)
    };
    for (z, turned) in [(h / 2.0, twist / 2.0), (h, twist), (h / 4.0, twist / 4.0)] {
        let angles = corner_angles(&b, z);
        assert!(angles.len() >= 4, "seams at {z}: {angles:?}");
        for a in &angles {
            assert!(
                off(*a, FRAC_PI_4 + turned) < 0.2f64.to_radians(),
                "at {z}: {} vs {}",
                a.to_degrees(),
                (FRAC_PI_4 + turned).to_degrees()
            );
        }
    }
    // right hand about +z: the corner at 45 degrees reaches 135 degrees at the top
    let end = corner_angles(&b, h);
    assert!(
        end.iter()
            .any(|a| (a - (FRAC_PI_4 + twist)).abs() < 0.2f64.to_radians()),
        "{end:?}"
    );
    assert_eq!(b.faces().len(), 6);
}

/// The helicoid strip of SolidCraft's `twist_turns_about_the_path_whatever_the_profiles_plane`
/// (`sweep_path.rs`, solidcraft#12337): a line 20 long from the path, drawn on `plane`, swept 40
/// along x with a quarter turn of twist: its far end stands along z (the box reaches 20 in y
/// and z) and its area is the strip's, `40 int_0^20 sqrt(1 + (k r)^2) dr`, `k = (pi / 2) / 40`.
fn twisted_strip(name: &str, plane: &Frame, line: Segment) {
    let path = segs(vec![PathSeg::Line {
        a: Point3::ORIGIN,
        b: p3(40.0, 0.0, 0.0),
    }]);
    let k = FRAC_PI_2 / 40.0;
    let strip = |r: f64| 0.5 * r * (1.0 + (k * r).powi(2)).sqrt() + (k * r).asinh() / (2.0 * k);
    let area = 40.0 * strip(20.0);
    let frame = shaped(Orientation::Perpendicular, FRAC_PI_2, 1.0);
    let sheet = sheet_by(&chain(vec![line]), plane, &path, &frame)
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    checked(&sheet, scx_check::Class::Sheet);
    let (_, hi) = edge_box(&sheet);
    assert!(
        (hi.z - 20.0).abs() < 0.05 && (hi.y - 20.0).abs() < 0.05,
        "{name}: y to {}, z to {}",
        hi.y,
        hi.z
    );
    near(sheet_area(&sheet), area, 1e-3, name);
}

/// The twisted strip drawn on the YZ plane, square to the path (sketch x along y, normal x).
#[test]
fn twist_turns_about_the_path_whatever_the_profiles_plane() {
    let yz = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    twisted_strip("YZ", &yz, Segment::line(p2(0.0, 0.0), p2(20.0, 0.0)));
}

/// The twisted strip drawn on the XY plane, the path's own plane: the twist turns it about the
/// path as on the YZ plane.
#[test]
fn twist_turns_about_the_path_drawn_in_the_path_s_plane() {
    twisted_strip("XY", &xy(), Segment::line(p2(0.0, 0.0), p2(0.0, 20.0)));
}

/// An eighth (`turn` = pi / 4) or a quarter of the circle of radius 30 in the XZ plane, from
/// the origin rising up z: 61 points.
fn arc_xz(turn: f64) -> Vec<Point3> {
    (0..=60)
        .map(|i| {
            let t = f64::from(i) / 60.0 * turn;
            p3(30.0 * (1.0 - t.cos()), 0.0, 30.0 * t.sin())
        })
        .collect()
}

/// SolidCraft's `parallel_sweep_keeps_the_profile_square_to_its_normal` (`sweep_path.rs`): a
/// 6 x 6 square kept as drawn along a polyline on an eighth of a circle of radius 30 (the path
/// ends leaning 45 degrees from the profile's normal): the volume is its area times the path's
/// rise, and the body tops out flat at the path's end. A path that turns to run along the
/// profile's plane (a quarter circle) is refused. SolidCraft's least crossing angle is 5
/// degrees.
#[test]
fn parallel_sweep_keeps_the_profile_square_to_its_normal() {
    let rise = 30.0 * FRAC_PI_4.sin();
    let frame = shaped(
        Orientation::Parallel {
            least_crossing: 5f64.to_radians(),
        },
        0.0,
        1.0,
    );
    let b = solid_by(&square(3.0), &xy(), &polyline(arc_xz(FRAC_PI_4)), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(measure(&b).volume, 36.0 * rise, 1e-6, "translated volume");
    let (lo, hi) = edge_box(&b);
    assert!(
        (hi.z - rise).abs() < 1e-6 && lo.z.abs() < 1e-6,
        "{lo:?} {hi:?}"
    );
    // the top is flat: its four corners at the path's end height
    let tops = b
        .vertices()
        .filter(|v| (v.point().z - rise).abs() < 1e-6)
        .count();
    assert!(tops >= 4, "flat top: {tops} vertices");
    let quarter = solid_by(&square(3.0), &xy(), &polyline(arc_xz(FRAC_PI_2)), &frame);
    assert!(quarter.is_err(), "{quarter:?}");
}

/// SolidCraft's `direction_orientation_follows_the_vector` (`sweep_path.rs`): a 6 x 6 square
/// kept square to y along a polyline on a quarter circle in the XZ plane: in a plane square to
/// the direction that is the rotation-minimising frame too, so the volume is the area times
/// the path's length and the sides facing +-y stay at y = +-3. A path running along the
/// direction is refused. SolidCraft's least sine is 1e-3. `plane` is the profile's; drawn
/// at `lean` off square to the first line, the square is carried as drawn (the pin's
/// `controlled_stations` maps the profile where it lies), each line's prism reaching both its
/// mitres, so the section square to the path is the square's area times `cos(lean)`.
fn upright_square(plane: &Frame, lean: f64) {
    let path = arc_xz(FRAC_PI_2);
    let len = polyline_length(&path) * lean.cos();
    let frame = shaped(
        Orientation::Direction {
            along: unit(Vec3::Y),
            least_sine: 1e-3,
        },
        0.0,
        1.0,
    );
    let b = solid_by(&square(3.0), plane, &polyline(path), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(measure(&b).volume, 36.0 * len, 1e-6, "upright volume");
    let (lo, hi) = edge_box(&b);
    assert!(
        (hi.y - 3.0).abs() < 1e-6 && (lo.y + 3.0).abs() < 1e-6,
        "{lo:?} {hi:?}"
    );
    let along = shaped(
        Orientation::Direction {
            along: unit(Vec3::Z),
            least_sine: 1e-3,
        },
        0.0,
        1.0,
    );
    let e = solid_by(&square(3.0), &xy(), &up(10.0), &along);
    assert!(e.is_err(), "{e:?}");
}

/// The upright square drawn square to the polyline's first line (the case as scx takes it).
#[test]
fn direction_orientation_follows_the_vector() {
    let path = arc_xz(FRAC_PI_2);
    let first = path[1] - path[0];
    upright_square(&Frame::new(Point3::ORIGIN, first, Vec3::X).unwrap(), 0.0);
}

/// The upright square drawn on the XY plane, as the application draws it: half a step (0.75
/// degrees) off square to the polyline's first line, carried as drawn (the application's
/// mesh-measured `5e-3` cannot tell it from square; the pin's map, and scx, carry it tilted).
#[test]
fn direction_orientation_follows_the_vector_drawn_flat() {
    upright_square(&xy(), FRAC_PI_2 / 120.0);
}

/// The plane through the origin tilted `tilt` about x off square to the z axis.
fn tilted(tilt: f64) -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -tilt.sin(), tilt.cos()),
        Vec3::X,
    )
    .unwrap()
}

/// The body is one solid with no finding at all (`Scope::Full`, nothing undecided).
fn full(body: &Brep, what: &str) {
    let d = doc();
    let mut plain = scx_brep::op::PlainCx::new();
    let report = scx_check::check(body, &mut plain.cx(&d), scx_check::Scope::Full).unwrap();
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{what}: {:?} {:?}",
        report.list,
        report.undecided
    );
    assert_eq!(report.class, scx_check::Class::Solid, "{what}");
}

/// The body of `region` in `plane` swept by `frame` along `path`, built on the exact walls
/// (no skin stations).
fn walled(region: &Region, plane: &Frame, path: &PointPath, frame: &PathFrame) -> Brep {
    let (b, stations) = run(|cx| {
        sweep_point_path(region, plane, path, frame, cx, &mut Budget::unlimited())
            .map(|m| (m.body, m.faces.stations))
    })
    .unwrap();
    assert_eq!(stations, 0, "the exact walls, not the skin");
    b
}

fn placement_refused(e: &PathSweepCause) -> bool {
    matches!(
        e,
        PathSweepCause::Make(MakeError::Refused(Refusal::Placement { .. }))
    )
}

/// A twist and an end scale act about the path where it leaves the profile, whatever plane
/// the profile is drawn in (PF3565, SolidCraft's `controlled_stations`, solidcraft#12337): a
/// 6 x 6 square tilted `tilt` about x off square to the z axis, swept 40 up it with a quarter
/// turn and an end scale of 2, turns and grows about the axis. The map from the square's
/// `(u, v)` and the height `s` is `(k x, k y, z + s)`, `k = 1 + s / 40`, whose Jacobian is
/// `k^2 cos(tilt)` plus a term odd in `v` (the twist adds one odd in the centroid's offset,
/// here zero), so the volume is `36 cos(tilt) 40 (e^2 + e + 1) / 3` with `e = 2`. These
/// refused `Placement` before, then took the skin (PF3565); along the line they now take the
/// exact procedural walls (PF5849), Full clean. The square drawn facing back down the axis (flat on the
/// plane `-z`) under both laws, or twisted up a line into a bend, is built on the procedural
/// walls (PF3673); a tilted one twisted through a polyline's corners is still refused (PF3672,
/// PF3708).
#[test]
fn a_tilted_profile_turns_and_grows_about_the_path_s_start() {
    let laws = shaped(Orientation::Perpendicular, FRAC_PI_2, 2.0);
    let grown = 40.0 * (4.0 + 2.0 + 1.0) / 3.0;
    for tilt in [0.3f64, -0.6] {
        let b = walled(&square(3.0), &tilted(tilt), &up(40.0), &laws);
        full(&b, "tilted");
        near(
            measure(&b).volume,
            36.0 * tilt.cos() * grown,
            2e-3,
            "tilted volume",
        );
        let (_, hi) = edge_box(&b);
        // the top section grows square to the axis only: its rise along it is kept
        near(hi.z, 40.0 + 3.0 * tilt.sin().abs(), 2e-3, "top");
    }
    // the square facing back, twisted and scaled: built on the procedural walls, the plain
    // volume (PF3673; refused `Placement` before)
    let back = Frame::new(Point3::ORIGIN, -Vec3::Z, Vec3::X).unwrap();
    let b = solid_by(&square(3.0), &back, &up(40.0), &laws).unwrap();
    full(&b, "facing back");
    near(measure(&b).volume, 36.0 * grown, 1e-7, "facing back volume");
    // facing back up a line into a bend, twisted: built, each vertex path cut at the joint
    // (PF3673), the square's centroid on the path so Pappus's volume
    let bend = segs(vec![
        PathSeg::Line {
            a: Point3::ORIGIN,
            b: p3(0.0, 0.0, 10.0),
        },
        PathSeg::Arc {
            a: p3(0.0, 0.0, 10.0),
            centre: p3(10.0, 0.0, 10.0),
            axis: Vec3::Y,
            angle: FRAC_PI_2,
        },
    ]);
    let twisted = shaped(Orientation::Perpendicular, FRAC_PI_2, 1.0);
    let b = solid_by(&square(3.0), &back, &bend, &twisted).unwrap();
    full(&b, "facing back bend");
    near(
        measure(&b).volume,
        36.0 * (10.0 + 5.0 * PI),
        1e-7,
        "facing back bend volume",
    );
    // a twist and an end scale together through a polyline's corners, tilted: refused, as
    // the skin there fails Full for the square profile too (PF3672)
    let e = solid_by(
        &square(3.0),
        &tilted(0.3),
        &polyline(arc_xz(FRAC_PI_2)),
        &laws,
    )
    .unwrap_err();
    assert!(placement_refused(&e), "{e:?}");
    // a direction kept upright, twisted, as drawn tilted
    let upright = shaped(
        Orientation::Direction {
            along: unit(Vec3::Y),
            least_sine: 1e-3,
        },
        FRAC_PI_4,
        1.0,
    );
    let b = walled(&square(3.0), &tilted(0.3), &up(40.0), &upright);
    full(&b, "upright twisted");
    near(
        measure(&b).volume,
        36.0 * 0.3f64.cos() * 40.0,
        2e-3,
        "upright twisted volume",
    );
}

/// A tilted profile's walls fold where its twist or end scale turns or shrinks it faster
/// than it rises along the path (PF3565, pt-review-3): the pin's `controlled_stations`
/// carries it without a test and the walls cross themselves (a 6 x 6 square tilted 1.2
/// about x, twisted a whole turn up 40: Full `FacesCross` 0.68 to 18.7 deep). Decided from
/// the laws before any station, `|n . t0| > |n x t0| r (|theta'| + |k'| / k)` at the least
/// scale (`r` the square's reach, `3 sqrt 2`), refused `LawFault::Crossing` where it first
/// fails: at the start for a twist, where `k` has shrunk for an end scale. A quarter turn at
/// the same tilt keeps the bound and builds, Full clean, at the carried volume `36 cos(1.2)
/// 40`. The bound is sufficient, not necessary: a tilt of 0.5 under four turns folds by the
/// Jacobian at the square's corners and is refused, and 0.5 under two turns builds, Full
/// clean too (PF5874).
#[test]
fn a_tilted_profile_whose_laws_fold_it_is_refused() {
    let perpendicular = |twist, end_scale| shaped(Orientation::Perpendicular, twist, end_scale);
    let crossing = |e: PathSweepCause| match e {
        PathSweepCause::Make(MakeError::Refused(Refusal::Law(LawFault::Crossing {
            stop: scx_make::Stop::At(at),
        }))) => at,
        e => panic!("{e:?}"),
    };
    for (tilt, twist) in [(1.2, TAU), (1.4, PI), (1.0, 3.0 * TAU), (0.5, 4.0 * TAU)] {
        let e = solid_by(
            &square(3.0),
            &tilted(tilt),
            &up(40.0),
            &perpendicular(twist, 1.0),
        )
        .unwrap_err();
        assert_eq!(crossing(e), 0.0, "tilt {tilt} twist {twist}");
    }
    // the scale shrinking to 0.05: the bound fails where `k` falls to
    // `sigma r |k'| / c` = 0.2592, 0.7798 of the way up
    let (c, sigma) = (1.2f64.cos(), 1.2f64.sin());
    let k = sigma * 3.0 * 2f64.sqrt() * (0.95 / 40.0) / c;
    let e = solid_by(
        &square(3.0),
        &tilted(1.2),
        &up(40.0),
        &perpendicular(0.0, 0.05),
    )
    .unwrap_err();
    near(
        crossing(e),
        (1.0 - k) / 0.95,
        1e-12,
        "where the scale folds",
    );
    for (tilt, twist) in [(1.2, FRAC_PI_2), (0.5, 2.0 * TAU)] {
        let b = walled(
            &square(3.0),
            &tilted(tilt),
            &up(40.0),
            &perpendicular(twist, 1.0),
        );
        // Both Full clean. Two turns at 0.5 lean neighbouring walls to each other at the
        // corners `(3, -+3 cos t, -+3 sin t)`, which they leave 32 degrees apart: the bands
        // there are proved on the walls' definitions (PF5874, `scx-check` band "Sharp
        // creases"), where on their nets the pair was asked whole and left undecided at the
        // start corner.
        full(&b, &format!("tilt {tilt} twist {twist}"));
        near(
            measure(&b).volume,
            36.0 * tilt.cos() * 40.0,
            1e-8,
            "within the bound",
        );
    }
}

/// A tilted profile twisted through a polyline's corners stays refused `Placement`, as on
/// main (PF3565; the corner's mitred section misses the arriving run's walls, PF3708): the
/// 6 x 6 square tilted 0.6 about x, three radians of twist along 30 chords of a quarter
/// circle of radius 20 built with Full `FacesCross` when let through (pt-review-3). The
/// end scale alone through the corners is carried (the review's `8.6e-6`, Full clean).
#[test]
fn a_tilted_profile_twisted_through_corners_is_refused() {
    let quarter: Vec<Point3> = (0..=30)
        .map(|i| {
            let t = f64::from(i) / 30.0 * FRAC_PI_2;
            p3(20.0 * (1.0 - t.cos()), 0.0, 20.0 * t.sin())
        })
        .collect();
    for twist in [3.0, 0.5] {
        let e = solid_by(
            &square(3.0),
            &tilted(0.6),
            &polyline(quarter.clone()),
            &shaped(Orientation::Perpendicular, twist, 1.0),
        )
        .unwrap_err();
        assert!(placement_refused(&e), "twist {twist}: {e:?}");
    }
}

/// The polyline z axis from 0 to 40 (the rails tests' `up`).
fn up_points() -> PointPath {
    polyline(vec![Point3::ORIGIN, p3(0.0, 0.0, 40.0)])
}

/// SolidCraft's `a_rail_closing_in_scales_a_circle_into_a_frustum` (`sweep_rails_tests.rs`):
/// a rail from the circle's edge at radius 10 in to radius 5 at the top scales the circle into
/// the frustum: volume `pi h (R^2 + R r + r^2) / 3`, area `pi (R + r)` times the slant height
/// and the two discs; the body ends at z = 40.
#[test]
fn a_rail_closing_in_scales_a_circle_into_a_frustum() {
    let frame = railed(
        Rails::One(rail(&[p3(10.0, 0.0, 0.0), p3(5.0, 0.0, 40.0)])),
        RailFit::Scale,
    );
    let b = solid_by(&circle(10.0), &xy(), &up_points(), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    let m = measure(&b);
    let volume = PI * 40.0 / 3.0 * (100.0 + 50.0 + 25.0);
    let area = PI * 15.0 * (40.0f64 * 40.0 + 25.0).sqrt() + PI * 100.0 + PI * 25.0;
    near(m.volume, volume, 2e-3, "frustum volume");
    near(m.area, area, 2e-3, "frustum area");
    let (_, hi) = edge_box(&b);
    assert!((hi.z - 40.0).abs() < 1e-9, "{hi:?}");
}

/// SolidCraft's `a_stretching_rail_widens_a_square_one_way` (`sweep_rails_tests.rs`): a
/// stretching rail from x = 5 out to x = 10 doubles the square's width along x by the top and
/// leaves its depth along y: sections `10 x 10 k` with `k = 1 + z / 40`, volume `100 40 1.5`.
#[test]
fn a_stretching_rail_widens_a_square_one_way() {
    let frame = railed(
        Rails::One(rail(&[p3(5.0, 0.0, 0.0), p3(10.0, 0.0, 40.0)])),
        RailFit::Stretch,
    );
    let b = solid_by(&square(5.0), &xy(), &up_points(), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(measure(&b).volume, 6000.0, 1e-3, "stretched volume");
    let (lo, hi) = edge_box(&b);
    assert!(
        (hi.x - 10.0).abs() < 1e-3 && (lo.x + 10.0).abs() < 1e-3,
        "{lo:?} {hi:?}"
    );
    assert!(
        (hi.y - 5.0).abs() < 1e-3 && (lo.y + 5.0).abs() < 1e-3,
        "{lo:?} {hi:?}"
    );
}

/// SolidCraft's `a_scaling_rail_grows_a_square_both_ways` (`sweep_rails_tests.rs`): the same
/// rail scaling evenly grows the square both ways, sections `100 k^2`, volume
/// `100 int (1 + z / 40)^2 dz = 100 40 7 / 3`; the box reaches y = 10.
#[test]
fn a_scaling_rail_grows_a_square_both_ways() {
    let frame = railed(
        Rails::One(rail(&[p3(5.0, 0.0, 0.0), p3(10.0, 0.0, 40.0)])),
        RailFit::Scale,
    );
    let b = solid_by(&square(5.0), &xy(), &up_points(), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(
        measure(&b).volume,
        100.0 * 40.0 * 7.0 / 3.0,
        2e-3,
        "scaled volume",
    );
    let (_, hi) = edge_box(&b);
    assert!((hi.y - 10.0).abs() < 1e-3, "{hi:?}");
}

/// SolidCraft's `a_parallel_rail_along_a_curved_path_keeps_the_section`
/// (`sweep_rails_tests.rs`): along a quarter circle of radius 30 (one arc), a rail 5 mm out
/// from the path (a 181-point polyline on the quarter circle of radius 35) leaves the circle of
/// radius 5 as it is: the quarter torus, `pi r^2 R pi / 2` (Pappus).
#[test]
fn a_parallel_rail_along_a_curved_path_keeps_the_section() {
    let path = segs(vec![PathSeg::Arc {
        a: Point3::ORIGIN,
        centre: p3(30.0, 0.0, 0.0),
        axis: Vec3::Y,
        angle: FRAC_PI_2,
    }]);
    let points: Vec<Point3> = (0..=180)
        .map(|i| {
            let a = FRAC_PI_2 * f64::from(i) / 180.0;
            p3(30.0 - 35.0 * a.cos(), 0.0, 35.0 * a.sin())
        })
        .collect();
    let frame = railed(Rails::One(rail(&points)), RailFit::Scale);
    let b = solid_by(&circle(5.0), &xy(), &path, &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(
        measure(&b).volume,
        PI * 25.0 * 30.0 * FRAC_PI_2,
        1e-6,
        "quarter torus volume",
    );
}

/// The quarter circles of radius 30 (path) and 35 (rail) as 33-point polylines, 31 mitres.
fn dense_quarter(radius: f64) -> Vec<Point3> {
    let n = 32;
    (0..=n)
        .map(|i| {
            let a = FRAC_PI_2 * f64::from(i) / f64::from(n);
            p3(30.0 - radius * a.cos(), 0.0, radius * a.sin())
        })
        .collect()
}

/// SolidCraft's `a_rail_along_a_dense_polyline_joins_its_runs_in_a_balanced_union`
/// (`sweep_rails_tests.rs`, #14451) as scx takes it, the circle of radius 5 drawn square to
/// the first line: every run's rail chord is parallel to its path chord, so the rail keeps the
/// r5 circle, a mitred tube of volume `pi r^2 L` over the polyline's length `L` (the outer side
/// of a mitre gains what the inner loses). (The application's count of union operands, its
/// SMLib wrapper's, is not geometry and is not ported.)
#[test]
fn a_rail_along_a_dense_polyline_joins_its_runs_in_a_balanced_union() {
    let path = dense_quarter(30.0);
    let plane = Frame::new(Point3::ORIGIN, path[1] - path[0], Vec3::Y).unwrap();
    let frame = railed(Rails::One(rail(&dense_quarter(35.0))), RailFit::Scale);
    let b = solid_by(&circle(5.0), &plane, &polyline(path.clone()), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(
        measure(&b).volume,
        PI * 25.0 * polyline_length(&path),
        1e-6,
        "mitred tube volume",
    );
}

/// The application's case: the circle drawn flat on the XY plane at the path's start, tilted
/// half a step `d / 2` off the first line. Each run carries that section as it is, oblique
/// cylinders whose sections parallel to the profile are the r5 circle, volume
/// `pi r^2 L cos(d / 2)`.
#[test]
fn a_rail_along_a_dense_polyline_carries_a_profile_drawn_flat() {
    let frame = railed(Rails::One(rail(&dense_quarter(35.0))), RailFit::Scale);
    let b = solid_by(&circle(5.0), &xy(), &polyline(dense_quarter(30.0)), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    let d = FRAC_PI_2 / 32.0;
    let length = 32.0 * 60.0 * (d / 2.0).sin();
    near(
        measure(&b).volume,
        PI * 25.0 * length * (d / 2.0).cos(),
        1e-6,
        "oblique runs' volume",
    );
}

/// SolidCraft's `two_rails_carry_a_line_between_arcs` (`sweep_rails_tests.rs`): two rails
/// bulging apart along arcs of radius 25 about `(-+5, 0, 20)`, through `x = +-10` at z = 0 and
/// z = 40 (401-point polylines), carry a line between them 40 up z: the sheet lies in the XZ
/// plane between the arcs, area `2 (a sqrt(R^2 - a^2) + R^2 asin(a / R)) - 400`, a = 20, scaled
/// or stretched.
#[test]
fn two_rails_carry_a_line_between_arcs() {
    let arc = |side: f64| -> Vec<Point3> {
        (0..=400)
            .map(|i| {
                let z = 40.0 * f64::from(i) / 400.0;
                let x = -5.0 + (625.0 - (z - 20.0) * (z - 20.0)).sqrt();
                p3(side * x, 0.0, z)
            })
            .collect()
    };
    let line = chain(vec![Segment::line(p2(-10.0, 0.0), p2(10.0, 0.0))]);
    let area = 2.0 * (20.0 * 15.0 + 625.0 * 0.8f64.asin()) - 400.0;
    for fit in [RailFit::Scale, RailFit::Stretch] {
        let frame = railed(Rails::Two(rail(&arc(-1.0)), rail(&arc(1.0))), fit);
        let b = sheet_by(&line, &xy(), &up_points(), &frame)
            .unwrap_or_else(|e| panic!("{fit:?}: {e:?}"));
        checked(&b, scx_check::Class::Sheet);
        near(sheet_area(&b), area, 1e-3, &format!("{fit:?} area"));
        let (lo, hi) = edge_box(&b);
        assert!(
            lo.y.abs() < 1e-6 && hi.y.abs() < 1e-6,
            "{fit:?}: {lo:?} {hi:?}"
        );
    }
}

/// SolidCraft's `rails_the_sweep_cannot_follow_are_refused` (`sweep_rails_tests.rs`): a rail
/// with a point not finite (the rail is not made), a rail starting on the path, a rail that
/// stops short, two rails starting at the same point, and a straight rail along a path with a
/// corner (a rail must turn with the path at its corners) are each refused by name.
#[test]
fn rails_the_sweep_cannot_follow_are_refused() {
    let bad = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [f64::NAN, 0.0, 1.0]],
        None,
    );
    assert!(bad.is_err(), "a rail with a point not finite is not made");
    let rail0 = rail(&[p3(10.0, 0.0, 0.0), p3(5.0, 0.0, 40.0)]);
    let refuse = |rails: Rails, path: &PointPath| -> LawFault {
        match solid_by(&circle(10.0), &xy(), path, &railed(rails, RailFit::Scale)) {
            Err(PathSweepCause::Make(MakeError::Refused(Refusal::Law(f)))) => f,
            other => panic!("{other:?}"),
        }
    };
    let on_path = refuse(
        Rails::One(rail(&[Point3::ORIGIN, p3(5.0, 0.0, 40.0)])),
        &up_points(),
    );
    assert!(matches!(on_path, LawFault::RailsMeet { .. }), "{on_path:?}");
    let short = refuse(
        Rails::One(rail(&[p3(10.0, 0.0, 0.0), p3(8.0, 0.0, 20.0)])),
        &up_points(),
    );
    assert!(
        matches!(
            short,
            LawFault::Rail {
                rail: 0,
                fault: RailFault::Short,
                ..
            }
        ),
        "{short:?}"
    );
    let same = refuse(Rails::Two(rail0.clone(), rail0), &up_points());
    assert!(matches!(same, LawFault::RailsMeet { .. }), "{same:?}");
    let bent = refuse(
        Rails::One(rail(&[p3(10.0, 0.0, 0.0), p3(10.0, 0.0, 30.0)])),
        &polyline(vec![
            Point3::ORIGIN,
            p3(0.0, 0.0, 20.0),
            p3(20.0, 0.0, 20.0),
        ]),
    );
    assert!(
        matches!(
            bent,
            LawFault::Rail {
                fault: RailFault::NoCorner,
                ..
            }
        ),
        "{bent:?}"
    );
}

/// The frame of SolidCraft's plane at `o` with sketch axes `x` and `y`.
fn sketch(o: Point3, x: Vec3, y: Vec3) -> Frame {
    Frame::new(o, x.cross(y), x).unwrap()
}

fn rect(x0: f64, x1: f64, y0: f64, y1: f64) -> Region {
    let c = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)];
    region(
        (0..4)
            .map(|i| Segment::line(p2(c[i].0, c[i].1), p2(c[(i + 1) % 4].0, c[(i + 1) % 4].1)))
            .collect(),
        vec![],
    )
}

fn helix(
    profile: &Region,
    plane: &Frame,
    pitch: f64,
    turns: f64,
) -> Result<Brep, scx_paths::HelixCause> {
    run(|cx| {
        scx_paths::sweep_helix(
            profile,
            plane,
            Point3::ORIGIN,
            Vec3::Z,
            &scx_paths::Helix {
                pitch,
                turns,
                law: &[],
            },
            cx,
        )
        .map(|m| m.body)
    })
}

/// SolidCraft's `a_coil_across_the_axis_is_refused_with_the_reason` (`tests.rs`, #23808): a
/// coil whose section crosses the axis on a plane through it (a 4 x 2 rectangle centred on the
/// axis, pitch 8, 3 turns): its two sides' coils meet along the axis, which no solid holds, so
/// it is refused as crossing the axis. (The application's own feature check,
/// `require_unfolded_screw_section`, is the application's and is not ported.)
#[test]
fn a_coil_across_the_axis_is_refused_with_the_reason() {
    let xz = sketch(Point3::ORIGIN, Vec3::X, Vec3::Z);
    let e = helix(&rect(-2.0, 2.0, -1.0, 1.0), &xz, 8.0, 3.0).unwrap_err();
    assert!(
        matches!(
            e,
            scx_paths::HelixCause::Make(MakeError::Refused(Refusal::Screw(
                scx_make::ScrewFault::Axis { .. }
            )))
        ),
        "{e:?}"
    );
}

/// SolidCraft's `a_cut_by_a_screwed_disc_touching_a_groove_is_refused_not_returned_unchanged`
/// (`tests.rs`, #23570): a ring sector (8 to 12 out, 2 high, a sixth of a turn) with a screwed
/// groove (9 to 11 out, 1 high, lead 0.5, 280 degrees from -140), its volume `20 pi`, cut by
/// the screw sweep of a disc of radius 1 lying square to the axis at the groove's top or bottom
/// wall, whose wall touches the groove's corner helices. The right cut is `479 pi / 24`; a cut
/// returned unchanged (`20 pi`) is wrong. A refusal by name is accepted (the application's
/// bound), a built cut must be the right one.
#[test]
fn a_cut_by_a_screwed_disc_touching_a_groove_is_refused_not_returned_unchanged() {
    use scx_boolean::{BooleanOp, boolean};
    let (lead, a0, turns) = (0.5, (-140f64).to_radians(), 280.0 / 360.0);
    let lift = lead * a0 / (2.0 * PI);
    let turned = |v: Vec3| {
        Vec3::new(
            a0.cos() * v.x - a0.sin() * v.y,
            a0.sin() * v.x + a0.cos() * v.y,
            v.z,
        )
    };
    let xz = sketch(Point3::ORIGIN, Vec3::X, Vec3::Z);
    let sector = run(|cx| {
        scx_make::revolve(
            &rect(8.0, 12.0, -1.0, 1.0),
            &xz,
            scx_make::Turn::Partial {
                from: 0.0,
                to: PI / 3.0,
            },
            cx,
        )
        .map(|m| m.body)
    })
    .unwrap();
    let section = sketch(p3(0.0, 0.0, lift), turned(Vec3::X), Vec3::Z);
    let groove = helix(&rect(9.0, 11.0, -0.5, 0.5), &section, lead, turns).unwrap();
    let cut = |a: &Brep, b: &Brep| run(|cx| boolean(a, b, BooleanOp::Subtract, cx).map(|d| d.body));
    let cut1 = cut(&sector, &groove).unwrap();
    checked(&cut1, scx_check::Class::Solid);
    near(measure(&cut1).volume, 20.0 * PI, 5e-5, "grooved sector");
    for wall in [0.5, -0.5] {
        let at = sketch(p3(0.0, 0.0, wall + lift), turned(Vec3::X), turned(Vec3::Y));
        let disc = region(
            vec![Segment::circle(p2(10.0, 0.0), 1.0, Sense::Forward)],
            vec![],
        );
        let ramp = helix(&disc, &at, lead, turns).unwrap();
        match cut(&cut1, &ramp) {
            Err(e) => assert_eq!(
                e.kind(),
                scx_num::error::ErrorKind::Refused,
                "wall {wall}: {e:?}"
            ),
            Ok(b) => {
                checked(&b, scx_check::Class::Solid);
                near(
                    measure(&b).volume,
                    479.0 * PI / 24.0,
                    1e-4,
                    &format!("wall {wall}"),
                );
            }
        }
    }
}

/// The length of the cubic Bezier `p` (Simpson's rule, 2000 intervals, on its smooth speed).
fn bezier_length(p: [Point3; 4]) -> f64 {
    let speed = |t: f64| {
        let s = 1.0 - t;
        let d = (p[1] - p[0]) * (3.0 * s * s)
            + (p[2] - p[1]) * (6.0 * s * t)
            + (p[3] - p[2]) * (3.0 * t * t);
        d.dot(d).sqrt()
    };
    let n = 2000;
    let h = 1.0 / f64::from(n);
    let mut sum = speed(0.0) + speed(1.0);
    for i in 1..n {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * speed(h * f64::from(i));
    }
    sum * h / 3.0
}

/// Eight fit points round the circle of radius 20, at heights `z(i)`, the first repeated last.
fn ring_fit(z: impl Fn(usize) -> f64) -> Vec<Point3> {
    (0..=8)
        .map(|i| {
            let t = TAU * (i % 8) as f64 / 8.0;
            p3(20.0 * t.cos(), 20.0 * t.sin(), z(i % 8))
        })
        .collect()
}

fn closed_spline(fit: Vec<Point3>) -> PointPath {
    PointPath {
        pieces: vec![PathPiece::Spline {
            fit,
            reversed: false,
        }],
    }
}

/// SolidCraft's `sweep_sheet_along_a_closed_spline_is_one_closed_wall` (`surfaces.rs`, #17828):
/// a line 5 long swept along a closed 3D spline through eight points round a circle of radius
/// 20 follows the spline: one wall closed round the path (its seam and the line's two ends round
/// the path, three edges), and in the plane, the line square to it, a band of the line's length
/// times the spline's, the spline's length by quadrature of its Catmull-Rom spans (equal chords:
/// the handles a sixth of the chord across each fit point).
#[test]
fn sweep_sheet_along_a_closed_spline_is_one_closed_wall() {
    let fit = ring_fit(|_| 0.0);
    let length: f64 = (0..8)
        .map(|i| {
            let q = |k: usize| fit[k % 8];
            let (a, b) = (q(i), q(i + 1));
            bezier_length([
                a,
                a + (b - q(i + 7)) * (1.0 / 6.0),
                b - (q(i + 2) - a) * (1.0 / 6.0),
                b,
            ])
        })
        .sum();
    // x along -x, y up: the plane faces along the path (+y) at its start
    let plane = sketch(p3(20.0, 0.0, 0.0), -Vec3::X, Vec3::Z);
    let line = chain(vec![Segment::line(p2(0.0, 0.0), p2(0.0, 5.0))]);
    let band = sheet_by(&line, &plane, &closed_spline(fit), &PLAIN).unwrap();
    checked(&band, scx_check::Class::Sheet);
    assert_eq!((band.faces().count(), band.edges().count()), (1, 3));
    near(sheet_area(&band), 5.0 * length, 1e-6, "band");
}

/// The closed spline's band drawn as SolidCraft draws it, on the plane with x along x and y up,
/// which faces back along the path at its start (square to it all the same).
#[test]
fn sweep_sheet_along_a_closed_spline_drawn_facing_back() {
    let plane = sketch(p3(20.0, 0.0, 0.0), Vec3::X, Vec3::Z);
    let line = chain(vec![Segment::line(p2(0.0, 0.0), p2(0.0, 5.0))]);
    let band = sheet_by(&line, &plane, &closed_spline(ring_fit(|_| 0.0)), &PLAIN).unwrap();
    checked(&band, scx_check::Class::Sheet);
    assert_eq!((band.faces().count(), band.edges().count()), (1, 3));
}

/// The rest of `sweep_sheet_along_a_closed_spline_is_one_closed_wall`, as the reported path:
/// the fit points up and down by 5 in turn, a line out from it in the plane of the path's
/// start: its frame closes round the path, so the wall does too, one face of three edges.
#[test]
#[ignore = "PF3058: a radial line swept round the closed wavy spline is refused (Placement)"]
fn sweep_sheet_along_a_wavy_closed_spline_is_one_closed_wall() {
    let wavy = ring_fit(|i| if i % 2 == 0 { 9.0 } else { 4.0 });
    let flat_at = sketch(p3(0.0, 0.0, 9.0), Vec3::X, Vec3::Y);
    let radial = chain(vec![Segment::line(p2(20.0, 0.0), p2(28.0, 0.0))]);
    let wall = sheet_by(&radial, &flat_at, &closed_spline(wavy), &PLAIN).unwrap();
    checked(&wall, scx_check::Class::Sheet);
    assert_eq!((wall.faces().count(), wall.edges().count()), (1, 3));
}

/// The body of `region` in `plane` swept by `frame` along `path` through both entry points:
/// `scx_make::sweep` on the exact path, and `sweep_point_path`, which takes the same exact
/// walls (no skin stations).
fn both_entries(
    region: &Region,
    plane: &Frame,
    pieces: &[scx_make::Piece],
    segs_of: &[PathSeg],
    frame: &PathFrame,
) -> [Brep; 2] {
    let path = scx_make::Path::new(pieces, doc().resolution()).unwrap();
    let made = run(|cx| scx_make::sweep(region, plane, &path, frame, cx).map(|m| m.body)).unwrap();
    let (points, stations) = run(|cx| {
        sweep_point_path(
            region,
            plane,
            &segs(segs_of.to_vec()),
            frame,
            cx,
            &mut Budget::unlimited(),
        )
        .map(|m| (m.body, m.faces.stations))
    })
    .unwrap();
    assert_eq!(stations, 0, "the exact walls, not the skin");
    [made, points]
}

/// Each of `want` is a vertex of `b` within `tol`, and `b` has no other.
fn vertices_are(b: &Brep, want: &[Point3], tol: f64, what: &str) {
    let got: Vec<Point3> = b.vertices().map(scx_brep::Vertex::point).collect();
    assert_eq!(got.len(), want.len(), "{what}: {got:?}");
    for w in want {
        let d = got
            .iter()
            .map(|g| g.distance(*w))
            .fold(f64::INFINITY, f64::min);
        assert!(d <= tol, "{what}: no vertex at {w:?} ({d}) in {got:?}");
    }
}

/// PF5849 (the pin's `controlled_stations`, axis `t0`, solidcraft#12337): a 2 x 2 square
/// tilted `g` = 20 degrees about x off square to the z axis, swept 10 up it with an end
/// scale `e` = 0.5, keeps its lean: the laws scale each point's part square to the start's
/// tangent and keep its part along it. Its corner `(1, 1)` stands at `(1, cos g, sin g)`
/// and at the end at `(e, e cos g, 10 + sin g)`; scaling the whole offset, as the procedural
/// walls did before, puts it at `10 + e sin g` (0.34202014 against 0.17101007 above the
/// path's end). The edges along the path are the lines between, so at the middle the corner
/// is `5 + sin g` up: the walls carry the stations' law between the ends, and the end cap
/// is the wall's rim. The map's Jacobian is `k^2 cos g` (its other terms odd in the
/// profile), so the volume is `4 cos g 10 (e^2 + e + 1) / 3`, the pin's 21.926161151671195.
/// Both entry points build it on the same exact walls (it was refused `Placement` on
/// `scx_make::sweep` and skinned by `sweep_point_path`), Full clean, with the pin's eight
/// vertices.
///
/// Round a quarter bend of radius 20 (leaving the origin up z, turning to +y), the same
/// square ends at `(+-e, 20 + sin g, 20 - e cos g)` and `(+-e, 20 - sin g, 20 + e cos g)`,
/// the pin's, and its volume is `cos g` times the square one's,
/// `4 cos g (10 pi) (e^2 + e + 1) / 3` (the centroid on the path), the pin's 68.8830667810169.
#[test]
fn a_tilted_profile_keeps_its_lean_under_the_end_scale() {
    use scx_make::Piece;
    let g = 20f64.to_radians();
    let (c, s) = (g.cos(), g.sin());
    let e = 0.5;
    let laws = shaped(Orientation::Perpendicular, 0.0, e);
    let zone = doc().resolution().zone().mm();
    let square = square(1.0);
    let frustum = (e * e + e + 1.0) / 3.0;
    let line = [Piece::Line {
        from: Point3::ORIGIN,
        to: p3(0.0, 0.0, 10.0),
    }];
    let line_seg = [PathSeg::Line {
        a: Point3::ORIGIN,
        b: p3(0.0, 0.0, 10.0),
    }];
    let mut corners = Vec::new();
    for (x, y) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
        corners.push(p3(x, y * c, y * s));
        corners.push(p3(e * x, e * y * c, 10.0 + y * s));
    }
    let bodies = both_entries(&square, &tilted(g), &line, &line_seg, &laws);
    for b in &bodies {
        full(b, "tilted line");
        assert_eq!(b.faces().count(), 6);
        near(
            measure(b).volume,
            4.0 * c * 10.0 * frustum,
            1e-9,
            "tilted line volume",
        );
        vertices_are(b, &corners, 1e-9, "tilted line");
        // every edge point on one of the square's edges at a section or on a line between
        // a corner and its image at the end
        let lines: Vec<(Point3, Point3)> = (0..4)
            .map(|i| (corners[2 * i], corners[2 * i + 1]))
            .chain((0..4).flat_map(|i| {
                let j = (i + 1) % 4;
                [
                    (corners[2 * i], corners[2 * j]),
                    (corners[2 * i + 1], corners[2 * j + 1]),
                ]
            }))
            .collect();
        let off = |q: Point3| {
            lines
                .iter()
                .map(|&(a, b)| {
                    let d = b - a;
                    let t = ((q - a).dot(d) / d.dot(d)).clamp(0.0, 1.0);
                    q.distance(a + d * t)
                })
                .fold(f64::INFINITY, f64::min)
        };
        for q in edge_points(b, 16).into_iter().flatten() {
            assert!(off(q) <= zone, "{q:?} off the law's edges by {}", off(q));
        }
        // the middle: the corner `(1, 1)`'s own edge, from `(1, cos g, sin g)` to its image
        // at the end, passes `5 + sin g` up (half way along the path) at `(0.75, 0.75 cos
        // g)`, read on the edge itself where it crosses that height
        let (from, to) = (corners[4], corners[5]);
        let path_edge = b
            .edges()
            .find_map(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let ends = [curve.point(interval.min()), curve.point(interval.max())];
                let runs = (ends[0].distance(from) <= 1e-9 && ends[1].distance(to) <= 1e-9)
                    || (ends[0].distance(to) <= 1e-9 && ends[1].distance(from) <= 1e-9);
                runs.then_some((curve.clone(), interval))
            })
            .expect("the corner's edge");
        let (curve, interval) = path_edge;
        let height = 5.0 + s;
        let (mut lo, mut hi) = (interval.min(), interval.max());
        let rising = curve.point(hi).z > curve.point(lo).z;
        for _ in 0..200 {
            let m = 0.5 * (lo + hi);
            if (curve.point(m).z < height) == rising {
                lo = m;
            } else {
                hi = m;
            }
        }
        let mid = curve.point(0.5 * (lo + hi));
        assert!(
            mid.distance(p3(0.75, 0.75 * c, height)) <= 1e-9,
            "the corner's path at mid-span: {mid:?}"
        );
    }
    // a quarter bend of radius 20 about -x, up z at the origin, +y at its end
    let bend = [Piece::Arc {
        centre: p3(0.0, 20.0, 0.0),
        axis: unit(Vec3::new(-1.0, 0.0, 0.0)),
        start: Point3::ORIGIN,
        angle: FRAC_PI_2,
    }];
    let bend_seg = [PathSeg::Arc {
        a: Point3::ORIGIN,
        centre: p3(0.0, 20.0, 0.0),
        axis: Vec3::new(-1.0, 0.0, 0.0),
        angle: FRAC_PI_2,
    }];
    let mut corners = Vec::new();
    for (x, y) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
        corners.push(p3(x, y * c, y * s));
        corners.push(p3(e * x, 20.0 + y * s, 20.0 - e * y * c));
    }
    let bodies = both_entries(&square, &tilted(g), &bend, &bend_seg, &laws);
    for b in &bodies {
        full(b, "tilted bend");
        near(
            measure(b).volume,
            4.0 * c * 10.0 * PI * frustum,
            1e-9,
            "tilted bend volume",
        );
        vertices_are(b, &corners, 1e-9, "tilted bend");
    }
}

/// PF5873 (the pin's `controlled_stations`: every orientation twists and scales about the
/// start tangent `t0`, its parallel frames the identity): the 2 x 2 square tilted `g` = 20
/// degrees about x off square to z, kept parallel. Its corner `(x, y)` stands at `(x, y cos
/// g, y sin g)`; the laws scale by `k` and turn by `theta` its part square to `t0` = z and
/// keep its part along it, so at the end of a line of 10 it stands at `Rot(z, theta) (e x, e
/// y cos g) + (0, 0, 10 + y sin g)`: `10 +- 0.34202014`, where turning and scaling about the
/// profile's normal (scx before) put it at `10 +- 0.17101007` under the end scale 0.5. On a
/// line the parallel carry is the minimising one, so the volume is the tilted square's,
/// `4 cos g 10 (e^2 + e + 1) / 3`. The pin, 6b3886e7c2: 21.926161151671195 (scale 0.5,
/// with or without a quarter turn, 21.92616114704443), the same eight vertices.
///
/// Round 45 degrees of a bend of radius 20 (up z at the origin, turning to +y) nothing
/// turns the square but the laws: its corner ends at `C + Rot(z, theta) (k x, k y cos g) +
/// (0, 0, y sin g)`, `C = (0, 20 - 20 cos(pi/4), 20 sin(pi/4))`. The map's Jacobian, less
/// terms odd in the profile, is `t . R w` with `w = k^2 cos g z + k (0, -sin g, 0)` and `t =
/// (0, sin phi, cos phi)`: `k^2 cos g cos phi - k sin g sin phi cos theta`, integrated over
/// the arc (Simpson, 2000 panels, far under 1e-9): the pin's 26.706497297441032 (scale 0.5)
/// and 49.379191762891764 (a quarter turn). Both entry points build each on the exact
/// walls, Full clean.
#[test]
fn a_tilted_parallel_profile_turns_and_sizes_about_the_path_s_start() {
    use scx_make::Piece;
    let g = 20f64.to_radians();
    let (c, s) = (g.cos(), g.sin());
    let parallel = Orientation::Parallel {
        least_crossing: 5f64.to_radians(),
    };
    let square = square(1.0);
    let line = [Piece::Line {
        from: Point3::ORIGIN,
        to: p3(0.0, 0.0, 10.0),
    }];
    let line_seg = [PathSeg::Line {
        a: Point3::ORIGIN,
        b: p3(0.0, 0.0, 10.0),
    }];
    let quarter_arc = FRAC_PI_4;
    let bend = [Piece::Arc {
        centre: p3(0.0, 20.0, 0.0),
        axis: unit(Vec3::new(-1.0, 0.0, 0.0)),
        start: Point3::ORIGIN,
        angle: quarter_arc,
    }];
    let bend_seg = [PathSeg::Arc {
        a: Point3::ORIGIN,
        centre: p3(0.0, 20.0, 0.0),
        axis: Vec3::new(-1.0, 0.0, 0.0),
        angle: quarter_arc,
    }];
    // the corners at the start and at the end `end`, turned by `theta`, scaled by `e`
    let corners = |end: Point3, theta: f64, e: f64| {
        let (st, ct) = theta.sin_cos();
        let mut out = Vec::new();
        for (x, y) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
            out.push(p3(x, y * c, y * s));
            let (u, v) = (e * x, e * y * c);
            out.push(end + Vec3::new(u * ct - v * st, u * st + v * ct, y * s));
        }
        out
    };
    // the volume round the bend: `4 R` times the Jacobian over the arc's angle
    let bent_volume = |twist: f64, e: f64| {
        let n = 2000;
        let h = quarter_arc / f64::from(n);
        let f = |phi: f64| {
            let u = phi / quarter_arc;
            let k = 1.0 + (e - 1.0) * u;
            k * k * c * phi.cos() - k * s * phi.sin() * (twist * u).cos()
        };
        let sum: f64 = (0..=n)
            .map(|i| {
                let w = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                w * f(h * f64::from(i))
            })
            .sum();
        4.0 * 20.0 * sum * h / 3.0
    };
    let top = p3(0.0, 0.0, 10.0);
    let bent = p3(
        0.0,
        20.0 - 20.0 * quarter_arc.cos(),
        20.0 * quarter_arc.sin(),
    );
    let frustum = |e: f64| (e * e + e + 1.0) / 3.0;
    for (twist, e, pin_line, pin_bend) in [
        (0.0, 0.5, 21.926161151671195, 26.706497297441032),
        (FRAC_PI_2, 1.0, 37.58770482406656, 49.379191762891764),
        (FRAC_PI_2, 0.5, 21.92616114704443, f64::NAN),
    ] {
        let laws = shaped(parallel, twist, e);
        let what = format!("parallel, twist {twist}, end scale {e}");
        let want = 4.0 * c * 10.0 * frustum(e);
        assert!(
            (want - pin_line).abs() <= 1e-8 * want,
            "{what}: pin {pin_line}"
        );
        for b in &both_entries(&square, &tilted(g), &line, &line_seg, &laws) {
            full(b, &what);
            assert_eq!(b.faces().count(), 6, "{what}");
            near(measure(b).volume, want, 1e-9, &what);
            vertices_are(b, &corners(top, twist, e), 1e-9, &what);
        }
        // the same as the minimising carry, which a line does not turn
        let perpendicular = shaped(Orientation::Perpendicular, twist, e);
        let [same, _] = both_entries(&square, &tilted(g), &line, &line_seg, &perpendicular);
        vertices_are(
            &same,
            &corners(top, twist, e),
            1e-9,
            "perpendicular on a line",
        );
        if pin_bend.is_nan() {
            continue;
        }
        let want = bent_volume(twist, e);
        assert!(
            (want - pin_bend).abs() <= 1e-8 * want,
            "{what}: pin {pin_bend}"
        );
        for b in &both_entries(&square, &tilted(g), &bend, &bend_seg, &laws) {
            full(b, &what);
            near(measure(b).volume, want, 1e-9, &what);
            vertices_are(b, &corners(bent, twist, e), 1e-9, &what);
        }
    }
}

/// PF5873 round 2 (t2 zzIC): the laws act about `t0` however little the profile leans. A
/// 20000-wide square tilted `g` = 9e-9 about x (under [`G1_TANGENTS`], 1e-8) stands `1e4 sin
/// g` = 9e-5 along the path at its corners: swept up 10 with an end scale of 0.5 its corner
/// `(x, y)` ends at `(e x, e y cos g, 10 + y sin g)`, the axial part kept. The stations
/// scaled about the plane's normal within the cutoff (corner at `10 + e y sin g`) while the
/// walls took `t0`, so the cap missed the walls by 4.5e-5 (`EdgeEndOffVertex`). Built here
/// for tilts on both sides of the cutoff (9e-9 and 1.1e-8), with the plane's normal either
/// way round, kept parallel and carried perpendicular, through both entry points: Full
/// clean, the eight corners within 1e-7, volume `A cos g 10 (e^2 + e + 1) / 3` to 1e-9.
/// The 2 x 2 square at the same tilts leans 9e-9 along the path, under the zone: built the
/// same way, its corners within 1e-7 of the law.
///
/// [`G1_TANGENTS`]: scx_surface::frames::G1_TANGENTS
#[test]
fn the_laws_act_about_the_start_tangent_however_little_the_profile_leans() {
    use scx_make::Piece;
    let e = 0.5;
    let line = [Piece::Line {
        from: Point3::ORIGIN,
        to: p3(0.0, 0.0, 10.0),
    }];
    let line_seg = [PathSeg::Line {
        a: Point3::ORIGIN,
        b: p3(0.0, 0.0, 10.0),
    }];
    let parallel = Orientation::Parallel {
        least_crossing: 5f64.to_radians(),
    };
    for half in [1e4, 1.0] {
        for g in [9e-9_f64, 1.1e-8] {
            for back in [false, true] {
                for orientation in [parallel, Orientation::Perpendicular] {
                    let (c, s) = (g.cos(), g.sin());
                    let normal = Vec3::new(0.0, -s, c);
                    let plane = if back {
                        // facing back down the path, drawn mirrored so its points are the same
                        Frame::new(Point3::ORIGIN, -normal, Vec3::X).unwrap()
                    } else {
                        tilted(g)
                    };
                    let y_axis = *plane.y();
                    let what = format!("half {half}, tilt {g}, back {back}, {orientation:?}");
                    let mut corners = Vec::new();
                    for (x, y) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
                        let at = Vec3::X * (half * x) + y_axis * (half * y);
                        corners.push(Point3::ORIGIN + at);
                        corners.push(p3(e * at.x, e * at.y, 10.0 + at.z));
                    }
                    let want = 4.0 * half * half * c * 10.0 * (e * e + e + 1.0) / 3.0;
                    let laws = shaped(orientation, 0.0, e);
                    for b in &both_entries(&square(half), &plane, &line, &line_seg, &laws) {
                        full(b, &what);
                        near(measure(b).volume, want, 1e-9, &what);
                        vertices_are(b, &corners, 1e-7, &what);
                    }
                }
            }
        }
    }
}

/// A lean within both of `tilted_by_laws`' cutoffs is still held to the fold bound (PF5873,
/// t2 zzIM): a 1200 square with a clockwise 200-wide hole, 9e-9 off square (`q = sin g`),
/// stands at most 7.6e-6 along the path, under the zone, yet scaled to 0.001 up a line of
/// 0.001 its sections map `(x, y)` to `(k x, k c y, s + q y)`, `k = 1 - 999 s`, whose
/// Jacobian `k c (k + 999 q y)` changes sign: the outer wall `y = -600` crossed the hole's
/// `y = -200` near `(0, -1.0789, 0.00099)`, ten faces built through both entry points. The
/// margin `c - sigma r |k'| / k` at the least scale is `1 - 9e-9 600 sqrt 2 999 / 0.001`,
/// about -6.6: both refuse it `LawFault::Crossing`, in either orientation.
#[test]
fn a_lean_under_the_cutoffs_is_still_held_to_the_fold_bound() {
    use scx_make::Piece;
    let h = 200.0;
    let hole = [(-h, -h), (-h, h), (h, h), (h, -h)];
    let hole: Vec<Segment> = (0..4)
        .map(|i| {
            let (a, b) = (hole[i], hole[(i + 1) % 4]);
            Segment::line(p2(a.0, a.1), p2(b.0, b.1))
        })
        .collect();
    let holed = region(square_loop(600.0), vec![hole]);
    let to = p3(0.0, 0.0, 0.001);
    let pieces = [Piece::Line {
        from: Point3::ORIGIN,
        to,
    }];
    let line = [PathSeg::Line {
        a: Point3::ORIGIN,
        b: to,
    }];
    let parallel = Orientation::Parallel {
        least_crossing: 5f64.to_radians(),
    };
    let plane = tilted(9e-9);
    let path = scx_make::Path::new(&pieces, doc().resolution()).unwrap();
    for orientation in [parallel, Orientation::Perpendicular] {
        let laws = shaped(orientation, 0.0, 0.001);
        let what = format!("{orientation:?}");
        let e =
            run(|cx| scx_make::sweep(&holed, &plane, &path, &laws, cx).map(|_| ())).unwrap_err();
        assert!(
            matches!(
                e,
                MakeError::Refused(Refusal::Law(LawFault::Crossing { .. }))
            ),
            "direct, {what}: {e:?}"
        );
        let e = run(|cx| {
            sweep_point_path(
                &holed,
                &plane,
                &segs(line.to_vec()),
                &laws,
                cx,
                &mut Budget::unlimited(),
            )
            .map(|_| ())
        })
        .unwrap_err();
        assert!(
            matches!(
                e,
                PathSweepCause::Make(MakeError::Refused(Refusal::Law(LawFault::Crossing { .. })))
            ),
            "feature, {what}: {e:?}"
        );
    }
}

/// The cubic over `p` at `u`, and its derivative there.
fn cubic_at(p: [[f64; 3]; 4], u: f64) -> (Vec3, Vec3) {
    let v = |q: [f64; 3]| Vec3::new(q[0], q[1], q[2]);
    let (a, b, c, d) = (v(p[0]), v(p[1]), v(p[2]), v(p[3]));
    let w = 1.0 - u;
    let at = a * (w * w * w) + b * (3.0 * w * w * u) + c * (3.0 * w * u * u) + d * (u * u * u);
    let du = (b - a) * (3.0 * w * w) + (c - b) * (6.0 * w * u) + (d - c) * (3.0 * u * u);
    (at, du)
}

/// `f(u, s)` integrated over the cubic `p` in its parameter, `s` the arc length to `u`
/// (trapezoids on 20000 steps, `s` by the same): for its truths below.
fn along_cubic(p: [[f64; 3]; 4], f: impl Fn(f64, f64, Vec3) -> f64) -> (f64, f64) {
    let n = 20000;
    let h = 1.0 / f64::from(n);
    let (mut s, mut total) = (0.0, 0.0);
    let mut d0 = cubic_at(p, 0.0).1;
    let mut f0 = f(0.0, 0.0, d0);
    for i in 1..=n {
        let u1 = f64::from(i) * h;
        let d1 = cubic_at(p, u1).1;
        s += 0.5 * h * (d0.length() + d1.length());
        let f1 = f(u1, s, d1);
        total += 0.5 * h * (f0 + f1);
        (d0, f0) = (d1, f1);
    }
    (total, s)
}

/// A unit-ish square profile kept upright to `y` along a cubic in the `xz` plane under an
/// end scale, leaning 1e-9 off square, within `tilted_by_laws`' cutoffs (PF5873 round 3b):
/// round 3 held it to the fold bound but could not bound the frame's spin along a span and
/// refused it; it built before. Bounded by the span's proved curvature and its tangent's
/// least lean from `y`, it builds: upright to the span's binormal the frame is the
/// rotation-minimising one, and the section's centroid on the path, so the volume is
/// `A L (1 + e + e^2) / 3` (sections square to the path, `L` the span's length), and the
/// end's corners `C(1) + e (x cos th, y, -x sin th)`, `th` the end tangent's angle from z.
/// Drawn exactly square, the same.
#[test]
fn a_profile_kept_upright_along_a_span_is_bounded_not_refused() {
    let p = [
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 5.0],
        [1.0, 0.0, 10.0],
        [4.0, 0.0, 14.0],
    ];
    let span = SpaceBezier::cubic(p.map(|q| p3(q[0], q[1], q[2]))).unwrap();
    let path = segs(vec![PathSeg::Bezier(span)]);
    let e = 0.5;
    let laws = shaped(
        Orientation::Direction {
            along: unit(Vec3::Y),
            least_sine: 0.01,
        },
        0.0,
        e,
    );
    let (_, length) = along_cubic(p, |_, _, _| 0.0);
    let (end, _) = cubic_at(p, 1.0);
    let (sin, cos) = (0.6, 0.8);
    for g in [1e-9, 0.0] {
        let plane = tilted(g);
        let what = format!("tilt {g}");
        let body = run(|cx| {
            sweep_point_path(
                &square(1.0),
                &plane,
                &path,
                &laws,
                cx,
                &mut Budget::unlimited(),
            )
            .map(|m| m.body)
        })
        .unwrap();
        full(&body, &what);
        let area = 4.0 * g.cos();
        near(
            measure(&body).volume,
            area * length * (1.0 + e + e * e) / 3.0,
            2e-3,
            &what,
        );
        let mut corners = Vec::new();
        for (x, y) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
            corners.push(p3(x, y * g.cos(), y * g.sin()));
            corners.push(p3(end.x + e * x * cos, e * y, end.z - e * x * sin));
        }
        vertices_are(&body, &corners, 1e-7, &what);
    }
}

/// A square profile kept parallel along an S-bend span whose tangent stays within 45
/// degrees of the start's but whose middle control points' difference lies square to it,
/// under an end scale, leaning 1e-9 off square (PF5873 round 3b): round 3 read the span's
/// least `t . t0` from its control points' differences only, declined, and refused it; it
/// built before. Read over its halves the bound holds (about `1 / sqrt 2`), and it builds:
/// its sections are squares across z, so the volume is `A` times the integral of `k(s)^2
/// z'(u)` over the span (`k` linear in arc length, Cavalieri), and the end's corners
/// `C(1) + e (x, y, 0)`. Drawn exactly square, the same.
#[test]
fn a_parallel_profile_along_an_s_bend_span_is_bounded_not_refused() {
    let p = [
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 5.0],
        [5.0, 0.0, 5.0],
        [5.0, 0.0, 10.0],
    ];
    let span = SpaceBezier::cubic(p.map(|q| p3(q[0], q[1], q[2]))).unwrap();
    let path = segs(vec![PathSeg::Bezier(span)]);
    let e = 0.5;
    let laws = shaped(
        Orientation::Parallel {
            least_crossing: 5f64.to_radians(),
        },
        0.0,
        e,
    );
    let (_, length) = along_cubic(p, |_, _, _| 0.0);
    let (want, _) = along_cubic(p, |_, s, d| {
        let k = 1.0 + (e - 1.0) * s / length;
        k * k * d.z
    });
    let (end, _) = cubic_at(p, 1.0);
    for g in [1e-9, 0.0] {
        let plane = tilted(g);
        let what = format!("tilt {g}");
        let body = run(|cx| {
            sweep_point_path(
                &square(1.0),
                &plane,
                &path,
                &laws,
                cx,
                &mut Budget::unlimited(),
            )
            .map(|m| m.body)
        })
        .unwrap();
        full(&body, &what);
        near(measure(&body).volume, 4.0 * g.cos() * want, 2e-3, &what);
        let mut corners = Vec::new();
        for (x, y) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
            corners.push(p3(x, y * g.cos(), y * g.sin()));
            corners.push(p3(end.x + e * x, e * y, end.z));
        }
        vertices_are(&body, &corners, 1e-7, &what);
    }
}

/// A profile leaning only by its unit vectors' rounding (`|n x t0|` about 1e-16) is held to
/// the fold bound like any lean (PF5873, t2 zzIX), and where its margin holds it builds as
/// the exact square does: along t2 zzIM's line (the 1200 square with its hole, scale 0.001
/// up 0.001, margin `1 - 1e-16 600 sqrt 2 999 / 0.001`), and kept upright and parallel
/// along the spans above, through every entry point that builds the exact square, at the
/// same volume.
#[test]
fn a_lean_within_rounding_builds_where_its_margin_holds() {
    use scx_make::Piece;
    let h = 200.0;
    let hole = [(-h, -h), (-h, h), (h, h), (h, -h)];
    let hole: Vec<Segment> = (0..4)
        .map(|i| {
            let (a, b) = (hole[i], hole[(i + 1) % 4]);
            Segment::line(p2(a.0, a.1), p2(b.0, b.1))
        })
        .collect();
    let holed = region(square_loop(600.0), vec![hole]);
    let to = p3(0.0, 0.0, 0.001);
    let pieces = [Piece::Line {
        from: Point3::ORIGIN,
        to,
    }];
    let line = [PathSeg::Line {
        a: Point3::ORIGIN,
        b: to,
    }];
    let parallel = Orientation::Parallel {
        least_crossing: 5f64.to_radians(),
    };
    let upright = Orientation::Direction {
        along: unit(Vec3::Y),
        least_sine: 0.01,
    };
    let rounding = 1e-16;
    assert!(tilted(rounding).z().as_vec().cross(Vec3::Z).length() > 0.0);
    for orientation in [parallel, Orientation::Perpendicular] {
        let laws = shaped(orientation, 0.0, 0.001);
        let volume = |g: f64| {
            both_entries(&holed, &tilted(g), &pieces, &line, &laws).map(|b| measure(&b).volume)
        };
        let (got, want) = (volume(rounding), volume(0.0));
        for (g, w) in got.iter().zip(&want) {
            near(*g, *w, 1e-12, &format!("line, {orientation:?}"));
        }
    }
    let upright_span = [
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 5.0],
        [1.0, 0.0, 10.0],
        [4.0, 0.0, 14.0],
    ];
    let s_bend = [
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 5.0],
        [5.0, 0.0, 5.0],
        [5.0, 0.0, 10.0],
    ];
    for (p, orientation) in [(upright_span, upright), (s_bend, parallel)] {
        let span = SpaceBezier::cubic(p.map(|q| p3(q[0], q[1], q[2]))).unwrap();
        let path = segs(vec![PathSeg::Bezier(span)]);
        let laws = shaped(orientation, 0.0, 0.5);
        let volume = |g: f64| {
            run(|cx| {
                sweep_point_path(
                    &square(1.0),
                    &tilted(g),
                    &path,
                    &laws,
                    cx,
                    &mut Budget::unlimited(),
                )
                .map(|m| measure(&m.body).volume)
            })
            .unwrap()
        };
        near(
            volume(rounding),
            volume(0.0),
            1e-9,
            &format!("span, {orientation:?}"),
        );
    }
}

/// t2 zzIX: a lean of the unit vectors' own rounding folds the walls where the laws' rates
/// are large enough, so it is held to the bound too. The zzIM square hole at `h = 2^17`
/// inside the square at `3 h`, on the plane tilted `2^-51` (`q`), scaled to `e = 2^-19` up
/// a line of `2^-16`: with `g = (1 - e) / L` and `k = 1 - g s` the walls `y = -3 h` and `y =
/// -h` lie at `(k y cos, s + q y)` in the section `x = 0`, and `k + g q y` turns negative
/// for both, so the outer wall crossed the hole's near `(0, -1.5, 1.526e-5)`, ten faces
/// through both entry points. The margin `1 - 2^-51 3 h sqrt 2 g / e` is about -7.5: both
/// refuse it `LawFault::Crossing`, in either orientation.
#[test]
fn a_lean_of_rounding_is_held_to_the_fold_bound_too() {
    use scx_make::Piece;
    let h = 2f64.powi(17);
    let hole = [(-h, -h), (-h, h), (h, h), (h, -h)];
    let hole: Vec<Segment> = (0..4)
        .map(|i| {
            let (a, b) = (hole[i], hole[(i + 1) % 4]);
            Segment::line(p2(a.0, a.1), p2(b.0, b.1))
        })
        .collect();
    let holed = region(square_loop(3.0 * h), vec![hole]);
    let to = p3(0.0, 0.0, 2f64.powi(-16));
    let pieces = [Piece::Line {
        from: Point3::ORIGIN,
        to,
    }];
    let line = [PathSeg::Line {
        a: Point3::ORIGIN,
        b: to,
    }];
    let plane = tilted(2f64.powi(-51));
    let path = scx_make::Path::new(&pieces, doc().resolution()).unwrap();
    let parallel = Orientation::Parallel {
        least_crossing: 5f64.to_radians(),
    };
    for orientation in [parallel, Orientation::Perpendicular] {
        let laws = shaped(orientation, 0.0, 2f64.powi(-19));
        let what = format!("{orientation:?}");
        let e =
            run(|cx| scx_make::sweep(&holed, &plane, &path, &laws, cx).map(|_| ())).unwrap_err();
        assert!(
            matches!(
                e,
                MakeError::Refused(Refusal::Law(LawFault::Crossing { .. }))
            ),
            "direct, {what}: {e:?}"
        );
        let e = run(|cx| {
            sweep_point_path(
                &holed,
                &plane,
                &segs(line.to_vec()),
                &laws,
                cx,
                &mut Budget::unlimited(),
            )
            .map(|_| ())
        })
        .unwrap_err();
        assert!(
            matches!(
                e,
                PathSweepCause::Make(MakeError::Refused(Refusal::Law(LawFault::Crossing { .. })))
            ),
            "feature, {what}: {e:?}"
        );
    }
}

/// A parallel profile leaning the way the path turns is not refused for the tangent's part
/// off `t0` (PF5873, t2 zzIX): a 2 x 2 square tilted 10 degrees about x, end scale 0.9, up a
/// quarter turn of radius 20 about x from the origin (`t = (0, -sin phi, cos phi)`, `phi =
/// s / 20`), whose `t . t0` reaches 0, was refused at the start. Read signed, the tangent's
/// term is `k c cos phi + b sin phi` (`c, b = cos, sin 10 degrees`), at least `b`, and the
/// scale's costs under 0.0006: it builds through both entry points, Full clean, its volume
/// `4 int (k b sin phi + k^2 c cos phi) ds` (the Jacobian over the square, its `y` term odd),
/// and the same 0.1 short of the quarter turn. Tilted the other way the drawn plane's
/// crossing (`cos(phi + 10 degrees)`) falls under 5 degrees and both refuse it.
#[test]
fn a_parallel_profile_leaning_with_the_turn_is_bounded_signed() {
    use scx_make::Piece;
    let (b, c) = 10f64.to_radians().sin_cos();
    let e = 0.9;
    let parallel = Orientation::Parallel {
        least_crossing: 5f64.to_radians(),
    };
    let laws = shaped(parallel, 0.0, e);
    let centre = p3(0.0, -20.0, 0.0);
    for angle in [FRAC_PI_2, FRAC_PI_2 - 0.1] {
        let pieces = [Piece::Arc {
            centre,
            axis: unit(Vec3::X),
            start: Point3::ORIGIN,
            angle,
        }];
        let arc = [PathSeg::Arc {
            a: Point3::ORIGIN,
            centre,
            axis: Vec3::X,
            angle,
        }];
        let length = 20.0 * angle;
        // Simpson on 2000 steps
        let n = 2000;
        let f = |s: f64| {
            let (k, phi) = (1.0 + (e - 1.0) * s / length, s / 20.0);
            k * b * phi.sin() + k * k * c * phi.cos()
        };
        let step = length / f64::from(n);
        let mut sum = f(0.0) + f(length);
        for i in 1..n {
            sum += f(f64::from(i) * step) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        let want = 4.0 * sum * step / 3.0;
        let what = format!("angle {angle}");
        for body in both_entries(
            &square(1.0),
            &tilted(10f64.to_radians()),
            &pieces,
            &arc,
            &laws,
        ) {
            full(&body, &what);
            near(measure(&body).volume, want, 1e-6, &what);
        }
        let plane = tilted(-(10f64.to_radians()));
        let path = scx_make::Path::new(&pieces, doc().resolution()).unwrap();
        let direct = run(|cx| scx_make::sweep(&square(1.0), &plane, &path, &laws, cx).map(|_| ()));
        assert!(
            matches!(direct, Err(MakeError::Refused(_))),
            "direct, {what}: {direct:?}"
        );
        let feature = run(|cx| {
            sweep_point_path(
                &square(1.0),
                &plane,
                &segs(arc.to_vec()),
                &laws,
                cx,
                &mut Budget::unlimited(),
            )
            .map(|_| ())
        });
        assert!(
            matches!(feature, Err(PathSweepCause::Make(MakeError::Refused(_)))),
            "feature, {what}: {feature:?}"
        );
    }
}

/// A profile kept upright to a direction its span's tangent starts nearly along (PF5873,
/// t2 zzIX): the upright cubic above, the unit square tilted 1e-9, end scale 0.5, kept
/// upright to `(-1e-8, 0, 1)` (least sine 1e-9) and `(-1e-9, 0, 1)` (1e-10). The tangent
/// turns away from the direction in the `xz` plane, so the sine starts near 1e-8 and grows;
/// read through a cosine near one it rounded to no bound and was refused. Read directly the
/// spin is bounded: both build, Full clean, at `A L (1 + e + e^2) / 3` (sections square to
/// the path, centroids on it).
#[test]
fn a_profile_kept_upright_nearly_along_its_span_is_bounded() {
    let p = [
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 5.0],
        [1.0, 0.0, 10.0],
        [4.0, 0.0, 14.0],
    ];
    let span = SpaceBezier::cubic(p.map(|q| p3(q[0], q[1], q[2]))).unwrap();
    let path = segs(vec![PathSeg::Bezier(span)]);
    let e = 0.5;
    let (_, length) = along_cubic(p, |_, _, _| 0.0);
    let g: f64 = 1e-9;
    for (x, least_sine) in [(-1e-8, 1e-9), (-1e-9, 1e-10)] {
        let laws = shaped(
            Orientation::Direction {
                along: unit(Vec3::new(x, 0.0, 1.0)),
                least_sine,
            },
            0.0,
            e,
        );
        let what = format!("upright to ({x}, 0, 1)");
        let body = run(|cx| {
            sweep_point_path(
                &square(1.0),
                &tilted(g),
                &path,
                &laws,
                cx,
                &mut Budget::unlimited(),
            )
            .map(|m| m.body)
        })
        .unwrap();
        full(&body, &what);
        let want = 4.0 * g.cos() * length * (1.0 + e + e * e) / 3.0;
        near(measure(&body).volume, want, 2e-3, &what);
    }
}

/// A frame kept upright to a direction spins about the tangent past the rotation-minimising
/// one, at `|a . T| |T' . b| / beta` (`beta = |T x a|`), even along a plane arc, and that
/// spin turns a tilted profile as a twist does (t2 zzHE, PF5849): the unit square tilted
/// `pi / 6` about y, kept upright to `(0, 0.05, 1)`, end scale 0.8, along an arc of radius
/// 10 through 0.15 from the origin about y (leaving up z, nearly along the direction) built
/// walls crossing the start cap (Full `FacesCross` at depths 0.13 and 0.09). The spin's
/// bound here, `|a . T| kappa / beta` about 2 a unit length, takes `sigma r` 0.71 a radian
/// past `c = cos(pi / 6)`, so both entry points refuse it `LawFault::Crossing`. Kept
/// upright to `y`, the arc's axis, the frame does not spin (`a . T = 0`): the same square
/// builds on the exact walls, Full clean, at `A cos(pi / 6) L (1 + k + k^2) / 3`.
#[test]
fn a_tilted_profile_kept_upright_is_refused_where_the_frame_spins() {
    use core::f64::consts::PI;
    let g = PI / 6.0;
    let plane = Frame::new(Point3::ORIGIN, Vec3::new(g.sin(), 0.0, g.cos()), Vec3::Y).unwrap();
    let pieces = [scx_make::Piece::Arc {
        centre: p3(10.0, 0.0, 0.0),
        axis: unit(Vec3::Y),
        start: Point3::ORIGIN,
        angle: 0.15,
    }];
    let arc = [PathSeg::Arc {
        a: Point3::ORIGIN,
        centre: p3(10.0, 0.0, 0.0),
        axis: Vec3::Y,
        angle: 0.15,
    }];
    let upright = |a: Vec3| {
        shaped(
            Orientation::Direction {
                along: unit(a),
                least_sine: 0.01,
            },
            0.0,
            0.8,
        )
    };
    let spinning = upright(Vec3::new(0.0, 0.05, 1.0));
    let path = scx_make::Path::new(&pieces, doc().resolution()).unwrap();
    let e = run(|cx| scx_make::sweep(&square(1.0), &plane, &path, &spinning, cx).map(|_| ()))
        .unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::Law(LawFault::Crossing { .. }))
        ),
        "direct: {e:?}"
    );
    let e = run(|cx| {
        sweep_point_path(
            &square(1.0),
            &plane,
            &segs(arc.to_vec()),
            &spinning,
            cx,
            &mut Budget::unlimited(),
        )
        .map(|_| ())
    })
    .unwrap_err();
    assert!(
        matches!(
            e,
            PathSweepCause::Make(MakeError::Refused(Refusal::Law(LawFault::Crossing { .. })))
        ),
        "feature: {e:?}"
    );
    let k: f64 = 0.8;
    for b in both_entries(&square(1.0), &plane, &pieces, &arc, &upright(Vec3::Y)) {
        full(&b, "kept upright to the arc's axis");
        assert_eq!(b.faces().count(), 6);
        near(
            measure(&b).volume,
            4.0 * g.cos() * 1.5 * (1.0 + k + k * k) / 3.0,
            1e-9,
            "kept upright to the arc's axis",
        );
    }
}
