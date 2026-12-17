// Written for solidcorex. Apache-2.0.
//! The wall scan ([`scx_bodyq::wall_scan`]) on members built as extrusions of their sections,
//! root and corner radii as arcs of the section, every dimension exact: the pin's
//! `wall_scan_tests.rs` (#26292), its members (boxes and cylinders joined, edges rounded) built
//! here as the same solids drawn whole. The face plane's coordinates are the query's: `x`, `y`
//! in the plane, `z = x × y` into the member.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{
    BodyqError, BodyqRefusal, TAPER_COS, WALL_LINE_TOLERANCE, WallQuery, WallRun, WallScan,
    WallVerdict, pick, wall_scan,
};
use scx_brep::{Brep, Document, Entity, EntityKind, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

use WallVerdict::{Behind, CornerRadius, Flat, Off, Open, Proud, RootRadius};

// ---- helpers -------------------------------------------------------------------------------

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn p3(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn v3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

/// The closed polygon through `corners`, a line between each two.
fn polygon(corners: &[[f64; 2]]) -> Vec<Segment> {
    let n = corners.len();
    (0..n)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % n]);
            Segment::line(pt(a[0], a[1]), pt(b[0], b[1]))
        })
        .collect()
}

/// A section's outline: lines between the points, and an arc `(centre, sense)` from a point to
/// the next where one is given.
type Step = ([f64; 2], Option<([f64; 2], Sense)>);

fn outline(path: &[Step]) -> Vec<Segment> {
    let n = path.len();
    (0..n)
        .map(|i| {
            let ((a, arc), (b, _)) = (path[i], path[(i + 1) % n]);
            match arc {
                None => Segment::line(pt(a[0], a[1]), pt(b[0], b[1])),
                Some((c, sense)) => {
                    Segment::arc(pt(c[0], c[1]), pt(a[0], a[1]), pt(b[0], b[1]), sense)
                }
            }
        })
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, Document::default().resolution()).unwrap()
}

/// The member whose section in world `(x, z)` is `section`, along world y from `y0` to `y1`.
fn along_y(section: &Region, y0: f64, y1: f64) -> Brep {
    // z along -y and x along x: the frame's y is world z, so a section point (x, z) is drawn
    // as it reads
    let frame = Frame::new(
        p3([0.0, y1, 0.0]),
        v3([0.0, -1.0, 0.0]),
        v3([1.0, 0.0, 0.0]),
    )
    .unwrap();
    extrude(
        section,
        &frame,
        Span::new(mm(0.0), mm(y1 - y0)),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The plate whose outline in world `(x, y)` is `section`, from z = 0 to `thick`.
fn along_z(section: &Region, thick: f64) -> Brep {
    extrude(
        section,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(thick)),
        &Document::default(),
    )
    .unwrap()
    .body
}

const CW: Sense = Sense::Reversed;
const CCW: Sense = Sense::Forward;

/// An I-section along y from -150 to 150: flanges `b` wide and `tf` thick from z = 0 and up
/// to z = `h`, a web `tw` thick centred on x = 0, root radii `r` (the pin's `i_section`).
fn i_section(b: f64, h: f64, tw: f64, tf: f64, r: f64) -> Brep {
    let (hb, x, top) = (b / 2.0, tw / 2.0, h - tf);
    let section = outline(&[
        ([-hb, 0.0], None),
        ([hb, 0.0], None),
        ([hb, tf], None),
        ([x + r, tf], Some(([x + r, tf + r], CW))),
        ([x, tf + r], None),
        ([x, top - r], Some(([x + r, top - r], CW))),
        ([x + r, top], None),
        ([hb, top], None),
        ([hb, h], None),
        ([-hb, h], None),
        ([-hb, top], None),
        ([-x - r, top], Some(([-x - r, top - r], CW))),
        ([-x, top - r], None),
        ([-x, tf + r], Some(([-x - r, tf + r], CW))),
        ([-x - r, tf], None),
        ([-hb, tf], None),
    ]);
    along_y(&region(section, Vec::new()), -150.0, 150.0)
}

/// The query on `face` with the plane through `origin` along `x` and `y`, the member along
/// world y, looking 500 deep and 5 in front.
fn query(face: FaceId, origin: [f64; 3], x: [f64; 3], y: [f64; 3]) -> WallQuery {
    WallQuery {
        faces: vec![face],
        origin: p3(origin),
        x: v3(x),
        y: v3(y),
        section_axis: v3([0.0, 1.0, 0.0]),
        reach: mm(500.0),
        front: mm(5.0),
        points: Vec::new(),
        lines: Vec::new(),
    }
}

/// The face the ray from `from` along `dir` crosses first.
fn face_hit(b: &Brep, from: [f64; 3], dir: [f64; 3]) -> FaceId {
    let zone = b.resolution().zone();
    pick(
        b,
        p3(from),
        v3(dir),
        EntityKind::Face,
        zone,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .into_iter()
    .find_map(|h| match h.entity {
        Entity::Face(f) if h.distance <= zone.mm() => Some(f),
        _ => None,
    })
    .unwrap()
}

fn try_scan(b: &Brep, q: &WallQuery) -> Result<WallScan, BodyqError> {
    wall_scan(b, q, &mut Budget::unlimited(), &Stop::new())
}

/// The scan of `q` on `b`.
fn scan(b: &Brep, q: &WallQuery) -> WallScan {
    try_scan(b, q).unwrap()
}

/// The body's zone, mm.
fn zone(b: &Brep) -> f64 {
    b.resolution().zone().mm()
}

fn near(a: Length, b: f64) -> bool {
    (a.mm() - b).abs() < 1e-6
}

fn points(v: &[[f64; 2]]) -> Vec<Point2> {
    v.iter().map(|p| pt(p[0], p[1])).collect()
}

fn verdicts(runs: &[WallRun]) -> Vec<WallVerdict> {
    runs.iter().map(|r| r.verdict).collect()
}

/// The flange's outside face of a UC-like section, in the plane z = 0.
fn uc_flange(at: &[[f64; 2]]) -> WallScan {
    let b = i_section(200.0, 200.0, 8.0, 12.0, 10.0);
    let face = face_hit(&b, [50.0, 0.0, -1.0], [0.0, 0.0, 1.0]);
    let mut q = query(face, [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    q.points = points(at);
    scan(&b, &q)
}

// ---- the pin's cases -----------------------------------------------------------------------

#[test]
fn the_taper_limit_is_a_fourteen_percent_slope() {
    assert!((TAPER_COS - 1.0 / (1.0 + 0.14_f64 * 0.14).sqrt()).abs() < 1e-15);
}

#[test]
fn an_i_section_flange_is_behind_over_the_web_and_flat_beside_it() {
    let s = uc_flange(&[[0.0, 0.0], [50.0, 0.0], [120.0, 0.0]]);
    assert_eq!(s.points, vec![Behind, Flat, Off], "{s:?}");
    assert!(near(s.thickness, 12.0), "{s:?}");
    assert!(!s.tube && !s.taper, "{s:?}");
}

#[test]
fn a_query_only_over_the_web_still_reads_behind() {
    // the wall comes from the body's back faces, not from the query's other points
    let s = uc_flange(&[[0.0, 0.0]]);
    assert_eq!(s.points, vec![Behind], "{s:?}");
    assert!(near(s.thickness, 12.0), "{s:?}");
}

#[test]
fn an_i_section_web_has_root_radii_and_flanges() {
    let b = i_section(200.0, 400.0, 8.0, 12.0, 10.0);
    // the web's side at x = 4, the plane's y up the section's height, z = -x into the web
    let face = face_hit(&b, [10.0, 0.0, 200.0], [-1.0, 0.0, 0.0]);
    let mut q = query(face, [4.0, 0.0, 200.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]);
    q.points = points(&[[0.0, 170.0], [0.0, 182.0], [0.0, 195.0]]);
    let s = scan(&b, &q);
    assert_eq!(s.points, vec![Flat, RootRadius, Proud], "{s:?}");
    assert!(near(s.thickness, 8.0), "{s:?}");
}

/// A box section 200 x 200 along y, its outside corners at z = 0 and 200 rounded 25, its wall
/// 10 (the pin's box section: a box with four edges rounded, minus the inner box).
fn box_section() -> Brep {
    let r = 25.0;
    let section = outline(&[
        ([-100.0 + r, 0.0], None),
        ([100.0 - r, 0.0], Some(([100.0 - r, r], CCW))),
        ([100.0, r], None),
        ([100.0, 200.0 - r], Some(([100.0 - r, 200.0 - r], CCW))),
        ([100.0 - r, 200.0], None),
        ([-100.0 + r, 200.0], Some(([-100.0 + r, 200.0 - r], CCW))),
        ([-100.0, 200.0 - r], None),
        ([-100.0, r], Some(([-100.0 + r, r], CCW))),
    ]);
    let hollow = polygon(&[[-90.0, 10.0], [90.0, 10.0], [90.0, 190.0], [-90.0, 190.0]]);
    along_y(&region(section, vec![hollow]), -150.0, 150.0)
}

#[test]
fn a_box_section_face_has_corner_radii_and_a_far_wall() {
    let b = box_section();
    let face = face_hit(&b, [0.0, 0.0, -1.0], [0.0, 0.0, 1.0]);
    let mut q = query(face, [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    q.points = points(&[[0.0, 0.0], [90.0, 0.0]]);
    let s = scan(&b, &q);
    assert_eq!(s.points, vec![Flat, CornerRadius], "{s:?}");
    assert!(s.tube, "{s:?}");
    // a flat ray leaves the tube by the far wall's outside, 200 deep; a radius gives no exit
    assert!(near(s.exits[0], 200.0) && s.exits[1].mm() == 0.0, "{s:?}");
    assert!(near(s.thickness, 10.0), "{s:?}");
}

#[test]
fn between_an_i_sections_flanges_is_open_not_a_tube() {
    // beside the web the ray passes the near flange, the open space and the far flange
    let s = uc_flange(&[[50.0, 0.0]]);
    assert_eq!(s.points, vec![Flat], "{s:?}");
    assert!(!s.tube, "{s:?}");
    assert!(near(s.thickness, 12.0), "{s:?}");
    // the hole stops at the near flange: it leaves the member 12 deep
    assert!(near(s.exits[0], 12.0), "{s:?}");
}

/// The two flange toes of an I-section 300 wide and deep at x = 150 (z 0..10 and 290..300),
/// coplanar faces of one body, as one mating face: a point on either toe is flat through the
/// flange's 300, a point between them, over the web 146 behind, is off. On one toe alone the
/// other reads off. Each toe is narrower than a cell of a back-face grid across both (25), and
/// neither holds one of its rays: the grid runs over each face's own box.
#[test]
fn both_flange_toes_as_one_face_are_flat_and_off_between() {
    let b = i_section(300.0, 300.0, 8.0, 10.0, 10.0);
    let low = face_hit(&b, [151.0, 0.0, 5.0], [-1.0, 0.0, 0.0]);
    let high = face_hit(&b, [151.0, 0.0, 295.0], [-1.0, 0.0, 0.0]);
    assert_ne!(low, high);
    // the plane's x up world z from z = 150, z = x × y into the member (−X)
    let mut q = query(high, [150.0, 0.0, 150.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    q.points = points(&[[-145.0, 0.0], [145.0, 0.0], [0.0, 0.0]]);
    let one = scan(&b, &q);
    assert_eq!(one.points, vec![Off, Flat, Off], "{one:?}");
    q.faces = vec![high, low];
    let s = scan(&b, &q);
    assert_eq!(s.points, vec![Flat, Flat, Off], "{s:?}");
    assert!(near(s.thickness, 300.0), "{s:?}");
    assert!(near(s.exits[0], 300.0) && near(s.exits[1], 300.0), "{s:?}");
}

#[test]
fn a_stiffener_welded_behind_is_behind() {
    // a plate 200 x 200 x 20 with a rib 10 wide and 50 tall behind it, along y
    let section = polygon(&[
        [-100.0, 0.0],
        [100.0, 0.0],
        [100.0, 20.0],
        [5.0, 20.0],
        [5.0, 70.0],
        [-5.0, 70.0],
        [-5.0, 20.0],
        [-100.0, 20.0],
    ]);
    let b = along_y(&region(section, Vec::new()), -100.0, 100.0);
    let face = face_hit(&b, [40.0, 0.0, -1.0], [0.0, 0.0, 1.0]);
    let mut q = query(face, [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    q.points = points(&[[0.0, 0.0], [40.0, 0.0]]);
    let s = scan(&b, &q);
    assert_eq!(s.points, vec![Behind, Flat], "{s:?}");
    assert!(near(s.thickness, 20.0), "{s:?}");
}

/// A plate 100 x 100 from z = 0 whose back face rises `slope` along x through z = 20.
fn tapered_plate(slope: f64) -> Brep {
    let section = polygon(&[
        [-50.0, 0.0],
        [50.0, 0.0],
        [50.0, 20.0 + 50.0 * slope],
        [-50.0, 20.0 - 50.0 * slope],
    ]);
    along_y(&region(section, Vec::new()), -50.0, 50.0)
}

#[test]
fn a_tapered_flange_is_flat_with_taper() {
    // 20 thick at the origin; a 20% slope is no back face, so no wall
    for (slope, want, taper, thick) in [(0.08, Flat, true, 20.0), (0.20, Behind, false, 0.0)] {
        let b = tapered_plate(slope);
        let face = face_hit(&b, [0.0, 0.0, -1.0], [0.0, 0.0, 1.0]);
        let mut q = query(face, [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        q.points = points(&[[0.0, 0.0]]);
        let s = scan(&b, &q);
        assert_eq!(s.points, vec![want], "{slope}: {s:?}");
        assert_eq!(s.taper, taper, "{slope}: {s:?}");
        assert!(near(s.thickness, thick), "{slope}: {s:?}");
    }
}

#[test]
fn a_round_bar_lying_on_the_face_is_proud() {
    // a bar R 10 along y on the plate's face, its axis 8 in front of it: near its side the ray
    // enters the bar's convex face within its radius of the plane, which is no corner radius.
    // The bar meets the face's plane at x = 50 ± 6.
    let section = outline(&[
        ([-100.0, 0.0], None),
        ([44.0, 0.0], Some(([50.0, -8.0], CCW))),
        ([56.0, 0.0], None),
        ([100.0, 0.0], None),
        ([100.0, 20.0], None),
        ([-100.0, 20.0], None),
    ]);
    let b = along_y(&region(section, Vec::new()), -100.0, 100.0);
    let face = face_hit(&b, [0.0, 0.0, -1.0], [0.0, 0.0, 1.0]);
    let mut q = query(face, [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    q.front = mm(20.0);
    q.points = points(&[[59.9, 0.0], [50.0, 0.0], [0.0, 0.0]]);
    let s = scan(&b, &q);
    assert_eq!(s.points, vec![Proud, Proud, Flat], "{s:?}");
}

/// A 200 square plate 20 thick with round holes R 11 at `centres` on y = 0.
fn holed_plate(centres: &[f64]) -> Brep {
    let outer = polygon(&[
        [-100.0, -100.0],
        [100.0, -100.0],
        [100.0, 100.0],
        [-100.0, 100.0],
    ]);
    let holes = centres
        .iter()
        .map(|&x| vec![Segment::circle(pt(x, 0.0), 11.0, CCW)])
        .collect();
    along_z(&region(outer, holes), 20.0)
}

#[test]
fn an_existing_hole_reads_open() {
    let b = holed_plate(&[50.0]);
    let face = face_hit(&b, [0.0, 0.0, -1.0], [0.0, 0.0, 1.0]);
    let mut q = query(face, [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    q.points = points(&[[50.0, 0.0], [0.0, 0.0], [150.0, 0.0]]);
    let s = scan(&b, &q);
    assert_eq!(s.points, vec![Open, Flat, Off], "{s:?}");
}

#[test]
fn scan_line_runs_change_where_the_verdict_does() {
    let b = i_section(200.0, 200.0, 8.0, 12.0, 10.0);
    let face = face_hit(&b, [50.0, 0.0, -1.0], [0.0, 0.0, 1.0]);
    let mut q = query(face, [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    q.lines = vec![(pt(-150.0, 0.0), pt(150.0, 0.0))];
    let s = scan(&b, &q);
    let tol = zone(&b);
    assert_eq!(s.lines.len(), 1);
    let runs = &s.lines[0];
    assert_eq!(
        verdicts(runs),
        vec![Off, Flat, Behind, Flat, Off],
        "{runs:?}"
    );
    assert_eq!(runs[0].from, 0.0);
    // bisected to the line tolerance: the flange's edges at x = ±100 within it and two zones;
    // the root radii's tangent edges at x = ±14 within it and the edge's own band, where the
    // pick names either face (under the ten zones a run must span)
    for (run, x, within) in [
        (1, -100.0, 2.0),
        (2, -14.0, 10.0),
        (3, 14.0, 10.0),
        (4, 100.0, 2.0),
    ] {
        let at = -150.0 + 300.0 * runs[run].from;
        assert!(
            (at - x).abs() <= WALL_LINE_TOLERANCE + within * tol,
            "{x}: {at} (zone {tol})"
        );
    }
}

#[test]
fn a_query_the_scan_refuses_names_why() {
    let b = along_z(
        &region(
            polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]),
            Vec::new(),
        ),
        10.0,
    );
    let face = face_hit(&b, [5.0, 5.0, -1.0], [0.0, 0.0, 1.0]);
    let good = query(face, [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    assert!(try_scan(&b, &good).is_ok());
    let other = i_section(200.0, 200.0, 8.0, 12.0, 10.0);
    let foreign = other
        .faces()
        .map(scx_brep::Face::id)
        .find(|&f| b.face(f).is_none())
        .expect("the I-section has more faces than the block");
    let wall = |part| Err(BodyqError::Refused(BodyqRefusal::WallQuery { part }));
    let cases: [(WallQuery, Result<(), BodyqError>); 8] = [
        (
            WallQuery {
                faces: vec![face, foreign],
                ..good.clone()
            },
            Err(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Face(foreign),
            })),
        ),
        (
            WallQuery {
                faces: Vec::new(),
                ..good.clone()
            },
            wall("faces"),
        ),
        (
            WallQuery {
                faces: vec![face; 65],
                ..good.clone()
            },
            wall("faces"),
        ),
        (
            WallQuery {
                points: vec![pt(f64::NAN, 0.0)],
                ..good.clone()
            },
            Err(BodyqError::Refused(BodyqRefusal::NotFinite)),
        ),
        (
            WallQuery {
                reach: mm(2001.0),
                ..good.clone()
            },
            wall("reach"),
        ),
        (
            WallQuery {
                lines: vec![(pt(0.0, 0.0), pt(1.0, 0.0)); 257],
                ..good.clone()
            },
            wall("lines"),
        ),
        (
            WallQuery {
                points: vec![pt(0.0, 0.0); 4097],
                ..good.clone()
            },
            wall("points"),
        ),
        (
            WallQuery {
                y: v3([2.0, 0.0, 0.0]),
                ..good.clone()
            },
            Err(BodyqError::Refused(BodyqRefusal::NoDirection)),
        ),
    ];
    for (q, want) in cases {
        assert_eq!(try_scan(&b, &q).map(|_| ()), want);
    }
}

/// A channel along y from -150 to 150, 200 deep and 75 wide: its web 8 thick from x = 0, its
/// flanges 12 thick reaching to x = 75, root radii 8. The web's inside face is at x = 8.
fn channel() -> Brep {
    let section = outline(&[
        ([0.0, -100.0], None),
        ([75.0, -100.0], None),
        ([75.0, -88.0], None),
        ([16.0, -88.0], Some(([16.0, -80.0], CW))),
        ([8.0, -80.0], None),
        ([8.0, 80.0], Some(([16.0, 80.0], CW))),
        ([16.0, 88.0], None),
        ([75.0, 88.0], None),
        ([75.0, 100.0], None),
        ([0.0, 100.0], None),
    ]);
    along_y(&region(section, Vec::new()), -150.0, 150.0)
}

#[test]
fn a_channel_webs_scan_lines_cost_few_rays() {
    // 10 lines up the web's inside face, 230 long, 2 apart along the channel: off, the flange
    // proud, the root radius, the flat web and back again
    let b = channel();
    let face = face_hit(&b, [20.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
    let mut q = query(face, [8.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    q.front = mm(170.0);
    q.lines = (0..10)
        .map(|i| {
            let y = -60.0 + 2.0 * f64::from(i);
            (pt(-115.0, y), pt(115.0, y))
        })
        .collect();
    let s = scan(&b, &q);
    for runs in &s.lines {
        assert_eq!(
            verdicts(runs),
            vec![Off, Proud, RootRadius, Flat, RootRadius, Proud, Off],
            "{runs:?}"
        );
        // the flanges' tips at ±100 and inner faces at ±88 within 0.01
        for (run, x) in [(1, -100.0), (2, -88.0), (5, 88.0), (6, 100.0)] {
            let at = -115.0 + 230.0 * runs[run].from;
            assert!((at - x).abs() <= WALL_LINE_TOLERANCE, "{x}: {at}");
        }
    }
    // the pin's bound: about 2 295 before line boundaries were bisected to the line tolerance
    // and the off rays kept clear of the face, 1 604 after
    assert!(s.rays < 1_900, "{} rays", s.rays);
}

#[test]
fn a_point_over_a_chamfered_edge_of_the_face_is_off() {
    // a 45° chamfer 5 on the face's edge at x = 100: at x = 97.5 the ray enters the chamfer
    // 2.5 behind the plane, shallower than half the 20 wall, and must not start its off rays
    // inside the material
    let section = polygon(&[
        [-100.0, 0.0],
        [95.0, 0.0],
        [100.0, 5.0],
        [100.0, 20.0],
        [-100.0, 20.0],
    ]);
    let b = along_y(&region(section, Vec::new()), -100.0, 100.0);
    let face = face_hit(&b, [0.0, 0.0, -1.0], [0.0, 0.0, 1.0]);
    let mut q = query(face, [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    q.points = points(&[[97.5, 0.0], [0.0, 0.0]]);
    let s = scan(&b, &q);
    assert_eq!(s.points, vec![Off, Flat], "{s:?}");
}

#[test]
fn a_holed_faces_open_and_off_cost_few_rays() {
    // a 200 square plate 20 thick with two Ø22 holes at x = ±50: each hole's centre and 16 rim
    // points 9 out, and 4 lines across both holes and past the plate's edges
    let b = holed_plate(&[-50.0, 50.0]);
    let face = face_hit(&b, [0.0, 0.0, -1.0], [0.0, 0.0, 1.0]);
    let mut q = query(face, [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    for cx in [-50.0, 50.0] {
        q.points.push(pt(cx, 0.0));
        for i in 0..16 {
            let a = f64::from(i) * core::f64::consts::PI / 8.0;
            let (sin, cos) = scx_num::fmath::sin_cos(a);
            q.points.push(pt(cx + 9.0 * cos, 9.0 * sin));
        }
    }
    q.points.push(pt(150.0, 0.0));
    q.lines = [-6.0, -2.0, 2.0, 6.0]
        .iter()
        .map(|&y| (pt(-150.0, y), pt(150.0, y)))
        .collect();
    let s = scan(&b, &q);
    let (last, open) = s.points.split_last().unwrap();
    assert!(open.iter().all(|&v| v == Open), "{s:?}");
    assert_eq!(*last, Off);
    for runs in &s.lines {
        assert_eq!(
            verdicts(runs),
            vec![Off, Flat, Open, Flat, Open, Flat, Off],
            "{runs:?}"
        );
    }
    // the pin's bound: 1 368 when Open and Off were told apart by rays along the plane, 655 by
    // the face's loops
    assert!(s.rays < 900, "{} rays", s.rays);
}

#[test]
fn each_scan_line_reads_the_same_alone_or_after_others() {
    // A line's runs are its own: on the box section, the line across the corner radii reads
    // the same whether or not lines and points came before it. (The pin's case cuts a window
    // through one side wall so that one line crosses an open hollow and the other an enclosed
    // one; that body is not an extrusion, and its test is listed as a gap.)
    let b = box_section();
    let face = face_hit(&b, [0.0, 0.0, -1.0], [0.0, 0.0, 1.0]);
    let mut q = query(face, [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let (first, second) = (
        (pt(-120.0, -75.0), pt(120.0, -75.0)),
        (pt(-120.0, 75.0), pt(120.0, 75.0)),
    );
    q.lines = vec![second];
    let alone = scan(&b, &q);
    assert_eq!(
        verdicts(&alone.lines[0]),
        vec![Off, CornerRadius, Flat, CornerRadius, Off],
        "{alone:?}"
    );
    assert!(alone.tube, "{alone:?}");
    q.lines = vec![first, second];
    q.points = points(&[[0.0, 0.0], [95.0, 0.0]]);
    let both = scan(&b, &q);
    assert_eq!(both.lines[1], alone.lines[0]);
}
