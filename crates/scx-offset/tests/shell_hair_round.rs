// Written for solidcorex. Apache-2.0.
//! A shell whose wall is a hair thinner than a round it passes (the pin's #33441, issue
//! #30027, `offset_faces::sharpen_inside_rounds`).
//!
//! A convex round of radius `r` between two walls an inward shell moves by `t` leaves an
//! inside round of radius `d = r - t`. Where `d` is positive but under the smallest round
//! the blend builds (eight zones, the pin's `is_radius_supported`), the cavity's walls meet
//! at the sharp edge instead; the outside keeps its round. From eight zones up the cavity
//! keeps its round of radius `d`.
//!
//! **Truth** (the pin's tests, hand-worked): the volumes below are closed forms of the round
//! and the cavity. Kept or sharpened, the inside round changes the volume by at most
//! `(1 - pi/4) d^2` per unit length, under 1e-7 mm^3 here: the volume bound (1e-7 of the
//! volume, the pin's) takes both, and the topology test tells them apart.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Changes, Document, EdgeShape, Entity, FaceId, Origin, Origins};
use scx_check::{Class, Scope};
use scx_make::Turn;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, ShellWhy, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The inside rounds of #30027: rounds a hair larger than the wall, leaving an inside round
/// of radius `d` (1e-6 to 1e-4 mm, the zone being 1e-5).
const INSIDE_ROUNDS: [f64; 11] = [
    1e-6, 2e-6, 5e-6, 1e-5, 1.5e-5, 2e-5, 3e-5, 4e-5, 5e-5, 8e-5, 1e-4,
];

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The 60 x 40 x 25 block at the origin.
fn block() -> Brep {
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| scx_make::block(&f, [60.0, 40.0, 25.0].map(mm), cx))
        .unwrap()
        .body
}

/// The distance from `q` to the edge's curve over its interval: the nearest of 256 stations,
/// refined by a ternary search between its neighbours.
fn distance(curve: &scx_curve::Curve, lo: f64, hi: f64, q: Point3) -> f64 {
    let at = |t: f64| (curve.point(t) - q).length();
    let step = (hi - lo) / 256.0;
    let best = (0..=256)
        .map(|i| lo + step * f64::from(i))
        .min_by(|&a, &b| at(a).total_cmp(&at(b)))
        .unwrap_or(lo);
    let (mut a, mut b) = ((best - step).max(lo), (best + step).min(hi));
    for _ in 0..200 {
        let (m1, m2) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
        if at(m1) < at(m2) {
            b = m2;
        } else {
            a = m1;
        }
    }
    at(0.5 * (a + b))
}

/// The edge of `b` through each of `at` (within 1e-6).
fn edges_at(b: &Brep, at: &[Point3]) -> Vec<scx_brep::EdgeId> {
    at.iter()
        .map(|&q| {
            b.edges()
                .find(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        distance(curve, interval.min(), interval.max(), q) < 1e-6
                    }
                    EdgeShape::Collapsed => false,
                })
                .unwrap_or_else(|| panic!("no edge at {q:?}"))
                .id()
        })
        .collect()
}

/// `b` with the edges through `at` rounded `r`, as SolidCraft's fillet asks.
fn round(b: &Brep, at: &[Point3], r: f64) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: edges_at(b, at),
        size: AskSize::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// The plane face of `b` through `q`.
fn plane_at(b: &Brep, q: Point3) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if (q - p.frame().origin()).dot(p.frame().z().as_vec()).abs() < 1e-9)
        })
        .unwrap_or_else(|| panic!("no plane at {q:?}"))
        .id()
}

/// Shells `rounded` open at the plane through `open`, wall `t`, and checks it Full clean and
/// within 1e-7 of `want` (the pin's bound), or says why not.
fn shelled(
    tag: &str,
    rounded: Result<Brep, String>,
    open: Point3,
    t: f64,
    want: f64,
) -> Option<String> {
    let b = match rounded {
        Ok(b) => b,
        Err(e) => return Some(format!("{tag}: round failed: {e}")),
    };
    let faces = [plane_at(&b, open)];
    match with_cx(|cx| shell(&b, &faces, mm(-t), Join::Extend, cx)) {
        Ok(done) => {
            let s = done.body;
            let r = with_cx(|cx| scx_check::check(&s, cx, Scope::Full).unwrap());
            let got = vol(&s);
            if !r.is_clean() || r.class != Class::Solid || !r.undecided.is_empty() {
                Some(format!("{tag}: not clean: {:?} {:?}", r.class, r.list))
            } else if !got.is_finite() || (got - want).abs() > 1e-7 * want {
                Some(format!("{tag}: vol {got:.9} vs {want:.9}"))
            } else {
                None
            }
        }
        Err(e) => Some(format!("{tag}: shell failed: {e:?}")),
    }
}

/// The pin's `issue_30027_shell_one_round_a_hair_larger_than_the_wall`: the block's top front
/// edge rounded `3 + d`, hollowed to walls of 3 open at the bottom. By hand, `60000 - (1 -
/// pi/4) r^2 60` less the cavity `54 34 22 - (1 - pi/4)(r - 3)^2 54`.
#[test]
fn a_round_a_hair_over_the_wall_shells_to_its_closed_form() {
    let k = 1.0 - 0.25 * PI;
    let want = |r: f64| {
        60_000.0 - k * r * r * 60.0 - (54.0 * 34.0 * 22.0 - k * (r - 3.0) * (r - 3.0) * 54.0)
    };
    // The issue's hand values for rounds 3, 3.00002 and 3.0001.
    assert!((want(3.0) - 19_492.115_008_235).abs() < 1e-8);
    assert!((want(3.00002) - 19_492.113_463_101).abs() < 1e-8);
    assert!((want(3.0001) - 19_492.107_282_556).abs() < 1e-8);
    let b = block();
    let fails: Vec<String> = INSIDE_ROUNDS
        .iter()
        .filter_map(|&d| {
            let rounded = round(&b, &[Point3::new(30.0, 0.0, 25.0)], 3.0 + d);
            shelled(
                &format!("one edge d={d:e}"),
                rounded,
                Point3::new(30.0, 20.0, 0.0),
                3.0,
                want(3.0 + d),
            )
        })
        .collect();
    assert!(fails.is_empty(), "{fails:#?}");
}

/// The cylinder faces of `b` of radius `r` (within 1e-9).
fn cylinders(b: &Brep, r: f64) -> usize {
    b.faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9),
        )
        .count()
}

/// The pin's `issue_30027_shell_keeps_the_outside_round_and_resolves_the_inside`: the
/// shelled block has six outer faces, the bottom rim and five cavity walls (12 faces, 27
/// edges, 18 vertices); an inside round kept adds its cylinder, three edges and two
/// vertices. Under eight zones (d = 2e-5) the inside meets sharp; from eight zones up (8e-5,
/// 1e-4) it keeps its round of radius d. The outside keeps its round of `3 + d` throughout.
#[test]
fn the_outside_keeps_its_round_and_the_inside_sharpens_under_eight_zones() {
    let b = block();
    for (d, keeps_inside) in [(2e-5, false), (8e-5, true), (1e-4, true)] {
        let rounded = round(&b, &[Point3::new(30.0, 0.0, 25.0)], 3.0 + d).unwrap();
        let open = [plane_at(&rounded, Point3::new(30.0, 20.0, 0.0))];
        let s = with_cx(|cx| shell(&rounded, &open, mm(-3.0), Join::Extend, cx))
            .unwrap()
            .body;
        let counts = (s.faces().count(), s.edges().count(), s.vertices().count());
        let want = if keeps_inside {
            (13, 30, 20)
        } else {
            (12, 27, 18)
        };
        assert_eq!(counts, want, "topology at d={d:e}");
        assert_eq!(cylinders(&s, 3.0 + d), 1, "outer cylinder at d={d:e}");
        assert_eq!(
            cylinders(&s, d),
            usize::from(keeps_inside),
            "inner cylinder at d={d:e}"
        );
    }
}

/// A frustum (radius `r0` at z = 0, `r1` at z = `h`) with its top rim rounded `rho`.
fn frustum_volume(r0: f64, r1: f64, h: f64, rho: f64) -> f64 {
    let theta = atan((r0 - r1) / h);
    let (sin_t, cos_t) = (sin(theta), cos(theta));
    let rc = r1 - rho * (1.0 - sin_t) / cos_t;
    let zc = h - rho;
    let rt = rc + rho * cos_t;
    let zt = zc + rho * sin_t;
    let i1 = 1.0 - sin_t;
    let i2 = 0.5 * (0.5 * PI - theta - sin_t * cos_t);
    let i3 = 2.0 / 3.0 - sin_t + sin_t * sin_t * sin_t / 3.0;
    PI * zt / 3.0 * (r0 * r0 + r0 * rt + rt * rt)
        + PI * rho * (rc * rc * i1 + 2.0 * rc * rho * i2 + rho * rho * i3)
}

/// The frustum of radius 30 at z = 0 and 21 at z = 40, revolved about z.
fn frustum() -> Brep {
    let p = Point2::new;
    let corners = [p(0.0, 0.0), p(30.0, 0.0), p(21.0, 40.0), p(0.0, 40.0)];
    let segs: Vec<Segment> = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // x along X, y along Z: the axis is z.
    let f = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    with_cx(|cx| scx_make::revolve(&region, &f, Turn::Full, cx))
        .unwrap()
        .body
}

/// The pin's `issue_30027_shell_corpus_parts_with_a_round_a_hair_larger_than_the_wall`: the
/// corpus's tray, cup, cone cap and crown with the round a hair over the wall, each against
/// its closed form (checked against the corpus's exact volume at d = 2e-5; the tray's less the
/// hole of radius 5 the corpus drills afterwards).
#[test]
fn corpus_parts_with_a_round_a_hair_over_the_wall_shell_to_their_closed_forms() {
    let k = 1.0 - 0.25 * PI;
    // The block, its four upright edges rounded r, open at the top, wall t.
    let tray = |r: f64, t: f64| {
        (2400.0 - (4.0 - PI) * r * r) * 25.0
            - ((60.0 - 2.0 * t) * (40.0 - 2.0 * t) - (4.0 - PI) * (r - t) * (r - t)) * (25.0 - t)
    };
    // A cylinder (radius, height) with its bottom rim rounded rho: the ring the round takes
    // off, revolved, has area (1 - pi/4) rho^2 and moment rho^3 (5/6 - pi/4) from the side.
    let cup = |radius: f64, h: f64, rho: f64| {
        PI * radius * radius * h
            - 2.0 * PI * (radius * k * rho * rho - rho * rho * rho * (5.0 / 6.0 - 0.25 * PI))
    };
    // What a round rb takes off the top loop of a rounded rectangle (l x w, corners rc).
    let loop_round = |l: f64, w: f64, rc: f64, rb: f64| {
        k * rb * rb * (2.0 * (l - 2.0 * rc) + 2.0 * (w - 2.0 * rc))
            + PI * rb * rb * ((2.0 - 0.5 * PI) * rc - (5.0 / 3.0 - 0.5 * PI) * rb)
    };
    // The block, uprights rounded 8, the top loop rho, open at the bottom, wall t.
    let crown = |rho: f64, t: f64| {
        let outer = (2400.0 - (4.0 - PI) * 64.0) * 25.0 - loop_round(60.0, 40.0, 8.0, rho);
        let inner = ((60.0 - 2.0 * t) * (40.0 - 2.0 * t) - (4.0 - PI) * (8.0 - t) * (8.0 - t))
            * (25.0 - t)
            - loop_round(60.0 - 2.0 * t, 40.0 - 2.0 * t, 8.0 - t, rho - t);
        outer - inner
    };
    let (r0, r1, hc, tc) = (30.0_f64, 21.0_f64, 40.0_f64, 2.0_f64);
    let theta = atan((r0 - r1) / hc);
    let cone_cap = |d: f64| {
        frustum_volume(r0, r1, hc, tc + d)
            - frustum_volume(
                r0 - tc / cos(theta),
                r1 - tc * (1.0 - sin(theta)) / cos(theta),
                hc - tc,
                d,
            )
    };
    // The corpus's exact volumes at d = 2e-5.
    assert!((tray(3.00002, 3.0) - 75.0 * PI - 19_179.236_322_815_4).abs() < 1e-8);
    assert!(
        (cup(20.0, 30.0, 3.00002) - cup(17.0, 27.0, 2e-5) - 12_950.684_344_439_123).abs() < 1e-8
    );
    assert!((cone_cap(2e-5) - 14_855.091_073_893_107).abs() < 1e-8);
    assert!((crown(3.00002, 3.0) - 18_355.043_430_476_79).abs() < 1e-8);

    let b = block();
    let uprights = [
        Point3::new(0.0, 0.0, 12.5),
        Point3::new(60.0, 0.0, 12.5),
        Point3::new(0.0, 40.0, 12.5),
        Point3::new(60.0, 40.0, 12.5),
    ];
    let can = with_cx(|cx| {
        scx_make::cylinder(
            &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
            mm(20.0),
            mm(30.0),
            cx,
        )
    })
    .unwrap()
    .body;
    let cone = frustum();
    let crowned = round(&b, &uprights, 8.0).unwrap();
    let crown_tops = [
        Point3::new(30.0, 0.0, 25.0),
        Point3::new(30.0, 40.0, 25.0),
        Point3::new(0.0, 20.0, 25.0),
        Point3::new(60.0, 20.0, 25.0),
        Point3::new(3.2, 1.6, 25.0),
        Point3::new(3.2, 38.4, 25.0),
        Point3::new(56.8, 1.6, 25.0),
        Point3::new(56.8, 38.4, 25.0),
    ];
    let mut fails = Vec::new();
    for d in INSIDE_ROUNDS {
        fails.extend(shelled(
            &format!("tray d={d:e}"),
            round(&b, &uprights, 3.0 + d),
            Point3::new(52.5, 20.0, 25.0),
            3.0,
            tray(3.0 + d, 3.0),
        ));
        fails.extend(shelled(
            &format!("cup d={d:e}"),
            round(&can, &[Point3::new(12.0, 16.0, 0.0)], 3.0 + d),
            Point3::new(0.0, 0.0, 30.0),
            3.0,
            cup(20.0, 30.0, 3.0 + d) - cup(17.0, 27.0, d),
        ));
        fails.extend(shelled(
            &format!("cone_cap d={d:e}"),
            round(&cone, &[Point3::new(12.6, 16.8, 40.0)], tc + d),
            Point3::ORIGIN,
            tc,
            cone_cap(d),
        ));
        fails.extend(shelled(
            &format!("crown d={d:e}"),
            round(&crowned, &crown_tops, 3.0 + d),
            Point3::new(30.0, 20.0, 0.0),
            3.0,
            crown(3.0 + d, 3.0),
        ));
    }
    assert!(
        fails.is_empty(),
        "{} of {} refused or wrong: {fails:#?}",
        fails.len(),
        4 * INSIDE_ROUNDS.len()
    );
}

/// The block's three edges at the corner (0, 0, 25) rounded `r` together: three cylinders
/// meeting in a ball (t2's review 1218zz37).
fn corner(r: f64) -> Brep {
    let at = [
        Point3::new(30.0, 0.0, 25.0),
        Point3::new(0.0, 20.0, 25.0),
        Point3::new(0.0, 0.0, 12.5),
    ];
    round(&block(), &at, r).unwrap()
}

/// The ball face of `b`.
fn ball(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .expect("a ball")
        .id()
}

/// [`corner`] shelled to walls of 3 open at the bottom, its inside corner sharp. By hand: an
/// edge of length `l` rounded `r` takes `(1 - pi/4) r^2` per unit length off its `l - r` up to
/// the ball, and the corner cube of side `r` less its eighth of the ball takes `(1 - pi/6)
/// r^3`; the edges are 60, 40 and 25 long. The cavity is the 54 x 34 x 22 box (its inside
/// round of `r - 3`, kept, would take under 1e-8 mm^3 more).
fn corner_shelled(r: f64) -> f64 {
    let rounds = (1.0 - 0.25 * PI) * r * r * (125.0 - 3.0 * r) + (1.0 - PI / 6.0) * r * r * r;
    60_000.0 - rounds - 54.0 * 34.0 * 22.0
}

/// t2's reproducer (1218zz37): the corner's three rounds a hair over the wall sharpen inside,
/// and deleting them from the cavity's source takes the ball where they meet. Asked open, the
/// ball would be sealed (a Full-clean body of four shells with the cavity closed, 24879.085
/// mm^3; with the bottom also asked, one opening of two lost at 19371.085), so the shell is
/// refused naming the ball (the pin's check after `sharpen_inside_rounds`, #33441: "removed a
/// selected opening"). The bottom alone keeps its opening and builds.
#[test]
fn an_opening_the_sharpening_deletes_is_refused_not_sealed() {
    for r in [3.000_05, 3.000_079] {
        let b = corner(r);
        let (ball, bottom) = (ball(&b), plane_at(&b, Point3::new(30.0, 20.0, 0.0)));
        for open in [vec![ball], vec![ball, bottom]] {
            let got = with_cx(|cx| shell(&b, &open, mm(-3.0), Join::Extend, cx));
            assert!(
                matches!(
                    got,
                    Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                        ShellWhy::OpeningLost { face }
                    ))) if face == ball
                ),
                "R{r} open {open:?}: {:?}",
                got.map(|d| (d.body.faces().count(), vol(&d.body)))
            );
        }
    }
}

/// The corner's bottom-only shell builds Full clean to its closed form with the rounds
/// sharpened inside, from a hair over the wall (R3.00002, PF5588's `Absent(Vertex)` defect
/// before) to just under eight zones over it (R3.000079): the cavity's corner meets sharp, the
/// outside keeps its three cylinders and ball.
#[test]
fn the_bottom_opens_under_three_rounds_meeting_in_a_ball() {
    let fails: Vec<String> = [3.000_02, 3.000_05, 3.000_079]
        .iter()
        .filter_map(|&r| {
            shelled(
                &format!("corner R{r}"),
                Ok(corner(r)),
                Point3::new(30.0, 20.0, 0.0),
                3.0,
                corner_shelled(r),
            )
        })
        .collect();
    assert!(fails.is_empty(), "{fails:#?}");
}

/// Whether `e` is an entity of `b`.
fn has(b: &Brep, e: Entity) -> bool {
    match e {
        Entity::Region(r) => b.region(r).is_some(),
        Entity::Shell(s) => b.shell(s).is_some(),
        Entity::Face(f) => b.face(f).is_some(),
        Entity::Edge(e) => b.edge(e).is_some(),
        Entity::Vertex(v) => b.vertex(v).is_some(),
    }
}

/// Every origin of a created face, edge or vertex in `changes` that names an entity of the
/// edited body (`Origin::Offset`, and a part's `Face`, `Edge` or `Vertex`) and is not one of
/// `b`'s, as `kind id: origin`; with the count of created lists holding an `Offset` beside
/// another origin.
fn dangling(b: &Brep, changes: &Changes) -> (Vec<String>, usize) {
    let lists: Vec<(String, &Origins)> = (changes.faces.created.iter())
        .map(|(f, o)| (format!("face {f:?}"), o))
        .chain(
            changes
                .edges
                .created
                .iter()
                .map(|(e, o)| (format!("edge {e:?}"), o)),
        )
        .chain(
            changes
                .vertices
                .created
                .iter()
                .map(|(v, o)| (format!("vertex {v:?}"), o)),
        )
        .collect();
    let mut bad = Vec::new();
    let mut mixed = 0;
    for (made, list) in &lists {
        let offsets = list
            .iter()
            .filter(|o| matches!(o, Origin::Offset(_)))
            .count();
        if offsets > 0 && list.as_slice().len() > offsets {
            mixed += 1;
        }
        for &o in list.as_slice() {
            let named = match o {
                Origin::Offset(e) => Some(e),
                _ => o.part_of(),
            };
            if let Some(e) = named.filter(|&e| !has(b, e)) {
                bad.push(format!("{made}: {o:?} ({e:?} not in the input)"));
            }
        }
    }
    (bad, mixed)
}

/// t2's hold 1218zz56: the corner's bottom-only shell names the input's entities. The cavity
/// is the offset of the body with the hair rounds deleted; its changes run from that source,
/// so before they were composed after the deletion's the created walls named the source's
/// ids as the input's (R3.00002: edges 33, 34, 35 offsets of absent edges 25, 26, 29, vertex
/// 22 of absent vertex 17). Every `Offset` and part origin of every created entity, in single
/// and mixed lists alike, resolves in the rounded block.
#[test]
fn the_bottom_shell_s_origins_name_entities_of_the_input() {
    let mut fails = Vec::new();
    let mut offsets = 0;
    for r in [3.000_02, 3.000_05, 3.000_079] {
        let b = corner(r);
        let open = [plane_at(&b, Point3::new(30.0, 20.0, 0.0))];
        let done = with_cx(|cx| shell(&b, &open, mm(-3.0), Join::Extend, cx)).unwrap();
        let (bad, mixed) = dangling(&b, &done.changes);
        fails.extend(bad.into_iter().map(|x| format!("R{r} {x}")));
        offsets += mixed;
        let walls = (done.changes.faces.created.iter().map(|(_, o)| o))
            .chain(done.changes.edges.created.iter().map(|(_, o)| o))
            .chain(done.changes.vertices.created.iter().map(|(_, o)| o))
            .flat_map(|o| o.iter())
            .filter(|o| matches!(o, Origin::Offset(_)))
            .count();
        assert!(walls > 0, "R{r}: no created entity is an offset");
    }
    assert!(fails.is_empty(), "{fails:#?}");
    assert!(
        offsets > 0,
        "no created list mixes an offset with another origin"
    );
}
