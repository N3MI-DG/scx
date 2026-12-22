// Written for solidcorex. Apache-2.0.
//! Rounds on the corner seams of a loft from a square of concave arcs to a circle, the square's
//! loop started on each side and run either way (row `PF6126`, Brett's design
//! `concave_square_loft`, its sides unsplit): the square 20 x 20 at z 0, each side one arc of
//! sag 2 (radius 26), lofted to the circle of radius 5 at z 20, leaving the square at 15
//! degrees and the circle at 30, strength 1; the four seams from the square's corners rounded
//! 2, under sampled proofs as SolidCraft builds them.
//!
//! **Same solid.** The loop's start and sense only parameterise the same loft another way, so
//! the eight orders give one body. Each round's rails leave the loft's walls through their base
//! rim, where each wall meets the ruled extension the round is traced over (a crease of the
//! support). The sampled rails' rate was a difference of feet solved either side of a station,
//! which read across that crease and carried each root's error: on four of the eight orders
//! the march's last step fell a hair (`1.6e-6` along the spine) before the exit, and the
//! Hermite of that cut span hooked (the trim check: sharp, radius `1e-3` in uv against
//! `2e-3`). The rate is now the station's equations' own (`J x' = -F_t` at the feet), as the
//! pin reads its trace points' tangents at the point, and every order is Full clean.
//!
//! **Volume.** The loft has no closed form; scx and the pin agree on it (5278.116014). The
//! seams lie far apart and alike, so each round takes away the same. The design is the pin's
//! 5168.779839 to `1.27e-3` (scx 5168.781108 on every order, `2.5e-7` of it: the sampled rails
//! fit their stations to the march's tolerance, not exactly). The test holds each order to
//! the pin within twice that measured gap, and the orders to each other within the same.
//!
//! **The base rim after the seams** (row `PF6129`). The base's eight edges (the four arcs' long
//! pieces and the four seam rounds' ends) rounded `r` after the seams. A ball rolling on the
//! base keeps its centre in `z = r`, so what it takes off is an integral over the walls alone:
//! along the centres' path, in the upright plane across it, between the wall and the ball,
//! `(1 + kappa p) dp dz` at `p` out from the path. The wall there is the body's own face: beside a
//! seam round's narrow end the plane passes, below the contact, from the wall onto the round.
//! (Taking the wall's own surface run on past the side edge instead is off by `1.5e-3` at `r` 1.)
//! Worked by Gauss quadrature on the walls of the pin's seamed body, exported (16 x 32 stations a
//! span, the same to `3e-6` at 12 x 20), it is [`BASE_LOST`]; the pin's rounds take off the same to
//! `8e-7` at each (5168.247446, 5166.621108 and 5159.908923 from its 5168.779839).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::loft::{Leave, Loft, LoftEnd, Section as Profile, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::Segment;

/// Half the square's side.
const H: f64 = 10.0;
/// How far each side bows in at its middle.
const SAG: f64 = 2.0;
/// The circle's radius.
const R: f64 = 5.0;
/// The circle's height.
const TOP: f64 = 20.0;
/// The pin's design (the four seams rounded 2, any order).
const PIN_DESIGN: f64 = 5_168.779_839;
/// How far the design may lie from the pin's: twice the gap measured on every order (module
/// docs), mm^3.
const FIT: f64 = 2.5e-3;
/// The volume every order gives (module docs).
const ORDERS: f64 = 5_168.781_108;
/// The base rim's round and what it takes off the seamed loft (module docs), mm and mm^3.
const BASE_LOST: [(f64, f64); 3] = [
    (0.25, 0.532_393_756),
    (0.5, 2.158_731_309),
    (1.0, 8.870_916_448),
];
/// How far a sampled round may lie off the ball's own surface on the whole, mm: a tenth of the
/// `1e-5` its rails are traced to anywhere (the rounds here stand `2e-7` off).
const ROUND_FIT: f64 = 1e-6;

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut s, mut u) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut s, &mut u, &Stop::new()).unwrap().value
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The square of concave arcs, one per side, counter-clockwise from (-H, -H) (the -y side),
/// its loop started at side `start` and, with `cw`, run the other way (as the lab case's
/// `arcs` orders it).
fn square(start: usize, cw: bool) -> Vec<Segment> {
    let r = (H * H + SAG * SAG) / (2.0 * SAG);
    let corners = [(-H, -H), (H, -H), (H, H), (-H, H)];
    let p = |q: (f64, f64)| Point2::new(q.0, q.1);
    let mut out = Vec::new();
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let m = ((a.0 + b.0) / 2.0, (a.1 + b.1) / 2.0);
        let len = fmath::hypot(m.0, m.1);
        let (ux, uy) = (m.0 / len, m.1 / len);
        let c = Point2::new(m.0 - ux * SAG + ux * r, m.1 - uy * SAG + uy * r);
        out.push(if cw {
            Segment::arc(c, p(b), p(a), Sense::Forward)
        } else {
            Segment::arc(c, p(a), p(b), Sense::Reversed)
        });
    }
    out.rotate_left(start);
    if cw {
        out.reverse();
    }
    out
}

fn lofted(start: usize, cw: bool) -> Brep {
    let sections = [
        Profile::new(level(0.0), square(start, cw)),
        Profile::new(
            level(TOP),
            vec![Segment::circle(Point2::new(0.0, 0.0), R, Sense::Forward)],
        ),
    ];
    let leave = |deg: f64| {
        LoftEnd::Leave(Leave {
            angle: deg.to_radians(),
            strength: 1.0,
        })
    };
    let how = Loft::new().with_ends(leave(15.0), leave(30.0));
    cx_run(|cx| loft(&sections, &how, cx)).unwrap().body
}

/// The seams from the square's corners up to the circle.
fn seams(b: &Brep) -> Vec<EdgeId> {
    let corner = |p: Point3| {
        p.z.abs() < 1e-9 && (p.x.abs() - H).abs() < 1e-9 && (p.y.abs() - H).abs() < 1e-9
    };
    let top = |p: Point3| (p.z - TOP).abs() < 1e-9;
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let (a, c) = (curve.point(interval.min()), curve.point(interval.max()));
                (corner(a) && top(c)) || (corner(c) && top(a))
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The loft with the section's loop started at side `start`, run the other way with `cw`:
/// the four seams rounded 2 are Full clean (no sharp trim at the rails' exits through the
/// base rim), at the pin's design volume within the fit and at the orders' common volume
/// within half of it, so no two orders are further apart than the fit.
fn order_rounds_clean(start: usize, cw: bool) {
    let out = seamed(&lofted(start, cw));
    clean(&out);
    let v = vol(&out);
    assert!((v - PIN_DESIGN).abs() < FIT, "{v}");
    assert!((v - ORDERS).abs() < 0.5 * FIT, "{v}");
}

/// `loft` with its four seams rounded 2.
fn seamed(loft: &Brep) -> Brep {
    let s = seams(loft);
    assert_eq!(s.len(), 4);
    rounded(loft, s, 2.0)
}

/// `body` with `edges` rounded `r`.
fn rounded(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    cx_run(|cx| blend(body, &[ask], cx)).unwrap().done.body
}

/// `body` is one solid with nothing found and nothing left undecided at Full scope.
fn clean(body: &Brep) {
    let report = cx_run(|cx| scx_check::check(body, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{report:?}"
    );
}

// one test an order, so they run side by side (about 35 s each)
#[test]
fn the_loop_from_side_0_rounds_the_seams_clean() {
    order_rounds_clean(0, false);
}
#[test]
fn the_loop_from_side_1_rounds_the_seams_clean() {
    order_rounds_clean(1, false);
}
#[test]
fn the_loop_from_side_2_rounds_the_seams_clean() {
    order_rounds_clean(2, false);
}
#[test]
fn the_loop_from_side_3_rounds_the_seams_clean() {
    order_rounds_clean(3, false);
}
#[test]
fn the_reversed_loop_from_side_0_rounds_the_seams_clean() {
    order_rounds_clean(0, true);
}
#[test]
fn the_reversed_loop_from_side_1_rounds_the_seams_clean() {
    order_rounds_clean(1, true);
}
#[test]
fn the_reversed_loop_from_side_2_rounds_the_seams_clean() {
    order_rounds_clean(2, true);
}
#[test]
fn the_reversed_loop_from_side_3_rounds_the_seams_clean() {
    order_rounds_clean(3, true);
}

/// The edges of the base rim (all of each in `z = 0`).
fn base_rim(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let (l, h) = (interval.min(), interval.max());
                [l, 0.5 * (l + h), h]
                    .iter()
                    .all(|&t| curve.point(t).z.abs() < 1e-7)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Row PF6129: the seams rounded 2 and then the base rim `BASE_LOST[i]`: a face for each of
/// its eight edges, Full clean, and off comes what the ball's own integral gives (module
/// docs), within the rounds' fit over their faces (at most a half turn of `r` wide, on a rim
/// shorter than the square's 80).
fn base_rounds_clean(i: usize) {
    let (r, lost) = BASE_LOST[i];
    let body = seamed(&lofted(0, false));
    let rim = base_rim(&body);
    assert_eq!(rim.len(), 8);
    let out = rounded(&body, rim, r);
    clean(&out);
    assert_eq!(out.faces().count(), 18);
    let (took, within) = (vol(&body) - vol(&out), ROUND_FIT * PI * r * 80.0);
    assert!((took - lost).abs() < within, "{took} of {lost}, {within}");
}

#[test]
fn the_base_rim_after_the_seams_rounds_a_quarter() {
    base_rounds_clean(0);
}
#[test]
fn the_base_rim_after_the_seams_rounds_a_half() {
    base_rounds_clean(1);
}
#[test]
fn the_base_rim_after_the_seams_rounds_one() {
    base_rounds_clean(2);
}
