// Written for solidcorex. Apache-2.0.
//! Row `PF3868` (SolidCraft's PF3866 design, the geometric cause only): a disc of radius
//! 29.786 and height 10 with a 54.8 x 45.6 pocket cut 4 deep from its top, the pocket wider
//! than the disc at its corners, its floor's eight edges rounded 0.5 in one call. Where a
//! pocket wall leaves the disc, the wall's concave round runs into the disc rim's convex one:
//! eight 3x2 Mixed corners, each a Coons patch made tangent to its sides by the pin's WR-547
//! ([`scx_blend`]'s `mixed::tangent_sides`), refined to at most 64 spans each way.
//!
//! The refinement inserts each new knot once, as the pin's `refine_to_spans`: a corner of
//! degree 10 x 5 from four pieces each way (a 41 x 21 net) is at most a
//! `(41 + 63) x (21 + 63)` net. Split into Bezier pieces instead it was 641 x 321 (1.3 million
//! points over the eight, a 43 MB record). The body stays Full clean, its volume the pin's
//! (18492.343250507, the pin's own probe) to within the corners' sampled fit.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The pin's volume of the rounded body (its probe on the same inputs).
const PIN_VOLUME: f64 = 18_492.343_250_507;

/// How far a corner patch's side may lie from the exact rational side it approximates: half
/// the blend's approximation tolerance (the default resolution's `approx()`, `5e-6` mm), the
/// pin's `approx_tol / 2` (row `PF5127`).
const SIDE_FIT: f64 = 2.5e-6;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

/// The disc with the pocket cut from its top.
fn pocketed() -> Brep {
    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let disc = made::cylinder(&frame, mm(29.786), mm(10.0), &doc)
        .unwrap()
        .body;
    let at = Frame::new(Point3::new(-27.4, -22.8, 6.0), Vec3::Z, Vec3::X).unwrap();
    let pocket = made::block(&at, [mm(54.8), mm(45.6), mm(10.0)], &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&disc, &pocket, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The edges of the pocket's floor: the face whose vertices all lie at `z = 6`.
fn floor_edges(b: &Brep) -> Vec<EdgeId> {
    let mut out = Vec::new();
    for f in b.faces() {
        let pts: Vec<Point3> = f
            .uses()
            .flat_map(|u| u.edge().ends().map(|v| b.vertex(v).unwrap().point()))
            .collect();
        if !pts.is_empty() && pts.iter().all(|p| (p.z - 6.0).abs() < 1e-9) {
            out.extend(f.uses().map(|u| u.edge().id()));
        }
    }
    out.sort();
    out.dedup();
    out
}

/// The body with the pocket floor's eight edges rounded 0.5 in one call.
fn rounded() -> Brep {
    let body = pocketed();
    let edges = floor_edges(&body);
    assert_eq!(edges.len(), 8);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(0.5)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body
}

#[test]
fn pocket_floor_corners_are_refined_one_knot_at_a_time() {
    let out = rounded();
    let mut corners = 0;
    for f in out.faces() {
        let Surface::Nurbs(n) = f.surface() else {
            continue;
        };
        // the fill's Bezier pieces each way (their breaks held the degree times: the sides'
        // breaks, the side approximations' knots among them, row PF5127), then at most 63 new
        // knots each way, each inserted once: one row per new knot, not one per degree
        for (axis, count) in [
            (ParamAxis::U, n.points().nrows()),
            (ParamAxis::V, n.points().ncols()),
        ] {
            let d = n.degree(axis);
            let k = n.knots(axis);
            let (lo, hi) = (k[d], k[k.len() - 1 - d]);
            let (mut breaks, mut new) = (0, 0);
            let mut i = d + 1;
            while k[i] < hi {
                let m = k[i..].iter().take_while(|&&x| x == k[i]).count();
                assert!(
                    k[i] > lo && (m == d || m == 1),
                    "a knot {} held {m} times",
                    k[i]
                );
                if m == d {
                    breaks += 1;
                } else {
                    new += 1;
                }
                i += m;
            }
            assert!(new <= 63, "{new} new knots");
            assert_eq!(
                count,
                d * (breaks + 1) + 1 + new,
                "a degree {d} side of {} pieces and {new} new knots",
                breaks + 1
            );
        }
        corners += 1;
    }
    assert_eq!(corners, 8);
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let v = volume(
        &out,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (v - PIN_VOLUME).abs() <= 1e-7 * PIN_VOLUME,
        "volume {v}, the pin's {PIN_VOLUME}"
    );
}

/// Row `PF5127`: each corner's side on the wall's concave round (`u = 0`, from the floor
/// rails' crossing to the wall rail's end on `Eu`) is the pin's cross-section rib, the image of
/// the straight line between its ends' parameters on the round: on the round's cylinder
/// (radius 0.5 about the wall's foot line, 0.5 in from the wall and 0.5 above the floor), its
/// coordinate along the axis linear in the side's parameter. Before, a rational section's
/// control points were carried along the axis, which bows the rib up to 3e-3 mm off the pin's
/// and turned the patch's normal 0.97 rad within `2^-8` of the side. The pin's own rib point
/// at `t = 0.25` (its corner at `x = 27.4`, `y > 0`, from its probe on the same inputs)
/// checks the closed form. The patch's side is a cubic approximation of the rib, as the pin's
/// (`approximate_rational_curve`; certified here, row `PF5127`): within [`SIDE_FIT`] of it at
/// each parameter, so the rib's checks hold to that, not to rounding.
#[test]
fn pocket_floor_corner_ribs_are_the_line_on_the_wall_round() {
    let out = rounded();
    let pin_quarter = Point3::new(
        27.084_047_354_780_94,
        11.604_064_930_943_027,
        6.035_105_849_468_785,
    );
    let mut corners = 0;
    let mut met_pin = false;
    for f in out.faces() {
        let Surface::Nurbs(n) = f.surface() else {
            continue;
        };
        let at = |v: f64| {
            let p = n.point([0.0, v], [Approach::Above; 2]).unwrap();
            Point3::new(p[0], p[1], p[2])
        };
        let (a, b) = (at(0.0), at(1.0));
        // the wall is the plane |x| = 27.4 or |y| = 22.8 the rib's far end lies on; the round's
        // axis runs along the wall at 0.5 from it and 0.5 above the floor
        let along_y = (b.x.abs() - 27.4).abs() < 1e-9;
        if !along_y {
            assert!(
                (b.y.abs() - 22.8).abs() < 1e-9,
                "a rib ending off the walls at {b:?}"
            );
        }
        // (along the axis, across it in plan)
        let split = |p: Point3| if along_y { (p.y, p.x) } else { (p.x, p.y) };
        let foot = (split(b).1.abs() - 0.5).copysign(split(b).1);
        for k in 0..=16 {
            let t = f64::from(k) / 16.0;
            let p = at(t);
            let (along, across) = split(p);
            let r = scx_num::fmath::hypot(across - foot, p.z - 6.5);
            assert!(
                (r - 0.5).abs() <= SIDE_FIT,
                "rib off the round by {} at t {t}",
                r - 0.5
            );
            let want = split(a).0 + t * (split(b).0 - split(a).0);
            assert!(
                (along - want).abs() <= SIDE_FIT,
                "rib's axis coordinate {along} at t {t}, the line's {want}"
            );
        }
        if b.x > 0.0 && b.y > 0.0 && along_y {
            let d = at(0.25).distance(pin_quarter);
            assert!(d <= SIDE_FIT, "the rib is {d} from the pin's at t 0.25");
            met_pin = true;
        }
        corners += 1;
    }
    assert_eq!(corners, 8);
    assert!(met_pin);
}
