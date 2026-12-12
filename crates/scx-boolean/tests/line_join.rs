// Written for solidcorex. Apache-2.0.
//! Unions of solids touching along a line within the resolution (PF2957, Brett's Q4-A 12-11).
//!
//! A cylinder of radius 5 and height 10 standing beside a block's face, its wall `g` off the
//! face. For an overlap up to the resolution, an exact touch, or a gap strictly under it, the
//! cell between the wall and the face beside the contact line is a void thinner than the
//! resolution between two solids, which the sub-resolution ruling (a) closes: the union is one
//! manifold solid, joined along the mouth's two lines (where the surfaces part by the zone),
//! its ends closed along the cylinder's rims. Its volume is the exact union's (the block and
//! the cylinder less the lens they share) plus the closed crevice, which the result records as
//! closed with a bound on the volume. Main built two lumps sharing an edge of four fins (valid
//! only under `Contacts::Radial`); the pin builds two solids sharing nothing. A gap of exactly
//! the resolution is not closed (clause (e)): the four-fin body as before.
//!
//! Two cylinders on parallel axes touching along a line (PF2995, PF2957 slice 2) are the same:
//! side by side, or a rod lying in a block's bore against its wall, the crevice about the line
//! is closed along the mouth on the smaller cylinder.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Removal;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn frame(at: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn cylinder(at: [f64; 3], doc: Document) -> Brep {
    made::cylinder(
        &frame(at),
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &doc,
    )
    .unwrap()
    .body
}

/// The block `[-10, 0] x [-10, 10] x [-10, 20]` and a cylinder of radius 5 and height 10
/// standing beside its face `x = 0`, its wall `g` off the face.
fn cylplane(g: f64, doc: Document) -> (Brep, Brep) {
    (
        made::block(
            &frame([-10.0, -10.0, -10.0]),
            [10.0, 20.0, 30.0].map(Length::from_mm),
            &doc,
        )
        .unwrap()
        .body,
        cylinder([5.0 + g, 0.0, 0.0], doc),
    )
}

const R: f64 = 5.0;
const H: f64 = 10.0;

fn union(a: &Brep, b: &Brep) -> Brep {
    run(a, b, BooleanOp::Union)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

fn run_named(a: &Brep, b: &Brep, what: &str) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body
}

fn contract(body: &Brep, contacts: Contacts) -> Result<(), String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(body, &mut cx, contacts)
        .map(|_| ())
        .map_err(|e| format!("{e:?}"))
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-13).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The exact union's volume at gap `g`: the block and the cylinder less the lens of depth
/// `-g` they share (a circular segment over the height).
fn exact(g: f64) -> f64 {
    let o = (-g).max(0.0);
    let segment =
        R * R * scx_num::fmath::acos((R - o) / R) - (R - o) * (2.0 * R * o - o * o).sqrt();
    6000.0 + core::f64::consts::PI * R * R * H - segment * H
}

/// Overlaps up to the resolution, exact touches and gaps under it: one manifold solid, the
/// exact union's volume plus no more than the recorded closed crevice, in both orders.
#[test]
fn a_cylinder_within_the_resolution_of_a_face_joins_it_into_one_solid() {
    let doc = Document::default();
    for g in [-1e-5, -5e-6, -1e-6, -1e-9, 0.0, 1e-9, 1e-6, 5e-6, 9e-6] {
        let (a, b) = cylplane(g, doc);
        for (x, y, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
            let what = format!("g {g:e} {order}");
            let body = union(x, y);
            assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
            contract(&body, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!(body.edges().all(|e| e.fins().len() <= 2), "{what}");
            let removed = body.removed();
            assert!(!removed.is_empty(), "{what}: nothing recorded");
            assert!(
                removed.iter().all(|r| r.how == Removal::Closed),
                "{what}: {removed:?}"
            );
            let bound: f64 = removed.iter().map(|r| r.bound).sum();
            let (got, want) = (volume(&body), exact(g));
            // The crevice is closed, never opened: the volume rises by no more than the bound.
            assert!(
                got >= want - 1e-9 && got <= want + bound + 1e-9,
                "{what}: volume {got} against {want}, bound {bound}"
            );
        }
    }
}

/// A gap of exactly the resolution is not closed (clause (e)): the two solids share the
/// contact's edge of four fins, as before, at the summed volume.
#[test]
fn a_cylinder_the_resolution_off_a_face_is_not_joined() {
    let doc = Document::default();
    let (a, b) = cylplane(1e-5, doc);
    let body = union(&a, &b);
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2);
    contract(&body, Contacts::Radial).unwrap();
    assert!(body.removed().is_empty());
    let (got, want) = (volume(&body), exact(1e-5));
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}

/// The cylinder past the block's ends (over both, its foot below, its top above): the mouth's
/// lines end on the block's edges, not the cylinder's rims, and the union is one solid as
/// above, the lens shared only over the block's height.
#[test]
fn a_cylinder_overhanging_a_face_within_the_resolution_joins_it_into_one_solid() {
    let doc = Document::default();
    for (z, h) in [(-15.0, 40.0), (-15.0, 20.0), (5.0, 20.0)] {
        // the block spans z in [-10, 20]
        let shared = f64::min(z + h, 20.0) - f64::max(z, -10.0);
        for g in [-5e-6, 0.0, 5e-6] {
            let block = made::block(
                &frame([-10.0, -10.0, -10.0]),
                [10.0, 20.0, 30.0].map(Length::from_mm),
                &doc,
            )
            .unwrap()
            .body;
            let c = made::cylinder(
                &frame([5.0 + g, 0.0, z]),
                Length::from_mm(R),
                Length::from_mm(h),
                &doc,
            )
            .unwrap()
            .body;
            let what = format!("z {z} h {h} g {g:e}");
            let body = union(&block, &c);
            assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
            contract(&body, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!(body.edges().all(|e| e.fins().len() <= 2), "{what}");
            let removed = body.removed();
            assert!(!removed.is_empty(), "{what}: nothing recorded");
            assert!(
                removed.iter().all(|r| r.how == Removal::Closed),
                "{what}: {removed:?}"
            );
            let bound: f64 = removed.iter().map(|r| r.bound).sum();
            let o = (-g).max(0.0);
            let segment =
                R * R * scx_num::fmath::acos((R - o) / R) - (R - o) * (2.0 * R * o - o * o).sqrt();
            let want = 6000.0 + core::f64::consts::PI * R * R * h - segment * shared;
            let got = volume(&body);
            assert!(
                got >= want - 1e-9 && got <= want + bound + 1e-9,
                "{what}: volume {got} against {want}, bound {bound}"
            );
        }
    }
}

/// The block `[-10, 0] x [-20, 20] x [-10, 20]` and a cylinder of radius `r` standing beside
/// its face `x = 0` from `z = 0` up by `h`, its axis at `x`.
fn cylplane_r(r: f64, x: f64, h: f64, doc: Document) -> (Brep, Brep) {
    (
        made::block(
            &frame([-10.0, -20.0, -10.0]),
            [10.0, 40.0, 30.0].map(Length::from_mm),
            &doc,
        )
        .unwrap()
        .body,
        made::cylinder(
            &frame([x, 0.0, 0.0]),
            Length::from_mm(r),
            Length::from_mm(h),
            &doc,
        )
        .unwrap()
        .body,
    )
}

/// Gaps just under the resolution (linejoin-review-1): the mouth narrows as the gap nears the
/// resolution (its half-width `sqrt(2 r (res - g))`). Wider than the coincidence and the zone
/// together it builds one solid, the crevice closed, in both orders; narrower, its lines would
/// be one place with the contact, so it is no mouth and the union keeps the four-fin edge of
/// two solids as before PF2957 (valid under `Contacts::Radial`), decided from the width. So
/// at radii 0.1 to 100, and radius 100 at an exact touch, where the lines' ends stand
/// exactly the zone off the face.
#[test]
fn a_cylinder_a_hair_under_the_resolution_off_a_face_joins_it_or_keeps_its_line() {
    let doc = Document::default();
    let res = 1e-5;
    let pi = core::f64::consts::PI;
    for r in [0.1, 1.0, 5.0, 100.0] {
        let mut axes: Vec<(f64, String)> = [1e-7, 1e-8, 1e-9, 1e-10]
            .into_iter()
            .map(|s| (r + (res - s), format!("res - {s:e}")))
            .collect();
        axes.push(((r + res).next_down(), "one step under r + res".into()));
        if r == 100.0 {
            axes.push((r, "touch".into()));
        }
        for (x, label) in axes {
            let (a, b) = cylplane_r(r, x, 10.0, doc);
            let g = x - r;
            let o = (-g).max(0.0);
            let segment =
                r * r * scx_num::fmath::acos((r - o) / r) - (r - o) * (2.0 * r * o - o * o).sqrt();
            let want = 12000.0 + pi * r * r * 10.0 - segment * 10.0;
            let half = (2.0 * r * (res - g)).sqrt();
            for (p, q, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
                let what = format!("r {r} {label} {order}");
                let body = union(p, q);
                if half > 2.0 * res {
                    assert_joined(&body, want, &what);
                } else {
                    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2, "{what}");
                    contract(&body, Contacts::Radial).unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert!(body.removed().is_empty(), "{what}");
                }
            }
        }
    }
}

/// A cylinder of radius `r` on the z axis through `[x, 0]`, from `z` up by `h`.
fn rod(x: f64, r: f64, z: f64, h: f64, doc: Document) -> Brep {
    made::cylinder(
        &frame([x, 0.0, z]),
        Length::from_mm(r),
        Length::from_mm(h),
        &doc,
    )
    .unwrap()
    .body
}

/// The area two circles of radii `r1` and `r2`, centres `d` apart, share.
fn shared_area(r1: f64, r2: f64, d: f64) -> f64 {
    use scx_num::fmath::acos;
    if d >= r1 + r2 {
        return 0.0;
    }
    if d <= (r1 - r2).abs() {
        let r = r1.min(r2);
        return core::f64::consts::PI * r * r;
    }
    // Each circle's segment past the radical line, `x` from its centre.
    let segment = |r: f64, x: f64| r * r * acos(x / r) - x * ((r - x) * (r + x)).sqrt();
    let x1 = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
    segment(r1, x1) + segment(r2, d - x1)
}

/// Checks a joined union `body`: one manifold solid, every removal closed, its volume the
/// exact `want` plus no more than the recorded bound.
fn assert_joined(body: &Brep, want: f64, what: &str) {
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
    contract(body, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(body.edges().all(|e| e.fins().len() <= 2), "{what}");
    let removed = body.removed();
    assert!(!removed.is_empty(), "{what}: nothing recorded");
    assert!(
        removed.iter().all(|r| r.how == Removal::Closed),
        "{what}: {removed:?}"
    );
    let bound: f64 = removed.iter().map(|r| r.bound).sum();
    let got = volume(body);
    assert!(
        got >= want - 1e-9 * want.max(1.0) && got <= want + bound + 1e-9 * want.max(1.0),
        "{what}: volume {got} against {want}, bound {bound}"
    );
}

/// Two free cylinders side by side on parallel axes, their walls `g` apart (an overlap up to
/// the resolution, a touch, a gap under it), radii 1:1 and 1:100: the line is the sole link
/// between the two, so the union is two solids sharing its edge of four fins (D5, PF3356,
/// as PF3056; one solid, the crevice closed, on line-join-3 to 13), valid under
/// `Contacts::Radial`, in both orders. The smaller is the shorter, standing inside the
/// larger's heights, and the other way round.
#[test]
fn two_free_cylinders_side_by_side_within_the_resolution_share_their_line() {
    let doc = Document::default();
    for (r1, r2) in [(5.0, 5.0), (0.1, 10.0), (10.0, 0.1)] {
        for ((z1, h1), (z2, h2)) in [((0.0, 10.0), (-5.0, 20.0)), ((-5.0, 20.0), (0.0, 10.0))] {
            for g in [-1e-5, -5e-6, 0.0, 5e-6, 9e-6] {
                let d = r1 + r2 + g;
                let a = rod(0.0, r1, z1, h1, doc);
                let b = rod(d, r2, z2, h2, doc);
                let shared = f64::min(z1 + h1, z2 + h2) - f64::max(z1, z2);
                let pi = core::f64::consts::PI;
                let want = pi * (r1 * r1 * h1 + r2 * r2 * h2) - shared_area(r1, r2, d) * shared;
                let lens = shared_area(r1, r2, d) * shared;
                for (x, y, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
                    let what = format!("r {r1}:{r2} h {h1}:{h2} g {g:e} {order}");
                    assert_at_line(&union(x, y), want + lens, lens, &what);
                }
            }
        }
    }
}

/// Gaps just under the resolution between two free cylinders, beside each other and one
/// inside the other (linejoin-review-1, as for a cylinder on a face): whatever the mouth's
/// half-width `sqrt(2 k (res - g))`, the line is the sole link between the two, so the
/// four-fin edge of two solids stays (valid under `Contacts::Radial`; PF3356, where
/// line-join-3 to 13 closed the crevice wherever the mouth was wider than the coincidence
/// and the zone together). Radius 100 pairs also at an exact touch.
#[test]
fn two_free_cylinders_a_hair_under_the_resolution_apart_keep_their_line() {
    let doc = Document::default();
    let res = 1e-5;
    let pi = core::f64::consts::PI;
    let block = made::block(
        &frame([-10.0, -10.0, 0.0]),
        [20.0, 20.0, 20.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let bored = run(&block, &rod(0.0, 5.0, -5.0, 30.0, doc), BooleanOp::Subtract);
    for (r1, r2) in [(5.0, 5.0), (0.1, 10.0), (100.0, 100.0), (1.0, 100.0)] {
        let mut gaps: Vec<(f64, String)> = [1e-7, 1e-8, 1e-9, 1e-10]
            .into_iter()
            .map(|s| (res - s, format!("res - {s:e}")))
            .collect();
        gaps.push((
            ((r1 + r2) + res).next_down() - (r1 + r2),
            "one step under".into(),
        ));
        if r2 == 100.0 {
            gaps.push((0.0, "touch".into()));
        }
        for (g, label) in gaps {
            let d = r1 + r2 + g;
            let (a, b) = (rod(0.0, r1, 0.0, 10.0, doc), rod(d, r2, -5.0, 20.0, doc));
            let want = pi * (r1 * r1 * 10.0 + r2 * r2 * 20.0) - shared_area(r1, r2, d) * 10.0;
            for (x, y, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
                let what = format!("r {r1}:{r2} {label} {order}");
                assert_at_line(&union(x, y), want, 0.0, &what);
            }
        }
    }
    for s in [1e-7, 1e-8, 1e-9, 1e-10] {
        let g = res - s;
        let d = 3.0 - g;
        let inner = rod(d, 2.0, 5.0, 10.0, doc);
        let want = 8000.0 - pi * 25.0 * 20.0 + shared_area(5.0, 2.0, d) * 10.0;
        for (x, y, order) in [(&bored, &inner, "a b"), (&inner, &bored, "b a")] {
            let what = format!("bore res - {s:e} {order}");
            assert_at_line(&union(x, y), want, 0.0, &what);
        }
    }
}

/// Checks a union `body` of two free solids touching along a line (PF3356): two solids
/// sharing the line's edge of four fins, valid under `Contacts::Radial`, nothing removed,
/// their volumes' sum `sum` within `lens` (the sliver an overlap under the tolerance shares,
/// read as a touch).
fn assert_at_line(body: &Brep, sum: f64, lens: f64, what: &str) {
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2, "{what}");
    assert_eq!(
        body.edges().filter(|e| e.fins().len() == 4).count(),
        1,
        "{what}: edges of four fins"
    );
    contract(body, Contacts::Radial).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(body.removed().is_empty(), "{what}");
    let got = volume(body);
    assert!(
        (got - sum).abs() <= lens + 1e-9 * sum,
        "{what}: volume {got} against {sum}, lens {lens}"
    );
}

/// Acid-4 stage 4's pair: two cylinders of radius 5 at x 26 and 35.99999, both z -30 to 30,
/// overlapping by the resolution as written (1.0000000003e-5 in floats). Main refused the
/// union (`Unsupported(NonManifold)`); the line is the sole link between the two, so two
/// solids sharing its edge of four fins now (PF3356; one solid on line-join-3 to 13), in
/// both orders.
#[test]
fn acid_4_s_two_cylinders_overlapping_by_the_resolution_share_their_line() {
    let doc = Document::default();
    let (a, b) = (
        rod(26.0, 5.0, -30.0, 60.0, doc),
        rod(35.99999, 5.0, -30.0, 60.0, doc),
    );
    let sum = core::f64::consts::PI * 25.0 * 120.0;
    let lens = shared_area(5.0, 5.0, 35.99999 - 26.0) * 60.0;
    for (x, y, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
        assert_at_line(&union(x, y), sum, lens, order);
    }
}

/// A gap of exactly the resolution between two cylinders is not closed (clause (e)): two
/// solids sharing the line's edge of four fins, at the summed volume.
#[test]
fn two_cylinders_the_resolution_apart_are_not_joined() {
    let doc = Document::default();
    let (a, b) = (
        rod(0.0, 5.0, 0.0, 10.0, doc),
        rod(10.0 + 1e-5, 5.0, -5.0, 20.0, doc),
    );
    let body = union(&a, &b);
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2);
    contract(&body, Contacts::Radial).unwrap();
    assert!(body.removed().is_empty());
    let want = core::f64::consts::PI * 25.0 * 30.0;
    let got = volume(&body);
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}

/// A free rod of radius 2 lying in a block's bore of radius 5 against its wall, `g` in from it
/// (PF2995, one cylinder inside the other): the line is the sole link between the rod and the
/// block, so two solids sharing its edge of four fins (PF3356; one solid, the crevice closed,
/// on line-join-3 to 13), in both orders.
#[test]
fn a_free_rod_in_a_bore_within_the_resolution_of_its_wall_shares_its_line() {
    let doc = Document::default();
    let block = made::block(
        &frame([-10.0, -10.0, 0.0]),
        [20.0, 20.0, 20.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let bored = run(&block, &rod(0.0, 5.0, -5.0, 30.0, doc), BooleanOp::Subtract);
    let pi = core::f64::consts::PI;
    for g in [-1e-5, -5e-6, 0.0, 5e-6, 9e-6] {
        let d = 3.0 - g;
        let inner = rod(d, 2.0, 5.0, 10.0, doc);
        // The rod's part in the bore, and the block less the bore.
        let (sum, part) = (
            8000.0 - pi * 25.0 * 20.0 + pi * 4.0 * 10.0,
            shared_area(5.0, 2.0, d),
        );
        // An overlap reads as a touch: the rod's sliver past the bore's wall, at most.
        let lens = (pi * 4.0 - part) * 10.0;
        for (x, y, order) in [(&bored, &inner, "a b"), (&inner, &bored, "b a")] {
            let what = format!("g {g:e} {order}");
            assert_at_line(&union(x, y), sum, lens, &what);
        }
    }
}

/// Two touching pins r 0.07 tilted together about y by `t` (axes `(sin t, 0, cos t)`, square
/// caps at z -0.14), each joined to the block `[-2, 2]^2 x [0, 1]` through its bottom in turn
/// (linejoin review 3): the block's bottom cuts each pin in an ellipse, and the crevice
/// between the pins is closed up to that face, one solid. At 0.5 the second union was
/// `Defect(LooseSection)`: the mouth line on the first pin was clipped by its face's uv box,
/// past where it leaves the face through the ellipse.
#[test]
fn touching_pins_tilted_through_a_blocks_face_join_into_one_solid() {
    let doc = Document::default();
    let r = 0.07;
    for t in [0.2_f64, 0.3, 0.5] {
        let axis = Vec3::new(scx_num::fmath::sin(t), 0.0, scx_num::fmath::cos(t));
        let mut body = made::block(
            &frame([-2.0, -2.0, 0.0]),
            [4.0, 4.0, 1.0].map(Length::from_mm),
            &doc,
        )
        .unwrap()
        .body;
        for y in [-r, r] {
            let on =
                Frame::new(Point3::new(1.5, y, -0.14), axis, Vec3::new(0.0, 1.0, 0.0)).unwrap();
            let pin = made::cylinder(&on, Length::from_mm(r), Length::from_mm(0.3), &doc)
                .unwrap()
                .body;
            body = union(&body, &pin);
        }
        let disc = core::f64::consts::PI * r * r;
        assert_joined(
            &body,
            16.0 + 2.0 * disc * 0.14 / scx_num::fmath::cos(t),
            &format!("tilt {t}"),
        );
    }
}

/// Two touching pins r 0.07 tilted together about x by `t` (axes `(0, sin t, cos t)`, side by
/// side along y, their axes `2r / cos t` apart there so the walls touch), each joined to the
/// block `[-2, 2]^2 x [0, 1]` through its bottom in turn (linejoin review 4): the touch line
/// runs up the block's bottom's slope, and the crevice is closed up to that face, one solid.
/// From about 0.87 each pin's top cap dips below the block's bottom too, so the pin's part
/// outside the block is clipped by both caps ([`tilted_pin_below`]); the pin builds the same
/// volumes. From 0.7 to 0.86 pin 2's section of the block's face is cut at the touch vertex
/// between the mouth's feet, the two walls' curves stand 1.3 zones apart there with their
/// directions crossed, and the walk orders them by where they stand, proved a lens by the
/// opened pair (line-join-12); the block's face between the feet and the touch, and pin 2's
/// wall sliver it bounds, go with the closed crevice, their area in its removal. Mirrored
/// (-0.7 to -0.86) the two walls end on different curves (pin 1's rim, pin 2's own section of
/// the block's face), so they are no strip; pin 2's wall is read as one place with pin 1's by
/// its inside point before the seeds (line-join-13), where it was `Defect(Seeds)`.
#[test]
fn touching_pins_tilted_across_their_touch_through_a_blocks_face_join_into_one_solid() {
    let doc = Document::default();
    let r = 0.07;
    for t in [
        0.3_f64, 0.5, 0.68, 0.7, 0.76, 0.8, 0.86, 0.88, 0.9, -0.5, -0.7, -0.76, -0.8, -0.86, -0.9,
        1.0,
    ] {
        let (s, c) = (scx_num::fmath::sin(t), scx_num::fmath::cos(t));
        let axis = Vec3::new(0.0, s, c);
        let mut body = made::block(
            &frame([-2.0, -2.0, 0.0]),
            [4.0, 4.0, 1.0].map(Length::from_mm),
            &doc,
        )
        .unwrap()
        .body;
        for y in [-r / c, r / c] {
            let on =
                Frame::new(Point3::new(1.5, y, -0.14), axis, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            let pin = made::cylinder(&on, Length::from_mm(r), Length::from_mm(0.3), &doc)
                .unwrap()
                .body;
            body = run_named(&body, &pin, &format!("tilt {t}"));
        }
        assert_joined(
            &body,
            16.0 + 2.0 * tilted_pin_below(r, 0.14, 0.3, t),
            &format!("tilt {t}"),
        );
        // The closed crevice's area, roof and all, is reported.
        assert!(
            body.removed()
                .iter()
                .all(|x| x.area > 0.0 && x.area.is_finite()),
            "tilt {t}: {:?}",
            body.removed()
        );
    }
}

/// The volume below `z = 0` of a cylinder of radius `r` and length `h` whose axis leans `t`
/// from z, its bottom cap's centre at depth `depth`: over the disc, each line along the axis
/// is `(depth + v sin |t|) / cos t` long below the plane (`v` across the disc, toward the
/// lean), up to the length `h`, past which the top cap dips below the plane too.
fn tilted_pin_below(r: f64, depth: f64, h: f64, t: f64) -> f64 {
    let (s, c) = (scx_num::fmath::sin(t.abs()), scx_num::fmath::cos(t));
    let full = depth / c * core::f64::consts::PI * r * r;
    // The `v` past which a line runs the whole length `h` below the plane.
    let v = (h * c - depth) / s;
    if v >= r {
        return full;
    }
    let w = (r * r - v * v).sqrt();
    let segment = r * r * scx_num::fmath::acos(v / r) - v * w;
    let moment = 2.0 / 3.0 * w * w * w;
    full - s / c * (moment - v * segment)
}

/// A block `at` of `size`.
fn slab(at: [f64; 3], size: [f64; 3], doc: Document) -> Brep {
    made::block(&frame(at), size.map(Length::from_mm), &doc)
        .unwrap()
        .body
}

/// The unions of `bodies` in turn, left to right.
fn in_turn(bodies: &[&Brep]) -> Brep {
    let (first, rest) = bodies.split_first().unwrap();
    rest.iter()
        .fold((*first).clone(), |acc, b| run_named(&acc, b, "in turn"))
}

/// Two pins of radius 0.07 standing through a block's bottom, touching side by side (walls
/// `g` apart), united in every order (PF3407; crevice-review-1 (c)). The crevice is closed
/// whichever comes first: the pins united first share their line (two solids, D5), and the
/// block then joins the line's sides elsewhere, so that union closes it as the block-first
/// order does. Main kept the four-fin edge in every order; line-join-14 closed it only where
/// the block came before the second pin (the edge left, Full failing, after `p1 u p2`).
#[test]
fn pins_united_first_then_their_block_close_the_crevice_in_every_order() {
    let doc = Document::default();
    let r = 0.07;
    for g in [-5e-6, 0.0, 5e-6] {
        let blk = slab([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0], doc);
        let pin = |y: f64| {
            made::cylinder(
                &frame([1.5, y, -0.14]),
                Length::from_mm(r),
                Length::from_mm(0.3),
                &doc,
            )
            .unwrap()
            .body
        };
        let (p1, p2) = (pin(-r), pin(r + g));
        let want = 16.0 + core::f64::consts::PI * 2.0 * r * r * 0.14
            - shared_area(r, r, 2.0 * r + g) * 0.14;
        let pair = union(&p1, &p2);
        assert_at_line(
            &pair,
            2.0 * core::f64::consts::PI * r * r * 0.3,
            shared_area(r, r, 2.0 * r + g) * 0.3,
            &format!("g {g:e} p1 u p2"),
        );
        for (what, body) in [
            ("blk p1 p2", in_turn(&[&blk, &p1, &p2])),
            ("(p1 u p2) u blk", union(&pair, &blk)),
            ("blk u (p1 u p2)", union(&blk, &pair)),
            ("p2 p1 blk", in_turn(&[&p2, &p1, &blk])),
        ] {
            assert_joined(&body, want, &format!("g {g:e} {what}"));
        }
    }
}

/// A pin on each of two blocks set apart, the pins touching side by side: their union is two
/// solids sharing the line (D5, the line the sole link). A third block under both then joins
/// the two sides elsewhere: the union closes the crevice (one solid, Full clean), as the
/// bridge-first order does, at the same volume (PF3407; crevice-review-1 P4).
#[test]
fn a_bridge_under_two_pinned_blocks_closes_their_pins_crevice() {
    let doc = Document::default();
    let pin = |y: f64| {
        made::cylinder(
            &frame([1.5, y, 0.5]),
            Length::from_mm(0.1),
            Length::from_mm(1.5),
            &doc,
        )
        .unwrap()
        .body
    };
    let (p1, p2) = (pin(-0.1), pin(0.1));
    let b1 = slab([-2.0, -2.0, 0.0], [4.0, 1.85, 1.0], doc);
    let b2 = slab([-2.0, 0.15, 0.0], [4.0, 1.85, 1.0], doc);
    let bridge = slab([-2.0, -2.0, -0.5], [4.0, 4.0, 0.6], doc);
    let (a, b) = (in_turn(&[&b1, &p1]), in_turn(&[&b2, &p2]));
    let apart = union(&a, &b);
    assert_eq!(apart.regions().filter(|r| r.is_solid()).count(), 2, "apart");
    assert_eq!(apart.edges().filter(|e| e.fins().len() == 4).count(), 1);
    contract(&apart, Contacts::Radial).unwrap();
    let first = in_turn(&[&b1, &b2, &bridge, &p1, &p2]);
    let want = volume(&first);
    assert_joined(&first, want, "bridge first");
    for (what, body) in [
        ("then bridge", union(&apart, &bridge)),
        ("bridge u", union(&bridge, &apart)),
    ] {
        assert_joined(&body, want, what);
        let got = volume(&body);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{what}: {got} against {want}"
        );
    }
}

/// Two pins united first share their line (D5); a block that cuts the first pin only, its
/// box reaching the second's, joins nothing of the second: the line is still the sole link,
/// so two solids at the edge of four fins in both orders (PF3407: asked a part at a time, the
/// same rule decides).
#[test]
fn a_block_on_one_of_two_pins_keeps_their_line() {
    let doc = Document::default();
    let r = 0.07;
    let pin = |y: f64| {
        made::cylinder(
            &frame([1.5, y, -0.14]),
            Length::from_mm(r),
            Length::from_mm(0.3),
            &doc,
        )
        .unwrap()
        .body
    };
    let pair = union(&pin(-r), &pin(r));
    let q = slab([1.0, -0.3, -0.1], [0.44, 0.3, 0.2], doc);
    for (what, body) in [
        ("pair u q", union(&pair, &q)),
        ("q u pair", union(&q, &pair)),
    ] {
        assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2, "{what}");
        assert_eq!(
            body.edges().filter(|e| e.fins().len() == 4).count(),
            1,
            "{what}"
        );
        contract(&body, Contacts::Radial).unwrap_or_else(|e| panic!("{what}: {e}"));
    }
}
