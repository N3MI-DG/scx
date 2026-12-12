// Written for solidcorex. Apache-2.0.
//! Two of the regressions SolidCraft saw between gates 753 and 764 (rows PF3377 and PF3379), as
//! scx tests of the boolean each one made. Each name follows its SolidCraft test, in a comment.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::many_single_char_names,
    clippy::too_many_arguments
)]

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Turn, revolve};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn run(a: &Brep, b: &Brep, which: BooleanOp) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, which, &mut cx).map(|d| d.body)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn is_clean(b: &Brep) {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let r = scx_check::check(b, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(r.list.is_empty(), "{:?}", r.list);
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

// ---- PF3377: ribbed ring joined into a ribbed tube -----------------------------------

/// The ring's profile (x radius, y height) turned about the Z axis, as SolidCraft's
/// `solid.revolve` of a YZ sketch does.
fn annulus(ri: f64, ro: f64, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let pts = [p(ri, z0), p(ro, z0), p(ro, z1), p(ri, z1)];
    let sides = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    // the sketch plane YZ: x is world Y (the radius), y is world Z, the normal is world X
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let mut p = scx_brep::op::PlainCx::new();
    revolve(&region, &f, Turn::Full, &mut p.cx(&doc))
        .unwrap()
        .body
}

/// One diagonal rib: local x runs along the diagonal `angle_deg` from +X, from `r0` to `r1`,
/// `thickness` across, rounded to six decimals as a typed sketch point is, from the plane `z`
/// down `depth`.
fn rib(angle_deg: f64, r0: f64, r1: f64, thickness: f64, z: f64, depth: f64) -> Brep {
    let doc = Document::default();
    let half = thickness / 2.0;
    let a = angle_deg.to_radians();
    let (c, s) = (scx_num::fmath::cos(a), scx_num::fmath::sin(a));
    let at = |x: f64, y: f64| {
        Point2::new(
            ((x * c - y * s) * 1.0e6).round() / 1.0e6,
            ((x * s + y * c) * 1.0e6).round() / 1.0e6,
        )
    };
    let pts = [at(r0, -half), at(r1, -half), at(r1, half), at(r0, half)];
    let sides = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    made::extrude(&region, &f, made::Span::new(mm(z), mm(z - depth)), &doc)
        .unwrap()
        .body
}

fn with_ribs(
    mut body: Brep,
    z: f64,
    depth: f64,
    r0: f64,
    r1: f64,
    thickness: f64,
) -> Result<Brep, BooleanError> {
    for k in 0..4 {
        let angle = 45.0 + 90.0 * f64::from(k);
        let r = rib(angle, r0, r1, thickness, z, depth);
        body = run(&body, &r, BooleanOp::Union)?;
    }
    Ok(body)
}

/// Tube (annulus 22..25, z 0 to -300) with four 3 mm diagonal ribs between radius 19.5 and
/// 22.5, from z = 0 over 80; Ring (annulus 5..19.5, from `z` to `z - 20`) with four ribs
/// `tr` thick between 16.5 and 23.5, from `z - 14` over 6; the join of the two.
fn ribbed_ring_join(z: f64, tr: f64) -> Result<Brep, BooleanError> {
    let tube = with_ribs(annulus(22.0, 25.0, 0.0, -300.0), 0.0, 80.0, 19.5, 22.5, 3.0)?;
    let ring = with_ribs(
        annulus(5.0, 19.5, z, z - 20.0),
        z - 14.0,
        6.0,
        16.5,
        23.5,
        tr,
    )?;
    run(&tube, &ring, BooleanOp::Union)
}

/// SolidCraft `unit::boolean_regression_tests::a_rounded_tube_rib_root_joins_a_ring_with_the_same_ribs`
/// (the join without the round: it failed on its first control case already, Z = -60, TR = 3)
/// and `a_tiny_rib_root_round_leaves_a_valid_tube_the_ring_joins` (Z = -40, TR = 3).
#[test]
fn a_ring_with_the_same_ribs_joins_a_ribbed_tube() {
    let mut refused = Vec::new();
    for (z, tr) in [(-60.0, 3.0), (-60.0, 3.5), (-120.0, 3.0), (-40.0, 3.0)] {
        match ribbed_ring_join(z, tr) {
            Ok(b) => {
                is_clean(&b);
                assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 1);
                let _ = volume(&b);
            }
            Err(e) => refused.push(format!("Z={z} TR={tr}: {e}")),
        }
    }
    assert!(refused.is_empty(), "{refused:?}");
}

// ---- PF3379: shaft counterbore probe -------------------------------------------------

fn cylinder_at(z: f64, r: f64, h: f64) -> Brep {
    made::cylinder(
        &frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(r),
        mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// SolidCraft `ops::round_face::tests::a_counterbore_past_a_bore_is_a_step_with_a_clear_ledge`:
/// a hub of radius 20 from z = -4 to 30, a bore of radius 5 from z = -10 (50 long), a
/// counterbore of radius 8 from z = -10 (10 long). The probes of `past_end` intersect the hub
/// with discs (here, cylinders) in the empty counterbore between z = -4 - c and -c, c = 6e-6,
/// of radius 5 - c, 5.5 + c and 5.25 + c: each is empty, and not a refusal. The probes over
/// z = 0 .. 5 beside the bore (radius 5.5, the ring 5 to 5.5) meet the hub's ledge.
#[test]
fn a_counterbore_past_a_bore_is_a_step_with_a_clear_ledge() {
    let hub = cylinder_at(-4.0, 20.0, 34.0);
    let hub = run(&hub, &cylinder_at(-10.0, 5.0, 50.0), BooleanOp::Subtract).unwrap();
    let hub = run(&hub, &cylinder_at(-10.0, 8.0, 10.0), BooleanOp::Subtract).unwrap();
    let c = 6e-6;
    let mut bad = Vec::new();
    for outer in [5.0 - c, 5.5 + c, 5.25 + c, 5.0 + 4.0 / 16.0 + c] {
        let probe = cylinder_at(-4.0 - c, outer, 4.0);
        match run(&hub, &probe, BooleanOp::Intersect) {
            Ok(b) => {
                if b.faces().count() != 0 {
                    bad.push(format!(
                        "radius {outer}: a piece of {} faces",
                        b.faces().count()
                    ));
                }
            }
            Err(e) => bad.push(format!("radius {outer}: {e}")),
        }
    }
    assert!(bad.is_empty(), "{bad:?}");
    // the ledge: a ring probe over z = 0 .. 2 meets the hub's step between radius 5 and 8
    let probe = cylinder_at(0.0, 5.5, 2.0);
    let ledge = run(&hub, &probe, BooleanOp::Intersect).unwrap();
    let want = core::f64::consts::PI * (5.5 * 5.5 - 5.0 * 5.0) * 2.0;
    assert!((volume(&ledge) - want).abs() < 1e-6 * want);
}
