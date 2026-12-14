// Written for solidcorex. Apache-2.0.
//! Radial drills of radius 0.5 whose wall runs beside a closed face's seam: a cylinder's, a
//! ball's, a cone frustum's and both of a torus's (the meridian and the outer equator). The
//! drill's axis is `rd + d` from the seam, `d` from three zones inside it to three zones past
//! it on either side, so the wall's section crosses the seam twice a few microns apart, touches
//! it, or misses it. Each difference builds one solid, contract-clean, at the closed-form
//! volume (the operand less the drilled disc's reach past the drill's floor). At `d` one zone
//! inside (`-1e-5`) the ball (one side) and the frustum (both sides) were a draft that did not
//! close (`Defect(Build)`) before PF3467.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cone, cylinder, sphere, torus};

/// The drill's radius.
const RD: f64 = 0.5;

/// Offsets of the drill's wall past the seam, in mm: three zones (the default resolution,
/// `1e-5`) either way, with the exact touch and the zone itself.
const DS: [f64; 11] = [
    -3e-5, -1e-5, -5e-6, -1e-6, -1e-7, 0.0, 1e-7, 1e-6, 5e-6, 1e-5, 3e-5,
];

fn frame(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// The drill along `x` from `x0` to `x = 7` (past every operand), axis at `(yc, zc)`.
fn drill(x0: f64, yc: f64, zc: f64, doc: Document) -> Brep {
    cylinder(
        &frame([x0, yc, zc], Vec3::X, Vec3::Y),
        mm(RD),
        mm(7.0 - x0),
        &doc,
    )
    .unwrap()
    .body
}

/// The integral over the drill's disc (centre `(yc, zc)`) of `h`, the operand's reach in `x`
/// past the drill's floor: polar Simpson, 2000 panels each way (its error is far under the
/// test's bound for these smooth reaches).
fn disc(yc: f64, zc: f64, h: impl Fn(f64, f64) -> f64) -> f64 {
    let n = 2000;
    let w = |i: usize| match i {
        0 => 1.0,
        _ if i == n => 1.0,
        _ if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let mut s = 0.0;
    for i in 0..=n {
        let rho = RD * i as f64 / n as f64;
        for j in 0..=n {
            let (sin, cos) = fmath::sin_cos(2.0 * PI * j as f64 / n as f64);
            s += w(i) * w(j) * rho * h(yc + rho * cos, zc + rho * sin);
        }
    }
    s * (RD / n as f64 / 3.0) * (2.0 * PI / n as f64 / 3.0)
}

/// `body` less `tool` builds one solid, contract-clean, at `want` when it is given.
fn drilled(body: &Brep, tool: &Brep, want: Option<f64>, what: &str, doc: Document) {
    drilled_within(body, tool, want, 1e-8, what, doc);
}

/// `drilled` with the volume bound `tol` given.
fn drilled_within(
    body: &Brep,
    tool: &Brep,
    want: Option<f64>,
    tol: f64,
    what: &str,
    doc: Document,
) {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(body, tool, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {}", e.name()));
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
    let solids = done.body.regions().filter(|r| r.is_solid()).count();
    assert_eq!(solids, 1, "{what}: solids");
    let v = scx_mass::volume(
        &done.body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let Some(want) = want else {
        return;
    };
    // The volumes are a few hundred mm^3; the bound is far under a zone over the drill's
    // wall (about 1e-5 * 3), so a lost or doubled sliver at the seam shows.
    assert!((v - want).abs() <= tol, "{what}: {v} against {want}");
}

/// Each `d` and side of the seam at `y = 0`, the drill's axis at `y = s (rd + d)`.
fn sweep(mut each: impl FnMut(f64, f64)) {
    for d in DS {
        for s in [1.0, -1.0] {
            each(d, s);
        }
    }
}

/// A cylinder of radius 5 about `z`, its seam the line through `(5, 0)`, drilled from `x = 4`.
#[test]
fn a_drill_beside_a_cylinder_seam_builds_at_the_closed_form() {
    let doc = Document::default();
    let cyl = cylinder(
        &frame([0.0, 0.0, -3.0], Vec3::Z, Vec3::X),
        mm(5.0),
        mm(6.0),
        &doc,
    )
    .unwrap()
    .body;
    sweep(|d, s| {
        let yc = s * (RD + d);
        let want = PI * 25.0 * 6.0 - disc(yc, 0.0, |y, _| (25.0 - y * y).sqrt() - 4.0);
        let what = format!("cylinder d {d:e} side {s}");
        drilled(&cyl, &drill(4.0, yc, 0.0, doc), Some(want), &what, doc);
    });
}

/// A ball of radius 5, its seam the meridian through `x`, drilled from `x = 4` at `z = 1`.
#[test]
fn a_drill_beside_a_ball_seam_builds_at_the_closed_form() {
    let doc = Document::default();
    let ball = sphere(&frame([0.0; 3], Vec3::Z, Vec3::X), mm(5.0), &doc)
        .unwrap()
        .body;
    sweep(|d, s| {
        let yc = s * (RD + d);
        let want =
            4.0 / 3.0 * PI * 125.0 - disc(yc, 1.0, |y, z| (25.0 - y * y - z * z).sqrt() - 4.0);
        let what = format!("ball d {d:e} side {s}");
        drilled(&ball, &drill(4.0, yc, 1.0, doc), Some(want), &what, doc);
    });
}

/// A cone frustum from radius 5 at `z = -3` to 4 at `z = 3`, its seam the ruling through `x`,
/// drilled from `x = 3.5`.
#[test]
fn a_drill_beside_a_cone_seam_builds_at_the_closed_form() {
    let doc = Document::default();
    let frustum = cone(
        &frame([0.0, 0.0, -3.0], Vec3::Z, Vec3::X),
        [mm(5.0), mm(4.0)],
        mm(6.0),
        &doc,
    )
    .unwrap()
    .body;
    let r = |z: f64| 5.0 - (z + 3.0) / 6.0;
    sweep(|d, s| {
        let yc = s * (RD + d);
        let want = PI * 2.0 * (25.0 + 20.0 + 16.0)
            - disc(yc, 0.0, |y, z| (r(z) * r(z) - y * y).sqrt() - 3.5);
        let what = format!("cone d {d:e} side {s}");
        drilled(&frustum, &drill(3.5, yc, 0.0, doc), Some(want), &what, doc);
    });
}

/// A torus of major radius 4 and minor 1.5 about `z`, its seams the meridian through `x` and
/// the outer equator, drilled from `x = 4.5` (inside the tube) beside each seam: at `z = 0.6`
/// with the axis `rd + d` from the meridian, and at `y = 1.2` with it `rd + d` from the
/// equator.
#[test]
fn a_drill_beside_either_torus_seam_builds_at_the_closed_form() {
    let doc = Document::default();
    let (big, small, x0) = (4.0, 1.5, 4.5);
    let ring = torus(&frame([0.0; 3], Vec3::Z, Vec3::X), mm(big), mm(small), &doc)
        .unwrap()
        .body;
    let whole = 2.0 * PI * PI * big * small * small;
    let reach = |y: f64, z: f64| {
        let out = big + (small * small - z * z).sqrt();
        (out * out - y * y).sqrt() - x0
    };
    sweep(|d, s| {
        let off = s * (RD + d);
        for (seam, yc, zc) in [("meridian", off, 0.6), ("equator", 1.2, off)] {
            let want = whole - disc(yc, zc, reach);
            let what = format!("torus {seam} d {d:e} side {s}");
            drilled(&ring, &drill(x0, yc, zc, doc), Some(want), &what, doc);
        }
    });
}

/// The meridian crossings the wall at `y = rd + d` makes, `d` one zone to a tenth of a micron
/// inside the seam, into `y < 0`: two crossings a few thousandths apart, each a vertex of its
/// own, at the closed form as the pin builds them (PF3521: read as the seam's dip spread, the
/// two were one vertex 3.45e-3 wide and the volume high by up to 1.1e-8).
#[test]
fn a_drill_crossing_a_torus_meridian_by_under_three_zones_is_at_the_closed_form() {
    let doc = Document::default();
    let (big, small, x0) = (4.0, 1.5, 4.5);
    let ring = torus(&frame([0.0; 3], Vec3::Z, Vec3::X), mm(big), mm(small), &doc)
        .unwrap()
        .body;
    let whole = 2.0 * PI * PI * big * small * small;
    let reach = |y: f64, z: f64| {
        let out = big + (small * small - z * z).sqrt();
        (out * out - y * y).sqrt() - x0
    };
    for d in [-1e-5, -5e-6, -1e-6, -1e-7] {
        let yc = RD + d;
        let want = whole - disc(yc, 0.6, reach);
        let what = format!("torus meridian d {d:e} side 1");
        // 1e-10: the volume meets the closed form to 1e-12, and the PF3521 fault (the two
        // crossings read as one vertex, 3.45e-3 wide at -1e-5) put it high by 1.1e-8,
        // 3.9e-9 and 3.5e-10 at -1e-5, -5e-6 and -1e-6, so each of those fails on it.
        let tight = drill(x0, yc, 0.6, doc);
        drilled_within(&ring, &tight, Some(want), 1e-10, &what, doc);
    }
}

/// PF3550: at `d` one zone inside either torus seam, the seam's pieces between the wall's two
/// crossings stand off the wall by at most `|d|`, the zone plus the rounding of `0.49999`
/// (`1.000000000001e-5`). The loops writer recorded each as the upper end of a bracket a 64th
/// of the zone wide, `Measured` 1.0039e-5. Each is now the gap to the search's own resolution
/// (under `1e-5 + 1e-10`), certified on the seam's faces and the wall
/// (`Claim::CurveOnSurfaces`), and no edge of the body is recorded `Measured`.
#[test]
fn a_torus_seam_piece_across_a_drills_dip_records_its_gap_to_the_search_resolution() {
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    let (big, small, x0) = (4.0, 1.5, 4.5);
    let ring = torus(&frame([0.0; 3], Vec3::Z, Vec3::X), mm(big), mm(small), &doc)
        .unwrap()
        .body;
    for s in [1.0, -1.0] {
        let off = s * (RD - 1e-5);
        for (seam, yc, zc) in [("meridian", off, 0.6), ("equator", 1.2, off)] {
            let what = format!("torus {seam} side {s}");
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(&ring, &drill(x0, yc, zc, doc), BooleanOp::Subtract, &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {}", e.name()));
            let mut seams = 0;
            for e in done.body.edges() {
                let Some(r) = e.accuracy() else {
                    continue;
                };
                let acc = r.acc.length().mm();
                assert!(
                    !matches!(r.basis, Basis::Measured),
                    "{what}: {:?} {r:?}",
                    e.id()
                );
                if acc < 0.5 * zone {
                    continue;
                }
                assert!(acc < zone + 1e-10, "{what}: {:?} {acc:e}", e.id());
                let Basis::Certified(c) = r.basis else {
                    panic!("{what}: {:?} {r:?}", e.id());
                };
                assert_eq!(c.claim, Claim::CurveOnSurfaces, "{what}");
                seams += 1;
            }
            assert_eq!(seams, 2, "{what}: the two seam pieces");
        }
    }
}
