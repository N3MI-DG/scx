// Written for solidcorex. Apache-2.0.
//! The pin's #33546 (`a_wedge_a_hair_steep_is_cut_or_empty_never_refused`): the cube
//! (-5,-5,-10)-(5,5,0) less the half-space below the plane z = s·y (a block turned atan(s)
//! about the x axis). What is left is the wedge under the half of the top where y < 0, of
//! volume 10 · 5 · 5s / 2 = 125 s, 5s thick at its end. The top lies within the reach of the
//! plane over its whole face at these slopes. A strip is a coincident pair only between an
//! edge of each face; a face lying in the other plane by itself keeps the crossing, where the
//! cube's sides meet the plane in curves that end on it (`strip_crossing`). Up to 2e-6 the
//! wedge is no thicker than a zone: the top and the plane are one place, and the wedge is
//! gone with a warning, the result empty as the pin returns it (at 2e-6 the wedge is the
//! zone thick at its end, its faces within the coincidence reach: PF4881). Past it it is
//! built and never refused.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, ContractError};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

/// The block on `frame` with edges `size`.
fn blk(frame: &Frame, size: [f64; 3]) -> Brep {
    block(frame, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_wedge_a_hair_steep_is_cut_or_empty_never_refused() {
    let mut failed = Vec::new();
    // The pin's slopes, and the edges of the zone either side of 2e-6 (PF4881's sweep).
    for s in [
        1e-6_f64,
        1.999e-6,
        2e-6,
        2.0000001e-6,
        2.001e-6,
        3e-6,
        4e-6,
        6e-6,
        1e-5,
        1e-4,
        1e-3,
    ] {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let cube = blk(
            &Frame::new(Point3::new(-5.0, -5.0, -10.0), up, x).unwrap(),
            [10.0; 3],
        );
        // The block (-20,-20,-30) + (40,40,30) turned atan(s) about x: its axes x, y = (0, c, s')
        // and z = (0, -s', c), its corner the turned (-20,-20,-30), so its top is z = s·y.
        let t = fmath::atan(s);
        let (sn, cs) = (fmath::sin(t), fmath::cos(t));
        let z = Vec3::new(0.0, -sn, cs);
        let corner = Point3::new(-20.0, -20.0 * cs + 30.0 * sn, -20.0 * sn - 30.0 * cs);
        let below = blk(&Frame::new(corner, z, x).unwrap(), [40.0, 40.0, 30.0]);
        let wedge = 125.0 * s;
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = match boolean(&cube, &below, BooleanOp::Subtract, &mut cx) {
            Ok(done) => done,
            Err(e) => {
                failed.push(format!("slope {s:e}: refused {e:?}"));
                continue;
            }
        };
        let body = done.body;
        // Up to 2e-6 the wedge is gone, the result empty and the removal warned, as the pin
        // returns it empty (Brett 12-12: thinner than the resolution is gone, never refused).
        if s <= 2e-6 {
            let warned = done.report.warnings.iter().any(|w| {
                w.kind
                    == WarningKind::FeatureRemoved {
                        how: Removal::Opened,
                    }
            });
            if body.faces().len() != 0 || !warned {
                failed.push(format!(
                    "slope {s:e}: {} faces, removal warned {warned}, against empty and warned",
                    body.faces().len()
                ));
            }
            continue;
        }
        if body.faces().len() == 0 {
            failed.push(format!("slope {s:e}: the wedge {wedge:e} came back empty"));
            continue;
        }
        match scx_check::contract(&body, &mut cx, Contacts::Radial) {
            Ok(_) | Err(ContractError::Mass(_)) => {}
            Err(e) => failed.push(format!("slope {s:e}: {e:?}")),
        }
        let v = volume(&body);
        if (v - wedge).abs() > 1e-6 * wedge {
            failed.push(format!("slope {s:e}: {v:e} against {wedge:e}"));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
