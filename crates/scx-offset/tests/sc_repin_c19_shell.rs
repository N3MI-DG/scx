// Written for solidcorex. Apache-2.0.
//! repin-c19 shell ports (pin 64e7045992), as geometry checks.
//!
//! #33867 (solidcraft#32439): a 40 x 40 x 20 plate with a cone boss 3 high on its top, shelled 3
//! with the plate's top open. The boss is as high as the wall is thick, so its top's inset lies
//! on the open top's plane and the boss stays solid: the cavity is the plate's alone,
//! 34 x 34 x 17. The pin cancelled the common ring of the inset and the open face's copy, so
//! whether the plate was hollowed hung on where the boss's seam lay; the seam runs along x and
//! along y here, at seven foot radii. Volume in closed form, the checker's `Solid`.
//! scx refuses all fourteen (`TopologyChanges`), so the test waits on PF5956.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::Turn;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

/// The 40 x 40 x 20 plate from (-20, -20, 0).
fn plate() -> Brep {
    let frame = Frame::new(
        Point3::new(-20.0, -20.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(
        &frame,
        [mm(40.0), mm(40.0), mm(20.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// A frustum standing on z = 20 about the z axis, radius `foot` at its foot and `top` at its
/// top `h` higher, its profile (and so its seam) in the plane of z and `seam`.
fn boss(foot: f64, top: f64, h: f64, seam: Vec3) -> Brep {
    let up = Vec3::new(0.0, 0.0, 1.0);
    // The frame's y axis is the turning axis (world z), its x axis the seam direction.
    let frame = Frame::new(Point3::new(0.0, 0.0, 20.0), seam.cross(up), seam).unwrap();
    let outer = polygon(&[[0.0, 0.0], [foot, 0.0], [top, h], [0.0, h]]);
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    scx_make::revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The face all of whose vertices lie at height `z`.
fn flat_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .all(|u| (u.start().point().z - z).abs() < 1e-9)
        })
        .unwrap()
        .id()
}

#[test]
#[ignore = "PF5956: scx shell refuses TopologyChanges where the boss top's inset lies on the open plane; the pin builds all 14"]
fn a_plate_with_a_cone_boss_as_high_as_the_wall_is_hollowed() {
    let (wall, h) = (3.0_f64, 3.0_f64);
    let mut failures = Vec::new();
    for seam in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)] {
        for foot in [3.2_f64, 3.3, 3.4, 3.5, 3.6, 3.7, 3.8] {
            let top = foot - 1.0;
            let what = format!("boss {foot} at the foot, its seam along {seam:?}");
            let b =
                with_cx(|cx| boolean(&plate(), &boss(foot, top, h, seam), BooleanOp::Union, cx))
                    .unwrap()
                    .body;
            let cone = PI * h / 3.0 * (foot * foot + foot * top + top * top);
            let united = 40.0 * 40.0 * 20.0 + cone;
            assert!(
                (vol(&b) - united).abs() <= 1e-9 * united,
                "{what}: united {}",
                vol(&b)
            );
            let open = flat_at(&b, 20.0);
            let got = match with_cx(|cx| shell(&b, &[open], mm(-wall), Join::Extend, cx)) {
                Ok(d) => d.body,
                Err(e) => {
                    failures.push(format!("{what}: {e:?}"));
                    continue;
                }
            };
            let want = united - 34.0 * 34.0 * 17.0;
            let (v, c) = (vol(&got), class(&got));
            if c != Class::Solid || (v - want).abs() > 1e-9 * want {
                failures.push(format!("{what}: {c:?}, volume {v}, not {want}"));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
