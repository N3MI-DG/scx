// Written for solidcorex. Apache-2.0.
//! PF3609: a closed NURBS wall cut by a box across its seam, with a hole in the kept piece.
//! The cut leaves the wall's piece in two faces, one each side of the seam, and the build
//! joins them again across it, fitting the cut's edges onto the net. Where the joined face's
//! walk met the hole's loop before the outer one, the fitted loops were written hole first
//! and the result's draft did not close (`Defect(Build)`: SolidCraft's aircraft `BattHatchCut`,
//! a hatch cut from a fuselage skin across its seam). The outer loop now goes first, as the
//! exact writer already ordered it.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_testkit::bodies::made;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn run(
    a: &Brep,
    b: &Brep,
    which: BooleanOp,
    doc: Document,
) -> Result<Brep, scx_boolean::BooleanError> {
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, which, &mut cx).map(|d| d.body)
}

fn snap(x: f64, to: f64) -> f64 {
    if (x - to).abs() < 1e-6 { to } else { x }
}

/// `body` with its rod's wall (the cylinder of radius 10) rewritten as the NURBS image of
/// its surface over the face's uv box, in the same uv (as `nurbs.rs`'s `twin`), recording
/// its period round the rod (as the aircraft's skin records its own).
fn walled(body: &Brep) -> Brep {
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() > 5.0))
        .map(|f| {
            let b = f.uv_box().expect("a uv box");
            // The box is rounded out a few ulps past the turn: snap its ends to it.
            let turn = 2.0 * core::f64::consts::PI * 10.0;
            let over = Extent2d::from_bounds(
                snap(b.x_interval().min(), 0.0),
                b.y_interval().min(),
                snap(b.x_interval().max(), turn),
                b.y_interval().max(),
            )
            .expect("a box");
            let image = f
                .surface()
                .to_nurbs(&over)
                .unwrap_or_else(|e| panic!("{e:?} over {over:?} {:?}", f.surface()));
            let image = image.with_period(ParamAxis::U).expect("a closed net");
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).expect("the face").surface = s;
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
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

fn full(body: &Brep) {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
}

/// A rod of radius 10 along `z`, its seam the line through `+x`, drilled through its wall
/// by pins of radius 1.5 across the axis at the heights `at`, each centred on the seam, and
/// the rod's wall a NURBS net with a period. A box tilted by `tilt` about `y` keeps the
/// wall's piece about the seam. The common part is built Full clean, of the volume the
/// analytic rod gives for the same cut.
fn hatch(at: &[f64], top: f64, tilt: f64) {
    let doc = Document::default();
    let mut drilled = made::cylinder(
        &frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(40.0),
        &doc,
    )
    .unwrap()
    .body;
    for &z in at {
        let pin = made::cylinder(
            &frame([5.0, 0.0, z], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
            Length::from_mm(1.5),
            Length::from_mm(10.0),
            &doc,
        )
        .unwrap()
        .body;
        drilled = run(&drilled, &pin, BooleanOp::Subtract, doc).unwrap();
    }
    let (st, ct) = (fmath::sin(tilt), fmath::cos(tilt));
    let lid = made::block(
        &frame([5.0, -6.0, 10.0], [st, 0.0, ct], [ct, 0.0, -st]),
        [15.0, 12.0, top - 10.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let want = volume(&run(&drilled, &lid, BooleanOp::Intersect, doc).unwrap());
    let got = run(&walled(&drilled), &lid, BooleanOp::Intersect, doc)
        .unwrap_or_else(|e| panic!("at {at:?} top {top} tilt {tilt}: {e:?}: {e}"));
    full(&got);
    let v = volume(&got);
    assert!((v - want).abs() <= 1e-7 * want, "volume {v} want {want}");
}

#[test]
fn a_hatch_cut_across_a_nets_seam_keeps_its_hole() {
    for tilt in [0.0, 0.2] {
        hatch(&[20.0, 24.0], 30.0, tilt);
        hatch(&[20.0, 26.0], 26.0, tilt);
        hatch(&[20.0], 30.0, tilt);
    }
}
