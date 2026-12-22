// Written for solidcorex. Apache-2.0.
//! SolidCraft's `all_lateral_faces_of_a_partial_thread_offset_together` (#27927, row PF6481):
//! a thread that starts 40 up a 60 long shaft of radius 5 and runs off its far end, every
//! round and screw face moved 0.2 in together.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

const ROOT: f64 = 3.646_835_306_586_814_4;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn threaded() -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    let seam = Vec3::new(fmath::cos(0.6131), fmath::sin(0.6131), 0.0);
    let shaft = Frame::new(Point3::ORIGIN, Vec3::Z, seam).unwrap();
    let shaft = scx_make::cylinder(&shaft, mm(5.0), mm(60.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let half = 1.165_918_783_648_706;
    let c = [
        Point2::new(ROOT, -0.3125),
        Point2::new(5.125, -half),
        Point2::new(5.125, half),
        Point2::new(ROOT, 0.3125),
    ];
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // x along world y, y along world z
    let origin = Point3::new(0.0, 0.0, 40.0);
    let plane = Frame::new(origin, Vec3::X, Vec3::Y).unwrap();
    let helix = Helix {
        pitch: 2.5,
        turns: 9.0,
        law: &[],
    };
    let mut cx = PlainCx::new();
    let cutter = sweep_helix(&region, &plane, origin, Vec3::Z, &helix, &mut cx.cx(&doc))
        .unwrap()
        .body;
    boolean(
        &shaft,
        &cutter,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

#[test]
fn every_lateral_face_of_a_thread_run_off_the_shafts_end_moves_in_together() {
    let doc = Document::default();
    let b = threaded();
    let sides: Vec<FaceId> = b
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    let sound = |b: &Brep| {
        let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        (
            r.class == Class::Solid && r.is_clean(),
            format!("{:?}", r.list),
        )
    };
    let mut out = vec![format!(
        "cut: faces {} sides {} v {:.12} {:?}",
        b.faces().len(),
        sides.len(),
        vol(&b),
        sound(&b)
    )];
    for d in [-0.2, -0.05] {
        let asks: Vec<_> = sides.iter().map(|&f| (f, Length::from_mm(d))).collect();
        let made = offset_faces(&b, &asks, Join::Extend, &mut PlainCx::new().cx(&doc));
        out.push(match made {
            Ok(m) => format!(
                "{d}: v {:.12} faces {} shells {} {:?}",
                vol(&m.body),
                m.body.faces().len(),
                m.body.shells().count(),
                sound(&m.body)
            ),
            Err(e) => format!("{d}: {e:?}: {e}"),
        });
    }
    panic!("LOOK {}", out.join("\nLOOK "));
}
