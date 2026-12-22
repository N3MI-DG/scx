// Written for solidcorex. Apache-2.0.
//! SolidCraft's `all_lateral_faces_of_a_partial_thread_offset_together` (#27927, row PF6481):
//! a thread that starts 40 up a 60 long shaft of radius 5 and runs off its far end, every
//! round and screw face moved 0.2 in together.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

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

/// The groove's flank `z = SLOPE r + FOOT + LEAD t` about its middle, `t` the turn in radians.
const SLOPE: f64 = 0.577_350_269_189_625_8;
const LEAD: f64 = 1.25 / PI;

/// The volume of the shaft with every round and screw face moved `d` in. A flank moved along its
/// normal is the flank of a groove again: its point at `r` goes `d SLOPE r / n` toward the axis,
/// `d LEAD / n` round it and `d r / n` along it, `n` the root of
/// `r^2 (1 + SLOPE^2) + LEAD^2`, and the turn is a rise of `LEAD` each radian. The groove's
/// section is symmetric about z = 40, so to the shaft's end at 60 each radius turns 8 rounds of
/// its width on the average, from the radius of its floor, `ROOT - d`, to the shaft's, `5 - d`.
fn moved_in(d: f64) -> f64 {
    let foot = 0.3125 - SLOPE * ROOT;
    // where the flank's point at `r` goes: its radius and half the groove's width there
    let goes = |r: f64| {
        let n = f64::sqrt(r * r * (1.0 + SLOPE * SLOPE) + LEAD * LEAD);
        let (x, y) = (r - d * SLOPE * r / n, -d * LEAD / n);
        let half = SLOPE * r + foot + d * r / n - LEAD * fmath::atan2(y, x);
        (fmath::hypot(x, y), half)
    };
    let half = |at: f64| {
        let (mut lo, mut hi) = (at - 1.0, at + 1.0);
        for _ in 0..80 {
            let m = 0.5 * (lo + hi);
            if goes(m).0 < at { lo = m } else { hi = m }
        }
        goes(lo).1
    };
    let (floor, round, n) = (ROOT - d, 5.0 - d, 400);
    let h = (round - floor) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let r = floor + h * f64::from(i);
            let w = if i == 0 || i == n {
                1.0
            } else {
                f64::from(2 + 2 * (i % 2))
            };
            w * r * 2.0 * half(r)
        })
        .sum();
    PI * round * round * 60.0 - 16.0 * PI * sum * h / 3.0
}

#[test]
fn every_lateral_face_of_a_thread_run_off_the_shafts_end_moves_in_together() {
    let doc = Document::default();
    let sound = |b: &Brep, d: f64| {
        let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(r.class == Class::Solid && r.is_clean(), "{d}: {r:?}");
        let (got, want) = (vol(b), moved_in(d));
        assert!((got - want).abs() <= 1e-6 * want, "{d}: {got} vs {want}");
    };
    let b = threaded();
    sound(&b, 0.0);
    let sides: Vec<FaceId> = b
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    for d in [0.05, 0.2] {
        let asks: Vec<_> = sides.iter().map(|&f| (f, Length::from_mm(-d))).collect();
        let m = offset_faces(&b, &asks, Join::Extend, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{d}: {e:?}: {e}"))
            .body;
        sound(&m, d);
        assert_eq!(m.shells().count(), b.shells().count(), "{d}");
        assert_eq!(m.faces().len(), b.faces().len(), "{d}");
    }
}
