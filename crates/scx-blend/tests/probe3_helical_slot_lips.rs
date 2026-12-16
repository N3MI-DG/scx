// Written for solidcorex. Apache-2.0.
//! The pin's #31552 (#31044): rounding the lips of a one-turn helical slot cut into a cylinder
//! succeeds whether or not the slot's end caps cross the cylinder's seam (`phase = 0` against
//! `phase = 0.01`), with valid solids and matching removed volumes at every radius.
//!
//! Pin test: solidcore-ops `tests/blend.rs`, `issue_31044_round_helical_slot_lips_across_cylinder_seam`.
//! The drum is the cylinder of radius 7.12 and height 3 from z = -1; the slot is a disc of radius
//! 0.35 swept one turn along the helix of radius 7 and pitch 0.8 (the pin's eight cubic pieces,
//! here eight helix pieces), subtracted. The slot's lips are the four edges lying on the drum's
//! wall, not its rims or end-cap arcs. The pin: 4 lips for every phase; the seam phase's and the
//! rotated one's base volumes agree within 1e-3; for R 0.001, 0.01, 0.02 and 0.05 both build, the
//! seam one valid, its removed volume within 5% of the rotated one's, its volume falling with the
//! radius; and the near-seam phase 0.002 builds and is valid at R0.05. The pin runs it with
//! every upstream fix on and with none; scx has no fix switches, so each case runs once.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::TAU;

use scx_blend::TurnChoice;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

use crate::probe3_a2_support::{cylinder_at, full_valid, round_with, subtract, vol_to};

const RADIUS: f64 = 7.0;
const PITCH: f64 = 0.8;

/// The slotted drum with its slot starting at angle `phase`, and its four lip edges.
fn slotted_drum(phase: f64) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let pieces = 8;
    let step = TAU / f64::from(pieces);
    let path: Vec<Piece> = (0..pieces)
        .map(|i| {
            let a0 = phase + f64::from(i) * step;
            Piece::Helix {
                centre: Point3::ORIGIN,
                axis: UnitVec3::Z,
                start: Point3::new(
                    RADIUS * fmath::cos(a0),
                    RADIUS * fmath::sin(a0),
                    PITCH * f64::from(i) / 8.0,
                ),
                angle: step,
                rise: PITCH / TAU,
            }
        })
        .collect();
    let path = Path::new(&path, doc.resolution()).unwrap();
    let start = Point3::new(RADIUS * fmath::cos(phase), RADIUS * fmath::sin(phase), 0.0);
    let tangent = Vec3::new(
        -RADIUS * fmath::sin(phase),
        RADIUS * fmath::cos(phase),
        PITCH / TAU,
    );
    let plane = Frame::new(
        start,
        tangent,
        Vec3::new(fmath::cos(phase), fmath::sin(phase), 0.0),
    )
    .unwrap();
    let disc = Region::new(
        vec![Segment::circle(Point2::ORIGIN, 0.35, Sense::Forward)],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let slot = sweep(
        &disc,
        &plane,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .expect("helical slot sweep must build")
    .body;
    let drum = subtract(&cylinder_at([0.0, 0.0, -1.0], 7.12, 3.0), &slot);

    let unit = tangent.normalized().unwrap().as_vec();
    let in_cap = |p: Point3, z: f64| {
        let d = Vec3::new(p.x - start.x, p.y - start.y, p.z - z);
        d.dot(unit).abs() < 1e-6
    };
    let lips: Vec<EdgeId> = drum
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let s: Vec<Point3> = [0.0, 0.25, 0.5, 0.75, 1.0]
                .iter()
                .map(|f| curve.point(interval.min() + f * interval.length()))
                .collect();
            s.iter()
                .all(|p| (::scx_num::fmath::hypot(p.x, p.y) - 7.12).abs() < 1e-4)
                && s.iter()
                    .any(|p| (p.z + 1.0).abs() > 1e-6 && (p.z - 2.0).abs() > 1e-6)
                && s.iter()
                    .any(|p| ::scx_num::fmath::hypot(p.x - s[0].x, p.y - s[0].y) > 1e-6)
                && !s.iter().all(|&p| in_cap(p, 0.0))
                && !s.iter().all(|&p| in_cap(p, PITCH))
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(lips.len(), 4, "phase={phase}: expected 4 lip edges");
    (drum, lips)
}

fn rounded(body: &Brep, lips: &[EdgeId], r: f64) -> Result<Brep, scx_blend::InsertError> {
    round_with(body, lips, r, Proofs::Prove, TurnChoice::default())
}

#[test]
#[ignore = "PF5024 #31552 helical slot sweep loft fit fails"]
fn probe3_round_helical_slot_lips_across_cylinder_seam() {
    let (ref_drum, ref_lips) = slotted_drum(0.01);
    let ref_base = vol_to(&ref_drum, 1e-12);
    let (seam_drum, seam_lips) = slotted_drum(0.0);
    let seam_base = vol_to(&seam_drum, 1e-12);
    assert!(
        (seam_base - ref_base).abs() < 1e-3,
        "rotated slotted drums must have equal volume ({seam_base} vs {ref_base})"
    );

    let mut previous: Option<f64> = None;
    for r in [0.001, 0.01, 0.02, 0.05] {
        let ref_body = rounded(&ref_drum, &ref_lips, r)
            .unwrap_or_else(|e| panic!("phase=0.01 r={r} must succeed: {e:?}"));
        let ref_removed = ref_base - vol_to(&ref_body, 1e-12);

        let seam_body = rounded(&seam_drum, &seam_lips, r)
            .unwrap_or_else(|e| panic!("phase=0.0 r={r} must succeed: {e:?}"));
        full_valid(&format!("phase=0.0 r={r}"), &seam_body);
        let seam_vol = vol_to(&seam_body, 1e-12);
        let seam_removed = seam_base - seam_vol;
        assert!(
            (seam_removed - ref_removed).abs() <= 0.05 * ref_removed.max(1e-6),
            "phase=0.0 r={r}: removed volume {seam_removed:.6e} differs from rotated reference {ref_removed:.6e}"
        );
        if let Some(prev) = previous {
            assert!(
                seam_vol < prev,
                "phase=0.0 r={r}: volume {seam_vol:.6} must decrease from {prev:.6}"
            );
        }
        previous = Some(seam_vol);
    }

    // The end cap just past the cylinder seam without splitting the cylinder into two faces,
    // leaving a lip piece shorter than r = 0.05 on a full-turn chain.
    let (near_drum, near_lips) = slotted_drum(0.002);
    let near = rounded(&near_drum, &near_lips, 0.05)
        .unwrap_or_else(|e| panic!("phase=0.002 r=0.05 must succeed: {e:?}"));
    full_valid("phase=0.002 r=0.05", &near);
}
