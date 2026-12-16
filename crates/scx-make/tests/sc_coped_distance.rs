// Written for solidcorex. Apache-2.0.
//! SolidCraft's least distance between two frame members (row `PF4730`, from
//! `cmd::frame::tests::a_coped_t_with_a_gap_stands_off`): `H`, a round tube of diameter 40 and
//! wall 3 along x from 0 to 400, and `V`, the same tube along y from H's middle, coped to H's
//! tube grown by the gap 2 (cut by the cylinder of radius 22 about H's axis). V's whole cope
//! face lies on that cylinder, so every point of it is exactly 2 from H's outer face: the least
//! distance is 2 (derived: two coaxial cylinders of radii 22 and 20), reached along a continuum.
//! The certified search ([`scx_bodyq::faces_contact`]) cannot close its bracket on that continuum
//! (it spent 2^28 units, 437 s, ending at [1.99808, 1.9999999]); under `Proofs::Sample` the
//! distance is SolidCraft's own route, settled from mesh seeds ([`scx_bodyq::faces_nearest`]).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    missing_docs
)]

use scx_bodyq::{NearSeed, Seeds, faces_nearest};
use scx_brep::{Brep, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Proofs, Site};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::{Aim, Surface};

use crate::sc_b26::{cuboid, cut, cyl, res};

/// The mesh chord the seeds are read at (mm): a display chord.
const CHORD: f64 = 0.1;

/// A tube of radii 20 and 17 from `base` along `axis`, `len` long.
fn tube(base: [f64; 3], axis: [f64; 3], len: f64) -> Brep {
    cut(&cyl(base, axis, 20.0, len), &cyl(base, axis, 17.0, len))
}

/// H and V as the frame makes them.
fn coped_t() -> (Brep, Brep) {
    let h = tube([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], 400.0);
    let v = tube([200.0, 0.0, 0.0], [0.0, 1.0, 0.0], 100.0);
    let v = cut(&v, &cyl([150.0, 0.0, 0.0], [1.0, 0.0, 0.0], 22.0, 100.0));
    (h, v)
}

/// Each triangle corner of `body`'s display mesh with its face.
fn corners(body: &Brep) -> Vec<(FaceId, Point3)> {
    let spec = scx_tess::TessSpec::new(Length::from_mm(CHORD), res()).unwrap();
    let m = scx_tess::tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let mut out = Vec::new();
    for (t, f) in m.triangles.iter().zip(&m.face_of) {
        for &i in t {
            out.push((scx_tess::face_id(*f), m.positions[i as usize]));
        }
    }
    out
}

/// The seeds SolidCraft's adapter gives: the mesh point pairs within the nearest pair's
/// distance and the slack `2 (chord_a + chord_b)` (its `within` walk, here over triangle
/// corners).
fn seeds(a: &Brep, b: &Brep) -> Vec<NearSeed> {
    let (ca, cb) = (corners(a), corners(b));
    let d = |x: &(FaceId, Point3), y: &(FaceId, Point3)| x.1.distance(y.1);
    let least = ca
        .iter()
        .flat_map(|x| cb.iter().map(move |y| d(x, y)))
        .fold(f64::INFINITY, f64::min);
    let within = least + 4.0 * CHORD;
    let mut out = Vec::new();
    for x in &ca {
        for y in &cb {
            if d(x, y) <= within {
                out.push(NearSeed { a: *x, b: *y });
            }
        }
    }
    out
}

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// Under `Proofs::Sample` the coped T's distance is the gap, 2, to well within the test's 1e-6,
/// witnessed on V's cope (the r 22 cylinder or its rims) and H's outer tube, marked as the
/// site's sampled decision, in a small share of the certified search's budget.
#[test]
fn a_coped_t_stands_off_its_tube_by_the_gap_under_sample() {
    let (h, v) = coped_t();
    let pairs = seeds(&v, &h);
    assert!(!pairs.is_empty());
    let seeds = Seeds {
        pairs: &pairs,
        chord: [CHORD, CHORD],
    };
    let mut budget = Budget::new(1 << 28);
    let d = faces_nearest(
        &v,
        &faces(&v),
        &h,
        &faces(&h),
        &seeds,
        Aim::Width(1e-7),
        Proofs::Sample,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(
        d.mark().map(|m| m.site()),
        Some(Site::Decision(DecisionSite::SeededNearest))
    );
    let gap = d.settle_with(|_| {});
    let w = gap.witness.unwrap();
    let dist = w.a.point.distance(w.b.point);
    assert!((dist - 2.0).abs() < 1e-9, "{gap:?}");
    assert_eq!(gap.gap.lower(), 0.0);
    assert!(
        gap.gap.upper() >= dist && gap.gap.upper() - dist < 1e-12,
        "{gap:?}"
    );
    // V's point is 22 from H's axis, H's 20.
    let off_axis = |p: Point3| (p.y * p.y + p.z * p.z).sqrt();
    assert!((off_axis(w.a.point) - 22.0).abs() < 1e-9, "{w:?}");
    assert!((off_axis(w.b.point) - 20.0).abs() < 1e-9, "{w:?}");
    let Entity::Face(fh) = w.b.entity else {
        panic!("{w:?}")
    };
    assert!(
        matches!(h.face(fh).unwrap().surface(), Surface::Cylinder(c) if (c.radius().mm() - 20.0).abs() < 1e-12),
        "{w:?}"
    );
    assert!(budget.used() < 1 << 20, "{}", budget.used());
}

/// Both arms of the site agree on two blocks 3 apart across a face: the Prove arm's certified
/// bracket holds the sampled arm's witnessed distance, and only the sampled arm is marked.
#[test]
fn both_arms_of_the_seeded_nearest_agree_on_two_blocks() {
    let a = cuboid([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let b = cuboid([13.0, 2.0, 1.0], [20.0, 7.0, 6.0]);
    let pairs = seeds(&a, &b);
    let seeds = Seeds {
        pairs: &pairs,
        chord: [CHORD, CHORD],
    };
    let run = |proofs: Proofs| {
        faces_nearest(
            &a,
            &faces(&a),
            &b,
            &faces(&b),
            &seeds,
            Aim::Width(1e-9),
            proofs,
            &mut Budget::new(1 << 24),
            &Stop::new(),
        )
        .unwrap()
    };
    let (prove, sample) = (run(Proofs::Prove), run(Proofs::Sample));
    assert!(!prove.is_sampled() && sample.is_sampled());
    let (prove, sample) = (prove.settle_with(|_| {}), sample.settle_with(|_| {}));
    let w = sample.witness.unwrap();
    let d = w.a.point.distance(w.b.point);
    assert!((d - 3.0).abs() < 1e-12, "{sample:?}");
    assert!(
        prove.gap.lower() <= d + 1e-9 && d - 1e-9 <= prove.gap.upper(),
        "{prove:?}"
    );
    assert!((prove.gap.upper() - 3.0).abs() < 1e-8, "{prove:?}");
}

/// The class of SolidCraft's `cmd::shaft_spline::tests::
/// a_new_part_takes_its_own_chamfer_on_every_tooth_at_both_ends` (its clearance check between
/// the shaft and its hub, over 200 s in the certified search on the coaxial tooth tips and the
/// hub's major clearance): a rod of radius 14 in a hub's bore of radius 14.3, coaxial, both 20
/// long. Every point of the rod's side is 0.3 from the bore (derived: coaxial cylinders), a
/// continuum; under `Proofs::Sample` the seeded settle gives 0.3 at once.
#[test]
fn a_rod_in_a_coaxial_bore_stands_off_by_the_clearance_under_sample() {
    let rod = cyl([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 14.0, 20.0);
    let hub = cut(
        &cyl([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 25.0, 20.0),
        &cyl([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 14.3, 22.0),
    );
    let pairs = seeds(&rod, &hub);
    let seeds = Seeds {
        pairs: &pairs,
        chord: [CHORD, CHORD],
    };
    let mut budget = Budget::new(1 << 28);
    let d = faces_nearest(
        &rod,
        &faces(&rod),
        &hub,
        &faces(&hub),
        &seeds,
        Aim::Width(1e-7),
        Proofs::Sample,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(d.is_sampled());
    let gap = d.settle_with(|_| {});
    let w = gap.witness.unwrap();
    let dist = w.a.point.distance(w.b.point);
    assert!((dist - 0.3).abs() < 1e-9, "{gap:?}");
    assert!(budget.used() < 1 << 20, "{}", budget.used());
}
