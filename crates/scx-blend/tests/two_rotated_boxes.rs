// Written for solidcorex. Apache-2.0.
//! Two 20 mm cubes, the second turned about (-0.2811, 0.6786, 0.6786) through their centre,
//! joined, and the 20 edges between them rounded (rows PF5992, PF5999, Brett's
//! `two_rotated_boxes`).
//!
//! At the exact angle acos((sqrt2 - 1/2)/2) edges of one cube cross edges of the other at 10
//! points. At SolidCraft's rounded 62.7994 deg four of those crossings miss by 2.4e-6 mm, and the
//! turned cube's faces are off square to the fixed cube's by as little: a round between a top
//! face and a turned face then has a section of 90 degrees and 8e-6 of a degree. Its corner
//! fill's side, a circle's arc on the quarter grid of its frame, ran a sliver of 1.45e-7 mm past
//! the quarter joint: a span the curve check reads as an inner pole (`CurveShape:InnerPoles` on
//! four edges at u 0.9999998). The n-sided patch's circle side now takes the sliver into the
//! span beside it (`scx_make`'s `without_end_slivers`).
//!
//! **Reference.** The pin refuses every one of these rounds (a corner of a kind its blends do not
//! take), so the reference is scx's own at the exact angle, where the crossings are exact: 180
//! faces. Turning the cube by `d` (rad) about an axis through its centre moves every point of it
//! by at most `d` times its half diagonal `10 sqrt 3`; the body's area times that is the
//! continuity tolerance the volume is held to (a regression bound: the cube's move alone does not
//! prove the rounds' boundary moves no more).

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, Undecided};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{area, block, edge_at, mm, union, vol};

/// The turn's axis as SolidCraft's move saved it.
const AXIS: [f64; 3] = [
    -0.281_084_637_714_820_23,
    0.678_598_344_545_847,
    0.678_598_344_545_847,
];

/// acos((sqrt2 - 1/2)/2) in degrees: the angle at which the crossings are exact.
fn exact_deg() -> f64 {
    fmath::acos((2f64.sqrt() - 0.5) / 2.0).to_degrees()
}

/// `v` turned by `deg` about [`AXIS`] (Rodrigues).
fn turn(v: Vec3, deg: f64) -> Vec3 {
    let k = Vec3::new(AXIS[0], AXIS[1], AXIS[2]);
    let k = k * (1.0 / k.length());
    let t = deg.to_radians();
    let (s, c) = (fmath::sin(t), fmath::cos(t));
    v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
}

/// The join of the fixed cube and the cube turned by `deg` about (10,10,10).
fn joined(deg: f64) -> Brep {
    let centre = Vec3::new(10.0, 10.0, 10.0);
    let corner = turn(Vec3::new(-10.0, -10.0, -10.0), deg) + centre;
    let f = Frame::new(
        Point3::new(corner.x, corner.y, corner.z),
        turn(Vec3::new(0.0, 0.0, 1.0), deg),
        turn(Vec3::new(1.0, 0.0, 0.0), deg),
    )
    .unwrap();
    let turned = crate::sc::with_cx(|cx| {
        scx_make::block(&f, [mm(20.0), mm(20.0), mm(20.0)], cx)
            .unwrap()
            .body
    });
    union(&turned, &block([0.0; 3], [20.0; 3]))
}

/// The 20 inside edges' midpoints (SolidCraft's picks at 62.7994 deg).
const INSIDE: [[f64; 3]; 20] = [
    [12.928_931, 12.928_930, 20.0],
    [12.928_932, 20.0, 15.000_002],
    [20.0, 12.928_930, 15.000_002],
    [2.928_932, 17.071_070, 20.0],
    [5.857_866, 20.0, 9.999_999],
    [0.0, 14.142_138, 10.000_001],
    [2.928_934, 17.071_068, 0.0],
    [7.071_064, 7.071_069, 20.0],
    [0.0, 7.071_070, 14.999_998],
    [7.071_064, 0.0, 14.999_998],
    [17.071_064, 2.928_930, 20.0],
    [14.142_134, 0.0, 10.0],
    [20.0, 5.857_862, 10.0],
    [17.071_068, 2.928_930, 0.0],
    [12.928_935, 20.0, 5.000_001],
    [20.0, 12.928_930, 5.000_002],
    [12.928_936, 12.928_932, 0.0],
    [0.0, 7.071_068, 4.999_999],
    [7.071_068, 0.0, 4.999_998],
    [7.071_069, 7.071_069, 0.0],
];

/// The 20 inside edges of `b` rounded `r` under `proofs`.
fn round_in(b: &Brep, r: f64, proofs: Proofs) -> Result<Brep, scx_blend::InsertError> {
    let edges: Vec<_> = INSIDE.iter().map(|p| edge_at(b, *p)).collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx).map(|d| d.done.body)
}

/// The faces of the exact angle's rounded body (r 1), the reference.
const EXACT_FACES: usize = 180;

/// The rounded body at `off` degrees from the exact angle: its volume, area and face count, its
/// full check a solid with no defect, nothing undecided but face pairs whose intersection was
/// refused (`SsiRefused`, left at the exact angle too; any other kind is new), and, built under
/// Prove, nothing listed unchecked (a Sample build's sampled decisions are listed, by design).
fn rounded(off: f64, r: f64, proofs: Proofs) -> (f64, f64, usize) {
    let b = joined(exact_deg() + off);
    let x = round_in(&b, r, proofs).unwrap_or_else(|e| panic!("off {off:e}: {e}"));
    let report = crate::sc::with_cx(|cx| scx_check::check(&x, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == scx_check::Class::Solid,
        "off {off:e} r {r}: {:?}",
        report.list
    );
    for u in &report.undecided {
        assert!(
            matches!(u, Undecided::SsiRefused { .. }),
            "off {off:e} r {r}: {u:?}"
        );
    }
    if proofs == Proofs::Prove {
        assert!(
            report.unchecked.is_empty(),
            "off {off:e} r {r}: unchecked {:?}",
            report.unchecked
        );
    }
    (vol(&x), area(&x), x.faces().count())
}

/// The volume at `off` within the continuity tolerance of the exact angle's `(v0, a0)`, and
/// the reference's faces.
fn continuous(off: f64, (v0, a0): (f64, f64), (v, f): (f64, usize)) {
    let moved = 10.0 * 3f64.sqrt() * off.abs().to_radians();
    assert!(
        (v - v0).abs() <= a0 * moved,
        "off {off:e}: volume {v} against {v0} (bound {})",
        a0 * moved
    );
    assert_eq!(f, EXACT_FACES, "off {off:e}: faces");
}

/// Row `PF5992`: the 20 inside rounds at the exact angle (r 1: the reference's 180 faces) and at
/// SolidCraft's 62.7994 deg (2.96e-5 deg short of it; `ui_inside_fillet_0.5`, `_1`) at r 0.5 and
/// 1 under both proof modes build with no defect; at r 1 the same faces as the exact angle's and
/// a volume within the continuity tolerance of its.
#[test]
fn solidcraft_s_inside_rounds_at_its_rounded_angle_build_sound() {
    let (v0, a0, f0) = rounded(0.0, 1.0, Proofs::Sample);
    assert_eq!(f0, EXACT_FACES, "the exact angle's faces");
    let off = 62.7994 - exact_deg();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let _ = rounded(off, 0.5, proofs);
        let (v, _, f) = rounded(off, 1.0, proofs);
        continuous(off, (v0, a0), (v, f));
    }
}

/// Row `PF5992`: the rounds (r 1) at 1e-6 and 1e-5 deg either side of the exact angle build with
/// no defect, the reference's faces and a volume within the continuity tolerance of its.
#[test]
#[ignore = "about 80 s in a debug build (five blends and their Full checks): CI's slow tier"]
fn the_inside_rounds_near_the_exact_angle_build_sound_and_continuous() {
    let (v0, a0, _) = rounded(0.0, 1.0, Proofs::Sample);
    for off in [1e-6, -1e-6, 1e-5, -1e-5] {
        let (v, _, f) = rounded(off, 1.0, Proofs::Sample);
        continuous(off, (v0, a0), (v, f));
    }
}

/// Row `PF5999`: at 1e-4 deg either side of the exact angle the crossings miss by 8e-6 mm and the
/// join merges each pair into one vertex up to 6.9e-6 mm off the edges' lines. The setback corner
/// there took its sections' feet and its sharp edges' lines through the vertex, so a section's
/// arc left its round's cylinder by as much (refused, "a rib has no closed-form pcurve"); they now
/// stand on the edges' own lines. The rounds (r 1) build with no defect and the exact angle's
/// faces, and the two volumes are within the continuity tolerance of each other (2e-4 deg apart;
/// both are within 4.5e-7 of the exact angle's 10032.036619, the second-order move the turn
/// symmetric about the exact angle allows).
#[test]
fn the_inside_rounds_a_ten_thousandth_of_a_degree_off_build_sound() {
    let (v0, a0, f0) = rounded(1e-4, 1.0, Proofs::Sample);
    assert_eq!(f0, EXACT_FACES, "off 1e-4: faces");
    let (v, _, f) = rounded(-1e-4, 1.0, Proofs::Sample);
    continuous(2e-4, (v0, a0), (v, f));
}
