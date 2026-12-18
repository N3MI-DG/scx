// Written for solidcorex. Apache-2.0.
//! `hex_nut`'s corner rounds (row `PF5535`, a SolidCraft user design in plain values): a cylinder
//! r10 h20 cut to a nut by the centred box 18 x 18 x 20, a torus 10/5 at the origin and a cone
//! r16 -> 0 over h40, the torus face's 10 edges rounded r1, then the edges at the box corners
//! rounded r0.8.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    with_proofs(Proofs::Prove, f)
}

fn with_proofs<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (mut settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    settings.proofs = proofs;
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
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

/// The edge passing nearest `q` (sampled along each edge), within 1e-3.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let (lo, hi) = (interval.min(), interval.max());
            let at = |t: f64| (curve.point(t) - q).length();
            let n = 400;
            let w = (hi - lo) / f64::from(n);
            let i = (0..=n)
                .min_by(|&a, &b| at(lo + w * f64::from(a)).total_cmp(&at(lo + w * f64::from(b))))
                .unwrap();
            // refine the nearest sample by thirds over its two neighbouring spans
            let (mut a, mut b) = (
                (lo + w * (f64::from(i) - 1.0)).max(lo),
                (lo + w * (f64::from(i) + 1.0)).min(hi),
            );
            for _ in 0..100 {
                let (m1, m2) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
                if at(m1) < at(m2) {
                    b = m2;
                } else {
                    a = m1;
                }
            }
            let d = at(0.5 * (a + b));
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-3, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

fn round(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Blended, InsertError> {
    round_in(Proofs::Prove, body, edges, r)
}

fn round_in(
    proofs: Proofs,
    body: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
) -> Result<Blended, InsertError> {
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    with_proofs(proofs, |cx| blend(body, &asks, cx))
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The nut before its rounds.
fn nut() -> Brep {
    let doc = Document::default();
    let cyl = made::cylinder(&Frame::WORLD, mm(10.0), mm(20.0), &doc)
        .unwrap()
        .body;
    let at = Frame::new(Point3::new(-9.0, -9.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let block = made::block(&at, [mm(18.0), mm(18.0), mm(20.0)], &doc)
        .unwrap()
        .body;
    let torus = made::torus(&Frame::WORLD, mm(10.0), mm(5.0), &doc)
        .unwrap()
        .body;
    let cone = made::cone(&Frame::WORLD, [mm(16.0), mm(0.0)], mm(40.0), &doc)
        .unwrap()
        .body;
    let b = op(&cyl, &block, BooleanOp::Intersect);
    let b = op(&b, &torus, BooleanOp::Subtract);
    op(&b, &cone, BooleanOp::Intersect)
}

/// Fillet2's picks: the torus face's 10 edges.
const TORUS_EDGES: [[f64; 3]; 10] = [
    [7.071067811865475, -7.071067811865479, 5.0],
    [0.0, -9.0, 4.898979488534405],
    [-7.071067811865483, -7.071067811865482, 5.0],
    [9.0, 2.1795544386879375, 4.944960561820545],
    [9.0, -2.179554438687933, 4.944960561820544],
    [8.61762114015044, 5.0731258494967655, 5.0],
    [6.475474613018828, 7.620251212141809, 5.0],
    [0.0, 9.0, 4.898979488534405],
    [-7.0710678118654835, 7.071067811865479, 5.0],
    [-9.0, 0.0, 4.898979488534405],
];

/// Fillet1's picks: at each of the 8 corners, the vertical edge, its edge with the torus round
/// and the seam between the two rounds.
const CORNER_EDGES: [[f64; 3]; 24] = [
    [-4.358898943540653, -9.0, 10.466844771086194],
    [-4.359058614632039, -8.99992266426371, 5.924884662635489],
    [-4.327551234886362, -8.748756028541885, 5.266993478485644],
    [-9.0, -4.358898943540658, 10.466844771086196],
    [-8.999922664263668, -4.359058614631997, 5.9248846626360026],
    [-8.748756016184599, -4.327551271888716, 5.266993484599929],
    [4.358898943540667, -9.0, 10.466844771086196],
    [4.359058614631993, -8.999922664263668, 5.924884662636002],
    [4.3275512718887255, -8.748756016184592, 5.26699348459993],
    [9.0, -4.358898943540674, 10.466844771086196],
    [8.999922664263668, -4.359058614631997, 5.924884662636002],
    [8.748756016184593, -4.327551271888713, 5.266993484599925],
    [9.0, 4.358898943540677, 10.46684477108619],
    [8.999922664263726, 4.35905861463181, 5.92488466263625],
    [8.748756026394929, 4.327551234332245, 5.266993479620247],
    [4.358898943540681, 9.0, 10.46684477108619],
    [4.359058614631977, 8.999922664263735, 5.924884662635739],
    [4.3275512345923115, 8.748756027402784, 5.266993479087418],
    [-4.358898943540668, 9.0, 10.46684477108619],
    [-4.359058614631909, 8.999922664263671, 5.92488466263625],
    [-4.327551271888609, 8.748756016184753, 5.266993484600097],
    [-9.0, 4.358898943540668, 10.466844771086194],
    [-8.999922664263735, 4.359058614631968, 5.9248846626357405],
    [-8.748756028542058, 4.327551234886264, 5.266993478485833],
];

fn rounded_nut() -> Brep {
    let b = nut();
    let edges = TORUS_EDGES.iter().map(|&q| edge_at(&b, q)).collect();
    round(&b, edges, 1.0).unwrap().done.body
}

/// Fillet2 (r1 on the torus face's 10 edges) builds as the pin's does: V 4750.822541812 on
/// the pin probe (23 faces there, 21 here: scx keeps the split cylinder side whole).
const FILLET2_PIN: f64 = 4_750.822_541_812;

/// Fillet1 (r0.8 on the 24 corner edges) on the pin probe: 47 faces, V 4750.612388017.
/// A cross-check only: the truth is owed (row PF5535's hand-back; the vertical stretch of each
/// corner round removes the closed-form section 0.002720836 per unit length).
const FILLET1_PIN: f64 = 4_750.612_388_017;

#[test]
fn the_torus_edges_round_as_on_the_pin() {
    let b = rounded_nut();
    assert!((vol(&b) - FILLET2_PIN).abs() < 1e-6, "{}", vol(&b));
}

/// Row PF5535 (open): the corner rounds are refused. Under Prove the certified march along
/// the seam between the two r1 rounds stalls (`trace_stalled`) and, at the +x +y corner, the
/// spine's knot on the short cylinder/round edge kinks (`trace_rail`); under Sample the
/// roll-on piece at the join of that seam and the short edge is not built (`trace_roll_on`:
/// the seam's station planes fold about the rolled ball's path there).
#[test]
#[ignore = "scx gap PF5535: hex_nut's corner rounds are refused (trace_stalled / trace_rail under Prove, trace_roll_on under Sample)"]
fn the_corner_rounds_build_as_on_the_pin() {
    let b = rounded_nut();
    let edges: Vec<EdgeId> = CORNER_EDGES.iter().map(|&q| edge_at(&b, q)).collect();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = round_in(proofs, &b, edges.clone(), 0.8)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
            .done
            .body;
        let v = vol(&done);
        assert!((v - FILLET1_PIN).abs() < 1e-6, "{proofs:?}: {v}");
    }
}
