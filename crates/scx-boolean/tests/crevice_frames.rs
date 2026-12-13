// Written for solidcorex. Apache-2.0.
//! Crevices closed in turned frames (PF3528, PF3538): placements off the axes, where a
//! closed crevice's mouth line ends the zone off a face's boundary edge only to the rounding
//! of the turned frames.
//!
//! A union that closes a plane-cylinder crevice cuts the plane face's boundary edges at the
//! mouth line's end, which stands the zone off them by construction, and their pcurves run
//! to it: each piece records that distance plus rounding (PF3538). Main recorded nothing
//! there and refused the turned placements at build finish (`PcurveOffEdge`, gap
//! 1.0000000000563e-5 against the edge's 1e-5). An operand taken apart at its lines merges
//! the plane's faces split by a plane-cylinder line as well as a cylinder's (PF3528).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean, boolean_all};
use scx_brep::op::Removal;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

/// A general rotation (by 0.7 about the axis (1, 2, 3)) and an origin.
struct Turned {
    m: [[f64; 3]; 3],
    o: [f64; 3],
}

impl Turned {
    fn new(o: [f64; 3]) -> Self {
        let n = 14.0_f64.sqrt();
        let k = [1.0 / n, 2.0 / n, 3.0 / n];
        let (c, s) = (scx_num::fmath::cos(0.7), scx_num::fmath::sin(0.7));
        let x = [[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]];
        let mut m = [[0.0; 3]; 3];
        for (i, row) in m.iter_mut().enumerate() {
            for (j, v) in row.iter_mut().enumerate() {
                *v = if i == j { c } else { 0.0 } + (1.0 - c) * k[i] * k[j] + s * x[i][j];
            }
        }
        Self { m, o }
    }

    /// The axis frame: no turn, at the origin.
    const fn axis() -> Self {
        Self {
            m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            o: [0.0; 3],
        }
    }

    fn turn(&self, v: [f64; 3]) -> [f64; 3] {
        self.m
            .map(|row| row[0] * v[0] + row[1] * v[1] + row[2] * v[2])
    }

    fn frame(&self, at: [f64; 3]) -> Frame {
        let p = self.turn(at);
        let z = self.turn([0.0, 0.0, 1.0]);
        let x = self.turn([1.0, 0.0, 0.0]);
        Frame::new(
            Point3::new(self.o[0] + p[0], self.o[1] + p[1], self.o[2] + p[2]),
            Vec3::new(z[0], z[1], z[2]),
            Vec3::new(x[0], x[1], x[2]),
        )
        .unwrap()
    }

    fn cylinder(&self, at: [f64; 3], r: f64, h: f64) -> Brep {
        let doc = Document::default();
        made::cylinder(
            &self.frame(at),
            Length::from_mm(r),
            Length::from_mm(h),
            &doc,
        )
        .unwrap()
        .body
    }

    fn block(&self, at: [f64; 3], size: [f64; 3]) -> Brep {
        let doc = Document::default();
        made::block(&self.frame(at), size.map(Length::from_mm), &doc)
            .unwrap()
            .body
    }
}

/// The turned frames: near the origin, and far from it (1e5 mm off on every axis).
fn turned() -> [(&'static str, Turned); 2] {
    [
        ("near", Turned::new([-11.0, 4.0, 23.0])),
        ("far", Turned::new([1e5, -1e5, 1e5])),
    ]
}

fn union(a: &Brep, b: &Brep, what: &str) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body
}

fn in_turn(bodies: &[&Brep], what: &str) -> Brep {
    let (first, rest) = bodies.split_first().unwrap();
    rest.iter()
        .fold((*first).clone(), |acc, b| union(&acc, b, what))
}

fn solids(body: &Brep) -> usize {
    body.regions().filter(|r| r.is_solid()).count()
}

fn contract(body: &Brep, contacts: Contacts) -> Result<(), String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(body, &mut cx, contacts)
        .map(|_| ())
        .map_err(|e| format!("{e:?}"))
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-13).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Checks a joined union `body`: one manifold solid, Full clean, every removal closed, its
/// volume the exact `want` plus no more than the recorded bound (`want` `None`: unchecked).
fn assert_joined(body: &Brep, want: Option<f64>, what: &str) {
    assert_eq!(solids(body), 1, "{what}");
    contract(body, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(body.edges().all(|e| e.fins().len() <= 2), "{what}");
    let removed = body.removed();
    assert!(!removed.is_empty(), "{what}: nothing recorded");
    assert!(
        removed.iter().all(|r| r.how == Removal::Closed),
        "{what}: {removed:?}"
    );
    let Some(want) = want else { return };
    let bound: f64 = removed.iter().map(|r| r.bound).sum();
    let got = volume(body);
    let slack = 1e-9 * want.max(1.0);
    assert!(
        got >= want - slack && got <= want + bound + slack,
        "{what}: volume {got} against {want}, bound {bound}"
    );
}

/// A pin of radius 0.07 standing through a block's bottom, a small block `q` 5e-6 beside
/// it, and a second pin touching the first, in turned frames (PF3538). The block closes
/// both crevices in every order. Main refused `blk, p1, q, p2` in turn there
/// (`PcurveOffEdge`); the pin and `q` united first share their line (two solids, D5), and
/// the block then closes it, as in turn.
#[test]
fn a_pin_beside_a_block_closes_its_crevice_in_turned_frames() {
    let r = 0.07;
    let want = 16.0 + 0.14 * (0.1 * 0.1 + 2.0 * core::f64::consts::PI * r * r);
    for (name, t) in turned() {
        let blk = t.block([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]);
        let p1 = t.cylinder([1.5, -r, -0.14], r, 0.3);
        let q = t.block([1.5 + r + 5e-6, -r - 0.05, -0.14], [0.1, 0.1, 0.3]);
        let p2 = t.cylinder([1.5, r, -0.14], r, 0.3);
        let p1q = union(&p1, &q, "p1 u q");
        assert_eq!(solids(&p1q), 2, "{name} p1 u q");
        let a = union(&p1q, &p2, "(p1 u q) u p2");
        for (what, body) in [
            ("blk, p1, q, p2", in_turn(&[&blk, &p1, &q, &p2], name)),
            ("blk, (p1 u q), p2", in_turn(&[&blk, &p1q, &p2], name)),
            ("A u blk", union(&a, &blk, name)),
            ("blk u A", union(&blk, &a, name)),
        ] {
            assert_joined(&body, Some(want), &format!("{name} {what}"));
        }
    }
}

/// A cylinder lying on a block's top along its side (an exact line touch) and a bridge
/// block across both, in turned frames (PF3538): main refused `(lie u bridge) u side` far
/// off (`PcurveOffEdge` at the closed crevice's mouth end); every order closes the crevice
/// into one solid of one volume.
#[test]
fn a_lying_cylinder_bridged_to_a_block_closes_its_crevice_in_turned_frames() {
    for (name, t) in turned() {
        let lie = t.cylinder([0.0, 0.0, 0.0], 0.5, 2.0);
        let side = t.block([0.5, -1.0, 0.0], [1.0, 2.0, 2.0]);
        let bridge = t.block([-1.2, -0.2, 1.9], [2.2, 0.4, 0.5]);
        let ls = union(&lie, &side, "lie u side");
        assert_eq!(solids(&ls), 2, "{name} lie u side");
        let mut vols = Vec::new();
        for (what, body) in [
            ("(lie u side) u bridge", union(&ls, &bridge, name)),
            ("bridge u (lie u side)", union(&bridge, &ls, name)),
            (
                "(lie u bridge) u side",
                in_turn(&[&lie, &bridge, &side], name),
            ),
        ] {
            assert_joined(&body, None, &format!("{name} {what}"));
            vols.push(volume(&body));
        }
        let (lo, hi) = vols
            .iter()
            .fold((f64::MAX, f64::MIN), |(l, h), &v| (l.min(v), h.max(v)));
        assert!(hi - lo <= 1e-6, "{name}: {vols:?}");
    }
}

/// A free wall block `W` touching a pin by a plane-cylinder line, a second pin touching the
/// first, and the block they stand in, in turned frames (PF3528, PF3538): the parts of an
/// operand taken apart merge the plane's faces split by its line too, and every order
/// closes both crevices into one solid. Main built `boolean_all(W; p1, p2, blk)` far off Full
/// clean; the plane merge refused it (`Defect(Build)`) until the mouth end's record.
#[test]
fn a_wall_block_and_two_pins_close_both_crevices_in_turned_frames() {
    let r = 0.07;
    let want = 16.0 + 0.14 * (2.0 * core::f64::consts::PI * r * r + 0.4 * (1.0 - 2.0 * r));
    for (name, t) in turned() {
        let blk = t.block([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]);
        let p1 = t.cylinder([1.5, -r, -0.14], r, 0.3);
        let p2 = t.cylinder([1.5, r, -0.14], r, 0.3);
        let w = t.block([1.3, -1.0, -0.14], [0.4, 1.0 - 2.0 * r, 0.3]);
        let a = in_turn(&[&p1, &p2, &w], name);
        let all = {
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            boolean_all(&w, &[&p1, &p2, &blk], BooleanOp::Union, &mut cx)
                .unwrap()
                .body
        };
        for (what, body) in [
            ("((p1 u p2) u W) u blk", union(&a, &blk, name)),
            ("blk u ((p1 u p2) u W)", union(&blk, &a, name)),
            (
                "((W u p1) u p2) u blk",
                in_turn(&[&w, &p1, &p2, &blk], name),
            ),
            ("boolean_all(W; p1, p2, blk)", all),
        ] {
            assert_joined(&body, Some(want), &format!("{name} {what}"));
        }
    }
}

/// The scene of [`a_pin_beside_a_block_closes_its_crevice_in_turned_frames`] in the orders
/// that unite `p1 u q` last (PF3437, crevice-review-2): `blk, p2, (p1 u q)` refused
/// `Defect(Build)` in the axis frame and `p1 u q` itself in the turned frame before PF3538's
/// plane merge at a line. Both orders of `p1 u q` share the line (two solids, D5) and every
/// order closes both crevices into one solid of the volume `blk, p1, q, p2` gives, in the axis
/// frame and the turned ones.
#[test]
fn a_pin_and_its_beside_block_united_last_close_both_crevices_in_every_frame() {
    let r = 0.07;
    let want = 16.0 + 0.14 * (0.1 * 0.1 + 2.0 * core::f64::consts::PI * r * r);
    let frames = turned();
    let axis = [("axis", Turned::axis())];
    for (name, t) in axis.iter().chain(frames.iter()) {
        let blk = t.block([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]);
        let p1 = t.cylinder([1.5, -r, -0.14], r, 0.3);
        let q = t.block([1.5 + r + 5e-6, -r - 0.05, -0.14], [0.1, 0.1, 0.3]);
        let p2 = t.cylinder([1.5, r, -0.14], r, 0.3);
        let p1q = union(&p1, &q, name);
        for (what, pair) in [("p1 u q", &p1q), ("q u p1", &union(&q, &p1, name))] {
            assert_eq!(solids(pair), 2, "{name} {what}");
            assert_eq!(
                pair.edges().filter(|e| e.fins().len() == 4).count(),
                1,
                "{name} {what}"
            );
        }
        let blk_p2 = union(&blk, &p2, name);
        let mut vols = Vec::new();
        for (what, body) in [
            ("blk, p2, (p1 u q)", union(&blk_p2, &p1q, name)),
            ("p2, blk, (p1 u q)", in_turn(&[&p2, &blk, &p1q], name)),
            ("(p1 u q) u (blk u p2)", union(&p1q, &blk_p2, name)),
            ("(p1 u q), p2, blk", in_turn(&[&p1q, &p2, &blk], name)),
            ("p2, (p1 u q), blk", in_turn(&[&p2, &p1q, &blk], name)),
            ("(p1 u q), blk, p2", in_turn(&[&p1q, &blk, &p2], name)),
        ] {
            assert_joined(&body, Some(want), &format!("{name} {what}"));
            assert_eq!(body.removed().len(), 2, "{name} {what}");
            vols.push(volume(&body));
        }
        let (lo, hi) = vols
            .iter()
            .fold((f64::MAX, f64::MIN), |(l, h), &v| (l.min(v), h.max(v)));
        assert!(hi - lo <= 1e-9, "{name}: {vols:?}");
    }
}
