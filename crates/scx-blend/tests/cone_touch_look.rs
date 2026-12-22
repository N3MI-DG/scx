// Written for solidcorex. Apache-2.0.
//! Prints for row `PF6586`; not for merge.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, Fact, Incidences, boolean_given};
use scx_brep::Operand;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    made::block(&frame, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn say(what: &str, e: &dyn core::fmt::Debug) {
    let s = format!("{e:?}");
    let cut: String = s.chars().take(900).collect();
    println!("ZZ {what}: REFUSED {cut}");
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_or(f64::NAN, |v| v.value)
}

fn told(what: &str, b: Option<Brep>) -> Option<Brep> {
    if let Some(b) = &b {
        println!(
            "ZZ {what}: {} faces {} edges {}",
            vol(b),
            b.faces().len(),
            b.edges().len()
        );
        for f in b.faces() {
            let s: String = format!("{:?}", f.surface()).chars().take(60).collect();
            println!("ZZ     {:?} {s} {:?}", f.id(), f.accuracy());
            if let Surface::Procedural(p) = f.surface() {
                println!("ZZ     net {:?}", p.proof());
                if let scx_surface::Definition::Blend(b) = p.definition() {
                    let n = b.base();
                    println!(
                        "ZZ     sampled {:?} deferred {:?} floor {:?} {:?}",
                        n.sampled(),
                        n.deferred(),
                        n.floor_sampled_over(n.along(), false, 1.0),
                        n.floor_sampled_over(n.along(), true, 1.0)
                    );
                }
                for u in f.uses() {
                    println!("ZZ     rail {:?} {:?}", u.edge().id(), u.edge().accuracy());
                }
            }
        }
    }
    b
}

fn op(what: &str, a: &Brep, b: &Brep, how: BooleanOp) -> Option<Brep> {
    let mut facts = Vec::new();
    for (own, other, k) in [(a, b, 0), (b, a, 1)] {
        for f in own
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        {
            for u in f.uses() {
                let e = u.edge();
                for g in e.fins().map(|x| x.face).filter(|g| *g != f.id()) {
                    let s = own.face(g).unwrap().surface().clone();
                    for h in other.faces().filter(|h| {
                        *h.surface() == s
                            || matches!((h.surface(), &s), (Surface::Cone(_), Surface::Cone(_)))
                    }) {
                        let fact = Fact::TangentAlong {
                            operand: Operand::from_raw(k),
                            edge: e.id(),
                            own: f.id(),
                            face: h.id(),
                            order: 1,
                        };
                        let holds = [Proofs::Prove, Proofs::Sample]
                            .map(|p| fact.proved_alone(own, other, p));
                        println!("ZZ {what}: {fact} {holds:?}");
                        if holds[1] {
                            facts.push(fact);
                        }
                    }
                }
            }
        }
    }
    let facts: Incidences = facts.into_iter().collect();
    let r = with_cx(|cx| boolean_given(a, b, how, &facts, cx));
    told(what, r.map_err(|e| say(what, &e)).ok().map(|d| d.body))
}

fn round(what: &str, b: &Brep, edges: Vec<EdgeId>) -> Option<Brep> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(5.0)),
        section: Section::Circle,
    };
    let r = with_cx(|cx| blend(b, &[ask], cx));
    told(what, r.map_err(|e| say(what, &e)).ok().map(|d| d.done.body))
}

/// The edges all of whose curve lies on the plane `axis = at`, off the plane z = `floor` and
/// not straight.
fn on(b: &Brep, axis: usize, at: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = |t: f64| curve.point(interval.evaluate(t));
                let all = [0.0, 0.13, 0.37, 0.5, 0.71, 1.0]
                    .iter()
                    .all(|&t| ([p(t).x, p(t).y, p(t).z][axis] - at).abs() < 1e-6);
                let straight = ((p(0.0) - p(0.5)) + (p(1.0) - p(0.5))).length() < 1e-9;
                all && !straight
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn frustum(z: [f64; 2]) -> Brep {
    let r = |z: f64| Length::from_mm(100.0 - z / 2.0);
    let frame = Frame::new(Point3::new(0.0, 0.0, z[0]), Vec3::Z, Vec3::X).unwrap();
    made::cone(
        &frame,
        [r(z[0]), r(z[1])],
        Length::from_mm(z[1] - z[0]),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn look(d: f64) {
    println!("ZZ ==== d {d}");
    let beyond = block([-150.0, d, -30.0], [300.0, 200.0, 200.0]);
    let whole = frustum([0.0, 100.0]);
    let Some(body) = op("body", &whole, &beyond, BooleanOp::Subtract) else {
        return;
    };
    let (rim, out) = (on(&body, 2, 100.0), on(&body, 1, d));
    println!("ZZ rim {rim:?} outline {out:?}");
    round("blend both", &body, [rim.clone(), out.clone()].concat());
    round("blend rim", &body, rim);
    round("blend outline", &body, out);
    let wr = round("whole rounded", &whole, on(&whole, 2, 100.0));
    let ring = wr
        .as_ref()
        .and_then(|w| op("ring", &whole, w, BooleanOp::Subtract));
    let less = ring
        .as_ref()
        .and_then(|w| op("body less ring", &body, w, BooleanOp::Subtract));
    let tall = op(
        "tall",
        &frustum([-10.0, 130.0]),
        &beyond,
        BooleanOp::Subtract,
    )
    .unwrap();
    let Some(tr) = round("tall rounded", &tall, on(&tall, 1, d)) else {
        return;
    };
    let strip = op("strip", &tall, &tr, BooleanOp::Subtract);
    if let Some(s) = &strip {
        op("body less strip", &body, s, BooleanOp::Subtract);
        if let Some(l) = &less {
            op("body less ring less strip", l, s, BooleanOp::Subtract);
        }
    }
    let met = op("body meets tall rounded", &body, &tr, BooleanOp::Intersect);
    if let (Some(m), Some(g)) = (&met, &ring) {
        op("met less ring", m, g, BooleanOp::Subtract);
    }
    if let Some(l) = &less {
        op("less ring meets tall rounded", l, &tr, BooleanOp::Intersect);
        // the round by itself, on what the rim's round left of the outline
        round("then outline", l, on(l, 1, d));
    }
}

#[test]
fn cone_touch_look_a_cut() {
    look(49.5);
    panic!("prints");
}

#[test]
fn cone_touch_look_at_the_touch() {
    look(50.0);
    panic!("prints");
}

#[test]
fn cone_touch_look_clear() {
    look(50.5);
    panic!("prints");
}
