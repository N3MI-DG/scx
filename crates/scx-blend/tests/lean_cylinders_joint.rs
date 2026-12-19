// Written for solidcorex. Apache-2.0.
//! Cylinder `a` (radius 1, length 6, along `x`, centred on the origin) united with cylinder
//! `b` (radius `rb`) that starts on `a`'s axis at the origin and leans 30 degrees from `x`
//! towards `z` (the case lab's `two_cylinders` at lean 30, row `PF5738`). `b`'s low side leaves
//! `a` through `a`'s end disc at `x = 3`, so the joint (the edges between `a`'s faces and
//! `b`'s wall) runs over `a`'s wall and its end disc and meets `a`'s rim at two corners. At
//! each the two rounds share `b`'s wall, a cylinder, and their side rails (one on `a`'s wall,
//! one on its disc) reach the rim apart: the corner of `b`'s wall there is concave, so the pin
//! cuts the deeper round by the disc's plane and fills the gap past the rim on the disc's
//! plane grown (its `adjust_topology_nx2` concave corner, the fork's WR-644), as on a plane
//! shared support (row `PF4342`).
//!
//! No closed form is known for these rounds; the volumes and areas are the pin's (bbb1e5b47b,
//! `blend_ordered`, `Corners::Filled`, every upstream fix on, `Body::check(All)` 0 failures),
//! held within the bound the rounds' approximation gives: the resolution's approximation
//! tolerance (5e-6 mm) times the rounds' area, under 1 mm^2 (a joint under 8 mm long, each
//! round's section under 0.16 mm across), so 5e-6 mm^3 and 5e-6 mm^2. The chamfers at `rb` 1
//! are held to the same bound against the pin's body with `b`'s seam off the joint, the one
//! solid wherever the seam lies (docs/12 `chamfer-wedge-at-link-middle`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const RA: f64 = 1.0;
const LA: f64 = 6.0;
const LEAN: f64 = 30.0;

/// The rounds' approximation bound on volume (mm^3) and area (mm^2): module docs.
const BOUND: f64 = 5e-6;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn measures(b: &Brep) -> (f64, f64) {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    let v = volume(b, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    let a = area(b, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    (v, a)
}

/// `b`'s axis direction.
fn dir() -> Vec3 {
    let t = LEAN.to_radians();
    Vec3::new(fmath::cos(t), 0.0, fmath::sin(t))
}

/// The union of `a` and `b`, their frames' x directions as the case lab gives them.
fn joined(rb: f64) -> Brep {
    joined_with(rb, Vec3::new(1.0, 0.0, 0.0))
}

/// The union with `b`'s frame x direction from `hint`, which places `b`'s seam.
fn joined_with(rb: f64, hint: Vec3) -> Brep {
    let doc = Document::default();
    let fa = Frame::new(
        Point3::new(-LA / 2.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let a = made::cylinder(&fa, mm(RA), mm(LA), &doc).unwrap().body;
    let fb = Frame::new(Point3::new(0.0, 0.0, 0.0), dir(), hint).unwrap();
    let lb = RA / fmath::sin(LEAN.to_radians()) + 2.0;
    let b = made::cylinder(&fb, mm(rb), mm(lb), &doc).unwrap().body;
    within(Proofs::Prove, |cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// Whether `q` lies on `a`'s boundary (its wall or end discs).
fn on_a(q: Point3) -> bool {
    let r = fmath::hypot(q.y, q.z);
    ((r - RA).abs() <= 1e-7 && q.x.abs() <= LA / 2.0 + 1e-7)
        || ((q.x.abs() - LA / 2.0).abs() <= 1e-7 && r <= RA + 1e-7)
}

/// Whether `q` lies on `b`'s wall.
fn on_b(q: Point3, rb: f64) -> bool {
    let v = Vec3::new(q.x, q.y, q.z);
    let off = v - dir() * v.dot(dir());
    (off.length() - rb).abs() <= 1e-7
}

/// The joint: the edges whose middle lies on `a` and on `b`'s wall.
fn joint(body: &Brep, rb: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                on_a(q) && on_b(q, rb)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The union's joint rounded `r`, Full checked.
fn rounded(rb: f64, r: f64, proofs: Proofs) -> Result<Brep, String> {
    built(
        &joined(rb),
        rb,
        Size::Radius(mm(r)),
        Section::Circle,
        proofs,
    )
}

/// Union `b`'s joint blended at `size` and `section`, Full checked.
fn built(b: &Brep, rb: f64, size: Size, section: Section, proofs: Proofs) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: joint(b, rb),
        size,
        section,
    };
    let got = within(proofs, |cx| blend(b, &[ask], cx))
        .map_err(|e| format!("{e:?}"))?
        .done
        .body;
    let class = within(proofs, |cx| {
        scx_check::check(&got, cx, Scope::Full).unwrap().class
    });
    if class != Class::Solid {
        return Err(format!("{class:?}"));
    }
    Ok(got)
}

/// The unions themselves are the pin's to 1e-12: the joint the rounds take is the same.
#[test]
fn the_lean_unions_are_the_pins() {
    for (rb, pin, joints) in [(0.75, 22.659_334_278_006, 3), (1.0, 26.183_745_714_900, 5)] {
        let b = joined(rb);
        let (v, _) = measures(&b);
        assert!((v - pin).abs() <= 1e-9, "rb {rb}: {v} vs the pin's {pin}");
        assert_eq!(joint(&b, rb).len(), joints, "rb {rb}");
    }
}

/// Row `PF5738`: the joint rounded 0.05 and 0.1 builds at both rim corners, in Prove and
/// Sample alike, with the pin's volume and area.
#[test]
fn a_leaning_joint_rounded_past_the_end_disc_s_rim_is_the_pins() {
    let mut failed = Vec::new();
    for (rb, r, pin_v, pin_a) in [
        (0.75, 0.05, 22.661_240_342_444, 52.911_950_024_935),
        (0.75, 0.1, 22.665_902_096_314, 52.855_956_798_515),
        (1.0, 0.05, 26.184_869_726_535, 57.200_269_680_549),
        (1.0, 0.1, 26.187_880_619_610, 57.163_656_335_031),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            match rounded(rb, r, proofs) {
                Ok(got) => {
                    let (v, a) = measures(&got);
                    if !((v - pin_v).abs() <= BOUND && (a - pin_a).abs() <= BOUND) {
                        failed.push(format!(
                            "rb {rb} r {r} {proofs:?}: v {v} a {a} vs the pin's {pin_v} {pin_a}"
                        ));
                    }
                }
                Err(e) => failed.push(format!("rb {rb} r {r} {proofs:?}: {e}")),
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF5738`: at `rb` 1 the joint chamfered 0.05 and 0.1 is the same solid wherever `b`'s
/// seam lies, and it is the pin's with the seam off the joint (`b`'s frame x along `y`). With
/// the seam where the case lab puts it, splitting the edge on `a`'s end disc at its middle,
/// the pin reads the chamfer's wedge at each half's middle and sets both feet back 0.048476
/// (0.096951) instead of 0.05 (0.1) where that edge crosses `y = 0`, the section in which both
/// faces are lines: 26.194238868 and 26.219416885 (docs/12 `chamfer-wedge-at-link-middle`).
#[test]
fn a_leaning_joint_chamfered_past_the_end_disc_s_rim_is_the_seam_free_body() {
    let mut failed = Vec::new();
    for (d, pin_v, pin_a) in [
        (0.05, 26.194_349_676_773, 57.138_180_470_206),
        (0.1, 26.219_907_078_111, 57.078_147_497_485),
    ] {
        for hint in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let size = Size::Chamfer(Chamfer::Equal(mm(d)));
                match built(&joined_with(1.0, hint), 1.0, size, Section::Chord, proofs) {
                    Ok(got) => {
                        let (v, a) = measures(&got);
                        if !((v - pin_v).abs() <= BOUND && (a - pin_a).abs() <= BOUND) {
                            failed.push(format!(
                                "d {d} seam {hint:?} {proofs:?}: v {v} a {a} vs {pin_v} {pin_a}"
                            ));
                        }
                    }
                    Err(e) => failed.push(format!("d {d} seam {hint:?} {proofs:?}: {e}")),
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF5800`: under `Proofs::Sample` the joint at `rb` 1 is traced as the pin's sampled
/// trace on every link, the link between the two points where `a`'s and `b`'s walls touch
/// too (its round vanishes at both ends): its trace starts at its end's tangent point and
/// closes on its start's, as the pin's does (`c3_trace_start`), where scx marched it
/// certified (the round 0.05's op 13.6G instructions, the pin's 2.2G; 1.6G sampled). The
/// edges and vertices the trace makes carry `Owed::SampledTrace`, and the bodies are the
/// pin's within the bound (above).
#[test]
fn a_leaning_joint_s_link_between_its_tangent_points_is_traced_sampled() {
    let mut failed = Vec::new();
    for (r, size, section, pin_v) in [
        (
            0.05,
            Size::Radius(mm(0.05)),
            Section::Circle,
            26.184_869_726_535,
        ),
        (
            0.1,
            Size::Radius(mm(0.1)),
            Section::Circle,
            26.187_880_619_610,
        ),
        (
            0.05,
            Size::Chamfer(Chamfer::Equal(mm(0.05))),
            Section::Chord,
            26.194_349_676_773,
        ),
        (
            0.1,
            Size::Chamfer(Chamfer::Equal(mm(0.1))),
            Section::Chord,
            26.219_907_078_111,
        ),
    ] {
        let b = joined(1.0);
        match built(&b, 1.0, size, section, Proofs::Sample) {
            Ok(got) => {
                let (v, _) = measures(&got);
                let traced = scx_brep::op::decided(&got)
                    .iter()
                    .filter(|(_, o)| *o == Owed::SampledTrace)
                    .count();
                // ten entities marked, eight while the link between the tangent points was
                // marched certified
                if !((v - pin_v).abs() <= BOUND && traced == 10) {
                    failed.push(format!(
                        "{section:?} {r}: v {v} vs {pin_v}, {traced} traced"
                    ));
                }
            }
            Err(e) => failed.push(format!("{section:?} {r}: {e}")),
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
