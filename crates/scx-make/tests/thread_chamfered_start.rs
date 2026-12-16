// Written for solidcorex. Apache-2.0.
//! Row `PF4796` (SolidCraft's `revolve-360-cut.sc`, sc-911 group G12 [67], decision D1): the
//! modelled M27 thread of that design's flange, its start chamfered, against its closed form.
//!
//! The flange is SolidCraft's Revolve1 below its neck: radius 13 from `z = 0` to `z = 12`.
//! Thread1 (M27, no class, modelled, `tip: start`, continuous flanks) keeps the face as drawn
//! (`R = 13`, under the basic major radius `D/2 = 13.5`), cuts the start's chamfer (ISO 4753: a
//! 45° cone from `r_f = D/2 - 17H/24` at `z = 0`, H = √3 P / 2, P = 3), then cuts the groove.
//! The groove is the basic ISO 68-1 groove (root `a = D/2 - 5H/8`, its root flat P/4 wide,
//! flanks at 30° out to the crest plus its reach, `D/2 + P/20`), in the plane through the
//! axis, screw-swept 6 turns from `z = -P`: a pitch past each free end of the face.
//!
//! A screw sweep of a section in a plane through the axis takes, at every radius `r` and
//! height `z`, the share `w(r) / P` of the circle there, `w(r) = P/4 + 2 (r - a) tan 30°` the
//! section's width: the screw motion carries the circle at `z` onto itself. With the groove
//! past both ends of the stock, the volume it removes is `2π/P ∫ r w(r) h(r) dr` from `a` to
//! `R`, `h(r) = 12 - (r - r_f)` the stock's height at `r` above the chamfer:
//! `458.8406950085161`. The stock is `π R² 12` less the chamfer's ring,
//! `2π ∫ r (r - r_f) dr` from `r_f` to `R`: `6300.304438216719`. With SolidCraft's neck
//! (`π 7.75² 43`) the body after Thread1 is `13955.215819726393`.
//!
//! The pin's groove walls are rational quadratics of 16 arcs a turn, not helices; where the
//! chamfer makes the stock's height at a radius other than a whole number of pitches, the
//! share they take depends on the phase there, and its body holds `13955.215802054568`
//! (`thread_cov.py`'s method with this thread; the pin's own measure gives `13955.215802037379`),
//! `1.77e-5` under the closed form: the
//! design's final volume differs from the pin's by as much (docs/12, row `PF4798`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Screw, ScrewAxis, Turn, revolve, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The thread's pitch.
const PITCH: f64 = 3.0;
/// The flange's radius, as drawn.
const MAJOR: f64 = 13.0;
/// The root radius, `D/2 - 5H/8`.
const ROOT: f64 = 11.876_202_367_904_177;
/// The chamfer's foot, `D/2 - 17H/24`.
const FOOT: f64 = 11.659_696_016_958_067;
/// The flange's height.
const HEIGHT: f64 = 12.0;
/// The section's outer radius: the crest plus the groove's reach, `D/2 + P/20`.
const OUT: f64 = 13.65;
/// The section's half-width at `OUT`: `P/8 + (OUT - ROOT) tan 30°`.
const OUT_HALF: f64 = 1.399_102_540_378_444_3;
/// The chamfered stock (module docs).
const STOCK: f64 = 6_300.304_438_216_719;
/// The volume the groove removes from it (module docs).
const GROOVE: f64 = 458.840_695_008_516_1;

/// The plane the profiles are drawn in: x the radius (along `+y`), y the height (the z axis).
fn meridian(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::X, Vec3::Y).unwrap()
}

fn closed(points: &[(f64, f64)]) -> Region {
    let p: Vec<Point2> = points.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = p
        .iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

/// The flange, its start chamfered at 45°.
fn stock() -> Brep {
    let region = closed(&[
        (0.0, 0.0),
        (FOOT, 0.0),
        (MAJOR, MAJOR - FOOT),
        (MAJOR, HEIGHT),
        (0.0, HEIGHT),
    ]);
    let doc = Document::default();
    revolve(
        &region,
        &meridian(0.0),
        Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The groove, 6 turns from `z = -P`.
fn groove() -> Brep {
    let lo = PITCH / 8.0;
    let region = closed(&[(ROOT, -lo), (OUT, -OUT_HALF), (OUT, OUT_HALF), (ROOT, lo)]);
    let base = Point3::new(0.0, 0.0, -PITCH);
    let axis = ScrewAxis {
        origin: base,
        direction: Vec3::Z,
    };
    let motion = Screw {
        pitch: PITCH,
        turns: 6.0,
        law: vec![],
    };
    let doc = Document::default();
    screw(
        &region,
        &meridian(-PITCH),
        axis,
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .value
}

/// Within `1e-9` of the volume: the pin's arcs (module docs) lie `3.0e-9` of it off.
fn near(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} vs {want}");
}

#[test]
fn the_chamfered_m27_thread_removes_its_closed_form() {
    let s = stock();
    near(volume(&s), STOCK, "stock");
    let doc = Document::default();
    let cut = boolean(
        &s,
        &groove(),
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .body;
    near(volume(&cut), STOCK - GROOVE, "threaded");
    let found =
        scx_check::check(&cut, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
}
