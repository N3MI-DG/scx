// Written for solidcorex. Apache-2.0.
//! A hole's rim chamfered where the hole cuts through a round (row `PF4992`, a SolidCraft user
//! case): a block `[0, 50] x [0, 50] x [0, 10]`, its top edge at `x = 0` rounded r 10 (the
//! round's axis `x = 10, z = 0` along y, so for `x < 10` the top is
//! `z = sqrt(100 - (x - 10)^2)`), a through hole r 5 about the vertical axis at `(10, 25)`,
//! then an equal chamfer 8 on the hole's whole rim: a closed tangent chain of three edges, two
//! arcs on the top plane (`x >= 10`) and the arc where the hole meets the round.
//!
//! The smallest solid that shows the user design's failure, built here from plain values: the
//! chamfer is held at every station only on a closed chain with no link between two planes
//! whose links' own wedges differ (pin #30528), so it needs the hole's whole rim, part on the
//! plane and part on the round; one edge on the round alone is not held. The setback over the
//! round's radius, 8/10, is past the 1/2 at which a held link is held from the edge (ruling D50).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, Warning};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn up(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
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

/// The edges every sample of which `on` holds for.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4)
                .map(|k| interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0)
                .all(|t| on(curve.point(t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn blended(body: &Brep, asks: &[BlendAsk]) -> (Brep, Vec<Warning>) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(body, asks, &BlendOptions::default(), &mut cx)
        .unwrap()
        .done;
    (done.body, done.report.warnings)
}

/// The block with its round and its hole, and the hole's top rim (three edges).
fn toilet() -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let b = block(
        &up(Point3::ORIGIN),
        [mm(50.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let top_edge = edges(&b, |q| q.x.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    assert_eq!(top_edge.len(), 1);
    let (rounded, _) = blended(
        &b,
        &[BlendAsk {
            edges: top_edge,
            size: Size::Radius(mm(10.0)),
            section: Section::Circle,
        }],
    );
    let hole = cylinder(
        &up(Point3::new(10.0, 25.0, -1.0)),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let holed = boolean(&rounded, &hole, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let rim = edges(&holed, |q| {
        (((q.x - 10.0) * (q.x - 10.0) + (q.y - 25.0) * (q.y - 25.0)).sqrt() - 5.0).abs() < 1e-7
            && q.z > 1.0
    });
    (holed, rim)
}

/// The least distance from `p` to any edge of `body` (each edge sampled, then the best sample
/// refined by golden section on its parameter).
fn off_edges(body: &Brep, p: Point3) -> f64 {
    let mut least = f64::INFINITY;
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let (a, b) = (interval.min(), interval.max());
        let at = |t: f64| (curve.point(t) - p).length();
        let n = 400;
        let step = (b - a) / f64::from(n);
        let best = (0..=n)
            .map(|k| a + step * f64::from(k))
            .min_by(|x, y| at(*x).total_cmp(&at(*y)))
            .unwrap();
        let (mut lo, mut hi) = ((best - step).max(a), (best + step).min(b));
        for _ in 0..100 {
            let m1 = lo + (hi - lo) * 0.382;
            let m2 = lo + (hi - lo) * 0.618;
            if at(m1) < at(m2) {
                hi = m2;
            } else {
                lo = m1;
            }
        }
        least = least.min(at(0.5 * (lo + hi)));
    }
    least
}

/// The chamfer as asked (row `PF4992`, row `PF2094`'s definition): at every station, in the
/// plane square to the rim, each foot lies 8 straight from the rim's point, and the chord
/// runs between the feet. Truth: the block, less the round, the hole and the chamfer's ruled
/// wedge, integrated independently, 21689.722394. At `y = 25` (the rim's point `(5, 25,
/// 8.660)` on the round) the feet are `(5, 25, 0.660)` on the hole's wall and `(0.250, 25,
/// 2.223)` on the round. The pin (and main before this row) held the 8 in the tangent planes
/// at the feet: offsets 2.021 there, 21705.537. The two pieces on the top plane, held by the
/// pin's law, stay nets (their exact 45 degree cones are row `PF4993`).
#[test]
fn the_toilet_rim_chamfer_is_8_from_the_rim() {
    let (b, rim) = toilet();
    assert_eq!(rim.len(), 3);
    let (made, warnings) = blended(
        &b,
        &[BlendAsk {
            edges: rim,
            size: Size::Chamfer(Chamfer::Equal(mm(8.0))),
            section: Section::Chord,
        }],
    );
    assert!(warnings.is_empty(), "{warnings:?}");
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    let v = vol(&made);
    // the one netted (fitted) chamfer face is within the resolution 1e-5 of the asked surface
    // over its area (under 700), which bounds the volume's error by 7e-3; held tighter here
    assert!((v - 21_689.722_394).abs() < 1e-3, "{v}");
    let z_rim = 75.0_f64.sqrt();
    let wall = Point3::new(5.0, 25.0, z_rim - 8.0);
    // the round's foot: 8 from the rim's point on the circle `(x - 10)^2 + z^2 = 100`
    let round = {
        let (mut lo, mut hi) = (0.0_f64, 5.0_f64);
        let on = |x: f64| Point3::new(x, 25.0, (100.0 - (x - 10.0) * (x - 10.0)).sqrt());
        let rim = Point3::new(5.0, 25.0, z_rim);
        for _ in 0..200 {
            let m = 0.5 * (lo + hi);
            if (on(m) - rim).length() > 8.0 {
                lo = m;
            } else {
                hi = m;
            }
        }
        on(0.5 * (lo + hi))
    };
    assert!(
        (round.x - 0.250).abs() < 1e-3 && (round.z - 2.223).abs() < 1e-3,
        "{round:?}"
    );
    for foot in [wall, round] {
        let off = off_edges(&made, foot);
        assert!(off < 1e-6, "{foot:?} {off}");
    }
}
