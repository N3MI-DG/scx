// Written for solidcorex. Apache-2.0.
//! A chamfer by two distances on a closed rim whose wedge varies (row PF5512, pin #34313):
//! SolidCraft's `chamfer_two_distance_saved` design, a 40 x 40 x 10 plate with a hole of
//! radius 5 leaning 30 degrees, its top rim chamfered 1 on the top and 0.8 on the hole's wall.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solid(b: &Brep) -> bool {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class) == Class::Solid
}

/// The plate with its leaning hole, the hole's rim on the top (one closed edge) and the top.
fn plate() -> (Brep, EdgeId, FaceId) {
    let (sn, cs) = (0.5_f64, 3f64.sqrt() / 2.0);
    let at = Frame::new(
        Point3::new(-20.0, -20.0, -10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let block = with_cx(|cx| scx_make::block(&at, [40.0, 40.0, 10.0].map(mm), cx))
        .unwrap()
        .body;
    let axis = Frame::new(
        Point3::new(-15.0 * sn, 0.0, -15.0 * cs),
        Vec3::new(sn, 0.0, cs),
        Vec3::new(cs, 0.0, -sn),
    )
    .unwrap();
    let rod = with_cx(|cx| scx_make::cylinder(&axis, mm(5.0), mm(30.0), cx))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&block, &rod, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let rim: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 4.0);
                let t = p.x * sn + p.z * cs;
                let off = Vec3::new(p.x - t * sn, p.y, p.z - t * cs).length();
                p.z.abs() < 1e-7 && (off - 5.0).abs() < 1e-6
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rim.len(), 1, "the rim is one closed edge");
    let top = b
        .edge(rim[0])
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|&f| matches!(b.face(f).unwrap().surface(), Surface::Plane(_)))
        .unwrap();
    (b, rim[0], top)
}

fn chamfered(d1: f64, d2: f64) -> Brep {
    let (b, rim, top) = plate();
    let ask = BlendAsk {
        edges: vec![rim],
        size: Size::Chamfer(Chamfer::Distances {
            first: mm(d1),
            second: mm(d2),
            along: top,
        }),
        section: Section::Chord,
    };
    with_cx(|cx| blend(&b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{d1} / {d2}: {e:?}"))
        .done
        .body
}

/// The rim is one edge, so the setbacks are not held at every station (neither the pin's
/// #34313 nor scx holds them on a chain of one link: `bug:equal-chamfer-distance-held-at-one-station`):
/// the chamfer is measured at one wedge past the fold, from the widest wedge's bound. scx's
/// bound meets its gap, so the volume is SolidCraft 0.67.0's (15087.72649724808; scx's
/// 15087.726497755 is 5.07e-7 mm^3, 3.36e-11 relative, from it); the pin's
/// runs out of pieces and measures 15087.725625480 (`bug:widest-wedge-bound-out-of-pieces`).
/// Equal chamfers are the pin's to 6e-7 (pin 1 / 1: 15086.036770879, 0.8 / 0.8:
/// 15088.613158122), and the unequal one lies between them.
#[test]
fn a_leaning_holes_rim_chamfered_by_two_distances_is_measured_at_the_widest_wedges_fold() {
    let v = |d1, d2| {
        let b = chamfered(d1, d2);
        assert!(solid(&b), "{d1} / {d2}");
        vol(&b)
    };
    let (unequal, wide, narrow) = (v(1.0, 0.8), v(1.0, 1.0), v(0.8, 0.8));
    assert!((unequal - 15087.72649724808).abs() < 1e-6, "{unequal}");
    assert!((wide - 15086.036770879).abs() < 1e-6, "{wide}");
    assert!((narrow - 15088.613158122).abs() < 1e-6, "{narrow}");
    assert!(
        wide < unequal && unequal < narrow,
        "{wide} {unequal} {narrow}"
    );
}

/// A 20 x 20 x 10 block, its upright edge at (20, 20) rounded 5, its top cut by the plane
/// z = 10 - y tan 20 deg; the tilted top's rim (five edges: four lines, and the arc on the round
/// between the sides x = 20 and y = 20) and the top.
fn tilted() -> (Brep, Vec<EdgeId>, FaceId) {
    let t = 20f64.to_radians();
    let (sn, cs) = (fmath::sin(t), fmath::cos(t));
    let at = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let block = with_cx(|cx| scx_make::block(&at, [20.0, 20.0, 10.0].map(mm), cx))
        .unwrap()
        .body;
    let upright: Vec<EdgeId> = block
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.max()].iter().all(|&s| {
                let p = curve.point(s);
                (p.x - 20.0).abs() < 1e-9 && (p.y - 20.0).abs() < 1e-9
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges: upright,
        size: Size::Radius(mm(5.0)),
        section: Section::Circle,
    };
    let rounded = with_cx(|cx| blend(&block, &[ask], cx)).unwrap().done.body;
    // the cutter's frame: x along x, z the plane's normal (0, sin, cos), its corner at
    // (-10, -10) in the plane through (0, 0, 10)
    let corner = Point3::new(-10.0, -10.0 * cs, 10.0 + 10.0 * sn);
    let f = Frame::new(corner, Vec3::new(0.0, sn, cs), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let cutter = with_cx(|cx| scx_make::block(&f, [40.0, 60.0, 30.0].map(mm), cx))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&rounded, &cutter, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let rim: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 4.0);
                (p.z - (10.0 - p.y * fmath::tan(t))).abs() < 1e-7
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rim.len(), 5, "{rim:?}");
    let top = b
        .edge(rim[0])
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|&f| {
            rim.iter()
                .all(|&e| b.edge(e).unwrap().fins().any(|g| g.face == f))
        })
        .unwrap();
    (b, rim, top)
}

/// The tilted top's rim chamfered `d1` on the top and `d2` on the sides; `all` the whole rim,
/// else the smooth run alone (the lines along x = 20 and y = 20 and the arc between them).
fn tilted_chamfered(d1: f64, d2: f64, all: bool) -> Result<Brep, String> {
    let (b, rim, top) = tilted();
    let rim = rim
        .into_iter()
        .filter(|&e| {
            let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
                return false;
            };
            let p = curve.point(interval.min() + 0.5 * interval.length());
            all || (p.x.abs() > 1e-6 && p.y.abs() > 1e-6)
        })
        .collect();
    let ask = BlendAsk {
        edges: rim,
        size: Size::Chamfer(Chamfer::Distances {
            first: mm(d1),
            second: mm(d2),
            along: top,
        }),
        section: Section::Chord,
    };
    with_cx(|cx| blend(&b, &[ask], cx))
        .map(|o| o.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// The tilted top's rim is a closed chain of five links whose wedges differ (the planar
/// ones conflict), so pin #34313 holds both setbacks at every station: at 6ead6f50ca the
/// chamfer 1 / 0.8 removes 30.217539025 (between the equal chamfers' 24.328720923 and
/// 37.766452503), where the pin before it (0c0da31e54) refused it (`NoRoom`).
///
/// The run x = 20, arc, y = 20 is smooth and its round bends in the section, so scx holds it
/// from the edge, its lines too (row PF5145, ruling D50 b): at the sharp corner (20, 0, 10) the
/// line along x = 20 is a held chamfer's net and the line along y = 0 keeps its own plane, and
/// their side rails reach the upright edge apart (z 8.936 and 9 at 1 / 1). That turn is the
/// pin's `FilletXSideFace`, the deeper (the net) cut by the other's side face (row PF5596;
/// refused `NotNet` before).
///
/// Derived: the lines along y = 0 and x = 0 and the three sharp corners lie between planes,
/// where every chamfer is its plane of the asked setbacks, so the whole rim less the smooth run
/// alone removes what the four chamfer planes cut from the same block with no round less what
/// the planes at x = 20 and y = 20 alone cut (convex polytopes by their half-spaces):
/// 15.256540890, 19.070676113 and 12.329140272. The pin matches these to 1e-9. The rest is the
/// smooth run, which scx measures from the edge and the pin in the feet's tangent planes,
/// short on the round (`chamfer-held-at-feet-short-on-a-round`): the pin's run alone removes
/// 14.960998135, 18.695776390 and 11.999580650.
#[test]
fn a_tilted_tops_rim_holds_two_distances_on_its_round() {
    let before = vol(&tilted().0);
    assert!((before - 2527.342072277).abs() < 1e-6, "{before}");
    let removed = |d1, d2, all| {
        let b = tilted_chamfered(d1, d2, all).unwrap_or_else(|e| panic!("{d1} / {d2}: {e}"));
        assert!(solid(&b), "{d1} / {d2}");
        before - vol(&b)
    };
    // (top, side, the planes' share in closed form, the pin's whole rim, the pin's run)
    let cases = [
        (1.0, 0.8, 15.256540890, 30.217539025, 14.960998135),
        (1.0, 1.0, 19.070676113, 37.766452503, 18.695776390),
        (0.8, 0.8, 12.329140272, 24.328720923, 11.999580650),
    ];
    let mut whole = Vec::new();
    for (d1, d2, planes, pin_rim, pin_run) in cases {
        let (rim, run) = (removed(d1, d2, true), removed(d1, d2, false));
        assert!(
            (rim - run - planes).abs() < 1e-6,
            "{d1} / {d2}: {rim} {run}"
        );
        // the whole difference from the pin is the smooth run's
        assert!(
            ((rim - pin_rim) - (run - pin_run)).abs() < 1e-6,
            "{d1} / {d2}: {rim} {run}"
        );
        whole.push(rim);
    }
    let [unequal, wide, narrow] = whole[..] else {
        panic!("three cases")
    };
    assert!(
        narrow < unequal && unequal < wide,
        "{narrow} {unequal} {wide}"
    );
}
