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
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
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

/// The chamfer as asked (rows `PF4992`, `PF5145`, Brett's ruling D59): at every station, in
/// the plane square to the rim, each foot lies 8 along its face's section from the rim's
/// point, and the chord runs between the feet. Truth: the block, less the round, the hole and
/// the chamfer's ruled wedge, integrated independently (research 88, "PF5145 slice 3": the
/// block less the round and the hole 23154.281738, the wedge 1455.3237 by sections in the
/// rim's normal planes, Richardson over two section and station counts; the same integrator
/// with each foot 8 straight from the rim gives 1464.5593 against that law's 21689.722394,
/// 6e-5 off), 21698.958. At `y = 25` (the rim's point `(5, 25, 8.660)` on the round, angle
/// `2 pi / 3` about its axis) the feet are `(5, 25, 0.660)` on the hole's wall and, 8 along the
/// round's circle, at angle `2 pi / 3 + 0.8`: `(0.304, 25, 2.447)`. Held 8 straight from the
/// rim (row `PF4992`) the round's foot was `(0.250, 25, 2.223)`, 8.24 along the round,
/// 21689.722. The pin (and main before `PF4992`) held the 8 in the tangent planes at the
/// feet: offsets 2.021 there, 21705.537. The runs are sampled (the rim's seam,
/// `Owed::TraceAtSeam`; the section's length, `Owed::ChamferAlong`): only sampled warnings.
/// The two pieces on the top plane (one face),
/// held by the pin's law, are built and met as their net, which keeps its closed form, the 45
/// degree cone about the hole's axis (rows `PF4993`, `PF5146`, the pin's `keep_circle_chord`).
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
    assert!(
        warnings
            .iter()
            .all(|w| matches!(w.kind, WarningKind::Sampled { .. })),
        "{warnings:?}"
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    let v = vol(&made);
    // the one netted (fitted) chamfer face is within the resolution 1e-5 of the asked surface
    // over its area (under 700), which bounds the volume's error by 7e-3; held tighter here
    assert!((v - 21_698.958).abs() < 1e-3, "{v}");
    let z_rim = 75.0_f64.sqrt();
    let wall = Point3::new(5.0, 25.0, z_rim - 8.0);
    // the round's foot: 8 along the circle `(x - 10)^2 + z^2 = 100` from the rim's point
    let round = {
        let a = 2.0 * std::f64::consts::FRAC_PI_3 + 0.8;
        Point3::new(
            10.0 + 10.0 * scx_num::fmath::cos(a),
            25.0,
            10.0 * scx_num::fmath::sin(a),
        )
    };
    assert!(
        (round.x - 0.304).abs() < 1e-3 && (round.z - 2.447).abs() < 1e-3,
        "{round:?}"
    );
    for foot in [wall, round] {
        let off = off_edges(&made, foot);
        assert!(off < 1e-6, "{foot:?} {off}");
    }
    // the two pieces on the top plane are built on one net and are one face, which keeps the
    // cone as its definition whole: from the circle r 13 on the top, `y` from 12 to 38 where
    // it meets the round at `x = 10`
    let kept = cones(&made, &cx);
    assert!(kept.len() == 1 && kept[0].2, "{kept:?}");
    let (lo, hi) = (kept[0].0.min(), kept[0].0.max());
    assert!(
        (lo.y - 12.0).abs() < 1e-4 && (hi.y - 38.0).abs() < 1e-4 && (hi.x - 23.0).abs() < 1e-4,
        "{kept:?}"
    );
}

/// The faces of `body` on a 45 degree cone about the hole's axis, the vertical line through
/// `(10, 25)`: as their surface, or as the closed form their net keeps ([`scx_blend::kept`],
/// a held chamfer's, built and met as its net). Each with its box, the proved bound of its
/// distance from the cone (0 on it) and whether it is a net keeping it.
fn cones(body: &Brep, cx: &Cx<'_>) -> Vec<(Extent3d, f64, bool)> {
    body.faces()
        .filter_map(|f| {
            let (k, bound, kept) = match f.surface() {
                Surface::Cone(k) => (*k, 0.0, false),
                _ => match scx_blend::kept(f, cx)? {
                    (Surface::Cone(k), bound) => (k, bound.mm(), true),
                    _ => return None,
                },
            };
            let (o, z) = (k.frame().origin(), *k.frame().z());
            ((k.half_angle().abs() - std::f64::consts::FRAC_PI_4).abs() < 1e-9
                && z.cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-9
                && (o.x - 10.0).abs() < 1e-9
                && (o.y - 25.0).abs() < 1e-9)
                .then(|| Some((f.bounding_box()?, bound, kept)))
                .flatten()
        })
        .collect()
}

/// Row `PF4993`'s smallest case: a plate `[0, 50] x [0, 50] x [0, 10]` with a through hole r 5
/// about the vertical axis at `(10, 25)`, its top rim chamfered 2 equal, one edge on a plane and
/// a cylinder. The chamfer is the 45 degree cone about the hole's axis from the circle r 7 on the
/// top to the circle r 5 at `z = 8`. Truth: the plate less the hole, `25000 - 250 pi`, less the
/// chamfer's ring, the triangle `(2 x 2) / 2` revolved about the axis at its centroid's radius
/// `5 + 2/3`: `2 pi (17/3) 2`.
#[test]
fn a_plate_hole_rim_chamfer_is_a_cone() {
    let doc = Document::default();
    let plate = block(
        &up(Point3::ORIGIN),
        [mm(50.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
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
    let holed = boolean(&plate, &hole, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let rim = edges(&holed, |q| {
        (((q.x - 10.0) * (q.x - 10.0) + (q.y - 25.0) * (q.y - 25.0)).sqrt() - 5.0).abs() < 1e-7
            && (q.z - 10.0).abs() < 1e-9
    });
    assert!(!rim.is_empty());
    let (made, warnings) = blended(
        &holed,
        &[BlendAsk {
            edges: rim,
            size: Size::Chamfer(Chamfer::Equal(mm(2.0))),
            section: Section::Chord,
        }],
    );
    assert!(warnings.is_empty(), "{warnings:?}");
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    let pi = std::f64::consts::PI;
    let truth = 25_000.0 - 250.0 * pi - 2.0 * pi * (17.0 / 3.0) * 2.0;
    // the chamfer is one face, the cone or a net keeping it; every other face is the plate's
    // or the hole's own plane or cylinder
    let kept = cones(&made, &cx);
    assert_eq!(kept.len(), 1, "{kept:?}");
    // the face lies within its proved bound of the cone over the cone's band, of area
    // `pi (7 + 5) 2 sqrt 2`, which bounds the volume's gap from the truth (and 1e-6 for the
    // volume's own accuracy)
    let v = vol(&made);
    let off = pi * 12.0 * 2.0 * std::f64::consts::SQRT_2 * kept[0].1 + 1e-6;
    assert!((v - truth).abs() < off, "{v} {truth} {off}");
    assert!(
        made.faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)))
            .count()
            <= usize::from(kept[0].2),
        "only the chamfer may be a net"
    );
}

/// The chamfer of size `d` on the toilet's rim, as [`blended`] asks it but keeping the refusal.
fn rim_chamfer(d: f64) -> Result<Brep, scx_blend::InsertError> {
    let (b, rim) = toilet();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(
        &b,
        &[BlendAsk {
            edges: rim,
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        }],
        &BlendOptions::default(),
        &mut cx,
    )
    .map(|done| done.done.body)
}

/// Row `PF5366` (Brett's `the_toilet`): the rim chamfer past the foot of the hole's wall. Under
/// the round the wall is `sqrt(100 - (x - 10)^2)` tall, least at `(5, 25)`: `sqrt(75)` =
/// 8.660. A chamfer of 8.7 keeps its definition (each foot 8.7 along its face's section, D59)
/// on the wall continued below the bottom, and the bottom face trims it: the pin's crease trim
/// of the sheet traced past the wall (`trim_at_creases`), here round the closed rim. The rail
/// on the wall leaves it at two points of the bottom circle either side of `y = 25`, and the
/// chamfer meets the bottom face along a short crease between them, outside the hole. Truth:
/// the body less the round and the hole, 23154.281761, less the chamfer's wedge cut at `z = 0`,
/// by the toilet's section integrator with each section's polygon clipped to the material
/// (research 88, "PF5366 as built"). The pin builds to 8.05 only.
#[test]
fn the_toilet_rim_chamfer_past_the_wall_foot_is_trimmed_by_the_bottom() {
    let made = rim_chamfer(8.7).unwrap();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    let v = vol(&made);
    assert!((v - TRUTH_8_7).abs() < 2e-3, "{v} {TRUTH_8_7}");
    // the crease: an edge on the bottom face outside the hole, near the wall's foot at
    // `(5, 25, 0)`, between the two points where the wall's rail leaves the wall
    let crease = edges(&made, |q| {
        q.z.abs() < 1e-6
            && off_axis(q) > 5.0 - 1e-6
            && (q.x - 5.0).abs() < 1.0
            && (q.y - 25.0).abs() < 2.0
    });
    assert!(
        crease.iter().any(|&e| {
            let EdgeShape::Curve { curve, interval } = made.edge(e).unwrap().shape() else {
                return false;
            };
            let q = curve.point(interval.mid());
            off_axis(q) > 5.0 + 1e-3
        }),
        "no crease on the bottom face"
    );
}

/// The distance of `q` from the hole's axis, the vertical line through `(10, 25)`.
fn off_axis(q: Point3) -> f64 {
    ((q.x - 10.0) * (q.x - 10.0) + (q.y - 25.0) * (q.y - 25.0)).sqrt()
}

/// [`the_toilet_rim_chamfer_past_the_wall_foot_is_trimmed_by_the_bottom`]'s truth.
/// Sections at 20 and 40 Gauss intervals per quarter with 32 and 64 chords per face section
/// removed 1762.170037 and 1762.226461; Richardson (second order, as at d 8) 1762.245269, so
/// the body 23154.281761 less that.
const TRUTH_8_7: f64 = 21_392.036_492;

/// Row `PF5366`: where the trim of the sheet traced past the wall is not built yet (a chamfer
/// of 9: the rail on the round is not laid on it within the zone), the refusal names the wall
/// it runs off and where, on the bottom face, not "the edge is not a line".
#[test]
fn the_toilet_rim_chamfer_off_the_wall_names_the_wall() {
    let got = rim_chamfer(9.0);
    let Err(scx_blend::InsertError::Unrolled {
        why: scx_blend::RollWhy::RunsOff { at: Some(at), .. },
        ..
    }) = got
    else {
        panic!("{got:?}");
    };
    assert!(at.z.abs() < 1e-6, "{at:?}");
    assert!((off_axis(at) - 5.0).abs() < 1e-6, "{at:?}");
}
