// Written for solidcorex. Apache-2.0.
//! Chamfers of distances hold them at every station (row PF1992, Brett's ruling D70 = B, D59):
//! each foot the asked distance from the edge along its face's section in the plane square to
//! the edge, on a single closed edge whose wedge varies, and unchanged where the sections are
//! straight at one wedge (the constant offsets' perf shortcut gives the same feet).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};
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

fn full_clean(b: &Brep, what: &str) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    assert!(report.is_clean(), "{what}: {report:?}");
}

/// How near a held chamfer round a closed rim comes to its derivation: its sections are fitted
/// nets round the whole rim (sampled, `Owed::ChamferAlong`), 1.9e-5 over on the slanted rim
/// (1.3e-6 of the volume removed).
const TOL: f64 = 5e-5;

/// An upright cylinder of radius 5 on the axis z, its top cut by the plane
/// z = 10 - y tan `tilt` (degrees): the top's rim (its edges on the cylinder and the plane) and
/// the top.
fn slanted(tilt: f64) -> (Brep, Vec<EdgeId>, FaceId) {
    let t = tilt.to_radians();
    let (sn, cs) = (fmath::sin(t), fmath::cos(t));
    let axis = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let rod = with_cx(|cx| scx_make::cylinder(&axis, mm(5.0), mm(20.0), cx))
        .unwrap()
        .body;
    let b = if tilt == 0.0 {
        with_cx(|cx| scx_make::cylinder(&axis, mm(5.0), mm(10.0), cx))
            .unwrap()
            .body
    } else {
        // the cutter's frame: z the plane's normal (0, sin, cos), its corner at (-10, -10) in
        // the plane through (0, 0, 10)
        let corner = Point3::new(-10.0, -10.0 * cs, 10.0 + 10.0 * sn);
        let f = Frame::new(corner, Vec3::new(0.0, sn, cs), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let cutter = with_cx(|cx| scx_make::block(&f, [20.0, 20.0, 30.0].map(mm), cx))
            .unwrap()
            .body;
        with_cx(|cx| boolean(&rod, &cutter, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let rim: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 4.0);
                (p.z - (10.0 - p.y * fmath::tan(t))).abs() < 1e-7
                    && (fmath::hypot(p.x, p.y) - 5.0).abs() < 1e-7
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!rim.is_empty());
    let top = b
        .edge(rim[0])
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|&f| matches!(b.face(f).unwrap().surface(), Surface::Plane(_)))
        .unwrap();
    (b, rim, top)
}

fn chamfered((b, rim, top): &(Brep, Vec<EdgeId>, FaceId), d1: f64, d2: f64) -> Brep {
    let ask = BlendAsk {
        edges: rim.clone(),
        size: Size::Chamfer(Chamfer::Distances {
            first: mm(d1),
            second: mm(d2),
            along: *top,
        }),
        section: Section::Chord,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{d1} / {d2}: {e:?}"))
        .done
        .body
}

/// The distance from `p` to the rim of [`slanted`]`(tilt)`, the ellipse
/// `(5 cos u, 5 sin u, 10 - 5 sin u tan tilt)`: its nearest point found on a fine grid, then by
/// golden section about it.
fn from_rim(p: Point3, tilt: f64) -> f64 {
    let k = fmath::tan(tilt.to_radians());
    let at = |u: f64| {
        let (s, c) = (fmath::sin(u), fmath::cos(u));
        (p - Point3::new(5.0 * c, 5.0 * s, 10.0 - 5.0 * s * k)).length()
    };
    let n = 3600;
    let step = 2.0 * PI / f64::from(n);
    let best = (0..n)
        .map(|i| f64::from(i) * step)
        .min_by(|a, b| at(*a).total_cmp(&at(*b)))
        .unwrap();
    let (mut lo, mut hi) = (best - step, best + step);
    let g = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..100 {
        let (a, b) = (hi - g * (hi - lo), lo + g * (hi - lo));
        if at(a) < at(b) {
            hi = b;
        } else {
            lo = a;
        }
    }
    at(0.5 * (lo + hi))
}

/// A cylinder of radius 5 whose top is cut 30 degrees from square (the rim one closed edge, its
/// wedge 60 degrees at y = -5 and 120 at y = 5), chamfered 1 on the top and 1 on the wall. Held at
/// every station (D70 = B), the chamfer's foot on the top lies 1 from the rim at its sharp,
/// middle and wide stations alike, and it removes 14.961742347, derived independently of scx
/// (notes d70-examples-1, t2 1218zz90: sections square to the edge round the closed edge, each
/// foot its distance along its face's section, the chord between them, swept). Before D70 the
/// chamfer took one pair of offsets at the narrowest wedge (pin #25530): the setbacks fell from
/// 1 at 60 degrees to 0.333 at 120 and it removed 6.539948388
/// (`bug:equal-chamfer-distance-held-at-one-station`).
#[test]
fn a_slanted_cylinders_rim_holds_its_distance_at_its_sharp_middle_and_wide_stations() {
    let base = slanted(30.0);
    let before = vol(&base.0);
    let b = chamfered(&base, 1.0, 1.0);
    full_clean(&b, "slanted rim 1 / 1");
    let removed = before - vol(&b);
    assert!(
        (removed - 14.961742347).abs() < TOL,
        "{removed} ({:+e})",
        removed - 14.961742347
    );
    // the foot on the top: the chamfered body's edges in the top's plane inside the cylinder
    let (sn, cs) = (0.5, 0.75f64.sqrt());
    let on_top = |p: Point3| (p.y * sn + (p.z - 10.0) * cs).abs() < 1e-5;
    let mut feet = Vec::new();
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let pts: Vec<Point3> = (0..=64)
            .map(|i| curve.point(interval.min() + interval.length() * f64::from(i) / 64.0))
            .collect();
        if pts
            .iter()
            .all(|p| on_top(*p) && fmath::hypot(p.x, p.y) < 4.9)
        {
            feet.extend(pts);
        }
    }
    // the sharp (y = -5), middle (x = +-5) and wide (y = 5) sides each have feet
    for (x, y) in [(0.0, -1.0), (1.0, 0.0), (-1.0, 0.0), (0.0, 1.0)] {
        assert!(
            feet.iter().any(|p| (p.x * x + p.y * y) > 3.9),
            "no foot towards ({x}, {y})"
        );
    }
    for p in &feet {
        let d = from_rim(*p, 30.0);
        assert!((d - 1.0).abs() < 1e-5, "{p:?}: {d}");
    }
}

/// A plain cylinder of radius 5, its flat top's rim chamfered 1 on the top and 0.8 on the wall:
/// a plane square to the circle's axis beside a coaxial cylinder, both sections straight at one
/// wedge, so constant offsets at its own wedge are the held chamfer (the perf shortcut) and the
/// result is unchanged by D70: the ring of the triangle of legs 1 and 0.8 whose centroid lies
/// 5 - 1/3 from the axis, 2 pi (5 - 1/3) 0.4 = 11.728612573 (Pappus).
#[test]
fn a_flat_cylinder_rim_keeps_its_closed_form() {
    let base = slanted(0.0);
    let before = vol(&base.0);
    let b = chamfered(&base, 1.0, 0.8);
    full_clean(&b, "flat rim 1 / 0.8");
    let removed = before - vol(&b);
    let expect = 2.0 * PI * (5.0 - 1.0 / 3.0) * 0.4;
    assert!((removed - expect).abs() < 1e-7, "{removed} vs {expect}");
}

/// A plate 1 thick on the smooth outline through `p` (one cubic B-spline fitted through the
/// points, closed), extruded up from z = 0, and its top rim's edge nearest `(0, -110, 1)`.
fn outlined(p: [(f64, f64); 9]) -> (Brep, EdgeId) {
    let p = p.map(|(x, y)| Point2::new(x, y));
    let segs: Vec<Segment> = fit_beziers(&p, Closure::Closed)
        .unwrap()
        .into_iter()
        .map(|b| Segment::cubic(b[0], b[1], b[2], b[3]))
        .collect();
    let joins = vec![(0..segs.len()).map(|i| i > 0).collect::<Vec<bool>>()];
    let doc = Document::default();
    let r = Region::new(segs, vec![], doc.resolution()).unwrap();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let b = with_cx(|cx| scx_make::extrude_joined(&r, &joins, &f, Span::new(mm(0.0), mm(1.0)), cx))
        .unwrap()
        .body;
    let near = Point3::new(0.0, -110.0, 1.0);
    let rim = b
        .edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let d = (0..=4000)
                .map(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / 4000.0;
                    (curve.point(t) - near).length()
                })
                .fold(f64::INFINITY, f64::min);
            Some((d, e.id()))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1;
    (b, rim)
}

/// Row PF5703 (the coordinator's 12-19 ruling): the held chamfer's station is seeded on its
/// faces' side of the edge. An equal chamfer 0.2 on the top rim of a plate 1000 long on a
/// smooth outline (the plane top and the bending wall of `cavity_rim_chamfer`'s plate, without
/// its shell), and the same plate mirrored in x (its outline read back, so its march runs the
/// other way along the rim): each removes what its mirror image removes, a right triangle of
/// area 0.02 along the rim to within the rim's bend (its least radius is tens of millimetres:
/// well under 0.1%). Seeded by the rails' first-order prediction, a long step on the bending
/// rim put the top's foot past the edge, and the held distances' Newton settled at the mirror
/// root across it (a foot 0.2 out on the plane), which the wedge's law refuses.
#[test]
fn a_held_chamfer_on_a_bending_rim_and_its_mirror_image_take_the_same() {
    let p = [
        (500.0, 0.0),
        (379.0, 75.7),
        (0.0, 90.0),
        (-379.0, 75.7),
        (-500.0, 0.0),
        (-329.0, -65.7),
        (0.0, -110.0),
        (329.0, -65.7),
        (500.0, 0.0),
    ];
    let mut mirrored = p.map(|(x, y)| (-x, y));
    mirrored.reverse();
    let mut removed = [0.0; 2];
    for (k, outline) in [p, mirrored].into_iter().enumerate() {
        let (b, rim) = outlined(outline);
        let ask = BlendAsk {
            edges: vec![rim],
            size: Size::Chamfer(Chamfer::Equal(mm(0.2))),
            section: Section::Chord,
        };
        let out = with_cx(|cx| blend(&b, &[ask], cx))
            .unwrap_or_else(|e| panic!("{k}: {e:?}"))
            .done
            .body;
        assert_eq!(out.faces().count(), b.faces().count() + 1, "{k}");
        full_clean(&out, &format!("{k}"));
        let length = match b.edge(rim).unwrap().shape() {
            EdgeShape::Curve { curve, interval } => {
                let at = |i: u32| {
                    curve.point(interval.min() + interval.length() * f64::from(i) / 20000.0)
                };
                (1..=20000)
                    .map(|i| (at(i) - at(i - 1)).length())
                    .sum::<f64>()
            }
            EdgeShape::Collapsed => 0.0,
        };
        removed[k] = vol(&b) - vol(&out);
        let want = 0.02 * length;
        assert!(
            (removed[k] - want).abs() <= 1e-3 * want,
            "{k}: removed {}, a 0.02 section along the rim is {want}",
            removed[k]
        );
    }
    let [a, b] = removed;
    assert!(
        (a - b).abs() <= TOL * a,
        "{a} against its mirror image's {b}"
    );
}
