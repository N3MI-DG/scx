// Written for solidcorex. Apache-2.0.
//! What the probe3 tests of pin fillet and chamfer PRs share: the makers they build their bodies
//! with, the pick of an edge by a point on it, the volume and the full check.

#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

pub fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

pub fn p3(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// `f` under a fresh operation context on the default document.
pub fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The world frame moved to `origin`.
pub fn at(origin: [f64; 3]) -> Frame {
    Frame::new(
        p3(origin),
        scx_num::vector3d::Vec3::Z,
        scx_num::vector3d::Vec3::X,
    )
    .unwrap()
}

/// The box from `corner`, `size` along x, y and z.
pub fn block(corner: [f64; 3], size: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&at(corner), size.map(mm), cx).unwrap().body)
}

pub fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx).unwrap().body)
}

pub fn cut(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx).unwrap().body)
}

/// The closed polygon through `pts`.
pub fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

/// The region of `outer` in the world XY plane, extruded from `z0` to `z1`.
pub fn extrude_xy(outer: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    with_cx(|cx| {
        let region = Region::new(outer, Vec::new(), cx.doc.resolution()).unwrap();
        extrude(&region, &at([0.0; 3]), Span::new(mm(z0), mm(z1)), cx)
            .unwrap()
            .body
    })
}

/// Least distance from `p` to the edge `e`'s curve: 256 samples, then the best one's bracket
/// narrowed by golden section.
fn edge_reach(e: &scx_brep::Edge<'_>, p: Point3) -> f64 {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            let n = 256;
            let at = |i: usize| interval.min() + interval.length() * (i as f64) / (n as f64);
            let d = |t: f64| (curve.point(t) - p).length();
            let best = (0..=n)
                .min_by(|&a, &b| d(at(a)).total_cmp(&d(at(b))))
                .unwrap_or(0);
            let (mut lo, mut hi) = (at(best.saturating_sub(1)), at((best + 1).min(n)));
            let g = 0.5 * (5f64.sqrt() - 1.0);
            for _ in 0..80 {
                let (a, b) = (hi - g * (hi - lo), lo + g * (hi - lo));
                if d(a) < d(b) {
                    hi = b;
                } else {
                    lo = a;
                }
            }
            d(0.5 * (lo + hi)).min(d(at(best)))
        }
        EdgeShape::Collapsed => f64::INFINITY,
    }
}

/// The edge of `b` passing nearest `p`, which must be within `1e-3` of it.
pub fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let q = p3(p);
    let (d, e) = b
        .edges()
        .filter(|e| {
            let mut fs = e.fins().map(|f| f.face);
            fs.next().is_none_or(|f0| fs.any(|f| f != f0))
        })
        .map(|e| (edge_reach(&e, q), e.id()))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 1e-3, "no edge at {p:?} (nearest {d})");
    e
}

/// The vertex of `b` at `p`.
pub fn vertex_at(b: &Brep, p: [f64; 3]) -> VertexId {
    let q = p3(p);
    b.vertices()
        .find(|v| (v.point() - q).length() < 1e-6)
        .unwrap_or_else(|| panic!("no vertex at {p:?}"))
        .id()
}

/// `blend` of `b` under a fresh context.
pub fn run(b: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    with_cx(|cx| blend(b, asks, cx))
}

/// The round of radius `r` along `edges`, the body or the error as text.
pub fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    run(b, &[ask])
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// The volume of `b`, to 1e-12 relative.
pub fn vol(b: &Brep) -> f64 {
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

/// The body passes the full check as a solid with nothing found.
pub fn sound(case: &str, b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
}

/// The relative difference of `a` from `b`.
pub fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// Whether `p` lies in `b`'s material, away from its boundary; a point on the boundary
/// panics, as no test asks one.
pub fn inside(b: &Brep, p: [f64; 3]) -> bool {
    match scx_bodyq::classify_point(b, p3(p), &mut Budget::unlimited(), &Stop::new()).unwrap() {
        scx_bodyq::PointClass::In(r) => b.region(r).is_some_and(scx_brep::Region::is_solid),
        other => panic!("{p:?}: {other:?}"),
    }
}

/// The equal-distance chamfer of `d` along `edges`, the body or the error as text.
pub fn chamfer(b: &Brep, edges: &[EdgeId], d: f64) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    run(b, &[ask])
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// The frame at `origin` with normal `z` and x axis `x`.
pub fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    use scx_num::vector3d::Vec3;
    Frame::new(
        p3(origin),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}
