// Written for solidcorex. Apache-2.0.
//! The loop walk on a lens (`PF3671`): two edges joining the same two vertices on a plane,
//! one of them an edge whose curve runs exactly between the vertices (a line, an arc or a
//! NURBS curve) and the other a section whose curve ends `G` beside each vertex, on one side,
//! and keeps to that side all along without crossing. Its direction leaves the first vertex
//! a hair towards the edge and arrives at the second a hair away from it, so the directions
//! alone order the two one way at one vertex and the other way at the other (`TvcMountC`'s
//! face 60 after PF3603: a section `3e-5` to `4.3e-5` beside a NURBS edge). The walk orders
//! them by the side their end points stand on at both ends, so the lens is a face of its
//! own and every half-edge is walked once: for each kind of edge, the section on either
//! side, either edge in either sense.
//!
//! The frame: a line in from `(-5, 0)` to the first vertex `(0, 0)`, the lens to `(10, 0)`, a
//! line on to `(15, 0)` and three lines back over the top through `(15, 10)` and `(-5, 10)`.
//! The faces: the lens, the region above it inside the frame, and the outside.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{
    Brep, Document, EdgeGeom, EdgeId, EdgeShape, FaceId, Operand, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::block;

use super::{Build, Half, Role};
use crate::geom::Operands;

/// The lens's length along x.
const L: f64 = 10.0;

/// The arc's and the NURBS edge's rise at the middle.
const RISE: f64 = 0.0125;

/// The kind of the edge the section runs beside.
#[derive(Debug, Clone, Copy)]
enum Kind {
    Line,
    Arc,
    Nurbs,
}

/// A unit block, the operand the imprint is of (only its draft is used).
fn unit(doc: Document) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap().body
}

/// A cubic Bezier through the net (its first point first unless `back`), over `[0, 1]`.
fn bezier(mut net: [[f64; 2]; 4], back: bool) -> (Curve, Extent1d) {
    if back {
        net.reverse();
    }
    let net = net.iter().map(|p| [p[0], p[1], 0.0]).collect();
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let curve = NurbsCurve::new(knots, net, None).unwrap();
    (
        Curve::Nurbs(Arc::new(curve)),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The edge of `kind` from `(0, 0)` to `(L, 0)`, from `(L, 0)` to `(0, 0)` where `back`: the
/// line, the arc of rise [`RISE`], or the parabola `y = k x (L - x)` of that rise as a cubic
/// Bezier.
fn edge_curve(kind: Kind, back: bool) -> (Curve, Extent1d) {
    let (o, f) = (Point3::new(0.0, 0.0, 0.0), Point3::new(L, 0.0, 0.0));
    let (from, to) = if back { (f, o) } else { (o, f) };
    match kind {
        Kind::Line => {
            let line = Line::through(from, to).unwrap();
            (Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
        }
        Kind::Arc => {
            // The circle through both ends with the rise at the middle; its start the top.
            let h = L / 2.0;
            let r = (h * h + RISE * RISE) / (2.0 * RISE);
            let frame = Frame::new(
                Point3::new(h, RISE - r, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap();
            let half = fmath::asin(h / r);
            for sense in [Sense::Forward, Sense::Reversed] {
                let c = Curve::Circle(Circle::new(frame, Length::from_mm(r), sense).unwrap());
                if c.point(-half).distance(from) < 1e-9 && c.point(half).distance(to) < 1e-9 {
                    return (c, Extent1d::new(-half, half).unwrap());
                }
            }
            panic!("no sense of the circle runs {from:?} to {to:?}");
        }
        Kind::Nurbs => {
            let m = 4.0 * RISE / 3.0;
            bezier(
                [[0.0, 0.0], [L / 3.0, m], [2.0 * L / 3.0, m], [L, 0.0]],
                back,
            )
        }
    }
}

/// The section beside the edge of `kind`: the edge's parabola (the line's is flat; the arc
/// stands within `1e-7` of it) raised by `g` on `side` (`1` above, `-1` below), its inner net
/// points moved by `-g` and `+g` along the side, so it leaves `(0, 0)` towards the edge and
/// arrives at `(L, 0)` from beyond it. It stays at least `g (1 - 4/9)` off the parabola.
fn section(kind: Kind, g: f64, side: f64, back: bool) -> (Curve, Extent1d) {
    let m = match kind {
        Kind::Line => 0.0,
        Kind::Arc | Kind::Nurbs => 4.0 * RISE / 3.0,
    };
    let s = side * g;
    bezier(
        [[0.0, s], [L / 3.0, m], [2.0 * L / 3.0, m + 2.0 * s], [L, s]],
        back,
    )
}

/// The edge `shape` from `ends[0]` to `ends[1]`.
fn add(b: &mut Build<'_>, shape: (Curve, Extent1d), ends: [VertexId; 2]) -> EdgeId {
    let shape = EdgeShape::Curve {
        curve: shape.0,
        interval: shape.1,
    };
    b.draft.add_edge(EdgeGeom::new(shape, ends)).unwrap()
}

/// The line edge between two vertices.
fn line(b: &mut Build<'_>, from: (VertexId, Point3), to: (VertexId, Point3)) -> EdgeId {
    let l = Line::through(from.1, to.1).unwrap();
    add(
        b,
        (Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap()),
        [from.0, to.0],
    )
}

/// The cycles the walk gives on the frame with the lens of `kind`, the section `g` beside
/// the edge on `side`, each edge's curve run back where asked, the far vertex made first
/// where asked (so either one is the lower), as sets of edges; panics where the walk gives
/// none or walks a half-edge twice.
fn cycles(
    kind: Kind,
    g: f64,
    side: f64,
    [edge_back, section_back, far_first]: [bool; 3],
) -> Vec<Vec<EdgeId>> {
    let doc = Document::default();
    let (a, other) = (unit(doc), unit(doc));
    let mut b = Build::new(Operands { a: &a, b: &other }, doc, Proofs::Prove);
    let v = |b: &mut Build<'_>, x: f64, y: f64| {
        let p = Point3::new(x, y, 0.0);
        (b.draft.add_vertex(VertexRecord::new(p)).unwrap(), p)
    };
    let (p0, p1) = if far_first {
        let p1 = v(&mut b, L, 0.0);
        (v(&mut b, 0.0, 0.0), p1)
    } else {
        let p0 = v(&mut b, 0.0, 0.0);
        (p0, v(&mut b, L, 0.0))
    };
    let (w0, w1) = (v(&mut b, -5.0, 0.0), v(&mut b, L + 5.0, 0.0));
    let (t0, t1) = (v(&mut b, -5.0, 10.0), v(&mut b, L + 5.0, 10.0));
    let frame = [
        line(&mut b, w0, p0),
        line(&mut b, p1, w1),
        line(&mut b, w1, t1),
        line(&mut b, t1, t0),
        line(&mut b, t0, w0),
    ];
    let ends = |back: bool| if back { [p1.0, p0.0] } else { [p0.0, p1.0] };
    let e = add(&mut b, edge_curve(kind, edge_back), ends(edge_back));
    let s = add(
        &mut b,
        section(kind, g, side, section_back),
        ends(section_back),
    );
    let mut halves: Vec<Half> = Vec::new();
    // The frame and the face's edge are rims, the section a cut: a proved reading of the
    // lens decides before the cut-and-rim rule (PF3844).
    for x in frame.into_iter().chain([e, s]) {
        let role = if x == s { Role::Cut } else { Role::Rim };
        for sense in [Sense::Forward, Sense::Reversed] {
            halves.push(b.half(x, sense, role).unwrap());
        }
    }
    let plane = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    let got = b
        .walked_cycles(
            &plane,
            &halves,
            &BTreeMap::new(),
            Operand::from_raw(0),
            FaceId::from_raw(0),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap_or_else(|| {
            panic!(
                "{kind:?} side {side} {:?}: the walk gives no cycles",
                [edge_back, section_back, far_first]
            )
        });
    let mut seen = vec![false; halves.len()];
    for &h in got.iter().flatten() {
        assert!(!seen[h], "half-edge {h} walked twice");
        seen[h] = true;
    }
    got.iter()
        .map(|c| {
            let mut es: Vec<EdgeId> = c.iter().map(|&h| halves[h].edge).collect();
            es.sort();
            es
        })
        .collect()
}

/// A lens along a line, an arc and a NURBS edge, the section on either side, each curve run
/// either way and either vertex the lower, is a face of its own: its two edges are a cycle,
/// beside the region above it and the outside.
#[test]
fn a_lens_along_an_edge_is_walked_as_a_face_of_its_own() {
    let zone = Document::default().resolution().zone().mm();
    let g = 3.0 * zone;
    for kind in [Kind::Line, Kind::Arc, Kind::Nurbs] {
        for side in [1.0, -1.0] {
            for bits in 0..8_u8 {
                let flags = [bits & 1 != 0, bits & 2 != 0, bits & 4 != 0];
                let got = cycles(kind, g, side, flags);
                assert_eq!(got.len(), 3, "{kind:?} side {side} {flags:?}: {got:?}");
                assert!(
                    got.iter().any(|c| c.len() == 2),
                    "{kind:?} side {side} {flags:?}: no lens cycle in {got:?}"
                );
            }
        }
    }
}

/// Whether [`Build::lenses_apart`] reads the edge of `kind` from `(0, 0)` to `(L, 0)` and the
/// cubic section through `net` (`(0, 0)`'s end first) as a lens, both on the plane `z = 0`;
/// the section made first (so read as the first of the pair) where `section_first`.
fn read_as_lens(kind: Kind, net: [[f64; 2]; 4], section_first: bool) -> bool {
    let doc = Document::default();
    let (a, other) = (unit(doc), unit(doc));
    let mut b = Build::new(Operands { a: &a, b: &other }, doc, Proofs::Prove);
    let v = |b: &mut Build<'_>, x: f64| {
        b.draft
            .add_vertex(VertexRecord::new(Point3::new(x, 0.0, 0.0)))
            .unwrap()
    };
    let (p0, p1) = (v(&mut b, 0.0), v(&mut b, L));
    let (e, s) = if section_first {
        let s = add(&mut b, bezier(net, false), [p0, p1]);
        (add(&mut b, edge_curve(kind, false), [p0, p1]), s)
    } else {
        let e = add(&mut b, edge_curve(kind, false), [p0, p1]);
        (e, add(&mut b, bezier(net, false), [p0, p1]))
    };
    let mut halves: Vec<Half> = Vec::new();
    for x in if section_first { [s, e] } else { [e, s] } {
        let role = if x == s { Role::Cut } else { Role::Rim };
        for sense in [Sense::Forward, Sense::Reversed] {
            halves.push(b.half(x, sense, role).unwrap());
        }
    }
    let up = Vec3::new(0.0, 0.0, 1.0);
    let normals = BTreeMap::from([(p0, up), (p1, up)]);
    let zone = doc.resolution().zone().mm();
    let got = b
        .lenses_apart(&halves, &normals, zone, &Stop::new())
        .unwrap();
    let pair = if e < s { [e, s] } else { [s, e] };
    assert!(got.iter().all(|x| *x == pair), "{kind:?}: {got:?}");
    got.contains(&pair)
}

/// `lenses_apart` marks no pair whose ends stand on opposite sides, nor one whose curves
/// cross (lens-review-1): a section that passes round the edge's far end (disjoint, its
/// ends `G` above at the first vertex and `G` below at the second), one that crosses the edge
/// once between those ends, and one whose ends both stand `G` above but whose middle dips
/// across the edge and back (the side test passes; the disjointness proof fails), each read
/// first or second; nor an arc far off its chord whose ends stand a merge past the chord's
/// along it. The section `G` beside the edge on one side all along is marked, so the test
/// reads the rule.
#[test]
fn lenses_apart_marks_no_pair_on_opposite_sides_or_crossing() {
    let g = 3.0 * Document::default().resolution().zone().mm();
    for kind in [Kind::Line, Kind::Arc, Kind::Nurbs] {
        let m = match kind {
            Kind::Line => 0.0,
            Kind::Arc | Kind::Nurbs => 4.0 * RISE / 3.0,
        };
        // [`section`]'s net on the upper side
        let beside = [[0.0, g], [L / 3.0, m], [2.0 * L / 3.0, m + 2.0 * g], [L, g]];
        assert!(
            read_as_lens(kind, beside, false),
            "{kind:?}: the section on one side all along is no lens"
        );
        let round_the_end = [[0.0, g], [2.0 * L, 2.0], [2.0 * L, -2.0], [L, -g]];
        let across_once = [[0.0, g], [L / 3.0, m], [2.0 * L / 3.0, m], [L, -g]];
        let dips_across = [
            [0.0, g],
            [L / 3.0, m - 0.05],
            [2.0 * L / 3.0, m - 0.05],
            [L, g],
        ];
        for (name, net) in [
            ("round the end", round_the_end),
            ("across once", across_once),
            ("dips across", dips_across),
        ] {
            for first in [false, true] {
                assert!(
                    !read_as_lens(kind, net, first),
                    "{kind:?} {name} (section first {first}): read as a lens"
                );
            }
        }
    }
    // An arc standing far off its chord, its ends a merge (`G`) past the chord's ends along
    // it (cap-review-8's cap rim and crossing line in `near_touch_tilt`): across the arc's
    // steep directions that offset reads as a side, but across the chord's it is nothing, so
    // the ends stand apart along the chord, not across it. Read first, the arc would be a
    // lens with its chord; no pair is.
    let arc = [
        [-g, 0.0],
        [L / 3.0, 3.0],
        [2.0 * L / 3.0, 3.0],
        [L + g, 0.0],
    ];
    for first in [false, true] {
        assert!(
            !read_as_lens(Kind::Line, arc, first),
            "an arc and its chord (arc first {first}): read as a lens"
        );
    }
}
