// Written for solidcorex. Apache-2.0.
//! A face's own seam where the face meets itself at an angle is a crease, and drawn (the pin's
//! `seam_is_a_crease`, solidcore hlr, #31051, its `teardrop_wall`): one B-spline wall 10 high
//! (a sheet) on a closed cubic teardrop profile, two pieces meeting smoothly at (14, 0) and at
//! a 77 degree corner at the origin. Started at the corner, its seam is that corner, drawn and
//! seen from the front as a corner between two faces would be; started at (14, 0), its seam
//! is smooth and not drawn.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_hlr::{Cover, Source, View, Visibility};
use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace, spline_body};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

/// The pin's `teardrop_wall`: the teardrop's wall as one B-spline face whose seam is the
/// upright at the profile's start, the corner when `start_at_corner`.
fn wall(start_at_corner: bool, doc: Document) -> Brep {
    let a = [[0.0, 0.0], [10.0, -8.0], [14.0, -4.0], [14.0, 0.0]];
    let b = [[14.0, 0.0], [14.0, 4.0], [10.0, 8.0], [0.0, 0.0]];
    let profile: Vec<[f64; 2]> = if start_at_corner {
        vec![a[0], a[1], a[2], a[3], b[1], b[2], b[3]]
    } else {
        vec![b[0], b[1], b[2], b[3], a[1], a[2], a[3]]
    };
    let pts: Vec<[f64; 3]> = profile
        .iter()
        .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 10.0]])
        .collect();
    let net = NurbsSurface::new(
        KnotVector::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0],
        )
        .unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(7, 2, pts).unwrap(),
        None,
    )
    .unwrap();
    let iso = |axis, t| Curve::Nurbs(Arc::new(net.iso(axis, t).unwrap()));
    let edge = |curve, ends| SplineEdge {
        curve,
        interval: Extent1d::new(0.0, 1.0).unwrap(),
        ends,
        accuracy: None,
    };
    let (f, r) = (Sense::Forward, Sense::Reversed);
    let first = profile[0];
    let body = SplineBody {
        collapsed: Vec::new(),
        points: vec![
            Point3::new(first[0], first[1], 0.0),
            Point3::new(first[0], first[1], 10.0),
        ],
        edges: vec![
            edge(iso(ParamAxis::V, 0.0), [0, 0]),
            edge(iso(ParamAxis::V, 1.0), [1, 1]),
            edge(iso(ParamAxis::U, 0.0), [0, 1]),
        ],
        faces: vec![SplineFace {
            pcurves: Vec::new(),
            surface: scx_surface::Surface::Nurbs(Arc::new(net.clone())),
            front: f,
            loops: vec![vec![(0, f), (2, f), (1, r), (2, r)]],
        }],
        kind: BodyKind::Sheet,
    };
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    spline_body(&body, &cx).unwrap().body
}

/// The upright at `(x, y)`, which must be one face's own seam.
fn seam_at(body: &Brep, x: f64, y: f64) -> EdgeId {
    let e = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
                [a, b]
                    .iter()
                    .all(|q| (q.x - x).abs() < 1e-9 && (q.y - y).abs() < 1e-9)
                    && (b.z - a.z).abs() > 1.0
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let faces: Vec<_> = e.uses().map(|u| u.face().id()).collect();
    assert!(
        faces.len() == 2 && faces[0] == faces[1],
        "the upright at ({x}, {y}) is a seam: {faces:?}"
    );
    e.id()
}

/// Whether the edge is drawn seen from the front, `(1, 0.4, -0.5)`.
fn seen(body: &Brep, doc: Document, edge: EdgeId) -> bool {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let scene = scx_hlr::prepare(&[(body, Frame::WORLD)], &mut cx).unwrap();
    let view = View::new(Vec3::new(1.0, 0.4, -0.5), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let d = scene.hidden_lines(&view, &mut cx).unwrap();
    d.lines.iter().any(|l| {
        l.source == Source::Edge(edge)
            && l.spans
                .iter()
                .any(|s| s.visibility == Visibility::Visible && s.cover == Cover::Drawn)
    })
}

/// Ported from the pin (`a_crease_along_a_faces_own_seam_is_drawn`, #31051).
#[test]
fn a_crease_along_a_faces_own_seam_is_drawn() {
    let doc = Document::default();
    let corner = wall(true, doc);
    let seam = seam_at(&corner, 0.0, 0.0);
    assert!(seen(&corner, doc, seam), "the teardrop's corner is drawn");
    let smooth = wall(false, doc);
    let seam = seam_at(&smooth, 14.0, 0.0);
    assert!(!seen(&smooth, doc, seam), "the smooth seam is not drawn");
}
