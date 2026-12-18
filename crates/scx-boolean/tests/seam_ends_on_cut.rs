// Written for solidcorex. Apache-2.0.
//! A post's seam ending on the smooth curve a cross cut leaves (row PF5460, a user's
//! `cylinder_intersect`): a cylinder of radius 10 and height 20 on +z, its seam at +x, cut by
//! a cylinder of radius 10 along +y through `(10, *, h)`. The two walls meet in one smooth
//! curve from the top cap down through `(10, 0, h - 10)` (the cutter's lowest point, on the
//! post's seam line) and back up to the top cap.
//!
//! **A scoop** (`h` 25, the cutter's axis above the post): the curve's angle about the post's
//! axis grows monotonically from the lowest point to the top, where the curve ends at
//! `+-acos(1 - sqrt(75) / 10)` (82.3 degrees). The ruling there runs from the bottom rim to
//! the curve's end and meets nothing else, so the Boolean turns the seam through that end
//! (an existing vertex) and the curve is one edge wherever the seam was made.
//!
//! **The user's cut** (`h` 15, the cutter's axis inside the post): the curve's angle peaks at
//! 90 degrees at `z = 15` and comes back to 82.3 degrees at the top, so the ruling through
//! either end meets the curve again at `z = 10`. No vertex of the loop takes the seam: the
//! split stays (row PF5460's review, t2 12-18: keep the valid split where relocation is
//! impossible, and review that case separately).
//!
//! A real corner at the seam (a V notch whose two faces meet there) keeps its vertex.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

/// Runs `f` with a context under `proofs`.
fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The post, its seam toward `seam` (a unit vector in the xy plane).
fn post(seam: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    made::cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], seam),
        mm(10.0),
        mm(20.0),
        cx.doc,
    )
    .unwrap()
    .body
}

/// The scoop's cutter axis height.
const SCOOP: f64 = 25.0;

/// The user's cutter axis height.
const USER: f64 = 15.0;

/// The cutter along +y through `(10, *, h)`.
fn cutter(h: f64, cx: &mut Cx<'_>) -> Brep {
    made::cylinder(
        &frame([10.0, -15.0, h], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        mm(10.0),
        mm(30.0),
        cx.doc,
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp, cx: &mut Cx<'_>) -> Brep {
    boolean(a, b, op, cx).unwrap().body
}

/// The post cut across at `h`, its seam toward `seam`.
fn cut_post(seam: [f64; 3], h: f64, proofs: Proofs) -> Brep {
    with(proofs, |cx| {
        let p = post(seam, cx);
        let c = cutter(h, cx);
        op(&p, &c, BooleanOp::Subtract, cx)
    })
}

/// The cylinder faces about `axis` (unit).
fn walls(body: &Brep, axis: Vec3) -> Vec<FaceId> {
    body.faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(c) => c.frame().z().as_vec().cross(axis).length() < 1e-12,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// The edges between the post's wall and the cutter's.
fn cut_edges(body: &Brep) -> Vec<EdgeId> {
    let post = walls(body, Vec3::new(0.0, 0.0, 1.0));
    let cutter = walls(body, Vec3::new(0.0, 1.0, 0.0));
    body.edges()
        .filter(|e| {
            let on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            on.iter().any(|f| post.contains(f)) && on.iter().any(|f| cutter.contains(f))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The edges ending at a vertex within `1e-9` of `p`.
fn edges_at(body: &Brep, p: Point3) -> usize {
    body.edges()
        .filter(|e| {
            e.ends()
                .iter()
                .any(|&v| (body.vertex(v).unwrap().point() - p).length() < 1e-9)
        })
        .count()
}

fn full(body: &Brep, proofs: Proofs) {
    let report = with(proofs, |cx| {
        scx_check::check(body, cx, Scope::Full).unwrap()
    });
    assert_eq!(report.class, Class::Solid, "{proofs:?}: {report:?}");
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{proofs:?}: {report:?}"
    );
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The seams tried: on the curve's lowest point (+x), opposite it, a quarter turn off (past
/// the curve's ends), and 30 degrees off (on the curve away from its lowest point).
///
/// A round along the scoop's curve is not tested here: scx refuses it at the curve's top
/// ends (`Crowded` on the end face) at radii 0.5, 1 and 2 wherever the seam is, before and
/// after the turn (handed back with row PF5460).
const SEAMS: [[f64; 3]; 4] = [
    [1.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.866_025_403_784_438_6, 0.5, 0.0],
];

/// The scoop's curve is one edge wherever the post's seam was made, under both proof
/// settings; the body is the same solid (four faces, Full clean, one volume).
#[test]
fn the_scoops_curve_is_one_edge_wherever_the_seam_is() {
    for proofs in PROOFS {
        let mut volumes = Vec::new();
        for seam in SEAMS {
            let body = cut_post(seam, SCOOP, proofs);
            assert_eq!(cut_edges(&body).len(), 1, "seam {seam:?} {proofs:?}");
            assert_eq!(
                edges_at(&body, Point3::new(10.0, 0.0, 15.0)),
                0,
                "seam {seam:?}"
            );
            assert_eq!(body.faces().count(), 4, "seam {seam:?} {proofs:?}");
            full(&body, proofs);
            volumes.push(volume(&body));
        }
        for v in &volumes {
            assert!(
                (v - volumes[0]).abs() <= 1e-9 * volumes[0],
                "{proofs:?}: {volumes:?}"
            );
        }
    }
}

/// A union with the scoop's cutter, in either order, leaves the curve one edge too (the
/// post's wall outside the cutter still wraps, its seam on the curve's lowest point).
#[test]
fn a_union_either_way_keeps_the_curve_one_edge() {
    for proofs in PROOFS {
        let [ab, ba] = with(proofs, |cx| {
            let p = post([1.0, 0.0, 0.0], cx);
            let c = cutter(SCOOP, cx);
            [
                op(&p, &c, BooleanOp::Union, cx),
                op(&c, &p, BooleanOp::Union, cx),
            ]
        });
        for (name, body) in [("post + cutter", &ab), ("cutter + post", &ba)] {
            let edges = cut_edges(body);
            assert_eq!(
                edges_at(body, Point3::new(10.0, 0.0, 15.0)),
                0,
                "{name} {proofs:?}: a vertex at the curve's lowest point, {} cut edges",
                edges.len()
            );
            full(body, proofs);
        }
        let (va, vb) = (volume(&ab), volume(&ba));
        assert!((va - vb).abs() <= 1e-9 * va, "{va} {vb}");
    }
}

/// A V notch whose apex line crosses the post's seam at `(10, 0, 5)`: the wall's two curves
/// there lie on the notch's two faces, a real corner of the body, and the seam's vertex stays
/// (the seam, the two curves and the apex line).
#[test]
fn a_real_corner_at_the_seam_keeps_its_vertex() {
    let s = core::f64::consts::FRAC_1_SQRT_2;
    for proofs in PROOFS {
        let body = with(proofs, |cx| {
            let p = post([1.0, 0.0, 0.0], cx);
            // apex line y = 0, z = 5 for x in [5, 15]; the notch |y| <= z - 5
            let v = made::block(
                &frame([15.0, 0.0, 5.0], [0.0, s, s], [-1.0, 0.0, 0.0]),
                [mm(10.0), mm(30.0), mm(30.0)],
                cx.doc,
            )
            .unwrap()
            .body;
            op(&p, &v, BooleanOp::Subtract, cx)
        });
        assert_eq!(
            edges_at(&body, Point3::new(10.0, 0.0, 5.0)),
            4,
            "{proofs:?}"
        );
        full(&body, proofs);
    }
}

/// The user's cut: no vertex of the loop takes the seam (module docs), so the curve stays
/// in two pieces at the seam's end, the body Full clean under both proof settings.
#[test]
fn the_users_cut_keeps_its_split_where_no_vertex_takes_the_seam() {
    for proofs in PROOFS {
        let body = cut_post([1.0, 0.0, 0.0], USER, proofs);
        assert_eq!(cut_edges(&body).len(), 2, "{proofs:?}");
        assert_eq!(
            edges_at(&body, Point3::new(10.0, 0.0, 5.0)),
            3,
            "{proofs:?}"
        );
        full(&body, proofs);
    }
}
