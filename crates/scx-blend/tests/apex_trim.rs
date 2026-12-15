// Written for solidcorex. Apache-2.0.
//! A chamfer of a square pyramid's apex edge whose rails run past the apex (row `PF4499`).
//!
//! The pin's `create_pyramid(origin, 20, 10)`: base `[-10, 10]^2` at `z = 0`, apex `(0, 0, 10)`;
//! its apex edge from `(10, 10, 0)` to the apex lies between the faces `y + z = 10` and
//! `x + z = 10`. An equal chamfer `d` of it is the plane `x + y + 2 z = c(d)` through its two
//! rails (each `d` into its face from the edge), and the body left is the pyramid cut by that
//! plane: a polytope whose volume is summed here from the planes alone.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

/// The pin's `create_pyramid(origin, 20, 10)` and its apex edge towards `(10, 10, 0)`.
fn pyramid() -> (Brep, EdgeId) {
    let c = [
        p(10.0, 10.0, 0.0),
        p(-10.0, 10.0, 0.0),
        p(-10.0, -10.0, 0.0),
        p(10.0, -10.0, 0.0),
        p(0.0, 0.0, 10.0),
    ];
    let rings: [&[usize]; 5] = [
        &[3, 2, 1, 0],
        &[0, 1, 4],
        &[1, 2, 4],
        &[2, 3, 4],
        &[3, 0, 4],
    ];
    let body = scx_make::polyhedron(&c, &rings, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body;
    let e = edge_at(&body, p(5.0, 5.0, 5.0));
    (body, e)
}

fn chamfer_with(body: &Brep, e: EdgeId, d: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }];
    blend_with(body, &asks, &BlendOptions::default(), &mut cx).map(|b| b.done.body)
}

/// The volume of the polytope `n · x <= c` over `planes` (bounded): its vertices the feasible
/// points three planes meet in; each face the vertices on its plane, ordered about their
/// centre, a pyramid's base to the vertices' centre.
fn polytope_volume(planes: &[(Vec3, f64)]) -> f64 {
    let planes: Vec<(Vec3, f64)> = planes
        .iter()
        .map(|(n, c)| {
            let l = n.length();
            (*n * (1.0 / l), c / l)
        })
        .collect();
    let det = |a: Vec3, b: Vec3, c: Vec3| a.dot(b.cross(c));
    let mut verts: Vec<Vec3> = Vec::new();
    for i in 0..planes.len() {
        for j in i + 1..planes.len() {
            for k in j + 1..planes.len() {
                let ((a, ca), (b, cb), (c, cc)) = (planes[i], planes[j], planes[k]);
                let d = det(a, b, c);
                if d.abs() < 1e-12 {
                    continue;
                }
                let x = (b.cross(c) * ca + c.cross(a) * cb + a.cross(b) * cc) * (1.0 / d);
                let inside = planes.iter().all(|(n, c)| n.dot(x) <= c + 1e-9);
                if inside && !verts.iter().any(|w| (*w - x).length() < 1e-9) {
                    verts.push(x);
                }
            }
        }
    }
    let centre = verts.iter().fold(v(0.0, 0.0, 0.0), |s, q| s + *q) * (1.0 / verts.len() as f64);
    let mut total = 0.0;
    for (n, c) in &planes {
        let on: Vec<Vec3> = verts
            .iter()
            .copied()
            .filter(|q| (n.dot(*q) - c).abs() < 1e-9)
            .collect();
        if on.len() < 3 {
            continue;
        }
        let m = on.iter().fold(v(0.0, 0.0, 0.0), |s, q| s + *q) * (1.0 / on.len() as f64);
        let u = (on[0] - m) * (1.0 / (on[0] - m).length());
        let w = n.cross(u);
        let mut ring = on.clone();
        ring.sort_by(|a, b| {
            let ta = fmath::atan2((*a - m).dot(w), (*a - m).dot(u));
            let tb = fmath::atan2((*b - m).dot(w), (*b - m).dot(u));
            ta.total_cmp(&tb)
        });
        let mut area = 0.0;
        for i in 0..ring.len() {
            let (a, b) = (ring[i] - m, ring[(i + 1) % ring.len()] - m);
            area += n.dot(a.cross(b)) / 2.0;
        }
        total += area.abs() * (c - n.dot(centre)).abs() / 3.0;
    }
    total
}

/// The pyramid cut by its apex edge's equal chamfer `d`: the chamfer's plane is the two
/// faces' unit normals summed, `(0, 1, 1) + (1, 0, 1)` over `sqrt 2`, through the rail `d`
/// into `y + z = 10` from the edge (the edge's point `(10, 10, 0)` moved `d` along the face,
/// square to the edge, towards the far corner `(-10, 10, 0)`).
fn cut_volume(d: f64) -> f64 {
    let (e0, apex, far) = (v(10.0, 10.0, 0.0), v(0.0, 0.0, 10.0), v(-10.0, 10.0, 0.0));
    let t = (apex - e0) * (1.0 / (apex - e0).length());
    let off = far - e0 - t * (far - e0).dot(t);
    let rail = e0 + off * (d / off.length());
    let n = v(1.0, 1.0, 2.0);
    let planes = [
        (v(0.0, 0.0, -1.0), 0.0),
        (v(0.0, 1.0, 1.0), 10.0),
        (v(-1.0, 0.0, 1.0), 10.0),
        (v(0.0, -1.0, 1.0), 10.0),
        (v(1.0, 0.0, 1.0), 10.0),
        (n, n.dot(rail)),
    ];
    polytope_volume(&planes)
}

fn checked_volume(b: &Brep) -> f64 {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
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

/// The pin builds the apex chamfer at 15 (volume 1333.333 to 420.867197261): its rails run off
/// their triangles past the apex, across the side edges there, and the corner of four edges
/// there is trimmed by the chamfer's plane. scx builds it so in Prove and Sample, the volume
/// the planes' polytope's: at 15 each rail reaches the other end face's plane first, so no
/// one face ends it and the region runs on past the apex (`crease::short_face`'s crossed
/// order). At 8 and 12 it built before this.
#[test]
fn a_pyramid_apex_chamfer_past_its_faces_cuts_the_apex_off() {
    let (body, e) = pyramid();
    assert!((cut_volume(0.0) - 4000.0 / 3.0).abs() < 1e-9);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for d in [8.0, 12.0, 15.0] {
            let got = chamfer_with(&body, e, d, proofs)
                .unwrap_or_else(|err| panic!("{proofs:?} {d}: {err:?}"));
            // the base, the four triangles cut and the chamfer's plane
            assert_eq!(got.faces().count(), 6, "{proofs:?} {d}");
            let vol = checked_volume(&got);
            let truth = cut_volume(d);
            assert!(
                (vol - truth).abs() < 1e-6 * truth,
                "{proofs:?} {d}: {vol} vs {truth}"
            );
        }
    }
    // the pin's volume at 15
    assert!((cut_volume(15.0) - 420.867197261).abs() < 1e-6);
}
