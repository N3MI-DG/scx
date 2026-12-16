// Written for solidcorex. Apache-2.0.
//! SolidCraft G17 [207]/[209] (PF4710): a hole picked on a round bar (r 10, h 40, its seam at
//! SolidCraft's 0.6131 rad) lands on the display mesh, and the pick must lie within
//! SolidCraft's curved-face band (0.025 mm) of the cylinder. The pin sizes the body by its
//! vertices and three points along each edge (46.2 mm here, [`Brep::span`]) and meshes at a
//! thousandth of that. Measured on this branch: the pick lies 0.0089 mm deep at the pin's
//! size and 0.0208 mm at the grown box's (56.15 mm), whose coarser mesh left little room
//! under the band (0.054 mm before PF4652's dyadic circle counts).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{cos, sin_cos};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{MeshTolerance, display_plan};
use scx_testkit::bodies::made::cylinder;

/// Where SolidCraft's primitives start their circles (radians from the frame's x axis).
const SEAM_ANGLE: f64 = 0.6131;
/// SolidCraft's band round a curved face within which a picked point is on it (mm).
const CURVED_FACE_BAND: f64 = 0.025;

fn bar() -> Brep {
    let (s, c) = sin_cos(SEAM_ANGLE);
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    cylinder(
        &frame,
        Length::from_mm(10.0),
        Length::from_mm(40.0),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The bar's display plan at a size of `size` under `proofs`.
fn plan(body: &Brep, size: f64, proofs: Proofs) -> scx_tess::TessPlan {
    let spec = MeshTolerance::display(size * 1e-3)
        .spec(size, body.resolution())
        .unwrap();
    display_plan(body, &spec, proofs, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .0
}

/// The nearest hit of the ray from `o` along `d` on the plan's mesh at a size of `size`.
fn pick(body: &Brep, size: f64, o: Point3, d: Vec3) -> Point3 {
    pick_in(body, size, Proofs::Prove, o, d)
}

/// [`pick`] on the plan under `proofs`.
fn pick_in(body: &Brep, size: f64, proofs: Proofs, o: Point3, d: Vec3) -> Point3 {
    let plan = plan(body, size, proofs);
    let m = plan.mesh();
    let mut best = f64::INFINITY;
    for t in &m.triangles {
        let [a, b, c] = t.map(|i| m.positions[i as usize]);
        let (e1, e2) = (b - a, c - a);
        let p = d.cross(e2);
        let det = e1.dot(p);
        if det.abs() < 1e-14 {
            continue;
        }
        let s = o - a;
        let (u, q) = (s.dot(p) / det, s.cross(e1));
        let (v, along) = (d.dot(q) / det, e2.dot(q) / det);
        if u >= 0.0 && v >= 0.0 && u + v <= 1.0 && along > 0.0 {
            best = best.min(along);
        }
    }
    assert!(best.is_finite(), "the ray misses the mesh");
    o + d * best
}

#[test]
fn the_bar_is_the_pins_size() {
    let body = bar();
    // Its vertices (on the seam) and quarter points span 2 r cos(seam) across x and y.
    let across = 2.0 * 10.0 * cos(SEAM_ANGLE);
    let want = (2.0 * across * across + 40.0 * 40.0).sqrt();
    assert!(
        (body.span() - want).abs() < 1e-9,
        "{} against {want}",
        body.span()
    );
    assert!((want - 46.2).abs() < 0.05, "{want}");
}

#[test]
fn a_pick_on_the_round_bar_lies_within_the_band_of_its_face() {
    let body = bar();
    let hit = pick(
        &body,
        body.span(),
        Point3::new(0.0, -100.0, 20.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let deep = 10.0 - (hit.x * hit.x + hit.y * hit.y).sqrt();
    assert!(
        deep <= CURVED_FACE_BAND,
        "the pick lies {deep} mm inside the face"
    );
}

/// PF4723: a sampled display plan fills the bar's flat ends as the pin's display does (its
/// flat fill: the boundary's constrained Delaunay refined to 15 degrees, the boundary kept,
/// at most as many inner points as boundary points). The pin's plan of this bar (read off by
/// a probe): 1422 triangles, the wall 56 x 11 x 2 = 1232, the ends 94 and 96. scx's refinement
/// visits triangles in its own order, so an end may differ by a few (96 and 98 when written).
/// A proved plan keeps each end its boundary's triangulation alone (62 triangles each when
/// written: Prove places its own boundary points).
#[test]
fn a_sampled_plan_fills_the_bars_ends_as_the_pins() {
    let body = bar();
    let size = body.span();
    let per_face = |p: &scx_tess::TessPlan| {
        let mut per = std::collections::BTreeMap::<scx_tess_model::FaceIndex, usize>::new();
        for f in &p.mesh().face_of {
            *per.entry(*f).or_default() += 1;
        }
        per.into_values().collect::<Vec<_>>()
    };
    let sampled = per_face(&plan(&body, size, Proofs::Sample));
    assert_eq!(sampled.len(), 3, "{sampled:?}");
    assert_eq!(sampled[0], 1232, "the wall: {sampled:?}");
    for (end, pin) in [(sampled[1], 94), (sampled[2], 96)] {
        assert!(end.abs_diff(pin) <= 4, "an end has {end}, the pin's {pin}");
    }
    let proved = per_face(&plan(&body, size, Proofs::Prove));
    assert!(
        proved[1] < sampled[1] && proved[2] < sampled[2],
        "{proved:?}"
    );
}
