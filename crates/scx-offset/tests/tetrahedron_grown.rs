// Written for solidcorex. Apache-2.0.
//! A regular tetrahedron grown by 1 with round joins, and filleted r 1 on all six edges
//! (SolidCraft's `a_regular_tetrahedron_grown_keeps_tight_edges_at_its_corner_balls` and
//! `a_regular_tetrahedron_filleted_on_every_edge_is_the_inner_one_grown`, row PF5714; the
//! pin's fix for them is its corner ball's generator run past the far side's reach).
//!
//! Corners `(3, 3, 3)`, `(3, -3, -3)`, `(-3, 3, -3)`, `(-3, -3, 3)`, edge `e = 6 sqrt 2`.
//! Each corner ball is a spherical triangle whose sides span `acos(-1/3)`, 109.47 degrees,
//! past a quarter turn: the middle of a side lies 125.26 degrees from the opposite corner, so
//! a ball revolved from a corner's meridian must reach that far or the side's trim leaves the
//! sphere. **Steiner** (convex bodies, grown by `d`): `V = V0 + S d + (6 e th / 2) d^2 +
//! 4 pi d^3 / 3`, `A = S + 6 e th d + 4 pi d^2`, with `V0 = e^3 / (6 sqrt 2)`,
//! `S = sqrt 3 e^2` and `th = pi - acos(1/3)` the turn across each edge. The filleted body is
//! the tetrahedron of inradius `sqrt 3 - 1` (edge `e (1 - 1 / sqrt 3)`) grown by 1: every point
//! more than 1 inside the tetrahedron of inradius `sqrt 3` lies in it.
//!
//! Each body checks clean at the full scope, holds Steiner's volume and area to 1e-9, and
//! every edge and vertex lies within the body's resolution (no recorded accuracy past it):
//! the pin's broken balls had trims 0.27 off the sphere and edges of tolerance 1.1 mm.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_offset::{Join, offset_sheet};
use scx_surface::blend::Section;

const CORNERS: [[f64; 3]; 4] = [
    [3.0, 3.0, 3.0],
    [3.0, -3.0, -3.0],
    [-3.0, 3.0, -3.0],
    [-3.0, -3.0, 3.0],
];

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The tetrahedron: each face the three corners other than one, turned to face out (its
/// centroid is the origin, so a face's normal points away from it).
fn tetrahedron() -> Brep {
    let p: Vec<Point3> = CORNERS
        .iter()
        .map(|c| Point3::new(c[0], c[1], c[2]))
        .collect();
    let rings: Vec<[usize; 3]> = (0..4)
        .map(|skip| {
            let [a, b, c]: [usize; 3] = (0..4)
                .filter(|&i| i != skip)
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            let n = (p[b] - p[a]).cross(p[c] - p[a]);
            let mid = (p[a].to_vec() + p[b].to_vec() + p[c].to_vec()) / 3.0;
            if n.dot(mid) > 0.0 {
                [a, b, c]
            } else {
                [a, c, b]
            }
        })
        .collect();
    scx_make::polyhedron(&p, &rings, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// Steiner's volume and area of the regular tetrahedron of edge `e` grown by 1.
fn steiner(e: f64) -> (f64, f64) {
    let th = PI - fmath::acos(1.0 / 3.0);
    let s0 = 3.0_f64.sqrt() * e * e;
    let v0 = e * e * e / (6.0 * 2.0_f64.sqrt());
    (
        v0 + s0 + 3.0 * e * th + 4.0 * PI / 3.0,
        s0 + 6.0 * e * th + 4.0 * PI,
    )
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// `body` checks clean at the full scope, holds `want` (volume, area) to 1e-9, and records no
/// edge or vertex accuracy past its resolution.
fn tight(body: &Brep, want: (f64, f64), what: &str) {
    let full = with_cx(|cx| scx_check::check(body, cx, Scope::Full)).unwrap();
    assert_eq!(full.class, Class::Solid, "{what}: {full:?}");
    assert!(full.is_clean(), "{what}: {full:?}");
    let acc = RelAccuracy::new(1e-12).unwrap();
    let v = volume(
        body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let a = area(
        body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(rel(v, want.0) < 1e-9, "{what}: V {v} vs {}", want.0);
    assert!(rel(a, want.1) < 1e-9, "{what}: A {a} vs {}", want.1);
    let res = body.resolution().zone().mm();
    let worst_edge = body
        .edges()
        .filter_map(|e| e.accuracy().map(|r| r.acc.length().mm()))
        .fold(0.0, f64::max);
    assert!(
        worst_edge <= res,
        "{what}: an edge's accuracy grew to {worst_edge}"
    );
    let worst_vertex = body
        .vertices()
        .filter_map(|v| v.accuracy().map(|r| r.acc.length().mm()))
        .fold(0.0, f64::max);
    assert!(
        worst_vertex <= res,
        "{what}: a vertex's accuracy grew to {worst_vertex}"
    );
}

#[test]
fn a_regular_tetrahedron_grown_keeps_tight_edges_at_its_corner_balls() {
    let tet = tetrahedron();
    let done = with_cx(|cx| offset_sheet(&tet, Length::from_mm(1.0), Join::Round, cx)).unwrap();
    // four planes, six edge tubes, four corner balls
    assert_eq!(done.body.faces().count(), 14);
    tight(&done.body, steiner(6.0 * 2.0_f64.sqrt()), "grown");
}

#[test]
fn a_regular_tetrahedron_filleted_on_every_edge_is_the_inner_one_grown() {
    let tet = tetrahedron();
    let edges: Vec<EdgeId> = tet.edges().map(scx_brep::Edge::id).collect();
    assert_eq!(edges.len(), 6);
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    }];
    let out = with_cx(|cx| blend_with(&tet, &asks, &BlendOptions::default(), cx)).unwrap();
    let e = 6.0 * 2.0_f64.sqrt() * (1.0 - 1.0 / 3.0_f64.sqrt());
    tight(&out.done.body, steiner(e), "filleted");
}
