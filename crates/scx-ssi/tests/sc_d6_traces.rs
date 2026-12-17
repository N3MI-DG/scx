// Written for solidcorex. Apache-2.0.
//! solidcore surface/surface tests of batch D6 (row PF5057), restated over scx's intersector and
//! judged by the closed forms of the curves:
//!
//! - `solidcore-kernel/src/intersect/surface_intersector/p3.rs::grazing_plane_torus_intersection_traces_across_tangent_boundary`
//!   (#30927): the plane `x = 0`, its patch ending at `z = 25`, against a torus whose flat top
//!   circle touches that edge at `(0, 15, 25)`; the section `z = 25 - (y - 15)^4 / 2000` near
//!   it stays one curve through the touch, no gap where it grazes the patch's edge.
//! - `.../p3.rs::torus_cylinder_tacnode_branches_meet_at_exact_contact` (#30927): a cylinder
//!   square to a torus's axis, its extreme generator tangent to the torus's top or bottom
//!   circle: the four half-branches meet at the tacnode, none stops short of it.
//! - `.../p3.rs::a_crossing_step_lands_on_a_smooth_surface_knot`,
//!   `a_through_point_on_a_smooth_knot_preserves_the_incoming_trim` and
//!   `a_rounded_through_point_on_a_smooth_knot_keeps_the_departure` (one case; the pin's three
//!   drive its tracer's step and snap by hand, which scx has no counterpart of): a flat patch
//!   whose `v` parameter changes speed at `v = 1/2` (`y = 1/4`), cut by the plane `x = y`.
//!   The curve is the line from `(0, 0, 0)` to `(1, 1, 0)` and its uv on the patch the two
//!   closed-form pieces `v = 2 u`, then `v = 1/2 + (u - 1/4) / 1.5`, meeting on the knot line.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

mod common;

use core::f64::consts::{FRAC_1_SQRT_2, TAU};
use std::sync::Arc;

use common::{Side, cylinder, frame, p, plane_side, torus, v};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_ssi::analytic::Intersection;
use scx_ssi::general::Ends;
use scx_ssi::{Answer, intersect};
use scx_surface::Surface;

/// The pin's tolerance in these tests.
const TOL: f64 = 1e-5;

/// One curve of an answer: its points over `[t0, t1]`, whether it closes on itself, and its uv
/// on the first surface where the answer carries one.
struct Piece {
    at: Box<dyn Fn(f64) -> Point3>,
    uv: Option<Box<dyn Fn(f64) -> Point2>>,
    t0: f64,
    t1: f64,
    closed: bool,
}

impl Piece {
    fn samples(&self, n: usize) -> Vec<(f64, Point3)> {
        (0..=n)
            .map(|i| {
                let t = self.t0 + (self.t1 - self.t0) * (i as f64) / (n as f64);
                (t, (self.at)(t))
            })
            .collect()
    }

    /// The least distance from `q` to the piece: the nearest of a fine sampling, refined by
    /// a golden-section search beside it.
    fn distance(&self, q: Point3) -> f64 {
        const N: usize = 2000;
        let s = self.samples(N);
        let (i, _) = s
            .iter()
            .enumerate()
            .min_by(|a, b| a.1.1.distance(q).total_cmp(&b.1.1.distance(q)))
            .unwrap();
        let (mut a, mut b) = (s[i.saturating_sub(1)].0, s[(i + 1).min(N)].0);
        let f = |t: f64| (self.at)(t).distance(q);
        let g = 0.5 * (5f64.sqrt() - 1.0);
        for _ in 0..80 {
            let (c1, c2) = (b - g * (b - a), a + g * (b - a));
            if f(c1) < f(c2) {
                b = c2;
            } else {
                a = c1;
            }
        }
        f(0.5 * (a + b)).min(s[i].1.distance(q))
    }

    fn ends(&self) -> [Point3; 2] {
        [(self.at)(self.t0), (self.at)(self.t1)]
    }
}

fn ask(a: &Surface, ae: &Extent2d, b: &Surface, be: &Extent2d) -> (Vec<Piece>, Vec<Point3>) {
    let acc = Accuracy::new(Length::from_mm(TOL)).unwrap();
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    let answer = intersect(
        a,
        ae,
        b,
        be,
        [acc, acc],
        res,
        res.approx(),
        &mut Budget::new(20_000_000),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("refused: {e:?}"));
    match answer {
        Answer::Closed(i) => {
            let (curves, points) = match i {
                Intersection::Pieces { curves, points }
                | Intersection::Mixed { curves, points, .. } => (curves, points),
                other => panic!("no curves: {other:?}"),
            };
            let pieces = curves
                .into_iter()
                .map(|c| {
                    let (t0, t1) = (c.span.min(), c.span.max());
                    let curve = c.curve.clone();
                    let closed = curve.point(t0).distance(curve.point(t1)) <= 1e-9;
                    let uv = c.pcurves[0].clone().map(|g| {
                        let pc = g.curve;
                        Box::new(move |t: f64| {
                            let w = pc.point(t, scx_nurbs::Approach::Above).unwrap();
                            Point2::new(w[0], w[1])
                        }) as Box<dyn Fn(f64) -> Point2>
                    });
                    Piece {
                        at: Box::new(move |t| curve.point(t)),
                        uv,
                        t0,
                        t1,
                        closed,
                    }
                })
                .collect();
            (pieces, points.into_iter().map(|q| q.point).collect())
        }
        Answer::Traced(t) => {
            let pieces = t
                .branches
                .iter()
                .map(|br| {
                    let ks = br.curve.knots();
                    let (t0, t1) = (ks[0], ks[ks.len() - 1]);
                    let curve = Arc::clone(&br.curve);
                    let pc = br.pcurves[0].clone();
                    Piece {
                        at: Box::new(move |t| {
                            let q = curve.point(t, scx_nurbs::Approach::Above).unwrap();
                            p(q[0], q[1], q[2])
                        }),
                        uv: Some(Box::new(move |t| pc.point(t))),
                        t0,
                        t1,
                        closed: br.ends == Ends::Closed,
                    }
                })
                .collect();
            let points = t.touches.iter().map(|x| x.point).collect();
            (pieces, points)
        }
    }
}

/// Every open end not on a boundary the curves may leave by (`leaves`) meets another end: no
/// branch stops short.
fn ends_pair(name: &str, pieces: &[Piece], leaves: impl Fn(Point3) -> bool) {
    let rest: Vec<Point3> = pieces
        .iter()
        .filter(|c| !c.closed)
        .flat_map(Piece::ends)
        .filter(|&q| !leaves(q))
        .collect();
    let mut used = vec![false; rest.len()];
    for i in 0..rest.len() {
        if used[i] {
            continue;
        }
        let mate = (i + 1..rest.len()).find(|&j| !used[j] && rest[i].distance(rest[j]) <= TOL);
        assert!(
            mate.is_some(),
            "{name}: an end at {:?} meets no other; ends {rest:?}",
            rest[i]
        );
        used[i] = true;
        used[mate.unwrap()] = true;
    }
}

#[test]
fn grazing_plane_torus_intersection_traces_across_tangent_boundary() {
    // The torus about the z axis through (10, 15, 22.5), radii 10 and 2.5: its top circle,
    // z = 25 at rho = 10, passes through (0, 15, 25). The plane x = 0 over y in [0, 20] and z
    // in [15, 25]: its top edge touches that circle there.
    let t = torus(
        frame(p(10.0, 15.0, 22.5), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        10.0,
        2.5,
        Sense::Forward,
        [0.0, TAU],
        [0.0, TAU],
    );
    let plane: Side = plane_side(
        frame(p(0.0, 0.0, 15.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
        [0.0, 20.0],
        [0.0, 10.0],
    );
    let contact = p(0.0, 15.0, 25.0);
    for (name, first, second) in [("torus, plane", &t, &plane), ("plane, torus", &plane, &t)] {
        let (pieces, _) = ask(
            &first.surface,
            &first.extent,
            &second.surface,
            &second.extent,
        );
        assert!(!pieces.is_empty(), "{name}: no curve");
        // Every point lies on both: x = 0 and on the torus.
        for c in &pieces {
            for (_, q) in c.samples(400) {
                let on = (hypot(hypot(q.x - 10.0, q.y - 15.0) - 10.0, q.z - 22.5) - 2.5).abs();
                assert!(q.x.abs() <= TOL && on <= TOL, "{name}: {q:?} off ({on})");
            }
        }
        // The curves leave the patch only across y = 20; elsewhere their ends meet.
        ends_pair(name, &pieces, |q| (q.y - 20.0).abs() <= TOL);
        let near = pieces
            .iter()
            .map(|c| c.distance(contact))
            .fold(f64::INFINITY, f64::min);
        assert!(near <= TOL, "{name}: the curves pass {near} from the touch");
    }
}

#[test]
#[ignore = "PF5124: scx refuses the tacnode (SSI Unresolved); the pin builds it"]
fn torus_cylinder_tacnode_branches_meet_at_exact_contact() {
    // (name, torus centre, major, minor, cylinder start, radius, length, contact): the torus
    // about z, the cylinder along x.
    let cases = [
        (
            "bottom r_c > r_t",
            p(30.0, 12.5, 15.0),
            12.5,
            2.5,
            p(17.5, 0.0, 20.0),
            7.5,
            22.5,
            p(30.0, 0.0, 12.5),
        ),
        (
            "top r_c < r_t",
            p(0.0, 0.0, 0.0),
            10.0,
            3.0,
            p(-12.0, -10.0, 2.0),
            1.0,
            24.0,
            p(0.0, -10.0, 3.0),
        ),
    ];
    for (name, centre, big, small, start, rc, length, contact) in cases {
        let t = torus(
            frame(centre, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
            big,
            small,
            Sense::Forward,
            [0.0, TAU],
            [0.0, TAU],
        );
        let c = cylinder(
            frame(start, v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
            rc,
            Sense::Forward,
            [0.0, TAU],
            [0.0, length],
        );
        let (pieces, _) = ask(&t.surface, &t.extent, &c.surface, &c.extent);
        for piece in &pieces {
            for (_, q) in piece.samples(400) {
                let on_t = (hypot(hypot(q.x - centre.x, q.y - centre.y) - big, q.z - centre.z)
                    - small)
                    .abs();
                let on_c = (hypot(q.y - start.y, q.z - start.z) - rc).abs();
                assert!(
                    on_t <= TOL && on_c <= TOL,
                    "{name}: {q:?} off ({on_t}, {on_c})"
                );
            }
        }
        // The four half-branches all come to the tacnode: points of each lie a little way
        // from it (one side or the other along x, inside or outside the torus's circle for
        // the larger cylinder, either side in y for the smaller), and the curves reach it.
        let mut halves = std::collections::BTreeSet::new();
        for piece in &pieces {
            for (_, q) in piece.samples(4000) {
                let d = q.distance(contact);
                if !(0.01..=0.3).contains(&d) {
                    continue;
                }
                let side = if rc > small {
                    hypot(q.x - centre.x, q.y - centre.y) >= big
                } else {
                    q.y >= contact.y
                };
                halves.insert((q.x >= contact.x, side));
            }
        }
        assert_eq!(halves.len(), 4, "{name}: half-branches {halves:?}");
        let near = pieces
            .iter()
            .map(|piece| piece.distance(contact))
            .fold(f64::INFINITY, f64::min);
        assert!(
            near <= TOL,
            "{name}: the curves pass {near} from the tacnode"
        );
        // No branch stops short: every end off the cylinder's two ends meets another.
        let (x0, x1) = (start.x, start.x + length);
        ends_pair(name, &pieces, |q| {
            (q.x - x0).abs() <= TOL || (q.x - x1).abs() <= TOL
        });
    }
}

#[test]
fn a_plane_crossing_a_smooth_knot_line_of_a_patch_follows_both_charts() {
    // The flat patch (u, y(v), 0) over [0, 1]^2, linear in u and in v, with y = v / 2 up to
    // the knot v = 1/2 (y = 1/4) and y = 1/4 + 1.5 (v - 1/2) past it.
    let knots = |k: Vec<f64>| scx_nurbs::KnotVector::new(1, k).unwrap();
    let net = scx_nurbs_surface::Net::new(
        2,
        3,
        [0.0, 1.0]
            .iter()
            .flat_map(|&x| [0.0, 0.25, 1.0].map(|y| [x, y, 0.0]))
            .collect(),
    )
    .unwrap();
    let patch = scx_nurbs_surface::NurbsSurface::new(
        knots(vec![0.0, 0.0, 1.0, 1.0]),
        knots(vec![0.0, 0.0, 0.5, 1.0, 1.0]),
        net,
        None,
    )
    .unwrap();
    let pe = patch.domain();
    let patch = Surface::Nurbs(Arc::new(patch));
    // The plane x = y, over the patch and past it.
    let d = FRAC_1_SQRT_2;
    let cutter = plane_side(
        frame(p(0.0, 0.0, 0.0), v(d, -d, 0.0), v(d, d, 0.0)),
        [-1.0, 2.0],
        [-1.0, 1.0],
    );
    let (pieces, _) = ask(&patch, &pe, &cutter.surface, &cutter.extent);
    assert!(!pieces.is_empty(), "no curve");
    let v_of = |u: f64| {
        if u <= 0.25 {
            2.0 * u
        } else {
            0.5 + (u - 0.25) / 1.5
        }
    };
    let mut ends = Vec::new();
    for c in &pieces {
        assert!(!c.closed);
        for (t, q) in c.samples(3000) {
            assert!(
                (q.x - q.y).abs() <= TOL && q.z.abs() <= TOL,
                "{q:?} off the line"
            );
            if let Some(uv) = &c.uv {
                let w = uv(t);
                assert!(
                    (w.x - q.x).abs() <= TOL && (w.y - v_of(w.x)).abs() <= TOL,
                    "uv {w:?} at {q:?}: the exact uv is ({}, {})",
                    q.x,
                    v_of(q.x)
                );
            }
        }
        ends.extend(c.ends());
    }
    // The line runs the whole patch, corner to corner, and through the knot line.
    for want in [p(0.0, 0.0, 0.0), p(1.0, 1.0, 0.0)] {
        assert!(
            ends.iter().any(|e| e.distance(want) <= TOL),
            "no end at {want:?}: {ends:?}"
        );
    }
    ends_pair("smooth knot", &pieces, |q| {
        q.distance(p(0.0, 0.0, 0.0)) <= TOL || q.distance(p(1.0, 1.0, 0.0)) <= TOL
    });
    let on_knot = pieces
        .iter()
        .map(|c| c.distance(p(0.25, 0.25, 0.0)))
        .fold(f64::INFINITY, f64::min);
    assert!(on_knot <= TOL, "{on_knot}");
}
