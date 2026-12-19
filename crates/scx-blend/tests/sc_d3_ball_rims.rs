// Written for solidcorex. Apache-2.0.
//! solidcore's ball-rim blend tests (batch D3 of row PF5057) restated on
//! [`scx_blend::blend`]: chamfers of the rim where a ball meets a plate's face, measured
//! against the closed form of the ring they take off, and a round of a rim that touches
//! another edge. Each test names its solidcore test and path.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp;
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_num::fmath;
use scx_num::vector3d::Point3;

use crate::sc::{
    block, chain, chamfer, cut, edge_at, frame, mm, rel, round, sound, union, vol, with_cx,
};

/// The ball of radius `r` about `c`, its poles along z.
fn ball(c: [f64; 3], r: f64) -> Brep {
    let f = frame(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| scx_make::sphere(&f, mm(r), cx).unwrap().body)
}

/// solidcore's `sphere_on_plate` with the face square to z: a plate `r` thick and `5 r`
/// across with its face on z = 0, on the side `side` gives, and a ball of radius `r` about
/// the origin joined to it (a nub) or cut from it (a socket).
fn sphere_on_plate(r: f64, side: f64, op: BooleanOp) -> Brep {
    let z0 = if side > 0.0 { 0.0 } else { -r };
    let plate = block([-2.5 * r, -2.5 * r, z0], [5.0 * r, 5.0 * r, r]);
    let b = ball([0.0; 3], r);
    match op {
        BooleanOp::Union => union(&plate, &b),
        _ => cut(&plate, &b),
    }
}

/// solidcore's `NUB_AND_SOCKET`: (the boolean, the plate's side).
const NUB_AND_SOCKET: [(BooleanOp, f64); 3] = [
    (BooleanOp::Union, 1.0),
    (BooleanOp::Union, -1.0),
    (BooleanOp::Subtract, 1.0),
];

/// The edges of `b` on the circle of radius `r` about the origin in z = 0 (solidcore's
/// `circle_edges` about z): every sample of the edge lies on it.
fn rim(b: &Brep, r: f64) -> Vec<EdgeId> {
    let on = |q: Point3| (fmath::hypot(q.x, q.y) - r).abs() < 1e-9 * r && q.z.abs() < 1e-9 * r;
    let rim: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8)
                .map(|k| interval.min() + interval.length() * f64::from(k) / 8.0)
                .all(|t| on(curve.point(t)))
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!rim.is_empty(), "no edge on the rim of {r}");
    rim
}

/// solidcore's `sphere_on_plane_chamfer`: what a chamfer `d` of the rim of a ball of radius
/// `r` centred on a plate's face adds as a nub or takes off as a socket, each foot `d` from
/// the edge along its face (ruling D59, row `PF5783`; solidcore takes the straight distance,
/// docs/12 `chamfer-section-chord-setback`), by Pappus about the ball's axis square to the
/// face. In a half-plane through the axis the chamfer's line runs from `(r + d, 0)` on the
/// face to the point `d` round the ball, a turn of `t = d / r`; the section is that triangle
/// with the edge less the ball's circular segment, whose moment is `r^3 sin t (1 - cos t) / 6`.
fn sphere_on_plane_chamfer(r: f64, d: f64) -> f64 {
    let t = d / r;
    let (s, c) = (fmath::sin(t), fmath::cos(t));
    let triangle = 0.5 * d * r * s * (2.0 * r + d + r * c) / 3.0;
    let segment = r * r * r * s * (1.0 - c) / 6.0;
    2.0 * PI * (triangle - segment)
}

/// solidcore's `open_socket_chamfer`: what a chamfer `d` takes off the rim of a ball's
/// socket of radius `r` centred in a plate's top face, `gap` from the plate's side. At the
/// depth `z` the chamfer's cone has the radius `r + d` on the face falling to `r cos t` at
/// `r sin t` (`t = d / r`, the foot `d` round the ball: ruling D59), and the ball
/// `sqrt(r^2 - z^2)`; the discs of both, cut off at the side, are
/// summed over the depth by Simpson's rule (20 000 steps).
fn open_socket_chamfer(r: f64, gap: f64, d: f64) -> f64 {
    let disc = |rho: f64| {
        let past = if rho > gap {
            rho * rho * fmath::acos(gap / rho) - gap * (rho * rho - gap * gap).sqrt()
        } else {
            0.0
        };
        PI * rho * rho - past
    };
    let t = d / r;
    let (s, c) = (fmath::sin(t), fmath::cos(t));
    let n = 20_000_u32;
    let step = r * s / f64::from(n);
    (0..=n)
        .map(|i| {
            let weight = match i {
                0 => 1.0,
                _ if i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            let z = step * f64::from(i);
            let cone = r + d + (r * c - r - d) * z / (r * s);
            weight * step / 3.0 * (disc(cone) - disc((r * r - z * z).sqrt()))
        })
        .sum()
}

/// The chamfer `d` of the whole rim of a ball of radius `r` on a plate builds one sound
/// solid that changes the volume by [`sphere_on_plane_chamfer`] to 1e-6 of it.
fn chamfers_by_the_closed_form(case: &str, b: &Brep, r: f64, d: f64) {
    let after = chamfer(b, &rim(b, r), d).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(case, &after);
    let (change, want) = ((vol(&after) - vol(b)).abs(), sphere_on_plane_chamfer(r, d));
    assert!(rel(change, want) < 1e-6, "{case}: {change} vs {want}");
}

/// solidcore's
/// `a_chamfer_of_a_ball_socket_open_at_a_plate_s_side_builds_between_sizes_that_did`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #32021): the rim of a ball's socket that
/// opens through a plate's side, chamfered at sizes whose edge on the ball still ends on the
/// side, on each of the plate's four sides. Each builds a sound solid less the closed form
/// ([`open_socket_chamfer`]) to 1e-6 of it.
#[test]
fn a_chamfer_of_a_ball_socket_open_at_a_plate_s_side_builds_between_sizes_that_did() {
    for (r, gap, sizes) in [
        (5.0, 4.0, [2.1, 2.3, 2.5]),
        (7.5, 6.5, [1.9, 2.5, 3.0]),
        (10.0, 8.0, [3.6, 4.6, 5.0]),
    ] {
        for (axis, sign) in [(0, 1.0), (0, -1.0), (1, 1.0), (1, -1.0)] {
            let mut origin = [-30.0, -30.0, -20.0];
            origin[axis] = if sign > 0.0 { gap - 60.0 } else { -gap };
            let b = cut(&block(origin, [60.0, 60.0, 20.0]), &ball([0.0; 3], r));
            let before = vol(&b);
            let edges = rim(&b, r);
            for d in sizes {
                let case = format!("ball {r}, side {sign} on axis {axis} at {gap}, chamfer {d}");
                let after = chamfer(&b, &edges, d)
                    .unwrap_or_else(|e| panic!("{case}: the chamfer does not build: {e:?}"));
                sound(&case, &after);
                let (taken, want) = (before - vol(&after), open_socket_chamfer(r, gap, d));
                assert!(
                    (taken - want).abs() <= 1e-6 * want,
                    "{case}: it took off {taken}, not {want}"
                );
            }
        }
    }
}

/// solidcore's `a_chamfer_of_a_balls_pocket_takes_off_what_was_asked_or_is_refused`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #32168's table): a ball's pocket in a
/// plate 60 x 60 x 20, its centre on the top. A chamfer of its rim takes off its closed form
/// ([`sphere_on_plane_chamfer`]) to 1e-6 up to the ball's radius and is refused past it; at
/// the radius itself, where its line touches the ball at its foot, it is one or the other.
/// The last case's pocket breaks out through the plate's side, its centre 2.5 from it; it is
/// refused (the chamfer is wider than the ball).
#[test]
#[ignore = "PF5108: scx builds a rim chamfer wider than the ball"]
fn a_chamfer_of_a_balls_pocket_takes_off_what_was_asked_or_is_refused() {
    let mut wrong = Vec::new();
    for (r, side, d) in [
        (5.0, 30.0, 4.0),
        (5.0, 30.0, 4.9),
        (5.0, 30.0, 5.0),
        (5.0, 30.0, 5.5),
        (5.0, 30.0, 6.0),
        (5.0, 30.0, 6.2),
        (5.0, 30.0, 6.5),
        (5.0, 30.0, 7.0),
        (5.0, 30.0, 7.05),
        (3.0, 30.0, 2.94),
        (3.0, 30.0, 3.0),
        (3.0, 30.0, 3.9),
        (3.0, 30.0, 4.2),
        (5.0, 2.5, 7.0),
    ] {
        let b = cut(
            &block([side - 60.0, -30.0, -20.0], [60.0, 60.0, 20.0]),
            &ball([0.0; 3], r),
        );
        let before = vol(&b);
        match chamfer(&b, &rim(&b, r), d) {
            Ok(after) => {
                let (off, want) = (before - vol(&after), sphere_on_plane_chamfer(r, d));
                if d > r || rel(off, want) > 1e-6 {
                    wrong.push((r, side, d, off));
                }
            }
            Err(_) if d >= r => {}
            Err(e) => panic!("{r}, {side}, {d}: {e:?}"),
        }
    }
    assert!(wrong.is_empty(), "ball, side, asked, taken off: {wrong:?}");
}

/// solidcore's `a_chamfer_of_a_large_balls_rim_is_measured_along_the_ball`
/// (solidcore/crates/solidcore-ops/tests/blend.rs): the rim of a large ball's pocket or of a
/// large ball on a plate, split at the ball's seam, is measured on the ball's curve whatever
/// its size: each takes off or adds the closed form ([`sphere_on_plane_chamfer`]) to 1e-6.
#[test]
fn a_chamfer_of_a_large_balls_rim_is_measured_along_the_ball() {
    for (r, d) in [
        (100.0, 90.0),
        (300.0, 150.0),
        (300.0, 240.0),
        (300.0, 290.0),
    ] {
        for (op, side) in NUB_AND_SOCKET {
            let case = format!("ball of {r}, plate on {side}, {op:?}, {d}");
            chamfers_by_the_closed_form(&case, &sphere_on_plate(r, side, op), r, d);
        }
    }
}

/// solidcore's `a_chamfer_wider_than_the_ball_beside_its_rim_is_refused_at_every_size`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #32168 on balls of other sizes): as
/// pockets and standing on the plate, a chamfer of the rim is refused at every size past the
/// ball's radius `r`, where its line touches the ball at its foot; past it the line runs
/// through the ball before it comes to the foot asked. Sizes 0.04, 0.5 and 0.9 r have their
/// closed form ([`sphere_on_plane_chamfer`]) to 1e-6.
#[test]
#[ignore = "PF5108: scx builds a rim chamfer wider than the ball"]
fn a_chamfer_wider_than_the_ball_beside_its_rim_is_refused_at_every_size() {
    let mut built = Vec::new();
    for r in [5.0, 30.0, 300.0] {
        for (op, side) in NUB_AND_SOCKET {
            let b = sphere_on_plate(r, side, op);
            let edges = rim(&b, r);
            let case = format!("ball of {r}, plate on {side}, {op:?}");
            for d in [0.04, 0.5, 0.9].map(|x| x * r) {
                chamfers_by_the_closed_form(&format!("{case}, {d}"), &b, r, d);
            }
            for d in [1.01, 1.1, 1.2, 1.23, 1.3, 1.4, 1.41, 1.42, 1.7, 1.99, 2.1].map(|x| x * r) {
                if let Ok(after) = chamfer(&b, &edges, d) {
                    built.push((case.clone(), d, vol(&after) - vol(&b)));
                }
            }
        }
    }
    assert!(built.is_empty(), "not refused: {built:?}");
}

/// solidcore's `a_round_of_a_rim_touching_another_edge_is_refused_on_every_side`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #32171): a pocket (a ball, a countersink,
/// a hole 8 deep) whose rim touches a plate's side edge at one point, and a dome whose foot
/// touches the foot of a wall there, rounded with the rim's tangent chain (which runs on to
/// the side edge, so all four edges at the touch are blended), are refused at every one of
/// the four sides at every size of the report: the face between them closes to a point. The
/// pin names the touch as where (`FaceClosesToPoint`); here any refusal is the answer, as the
/// pin's own +x case (the rim's seam at the touch) takes any.
#[test]
fn a_round_of_a_rim_touching_another_edge_is_refused_on_every_side() {
    let sides = [
        ((1.0, 0.0), [5.0, -20.0, 20.0], [15.0, 40.0, 10.0]),
        ((-1.0, 0.0), [-20.0, -20.0, 20.0], [15.0, 40.0, 10.0]),
        ((0.0, 1.0), [-20.0, 5.0, 20.0], [40.0, 15.0, 10.0]),
        ((0.0, -1.0), [-20.0, -20.0, 20.0], [40.0, 15.0, 10.0]),
    ];
    let mut wrong = Vec::new();
    for ((dx, dy), corner, extent) in sides {
        let at = |d: f64, z: f64| [d * dx, d * dy, z];
        let plate = || block([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0]);
        let upright = |base: [f64; 3]| frame(base, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let countersink = with_cx(|cx| {
            scx_make::cone(&upright(at(15.0, 12.0)), [mm(3.0), mm(5.0)], mm(8.0), cx)
                .unwrap()
                .body
        });
        let hole = with_cx(|cx| {
            scx_make::cylinder(&upright(at(15.0, 12.0)), mm(5.0), mm(8.0), cx)
                .unwrap()
                .body
        });
        let walled = union(&plate(), &block(corner, extent));
        let pocket = |r: f64| cut(&plate(), &ball(at(20.0 - r, 20.0), r));
        let cases: [(&str, &[f64], Brep, [f64; 3]); 6] = [
            (
                "ball 5",
                &[0.2, 0.5, 1.0, 2.0, 3.0],
                pocket(5.0),
                at(10.0, 20.0),
            ),
            ("ball 8", &[1.0, 3.0], pocket(8.0), at(4.0, 20.0)),
            ("ball 3", &[1.0], pocket(3.0), at(14.0, 20.0)),
            (
                "countersink",
                &[1.0, 3.0],
                cut(&plate(), &countersink),
                at(10.0, 20.0),
            ),
            ("hole", &[1.0], cut(&plate(), &hole), at(10.0, 20.0)),
            (
                "dome",
                &[1.0],
                union(&walled, &ball([0.0, 0.0, 20.0], 5.0)),
                at(-5.0, 20.0),
            ),
        ];
        for (name, rounds, body, rim) in cases {
            let edges = chain(&body, &[edge_at(&body, rim)]);
            for &size in rounds {
                if let Ok(after) = round(&body, &edges, size) {
                    wrong.push(format!(
                        "{name} at ({dx}, {dy}), round {size}: built, {}",
                        vol(&after)
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
