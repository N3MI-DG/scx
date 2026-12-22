// Written for solidcorex. Apache-2.0.
//! SolidCraft's `weld_stake_tests.rs`: a stake weld's cap and tapered zone, drawn along its path
//! on a 1 mm sheet and cut to the sheet and to the web under it. The zone is a tapered bar along
//! each piece of the path and a whole cone at each joint, united; where the pieces run on
//! smoothly the cone's side touches the bar's all the way down. Placing the line over the web is
//! the app's, but for what its rays meet.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::{Brep, EntityKind};
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::fmath;
use scx_planar::{Region, Segment, Sense};

use super::spot::met;
use super::{cap, line, turn};
use crate::sc_b12::{
    block, common, cut, frame, mm, near, p2, reach_box, sound, union, vol, with_cx,
};

/// The sheet's thickness, from z = 0 up; the weld goes as deep into the web as the sheet is thick.
const T: f64 = 1.0;
const W: f64 = 2.4;
const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// The zone's radius `d` below the sheet's top: 1.2 there, 0.42 at its bottom, 2 down.
fn radius(d: f64) -> f64 {
    0.5 * W - (0.5 * W - 0.175 * W) * d / (2.0 * T)
}

fn skin() -> Brep {
    block([-20.0, -20.0, 0.0], [40.0, 40.0, T])
}

/// A straight web along y, `t` thick, its top at `top`.
fn web(t: f64, top: f64) -> Brep {
    block([-t / 2.0, -15.0, -10.0], [t, 30.0, 10.0 + top])
}

/// The cap's profile across the path, on the sheet's top: 0.08 of the width high.
fn cap_height() -> f64 {
    0.08 * W
}

/// The whole section across the path at `x`, and its half at the axis `x = 0`.
fn section(cap: bool, x: f64) -> [Vec<Segment>; 2] {
    let (a, b) = (0.5 * W, 0.175 * W);
    if cap {
        let h = cap_height();
        let r = (a * a + h * h) / (2.0 * h);
        let bow = |x: f64, to: [f64; 2]| {
            let centre = p2(x, T + h - r);
            Segment::arc(centre, p2(x + a, T), p2(to[0], to[1]), Sense::Forward)
        };
        return [
            vec![line([x - a, T], [x + a, T]), bow(x, [x - a, T])],
            vec![
                line([0.0, T], [a, T]),
                bow(0.0, [0.0, T + h]),
                line([0.0, T + h], [0.0, T]),
            ],
        ];
    }
    let low = -T;
    [
        vec![
            line([x - b, low], [x + b, low]),
            line([x + b, low], [x + a, T]),
            line([x + a, T], [x - a, T]),
            line([x - a, T], [x - b, low]),
        ],
        vec![
            line([0.0, low], [b, low]),
            line([b, low], [a, T]),
            line([a, T], [0.0, T]),
            line([0.0, T], [0.0, low]),
        ],
    ]
}

/// The body whole at each of `joints`, run along the straight `legs` and, where `arc`, round the
/// z axis from +x to -x at radius 10.
fn drawn(cap: bool, joints: &[[f64; 2]], legs: &[[[f64; 2]; 2]], arc: bool) -> Brep {
    let mut bodies: Vec<Brep> = joints
        .iter()
        .map(|&[x, y]| turn([x, y, 0.0], UP, section(cap, 0.0)[1].clone()))
        .collect();
    for &[a, b] in legs {
        let d = [b[0] - a[0], b[1] - a[1]];
        let l = fmath::hypot(d[0], d[1]);
        let t = d.map(|v| v / l);
        // x across the path and y up, so z runs along it
        let f = frame([a[0], a[1], 0.0], [t[0], t[1], 0.0], [-t[1], t[0], 0.0]);
        bodies.push(with_cx(|cx| {
            let outline = section(cap, 0.0)[0].clone();
            let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
            extrude(&region, &f, Span::new(mm(0.0), mm(l)), cx)
                .unwrap()
                .body
        }));
    }
    if arc {
        let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        bodies.push(with_cx(|cx| {
            let outline = section(cap, 10.0)[0].clone();
            let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
            let half = Turn::Partial { from: 0.0, to: PI };
            revolve(&region, &f, half, cx).unwrap().body
        }));
    }
    let (first, rest) = bodies.split_first().unwrap();
    let rest: Vec<&Brep> = rest.iter().collect();
    with_cx(|cx| boolean_all(first, &rest, BooleanOp::Union, cx))
        .unwrap_or_else(|e| panic!("union: {e:?}"))
        .body
}

/// The integral of `f` from `a` to `b` by Simpson's rule.
fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 20_000;
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + inner + f(b)) * h / 3.0
}

/// The part of a disc of radius `r` past a line `a` from its centre.
fn beyond(r: f64, a: f64) -> f64 {
    if r <= a {
        0.0
    } else {
        r * r * fmath::acos(a / r) - a * (r * r - a * a).sqrt()
    }
}

/// The cap along `length` of a smooth path: a circle's segment along it and a ball's cap at its
/// ends.
fn cap_volume(length: f64) -> f64 {
    let (a, h) = (0.5 * W, cap_height());
    let r = (a * a + h * h) / (2.0 * h);
    (r * r * fmath::acos((r - h) / r) - (r - h) * a) * length + cap(a, h)
}

/// `the_zone_is_cut_to_the_metal` on a web 4 thick and one of 1.2, and the bodies of
/// `a_web_apart_or_overlapping_is_built_with_how_far_and_refused_out_of_reach`, the web's top 0.3
/// and 0.6 under the sheet and 0.3 up into it: at each depth the zone is `min(2 r, t)` across for
/// 20 along the line and a disc within the web at its ends.
#[test]
fn a_stake_s_zone_is_cut_to_the_sheet_and_the_web() {
    let joints = [[0.0, -10.0], [0.0, 10.0]];
    let legs = [[joints[0], joints[1]]];
    let top = drawn(true, &joints, &legs, false);
    sound("cap", &top);
    near("cap", vol(&top), cap_volume(20.0), 1e-6);
    let zone = drawn(false, &joints, &legs, false);
    let volume = |from: f64, to: f64, half: f64| {
        simpson(from, to, |d| {
            let r = radius(d);
            40.0 * r.min(half) + PI * r * r - 2.0 * beyond(r, half)
        })
    };
    sound("zone", &zone);
    near("zone", vol(&zone), volume(0.0, 2.0 * T, 20.0), 1e-9);
    let part = common(&zone, &skin());
    sound("in the sheet", &part);
    near("in the sheet", vol(&part), volume(0.0, T, 20.0), 1e-9);
    for (t, top) in [(4.0, 0.0), (1.2, 0.0), (1.2, -0.3), (1.2, -0.6), (1.2, 0.3)] {
        let case = format!("in a web {t} thick, its top at {top}");
        let part = common(&zone, &web(t, top));
        sound(&case, &part);
        near(&case, vol(&part), volume(T - top, 2.0 * T, t / 2.0), 1e-7);
        let (lo, hi) = reach_box(&part);
        assert!(
            (lo[2] + T).abs() < 1e-9 && (hi[2] - top).abs() < 1e-9,
            "{case}: {lo:?} {hi:?}"
        );
    }
}

/// `an_arc_over_a_ring_web_is_snapped_to_the_web_s_radius`, the bodies: a half circle of radius 10
/// over a ring web from 9.4 to 10.6. Round the arc the zone is `min(r, 0.6)` each side of its
/// middle; past each end it is half a disc, within the ring.
#[test]
fn a_stake_round_a_ring_web_is_cut_to_the_ring() {
    let joints = [[10.0, 0.0], [-10.0, 0.0]];
    let top = drawn(true, &joints, &[], true);
    sound("cap", &top);
    near("cap", vol(&top), cap_volume(10.0 * PI), 1e-6);
    let zone = drawn(false, &joints, &[], true);
    sound("zone", &zone);
    let whole = |from: f64, to: f64| {
        simpson(from, to, |d| {
            let r = radius(d);
            20.0 * PI * r + PI * r * r
        })
    };
    near("zone", vol(&zone), whole(0.0, 2.0 * T), 1e-7);
    let part = common(&zone, &skin());
    sound("in the sheet", &part);
    near("in the sheet", vol(&part), whole(0.0, T), 1e-7);

    let ring = turn(
        [0.0; 3],
        UP,
        vec![
            line([9.4, -10.0], [10.6, -10.0]),
            line([10.6, -10.0], [10.6, 0.0]),
            line([10.6, 0.0], [9.4, 0.0]),
            line([9.4, 0.0], [9.4, -10.0]),
        ],
    );
    let part = common(&zone, &ring);
    sound("in the ring", &part);
    // half the disc about (10, 0) past the arc's end, within the ring: across at `y` past it
    let end = |r: f64| {
        let n = 400;
        let step = FRAC_PI_2 / f64::from(n);
        (0..n)
            .map(|i| {
                let t = (f64::from(i) + 0.5) * step;
                let (y, q) = (r * fmath::sin(t), r * fmath::cos(t));
                let inner = (9.4 * 9.4 - y * y).sqrt().max(10.0 - q);
                let outer = (10.6 * 10.6 - y * y).sqrt().min(10.0 + q);
                (outer - inner).max(0.0) * q * step
            })
            .sum::<f64>()
    };
    let want = simpson(T, 2.0 * T, |d| {
        let r = radius(d);
        20.0 * PI * r.min(0.6) + 2.0 * end(r)
    });
    near("in the ring", vol(&part), want, 1e-6);
}

/// `a_path_with_a_corner_is_moved_to_where_its_moved_pieces_meet`, the bodies: a path turning a
/// square corner over an L web 1.2 thick. The region within `r` of the path is `40 r` and its
/// ends' disc, less the square inside the corner counted twice, and a quarter disc outside it;
/// in the web that quarter disc is cut by the web's own outer corner.
#[test]
fn a_stake_round_a_corner_is_cut_to_an_l_web() {
    let joints = [[0.0, -10.0], [0.0, 0.0], [10.0, 0.0]];
    let legs = [[joints[0], joints[1]], [joints[1], joints[2]]];
    let top = drawn(true, &joints, &legs, false);
    sound("cap", &top);
    let zone = drawn(false, &joints, &legs, false);
    sound("zone", &zone);
    let volume = |from: f64, to: f64, half: f64| {
        simpson(from, to, |d| {
            let r = radius(d);
            let m = r.min(half);
            40.0 * m - m * m + 1.25 * PI * r * r - 3.0 * beyond(r, half)
        })
    };
    near("zone", vol(&zone), volume(0.0, 2.0 * T, 20.0), 1e-9);
    let part = common(&zone, &skin());
    sound("in the sheet", &part);
    near("in the sheet", vol(&part), volume(0.0, T, 20.0), 1e-9);
    let l = union(
        &block([-0.6, -15.0, -10.0], [1.2, 15.6, 10.0]),
        &block([-0.6, -0.6, -10.0], [15.6, 1.2, 10.0]),
    );
    let part = common(&zone, &l);
    sound("in the web", &part);
    near("in the web", vol(&part), volume(T, 2.0 * T, 0.6), 1e-7);
}

/// How far a ray from `from` along `dir` runs to each face of `body`.
fn meets(body: &Brep, from: [f64; 3], dir: [f64; 3], want: &[f64]) {
    let got: Vec<f64> = met(body, from, dir, EntityKind::Face, 0.0)
        .iter()
        .map(|h| h.depth)
        .collect();
    let same = got.iter().zip(want).all(|(g, w)| (g - w).abs() < 1e-9);
    assert!(got.len() == want.len() && same, "{got:?} for {want:?}");
}

/// `a_web_wall_split_under_the_start_still_gives_the_web_s_middle` and
/// `a_pocket_in_the_sheet_or_a_hole_in_the_web_between_the_ends_is_built_with_a_notice`: a web of
/// two blocks lapped over the start is one wall there, met once a side; a line down through a
/// pocket 0.4 deep meets the sheet's underside 0.4 up, and one down into a web with a hole through
/// it meets the web's top, the hole's and the web's bottom.
#[test]
fn a_stake_s_rays_meet_the_walls_that_are_there() {
    let two = union(
        &block([-0.6, -15.0, -10.0], [1.2, 6.0, 10.0]),
        &block([-0.6, -11.0, -10.0], [1.2, 26.0, 10.0]),
    );
    sound("lapped", &two);
    near("lapped", vol(&two), 1.2 * 30.0 * 10.0, 1e-12);
    meets(&two, [-5.0, -10.0, -0.5], [1.0, 0.0, 0.0], &[4.4, 5.6]);

    let down = [0.0, 0.0, -1.0];
    let sheet = cut(&skin(), &block([-1.0, 2.0, -1.0], [2.0, 2.0, 1.4]));
    sound("pocketed", &sheet);
    meets(&sheet, [0.0, 0.0, 5.0], down, &[4.0, 5.0]);
    meets(&sheet, [0.0, 3.0, 5.0], down, &[4.0, 4.6]);
    let holed = cut(&web(1.2, 0.0), &block([-1.0, 2.0, -0.8], [2.0, 2.0, 0.6]));
    sound("holed", &holed);
    meets(&holed, [0.0, 0.0, 5.0], down, &[5.0, 15.0]);
    meets(&holed, [0.0, 3.0, 5.0], down, &[5.0, 5.2, 5.8, 15.0]);
}
