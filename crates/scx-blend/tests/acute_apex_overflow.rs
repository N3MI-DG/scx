// Written for solidcorex. Apache-2.0.
//! A concave chamfer at a through hole's vertical edge whose top end lies partly under the flat
//! top and partly under an earlier round (row `PF5189`, beyond the pin; SolidCraft user design
//! `sharp_corner_in_fillet`, reduced to plain values): the block 30 x 40 x 10 with a hole
//! through it has its top back edge (y 40, z 10) rounded r6 first (R1, its band on the top
//! y 34..40), and the hole's edge at y 35 ends on R1's cylinder at z = 4 + sqrt(35). A chamfer
//! of that edge (R2) wider than `1 / cos h` (the triangle's apex, half-angle `h`) reaches back
//! past R1's tangent line y 34 onto the flat top: its fill's top is the top plane z = 10 for
//! y < 34 and R1's cylinder `4 + sqrt(36 - (y - 34)^2)` past it.
//!
//! scx refused it ("the overflow is not built: the chain is concave"): the narrow-end cap of a
//! convex chain (row `PF2702`, [`scx_blend`]'s `narrow_end`) took the chamfer's end on the flat
//! top's plane z = 10, which stands proud of R1's band past y 34. The pin refuses past
//! d = 1.0197, where the chamfer's feet reach y 34 (docs/12
//! `apex-round-past-round-tangent-refused-too-large`).
//!
//! Each added volume is the fill's plan width times the top's height, integrated over y
//! (Simpson's rule on pieces split at y 34, where every piece is smooth: exact to ~1e-12).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use crate::sc::b3::{
    blend, chamfer_ask, edges_at, extrude_on, full_clean, g2_ask, p3, plane_xy, polygon, round_ask,
    vol,
};
use scx_blend::BlendOptions;
use scx_bodyq::PointClass;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, RegionId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Point3;

/// R1's cylinder: axis along x through (y 34, z 4), radius 6.
const R1: f64 = 6.0;
const R1_Y: f64 = 34.0;
const R1_Z: f64 = 4.0;

const TRIANGLE: [[f64; 2]; 3] = [[9.0, 5.0], [21.0, 5.0], [15.0, 35.0]];
const POCKET: [[f64; 2]; 4] = [[10.0, 10.0], [20.0, 10.0], [20.0, 35.0], [10.0, 35.0]];

/// The block with `hole` through it and its top back edge rounded r6 (R1).
fn part(hole: &[[f64; 2]]) -> Brep {
    let body = extrude_on(
        &plane_xy(),
        polygon(&[[0.0, 0.0], [30.0, 0.0], [30.0, 40.0], [0.0, 40.0]]),
        vec![polygon(hole)],
        0.0,
        10.0,
    );
    blend(
        &body,
        &[round_ask(edges_at(&body, &[p3(2.0, 40.0, 10.0)]), R1)],
    )
    .unwrap()
}

/// The top's height over `y`: the flat top before R1's tangent line, R1's cylinder past it.
fn top(y: f64) -> f64 {
    if y <= R1_Y {
        10.0
    } else {
        R1_Z + (R1 * R1 - (y - R1_Y) * (y - R1_Y)).sqrt()
    }
}

/// Composite Simpson's rule of `f` over `[a, b]` in `n` (even) steps.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

/// `width(y) top(y)` over `[a, b]`, split at R1's tangent line where it lies inside.
fn under_top(width: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let f = |y: f64| width(y) * top(y);
    if a < R1_Y && R1_Y < b {
        simpson(f, a, R1_Y, 20_000) + simpson(f, R1_Y, b, 20_000)
    } else {
        simpson(f, a, b, 20_000)
    }
}

/// The chamfer `d` of R1's part's edge at `edge` builds, Full clean, adding `expect`; where
/// `flat` is given, the fill there reaches the flat top z = 10 (solid just under it, outside
/// just over it).
fn assert_chamfer(b: &Brep, edge: Point3, d: f64, expect: f64, flat: Option<(f64, f64)>) {
    let before = vol(b);
    let out =
        blend(b, &[chamfer_ask(edges_at(b, &[edge]), d)]).unwrap_or_else(|e| panic!("d {d}: {e}"));
    full_clean(&out, &format!("d {d}"));
    let added = vol(&out) - before;
    assert!(
        (added - expect).abs() <= 1e-6,
        "d {d}: added {added} vs {expect} ({:+e})",
        added - expect
    );
    if let Some((x, y)) = flat {
        let solid = |z: f64| {
            matches!(
                scx_bodyq::classify_point(&out, p3(x, y, z), &mut Budget::unlimited(), &Stop::new())
                    .unwrap(),
                PointClass::In(r) if r != RegionId::OUTSIDE
            )
        };
        assert!(
            solid(10.0 - 1e-3),
            "d {d}: ({x}, {y}) under the top not in the fill"
        );
        assert!(
            !solid(10.0 + 1e-3),
            "d {d}: ({x}, {y}) over the top in the body"
        );
    }
}

/// The triangle's apex chamfered d 1.2, 1.5 and 2: the feet at `35 - d cos h` lie past R1's
/// tangent line y 34 (the pin stops at d = 1 / cos h = 1.0197); the plan is the apex triangle
/// of legs d, width `2 (35 - y) tan h` (d 1.5: added 4.3241375). d 1 (feet past y 34, all
/// under R1, built before the row) keeps its closed form.
#[test]
fn the_apex_chamfer_fills_under_the_top_and_the_earlier_round() {
    let b = part(&TRIANGLE);
    let h = fmath::atan(0.2);
    let edge = p3(15.0, 35.0, top(35.0) / 2.0);
    for d in [1.0, 1.2, 1.5, 2.0] {
        let feet = 35.0 - d * fmath::cos(h);
        let v = under_top(|y| 2.0 * (35.0 - y) * fmath::tan(h), feet, 35.0);
        // a point of the fill under the flat top: on the bisector, just past the chord
        let flat = (feet < R1_Y).then_some((15.0, feet + 0.01));
        assert_chamfer(&b, edge, d, v, flat);
    }
}

/// The 90-deg corner of the pocket at (10, 35) chamfered d 1.5: the plan is the right triangle
/// of legs 1.5 at the corner, width `y - 33.5` over y 33.5..35 (built before the row: kept).
#[test]
fn the_pocket_corner_chamfer_fills_under_the_top_and_the_earlier_round() {
    let b = part(&POCKET);
    let edge = p3(10.0, 35.0, top(35.0) / 2.0);
    let v = under_top(|y| y - 33.5, 33.5, 35.0);
    assert_chamfer(&b, edge, 1.5, v, Some((10.05, 33.6)));
}

/// The triangle's apex rounded G2 (curvature continuous, equal-area fullness) r 0.5 and 1.5
/// over R1 (row PF5204; the user case `sharp_corner_in_fillet`'s G2 R2): the round's net is
/// tangent to the two walls along its rails to the second order. The Boolean adding the fill
/// was refused at r 0.5 ("NURBS geometry is not intersected yet (imprint)"): no tangent fact
/// was stated for a G2 net, so each wall's contact with it was traced, and the trace of that
/// flat contact (to the third order, the walls being planes) landed 3e-5 to 4.5e-5 beside the
/// rail, a lens of zero width the imprint's walk could not order. The contact is now stated
/// where proved (by its band, `scx-boolean`'s `tangent_along`), and not traced.
///
/// Added volume, closed form: the fill's plan area is the circular round's (equal-area
/// fullness), `A = r^2 (cot h - (pi - 2h) / 2)`, under the top z 10, less the part under R1:
/// past R1's tangent line y 34 the fill is the whole wedge between the walls (its round stays
/// nearer the feet: the circular round's middle is `r / sin h - r` from the apex, 2.05 at r
/// 0.5, and y 34 is 1 from it), so that part is `integral (10 - top(y)) 2 (35 - y) tan h` over
/// y 34..35 (r 1.5 matches it to 1e-12). The pin refuses past r 0.20395 (docs/12
/// `apex-round-past-round-tangent-refused-too-large`); at r 0.2, under it, the fill's round
/// still reaches past y 34 (not the whole wedge there), and scx adds the pin's +1.4478895316.
#[test]
fn the_apex_g2_round_fills_under_the_top_and_the_earlier_round() {
    let b = part(&TRIANGLE);
    let h = fmath::atan(0.2);
    let edge = p3(15.0, 35.0, top(35.0) / 2.0);
    let small = blend(&b, &[g2_ask(edges_at(&b, &[edge]), 0.2)]).unwrap();
    full_clean(&small, "g2 r 0.2");
    let added = vol(&small) - vol(&b);
    assert!(
        (added - 1.447_889_531_6).abs() <= 1e-9,
        "r 0.2: added {added} vs the pin's +1.4478895316"
    );
    let under_r1 = simpson(
        |y| (10.0 - top(y)) * 2.0 * (35.0 - y) * fmath::tan(h),
        R1_Y,
        35.0,
        20_000,
    );
    let before = vol(&b);
    for r in [0.5, 1.5] {
        let area = r * r * (1.0 / fmath::tan(h) - (core::f64::consts::PI - 2.0 * h) / 2.0);
        let expect = 10.0 * area - under_r1;
        let out =
            blend(&b, &[g2_ask(edges_at(&b, &[edge]), r)]).unwrap_or_else(|e| panic!("r {r}: {e}"));
        full_clean(&out, &format!("g2 r {r}"));
        let added = vol(&out) - before;
        assert!(
            (added - expect).abs() <= 1e-6,
            "r {r}: added {added} vs {expect} ({:+e})",
            added - expect
        );
    }
}

/// R1 rounded G2 (curvature continuous) r6 instead (row PF5189, the user case
/// `sharp_corner_in_fillet` as drawn): its section, square to x, is the rational degree-7
/// Bézier below from the foot (y 34, z 10) to (y 40, z 4), the same as scx and the pin build
/// it (R1 adds the pin's volume, 9968.2305170843). Offsets `C` from the corner (40, 10) along
/// each face, weights `W` mirrored.
const G2_C: [f64; 3] = [
    0.901_910_369_063_06,
    2.157_921_856_719_135,
    4.293_219_608_995_976,
];
const G2_W: [f64; 4] = [
    1.0,
    0.623_102_511_418_414_6,
    0.321_721_193_417_390_9,
    0.153_191_930_855_111_49,
];

/// The G2 section at `s` in `[0, 1]`: `(y, z)`.
fn g2_section(s: f64) -> (f64, f64) {
    let y = [
        34.0,
        34.0 + G2_C[0],
        34.0 + G2_C[1],
        34.0 + G2_C[2],
        40.0,
        40.0,
        40.0,
        40.0,
    ];
    let z = [
        10.0,
        10.0,
        10.0,
        10.0,
        4.0 + G2_C[2],
        4.0 + G2_C[1],
        4.0 + G2_C[0],
        4.0,
    ];
    let w = [
        G2_W[0], G2_W[1], G2_W[2], G2_W[3], G2_W[3], G2_W[2], G2_W[1], G2_W[0],
    ];
    let binom = [1.0, 7.0, 21.0, 35.0, 35.0, 21.0, 7.0, 1.0];
    let (mut wy, mut wz, mut ww) = (0.0, 0.0, 0.0);
    for i in 0..8 {
        let b = binom[i] * fmath::powi(s, i as i32) * fmath::powi(1.0 - s, 7 - i as i32) * w[i];
        wy += b * y[i];
        wz += b * z[i];
        ww += b;
    }
    (wy / ww, wz / ww)
}

/// The G2 R1 top's height over `y`: the flat top before y 34, the section past it (its `y`
/// rises along it: bisection).
fn g2_top(y: f64) -> f64 {
    if y <= R1_Y {
        return 10.0;
    }
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if g2_section(mid).0 < y {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    g2_section(0.5 * (lo + hi)).1
}

/// The triangle's apex rounded r 0.5 and 1.5 (circular and G2, equal plan area) and
/// chamfered d 1.5 and 2 under a G2 R1 (row PF5189; the user case's R2 round 0.5 and chamfer
/// 1.5 were refused "the overflow is not built: the chain is concave"): the fill's top past
/// y 34 is R1's G2 band, which no end solid followed (an end solid under the band now does). Closed form as
/// for the G1 R1: the plan area under z 10, less `integral (10 - g2_top(y)) 2 (35 - y) tan h`
/// over y 34..35 (5.006e-4), the fill being the whole wedge there. The pin refuses past r
/// 0.20395 and d 1.0197 (docs/12 `apex-round-past-round-tangent-refused-too-large`). Under
/// `Proofs::Sample` (what SolidCraft runs) and `Proofs::Prove` alike.
#[test]
fn the_apex_fills_under_the_top_and_an_earlier_g2_round() {
    let body = extrude_on(
        &plane_xy(),
        polygon(&[[0.0, 0.0], [30.0, 0.0], [30.0, 40.0], [0.0, 40.0]]),
        vec![polygon(&TRIANGLE)],
        0.0,
        10.0,
    );
    let h = fmath::atan(0.2);
    let under_r1 = simpson(
        |y| (10.0 - g2_top(y)) * 2.0 * (35.0 - y) * fmath::tan(h),
        R1_Y,
        35.0,
        20_000,
    );
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let b = with_proofs(proofs, |cx| {
            let r1 = g2_ask(edges_at(&body, &[p3(2.0, 40.0, 10.0)]), R1);
            scx_blend::blend_with(&body, &[r1], &BlendOptions::default(), cx)
        })
        .unwrap()
        .done
        .body;
        let before = vol(&b);
        assert!(
            (before - 9_968.230_517_084_3).abs() <= 1e-6,
            "{proofs:?}: R1 {before}"
        );
        let edge = p3(15.0, 35.0, 5.0);
        let round =
            |r: f64| r * r * (1.0 / fmath::tan(h) - (core::f64::consts::PI - 2.0 * h) / 2.0);
        let chamfer = |d: f64| fmath::tan(h) * (d * fmath::cos(h)) * (d * fmath::cos(h));
        let cases = [
            (
                "round 0.5",
                round_ask(edges_at(&b, &[edge]), 0.5),
                round(0.5),
            ),
            (
                "round 1.5",
                round_ask(edges_at(&b, &[edge]), 1.5),
                round(1.5),
            ),
            ("g2 0.5", g2_ask(edges_at(&b, &[edge]), 0.5), round(0.5)),
            (
                "chamfer 1.5",
                chamfer_ask(edges_at(&b, &[edge]), 1.5),
                chamfer(1.5),
            ),
            (
                "chamfer 2",
                chamfer_ask(edges_at(&b, &[edge]), 2.0),
                chamfer(2.0),
            ),
        ];
        for (name, ask, area) in cases {
            let expect = 10.0 * area - under_r1;
            let out = with_proofs(proofs, |cx| {
                scx_blend::blend_with(&b, &[ask], &BlendOptions::default(), cx)
            })
            .unwrap_or_else(|e| panic!("{proofs:?} {name}: {e}"))
            .done
            .body;
            full_clean(&out, &format!("{proofs:?} {name}"));
            let added = vol(&out) - before;
            assert!(
                (added - expect).abs() <= 1e-6,
                "{proofs:?} {name}: added {added} vs {expect} ({:+e})",
                added - expect
            );
        }
    }
}

/// A context under `proofs`.
fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}
