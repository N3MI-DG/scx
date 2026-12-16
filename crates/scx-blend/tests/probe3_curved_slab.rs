// Written for solidcorex. Apache-2.0.
//! Pin #28700 (fillet: use boundary intersection tolerance for end-section stubs, issue
//! #28695), the pin's case on the slab as it is, without the imported tolerance (scx keeps no
//! tolerance per vertex or edge, so the pin's step-tolerance record edit has no counterpart).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_brep::Brep;
use scx_make::{Span, extrude};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

use crate::probe3_support::{edge_at, frame, mm, round, sound, vol, with_cx};

/// The pin's slab: 16.5 thick along x, between the lines through its four corners and two
/// large circles (R 937.5 and R 980.19); the edge at x = 16.5 on the lower circle is the one
/// rounded. The profile is in the (y, z) plane, so it is extruded along x from a frame
/// whose axes are y and z.
fn slab() -> (Brep, [f64; 3]) {
    let top_c = [40.789_469_000_592_064, -901.389_711_000_043_1];
    let top_r = 937.499_999_999_561_9_f64;
    let bot_c = [39.101_035_000_369_33, 968.592_821_000_038];
    let bot_r = 980.186_009_002_999_3_f64;
    let pt_on = |c: [f64; 2], r: f64, theta: f64| {
        [c[0] + r * fmath::cos(theta), c[1] - r * fmath::sin(theta)]
    };
    let top_a0 = fmath::atan2(
        -34.645_906_294_674_04 + top_c[1],
        -11.589_660_000_148_271 - top_c[0],
    );
    let top_a1 = fmath::atan2(
        -33.105_473_577_218_29 + top_c[1],
        115.789_469_007_848_33 - top_c[0],
    );
    let bot_a0 = fmath::atan2(
        8.588_583_007_648_465 + bot_c[1],
        115.789_468_983_561_5 - bot_c[0],
    );
    let bot_a1 = fmath::atan2(
        10.281_566_082_190_92 + bot_c[1],
        -11.589_659_999_980_2 - bot_c[0],
    );
    let p_tl = pt_on(top_c, top_r, top_a0);
    let p_tr = pt_on(top_c, top_r, top_a1);
    let p_br = pt_on(bot_c, bot_r, bot_a0);
    let p_bl = pt_on(bot_c, bot_r, bot_a1);
    let p2 = |p: [f64; 2]| Point2::new(p[0], p[1]);
    // left side up, over the top circle, right side down, back under the bottom circle
    let profile = vec![
        Segment::line(p2(p_bl), p2(p_tl)),
        Segment::arc(p2(top_c), p2(p_tl), p2(p_tr), Sense::Reversed),
        Segment::line(p2(p_tr), p2(p_br)),
        Segment::arc(p2(bot_c), p2(p_br), p2(p_bl), Sense::Reversed),
    ];
    let body = with_cx(|cx| {
        let region = Region::new(profile, Vec::new(), cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        extrude(&region, &f, Span::new(mm(0.0), mm(16.5)), cx)
            .unwrap()
            .body
    });
    let mid = pt_on(bot_c, bot_r, 0.5 * (bot_a0 + bot_a1));
    (body, [16.5, mid[0], mid[1]])
}

/// #28700, the pin's `round_on_curved_slab_at_step_tolerance_fits_its_end_faces`
/// (solidcore-ops/tests/blend.rs): the 16.5 mm slab between the circles R 937.5 and R 980.19
/// has its lower edge at x = 16.5 rounded at 9.3, 9.4, 9.5, 10, 12, 14 and 16. The pin builds
/// each on the slab at imported STEP tolerance (vertices and edges at 2e-5, two vertical
/// edges drifted by 1e-10 and 1.4e-10; it was refused with `cliff_overflow` for r 9.35 to 14),
/// every body valid (full check) with a volume below the one before; at 9.5 the volume is within
/// 1e-3 of the slab's own at its native tolerance. Here the slab is as built (the pin's
/// "native" reference), so the radii build as the pin's native slab does and the volumes fall
/// by the same order.
#[test]
fn probe3_round_on_curved_slab_fits_its_end_faces() {
    let mut prev = f64::INFINITY;
    for r in [9.3, 9.4, 9.5, 10.0, 12.0, 14.0, 16.0] {
        let (b, on_edge) = slab();
        let e = edge_at(&b, on_edge);
        let made = round(&b, &[e], r).unwrap_or_else(|err| panic!("r={r}: {err}"));
        sound(&format!("r={r}"), &made);
        let v = vol(&made);
        assert!(v < prev, "r={r}: volume {v} did not decrease from {prev}");
        prev = v;
    }
}
