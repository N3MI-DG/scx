// Written for solidcorex. Apache-2.0.
//! Pin #29956 (chamfer: allow unequal-distance chamfers on a cylinder far from the origin,
//! issue #29954), the pin's own case. It sits with the offset tests for their shell and body
//! helpers.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_surface::blend::Section;
use std::f64::consts::PI;

use crate::sc_b11::{cylinder, edge_at, face_at, mm, shelled, sound, vol, with_cx};

/// The chamfer of `rim` with `d1` along `top` and `d2` down the other face.
fn chamfered(b: &Brep, rim: EdgeId, top: FaceId, d1: f64, d2: f64) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: vec![rim],
        size: Size::Chamfer(Chamfer::Distances {
            first: mm(d1),
            second: mm(d2),
            along: top,
        }),
        section: Section::Chord,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// #29956, the pin's `cylinder_far_from_origin_in_x_and_y_takes_unequal_distance_chamfer`
/// (solidcore-ops/tests/blend.rs): a cylinder r 20, h 30 at (100000, -200000, 0) and at
/// (100000, -200000, 50000), its top rim chamfered `d1` along the top face and `d2` down the
/// side for (d1, d2) in (3, 4) at both heights and, at the second, (4, 3), (8, 6), (3, 3.001):
/// the pin builds a manifold solid with a clean full check and the volume of the closed form
/// `pi (20^2 30 - d1 d2 (20 - d1 / 3))` to 1e-9 relative (the ring removed has the triangle
/// d1 d2 / 2 as section, its centroid at radius 20 - d1 / 3). The corpus form: the r 20, h 30
/// cylinder at (100000, -200000, 50000) shelled 2 mm inward with the bottom open, its top rim
/// chamfered 3 on top and 4 down the side, has the volume 2700 pi to 1e-8 relative.
#[test]
fn probe3_far_cylinder_takes_an_unequal_distance_chamfer() {
    for (base, d1, d2) in [
        ([100_000.0, -200_000.0, 0.0], 3.0, 4.0),
        ([100_000.0, -200_000.0, 50_000.0], 3.0, 4.0),
        ([100_000.0, -200_000.0, 50_000.0], 4.0, 3.0),
        ([100_000.0, -200_000.0, 50_000.0], 8.0, 6.0),
        ([100_000.0, -200_000.0, 50_000.0], 3.0, 3.001),
    ] {
        let b = cylinder(base, [0.0, 0.0, 1.0], 20.0, 30.0);
        let top_z = base[2] + 30.0;
        let rim = edge_at(&b, [base[0] + 12.0, base[1] + 16.0, top_z]);
        let top = face_at(&b, [base[0], base[1], top_z]);
        let made = chamfered(&b, rim, top, d1, d2)
            .unwrap_or_else(|e| panic!("base={base:?} d1={d1} d2={d2}: {e}"));
        sound(&format!("base={base:?} d1={d1} d2={d2}"), &made);
        let expected = PI * (20.0 * 20.0 * 30.0 - d1 * d2 * (20.0 - d1 / 3.0));
        let measured = vol(&made);
        assert!(
            (measured - expected).abs() / expected < 1e-9,
            "base={base:?} d1={d1} d2={d2}: measured={measured} expected={expected}"
        );
    }
    let base = [100_000.0, -200_000.0, 50_000.0];
    let b = cylinder(base, [0.0, 0.0, 1.0], 20.0, 30.0);
    let b = shelled(&b, &[base], 2.0).unwrap();
    let top_z = base[2] + 30.0;
    let rim = edge_at(&b, [base[0] + 12.0, base[1] + 16.0, top_z]);
    let top = face_at(&b, [base[0] + 19.0, base[1], top_z]);
    let made = chamfered(&b, rim, top, 3.0, 4.0).unwrap();
    sound("shelled", &made);
    let expected = 2700.0 * PI;
    let measured = vol(&made);
    assert!(
        (measured - expected).abs() / expected < 1e-8,
        "shelled: measured={measured} expected={expected}"
    );
}
