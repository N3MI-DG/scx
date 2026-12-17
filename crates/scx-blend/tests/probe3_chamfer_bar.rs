// Written for solidcorex. Apache-2.0.
//! Pin #29384 (chamfer: a chamfer as wide as a thin wall no longer deletes a part joined on top
//! of it), the pin's own case (T-5609 of SolidCraft's `kernel-solidcore` tests).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_brep::Brep;

use crate::probe3_support::{
    at, block, chamfer, cut, edge_at, inside, mm, rel, sound, union, vol, with_cx,
};

fn cylinder(base: [f64; 3], r: f64, h: f64) -> Brep {
    with_cx(|cx| {
        scx_make::cylinder(&at(base), mm(r), mm(h), cx)
            .unwrap()
            .body
    })
}

/// A thin tube (walls 4 to 5, 10 high) with a bar joined across its top: the bar rests on the
/// rim.
fn tube_with_a_bar_on_top() -> Brep {
    let tube = cut(
        &cylinder([0.0; 3], 5.0, 10.0),
        &cylinder([0.0, 0.0, -1.0], 4.0, 12.0),
    );
    union(&tube, &block([-4.3, -2.4, 10.0], [8.6, 1.6, 4.0]))
}

/// #29384, the pin's `chamfer_never_removes_a_joined_bar` (SolidCraft's
/// `crates/kernel-solidcore/src/tests.rs`, T-5609): a chamfer of the tube's outer top rim
/// (the edge through (0, 5, 10)) narrower than the wall builds with the bar joined on the rim
/// kept; one wider than the wall is refused naming why, never built with the bar taken away.
/// One as wide as the wall the pin refuses too; scx cuts it off by the bar's ends carried on
/// down (row `PF5377`).
///
/// The pin asserts for d in 0.5 and 0.99: the body's top is still z = 14, the point
/// (0, -1.6, 12) in the bar is inside, and the volume is below the body's and above it less the
/// triangle d^2/2 round the rim (`0.5 d^2 2 pi 5`); for d in 1.0 and 1.2 an error saying "would
/// take off part of the body beyond its sheet" (scx's refusal is only asserted to be one).
#[test]
fn probe3_chamfer_never_removes_a_joined_bar() {
    let body = tube_with_a_bar_on_top();
    let before = vol(&body);
    let rim = edge_at(&body, [0.0, 5.0, 10.0]);
    for d in [0.5, 0.99] {
        let b = chamfer(&body, &[rim], d).unwrap_or_else(|e| panic!("{d}: {e}"));
        let top = b.vertices().map(|v| v.point().z).fold(f64::MIN, f64::max);
        assert!((top - 14.0).abs() < 1e-6, "{d}: the bar is gone: top {top}");
        assert!(inside(&b, [0.0, -1.6, 12.0]), "{d}: the bar is gone");
        let most = 0.5 * d * d * 2.0 * std::f64::consts::PI * 5.0;
        let v = vol(&b);
        assert!(v < before && v > before - most, "{d}: {v} of {before}");
    }
    // as wide as the wall: cut off by the bar's ends carried on down into the wall (row
    // PF5377, the rule of PF5313), so the bar stays joined by its feet; the pin refuses it
    let d = 1.0;
    let b = chamfer(&body, &[rim], d).unwrap_or_else(|e| panic!("{d}: {e}"));
    sound("as wide as the wall", &b);
    assert!(inside(&b, [0.0, -1.6, 12.0]), "{d}: the bar is gone");
    let taken = before - vol(&b);
    assert!(
        rel(taken, wall_wide_chamfer_takes()) < 1e-7,
        "{d}: took {taken}, expected {}",
        wall_wide_chamfer_takes()
    );
    let made = chamfer(&body, &[rim], 1.2);
    assert!(made.is_err(), "1.2: built, the pin refuses it");
}

/// What the chamfer of 1 takes off the tube with the bar: the cone `z = 14 - rho` over the
/// rim `4 <= rho <= 5` takes `rho - 4` above each point of the top, except under the bar's two
/// ends (`-2.4 <= y <= -0.8`, `sqrt(16 - y^2) <= |x| <= 4.3`, inside the rim since
/// `4.3 < sqrt(25 - 2.4^2)`). The ring takes `2 pi int_4^5 (rho - 4) rho = 14 pi / 3`; each
/// end `int dy [(x rho + y^2 ln(x + rho)) / 2 - 4 x]` from `x = sqrt(16 - y^2)` to 4.3,
/// midpoints in `y` (a smooth integrand).
fn wall_wide_chamfer_takes() -> f64 {
    let inner = |x: f64, y: f64| {
        let rho = (x * x + y * y).sqrt();
        0.5 * (x * rho + y * y * scx_num::fmath::ln(x + rho)) - 4.0 * x
    };
    let n = 100_000_u32;
    let mut end = 0.0;
    for i in 0..n {
        let y = -2.4 + 1.6 * (f64::from(i) + 0.5) / f64::from(n);
        end += inner(4.3, y) - inner((16.0 - y * y).sqrt(), y);
    }
    end *= 1.6 / f64::from(n);
    14.0 * std::f64::consts::PI / 3.0 - 2.0 * end
}
