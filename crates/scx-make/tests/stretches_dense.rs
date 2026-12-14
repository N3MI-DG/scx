// Written for solidcorex. Apache-2.0.
//! PF3664: the oblique sweep's guard against the path coming back near itself
//! (`Stretches::clear_of_itself`) settles a path however finely the skin's stations cut it. A
//! disc of reach 4.9 leaning 60 degrees (`kappa R / a` 0.98, near the fold limit) round a
//! quarter ring of radius 10, cut into 16 to 2048 equal stretches (the pin's stations put
//! several hundred on such a path), is proved clear at every density: pairs of whole parts
//! are read by their normals' cone, so the pairs tried do not grow with the stretches (before,
//! 512 stretches ran past the guard's pair budget and refused `MeetsItself`).

use core::f64::consts::FRAC_PI_2;

use scx_make::{Sections, Stretches};
use scx_num::fmath;
use scx_num::vector3d::Vec3;

/// The quarter ring of radius 10 about Z from (10, 0, 0), cut into `n` equal arcs, each its
/// exact rational quadratic span; the carried plane's normal at the start leans 60 degrees from
/// the tangent Y, about Z, and turns with the tangent (the rotation-minimising frame of a
/// planar path).
fn ring(n: u32) -> Stretches {
    let (rho, theta) = (10.0, 60.0_f64.to_radians());
    let n0 = Vec3::new(fmath::sin(theta), fmath::cos(theta), 0.0);
    let turned = |phi: f64| {
        let (s, c) = (fmath::sin(phi), fmath::cos(phi));
        Vec3::new(c * n0.x - s * n0.y, s * n0.x + c * n0.y, 0.0)
    };
    let step = FRAC_PI_2 / f64::from(n);
    let mut stretches = Stretches::new();
    for i in 0..n {
        let (a, b) = (step * f64::from(i), step * f64::from(i + 1));
        let mid = 0.5 * (a + b);
        let w = fmath::cos(0.5 * step);
        let apex = rho / w;
        let ctrl = [
            [rho * fmath::cos(a), rho * fmath::sin(a), 0.0, 1.0],
            [
                apex * fmath::cos(mid) * w,
                apex * fmath::sin(mid) * w,
                0.0,
                w,
            ],
            [rho * fmath::cos(b), rho * fmath::sin(b), 0.0, 1.0],
        ];
        let at = [f64::from(i) / f64::from(n), f64::from(i + 1) / f64::from(n)];
        // the curvature bound: the ring's own, rounded up
        let took = stretches.span(&ctrl, (turned(a), turned(b)), 0.1 * (1.0 + 1e-12), at);
        assert!(took.is_some(), "span {i} of {n}");
    }
    stretches
}

#[test]
fn a_near_fold_ring_is_clear_of_itself_however_finely_it_is_cut() {
    let sections = Sections {
        reach: 4.9,
        width: 4.9,
        off: 0.0,
        lean: fmath::cos(60.0_f64.to_radians()),
        spread: None,
    };
    for n in [16, 64, 256, 512, 2048] {
        let got = ring(n).clear_of_itself(&sections, 1e-6);
        assert!(got.is_ok(), "{n} stretches: {got:?}");
    }
}
