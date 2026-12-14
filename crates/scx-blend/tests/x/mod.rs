// Written for solidcorex. Apache-2.0.
//! Closed forms shared by several test files (declared once in `all.rs`).

use core::f64::consts::PI;

use scx_num::fmath;

/// Rule B (row `PF3326`): the area two equal rounds of radius `r` take from the section of a
/// rectangular face `w` wide, on its two parallel edges, square to both neighbours, built as
/// their `A ∩ B` (each edge rounded alone, the bodies intersected): the union of the two corner
/// sections, `2 r² (1 − π/4)` less the part both take. Past half the width (`r > w / 2`) the
/// two corners overlap: across the face's middle, between the arcs' feet. With `u` the distance
/// back from the axis along the face, both take `2 (r − h) − 2 √(r² − u²)` across it for `u`
/// from `√(r² − (r − h)²)` to `r` (`h = w / 2`), integrated exactly.
pub fn crossing_corners(r: f64, w: f64) -> f64 {
    let h = 0.5 * w;
    let both_corners = 2.0 * r * r * (1.0 - PI / 4.0);
    if r <= h {
        return both_corners;
    }
    // the antiderivative of √(r² − u²)
    let f = |u: f64| {
        0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * fmath::asin((u / r).clamp(-1.0, 1.0)))
    };
    let u0 = (r * r - (r - h) * (r - h)).sqrt();
    let shared = 2.0 * (r - h) * (r - u0) - 2.0 * (f(r) - f(u0));
    both_corners - shared
}

/// Rule B for chamfers (row `PF3953`): the area two equal chord chamfers of setback `d` take
/// from the section of a rectangular face `w` wide, on its two parallel edges, square to both
/// neighbours (each no deeper than its neighbour), built as their `A ∩ B`: two triangles of
/// `d² / 2`, less the one both take past half the width (`2d > w`), a triangle on the base
/// `2d − w`, half as high, with its apex the ridge where the two chamfer planes meet.
pub fn crossing_chamfers(d: f64, w: f64) -> f64 {
    let past = (2.0 * d - w).max(0.0);
    d * d - 0.25 * past * past
}

/// Rule B for unequal rounds (row `PF3281`'s gate, the owner's 12-13 ruling restated 12-14):
/// the area two rounds of radii `big` and `small` take from the section of a rectangular face
/// `w` wide, on its two parallel edges, square to both neighbours, built as their `A ∩ B`: the
/// union of the two corner sections, `(big² + small²)(1 − π/4)` less the part both take.
/// Across the face from the `big` edge (`y` from 0 to `w`), each takes the depth
/// `g(y) = ρ − √(ρ² − (ρ − s)²)` within its radius `ρ` of its own edge (`s` the distance from
/// that edge): `big`'s falls and `small`'s rises over the stretch both reach, so the part both
/// take is `small`'s depth up to where the two are equal (found by bisection) and `big`'s past
/// it, each integrated exactly. Equal radii give [`crossing_corners`].
pub fn crossing_corners_unequal(big: f64, small: f64, w: f64) -> f64 {
    let corners = (big * big + small * small) * (1.0 - PI / 4.0);
    let (lo, hi) = ((w - small).max(0.0), big.min(w));
    if hi <= lo {
        return corners;
    }
    // the antiderivative of √(ρ² − u²)
    let f = |rho: f64, u: f64| {
        0.5 * (u * (rho * rho - u * u).max(0.0).sqrt()
            + rho * rho * fmath::asin((u / rho).clamp(-1.0, 1.0)))
    };
    let depth = |rho: f64, s: f64| rho - (rho * rho - (rho - s) * (rho - s)).max(0.0).sqrt();
    let (ga, gb) = (|y: f64| depth(big, y), |y: f64| depth(small, w - y));
    let (mut a, mut b) = (lo, hi);
    for _ in 0..200 {
        let m = 0.5 * (a + b);
        if gb(m) < ga(m) { a = m } else { b = m }
    }
    let m = 0.5 * (a + b);
    // ∫ g over [y0, y1] with u = ρ − s: ρ (y1 − y0) less ∫ √(ρ² − u²) du
    let int_small = |y0: f64, y1: f64| {
        let (v0, v1) = (small - (w - y0), small - (w - y1));
        small * (y1 - y0) - (f(small, v1) - f(small, v0))
    };
    let int_big = |y0: f64, y1: f64| big * (y1 - y0) - (f(big, big - y0) - f(big, big - y1));
    corners - int_small(lo, m) - int_big(m, hi)
}
