// Written for solidcorex. Apache-2.0.
//! The pin's #32764 (`solidcore-ops/tests/blend_room.rs`
//! `a_boss_foot_blend_past_a_leaning_walls_rim_is_trimmed_by_that_wall`, row PF4580): the
//! foot of a boss on the top of a part whose round wall leans, chamfered and rounded wider
//! than the room to the rim: a truncated cone narrower or wider at its top than at its base,
//! and a tapered hole in a disc. The wall, a cone, is continued up into the void as an
//! upright one is (#31695, `boss_past_disc_rim.rs`) and trims the blend.
//!
//! The added volume is the pin test's: the integral over the height `u` of the circle about
//! the boss's axis that the blend's section reaches to, as far as it lies over the part (the
//! wall's circle at that height, radius `rim + lean u`), less the boss's own; midpoints over
//! `s`, `u = size s^2`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_num::fmath;

use scx_check::{Class, Scope};

use crate::sc::{chamfer, cut, edge_at, frame, mm, rel, round, union, vol, with_cx};

/// The area two circles of radii `a` and `b`, their centres `d` apart, have in common (the
/// pin test's `common_area`).
fn common_area(a: f64, b: f64, d: f64) -> f64 {
    if d + a <= b {
        return PI * a * a;
    }
    if a + b <= d {
        return 0.0;
    }
    let half_angle = |a: f64, b: f64| fmath::acos((d * d + a * a - b * b) / (2.0 * d * a));
    let kite = (a + b - d) * (d + a - b) * (d - a + b) * (a + b + d);
    a * a * half_angle(a, b) + b * b * half_angle(b, a) - 0.5 * kite.sqrt()
}

/// The pin's `make_cone`: about the z axis from z = 0 (radius `base`) to `h` (radius `top`),
/// its seam on +x.
fn cone(base: f64, top: f64, h: f64) -> Brep {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| {
        scx_make::cone(&f, [mm(base), mm(top)], mm(h), cx)
            .unwrap()
            .body
    })
}

/// The pin's `make_cylinder`: radius `r` from `at` up by `h`, its seam on +x.
fn upright(at: [f64; 3], r: f64, h: f64) -> Brep {
    let f = frame(at, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body)
}

/// One part of the pin test: its name, body, the wall's radius at the top (z = 15) and what
/// it gains per height, whether the part lies inside the wall, the boss's radius and its
/// axis's distance from the wall's.
struct Part {
    name: &'static str,
    body: Brep,
    rim: f64,
    lean: f64,
    inside: bool,
    radius: f64,
    off: f64,
}

fn parts() -> Vec<Part> {
    let plate = || upright([0.0; 3], 40.0, 15.0);
    vec![
        Part {
            name: "narrowing",
            body: cone(30.0, 25.0, 15.0),
            rim: 25.0,
            lean: -1.0 / 3.0,
            inside: true,
            radius: 17.5,
            off: 6.5,
        },
        Part {
            name: "widening",
            body: cone(22.0, 25.0, 15.0),
            rim: 25.0,
            lean: 0.2,
            inside: true,
            radius: 17.5,
            off: 6.5,
        },
        Part {
            name: "near a point",
            body: cone(1.0, 25.0, 15.0),
            rim: 25.0,
            lean: 1.6,
            inside: true,
            radius: 17.5,
            off: 6.5,
        },
        Part {
            name: "hole widening",
            body: cut(&plate(), &cone(7.0, 10.0, 15.0)),
            rim: 10.0,
            lean: 0.2,
            inside: false,
            radius: 8.0,
            off: 19.0,
        },
        Part {
            name: "hole narrowing",
            body: cut(&plate(), &cone(13.0, 10.0, 15.0)),
            rim: 10.0,
            lean: -0.2,
            inside: false,
            radius: 8.0,
            off: 19.0,
        },
    ]
}

/// What a blend of the foot of `size` (a round, or an equal chamfer) adds to part `p`.
fn added(p: &Part, rounded: bool, size: f64) -> f64 {
    const N: u32 = 100_000;
    let over = |rho: f64, u: f64| {
        let common = common_area(rho, p.rim + p.lean * u, p.off);
        if p.inside {
            common
        } else {
            PI * rho * rho - common
        }
    };
    let sum: f64 = (0..N)
        .map(|i| {
            let s = (f64::from(i) + 0.5) / f64::from(N);
            let u = size * s * s;
            let in_from_the_rail = if rounded {
                (u * (2.0 * size - u)).sqrt()
            } else {
                u
            };
            let rho = p.radius + size - in_from_the_rail;
            (over(rho, u) - over(p.radius, u)) * 2.0 * size * s
        })
        .sum();
    sum / f64::from(N)
}

/// #32764: every part, the boss along x and along y (its seam over the rim and clear of it),
/// every chamfer and round of 1.2 to 3 (each wider than the room of 1 to the rim) builds
/// Full clean with the pin test's volume to 1e-8. On the narrowing cone also 4 and 5, where
/// the cone continued reaches the boss under the blend's foot on it (the cone's radius at
/// height 3 + u is 24 - u / 3, the boss's reach 24) and trims the blend there too. The pin
/// refuses some of these (pin 8bab5bcad1: on the narrowing cone the chamfer of 1.2, the round
/// of 1.2 and 1.5, the round of 2 with the boss along x, and every blend of 4 and 5; on the
/// widening hole the round of 1.2 and 1.5, and of 2 along x): a wall leaning in over the top,
/// a blend passing its rim by little.
/// The volumes are the integral's, truth here; scx's region, kept inside the cone continued,
/// is the same at every size.
#[test]
fn a_boss_foot_blend_past_a_leaning_walls_rim_is_trimmed_by_that_wall() {
    let mut wrong = Vec::new();
    for p in parts() {
        for at in [[p.off, 0.0, 15.0], [0.0, p.off, 15.0]] {
            let body = union(&p.body, &upright(at, p.radius, 25.0));
            let base = vol(&p.body) + PI * p.radius * p.radius * 25.0;
            assert!(rel(vol(&body), base) < 1e-9, "{}", p.name);
            let foot = edge_at(&body, [at[0], at[1] - p.radius, 15.0]);
            let sizes: &[f64] = if p.name == "narrowing" {
                &[1.2, 1.5, 2.0, 3.0, 4.0, 5.0]
            } else {
                &[1.2, 1.5, 2.0, 3.0]
            };
            for &size in sizes {
                for rounded in [false, true] {
                    let case = format!(
                        "{} {at:?} {} {size}",
                        p.name,
                        if rounded { "round" } else { "chamfer" }
                    );
                    let got = if rounded {
                        round(&body, &[foot], size)
                    } else {
                        chamfer(&body, &[foot], size)
                    };
                    let want = base + added(&p, rounded, size);
                    let b = match got {
                        Ok(b) => b,
                        Err(e) => {
                            wrong.push(format!("{case}: {e:?}"));
                            continue;
                        }
                    };
                    let v = vol(&b);
                    let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full).unwrap());
                    let clean = report.is_clean() && report.class == Class::Solid;
                    if rel(v, want) > 1e-8 || !clean {
                        wrong.push(format!("{case}: {v} vs {want}, clean {clean}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
