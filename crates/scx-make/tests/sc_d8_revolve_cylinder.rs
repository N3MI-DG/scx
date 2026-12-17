// Written for solidcorex. Apache-2.0.
//! solidcore `solidcore-ops/tests/boolean.rs::cylinder_and_quarter_turn_revolve_with_tangent_rim_arch_agree_in_both_orders`
//! (batch D8, row PF5057; #31029): a quarter disc in `z = 0` (the arc of the circle of radius
//! 12 about (20, 12) from (20, 0) to (32, 12), closed by its two radii) revolved a quarter
//! turn about the line `x = 20 - major`, `z = 0` along +y into `z < 0`, combined with the
//! cylinder of that same circle from `z = -10` to `z = 0`. The torus face touches the
//! cylinder wall tangentially along the profile's arc at `z = 0` and crosses it along the
//! arch `x = 20 - z^2 / (4 major)` for `0 < y < 12 - sqrt(144 - min(major, 12)^2)`.
//!
//! A spindle torus (`major` 4 < 12, the issue's geometry) and a horn torus (`major` 12): the
//! common part's volume is the exact 1D slice integral in `y` (Gauss-Legendre over panels,
//! checked against Pappus on the revolved body alone), the union, both cuts and the common
//! part in both operand orders. Each result is Full clean with the pin's solid counts (the
//! sliver outside the wall ends at `z = -8`, above the cylinder's floor, for the spindle: two
//! solids for the revolved body less the cylinder; for the horn it connects: one).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The area under the circle of radius `r` over `x >= a` and `y <= h` (the quarter disc's slice).
fn under_circle(r: f64, a: f64, h: f64) -> f64 {
    if a >= r {
        return 0.0;
    }
    let top = h.min((r * r - a * a).max(0.0).sqrt());
    let prim =
        |v: f64| 0.5 * (v * (r * r - v * v).max(0.0).sqrt() + r * r * (v / r).min(1.0).asin());
    prim(top) - prim(0.0) - a * top
}

fn slice_area(major: f64, w: f64, wall: bool, floor: bool) -> f64 {
    let a = if wall { (major - w).max(0.0) } else { 0.0 };
    let h = if floor { 10.0 } else { f64::INFINITY };
    under_circle(major + w, a, h) - under_circle(major, a, h)
}

/// 40-point Gauss-Legendre nodes and weights on [-1, 1].
fn nodes() -> Vec<(f64, f64)> {
    let n = 40usize;
    (1..=n)
        .map(|i| {
            let mut x = (PI * (i as f64 - 0.25) / (n as f64 + 0.5)).cos();
            loop {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let kf = k as f64;
                    (p0, p1) = (p1, ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf);
                }
                let dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    return (x, 2.0 / ((1.0 - x * x) * dp * dp));
                }
            }
        })
        .collect()
}

/// The volume of the quarter-turn revolve (`wall`: within the cylinder's wall, `floor`: above
/// its floor) by the slice integral over the profile's angle `phi`.
fn integrate(major: f64, wall: bool, floor: bool) -> f64 {
    let mut cuts = vec![0.0, FRAC_PI_2];
    for cand in [
        major / 12.0,
        (10.0 - major) / 12.0,
        (25.0 / major) / 12.0,
        (major - (major * major - 100.0).max(0.0).sqrt()) / 12.0,
    ] {
        if cand > 0.0 && cand < 1.0 {
            cuts.push(cand.asin());
        }
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
    let panels = 32usize;
    let nodes = nodes();
    let mut total = 0.0;
    for piece in cuts.windows(2) {
        let (lo, hi) = (piece[0], piece[1]);
        for j in 0..panels {
            let (u0, u1) = (j as f64 / panels as f64, (j + 1) as f64 / panels as f64);
            let a = lo + (hi - lo) * (u0 * u0);
            let b = lo + (hi - lo) * (u1 * u1);
            for &(x, wt) in &nodes {
                let phi = 0.5 * (a + b) + 0.5 * (b - a) * x;
                let w = 12.0 * phi.sin();
                total += 0.5 * (b - a) * wt * slice_area(major, w, wall, floor) * w;
            }
        }
    }
    total
}

fn full_clean_solids(b: &Brep, what: &str) -> usize {
    let doc = Document::default();
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        r.list.is_empty() && r.undecided.is_empty() && r.class == Class::Solid,
        "{what}: {r:?}"
    );
    b.regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .sum()
}

#[test]
#[ignore = "PF5221: SsiPair Cylinder/Procedural Unresolved"]
fn cylinder_and_quarter_turn_revolve_with_tangent_rim_arch_agree_in_both_orders() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let v_cyl = PI * 144.0 * 10.0;
    for major in [4.0_f64, 12.0] {
        let axis_x = 20.0 - major;
        let p = |x: f64, y: f64| Point2::new(x - axis_x, y);
        let region = Region::new(
            vec![
                Segment::arc(p(20.0, 12.0), p(20.0, 0.0), p(32.0, 12.0), Sense::Forward),
                Segment::line(p(32.0, 12.0), p(20.0, 12.0)),
                Segment::line(p(20.0, 12.0), p(20.0, 0.0)),
            ],
            vec![],
            doc.resolution(),
        )
        .unwrap();
        // the region in the plane z = 0 about the line x = axis_x along +y, turned right-handed
        // (x to -z)
        let frame = Frame::new(
            Point3::new(axis_x, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let turned = scx_make::revolve(
            &region,
            &frame,
            scx_make::Turn::Partial {
                from: 0.0,
                to: FRAC_PI_2,
            },
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let cylinder = scx_make::cylinder(
            &Frame::new(
                Point3::new(20.0, 12.0, -10.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            mm(12.0),
            mm(10.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let v_turn_pappus = 36.0 * PI * (major + 16.0 / PI) * FRAC_PI_2;
        let v_turn = integrate(major, false, false);
        assert!(
            (v_turn - v_turn_pappus).abs() < 1e-6,
            "major={major}: oracle self-check {v_turn} vs Pappus {v_turn_pappus}"
        );
        let v_common = integrate(major, true, true);
        let sub_tc_solids = if major < 10.0 { 2 } else { 1 };
        let run = |a: &Brep, b: &Brep, how: BooleanOp| {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            boolean(a, b, how, &mut cx)
                .unwrap_or_else(|e| panic!("major={major} {how:?}: {e:?}"))
                .body
        };
        for (label, body, want, solids) in [
            (
                "cylinder & turned",
                run(&cylinder, &turned, BooleanOp::Intersect),
                v_common,
                1,
            ),
            (
                "turned & cylinder",
                run(&turned, &cylinder, BooleanOp::Intersect),
                v_common,
                1,
            ),
            (
                "cylinder | turned",
                run(&cylinder, &turned, BooleanOp::Union),
                v_cyl + v_turn_pappus - v_common,
                1,
            ),
            (
                "turned | cylinder",
                run(&turned, &cylinder, BooleanOp::Union),
                v_cyl + v_turn_pappus - v_common,
                1,
            ),
            (
                "turned - cylinder",
                run(&turned, &cylinder, BooleanOp::Subtract),
                v_turn_pappus - v_common,
                sub_tc_solids,
            ),
            (
                "cylinder - turned",
                run(&cylinder, &turned, BooleanOp::Subtract),
                v_cyl - v_common,
                1,
            ),
        ] {
            let what = format!("major={major} {label}");
            assert_eq!(full_clean_solids(&body, &what), solids, "{what}: solids");
            let v = volume(&body);
            assert!(
                (v - want).abs() <= 1e-4,
                "{what}: vol={v:.6} vs exact {want:.6}"
            );
        }
    }
}
