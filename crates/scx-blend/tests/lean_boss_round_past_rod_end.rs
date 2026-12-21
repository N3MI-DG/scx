// Written for solidcorex. Apache-2.0.
//! Cylinder `a` (radius 1, length 6, along `x`, centred on the origin) united with cylinder
//! `b` (radius 0.49) that starts on `a`'s axis at the origin and leans from `x` towards `z`
//! (the case lab's `two_cylinders`, row `PF6104`). Between leans 30.5 and 30.7 the joint stays
//! on `a`'s wall, short of `a`'s end disc at `x = 3`, but the round of 0.1 along it reaches
//! past: its rail on `a`'s wall runs over the disc's rim (to `x` 3.030 and 3.008) while its
//! rail on `b` stays short of the disc's plane (to `x` 2.979 and 2.957). The round runs on
//! past the rim on `a`'s wall continued and is cut by the disc's plane, the disc growing by
//! the round's section there (the crease trim, as for every round past its face's edge).
//!
//! Below lean 29.87 the rail on `b` passes the disc's plane too, and so does the whole rib at
//! the round's seam (the reported 29, and 28; the joint itself reaches the disc near 27.4;
//! between 29.87 and 30.31236 see the last test): the crease on the disc is two
//! arcs, each from the rail on `a` to the rail on `b`, the round's part past the plane goes
//! whole (its seam and rib with it), and the plane cuts `b`'s wall along its ellipse between
//! the arcs' ends, the disc growing by the round's section there. The same truth applies
//! (the field's flux through the plane is zero).
//!
//! Truth, derived apart from both kernels: the union's volume is `6 pi` plus `b` outside `a`
//! (a double Gauss integral over `b`'s disc of how far each line along `b` runs past `a`'s
//! wall), 20.404204099131 and 20.403933062297, scx's union within 2e-12; the round adds the
//! air it fills on `x <= 3`, by the divergence theorem with the field `(x - 3, 0, 0)` (zero
//! flux through `a`'s wall and the disc's plane) over `b`'s strip under the round and the
//! ball's sweep, the spine in closed form from the two offset cylinders: 0.016321584758 and
//! 0.016186638657 (converged to 1e-14; the same sum gives the pin's lean 90 round, 0.003956060,
//! to 6e-11). The round is built on its certified net under either proofs mode (the crease
//! ring route, `crease_ring`), and lands 3.6e-12 from the truth; the bound, 1e-9, is the
//! truth's own (1e-12 relative mass accuracy, the quadrature to 1e-14) with room for the net's
//! certified gap. The pin refuses both (`TooLarge`, docs/12 `round-past-rod-end-refused`).
//!
//! The joint's vertex, where the round's net starts and ends, lies on the top of `b`'s
//! foot, nearest the disc: the crease on the disc's plane crosses the round's seam there, and
//! `b`'s seam runs through the start of the round's rail on `b`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const RA: f64 = 1.0;
const LA: f64 = 6.0;
const RB: f64 = 0.49;

/// The bound on volume (mm^3): module docs.
const BOUND: f64 = 1e-9;

/// How far the derived truths and the union's mass may stand from the exact volume (mm^3):
/// the quadrature's convergence and the 1e-12 relative mass accuracy, about 2e-11 on 20.4.
const TRUTH: f64 = 2.5e-11;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    volume(b, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value
}

/// `b`'s axis direction at `lean` degrees.
fn dir(lean: f64) -> Vec3 {
    let t = lean.to_radians();
    Vec3::new(fmath::cos(t), 0.0, fmath::sin(t))
}

/// The union of `a` and `b`, the frames as the case lab gives them.
fn joined(lean: f64) -> Brep {
    let doc = Document::default();
    let fa = Frame::new(
        Point3::new(-LA / 2.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let a = made::cylinder(&fa, mm(RA), mm(LA), &doc).unwrap().body;
    let fb = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        dir(lean),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let lb = RA / fmath::sin(lean.to_radians()) + 2.0;
    let b = made::cylinder(&fb, mm(RB), mm(lb), &doc).unwrap().body;
    within(Proofs::Prove, |cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The joint: the edges whose middle lies on `a`'s wall and on `b`'s.
fn joint(body: &Brep, lean: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                let v = Vec3::new(q.x, q.y, q.z);
                let off = v - dir(lean) * v.dot(dir(lean));
                (fmath::hypot(q.y, q.z) - RA).abs() <= 1e-7 && (off.length() - RB).abs() <= 1e-7
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Builds the round of 0.1 on each `(lean, union, adds, more)` in Prove and Sample: Full clean,
/// a solid, `more` faces more than the union, the union and the round's volume within
/// [`BOUND`] of the derived truths, and, where `left_out`, the dip's crescent not cut as no
/// face at the resolution (one [`Removal::Closed`] record whose volume bound covers the
/// distance from the truth and is within [`BOUND`], and its warning), else nothing left out.
/// Each failure, one line per case and mode.
fn rounds(cases: &[(f64, f64, f64, usize)], left_out: bool) -> Vec<String> {
    let mut failed = Vec::new();
    for &(lean, union, adds, more) in cases {
        let body = joined(lean);
        assert!((vol(&body) - union).abs() <= 1e-9, "lean {lean}: the union");
        let edges = joint(&body, lean);
        assert_eq!(edges.len(), 1, "lean {lean}: one joint edge");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(mm(0.1)),
                section: Section::Circle,
            };
            let (got, warnings) = match within(proofs, |cx| blend(&body, &[ask], cx)) {
                Ok(d) => (d.done.body, d.done.report.warnings),
                Err(e) => {
                    failed.push(format!("lean {lean} {proofs:?}: {e:?}"));
                    continue;
                }
            };
            let report = within(proofs, |cx| {
                scx_check::check(&got, cx, Scope::Full).unwrap()
            });
            let v = vol(&got);
            let faces = got.faces().count();
            // a positive test, so a NaN volume fails
            let near = (v - (union + adds)).abs() <= BOUND;
            let warned = warnings.iter().any(|w| {
                w.kind
                    == WarningKind::FeatureRemoved {
                        how: Removal::Closed,
                    }
            });
            let recorded = match got.removed() {
                [] => false,
                [r] => {
                    r.how == Removal::Closed
                        && r.bound <= BOUND
                        && (v - (union + adds)).abs() <= r.bound + TRUTH
                }
                _ => !left_out,
            };
            if !report.is_clean()
                || warned != left_out
                || recorded != left_out
                || report.class != Class::Solid
                || !near
                || faces != body.faces().count() + more
            {
                failed.push(format!(
                    "lean {lean} {proofs:?}: {faces} faces, v {v} vs {}, removed {:?}, {report:?}",
                    union + adds,
                    got.removed()
                ));
            }
        }
    }
    failed
}

/// Row `PF6104`: the round of 0.1 whose rail on `a` runs over the end disc's rim builds in
/// Prove and Sample, Full clean, one face more than the union (the round), the disc grown by
/// the round's section, at the derived volume.
#[test]
fn a_leaning_boss_s_round_run_past_the_rod_s_end_is_cut_by_its_end_disc() {
    let failed = rounds(
        &[
            (30.5, 20.404_204_099_131, 0.016_321_584_758, 1),
            (30.7, 20.403_933_062_297, 0.016_186_638_657, 1),
            // both rails past the disc's plane: the crease from the rod's rail to the boss's
            (29.0, 20.406_363_258_026, 0.013_775_284_950, 1),
            (28.0, 20.407_938_470_474, 0.009_813_242_648, 1),
        ],
        false,
    );
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF6104` topology iii: between leans 29.87 and 30.31236 both rails run past the disc's
/// plane but the rib at the round's seam dips back across it (its lowest `x`, the ball's
/// centre less 0.1, under 3), so the plane cuts the round in two: a crease from the rail on
/// `a` back to it across the seam (the disc grows by the round's section there, as at 30.5)
/// and one from the rail on `b` back to it across the seam, which with the plane's ellipse on
/// `b`'s wall between its ends bounds a planar crescent of its own. Two faces more than the
/// union (the round and the crescent), Prove and Sample, Full clean, at the derived volume
/// (module docs: the same sums).
#[test]
fn a_rib_dipping_back_across_the_disc_s_plane_is_cut_by_it_twice() {
    let failed = rounds(
        &[
            // near the band's lower edge, 29.87
            (29.9, 20.405_040_288_080, 0.016_461_595_688, 2),
            (30.0, 20.404_898_463_553, 0.016_508_433_155, 2),
            (30.3, 20.404_478_931_955, 0.016_439_026_147, 2),
        ],
        false,
    );
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF6104` topology iii at its lower transition, lean 29.869446 (rb 0.49), where the
/// crease's two arcs from the rail on `a` to the rail on `b` (below it) touch on the rib and
/// reconnect into the two that cross the seam (above it): either side, Prove and Sample, Full
/// clean, at the derived volume (module docs: the same sums), one face more below and two
/// above.
#[test]
fn either_side_of_the_dip_s_lower_transition_builds() {
    let failed = rounds(
        &[
            (29.869, 20.405_084_457_652, 0.016_432_114_793, 1),
            (29.87, 20.405_083_031_314, 0.016_433_251_702, 2),
        ],
        false,
    );
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF6104` topology iii near its upper transition, lean 30.312363 (rb 0.49), where the
/// crescent on the plane between the crease from the rail on `b` and `b`'s ellipse closes up:
/// it narrows much faster than its ends close in (its middle 1.5e-5 mm wide at lean 30.3,
/// 5.3e-6 at 30.305, 5.4e-7 at 30.31), so between about 30.3023 and the transition its
/// vertex on the rib and the ellipse's on `b`'s seam are within the check's reach, the zone
/// (1e-5 mm): no face at the resolution. The plane does not cut the dip there, the crease the
/// one across the seam as past the transition, and the round's cusp past the plane, thinner
/// than the crescent, stays (one face more than the union, a `Closed` record whose bound
/// covers the volume's distance from the truth, 5.8e-11 at 30.3023, and its warning), Prove
/// and Sample, Full clean, at the derived volume; past the transition (30.3124, 30.3125)
/// nothing is left out.
#[test]
fn a_crescent_narrower_than_the_resolution_is_not_cut() {
    let mut failed = rounds(
        &[
            (30.302_3, 20.404_475_749_520, 0.016_437_862_471, 1),
            (30.305, 20.404_472_014_272, 0.016_436_489_274, 1),
            (30.31, 20.404_465_099_007, 0.016_433_926_241, 1),
            (30.312, 20.404_462_333_578, 0.016_432_893_828, 1),
            (30.312_36, 20.404_461_835_842, 0.016_432_707_561, 1),
        ],
        true,
    );
    failed.extend(rounds(
        &[
            (30.312_4, 20.404_461_780_538, 0.016_432_686_857, 1),
            (30.312_5, 20.404_461_642_281, 0.016_432_635_089, 1),
        ],
        false,
    ));
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
