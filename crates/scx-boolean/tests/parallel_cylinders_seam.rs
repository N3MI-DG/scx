// Written for solidcorex. Apache-2.0.
//! Two parallel cylinders touching along a line, the second's seam beside it (PF3885, the
//! cylinder-against-cylinder half of PF3445).
//!
//! `A`: radius `r1` 12.5 on the z axis over z 0..10, its seam turned to `sa` (0: on the ruling
//! the two touch at; a quarter turn: away from it; half the lens's half angle `alpha` on `A`,
//! or `+-alpha`, a chord end: beside the ruling, where with `B`'s seam at `f = -1/2`, `-1`,
//! `+1` the two seams stand at the same depth, neither on the ruling, and neither is the line). `B`: radius `r2` (12.5 or 5) over z 2..8,
//! its axis at `(d, 0)` with `d = r1 + r2 - depth`, so the two overlap in a lens `depth` deep
//! whose chord `B` sees at the half angle `beta` from its axis; `B`'s seam turned to
//! `pi + f beta`: `f = 0` on the ruling, `+-1/2` inside the lens, `+-1` on a chord end, 1.5 and 2
//! just outside it (still within coincidence of `A`'s wall at the thin depths), 3 past that.
//!
//! A depth under the coincidence (1e-5) is a line touch (the 12-12 depth ruling): the union is
//! two solids at an edge of four fins (D5, PF3356), the lens is gone from the common part
//! (Brett 12-12, PF3173: empty, named and recorded over the lens's closed form), and the
//! differences are the operands, wherever either seam stands. Before PF3885 the seam inside
//! the lens or on a chord end gave one solid (its lying piece and the rim stretches split the
//! touch), just outside it `Defect(Build)`, and the common part refused
//! `ThinnerThanResolution` where other seams gave empty. At 2e-5 the lens is real: every op
//! builds its closed form.
//!
//! The closed forms: the lens is the circles' overlap (two circular segments) times the
//! common height 6; the union, each difference and the common part follow from it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

const R1: f64 = 12.5;
const HIGH: f64 = 6.0;
/// The coincidence of the made cylinders (the resolution's default zone).
const COINCIDENCE: f64 = 1e-5;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The area two circles of radii `r1`, `r2` with centres `d` apart share.
fn lens(r1: f64, r2: f64, d: f64) -> f64 {
    let a1 = r1 * r1 * fmath::acos((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1));
    let a2 = r2 * r2 * fmath::acos((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2));
    let k = 0.5 * ((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2)).sqrt();
    a1 + a2 - k
}

/// `A`, `B` and the lens's volume.
fn operands(r2: f64, depth: f64, sa: f64, f: f64) -> (Brep, Brep, f64) {
    let doc = Document::default();
    let d = R1 + r2 - depth;
    let beta = fmath::acos(((d * d + r2 * r2 - R1 * R1) / (2.0 * d * r2)).min(1.0));
    let s = PI + f * beta;
    let za = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(sa), fmath::sin(sa), 0.0),
    )
    .unwrap();
    let zb = Frame::new(
        Point3::new(d, 0.0, 2.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(s), fmath::sin(s), 0.0),
    )
    .unwrap();
    let a = made::cylinder(&za, Length::from_mm(R1), Length::from_mm(10.0), &doc)
        .unwrap()
        .body;
    let b = made::cylinder(&zb, Length::from_mm(r2), Length::from_mm(HIGH), &doc)
        .unwrap()
        .body;
    (a, b, lens(R1, r2, d) * HIGH)
}

fn run(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    contacts: Contacts,
) -> Result<Result<Done<NoItems>, String>, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx)?;
    // An empty result has no body to hold to the contract ([`crate::x::gone`] checks it).
    if done.body.faces().next().is_none() {
        return Ok(Ok(done));
    }
    Ok(scx_check::contract(&done.body, &mut cx, contacts)
        .map(|_| done)
        .map_err(|e| format!("{e:?}")))
}

#[test]
fn parallel_cylinders_touching_beside_a_seam_read_alike_wherever_the_seams_stand() {
    let mut bad = Vec::new();
    for r2 in [12.5, 5.0] {
        for depth in [2e-6, 6e-6, 9e-6, 2e-5] {
            let thin = depth < COINCIDENCE;
            // A's seam on the ruling or a quarter turn off it, with B's anywhere; or beside the
            // ruling inside the lens (half its half angle `alpha` off, or on a chord end), with
            // B's at the mirror point (both seams off the ruling at the same depth, neither the
            // line), on a chord end, or past the lens
            let d = R1 + r2 - depth;
            let alpha = fmath::acos(((d * d + R1 * R1 - r2 * r2) / (2.0 * d * R1)).min(1.0));
            let everywhere = [0.0, 0.5, -0.5, 1.0, -1.0, 1.5, 2.0, 3.0].as_slice();
            let beside = [-0.5, -1.0, 1.0, 3.0].as_slice();
            let seams = [
                (0.0, 0.0, everywhere),
                (FRAC_PI_2, 0.0, everywhere),
                (0.5 * alpha, -0.5, beside),
                (alpha, -1.0, beside),
                (-alpha, 1.0, beside),
            ];
            for (sa, mirror, fs) in seams {
                for &f in fs {
                    // A's seam inside the lens with B's elsewhere inside it: the union is PF3978's
                    // (main's answers kept, not this row's); every other op is held here
                    let open = sa != 0.0 && sa != FRAC_PI_2 && f != mirror && f != 3.0;
                    let (a, b, cap) = operands(r2, depth, sa, f);
                    let (va, vb) = (vol(&a), vol(&b));
                    // a lens thinner than the coincidence is a touch: the union holds the line
                    // as an edge of four fins (strict radial order), and every volume stands
                    // off by up to the lens
                    let (contacts, slack) = if thin {
                        (Contacts::Radial, cap + 1e-7)
                    } else {
                        (Contacts::Refused, 1e-7)
                    };
                    let cases = [
                        (&a, &b, BooleanOp::Union, va + vb - cap, "union"),
                        (&b, &a, BooleanOp::Union, va + vb - cap, "union flipped"),
                        (&a, &b, BooleanOp::Subtract, va - cap, "a less b"),
                        (&b, &a, BooleanOp::Subtract, vb - cap, "b less a"),
                        (&a, &b, BooleanOp::Intersect, cap, "common"),
                        (&b, &a, BooleanOp::Intersect, cap, "common flipped"),
                    ];
                    for (x, y, op, want, what) in cases {
                        let tag = format!("r2 {r2} depth {depth:e} sa {sa} f {f} {what}");
                        match run(x, y, op, contacts) {
                            Ok(Err(e)) => bad.push(format!("{tag}: contract {e}")),
                            Ok(Ok(done)) if done.body.faces().next().is_none() => {
                                // Only the thin lens alone may be gone.
                                if !thin || op != BooleanOp::Intersect {
                                    bad.push(format!("{tag}: empty"));
                                }
                                crate::x::gone(&done, want, &tag);
                            }
                            Ok(Ok(done)) => {
                                let body = done.body;
                                let got = vol(&body);
                                let solids = body.regions().filter(|r| r.is_solid()).count();
                                let fours = body.edges().filter(|e| e.fins().len() == 4).count();
                                println!(
                                    "{tag}: built {got} (want {want}), {solids} solids, {fours} four-fin"
                                );
                                if open && op == BooleanOp::Union {
                                    continue;
                                }
                                if thin && op == BooleanOp::Union && (solids, fours) != (2, 1) {
                                    bad.push(format!(
                                        "{tag}: {solids} solids, {fours} four-fin edges"
                                    ));
                                }
                                if thin && op == BooleanOp::Intersect {
                                    bad.push(format!("{tag}: built a lens under the resolution"));
                                }
                                if (got - want).abs() > slack {
                                    bad.push(format!("{tag}: {got}, want {want}"));
                                }
                            }
                            Err(_) if open && op == BooleanOp::Union => {}
                            Err(e) => bad.push(format!("{tag}: refused {e:?}")),
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} failures: {bad:#?}", bad.len());
}
