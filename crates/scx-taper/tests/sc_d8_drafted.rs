// Written for solidcorex. Apache-2.0.
//! solidcore `solidcore-ops/tests/boolean.rs` drafted-block tests of batch D8 (row PF5057),
//! tangency-labs/solidcraft#32349 and its #32502 review, on [`scx_taper::extrude`]:
//!
//! - `a_drafted_block_less_a_box_whose_walls_its_top_stops_a_hair_inside`
//! - `a_drafted_block_less_a_notched_box_whose_strip_is_u_shaped`
//!
//! A `60k x 40k x 25k` block, its four sides drafted about the base to lean in by
//! `s = (3k + g) / 25k` (the pin drafts the box's sides; here the same solid is the base
//! rectangle extruded with that taper), less, joined with or intersected with the box over
//! `[3k, 57k] x [3k, 37k]` from `3k` up to `28k`, for `k` 0.01, 1 and 1000, at the origin and
//! moved to `(100000, -200000, 50000)`. The drafted sides cross the box's walls at
//! `z* = 3k / s`, `g / s` below the top, whose edges stop `g` inside the walls; between the
//! crossing and the top each side lies within `g` of its wall. With `A(z)` the drafted section
//! `(60k - 2 s z)(40k - 2 s z)` and `F` its integral, the box's part in the block is
//! `I = (54k)(34k)(z* - 3k) + F(z*, 25k)`: the cut is `F(0, 25k) - I`, the union
//! `F(0, 25k) + (54k)(34k)(25k) - I`, the intersection `I`.
//!
//! The notched test takes a notch `k` wide (in x) over `y` in `[13k, 18k]` out of the top of
//! the tool's wall `x = 3k`, down to `zp = z* + f h`, `h = 25k - z*`: the block's side strip
//! inside the wall and the wall's strip are U-shaped. The notch's part of the block,
//! `Q = 5k ((4k)(25k - zp) - s (25k^2 - zp^2) / 2)`, goes with it: the cut is two solids,
//! `F(0, 25k) - I + Q`, the union `F(0, 25k) + T - I + Q` with `T` the notched tool's volume,
//! the intersection `I - Q`.
//!
//! The pin leaves its union at `g` exactly the intersection tolerance (2e-5) open, and a floor
//! at 0.45 h for `g` 5e-6 refused; the first is skipped here as there, the second is not (scx
//! has no such refusal known, so a failure there is a finding).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region, Segment};
use scx_taper::{Span, Taper, extrude};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The box `[o, o + size]`.
fn cuboid(o: [f64; 3], size: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&at(o), size.map(mm), cx).unwrap().body)
}

/// The block of `a x b x c` at `o` with its four sides leaning in by the slope `s` going up.
fn drafted(o: [f64; 3], [a, b, c]: [f64; 3], s: f64) -> Brep {
    let corners = [[0.0, 0.0], [a, 0.0], [a, b], [0.0, b]];
    let outer = (0..4)
        .map(|i| {
            let (p, q) = (corners[i], corners[(i + 1) % 4]);
            Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]))
        })
        .collect();
    let region = Region::new(outer, vec![], Document::default().resolution()).unwrap();
    with_cx(|cx| {
        extrude(
            &region,
            &at(o),
            Span::new(mm(0.0), mm(c)),
            Taper::new(s.atan(), Corner::Extend),
            cx,
        )
        .unwrap()
        .body
    })
}

fn volume(b: &Brep) -> f64 {
    if b.faces().count() == 0 {
        return 0.0;
    }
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

/// One Full clean solid pass of `solids` shells and volume `want` within `bound`, or why not.
fn judge(b: &Brep, solids: usize, want: f64, bound: f64) -> Result<(), String> {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    if !report.list.is_empty() || !report.undecided.is_empty() || report.class != Class::Solid {
        return Err(format!("not Full clean: {report:?}"));
    }
    // solid regions: a hollow solid is one region bounded by two shells
    let n = b.regions().filter(|r| r.is_solid()).count();
    let v = volume(b);
    if n != solids || (v - want).abs() > bound * want {
        return Err(format!(
            "{n} solids (want {solids}) of {v}, closed form {want}"
        ));
    }
    Ok(())
}

fn run(a: &Brep, b: &Brep, how: BooleanOp) -> Result<Brep, String> {
    with_cx(|cx| {
        boolean(a, b, how, cx)
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    })
}

#[test]
#[ignore = "PF5222: at k 0.01 the sliver under the resolution is dropped; Defect(Build)"]
fn a_drafted_block_less_a_box_whose_walls_its_top_stops_a_hair_inside() {
    let mut wrong = Vec::new();
    for k in [0.01, 1.0, 1000.0] {
        let (a, b, c, t) = (60.0 * k, 40.0 * k, 25.0 * k, 3.0 * k);
        for at in [[0.0; 3], [100_000.0, -200_000.0, 50_000.0]] {
            for g in [0.0, 5e-6, 1e-5, 1.5e-5, 1.9e-5, 2e-5, 2.5e-5, 1e-4] {
                let s = (t + g) / c;
                let block = drafted(at, [a, b, c], s);
                let tool = cuboid(
                    [at[0] + t, at[1] + t, at[2] + t],
                    [a - 2.0 * t, b - 2.0 * t, c],
                );
                let section = |p: f64, q: f64| {
                    a * b * (q - p) - (a + b) * s * (q * q - p * p)
                        + 4.0 / 3.0 * s * s * (q * q * q - p * p * p)
                };
                let z = (t / s).min(c);
                let inside = (a - 2.0 * t) * (b - 2.0 * t) * (z - t) + section(z, c);
                let whole = section(0.0, c);
                let union = whole + (a - 2.0 * t) * (b - 2.0 * t) * c - inside;
                for (what, op, want) in [
                    ("cut", BooleanOp::Subtract, whole - inside),
                    ("union", BooleanOp::Union, union),
                    ("intersection", BooleanOp::Intersect, inside),
                ] {
                    // open in the pin: the union at g exactly the intersection tolerance
                    if what == "union" && g == 2e-5 {
                        continue;
                    }
                    let bound = if at[0] == 0.0 { 1e-9 } else { 1e-8 };
                    let r = run(&block, &tool, op).and_then(|got| judge(&got, 1, want, bound));
                    if let Err(e) = r {
                        wrong.push(format!("k {k} at {at:?} g {g} {what}: {e}"));
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

#[test]
#[ignore = "PF5222: at k 0.01 Defect(Trace) and the sliver dropped"]
fn a_drafted_block_less_a_notched_box_whose_strip_is_u_shaped() {
    let mut wrong = Vec::new();
    for k in [0.01, 1.0, 1000.0] {
        let (a, b, c, t) = (60.0 * k, 40.0 * k, 25.0 * k, 3.0 * k);
        let (y1, y2, w) = (13.0 * k, 18.0 * k, k);
        for at in [[0.0; 3], [100_000.0, -200_000.0, 50_000.0]] {
            for g in [5e-6, 1e-5, 1.5e-5, 1.9e-5] {
                for f in [0.3, 0.45] {
                    let s = (t + g) / c;
                    let z = t / s;
                    let zp = z + f * (c - z);
                    let block = drafted(at, [a, b, c], s);
                    let body = cuboid(
                        [at[0] + t, at[1] + t, at[2] + t],
                        [a - 2.0 * t, b - 2.0 * t, c],
                    );
                    let notch = cuboid(
                        [at[0] + t - w, at[1] + y1, at[2] + zp],
                        [2.0 * w, y2 - y1, c + 2.0 * t - zp],
                    );
                    let tool = run(&body, &notch, BooleanOp::Subtract).unwrap();
                    let section = |p: f64, q: f64| {
                        a * b * (q - p) - (a + b) * s * (q * q - p * p)
                            + 4.0 / 3.0 * s * s * (q * q * q - p * p * p)
                    };
                    let inside = (a - 2.0 * t) * (b - 2.0 * t) * (z - t) + section(z, c);
                    let whole = section(0.0, c);
                    let notched = (a - 2.0 * t) * (b - 2.0 * t) * c - w * (y2 - y1) * (t + c - zp);
                    let q = (y2 - y1) * ((t + w) * (c - zp) - s * (c * c - zp * zp) / 2.0);
                    for (what, op, solids, want) in [
                        ("cut", BooleanOp::Subtract, 2, whole - inside + q),
                        ("union", BooleanOp::Union, 1, whole + notched - inside + q),
                        ("intersection", BooleanOp::Intersect, 1, inside - q),
                    ] {
                        let bound = if at[0] == 0.0 { 1e-9 } else { 1e-8 };
                        let r =
                            run(&block, &tool, op).and_then(|got| judge(&got, solids, want, bound));
                        if let Err(e) = r {
                            wrong.push(format!("k {k} at {at:?} g {g} f {f} {what}: {e}"));
                        }
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
