// Written for solidcorex. Apache-2.0.
//! The tapered extrusion primitive (PF5979): a drafted disc is the frustum, a drafted
//! rectangle the frustum of a pyramid, and the case
//! `tapered_stadium` the tapered stadium (with its bosses), by their closed-form volumes.

use scx_lab::case::Value;
use scx_lab::run::{Mode, ModeReport, run, shown_body};
use scx_lab::taper::{Piece, Profile};
use scx_lab::{Point, load};
use scx_num::fmath;

const CASE: &str = include_str!("../cases/tapered_stadium.rhai");
const PI: f64 = core::f64::consts::PI;

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

/// `source` at `point` under Sample: the shown body's report.
fn sample(source: &str, point: &Point) -> ModeReport {
    let case = load(source, point).unwrap_or_default();
    let r = run(&case, &[Mode::Sample]);
    r.modes.into_iter().next().unwrap_or_else(|| unreachable!())
}

/// A frustum of a cone, base radius `r0`, top `r1`, height `h`.
fn frustum(r0: f64, r1: f64, h: f64) -> f64 {
    PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1)
}

fn volume_near(m: &ModeReport, want: f64) {
    assert!(m.not_made.is_none() && m.unmet.is_empty(), "{m:?}");
    let v = m.volume.map_or(f64::NAN, |(v, _)| v);
    // the lab integrates to 1e-10 relative
    assert!(
        (v - want).abs() <= 1e-8 * want,
        "volume {v}, closed form {want}: {m:?}"
    );
}

#[test]
fn a_drafted_disc_is_the_frustum() {
    let script = r#"
        describe("frustum", "a disc drafted");
        let d = param("draft", 5.0, #{ min: 0.0, max: 30.0, unit: "deg" });
        let f = frame([1.0, 2.0, 3.0], [0.0, 1.0, 1.0]);
        let c = tapered(f, disc([0.5, -0.5], 4.0), 6.0, d);
        expect(c, #{ check: "clean", faces: 3 });
        show(c);
    "#;
    for draft in [5.0, 20.0] {
        let m = sample(script, &at(&[("draft", Value::Num(draft))]));
        let r1 = 4.0 - 6.0 * fmath::tan(draft * PI / 180.0);
        volume_near(&m, frustum(4.0, r1, 6.0));
        assert_eq!(m.surfaces.get("cone"), Some(&1), "{m:?}");
        assert_eq!(m.surfaces.get("plane"), Some(&2), "{m:?}");
    }
}

#[test]
fn a_disc_broken_in_two_arcs_drafted_is_the_frustum_in_two_cone_faces() {
    // PF6036: SolidCraft sweeps a boss's circle as the two arcs the sketch's lines break it
    // into, so its cone is two faces; the same frustum
    let script = r#"
        describe("frustum", "a disc in two arcs drafted");
        let c = tapered(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), disc([30.0, 0.0], 10.0, [-90.0, 90.0]), 20.0, 5.0);
        expect(c, #{ check: "clean", faces: 4 });
        show(c);
    "#;
    let m = sample(script, &Point::new());
    let r1 = 10.0 - 20.0 * fmath::tan(5.0 * PI / 180.0);
    volume_near(&m, frustum(10.0, r1, 20.0));
    assert_eq!(m.surfaces.get("cone"), Some(&2), "{m:?}");
    assert_eq!(m.surfaces.get("plane"), Some(&2), "{m:?}");
    // the breaks in order and less than a turn apart; else no profile
    for bad in ["[90.0, -90.0]", "[0.0, 360.0]"] {
        let s = script.replace("[-90.0, 90.0]", bad);
        assert!(load(&s, &Point::new()).is_err(), "{bad}");
    }
}

#[test]
fn the_tapered_stadium_and_its_bosses_have_their_closed_form_volumes() {
    let (r0, l, h) = (10.0, 30.0, 10.0);
    let t = fmath::tan(5.0 * PI / 180.0);
    let r1 = r0 - h * t;
    // the section at height z is a disc of radius rho and a 2 rho x L rectangle
    let stadium = frustum(r0, r1, h) + l * h * (r0 + r1);
    let boss = |rise: f64| frustum(r1, r1 - rise * t, rise);
    for (rise, cones) in [
        (0.0, "through"),
        (10.0, "through"),
        (10.0, "above"),
        (20.0, "above"),
    ] {
        let m = sample(
            CASE,
            &at(&[
                ("rise", Value::Num(rise)),
                ("cones", Value::Text(cones.into())),
            ]),
        );
        volume_near(&m, stadium + 2.0 * boss(rise));
    }
}

/// PF6094: the stadium built from its three profiles each drafted on its own is the waist
/// and the two bosses touching only along the bottom arcs (the waist's arc walls flare to
/// R + z t, the cones narrow to R - z t), so 12 faces: the waist's bottom, top and two side
/// walls (planes) and two arc walls (cones), each boss's bottom and cap (planes) and cone.
#[test]
fn the_stadium_in_pieces_is_the_waist_and_the_bosses_apart() {
    let (r0, l, h): (f64, f64, f64) = (10.0, 30.0, 10.0);
    let t = fmath::tan(5.0 * PI / 180.0);
    // the waist's section at height z: the 2 w x L strip less both discs' parts in it,
    // w = R - z t, rho = R + z t; midpoint rule over s = sqrt z, where it is smooth
    let section = |z: f64| {
        let (w, rho) = (r0 - z * t, r0 + z * t);
        let disc = w * (rho * rho - w * w).max(0.0).sqrt() + rho * rho * fmath::asin(w / rho);
        2.0 * w * l - 2.0 * disc
    };
    let n = 20_000;
    let ds = h.sqrt() / f64::from(n);
    let waist: f64 = (0..n)
        .map(|i| {
            let s = (f64::from(i) + 0.5) * ds;
            section(s * s) * 2.0 * s * ds
        })
        .sum();
    for rise in [0.0, 10.0] {
        let m = sample(
            CASE,
            &at(&[
                ("rise", Value::Num(rise)),
                ("construction", Value::Text("pieces".into())),
            ]),
        );
        let boss = frustum(r0, r0 - (h + rise) * t, h + rise);
        volume_near(&m, waist + 2.0 * boss);
        assert_eq!(m.counts.map(|c| c[0]), Some(12), "{m:?}");
        assert_eq!(m.surfaces.get("plane"), Some(&8), "{m:?}");
        assert_eq!(m.surfaces.get("cone"), Some(&4), "{m:?}");
    }
}

#[test]
fn a_stadium_offset_starts_its_line_on_the_circle() {
    let p = Profile::Stadium {
        ends: [[0.0, 0.0], [30.0, 0.0]],
        radius: 10.0,
        offset: 1e-3,
    };
    let pieces = p.pieces().unwrap_or_default();
    assert_eq!(pieces.len(), 4);
    let Some(&Piece::Line { start, end }) = pieces.first() else {
        unreachable!("{pieces:?}")
    };
    assert_eq!(end, [30.0, -10.0]);
    assert_eq!(start[0], 1e-3);
    assert!(
        (fmath::hypot(start[0], start[1]) - 10.0).abs() < 1e-14,
        "{start:?}"
    );
    // the arc about a closes the loop at the line's start, more than half way round
    let Some(&Piece::Arc { end, from, to, .. }) = pieces.last() else {
        unreachable!("{pieces:?}")
    };
    assert_eq!(end, start);
    assert!(to - from > PI && to - from < PI + 1e-3, "{from} {to}");
    let none = Profile::Stadium {
        ends: [[0.0, 0.0], [30.0, 0.0]],
        radius: 10.0,
        offset: 10.0,
    };
    assert!(none.pieces().is_none());
}

/// A rectangle drafted along a frame's x axis (either sense of corners): the section
/// `(a - 2 t z)(b - 2 t z)`, so `V = a b h - t (a + b) h^2 + 4 t^2 h^3 / 3`; 6 planes.
#[test]
fn a_drafted_rectangle_along_x_is_the_frustum_of_a_pyramid() {
    let script = r#"
        describe("block", "a rectangle drafted");
        let turn = choice("turn", "ccw", ["ccw", "cw"]);
        let f = frame([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let corners = [[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.0]];
        if turn == "cw" { corners.reverse(); }
        let b = tapered(f, polygon(corners), 2.0, 10.0);
        expect(b, #{ check: "clean", faces: 6 });
        show(b);
    "#;
    let (a, b, h) = (4.0, 3.0, 2.0);
    let t = fmath::tan(10.0 * PI / 180.0);
    let want = a * b * h - t * (a + b) * h * h + 4.0 * t * t * h * h * h / 3.0;
    for turn in ["ccw", "cw"] {
        let m = sample(script, &at(&[("turn", Value::Text(turn.into()))]));
        volume_near(&m, want);
        assert_eq!(m.surfaces.get("plane"), Some(&6), "{m:?}");
    }
    assert!(
        Profile::Polygon(vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]])
            .pieces()
            .is_none()
    );
}

/// The waist (PF5990), the stadium without its discs: bounded by the lines and by both
/// circles' arcs from outside, those arcs clockwise. Undrafted it is the `2 R L - pi R^2`
/// prism; drafted, the arcs' walls lean away from the circles' centres.
#[test]
fn the_waist_is_the_stadium_without_its_discs() {
    let script = r#"
        describe("block", "the waist undrafted");
        let f = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let w = tapered(f, waist([0.0, 0.0], [30.0, 0.0], 10.0), 4.0, 0.0);
        expect(w, #{ check: "clean", faces: 6 });
        show(w);
    "#;
    let m = sample(script, &Point::new());
    volume_near(&m, (2.0 * 10.0 * 30.0 - PI * 100.0) * 4.0);
    let w = Profile::Waist {
        ends: [[0.0, 0.0], [30.0, 0.0]],
        radius: 10.0,
        offset: 0.0,
    };
    let pieces = w.pieces().unwrap();
    for p in &pieces {
        if let &Piece::Arc {
            from,
            to,
            clockwise,
            ..
        } = p
        {
            assert!(clockwise && to < from && to >= from - 2.0 * PI, "{p:?}");
        }
    }
    // circles that touch leave no waist
    let touching = Profile::Waist {
        ends: [[0.0, 0.0], [20.0, 0.0]],
        radius: 10.0,
        offset: 0.0,
    };
    assert!(touching.pieces().is_none());
}

/// PF6094 (t2, 1220zzLZ): merged, cones above, halves: circle a's top break is where the
/// drafted right-hand line meets the top's circle, not `offset` along. With u from
/// P = (o, -sqrt(R^2 - o^2)) to (L, -R), n its left normal, c = n.P, s0 = u.P and d = H tan:
/// Q = (c + d) n + s u, s = s0 sqrt(1 - 2 d / (R - c)), x = 0.000955255305 at o = 1e-3 and
/// 5 degrees. At that offset and at 7.46e-5 and 15 degrees, before Fillet1: the break's
/// generator runs up the boss from Q, both its ends on Q's generator to 1e-7 mm, and only one
/// vertex lies within 1e-3 of Q (no stray break beside the joint). After Fillet1 (at 5e-4 in
/// place of 1e-3, PF6164) the generator, extended down to the round, on Q's to the zone, and
/// no stray vertex at Q. The face gates met.
#[test]
fn the_raised_halves_break_where_the_drafted_line_meets_the_top() {
    let (r0, l, h): (f64, f64, f64) = (10.0, 30.0, 10.0);
    for (o, draft) in [(1e-3_f64, 5.0_f64), (0.000_074_612_531_254_136_48, 15.0)] {
        let d = h * fmath::tan(draft * PI / 180.0);
        // the line from P = (o, -sqrt(R^2 - o^2)) to (L, -R): its unit u, left normal n
        let un = |o: f64| {
            let p = [o, -((r0 - o) * (r0 + o)).sqrt()];
            let (ux, uy) = (l - p[0], -r0 - p[1]);
            let ul = fmath::hypot(ux, uy);
            let u = [ux / ul, uy / ul];
            (p, u, [-u[1], u[0]])
        };
        let c_at = |o: f64| {
            let (p, _, n) = un(o);
            n[0] * p[0] + n[1] * p[1]
        };
        let s0_at = |o: f64| {
            let (p, u, _) = un(o);
            u[0] * p[0] + u[1] * p[1]
        };
        let q_at = |o: f64, s: f64| {
            let (_, u, n) = un(o);
            let c = c_at(o);
            [(c + d) * n[0] + s * u[0], (c + d) * n[1] + s * u[1], h]
        };
        if o == 1e-3 {
            let s = s0_at(o) * (1.0 - 2.0 * d / (r0 - c_at(o))).sqrt();
            let q = q_at(o, s);
            assert!((q[0] - 0.000_955_255_305).abs() < 1e-12, "{q:?}");
        }
        // Fillet1 at o >= 9e-4 (5 degrees) on this body is invalid (FacesCross; before the Q
        // split a blend_trim defect), and the round's end on the break drifts off it with
        // the offset (2.6e-6 mm at 7.46e-5 and 15 degrees, 1.01e-5 at 8e-4): a round bug of
        // its own, PF6164. After Fillet1 the check runs at 5e-4 instead.
        let rounds = if o == 1e-3 {
            vec![("none", o), ("on", 5e-4)]
        } else {
            vec![("none", o), ("on", o)]
        };
        for (fillet1, o) in rounds {
            let s = s0_at(o) * (1.0 - 2.0 * d / (r0 - c_at(o))).sqrt();
            let q = q_at(o, s);
            let point = at(&[
                ("rise", Value::Num(10.0)),
                ("offset", Value::Num(o)),
                ("draft", Value::Num(draft)),
                ("cones", Value::Text("above".into())),
                ("discs", Value::Text("halves".into())),
                ("fillet1", Value::Text(fillet1.into())),
            ]);
            let case = load(CASE, &point).unwrap_or_default();
            let m = sample(CASE, &point);
            assert!(
                m.not_made.is_none() && m.unmet.is_empty(),
                "{o} {fillet1}: {m:?}"
            );
            let body = shown_body(&case, Mode::Sample).unwrap();
            let gap = |v: scx_num::vector3d::Point3| {
                let e = [v.x - q[0], v.y - q[1], v.z - q[2]];
                (e[0] * e[0] + e[1] * e[1] + e[2] * e[2]).sqrt()
            };
            let near = body.vertices().filter(|v| gap(v.point()) < 1e-3).count();
            let angle = |v: scx_num::vector3d::Point3| fmath::atan2(v.y, v.x);
            let want = fmath::atan2(q[1], q[0]);
            // the break's generator: the edge from the boss's cap (z = H + rise) down the
            // cone near Q's angle, both its ends on Q's generator
            let up = body.edges().find(|e| {
                let (a, b) = (e.start().point(), e.end().point());
                let (lo, hi) = if a.z < b.z { (a, b) } else { (b, a) };
                (hi.z - (h + 10.0)).abs() < 1e-6
                    && lo.z < h + 1e-3
                    && (angle(hi) - want).abs() < 1e-3
                    && fmath::hypot(hi.x, hi.y) < r0
            });
            let up = up.unwrap_or_else(|| panic!("{o} {draft} {fillet1}: no break up the boss"));
            let ends = [up.start().point(), up.end().point()];
            // before the round to 1e-7 mm; after it the round extends the generator down the
            // stadium's end cone to its own end, placed to the zone (1e-5 mm)
            let allow = if fillet1 == "none" { 1e-7 } else { 1e-5 };
            for e in ends {
                assert!(
                    (angle(e) - want).abs() * fmath::hypot(e.x, e.y) < allow,
                    "{o} {draft} {fillet1}: break end {e:?} off Q's generator ({want})"
                );
            }
            if fillet1 == "none" {
                // the joint itself: one vertex near Q, at Q, the break's foot
                assert_eq!(near, 1, "{o} {draft}: vertices near Q");
                let foot = if ends[0].z < ends[1].z {
                    ends[0]
                } else {
                    ends[1]
                };
                assert!(gap(foot) < 1e-7, "{o} {draft}: foot {foot:?}, Q {q:?}");
            } else {
                // the round takes the top's corner at Q: no stray vertex left beside it
                assert!(near <= 1, "{o} {draft}: {near} vertices near Q");
            }
        }
    }
}

/// PF6164: Fillet1 on the merged body with raised halves, past the 5e-4 control. Target: at
/// o = 8e-4 and 1e-3 (5 degrees) the rounded body is clean (today 1e-3 is invalid, two
/// faces crossing, from 9e-4 on) and the break's generator, extended down the end cone to
/// the round, keeps both ends on Q's generator to the zone (today 1.01e-5 mm off at 8e-4,
/// before the crossing appears; 2.6e-6 at 7.46e-5 and 15 degrees).
#[test]
#[ignore = "PF6164: Fillet1 on raised halves drifts off the break, then crosses faces from o = 9e-4"]
fn fillet1_on_the_raised_halves_keeps_the_break_on_its_generator_at_any_offset() {
    let (r0, l, h): (f64, f64, f64) = (10.0, 30.0, 10.0);
    let d = h * fmath::tan(5.0 * PI / 180.0);
    for o in [8e-4_f64, 1e-3] {
        let p = [o, -((r0 - o) * (r0 + o)).sqrt()];
        let (ux, uy) = (l - p[0], -r0 - p[1]);
        let ul = fmath::hypot(ux, uy);
        let u = [ux / ul, uy / ul];
        let n = [-u[1], u[0]];
        let c = n[0] * p[0] + n[1] * p[1];
        let s = (u[0] * p[0] + u[1] * p[1]) * (1.0 - 2.0 * d / (r0 - c)).sqrt();
        let q = [(c + d) * n[0] + s * u[0], (c + d) * n[1] + s * u[1]];
        let want = fmath::atan2(q[1], q[0]);
        let point = at(&[
            ("rise", Value::Num(10.0)),
            ("offset", Value::Num(o)),
            ("cones", Value::Text("above".into())),
            ("discs", Value::Text("halves".into())),
            ("fillet1", Value::Text("on".into())),
        ]);
        let m = sample(CASE, &point);
        assert!(m.not_made.is_none() && m.unmet.is_empty(), "{o}: {m:?}");
        let case = load(CASE, &point).unwrap_or_default();
        let body = shown_body(&case, Mode::Sample).unwrap();
        let angle = |v: scx_num::vector3d::Point3| fmath::atan2(v.y, v.x);
        let up = body
            .edges()
            .find(|e| {
                let (a, b) = (e.start().point(), e.end().point());
                let hi = if a.z > b.z { a } else { b };
                (hi.z - (h + 10.0)).abs() < 1e-6
                    && (angle(hi) - want).abs() < 1e-3
                    && fmath::hypot(hi.x, hi.y) < r0
            })
            .unwrap_or_else(|| panic!("{o}: no break up the boss"));
        for e in [up.start().point(), up.end().point()] {
            let off = (angle(e) - want).abs() * fmath::hypot(e.x, e.y);
            assert!(
                off < 1e-5,
                "{o}: break end {e:?} {off} mm off Q's generator"
            );
        }
    }
}
