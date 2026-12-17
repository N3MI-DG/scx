// Written for solidcorex. Apache-2.0.
//! Two extruded ellipses crossed at right angles, the bottom face rounded (row `PF5198`, a
//! user case reduced to plain values). Ellipse A, semi-axes 20 along x and 40 along y,
//! extruded 40; ellipse B, semi-axes 40 along x and 20 along y, extruded 20 and joined. The
//! bottom face is their union: four elliptic arcs meeting at four reflex corners near
//! `(±17.889, ±17.889)`. The walls' tightest radius is `20² / 40 = 10`, at the tips.
//!
//! The rounds of the four bottom edges meet in a mitre at each reflex corner. Under the
//! tightest wall radius each wall's round is the ball rolled along that ellipse alone, so the
//! body's section at height `z` is the union of the two ellipses' inner parallel regions at
//! `d(z) = r - sqrt(r² - (r - z)²)`: the closed form below integrates its area. The pin builds
//! every size here to that closed form (to the 1e-3 it prints); main refused from 9.6 up,
//! the mitre at a reflex corner not traced.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

use scx_blend::{BlendAsk, InsertError, PlanError, Size, TraceError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Finding, Scope, Undecided};
use scx_make::{Span, extrude_joined};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// Ellipse A's semi-axes along x and y (B's are swapped), and the two heights.
const SEMI_X: f64 = 20.0;
const SEMI_Y: f64 = 40.0;
const HEIGHT_A: f64 = 40.0;
const HEIGHT_B: f64 = 20.0;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    in_mode(Proofs::Prove, f)
}

fn in_mode<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// An ellipse of semi-axes `ax`, `ay` about the origin, drawn as four quarter conics joined
/// into one wall (as SolidCraft's extrusion draws one), extruded from 0 to `h`.
fn prism(ax: f64, ay: f64, h: f64, joined: bool) -> Brep {
    let res = Document::default().resolution();
    // from the major axis's end, as a sketch's ellipse drawn by its centre and major end
    // starts there: the walls' seams lie on the bottom face's outline at both tips
    let c = if ay > ax {
        [[0.0, ay], [-ax, 0.0], [0.0, -ay], [ax, 0.0]]
    } else {
        [[ax, 0.0], [0.0, ay], [-ax, 0.0], [0.0, -ay]]
    }
    .map(|[x, y]| Point2::new(x, y));
    let quarters: Vec<Segment> = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::conic(a, Point2::new(a.x + b.x, a.y + b.y), b, FRAC_1_SQRT_2).unwrap()
        })
        .collect();
    with_cx(|cx| {
        extrude_joined(
            &Region::new(quarters, vec![], res).unwrap(),
            &[vec![joined; 4]],
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(h)),
            cx,
        )
    })
    .unwrap()
    .body
}

fn crossed() -> Brep {
    crossed_as(true)
}

fn crossed_as(joined: bool) -> Brep {
    let a = prism(SEMI_X, SEMI_Y, HEIGHT_A, joined);
    let b = prism(SEMI_Y, SEMI_X, HEIGHT_B, joined);
    with_cx(|cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The bottom face's edges: those lying wholly in `z = 0`.
fn bottom_edges(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                p.z.abs() < 1e-9
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Gauss-Legendre nodes and weights on `[-1, 1]`, by Newton's method on `P_n`.
fn gauss(n: u32) -> Vec<(f64, f64)> {
    let nf = f64::from(n);
    (1..=n)
        .map(|i| {
            let mut x = fmath::cos(PI * (f64::from(i) - 0.25) / (nf + 0.5));
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let kf = f64::from(k);
                    (p0, p1) = (p1, ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf);
                }
                dp = nf * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// Ellipse A's inner parallel curve at `d`, and its derivative, at the ellipse's angle `t`.
fn parallel(t: f64, d: f64) -> ([f64; 2], [f64; 2]) {
    let (s, c) = (fmath::sin(t), fmath::cos(t));
    let (a, b) = (SEMI_X, SEMI_Y);
    let w = fmath::hypot(b * c, a * s);
    let dw = (a * a - b * b) * s * c / w;
    // the inward unit normal -(b c, a s) / w and its derivative
    let n = [-b * c / w, -a * s / w];
    let dn = [
        -(-b * s * w - b * c * dw) / (w * w),
        -(a * c * w - a * s * dw) / (w * w),
    ];
    (
        [a * c + d * n[0], b * s + d * n[1]],
        [-a * s + d * dn[0], b * c + d * dn[1]],
    )
}

/// The area swept from the origin by A's parallel curve at `d` from angle `t0` to `t1`.
fn sector(t0: f64, t1: f64, d: f64, nodes: &[(f64, f64)]) -> f64 {
    let (h, m) = (0.5 * (t1 - t0), 0.5 * (t1 + t0));
    h * nodes
        .iter()
        .map(|&(x, w)| {
            let ([px, py], [dx, dy]) = parallel(h * x + m, d);
            w * 0.5 * (px * dy - py * dx)
        })
        .sum::<f64>()
}

/// The area of the union of A's and B's inner parallel regions at `d` (each a convex region
/// while `d` is under the walls' tightest radius 10). B is A mirrored in `x = y`, so the
/// lens they share is eight times the sector A's curve sweeps from the x axis to the
/// diagonal.
fn section(d: f64, nodes: &[(f64, f64)]) -> f64 {
    let one: f64 = (0..4)
        .map(|k| {
            let t = FRAC_PI_2 * f64::from(k);
            sector(t, t + FRAC_PI_2, d, nodes)
        })
        .sum();
    let (mut lo, mut hi) = (0.0, FRAC_PI_2);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        let ([x, y], _) = parallel(mid, d);
        if x > y {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    2.0 * one - 8.0 * sector(0.0, 0.5 * (lo + hi), d, nodes)
}

/// The rounded body's volume: the joined prisms less, at each height `z = r (1 - cos φ)`
/// under `r`, the section lost to the parallel regions at `d = r (1 - sin φ)`.
fn want(r: f64) -> f64 {
    let nodes = gauss(60);
    let full = section(0.0, &nodes);
    // B adds to A its own area less the lens they share, `full - πab`, up to its height
    let base = PI * SEMI_X * SEMI_Y * HEIGHT_A + (full - PI * SEMI_X * SEMI_Y) * HEIGHT_B;
    let lost: f64 = nodes
        .iter()
        .map(|&(x, w)| {
            let phi = (x + 1.0) * PI / 4.0;
            w * (full - section(r * (1.0 - fmath::sin(phi)), &nodes)) * r * fmath::sin(phi)
        })
        .sum::<f64>()
        * PI
        / 4.0;
    base - lost
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// How far `b`'s volume may lie from its closed form: every face within the part's zone of
/// the true boundary moves the volume by at most that times the boundary's area. (The faces'
/// recorded rim accuracy is not used: under Prove a rim here records far more than the body
/// misses by, which would make the bound empty.)
fn reach(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-6).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let boundary = area(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value;
    b.resolution().zone().mm() * boundary
}

/// The round of size `r` builds in both modes to its closed form, the walls drawn joined
/// or as four quarters each; Full-clean where `clean`.
fn rounds_to_its_closed_form(r: f64, clean: bool) {
    for joined in [true, false] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let _ = rounds_in(r, joined, proofs, clean);
        }
    }
}

fn rounds_in(r: f64, joined: bool, proofs: Proofs, clean: bool) -> Brep {
    let body = crossed_as(joined);
    let edges = bottom_edges(&body);
    // the four arcs, split at each ellipse's seam at a tip (joined) or at all four tips
    assert_eq!(edges.len(), if joined { 6 } else { 8 }, "{edges:?}");
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let b = in_mode(proofs, |cx| blend(&body, &[ask], cx))
        .unwrap_or_else(|err| panic!("r {r}, {proofs:?}, joined {joined}: {err}"))
        .done
        .body;
    if clean {
        let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(
            report.list.is_empty(),
            "r {r}, {proofs:?}, joined {joined}: {report:?}"
        );
        assert!(
            report.undecided.is_empty(),
            "r {r}, {proofs:?}, joined {joined}: {report:?}"
        );
        assert_eq!(
            report.class,
            scx_check::Class::Solid,
            "r {r}, {proofs:?}, joined {joined}"
        );
    }
    let (got, want, reach) = (vol(&b), want(r), reach(&b));
    assert!(
        (got - want).abs() <= reach,
        "r {r}, {proofs:?}, joined {joined}: {got}, not {want} within {reach}"
    );
    b
}

/// The closed form against the base body's volume, and the pin's figures (printed to 1e-3).
#[test]
fn the_crossed_ellipses_closed_form_holds() {
    let base = vol(&crossed());
    assert!(
        (base - want(0.0)).abs() < 1e-9 * base,
        "{base} vs {}",
        want(0.0)
    );
    for (r, pin) in [
        (9.0, 117_098.662),
        (9.6, 116_559.287),
        (9.9, 116_277.613),
        (9.99, 116_191.561),
    ] {
        assert!((want(r) - pin).abs() < 1e-3, "r {r}: {} vs {pin}", want(r));
    }
}

/// Under the tightest wall radius the four mitres at the reflex corners build (row `PF5198`).
#[test]
fn crossed_ellipses_round_at_9() {
    rounds_to_its_closed_form(9.0, true);
}

#[test]
fn crossed_ellipses_round_at_9_6() {
    rounds_to_its_closed_form(9.6, true);
}

#[test]
fn crossed_ellipses_round_at_9_9() {
    rounds_to_its_closed_form(9.9, true);
}

/// A hundredth under the tightest wall radius the mitres build too, to the closed form (row
/// PF5231). The wall rails of the runs that pass a tip inside them (not at a seam) run on a
/// centre-curve spine whose wall contact moves a thousand times as fast as it at the tip:
/// their pcurves bulge up to 7.1e-4 from the rows between nodes 3e-7 apart, and the rows
/// stand up to 1.5e-5 off the wall. Under Prove each rail records what it is, certified (its
/// pcurve's gap enclosed, its edge's stand-off past the zone as its accuracy): no
/// `PcurveOffEdge` or `EdgeOffFace`. Under Sample the pin's knot-span samples read the
/// stand-off of the two tip rails at a third of it (a bulge narrower than a span) and two
/// other rails' pcurve gaps half a percent short, so those findings stay there (the Sample
/// arm's gap, a row of its own). Not yet Full-clean in either mode: the bottom face's rails
/// at a tip, of radius 0.01 there, read `TrimShape` and `CurveShape` (row PF5247), and pairs
/// of faces are left undecided `SsiRefused` (row PF5248); those stay as they were.
#[test]
fn crossed_ellipses_round_at_9_99() {
    for joined in [true, false] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let b = rounds_in(9.99, joined, proofs, false);
            let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
            let at = format!("{proofs:?}, joined {joined}: {report:?}");
            let sampled = proofs == Proofs::Sample;
            for f in &report.list {
                let rail = matches!(
                    f,
                    Finding::PcurveOffEdge { .. } | Finding::EdgeOffFace { .. }
                );
                assert!(
                    matches!(f, Finding::TrimShape { .. } | Finding::CurveShape { .. })
                        || (sampled && rail),
                    "{at}"
                );
            }
            for u in &report.undecided {
                assert!(
                    matches!(
                        u,
                        Undecided::SsiRefused { .. } | Undecided::CurveShape { .. }
                    ),
                    "{at}"
                );
            }
        }
    }
}

/// Over the walls' tightest radius 10, at the four tips, the round is refused naming the
/// largest radius that builds, just under 10, and an edge through a tip (row `PF5199`; the
/// pin names 9.99 at the tip `(0, -40)`): the fit is built to be named, and before the
/// mitres at the reflex corners built at it no size was named.
#[test]
fn crossed_ellipses_round_over_the_wall_radius_names_the_size_that_builds() {
    for joined in [true, false] {
        let body = crossed_as(joined);
        let edges = bottom_edges(&body);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(Length::from_mm(10.0)),
                section: Section::Circle,
            };
            let case = format!("joined {joined}, {proofs:?}");
            let Err(err) = in_mode(proofs, |cx| blend(&body, &[ask], cx)) else {
                panic!("{case}: a ball as wide as the wall's tightest radius built");
            };
            let InsertError::Plan(PlanError::Trace {
                cause: TraceError::OffsetCollapses { edge, fits, .. },
                ..
            }) = err
            else {
                panic!("{case}: {err}");
            };
            assert!(9.98 < fits && fits < 10.0, "{case}: {fits}");
            let e = body.edge(edge).unwrap();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("{case}: {edge:?} has no curve");
            };
            let tips = [[0.0, SEMI_Y], [0.0, -SEMI_Y], [SEMI_Y, 0.0], [-SEMI_Y, 0.0]];
            let through = (0..=64).any(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 64.0);
                tips.iter()
                    .any(|t| fmath::hypot(p.x - t[0], p.y - t[1]) < 1.0)
            });
            assert!(through, "{case}: {edge:?} does not run through a tip");
        }
    }
}

/// The point at angle `t` of the ellipse about the origin of semi-axis vectors `u` and `v`.
fn on(u: [f64; 2], v: [f64; 2], t: f64) -> Point2 {
    let (c, s) = (fmath::cos(t), fmath::sin(t));
    Point2::new(u[0] * c + v[0] * s, u[1] * c + v[1] * s)
}

/// The arc of that ellipse from angle `t0` to `t1` (under half a turn apart) as one conic:
/// its middle weight `cos(Δ/2)` and its apex the middle point pushed out by `1 / w`.
fn arc(u: [f64; 2], v: [f64; 2], t0: f64, t1: f64) -> Segment {
    let w = fmath::cos(0.5 * (t1 - t0));
    let m = on(u, v, 0.5 * (t0 + t1));
    Segment::conic(on(u, v, t0), Point2::new(m.x / w, m.y / w), on(u, v, t1), w).unwrap()
}

/// The turned ellipse `e2` of the user's design (row `PF5199`): semi-axes 40 and 20, its
/// 20 mm axis pointing at `(0.465, 19.995)`; its major and minor semi-axis vectors.
fn e2_axes() -> ([f64; 2], [f64; 2]) {
    let n = fmath::hypot(0.465, 19.995);
    let (vx, vy) = (0.465 / n, 19.995 / n);
    ([SEMI_Y * vy, -SEMI_Y * vx], [SEMI_X * vx, SEMI_X * vy])
}

/// Where `e2`'s implicit form reads `p`: negative inside, positive outside.
fn e2_level(p: Point2) -> f64 {
    let (u, v) = e2_axes();
    let a = (p.x * u[0] + p.y * u[1]) / (SEMI_Y * SEMI_Y);
    let b = (p.x * v[0] + p.y * v[1]) / (SEMI_X * SEMI_X);
    a * a + b * b - 1.0
}

/// `e2`'s angle at a point on it.
fn e2_angle(p: Point2) -> f64 {
    let (u, v) = e2_axes();
    let a = (p.x * u[0] + p.y * u[1]) / (SEMI_Y * SEMI_Y);
    let b = (p.x * v[0] + p.y * v[1]) / (SEMI_X * SEMI_X);
    fmath::atan2(b, a).rem_euclid(2.0 * PI)
}

/// The angles on `e1` (semi-axes 20 along x, 40 along y) where it crosses `e2`, one per
/// quadrant, by bisection on `e2`'s implicit form.
fn e1_crossings() -> [f64; 4] {
    let (u, v) = ([SEMI_X, 0.0], [0.0, SEMI_Y]);
    core::array::from_fn(|q| {
        let mut lo = FRAC_PI_2 * q as f64;
        let mut hi = lo + FRAC_PI_2;
        let below = e2_level(on(u, v, lo)) < 0.0;
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if (e2_level(on(u, v, mid)) < 0.0) == below {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    })
}

/// The user's design (row `PF5199`) from plain values: `e1` (20 x 40) extruded whole to 40
/// as drawn in a sketch holding both ellipses (its arcs cut where `e2` crosses it and at its
/// axes, one wall from `(20, 0)`), and only `e2`'s lobe outside `e1` on the `-x` side
/// extruded 20 and joined.
fn turned_lobe() -> Brep {
    let res = Document::default().resolution();
    let (u1, v1) = ([SEMI_X, 0.0], [0.0, SEMI_Y]);
    let x = e1_crossings();
    let stops = [
        0.0,
        x[0],
        FRAC_PI_2,
        x[1],
        PI,
        x[2],
        3.0 * FRAC_PI_2,
        x[3],
        2.0 * PI,
    ];
    let walls: Vec<Segment> = stops.windows(2).map(|w| arc(u1, v1, w[0], w[1])).collect();
    let (u2, v2) = e2_axes();
    let (s2, s3) = (e2_angle(on(u1, v1, x[1])), e2_angle(on(u1, v1, x[2])));
    let lobe = vec![
        arc(u2, v2, s2, PI),
        arc(u2, v2, PI, s3),
        arc(u1, v1, x[2], PI),
        arc(u1, v1, PI, x[1]),
    ];
    let a = with_cx(|cx| {
        extrude_joined(
            &Region::new(walls, vec![], res).unwrap(),
            &[vec![true; 8]],
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(HEIGHT_A)),
            cx,
        )
    })
    .unwrap()
    .body;
    let b = with_cx(|cx| {
        extrude_joined(
            &Region::new(lobe, vec![], res).unwrap(),
            &[vec![false, true, false, true]],
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(HEIGHT_B)),
            cx,
        )
    })
    .unwrap()
    .body;
    with_cx(|cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The user's design as drawn (row `PF5199`): `e1` whole to 40 and `e2`'s turned lobe to
/// 20 have the volume of their closed form. A conic arc sweeps from the centre the area
/// `|u x v| / 2` per unit of its angle, so the lobe is `e2`'s sector between the crossings
/// less `e1`'s, each `400` times its angle.
#[test]
fn the_turned_lobe_is_its_closed_form() {
    let body = turned_lobe();
    assert_eq!((body.faces().count(), body.edges().count()), (5, 9));
    let x = e1_crossings();
    let (u1, v1) = ([SEMI_X, 0.0], [0.0, SEMI_Y]);
    let (s2, s3) = (e2_angle(on(u1, v1, x[1])), e2_angle(on(u1, v1, x[2])));
    let lobe = 0.5 * SEMI_X * SEMI_Y * ((s3 - s2) - (x[2] - x[1]));
    let want = PI * SEMI_X * SEMI_Y * HEIGHT_A + lobe * HEIGHT_B;
    let got = vol(&body);
    assert!((got - want).abs() < 1e-9 * want, "{got} vs {want}");
    assert_eq!(bottom_edges(&body).len(), 3);
}

/// At the walls' tightest radius 10 the round of the turned lobe's bottom loop is refused
/// naming the largest radius that builds, just under 10, on an edge through a tip (row
/// `PF5199`; SolidCraft's user design refused it with no size: a station at `e1`'s tip
/// `(0, -40)` has no Newton root). No station of the pin's 17 along that edge lands on the
/// tip, where the wall's radius is the ball's: the face's least radius is read between them.
/// Under Prove the fit is not named: the round at it is refused (the size is named only where
/// it builds).
#[test]
fn turned_lobe_round_at_the_wall_radius_names_the_size_that_builds() {
    let body = turned_lobe();
    let edges = bottom_edges(&body);
    let (u2, _) = e2_axes();
    let tips = [[0.0, SEMI_Y], [0.0, -SEMI_Y], [-u2[0], -u2[1]]];
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let ask = BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(Length::from_mm(10.0)),
            section: Section::Circle,
        };
        let Err(err) = in_mode(proofs, |cx| blend(&body, &[ask], cx)) else {
            panic!("{proofs:?}: a ball as wide as the wall's tightest radius built");
        };
        let InsertError::Plan(PlanError::Trace {
            cause: TraceError::OffsetCollapses { edge, fits, .. },
            ..
        }) = err
        else {
            panic!("{proofs:?}: {err}");
        };
        if proofs == Proofs::Sample {
            assert!(9.98 < fits && fits < 10.0, "{proofs:?}: {fits}");
        } else {
            assert!(
                fits == 0.0 || (9.98 < fits && fits < 10.0),
                "{proofs:?}: {fits}"
            );
        }
        let e = body.edge(edge).unwrap();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("{proofs:?}: {edge:?} has no curve");
        };
        let through = (0..=64).any(|i| {
            let p = curve.point(interval.min() + interval.length() * f64::from(i) / 64.0);
            tips.iter()
                .any(|t| fmath::hypot(p.x - t[0], p.y - t[1]) < 1.0)
        });
        assert!(through, "{proofs:?}: {edge:?} does not run through a tip");
    }
}
