// Written for solidcorex. Apache-2.0.
//! Row `PF5200` (SolidCraft user case `dual_ellipses`, minimal test M5): a round ending on two
//! end faces that meet in a G1 seam. Ellipse A (centre 0, semi-axes 20 along x and 40 along
//! y) is extruded 0..40 with its wall in four pieces, cut where ellipse B (semi-axes 40 along
//! x and 20 along y) crosses it, at `(±c, ±c)`, `c = sqrt(320)`, as a sketch holding both
//! ellipses cuts it. B is extruded 0..20 and joined. The pieces of A's wall meet smoothly (G1)
//! along the uprights at the crossings, and those uprights end exactly at the vertices where
//! the lobe's top rim and the concave lobe-top edge end: each of those rounds ends on two
//! pieces of A's wall across their seam.
//!
//! Truth (the pin's figures in brackets, SolidCraft at the pin): the body before the round is
//! `40 |A| + 20 (|B| - |A ∩ B|)` = 121123.000. A round of radius `r` on the left lobe's top
//! rim removes, at height `20 - r + u` (`u` in `0..r`), the band of B's lobe within
//! `w = r - sqrt(r^2 - u^2)` of B's wall, inward along B's normal, outside A (A is untouched).
//! The round on the concave lobe-top edge adds, at height `20 + r - u`, the band within `w` of
//! A's wall, outward along A's normal, inside B. Each band is `∫∫ |γ'| (1 ∓ κ s) ds dt` over
//! the wall's parameter `t` and the depth `s`, the depth cut where the normal crosses the
//! other ellipse. At r 2: 121072.255 [121072.255] (50.75 removed) and 121153.774
//! [121153.774].

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::{Span, extrude, extrude_joined};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// A's tall body, B's low one.
const TALL: f64 = 40.0;
const LOW: f64 = 20.0;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// Where the ellipses cross, `(±c, ±c)`: `x^2 = y^2 = 1600 · 400 / 2000`.
fn c() -> f64 {
    320.0_f64.sqrt()
}

/// The arc of the ellipse with semi-axis `major` (ratio 1/2) counter-clockwise from `s` to `e`.
fn arc(major: Vec2, s: [f64; 2], e: [f64; 2]) -> Segment {
    Segment::Ellipse {
        centre: Point2::new(0.0, 0.0),
        major,
        ratio: 0.5,
        start: Point2::new(s[0], s[1]),
        end: Point2::new(e[0], e[1]),
        sense: Sense::Forward,
    }
}

/// The M5 body: A's wall in four pieces at the crossings, B joined.
fn body() -> Brep {
    let res = Document::default().resolution();
    let c = c();
    let a_major = Vec2::new(0.0, 40.0);
    let corners = [[c, c], [-c, c], [-c, -c], [c, -c]];
    let a_sides = (0..4)
        .map(|i| arc(a_major, corners[i], corners[(i + 1) % 4]))
        .collect();
    let b_major = Vec2::new(40.0, 0.0);
    // B's two halves meet at (0, ±20), inside A, so their seams go in the join
    let b_sides = vec![
        arc(b_major, [0.0, -20.0], [0.0, 20.0]),
        arc(b_major, [0.0, 20.0], [0.0, -20.0]),
    ];
    let make = |sides, h: f64| {
        with_cx(|cx| {
            extrude(
                &Region::new(sides, vec![], res).unwrap(),
                &Frame::WORLD,
                Span::new(mm(0.0), mm(h)),
                cx,
            )
        })
        .unwrap()
        .body
    };
    let (a, b) = (make(a_sides, TALL), make(b_sides, LOW));
    with_cx(|cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

fn edge_near(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (0..=16)
                .map(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / 16.0;
                    (curve.point(t) - q).length()
                })
                .fold(f64::INFINITY, f64::min);
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 0.1, "no edge near {q:?}: {}", best.0);
    best.1.unwrap()
}

/// Gauss-Legendre nodes and weights on `[-1, 1]` (Newton on the Legendre recurrence).
fn gauss(n: usize) -> Vec<(f64, f64)> {
    let nf = n as f64;
    (1..=n)
        .map(|i| {
            let mut x = fmath::cos(PI * (i as f64 - 0.25) / (nf + 0.5));
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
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

/// `∫ f` over `[a, b]` by 20-point Gauss on `n` equal panels.
fn quad(f: &mut dyn FnMut(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let g = gauss(20);
    let h = (b - a) / n as f64;
    (0..n)
        .map(|i| {
            let m = a + h * (i as f64 + 0.5);
            g.iter().map(|&(x, w)| w * f(m + 0.5 * h * x)).sum::<f64>() * 0.5 * h
        })
        .sum()
}

/// The smallest `s >= 0` with `p + s n` on the ellipse `x^2/ax^2 + y^2/ay^2 = 1`, entering it
/// when `entering`, else leaving it; `None` if the line misses it that way.
fn depth(p: [f64; 2], n: [f64; 2], (ax, ay): (f64, f64), entering: bool) -> Option<f64> {
    let (ax2, ay2) = (ax * ax, ay * ay);
    let a = n[0] * n[0] / ax2 + n[1] * n[1] / ay2;
    let b = 2.0 * (p[0] * n[0] / ax2 + p[1] * n[1] / ay2);
    let k = p[0] * p[0] / ax2 + p[1] * p[1] / ay2 - 1.0;
    let disc = b * b - 4.0 * a * k;
    if disc < 0.0 {
        return None;
    }
    let s = if entering {
        (-b - disc.sqrt()) / (2.0 * a)
    } else {
        (-b + disc.sqrt()) / (2.0 * a)
    };
    (s >= -1e-12).then_some(s.max(0.0))
}

/// The band one round sweeps on the wall `(ax cos t, ay sin t)` for `t` in `t0..t1`: at depth
/// `w(θ) = r (1 - cos θ)`, `dz = r cos θ dθ`, along the normal (`inward`, else outward), cut
/// at `cut(p, n)`. `|γ'| (s ∓ κ s^2/2)` integrated in `s`, then over `θ` split where `w`
/// reaches the cut, then over `t` split where the cut is `r`.
fn band(
    r: f64,
    (ax, ay): (f64, f64),
    (t0, t1): (f64, f64),
    inward: bool,
    cut: &dyn Fn([f64; 2], [f64; 2]) -> f64,
) -> f64 {
    let sign = if inward { -1.0 } else { 1.0 };
    let at = |t: f64| {
        let p = [ax * fmath::cos(t), ay * fmath::sin(t)];
        let d = [-ax * fmath::sin(t), ay * fmath::cos(t)];
        let sp = fmath::hypot(d[0], d[1]);
        let out = [d[1] / sp, -d[0] / sp];
        let n = [sign * out[0], sign * out[1]];
        let kappa = ax * ay / (sp * sp * sp);
        (p, n, sp, kappa, cut(p, n))
    };
    let mut per_t = |t: f64| {
        let (_, _, sp, kappa, sc) = at(t);
        let f = |s: f64| sp * (s + sign * 0.5 * kappa * s * s);
        let theta_star = if sc >= r {
            PI / 2.0
        } else {
            fmath::acos(1.0 - sc / r)
        };
        let mut under = |th: f64| f(r * (1.0 - fmath::cos(th))) * r * fmath::cos(th);
        let mut over = |th: f64| f(sc) * r * fmath::cos(th);
        quad(&mut under, 0.0, theta_star, 4) + quad(&mut over, theta_star, PI / 2.0, 4)
    };
    // the cut reaches `r` at one parameter near each end: split there
    let reach = |lo: f64, hi: f64| {
        let (mut lo, mut hi) = (lo, hi);
        let below = at(lo).4 < r;
        for _ in 0..200 {
            let m = 0.5 * (lo + hi);
            if (at(m).4 < r) == below {
                lo = m;
            } else {
                hi = m;
            }
        }
        0.5 * (lo + hi)
    };
    let mid = 0.5 * (t0 + t1);
    let (sa, sb) = (reach(t0, mid), reach(t1, mid));
    quad(&mut per_t, t0, sa, 16) + quad(&mut per_t, sa, sb, 64) + quad(&mut per_t, sb, t1, 16)
}

/// The body before any round: `40 |A| + 20 (|B| - |A ∩ B|)`.
fn base() -> f64 {
    let c = c();
    // ∫ sqrt(R^2 - x^2) dx
    let g = |x: f64, rr: f64| 0.5 * (x * (rr * rr - x * x).sqrt() + rr * rr * fmath::asin(x / rr));
    let lens = 4.0 * (0.5 * (g(c, 40.0) - g(0.0, 40.0)) + 2.0 * (g(20.0, 20.0) - g(c, 20.0)));
    let ellipse = PI * 20.0 * 40.0;
    TALL * ellipse + LOW * (ellipse - lens)
}

/// The lobe's top rim at radius `r`: B's lobe `t` in `π ± t0` less the band.
fn rim_truth(r: f64) -> f64 {
    let t0 = fmath::atan2(c() / 20.0, c() / 40.0);
    let cut = |p: [f64; 2], n: [f64; 2]| depth(p, n, (20.0, 40.0), true).unwrap_or(f64::INFINITY);
    base() - band(r, (40.0, 20.0), (PI - t0, PI + t0), true, &cut)
}

/// The concave lobe-top edge at radius `r`: A's left arc plus the band over B's top.
fn concave_truth(r: f64) -> f64 {
    let t0 = fmath::atan2(c() / 40.0, c() / 20.0);
    let cut = |p: [f64; 2], n: [f64; 2]| depth(p, n, (40.0, 20.0), false).unwrap_or(0.0);
    base() + band(r, (20.0, 40.0), (PI - t0, PI + t0), false, &cut)
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// How far `b`'s volume may lie from its closed form: every face within its rim's recorded
/// accuracy (the zone where none is recorded) of the true boundary moves the volume by at
/// most that times the boundary's area.
fn reach(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-6).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let boundary = area(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value;
    let acc = b
        .faces()
        .filter_map(scx_brep::Face::rim_accuracy)
        .map(|a| a.length().mm())
        .fold(b.resolution().zone().mm(), f64::max);
    acc * boundary
}

/// Rounds the edge of `body` near `at` at each radius: built, Full-clean, to `truth`.
fn rounds(body: &Brep, at: Point3, truth: fn(f64) -> f64) {
    assert!(
        (vol(body) - base()).abs() < 1e-6,
        "base {} not {}",
        vol(body),
        base()
    );
    let e = edge_near(body, at);
    for r in [1.0, 2.0, 5.0] {
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let b = with_cx(|cx| blend(body, &[ask], cx))
            .unwrap_or_else(|err| panic!("r {r}: {err}"))
            .done
            .body;
        let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(report.list.is_empty(), "r {r}: {report:?}");
        assert_eq!(report.class, scx_check::Class::Solid, "r {r}");
        let (got, want, reach) = (vol(&b), truth(r), reach(&b));
        assert!(
            (got - want).abs() <= reach,
            "r {r}: {got}, not {want} within {reach}"
        );
    }
}

/// The derivation meets the pin's figures at r 2: SolidCraft's at the pin (to its 3 decimals)
/// and the pin's own volumes of this body (its extrusion with a face per piece, the join, the
/// round; 121072.25454613235 and 121153.77364705881) to the quadrature's error.
#[test]
fn the_derivation_meets_the_pins_figures() {
    assert!((base() - 121_123.000).abs() < 1e-3, "{}", base());
    for (got, pin) in [
        (rim_truth(2.0), 121_072.254_546_132_35),
        (concave_truth(2.0), 121_153.773_647_058_81),
    ] {
        assert!((got - pin).abs() < 1e-6, "{got}, pin {pin}");
    }
}

/// The lobe's top rim, ending at each crossing on two pieces of A's wall across their seam.
#[test]
fn a_round_on_the_lobe_rim_ends_on_two_wall_pieces_across_their_seam() {
    rounds(&body(), Point3::new(-40.0, 0.0, LOW), rim_truth);
}

/// The concave edge where the lobe's top meets A's wall, ending on B's wall and the next
/// piece of A's wall.
#[test]
fn a_round_on_the_concave_lobe_top_edge_ends_across_the_wall_seam() {
    rounds(&body(), Point3::new(-20.0, 0.0, LOW), concave_truth);
}

/// The arc of the ellipse `u cos φ + v sin φ` from `φ = a` to `b` (at most a quarter turn) as
/// the conic SolidCraft draws it: ends at `a` and `b`, apex where their tangents cross, middle
/// weight `cos((b - a) / 2)`.
fn conic_arc(u: [f64; 2], v: [f64; 2], a: f64, b: f64) -> Segment {
    let at = |t: f64, s: f64| {
        Point2::new(
            s * (u[0] * fmath::cos(t) + v[0] * fmath::sin(t)),
            s * (u[1] * fmath::cos(t) + v[1] * fmath::sin(t)),
        )
    };
    let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
    Segment::conic(
        at(a, 1.0),
        at(m, 1.0 / fmath::cos(h)),
        at(b, 1.0),
        fmath::cos(h),
    )
    .unwrap()
}

/// M5 as SolidCraft extrudes it (row PF5293): each ellipse drawn as four quarter conics from
/// its major end, the pieces of one drawn curve joined into one wall. A's outline starts at
/// the crossing `(-c, c)`, so A's wall is one closed wall whose seam runs up through the lobe
/// top rim's end; B's wall is one closed wall seamed at `(40, 0)`.
fn joined_body() -> Brep {
    use core::f64::consts::FRAC_PI_2;
    let res = Document::default().resolution();
    let fx = fmath::atan2(c() / 20.0, c() / 40.0);
    let cuts = [
        fx,
        FRAC_PI_2,
        PI - fx,
        PI,
        PI + fx,
        3.0 * FRAC_PI_2,
        2.0 * PI - fx,
        2.0 * PI,
        2.0 * PI + fx,
    ];
    let a_sides: Vec<Segment> = cuts
        .windows(2)
        .map(|w| conic_arc([0.0, 40.0], [-20.0, 0.0], w[0], w[1]))
        .collect();
    let b_sides: Vec<Segment> = (0..4)
        .map(|i| {
            let a = f64::from(i) * FRAC_PI_2;
            conic_arc([40.0, 0.0], [0.0, 20.0], a, a + FRAC_PI_2)
        })
        .collect();
    let make = |sides: Vec<Segment>, h: f64| {
        let joins = vec![vec![true; sides.len()]];
        with_cx(|cx| {
            extrude_joined(
                &Region::new(sides, vec![], res).unwrap(),
                &joins,
                &Frame::WORLD,
                Span::new(mm(0.0), mm(h)),
                cx,
            )
        })
        .unwrap()
        .body
    };
    let (a, b) = (make(a_sides, TALL), make(b_sides, LOW));
    with_cx(|cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// Row PF5293: the lobe's top rim on SolidCraft's M5, its end at `(-c, c, 20)` on A's one wall
/// across that wall's own seam (seven faces: the seam's two sides are the two end faces). The
/// pin builds it at the derivation (its figures, kernel-solidcore's extrusion with the pieces
/// joined: 121110.136815, 121072.254546, 120819.015384); scx refused it (`blend_via_setback`,
/// the vertex crowded).
#[test]
fn a_round_on_the_lobe_rim_ends_across_its_closed_walls_seam() {
    let body = joined_body();
    assert_eq!(body.faces().count(), 7);
    for (r, pin) in [
        (1.0, 121_110.136_814_892_51),
        (2.0, 121_072.254_546_132_3),
        (5.0, 120_819.015_384_494_34),
    ] {
        assert!(
            (rim_truth(r) - pin).abs() < 1e-6,
            "r {r}: {}, pin {pin}",
            rim_truth(r)
        );
    }
    rounds(&body, Point3::new(-40.0, 0.0, LOW), rim_truth);
}
