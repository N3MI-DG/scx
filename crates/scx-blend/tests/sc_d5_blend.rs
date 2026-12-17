// Written for solidcorex. Apache-2.0.
//! The pin's blend tests of the SolidCraft test delta's batch D5 (PF5057, SolidCraft
//! 3ca17ff6e4..22d4cd3e4c), restated as geometry: every expected value a closed form, every
//! body a solid under the full check.
//!
//! - `solidcore/crates/solidcore/tests/blend_refusal.rs`: `a_block_edge_skips_the_search_between_its_stations`,
//!   `a_cylinder_rim_skips_the_search_between_its_stations`, `a_boss_root_skips_the_search_between_its_stations`,
//!   `the_break_through_check_reuses_the_cut_check_s_sections`, `hole_rims_skip_the_search_between_their_stations`.
//!   The pin's tests count its own ball-section solves (a work counter of its fillet session);
//!   here the same blends are held to their volumes (the boss root and the hole rims by Pappus,
//!   which the pin's copies leave unchecked).
//! - `solidcore/crates/solidcore/tests/round_past_its_wall_on_the_continued_wall.rs`:
//!   `a_turned_round_is_the_same_however_long_its_wall_s_cylinder_was` (#31932).
//! - `solidcore/crates/solidcore/tests/issue_16686_fillet_surface_not_skinned.rs`:
//!   `the_volume_derivation_gives_the_spandrel_of_a_straight_right_angle` and
//!   `a_round_where_two_bores_meet_ends_its_trace_where_the_bores_come_tangent` (#30537). The
//!   pin reads the sphere with three bores from an SMLib file (`sphere_diff_3cylinders.smb`)
//!   not in scx; the body is built here (a ball less three bores at right angles), and the
//!   round runs along the whole edge between two bores (both halves of the pin's, which ends
//!   at the plane of the bores' axes), so it removes twice the pin's derived volume.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, edge_length, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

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

/// The box `[o, o + s]`.
fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    let frame = Frame::new(p(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    made::block(&frame, s.map(mm), &Document::default())
        .unwrap()
        .body
}

/// The cylinder of `radius` about the axis through `o` along `axis`, `height` long from `o`.
fn cylinder(o: Point3, axis: Vec3, radius: f64, height: f64) -> Brep {
    let hint = if axis.dot(Vec3::X).abs() < 0.5 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let frame = Frame::new(o, axis, hint).unwrap();
    made::cylinder(&frame, mm(radius), mm(height), &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx).unwrap().body)
}

/// The edges whose curve's middle `keep` takes.
fn edges_where(body: &Brep, keep: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => keep(curve.point(interval.mid())),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The circle edge of `radius` about the z axis through (`x`, `y`) at height `z`.
fn rim(body: &Brep, x: f64, y: f64, z: f64, radius: f64) -> Option<EdgeId> {
    body.edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                if (c.frame().origin() - p(x, y, z)).length() < 1e-9
                    && (c.radius().mm() - radius).abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
}

/// The straight edge whose middle is `q`.
fn line_at(body: &Brep, q: Point3) -> EdgeId {
    let found = edges_where(body, |m| (m - q).length() < 1e-9);
    assert_eq!(found.len(), 1, "edges at {q:?}");
    found[0]
}

/// `edges` blended by one ask of `size` and `section`.
fn blended(body: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    with_cx(|cx| blend_with(body, &asks, &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("blend: {e}"))
        .done
        .body
}

fn round(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    blended(body, edges, Size::Radius(mm(r)), Section::Circle)
}

/// A solid under the full check, of the volume `want` to `rel`.
fn holds(b: &Brep, want: f64, rel: f64, case: &str) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{case}");
    let v = vol(b);
    assert!((v - want).abs() <= rel * want, "{case}: {v} vs {want}");
}

/// The distance from a straight edge's corner to the centroid of the spandrel a round of `r`
/// leaves between it and the corner's square (the square less the quarter disc), along
/// either face: `r (10 - 3π) / (12 - 3π)`.
fn spandrel_centroid(r: f64) -> f64 {
    r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI)
}

/// The spandrel's area, `(1 - π/4) r²`.
fn spandrel(r: f64) -> f64 {
    (1.0 - PI / 4.0) * r * r
}

/// `blend_refusal.rs::a_block_edge_skips_the_search_between_its_stations`: a 40 x 30 x 20
/// block's top front edge rounded r 2 loses the spandrel along its 40, chamfered 2 the
/// triangle `2 · 2 / 2`.
#[test]
fn a_block_edge_rounded_or_chamfered_loses_its_section_along_it() {
    let b = block([0.0; 3], [40.0, 30.0, 20.0]);
    let e = line_at(&b, p(20.0, 0.0, 20.0));
    let rounded = round(&b, vec![e], 2.0);
    holds(&rounded, 24000.0 - 40.0 * spandrel(2.0), 1e-9, "round");
    let chamfered = blended(
        &b,
        vec![e],
        Size::Chamfer(Chamfer::Equal(mm(2.0))),
        Section::Chord,
    );
    holds(&chamfered, 24000.0 - 40.0 * 2.0, 1e-9, "chamfer");
}

/// `blend_refusal.rs::a_cylinder_rim_skips_the_search_between_its_stations`: a cylinder r 5,
/// h 10, its top rim rounded r 1: by Pappus, the spandrel at its centroid's radius
/// `5 - (10 - 3π) / (12 - 3π)`.
#[test]
fn a_cylinder_rim_rounded_loses_the_spandrel_turned_about_its_axis() {
    let c = cylinder(p(0.0, 0.0, 0.0), Vec3::Z, 5.0, 10.0);
    let e = rim(&c, 0.0, 0.0, 10.0, 5.0).unwrap();
    let rho = 5.0 - spandrel_centroid(1.0);
    let want = PI * 250.0 - spandrel(1.0) * 2.0 * PI * rho;
    holds(&round(&c, vec![e], 1.0), want, 1e-9, "rim");
}

/// `blend_refusal.rs::a_boss_root_skips_the_search_between_its_stations`: a boss r 5 on a
/// 30 x 30 x 5 plate, its root rounded r 1 (a concave circle): the spandrel added, turned
/// about the axis at its centroid's radius `5 + (10 - 3π) / (12 - 3π)`.
#[test]
fn a_boss_root_rounded_gains_the_spandrel_turned_about_its_axis() {
    let plate = block([-15.0, -15.0, 0.0], [30.0, 30.0, 5.0]);
    let boss = cylinder(p(0.0, 0.0, 5.0), Vec3::Z, 5.0, 5.0);
    let b = op(&plate, &boss, BooleanOp::Union);
    let e = rim(&b, 0.0, 0.0, 5.0, 5.0).unwrap();
    let rho = 5.0 + spandrel_centroid(1.0);
    let want = 30.0 * 30.0 * 5.0 + PI * 25.0 * 5.0 + spandrel(1.0) * 2.0 * PI * rho;
    holds(&round(&b, vec![e], 1.0), want, 1e-9, "root");
}

/// `blend_refusal.rs::the_break_through_check_reuses_the_cut_check_s_sections`: the block over
/// a pocket cut up from below to 5 under its top; the top front edge rounded r 2 loses the
/// spandrel along its 40, the pocket's faces untouched.
#[test]
fn a_block_over_a_pocket_rounded_loses_its_spandrel() {
    let b = block([0.0; 3], [40.0, 30.0, 20.0]);
    let pocket = block([5.0, 5.0, -1.0], [30.0, 20.0, 16.0]);
    let b = op(&b, &pocket, BooleanOp::Subtract);
    let e = line_at(&b, p(20.0, 0.0, 20.0));
    let want = 24000.0 - 30.0 * 20.0 * 15.0 - 40.0 * spandrel(2.0);
    holds(&round(&b, vec![e], 2.0), want, 1e-9, "pocket");
}

/// `blend_refusal.rs::hole_rims_skip_the_search_between_their_stations`: a 40 x 40 x 10
/// plate with 3 x 3 holes r 2, every top rim rounded 0.5 in one ask: each rim loses the
/// spandrel turned about its hole at `2 + (10 - 3π) / (12 - 3π) · 0.5`.
#[test]
fn hole_rims_rounded_together_each_lose_the_spandrel_turned_about_their_hole() {
    let mut b = block([0.0; 3], [40.0, 40.0, 10.0]);
    let mut centres = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let (x, y) = (8.0 + 12.0 * f64::from(i), 8.0 + 12.0 * f64::from(j));
            let hole = cylinder(p(x, y, -1.0), Vec3::Z, 2.0, 12.0);
            b = op(&b, &hole, BooleanOp::Subtract);
            centres.push((x, y));
        }
    }
    let rims: Vec<EdgeId> = centres
        .iter()
        .map(|&(x, y)| rim(&b, x, y, 10.0, 2.0).unwrap_or_else(|| panic!("rim at {x} {y}")))
        .collect();
    let rho = 2.0 + spandrel_centroid(0.5);
    let want = 16000.0 - 9.0 * PI * 4.0 * 10.0 - 9.0 * spandrel(0.5) * 2.0 * PI * rho;
    holds(&round(&b, rims, 0.5), want, 1e-9, "rims");
}

// ---- #31932: a round past its wall, the same however long the wall's cylinder ran ----

/// `∫ sqrt(r² - u²) du` from 0 to `u`.
fn quarter(u: f64, r: f64) -> f64 {
    (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r)) / 2.0
}

/// The area a section `t` thick loses to a round of `r` past its wall: the ball of centre
/// (xc, t - r), xc = sqrt(r² - (r - t)²), touches the top at xc and passes through the
/// bottom edge (0, 0), and the region above its arc goes.
fn lost_keeping_the_edge(t: f64, r: f64) -> f64 {
    let xc = (r * r - (r - t) * (r - t)).sqrt();
    xc * r - quarter(xc, r)
}

/// What a turned wall of radius `big` and height `t` loses to a round of `r` past it that
/// keeps its far rim: 2π ∫ ρ dA above the arc, `w` from the tangent point, at
/// ρ = `big` + xc - w about a hole and `big` - xc + w on a disc.
fn lost_turned(big: f64, t: f64, r: f64, hole: bool) -> f64 {
    let xc = (r * r - (r - t) * (r - t)).sqrt();
    let side = if hole { 1.0 } else { -1.0 };
    let moment = r * xc * xc / 2.0 + ((r - t) * (r - t) * (r - t) - r * r * r) / 3.0;
    2.0 * PI * ((big + side * xc) * lost_keeping_the_edge(t, r) - side * moment)
}

/// `round_past_its_wall_on_the_continued_wall.rs::a_turned_round_is_the_same_however_long_its_wall_s_cylinder_was`
/// (#31932): a 30 x 30 plate with a hole, the floor of a tub with one, and a disc, each `t`
/// thick, the cylinder of radius `big` from z = `from` to `to`; the rim at z = 0 or `t`
/// rounded `r`, past the wall. The round is the same whatever the cylinder's length: the
/// closed form to 1e-9 (the pin's 835.782961922809 on the first plate), a solid, and the far
/// rim still an edge where it was. A ball past the disc's axis is not built this way (the
/// pin skips those discs too).
#[test]
fn a_turned_round_is_the_same_however_long_its_wall_s_cylinder_was() {
    let first = (900.0 - PI * 16.0) - lost_turned(4.0, 1.0, 2.0, true);
    assert!((first - 835.782_961_922_809).abs() < 1e-9, "{first}");
    let slab = |half: f64, z: f64, h: f64| block([-half, -half, z], [2.0 * half, 2.0 * half, h]);
    for (big, t, r) in [
        (4.0_f64, 1.0_f64, 2.0_f64),
        (1.5, 0.8, 2.0),
        (6.0, 3.0, 4.0),
    ] {
        for (from, to) in [(-1.0, 4.0), (-50.0, 4.0), (-1.0, 50.0), (-50.0, 50.0)] {
            for (body, z) in [
                ("plate", 0.0),
                ("plate", t),
                ("tub", 0.0),
                ("tub", t),
                ("disc", 0.0),
                ("disc", t),
            ] {
                let hole = body != "disc";
                if !hole && big <= (2.0 * r * t - t * t).sqrt() + r {
                    continue;
                }
                let case = format!("{body} R{big} x {t}, r {r} at z {z}, from {from} to {to}");
                let mut a = slab(15.0, 0.0, if body == "tub" { 8.0 } else { t });
                let mut want = 900.0 * t;
                if body == "tub" {
                    a = op(&a, &slab(13.0, t, 10.0), BooleanOp::Subtract);
                    want = 900.0 * 8.0 - 676.0 * (8.0 - t);
                }
                let c = cylinder(p(0.0, 0.0, from), Vec3::Z, big, to - from);
                let b = if hole {
                    want -= PI * big * big * t;
                    op(&a, &c, BooleanOp::Subtract)
                } else {
                    want = PI * big * big * t;
                    op(&a, &c, BooleanOp::Intersect)
                };
                let e = rim(&b, 0.0, 0.0, z, big).unwrap_or_else(|| panic!("{case}: no rim"));
                let done = round(&b, vec![e], r);
                want -= lost_turned(big, t, r, hole);
                holds(&done, want, 1e-9, &case);
                assert!(
                    rim(&done, 0.0, 0.0, t - z, big).is_some(),
                    "{case}: the far rim moved"
                );
            }
        }
    }
}

// ---- #30537: the round where two bores meet ----

/// The n-point Gauss-Legendre nodes and weights on [-1, 1].
fn gauss(n: usize) -> Vec<(f64, f64)> {
    let legendre = |x: f64| {
        let (mut p0, mut p1) = (1.0, x);
        for k in 2..=n {
            let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
            p0 = p1;
            p1 = p2;
        }
        (p1, n as f64 * (x * p1 - p0) / (x * x - 1.0))
    };
    (0..n)
        .map(|i| {
            let mut x = fmath::cos(PI * (i as f64 + 0.75) / (n as f64 + 0.5));
            for _ in 0..100 {
                let (q, dq) = legendre(x);
                x -= q / dq;
            }
            let (_, dq) = legendre(x);
            (x, 2.0 / ((1.0 - x * x) * dq * dq))
        })
        .collect()
}

/// `∫ f` over [a, b], composite `m` panels of Gauss-Legendre `g`.
fn integrate(g: &[(f64, f64)], a: f64, b: f64, m: usize, f: &dyn Fn(f64) -> f64) -> f64 {
    let h = (b - a) / m as f64;
    let mut s = 0.0;
    for i in 0..m {
        let (lo, hi) = (a + h * i as f64, a + h * (i + 1) as f64);
        for &(x, w) in g {
            s += w * 0.5 * (hi - lo) * f(0.5 * (lo + hi) + 0.5 * (hi - lo) * x);
        }
    }
    s
}

/// The length of the edge where two of three equal bores of radius `big_r` at right angles
/// through one point meet, from the plane of their axes to the third bore:
/// `(R cos p, -R cos p, R sin p)` for p from 0 to π/4, whose speed is `R sqrt(1 + sin² p)`.
fn edge_length_between_bores(big_r: f64) -> f64 {
    integrate(&gauss(20), 0.0, 0.25 * PI, 4, &|q| {
        big_r * (1.0 + fmath::powi(fmath::sin(q), 2)).sqrt()
    })
}

/// The first-order volume a round of radius `r` removes along that edge: the section of a
/// straight edge whose faces' normals are at the angle `a`, `r² (tan(a/2) - a/2)`, along the
/// edge's length, with `a = acos(sin² p)` from 90 degrees down to 60. What it leaves out is
/// of the order `r / R` of it.
fn first_order_removed_volume(big_r: f64, r: f64) -> f64 {
    integrate(&gauss(20), 0.0, 0.25 * PI, 4, &|q| {
        let a = fmath::acos(fmath::powi(fmath::sin(q), 2));
        r * r
            * (fmath::tan(0.5 * a) - 0.5 * a)
            * big_r
            * (1.0 + fmath::powi(fmath::sin(q), 2)).sqrt()
    })
}

/// The volume a round of radius `r` removes along that edge, from the plane of the axes to
/// past the third bore (the pin's derivation, unchanged): the ball rests in the first two
/// walls from outside with its centre at `c(p) = (R + r)(cos p, -cos p, sin p)`; the removed
/// points are `c(p) + s d(p, t)` with `d` the unit direction at the fraction `t` of the
/// opening between the two contact directions and `s` from `r` to the nearer wall, less the
/// part inside the third bore. The volume is `∫ |det(X_p, X_s, X_t)|`, a cubic in `s`
/// integrated in closed form, then Gauss-Legendre over `t` and `p`.
fn removed_volume(big_r: f64, r: f64) -> f64 {
    let (near, past) = (0.25 * PI - 0.08, 0.25 * PI + 0.08);
    removed_volume_over(big_r, r, &[(0.0, near, 32), (near, past, 400)])
}

/// [`removed_volume`]'s integral over the ranges of `p` given, each with its panels.
fn removed_volume_over(big_r: f64, r: f64, ranges: &[(f64, f64, usize)]) -> f64 {
    let rho = big_r + r;
    let centre = |q: f64| {
        Vec3::new(
            rho * fmath::cos(q),
            -rho * fmath::cos(q),
            rho * fmath::sin(q),
        )
    };
    let centre_dp = |q: f64| {
        Vec3::new(
            -rho * fmath::sin(q),
            rho * fmath::sin(q),
            rho * fmath::cos(q),
        )
    };
    let dir = |q: f64, t: f64| {
        let e1 = Vec3::new(-fmath::cos(q), 0.0, -fmath::sin(q));
        let e2 = Vec3::new(0.0, fmath::cos(q), -fmath::sin(q));
        let om = fmath::acos(e1.dot(e2));
        let f2v = e2 - e1 * e1.dot(e2);
        let f2 = f2v * (1.0 / f2v.length());
        let (c, s) = (fmath::cos(t * om), fmath::sin(t * om));
        (e1 * c + f2 * s, (f2 * c - e1 * s) * om)
    };
    let crossings = |c: Vec3, d: Vec3, axis: usize| {
        let (c, d) = ([c.x, c.y, c.z], [d.x, d.y, d.z]);
        let (i, j) = ((axis + 1) % 3, (axis + 2) % 3);
        let a = d[i] * d[i] + d[j] * d[j];
        let half = c[i] * d[i] + c[j] * d[j];
        let disc = half * half - a * (c[i] * c[i] + c[j] * c[j] - big_r * big_r);
        (a > 0.0 && disc >= 0.0).then(|| ((-half - disc.sqrt()) / a, (-half + disc.sqrt()) / a))
    };
    let reach = |c: Vec3, d: Vec3, axis: usize| match crossings(c, d, axis) {
        Some((s0, _)) if s0 > 0.0 => s0,
        Some((_, s1)) if s1 > 0.0 => s1,
        _ => f64::INFINITY,
    };
    let along = |q: f64, t: f64| {
        let (c, (d, d_t)) = (centre(q), dir(q, t));
        let h = 1e-3;
        let d_p = (dir(q - 2.0 * h, t).0 - dir(q + 2.0 * h, t).0
            + (dir(q + h, t).0 - dir(q - h, t).0) * 8.0)
            * (1.0 / (12.0 * h));
        let n = d.cross(d_t);
        let (a, b) = (centre_dp(q).dot(n), d_p.dot(n));
        let primitive = |s: f64| a * s * s / 2.0 + b * s * s * s / 3.0;
        let far = reach(c, d, 0).min(reach(c, d, 1));
        let pieces = match crossings(c, d, 2) {
            Some((s0, s1)) => [(r, far.min(s0)), (r.max(s1), far)],
            None => [(r, far), (0.0, 0.0)],
        };
        pieces
            .iter()
            .filter(|(lo, hi)| hi > lo)
            .map(|&(lo, hi)| primitive(hi) - primitive(lo))
            .sum::<f64>()
            .abs()
    };
    let g = gauss(10);
    let section = |q: f64| {
        let first = |t: f64| {
            let (c, d) = (centre(q), dir(q, t).0);
            reach(c, d, 1) < reach(c, d, 0)
        };
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if first(mid) == first(0.0) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let t = 0.5 * (lo + hi);
        integrate(&g, 0.0, t, 8, &|t| along(q, t)) + integrate(&g, t, 1.0, 8, &|t| along(q, t))
    };
    ranges
        .iter()
        .map(|&(from, to, panels)| integrate(&g, from, to, panels, &section))
        .sum()
}

/// `issue_16686_fillet_surface_not_skinned.rs::the_volume_derivation_gives_the_spandrel_of_a_straight_right_angle`:
/// with the bores large the edge near p = 0 is straight and its walls at a right angle (to
/// r / R): the round removes the spandrel `(1 - π/4) r²` along it. Bores of radius 1e6,
/// r 1, p up to 1e-6: an edge 1 long.
#[test]
fn the_volume_derivation_gives_the_spandrel_of_a_straight_right_angle() {
    let (big_r, r, q) = (1e6, 1.0, 1e-6);
    let v = removed_volume_over(big_r, r, &[(0.0, q, 1)]);
    let expect = spandrel(r) * big_r * q;
    assert!((v - expect).abs() < 1e-5 * expect, "{v} != {expect}");
}

/// The round's tolerance in the pin: its solver's approximation tolerance, 4 times the
/// body's 1e-5 (`SetFilletParameters`).
const ROUND_TOL: f64 = 4e-5;

/// `issue_16686_fillet_surface_not_skinned.rs::a_round_where_two_bores_meet_ends_its_trace_where_the_bores_come_tangent`
/// (#30537), on a ball of radius 20 less three bores of radius 10 along x, y and z through
/// its centre. The edge between the x and y bores on the branch `(R cos p, -R cos p, R sin p)`,
/// `cos p > 0`, runs from the z bore at p = -π/4 to it at π/4 (scx may split it at the
/// bores' seams: every piece is rounded); rounded r 1, the trace ends at each end where the
/// two bores come tangent, and the round removes twice the derived volume (the pin's round
/// ends at p = 0): to first order to r / R, and in full to the tolerance times the round's
/// area. The body before is checked against the derivation's edge length.
#[test]
fn a_round_where_two_bores_meet_ends_its_trace_where_the_bores_come_tangent() {
    let (big_r, r) = (10.0, 1.0);
    let ball = made::sphere(&Frame::WORLD, mm(20.0), &Document::default())
        .unwrap()
        .body;
    let mut b = ball;
    for axis in [Vec3::X, Vec3::Y, Vec3::Z] {
        let bore = cylinder(Point3::ORIGIN - axis * 30.0, axis, big_r, 60.0);
        b = op(&b, &bore, BooleanOp::Subtract);
    }
    // the branch x = R cos p, y = -x, z = R sin p with cos p > 0, between the z bore's ends
    let on_branch = |q: Point3| {
        q.x > 1.0
            && (q.x + q.y).abs() < 1e-6
            && (q.y * q.y + q.z * q.z - big_r * big_r).abs() < 1e-6
    };
    let edges = edges_where(&b, on_branch);
    assert!(!edges.is_empty(), "no edge between the x and y bores");
    let length: f64 = edges
        .iter()
        .map(|&e| {
            edge_length(
                b.edge(e).unwrap(),
                RelAccuracy::new(1e-12).unwrap(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum();
    let expect = 2.0 * edge_length_between_bores(big_r);
    assert!(
        (length - expect).abs() < 1e-9 * expect,
        "edge {length} != {expect}"
    );
    let before = vol(&b);
    let done = round(&b, edges, r);
    holds(&done, vol(&done), 0.0, "the rounded ball");
    let removed = before - vol(&done);
    let first_order = 2.0 * first_order_removed_volume(big_r, r);
    assert!(
        (removed - first_order).abs() < r / big_r * first_order,
        "removed {removed} != {first_order} to first order"
    );
    // the round's faces: those on no plane, sphere or cylinder of the body before
    let area: f64 = done
        .faces()
        .filter(|f| {
            !matches!(
                f.surface(),
                Surface::Plane(_) | Surface::Sphere(_) | Surface::Cylinder(_)
            )
        })
        .map(|f| {
            face_area(
                f,
                RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum();
    assert!(area > 0.0, "no round face");
    let expect = 2.0 * removed_volume(big_r, r);
    assert!(
        (removed - expect).abs() < ROUND_TOL * area,
        "removed {removed} != {expect} (off {:e}, allowed {:e})",
        removed - expect,
        ROUND_TOL * area
    );
}
