// Written for solidcorex. Apache-2.0.
//! A prism 10 high on a profile of three lines and a cubic, `(0, 0)`, `(20, 0)`, `(20, 10)`, the
//! cubic over `(15, 16)` and `(5, 16)` to `(0, 10)` (its spline wall a NURBS face), its top rim
//! rounded by 1 (rows PF1934, PF1933).
//!
//! **Truth (PF1934).** The profile is convex and the end walls meet at sharp vertical edges,
//! so the rounds mitre at the corners: the body's section at height `9 + h` is the profile
//! eroded by `delta(h) = 1 - sqrt(1 - h^2)`, the region inside the cubic's parallel curve at
//! `delta` (its curvature radius is at least 11.9, so the parallel curve is a graph over x)
//! and the three lines' half-planes moved in by `delta`. Its area is integrated along the
//! parallel curve (Simpson over the cubic's parameter, its ends where it crosses the inset end
//! walls), and the area taken off over `h = sin(u)` by Gauss-Legendre in `u`: 13.0991897529
//! of the sharp prism's 2630, so 2616.9008102471 (converged to 1e-10 between 2000 and 4000
//! steps, 16 and 24 nodes). Steiner's polynomial `A - L delta + c delta^2` is not exact here
//! (the line-cubic corners add curvature terms of order `delta^3`; it gives 2616.90073). The
//! pin builds 2622.6633666444864, taking off 7.34: the pin is wrong,
//! `docs/12-solidcore-bugs.md` `spline-prism-top-rim-volume`.
//!
//! **Truth (PF1933).** With every edge rounded by 1 the body is the prism shrunk by 1 grown by
//! the unit ball: the profile eroded by 1 (area `A`, perimeter `L`, by the same Simpson
//! sums) between heights 1 and 9, so `8 (A + L + pi) + 2 A + pi L / 2 + 4 pi / 3` =
//! 2599.4943393498, which the pin builds too. Its four corners on the spline wall are the
//! balls touching it and two planes (`corner::quadric_ball`, a free face; the pin's 3x3
//! corner, a sphere through the three arcs).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Findings, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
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

/// The sharp spline prism.
fn spline_prism() -> Brep {
    let p = Point2::new;
    let doc = Document::default();
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 10.0)),
        Segment::Cubic {
            start: p(20.0, 10.0),
            c1: p(15.0, 16.0),
            c2: p(5.0, 16.0),
            end: p(0.0, 10.0),
        },
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let at = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::extrude(&region, &at, Span::new(mm(0.0), mm(10.0)), cx))
        .unwrap()
        .body
}

/// `prism` with the edges `pick` keeps rounded by 1, in one ask.
fn rounded(prism: &Brep, pick: impl Fn(&Brep, &scx_brep::Edge) -> bool) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: prism
            .edges()
            .filter(|e| pick(prism, e))
            .map(scx_brep::Edge::id)
            .collect(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(prism, &[ask], cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// The cubic's point and derivative at `t`.
fn cubic(t: f64) -> ([f64; 2], [f64; 2]) {
    let c = [[20.0, 10.0], [15.0, 16.0], [5.0, 16.0], [0.0, 10.0]];
    let u = 1.0 - t;
    let b = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
    let db = [
        -3.0 * u * u,
        3.0 * u * (u - 2.0 * t),
        3.0 * t * (2.0 * u - t),
        3.0 * t * t,
    ];
    let mut p = [0.0_f64; 2];
    let mut v = [0.0_f64; 2];
    for k in 0..4 {
        for j in 0..2 {
            p[j] += b[k] * c[k][j];
            v[j] += db[k] * c[k][j];
        }
    }
    (p, v)
}

/// The cubic's parallel curve at `d` inside, at `t`: its point and derivative, `B' (1 - d k)`
/// with `k` the cubic's signed curvature.
fn parallel(t: f64, d: f64) -> ([f64; 2], [f64; 2]) {
    let (p, v) = cubic(t);
    let s = fmath::hypot(v[0], v[1]);
    // the second derivative, for the curvature
    let u = 1.0 - t;
    let c = [[20.0, 10.0], [15.0, 16.0], [5.0, 16.0], [0.0, 10.0]];
    let ddb = [6.0 * u, 6.0 * (t - 2.0 * u), 6.0 * (u - 2.0 * t), 6.0 * t];
    let mut a = [0.0_f64; 2];
    for k in 0..4 {
        for j in 0..2 {
            a[j] += ddb[k] * c[k][j];
        }
    }
    let curvature = (v[0] * a[1] - v[1] * a[0]) / (s * s * s);
    let stretch = 1.0 - d * curvature;
    (
        [p[0] - d * v[1] / s, p[1] + d * v[0] / s],
        [v[0] * stretch, v[1] * stretch],
    )
}

/// The profile eroded by `d`: its area and its perimeter. The region under the cubic's
/// parallel curve at `d` inside, between `x = d` and `x = 20 - d`, above `y = d`; by Simpson's
/// rule over the cubic's parameter (`y dx` for the area, `|dq/dt|` for the arc).
fn eroded(d: f64) -> (f64, f64) {
    let cross = |x: f64| -> f64 {
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if parallel(mid, d).0[0] > x {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let (t0, t1) = (cross(20.0 - d), cross(d));
    let n = 4000_u32;
    let h = (t1 - t0) / f64::from(n);
    let simpson = |f: &dyn Fn(f64) -> f64| {
        let mut sum = f(t0) + f(t1);
        for i in 1..n {
            sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(t0 + h * f64::from(i));
        }
        sum * h / 3.0
    };
    let area = -simpson(&|t| {
        let (q, dq) = parallel(t, d);
        q[1] * dq[0]
    }) - d * (20.0 - 2.0 * d);
    let arc = simpson(&|t| {
        let dq = parallel(t, d).1;
        fmath::hypot(dq[0], dq[1])
    });
    let sides = parallel(t0, d).0[1] + parallel(t1, d).0[1] - 2.0 * d;
    (area, arc + sides + 20.0 - 2.0 * d)
}

/// The area of the profile eroded by `d`.
fn eroded_area(d: f64) -> f64 {
    eroded(d).0
}

/// The module's oracle: the sharp prism less the volume the round takes off, over the round's
/// height by 24-point Gauss-Legendre in `u` (`h = sin u`, `delta = 1 - cos u`).
fn top_rim_truth() -> f64 {
    let n = 24;
    // Gauss-Legendre nodes and weights on [-1, 1], by Newton on the Legendre polynomial
    let mut taken = 0.0;
    let full = eroded_area(0.0);
    for i in 1..=n {
        let mut x = fmath::cos(PI * (f64::from(i) - 0.25) / (f64::from(n) + 0.5));
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let kf = f64::from(k);
                (p0, p1) = (p1, ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf);
            }
            dp = f64::from(n) * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        let w = 2.0 / ((1.0 - x * x) * dp * dp);
        let u = (x + 1.0) * PI / 4.0;
        taken += w * PI / 4.0 * (full - eroded_area(1.0 - fmath::cos(u))) * fmath::cos(u);
    }
    10.0 * full - taken
}

/// PF1934: the top rim rounded by 1 is a solid of the oracle's volume (to 1e-10 relative),
/// not the pin's 2622.6633666444864.
#[test]
fn a_spline_prism_s_top_rim_round_takes_off_the_eroded_profile() {
    let want = top_rim_truth();
    assert!(
        (want - 2_616.900_810_247).abs() < 1e-8,
        "the oracle: {want}"
    );
    let prism = spline_prism();
    assert!((vol(&prism) - 2630.0).abs() < 1e-9 * 2630.0);
    let got = rounded(&prism, |b, e| {
        e.geometry()
            .ends
            .iter()
            .all(|&v| (b.vertex(v).unwrap().point().z - 10.0).abs() < 1e-9)
    })
    .unwrap();
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let v = vol(&got);
    assert!((v - want).abs() <= 1e-10 * want, "{v} vs {want}");
}

/// The every-edge oracle: the profile is convex and every edge is rounded by 1, so the body
/// is the prism shrunk by 1 (the eroded profile `Q` between heights 1 and 9) grown by the
/// unit ball. Its section at a height within the shrunk prism is `Q` grown by the unit
/// disc, `A + L + pi`; at `t` above or below it `Q` grown by `s = sqrt(1 - t^2)`,
/// `A + L s + pi s^2`, which integrates over `t` in `[0, 1]` to `A + L pi / 4 + 2 pi / 3`.
fn every_edge_truth() -> f64 {
    let (a, l) = eroded(1.0);
    8.0 * (a + l + PI) + 2.0 * a + PI * l / 2.0 + 4.0 * PI / 3.0
}

/// PF1933: every edge rounded by 1 is the shrunk prism grown by the ball (to 1e-10
/// relative; the pin builds the same, 2599.4943393498). Each corner on the spline
/// wall is the ball touching it and two planes, solved on the wall's surface
/// (`corner::quadric_ball`, a free face).
#[test]
fn a_spline_prism_with_every_edge_rounded_is_the_shrunk_prism_grown_by_the_ball() {
    let want = every_edge_truth();
    assert!((want - 2_599.494_339_35).abs() < 1e-8, "the oracle: {want}");
    let prism = spline_prism();
    let got = rounded(&prism, |_, _| true).unwrap();
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let v = vol(&got);
    assert!((v - want).abs() <= 1e-10 * want, "{v} vs {want}");
    let spheres = got
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .count();
    assert_eq!(spheres, 8, "a sphere at each of the eight corners");
}

/// `prism` with its spline top edge rounded by `r`, and its three straight top edges rounded
/// by 1 too where `rest`, in two asks.
fn spline_edge_rounded(prism: &Brep, r: f64, rest: bool) -> Result<Brep, String> {
    let top = |b: &Brep, e: &scx_brep::Edge| {
        e.ends()
            .iter()
            .all(|v| (b.vertex(*v).unwrap().point().z - 10.0).abs() < 1e-9)
    };
    let spline = |b: &Brep, e: &scx_brep::Edge| {
        top(b, e)
            && e.ends()
                .iter()
                .all(|v| (b.vertex(*v).unwrap().point().y - 10.0).abs() < 1e-9)
    };
    let ask = |pick: &dyn Fn(&Brep, &scx_brep::Edge) -> bool, r: f64| BlendAsk {
        edges: prism
            .edges()
            .filter(|e| pick(prism, e))
            .map(scx_brep::Edge::id)
            .collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let mut asks = vec![ask(&spline, r)];
    if rest {
        asks.push(ask(&|b, e| top(b, e) && !spline(b, e), 1.0));
    }
    with_cx(|cx| blend(prism, &asks, cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// Row PF1955: the spline top edge rounded by 4. Past the edge's ends the round runs on to
/// the end walls `x = 0` and `x = 20`, on its supports continued: the spline wall by its
/// ruled tangent extension, as the pin continues a B-spline support (G1R). The top rail meets
/// the end wall where the line 4 inside the cubic's end tangent does: the tangent at
/// `(20, 10)` runs along `(5, -6) / sqrt 61`, its inward normal `(-6, -5) / sqrt 61`, so the
/// rail reaches `x = 20` after `24 / 5` along it, at `y = 10 - 48.8 / sqrt 61`; the wall rail
/// ends at `(20, 10, 6)`; the profile is symmetric about `x = 10`. Before, the wall continued
/// as its cubic's own polynomial, which curls short of `x = 20`: the rail ran on to the front
/// edge `y = 0` and the round was refused (`Unrolled`, `NotLine`). The pin (303f928276) builds
/// 2550.246945699933, its end vertices at these points (`y` 3.7518002592746758); there is no
/// closed form for the volume.
#[test]
fn a_spline_top_edge_rounded_4_runs_on_to_the_end_walls_on_its_ruled_wall() {
    let prism = spline_prism();
    let got = spline_edge_rounded(&prism, 4.0, false).unwrap();
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let v = vol(&got);
    let pin = 2_550.246_945_699_933;
    assert!((v - pin).abs() <= 1e-9 * pin, "{v} vs the pin's {pin}");
    let y = 10.0 - 48.8 / 61.0_f64.sqrt();
    for want in [
        Point3::new(20.0, y, 10.0),
        Point3::new(0.0, y, 10.0),
        Point3::new(20.0, 10.0, 6.0),
        Point3::new(0.0, 10.0, 6.0),
    ] {
        let near = got
            .vertices()
            .map(|x| (x.point() - want).length())
            .fold(f64::INFINITY, f64::min);
        assert!(near <= 1e-7, "{want:?}: the nearest vertex {near} off");
    }
}

/// Row PF1955: the spline top edge rounded by 4 and the three straight top edges by 1. The
/// pin (303f928276) builds 2543.6286492012127. Its ends are corners with the straight rounds,
/// where the support is not ruled yet (row PF4648); there it is refused, as before PF1955.
#[test]
#[ignore = "PF4648: the ruled support at a corner between two asked edges; refused Unrolled"]
fn a_spline_top_edge_rounded_4_beside_straight_rounds_of_1() {
    let prism = spline_prism();
    let got = spline_edge_rounded(&prism, 4.0, true).unwrap();
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let v = vol(&got);
    let pin = 2_543.628_649_201_212_7;
    assert!((v - pin).abs() <= 1e-9 * pin, "{v} vs the pin's {pin}");
}

/// The spline prism 20 high, its top cut by the plane `z = 8 + x / 5` (an extruded side
/// profile intersected with it), so its spline top edge runs from `(0, 10, 8)` up to
/// `(20, 10, 12)`.
fn tilted_spline_prism() -> Brep {
    let p = Point2::new;
    let doc = Document::default();
    let prism = {
        let segs = vec![
            Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
            Segment::line(p(20.0, 0.0), p(20.0, 10.0)),
            Segment::Cubic {
                start: p(20.0, 10.0),
                c1: p(15.0, 16.0),
                c2: p(5.0, 16.0),
                end: p(0.0, 10.0),
            },
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let at = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        with_cx(|cx| scx_make::extrude(&region, &at, Span::new(mm(0.0), mm(20.0)), cx))
            .unwrap()
            .body
    };
    // the side profile in the plane y = 21, its local x along x and y along z, extruded along
    // -y through the prism
    let side = {
        let segs = vec![
            Segment::line(p(-1.0, -1.0), p(21.0, -1.0)),
            Segment::line(p(21.0, -1.0), p(21.0, 12.2)),
            Segment::line(p(21.0, 12.2), p(-1.0, 7.8)),
            Segment::line(p(-1.0, 7.8), p(-1.0, -1.0)),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let at = Frame::new(
            Point3::new(0.0, 21.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        with_cx(|cx| scx_make::extrude(&region, &at, Span::new(mm(0.0), mm(22.0)), cx))
            .unwrap()
            .body
    };
    with_cx(|cx| scx_boolean::boolean(&prism, &side, scx_boolean::BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

/// Row PF5592 (#33671's case 25836, reduced): the tilted prism's spline top edge rounded by 4.
/// As on the flat top, the round runs on past the edge's ends to the end walls on the spline
/// wall's ruled extension; under the tilted top the wall rail climbs, and its climb depends on
/// the wall's curvature, which stops at the wall's end: the traced rail turns at that knot line,
/// the wall's edge onto the end wall. The rail's edge must end at the turn: its curve is
/// smooth over the edge's spans, and the body passes the Full check with no finding (the rail
/// had kept a hair of the turned run past the joint, a 16.7 degree kink in its last span, where
/// its leave across the end wall's plane went unread and its end was put mid-bracket).
#[test]
fn a_tilted_spline_top_edge_rounded_4_ends_its_wall_rail_at_the_wall_s_end() {
    let prism = tilted_spline_prism();
    let spline = |b: &Brep, e: &scx_brep::Edge| {
        e.ends().iter().all(|v| {
            let q = b.vertex(*v).unwrap().point();
            (q.y - 10.0).abs() < 1e-9 && (q.z - (8.0 + q.x / 5.0)).abs() < 1e-9
        })
    };
    let ask = BlendAsk {
        edges: prism
            .edges()
            .filter(|e| spline(&prism, e))
            .map(scx_brep::Edge::id)
            .collect(),
        size: Size::Radius(mm(4.0)),
        section: Section::Circle,
    };
    assert_eq!(ask.edges.len(), 1);
    let got = with_cx(|cx| blend(&prism, &[ask], cx))
        .map(|d| d.done.body)
        .unwrap();
    let found = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
    // no closed form; the pin (ca90a33b45) builds the same call, valid at its level-2 check
    let v = vol(&got);
    let pin = 2_546.325_983_987;
    assert!((v - pin).abs() <= 1e-9 * pin, "{v} vs the pin's {pin}");
}

/// A prism 20 high on a profile whose cubic wall meets an arc wall tangent at each end: the
/// line `(0, 0)` to `(x0, 0)` (`x0 = 20 sqrt 0.84`), the arc about `(0, 8)` of radius 20 up to
/// `(20, 8)`, the cubic over `(20, 11)` and `D + 4.5 (sqrt 3 / 2, -1 / 2)` to
/// `D = (10, 10 sqrt 3)`, the arc about the origin of radius 20 on to `(0, 20)`, and the line
/// home. Each arc runs on from the cubic along its end tangent, so the cubic wall (a NURBS
/// face) is G1 with both arc walls. The top is cut by the plane `z = 8 + x / 5`, as
/// [`tilted_spline_prism`]'s.
fn tangent_arcs_prism() -> Brep {
    let p = Point2::new;
    let doc = Document::default();
    let x0 = 20.0 * 0.84_f64.sqrt();
    let s3 = 3.0_f64.sqrt();
    let d = p(10.0, 10.0 * s3);
    let prism = {
        let segs = vec![
            Segment::line(p(0.0, 0.0), p(x0, 0.0)),
            Segment::Arc {
                centre: p(0.0, 8.0),
                start: p(x0, 0.0),
                end: p(20.0, 8.0),
                sense: Sense::Forward,
            },
            Segment::Cubic {
                start: p(20.0, 8.0),
                c1: p(20.0, 11.0),
                c2: p(d.x + 4.5 * 0.5 * s3, d.y - 4.5 * 0.5),
                end: d,
            },
            Segment::Arc {
                centre: p(0.0, 0.0),
                start: d,
                end: p(0.0, 20.0),
                sense: Sense::Forward,
            },
            Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let at = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        with_cx(|cx| scx_make::extrude(&region, &at, Span::new(mm(0.0), mm(20.0)), cx))
            .unwrap()
            .body
    };
    let side = {
        let segs = vec![
            Segment::line(p(-1.0, -1.0), p(21.0, -1.0)),
            Segment::line(p(21.0, -1.0), p(21.0, 12.2)),
            Segment::line(p(21.0, 12.2), p(-1.0, 7.8)),
            Segment::line(p(-1.0, 7.8), p(-1.0, -1.0)),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let at = Frame::new(
            Point3::new(0.0, 21.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        with_cx(|cx| scx_make::extrude(&region, &at, Span::new(mm(0.0), mm(22.0)), cx))
            .unwrap()
            .body
    };
    with_cx(|cx| scx_boolean::boolean(&prism, &side, scx_boolean::BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

/// [`tangent_arcs_prism`]'s cubic top edge, from `(20, 8, 12)` to `D` at `z = 10`, rounded by
/// 2 under `proofs`, its Full check's findings with it.
fn tangent_arcs_rounded(proofs: Proofs) -> (Brep, Findings) {
    let prism = tangent_arcs_prism();
    let ends = [
        Point3::new(20.0, 8.0, 12.0),
        Point3::new(10.0, 10.0 * 3.0_f64.sqrt(), 10.0),
    ];
    let at = |v| prism.vertex(v).unwrap().point();
    let cubic = |e: &scx_brep::Edge| {
        e.ends()
            .iter()
            .all(|&v| ends.iter().any(|&q| (at(v) - q).length() < 1e-9))
    };
    let ask = BlendAsk {
        edges: prism
            .edges()
            .filter(cubic)
            .map(scx_brep::Edge::id)
            .collect(),
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    assert_eq!(ask.edges.len(), 1);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend(&prism, &[ask], &mut cx).unwrap().done.body;
    let found = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
    (got, found)
}

/// Row PF5616 (#33671's case 25836, reduced): a NURBS wall's top edge rounded to a tangent end
/// at each end. Past the cubic wall's rim the round runs on the wall's ruled extension, and
/// its rail crosses the seam onto the arc wall the cubic runs into tangent: there the round
/// touches the arc wall and ends, its end rib solved from the touch outward. The run's net
/// takes an exact station at each crossing, and the rail's trim on the cubic wall is the
/// station's feet there, each side's derivative read on its side. Under `Proofs::Sample` the
/// sampled net's row stood its allowance off the touch, so the rib was declined
/// (`RibNeedsGeneral`, as 25836 was refused); and with the station but the sampled trace's own
/// node at the trim's end, its derivative mixing the two sides of the wall's rim knot line,
/// the trim turned in a knee (25836's `TrimShape` `Sharp` on its face 17).
///
/// Both modes build a valid solid with no Full finding. No closed form: the pin (ca90a33b45)
/// builds 3149.923010310 (valid at its level-2 check), Prove to 1e-9 of it; the sampled net
/// stands within the operation's accuracy (1e-5) of the exact round, over the round's area
/// (under `pi r / 2` by the edge's length, below 14: 44 mm^2), so Sample's volume is within
/// 4.4e-4 of Prove's.
#[test]
fn a_cubic_wall_s_top_edge_rounded_to_tangent_ends_on_its_ruled_rim_builds_in_both_modes() {
    let pin = 3_149.923_010_310;
    let (prove, found) = tangent_arcs_rounded(Proofs::Prove);
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
    let vp = vol(&prove);
    assert!((vp - pin).abs() <= 1e-9 * pin, "{vp} vs the pin's {pin}");
    let (sample, found) = tangent_arcs_rounded(Proofs::Sample);
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
    let vs = vol(&sample);
    assert!((vs - vp).abs() <= 4.4e-4, "{vs} vs Prove's {vp}");
}
