// Written for solidcorex. Apache-2.0.
//! A post's rim rounded under a gable roof (row `PF5210`, a user design's Fillet5 reduced to
//! plain values). A round post of radius `R = 24` stands from `z = 0` under two planes that
//! slope down by `a` each way from a ridge along x at `y = 0, z = 25`. The rim is two edges
//! that meet at `(+-R, 0, 25)`, where they turn by `2a` (within the rounds' tangency
//! tolerance) and the ridge, a sharp edge, ends; at `(R, 0, 25)` the post's seam meets them
//! too. Both rims are rounded `r`.
//!
//! The pin (`blend_corner::classify`, `side_edges_tangent`) passes the seam, a smooth edge,
//! and turns the two rounds at the ridge: each is mitred on the other, as at `(-R, 0, 25)`
//! where no seam stands. scx read the seam's corner as a join ending on a cliff and refused it
//! (`BL12`).
//!
//! **Truth.** The body is convex and symmetric in `y = 0`, so the two rounds meet on that
//! plane. On the half `y <= 0` the result is the post under the one roof plane
//! `z = 25 + s y` (`s = tan a`) with only the rim rounded: inside the rounds' band its top is
//! the top of the union of the balls of radius `r` inside the half body, whose centres fill
//! `E = {rho <= R - r, z <= 25 + s y - r sqrt(1 + s^2)}`. Over a column `q` that top is the
//! plane where the ball tangent to the plane above `q` has its centre in `E` (centre
//! `q + (0, s r / sqrt(1 + s^2))`), else the highest ball centred on `E`'s rim curve within
//! `r` of `q`: a one-dimensional maximum of a concave function. The volume is the roof
//! prism's, in closed form, less that deficit, integrated in the rim's normal coordinates
//! (Simpson's rule, the square-root foot at the rim taken out by `u = u_k w^2`). It agrees
//! with Pappus at `a = 0` (a torus) to 7e-11 relative, and with the pin's volumes (probe on
//! the pin, every rim edge picked) to 4e-9 relative; scx's sampled mitre stands within the
//! fitted rounds' tolerance of it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, CornerKind, CornerRoute, Size, blend, classify, plan};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The post's radius.
const R: f64 = 24.0;
/// The ridge's height.
const TOP: f64 = 25.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The post (seamed at `(R, 0)`) under the gable of slope `a` degrees.
fn post(a: f64) -> Brep {
    let doc = Document::default();
    let disc = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), R, Sense::Forward)],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let post = extrude(
        &disc,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(40.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // the gable in the plane x = 0, its sketch axes y and z, run along x
    let drop = 30.0 * fmath::tan(a.to_radians());
    let pts = [
        [-30.0, -1.0],
        [30.0, -1.0],
        [30.0, TOP - drop],
        [0.0, TOP],
        [-30.0, TOP - drop],
    ];
    let segs = (0..pts.len())
        .map(|i| {
            let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]))
        })
        .collect();
    let gable = Region::new(segs, vec![], doc.resolution()).unwrap();
    let along_x = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let gable = extrude(
        &gable,
        &along_x,
        Span::new(mm(-40.0), mm(40.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&post, &gable, BooleanOp::Intersect, &mut cx)
        .unwrap()
        .body
}

/// The rim: the edges high on the post off the ridge.
fn rim(body: &Brep) -> Vec<EdgeId> {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                p.z > 20.0 && p.y.abs() > 1.0
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 2, "{found:?}");
    found
}

fn round(body: &Brep, r: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges: rim(body),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }]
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

fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// The largest of `f` over `[lo, hi]`, where it is unimodal (golden section to rounding).
fn golden(f: &dyn Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    let g = (5.0_f64.sqrt() - 1.0) / 2.0;
    let (mut x1, mut x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
    let (mut f1, mut f2) = (f(x1), f(x2));
    for _ in 0..80 {
        if f1 < f2 {
            lo = x1;
            x1 = x2;
            f1 = f2;
            x2 = lo + g * (hi - lo);
            f2 = f(x2);
        } else {
            hi = x2;
            x2 = x1;
            f2 = f1;
            x1 = hi - g * (hi - lo);
            f1 = f(x1);
        }
    }
    f(0.5 * (lo + hi))
}

/// Simpson's rule for `f` over `[lo, hi]` in `n` (even) steps.
fn simpson(f: &dyn Fn(f64) -> f64, lo: f64, hi: f64, n: u32) -> f64 {
    let h = (hi - lo) / f64::from(n);
    let mut sum = f(lo) + f(hi);
    for i in 1..n {
        sum += f(lo + f64::from(i) * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

/// The volume of the post under the gable of slope `a` degrees, its rim rounded `r` and the
/// rounds mitred on `y = 0` (the module docs).
fn truth(a: f64, r: f64) -> f64 {
    let s = fmath::tan(a.to_radians());
    let k = (1.0 + s * s).sqrt();
    // the ball tangent to the roof above a column stands this far across from it
    let c = s * r / k;
    let rim = |t: f64| {
        let (sn, cs) = fmath::sin_cos(t);
        (R * cs, R * sn)
    };
    // the centres' rim curve, `r` inside the post
    let inner = |t: f64| {
        let (sn, cs) = fmath::sin_cos(t);
        ((R - r) * cs, (R - r) * sn)
    };
    // whether a ball centred over `(x, y)` stands inside the post
    let inside = |x: f64, y: f64| fmath::hypot(x, y) <= R - r;
    let top = |x: f64, y: f64, t0: f64| {
        if inside(x, y + c) {
            return TOP + s * y;
        }
        golden(
            &|t: f64| {
                let (ex, ey) = inner(t);
                let d2 = (x - ex) * (x - ex) + (y - ey) * (y - ey);
                let z = TOP + s * ey - r * k;
                if d2 <= r * r {
                    z + (r * r - d2).sqrt()
                } else {
                    z - (d2 - r * r).sqrt() * 1e3
                }
            },
            t0 - 1.0,
            t0 + 1.0,
        )
    };
    // the roof prism over the half disc y <= 0
    let prism = TOP * PI * R * R / 2.0 - (2.0 / 3.0) * s * R * R * R;
    let per_t = |t: f64| {
        let (px, py) = rim(t);
        let (sn, cs) = fmath::sin_cos(t);
        let q = |u: f64| (px - u * cs, py - u * sn);
        // the band's inner edge: the first depth whose roof ball stands inside
        let (mut lo, mut hi) = (0.0, r + 2.0 * c + 1e-3);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            let (x, y) = q(m);
            if inside(x, y + c) {
                hi = m;
            } else {
                lo = m;
            }
        }
        let uk = 0.5 * (lo + hi);
        let g = |u: f64| {
            let (x, y) = q(u);
            (TOP + s * y - top(x, y, t)) * (R - u)
        };
        simpson(&|w: f64| g(uk * w * w) * 2.0 * uk * w, 0.0, 1.0, 128)
    };
    2.0 * (prism - simpson(&per_t, PI, 2.0 * PI, 256))
}

/// Both ridge ends turn: the seamed one as the plain one (they read a cliff join before).
#[test]
fn a_gable_post_rim_turns_at_both_ridge_ends() {
    for a in [0.3, 0.535, 3.0] {
        let body = post(a);
        let asks = round(&body, 6.1);
        let p = plan(
            &body,
            &asks,
            mm(1e-7),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(p.corners().len(), 2);
        for c in p.corners() {
            assert_eq!(c.kind(), CornerKind::Turn, "a {a}");
            assert!(
                matches!(
                    classify(&body, &p, &asks, c, &BlendOptions::default()),
                    CornerRoute::Built(_)
                ),
                "a {a}"
            );
        }
    }
}

/// The rounds mitred on the ridge's plane, against the truth (the module docs). The pin's
/// volumes (probe on the pin, every rim edge picked): r 6.1 at 0.3, 0.535 and 3 degrees
/// 44015.142052, 43946.147000, 43218.420857; r 3 at 0.535 degrees 44787.532238. The rounds'
/// nets are fitted to the resolution's approximation tolerance, so the volume stands within
/// that tolerance times their area of the truth; the mitre is the pin's sampled two-point
/// trace (Sample).
#[test]
fn a_gable_post_rim_round_is_mitred_on_the_ridge_plane() {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let approx = doc.resolution().approx().mm();
    for (a, r) in [(0.3, 6.1), (0.535, 6.1), (3.0, 6.1), (0.535, 3.0)] {
        let body = post(a);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out =
            blend(&body, &round(&body, r), &mut cx).unwrap_or_else(|e| panic!("a {a} r {r}: {e}"));
        let b = &out.done.body;
        sound(b);
        // bottom, side, two roof planes, two rounds
        assert_eq!(b.faces().count(), 6, "a {a} r {r}");
        let (v, want) = (vol(b), truth(a, r));
        let area = 2.0 * PI * R * (PI / 2.0) * r;
        assert!(
            (v - want).abs() <= approx * area,
            "a {a} r {r}: {v} != {want}"
        );
    }
}
