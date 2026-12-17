// Written for solidcorex. Apache-2.0.
//! Row `PF5190` slice 2 (Brett D62 12-17): the rolling ball's corner
//! ([`CornerChoice::RollingBall`]) where three concave rounds meet at the saddle vertex of
//! three boxes (the user case `three_square`), the three convex edges between them sharp.
//! The pin refuses the corner (`CornerUnsupported`); the setback corner stays the default
//! (`tests/setback_saddle.rs`).
//!
//! **Faces.** 12 planes, 3 rounds each cut at its setback and its last piece up to the
//! corner's cut (two faces of one cylinder), 6 pipe sheets and the corner sphere: 25.
//!
//! **Volume.** The three boxes are 50000; each round takes `(1 - pi/4) r^2` off its whole
//! run, 20, 25 and 25 up to the vertex, so `70 (1 - pi/4) r^2`; the corner adds `c r^3`,
//! every point of it the vertex plus `r` times a fixed vector. `c` is integrated here from
//! the closing's geometry, independently of the build: by the divergence theorem about the
//! vertex, where every plane through it adds nothing, `3 c` is the flux of `p - vertex`
//! through the corner's faces less the rounds' run on to the vertex:
//! - each cylinder, short of the vertex by the cut `t(theta)` (the least lower end of the
//!   ellipse's balls on the ruling, found by a scan and golden section), adds
//!   `integral (cos + sin - 1) t dtheta`;
//! - each sheet, the pipe between its crease with the cylinder (where the pipe's point
//!   enters it, by bisection) and the convex edge, by Gauss-Legendre on `(phi, psi)`;
//! - the sphere, the spherical triangle between the three great circles normal to the
//!   ellipses at `V` (closed forms for its solid angle and its first moment) less the three
//!   lenses inside the cylinders (Gauss-Legendre, each lens's edge by bisection).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::many_single_char_names
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI};

use scx_blend::{BlendAsk, BlendOptions, CornerChoice, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn sq(x: f64) -> f64 {
    x * x
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let doc = Document::default();
    let c = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ]
    .map(|[x, y]| Point2::new(x, y));
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(lo[2]), mm(hi[2])),
        &doc,
    )
    .unwrap()
    .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The three boxes' union, 50000 mm^3.
fn three_square() -> Brep {
    let a = block([0.0, 0.0, 0.0], [25.0, 25.0, 20.0]);
    let b = block([25.0, 0.0, 0.0], [50.0, 25.0, 40.0]);
    let c = block([25.0, 25.0, 0.0], [50.0, 50.0, 20.0]);
    union(&union(&a, &b), &c)
}

fn edge(body: &Brep, a: Point3, b: Point3) -> EdgeId {
    let near = |x: Point3, y: Point3| (x - y).length() < 1e-9;
    body.edges()
        .find(|e| {
            let [s, t] = [e.start().point(), e.end().point()];
            (near(s, a) && near(t, b)) || (near(s, b) && near(t, a))
        })
        .map_or_else(|| panic!("no edge {a:?} {b:?}"), scx_brep::Edge::id)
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

fn rolled(body: &Brep, r: f64) -> Brep {
    let at = p(25.0, 25.0, 20.0);
    let asks: Vec<BlendAsk> = [p(25.0, 25.0, 0.0), p(25.0, 0.0, 20.0), p(50.0, 25.0, 20.0)]
        .into_iter()
        .map(|far| BlendAsk {
            edges: vec![edge(body, far, at)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    let opts = BlendOptions {
        corner: CornerChoice::RollingBall,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(body, &asks, &opts, cx))
        .unwrap()
        .done
        .body
}

// ---- the corner term, from the closing's geometry (unit radius; module docs) ----

/// Gauss-Legendre nodes and weights on `[a, b]`.
fn gauss(n: usize, a: f64, b: f64) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let mut x = fmath::cos(PI * (i as f64 + 0.75) / (n as f64 + 0.5));
        let mut dp = 0.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let k = k as f64;
                let p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            let nn = n as f64;
            dp = nn * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        let w = 2.0 / ((1.0 - x * x) * dp * dp);
        out.push((0.5 * (a + b) + 0.5 * (b - a) * x, 0.5 * (b - a) * w));
    }
    out
}

/// Panels on `[a, b]` graded towards `a` (each half the next), `m` nodes each.
fn graded(a: f64, b: f64, panels: usize, m: usize) -> Vec<(f64, f64)> {
    let mut cuts = vec![b];
    let mut x = b;
    for _ in 0..panels {
        x = a + 0.5 * (x - a);
        cuts.push(x);
    }
    cuts.push(a);
    cuts.reverse();
    cuts.windows(2).flat_map(|w| gauss(m, w[0], w[1])).collect()
}

/// The root of `f` between `a` and `b`, where `f` changes sign, by bisection.
fn root(f: impl Fn(f64) -> f64, mut a: f64, mut b: f64) -> f64 {
    let below = f(a) <= 0.0;
    for _ in 0..200 {
        let m = 0.5 * (a + b);
        if (f(m) <= 0.0) == below {
            a = m;
        } else {
            b = m;
        }
    }
    0.5 * (a + b)
}

/// The ellipse's ball centre at `tau` (round 2: frame `(x, y, z)`, its axis `(1, 1, t)`).
fn ridge(tau: f64) -> Vec3 {
    let a = (1.0 - tau * tau).sqrt();
    Vec3::new(a, a, tau)
}

/// The cut of round 2's cylinder on the ruling at `theta`: the least over the balls of
/// the lower end of the ruling's part inside them.
fn cut(theta: f64) -> f64 {
    let (x, y) = (1.0 - fmath::cos(theta), 1.0 - fmath::sin(theta));
    let g = |tau: f64| {
        let c = ridge(tau);
        let h = sq(c.x - x) + sq(c.y - y);
        if h < 1.0 { tau - (1.0 - h).sqrt() } else { 0.0 }
    };
    let top = FRAC_1_SQRT_2;
    let n = 4000_u32;
    let (mut best, mut at) = (g(top), top);
    for i in 0..n {
        let t = top * f64::from(i) / f64::from(n);
        if g(t) < best {
            best = g(t);
            at = t;
        }
    }
    // golden section about the scan's least
    let h = top / f64::from(n);
    let (mut a, mut b) = ((at - h).max(0.0), (at + h).min(top));
    let gr = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..80 {
        let (c, d) = (b - gr * (b - a), a + gr * (b - a));
        if g(c) < g(d) { b = d } else { a = c }
    }
    best.min(g(0.5 * (a + b)))
}

/// Round 2's pipe at `(phi, psi)`: the ball at `tau = sin phi` and the unit normal to it.
fn pipe(phi: f64, psi: f64) -> (Vec3, Vec3) {
    let (s, c) = fmath::sin_cos(phi);
    let m = (2.0 * c * c + 4.0 * s * s).sqrt();
    let w = FRAC_1_SQRT_2;
    let n = Vec3::new(
        -fmath::cos(psi) * c / m - fmath::sin(psi) * w,
        -fmath::cos(psi) * c / m + fmath::sin(psi) * w,
        -fmath::cos(psi) * 2.0 * s / m,
    );
    (ridge(s), n)
}

/// Inside round 2's cylinder (its axis `(1, 1, t)`): negative.
fn in_cylinder(q: Vec3) -> f64 {
    sq(q.x - 1.0) + sq(q.y - 1.0) - 1.0
}

/// The corner term `c` (module docs).
fn corner_term() -> f64 {
    // the cylinders
    // the sphere cuts the rulings on which the lower end still falls at V
    let end_slope = |th: f64| {
        let (x, y) = (1.0 - fmath::cos(th), 1.0 - fmath::sin(th));
        let g = |tau: f64| {
            let c = ridge(tau);
            tau - (1.0 - sq(c.x - x) - sq(c.y - y)).sqrt()
        };
        g(FRAC_1_SQRT_2) - g(FRAC_1_SQRT_2 - 1e-7)
    };
    let star = root(end_slope, FRAC_PI_4, 1e-3);
    let mut cyl = 0.0;
    for (lo, hi) in [
        (0.0, star),
        (star, FRAC_PI_2 - star),
        (FRAC_PI_2 - star, FRAC_PI_2),
    ] {
        for (th, w) in gauss(24, lo, hi) {
            cyl += w * (fmath::cos(th) + fmath::sin(th) - 1.0) * cut(th);
        }
    }
    // a sheet (round 2's at the edge along y); the other is its mirror
    let mut sheet = 0.0;
    for (phi, wu) in graded(0.0, FRAC_PI_4, 12, 12) {
        let edge = fmath::asin(fmath::cos(phi) * FRAC_1_SQRT_2);
        let f = |psi: f64| {
            let (c, n) = pipe(phi, psi);
            -in_cylinder(c + n)
        };
        let mut lo = edge;
        while f(lo) < 0.0 {
            lo -= 1e-3;
        }
        let crease = root(f, lo, lo + 1e-3);
        for (psi, wv) in gauss(24, crease, edge) {
            let h = 1e-6;
            let at = |a: f64, b: f64| {
                let (c, n) = pipe(a, b);
                c + n
            };
            let su = (at(phi + h, psi) - at(phi - h, psi)) * (0.5 / h);
            let sv = (at(phi, psi + h) - at(phi, psi - h)) * (0.5 / h);
            let (c, n) = pipe(phi, psi);
            let area = su.cross(sv).length();
            sheet += wu * wv * (c + n).dot(-n) * area;
        }
    }
    // the sphere: the triangle between the three great circles less the lenses
    let v = Vec3::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2, FRAC_1_SQRT_2);
    let e = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let corners: Vec<Vec3> = (0..3)
        .map(|m| (e[(m + 1) % 3] + e[(m + 2) % 3]) * -FRAC_1_SQRT_2)
        .collect();
    let (a, b, c) = (corners[0], corners[1], corners[2]);
    let omega = 2.0
        * fmath::atan2(
            a.dot(b.cross(c)).abs(),
            1.0 + a.dot(b) + b.dot(c) + c.dot(a),
        );
    let centroid = Vec3::new(-1.0, -1.0, -1.0) * (1.0 / 3f64.sqrt());
    let mut first = Vec3::new(0.0, 0.0, 0.0);
    for m in 0..3 {
        let (p, q) = (corners[m], corners[(m + 1) % 3]);
        let mut nrm = p.cross(q) * (1.0 / p.cross(q).length());
        if nrm.dot(centroid) < 0.0 {
            nrm = -nrm;
        }
        first += nrm * (0.5 * fmath::acos(p.dot(q)));
    }
    let tri = omega + v.dot(first);
    // round 2's lens: about its great circle, normal (-1, -1, 1) into the triangle
    let nk = Vec3::new(-1.0, -1.0, 1.0) * (1.0 / 3f64.sqrt());
    let g1 = Vec3::new(1.0, -1.0, 0.0) * FRAC_1_SQRT_2;
    let g2 = nk.cross(g1);
    let on = |al: f64, be: f64| {
        (g1 * fmath::cos(al) + g2 * fmath::sin(al)) * fmath::cos(be) + nk * fmath::sin(be)
    };
    let inside = |al: f64| in_cylinder(v + on(al, 0.0));
    // the arc inside the cylinder: its middle the lens's deepest point, towards -(1, 1, 1)
    let mid = fmath::atan2(centroid.dot(g2), centroid.dot(g1));
    assert!(
        inside(mid) < 0.0,
        "the great circle's middle is inside the cylinder"
    );
    let a1 = root(|al| -inside(al), mid, mid - FRAC_PI_2);
    let a2 = root(|al| -inside(al), mid, mid + FRAC_PI_2);
    let mut lens = 0.0;
    for (al, wa) in gauss(32, a1, a2) {
        let f = |be: f64| -in_cylinder(v + on(al, be));
        let top = root(f, 0.0, FRAC_PI_4);
        for (be, wb) in gauss(24, 0.0, top) {
            lens += wa * wb * fmath::cos(be) * (1.0 + v.dot(on(al, be)));
        }
    }
    let sphere = -(tri - 3.0 * lens);
    (3.0 * (cyl + 2.0 * sheet) + sphere) / 3.0
}

fn faces_by_kind(b: &Brep) -> [usize; 4] {
    let mut n = [0; 4];
    for f in b.faces() {
        let i = match f.surface() {
            Surface::Plane(_) => 0,
            Surface::Cylinder(_) => 1,
            Surface::Sphere(_) => 2,
            _ => 3,
        };
        n[i] += 1;
    }
    n
}

#[test]
fn three_concave_rounds_meet_in_the_rolling_balls_corner() {
    let c = corner_term();
    // the closing's corner takes a little off the three rounds run on to the vertex
    assert!(c < 0.0 && c > -0.01, "corner term {c}");
    let body = three_square();
    for r in [1.0, 2.0, 3.0] {
        let name = format!("r = {r}");
        let b = rolled(&body, r);
        // 12 planes; 3 rounds, each in two pieces of one cylinder; the sphere; 6 sheets
        assert_eq!(faces_by_kind(&b), [12, 6, 1, 6], "{name}");
        let want = 50_000.0 + 70.0 * (1.0 - PI / 4.0) * r * r + c * r * r * r;
        let got = vol(&b);
        assert!(
            (got - want).abs() < 1e-6,
            "{name}: {got} against {want} (c = {c})"
        );
        with_cx(|cx| {
            let rep = scx_check::check(&b, cx, Scope::Full).unwrap();
            assert_eq!(rep.class, Class::Solid, "{name}");
            // open (PF5190): at the three rail ends `X` the sheets close to a point where the
            // pipe passes its ridge's focus, and their creases with the cylinders leave `X`
            // as `theta^(3/2)` (no finite radius there); the check names just those: the six
            // sheets' folds, the three sharp edges' speed and the six creases' radius at `X`
            let at_x = |f: &String| {
                (f.starts_with("SurfaceFlaw") && f.contains("Folds"))
                    || (f.starts_with("CurveShape")
                        && (f.contains("Speed") || f.contains("Radius")))
            };
            let list: Vec<String> = rep.list.iter().map(|f| format!("{f:?}")).collect();
            assert_eq!(list.len(), 15, "{name}: {list:?}");
            assert!(list.iter().all(at_x), "{name}: {list:?}");
        });
    }
}
