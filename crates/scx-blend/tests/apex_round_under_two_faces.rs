// Written for solidcorex. Apache-2.0.
//! A concave round at a through-hole's vertical edge whose top end lies partly under the flat
//! top and partly under an earlier round (row `PF5188`, a SolidCraft user design,
//! `sharp_corner_in_fillet`): the block 30 x 40 x 10 has its top back edge (y 40, z 10) rounded
//! r6 first (R1, its band on the top face y 34..40), and the hole's edge at y 35 meets R1's
//! cylinder at z = 4 + sqrt(35). Rounding that edge (R2) fills the hole's corner from y 35 back
//! past R1's tangent line y 34 onto the flat top, so the fill's top is the top plane z = 10 for
//! y < 34 and R1's cylinder `4 + sqrt(36 - (y - 34)^2)` past it: never the cylinder continued
//! past its tangent line.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_bodyq::PointClass;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, RegionId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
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

/// The edge whose curve's middle is nearest `q`, within 0.1.
fn edge_near(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 0.1, "no edge near {q:?}: {}", best.0);
    best.1.unwrap()
}

fn round(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Blended, InsertError> {
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    with_cx(|cx| blend(body, &asks, cx))
}

fn chamfer(body: &Brep, edges: Vec<EdgeId>, d: f64) -> Result<Blended, InsertError> {
    let asks = [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }];
    with_cx(|cx| blend(body, &asks, cx))
}

/// R1's cylinder: axis along x through (y 34, z 4), radius 6.
const R1: f64 = 6.0;
const R1_Y: f64 = 34.0;
const R1_Z: f64 = 4.0;

/// The block 30 x 40 x 10 less the prism over the polygon `hole` (z -1..11), with its top back
/// edge rounded r6 (R1).
fn part(hole: &[[f64; 2]]) -> Brep {
    let block = made::block(
        &Frame::WORLD,
        [mm(30.0), mm(40.0), mm(10.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    let n = hole.len();
    let q = |i: usize| Point2::new(hole[i % n][0], hole[i % n][1]);
    let cut = with_cx(|cx| {
        let segs = (0..n).map(|i| Segment::line(q(i), q(i + 1))).collect();
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::extrude(&region, &Frame::WORLD, Span::new(mm(-1.0), mm(11.0)), cx)
            .unwrap()
            .body
    });
    let holed = with_cx(|cx| boolean(&block, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let back = edge_near(&holed, Point3::new(15.0, 40.0, 10.0));
    round(&holed, vec![back], R1).unwrap().done.body
}

/// The top's height over `y`: the flat top before R1's tangent line, R1's cylinder past it.
fn top(y: f64) -> f64 {
    if y <= R1_Y {
        10.0
    } else {
        R1_Z + (R1 * R1 - (y - R1_Y) * (y - R1_Y)).sqrt()
    }
}

/// Composite Simpson's rule of `f` over `[a, b]` in `n` (even) steps.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

/// The fill a round of radius `r` adds in a corner of half-angle `h` whose apex is at `y`
/// `apex` and whose bisector runs along -y: its plan area is `r^2 (cot h - (pi - 2h) / 2)`;
/// across a strip of y it is the width between the corner's sides and the ball's circle, and
/// its height is [`top`]. Integrated in the circle's angle `t` (`y = yc + r sin t` on the arc,
/// the sides' part beyond the arc in plain y), where every piece is smooth, so Simpson's rule
/// is exact to ~1e-12 at these step counts.
fn fill(apex: f64, h: f64, r: f64) -> f64 {
    let yc = apex - r / fmath::sin(h);
    // the corner's full width at y, and the ball's half chord
    let side = |y: f64| 2.0 * (apex - y) * fmath::tan(h);
    // up to the ball's top: the sides' width less the chord, over y = yc + r sin t from the
    // feet (at t = h) to the ball's top (t = pi/2)
    let t0 = h;
    let t1 = std::f64::consts::FRAC_PI_2;
    let arc = |t: f64| {
        let y = yc + r * fmath::sin(t);
        (side(y) - 2.0 * r * fmath::cos(t)) * top(y) * r * fmath::cos(t)
    };
    // split at R1's tangent line where it crosses the arc's span, so each piece is smooth
    let mut pieces = vec![t0];
    if R1_Y > yc + r * fmath::sin(t0) && R1_Y < yc + r {
        pieces.push(fmath::asin((R1_Y - yc) / r));
    }
    pieces.push(t1);
    let mut v: f64 = pieces
        .windows(2)
        .map(|w| simpson(arc, w[0], w[1], 20_000))
        .sum();
    // above the ball's top: the whole width
    let mut ys = vec![yc + r];
    if R1_Y > yc + r && R1_Y < apex {
        ys.push(R1_Y);
    }
    ys.push(apex);
    v += ys
        .windows(2)
        .map(|w| simpson(|y| side(y) * top(y), w[0], w[1], 20_000))
        .sum::<f64>();
    v
}

/// The round (or with `chamfer`, the equal chamfer) of size `r` at the edge through `edge`
/// adds `expect` to `b`, a solid Full clean, its top at `flat` the flat top z 10.
fn assert_fill(b: &Brep, edge: Point3, (r, chamfered): (f64, bool), expect: f64, flat: Point3) {
    let before = vol(b);
    let e = edge_near(b, edge);
    let done = if chamfered {
        chamfer(b, vec![e], r)
    } else {
        round(b, vec![e], r)
    }
    .unwrap_or_else(|e| panic!("{r} chamfer {chamfered}: {e:?}"));
    let out = &done.done.body;
    let report = with_cx(|cx| scx_check::check(out, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "r {r}: {report:?}");
    assert!(report.is_clean(), "r {r}: {report:?}");
    let added = vol(out) - before;
    assert!(
        (added - expect).abs() <= 1e-6,
        "r {r}: added {added} vs {expect} ({:+e})",
        added - expect
    );
    // the fill's top before R1's tangent line is the flat top: just under it is solid, just
    // over it is outside
    let class = |p: Point3| {
        scx_bodyq::classify_point(out, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    let solid = |c: PointClass| matches!(c, PointClass::In(r) if r != RegionId::OUTSIDE);
    let under = Point3::new(flat.x, flat.y, 10.0 - 1e-3);
    let over = Point3::new(flat.x, flat.y, 10.0 + 1e-3);
    assert!(solid(class(under)), "r {r}: {under:?} not in the fill");
    assert!(!solid(class(over)), "r {r}: {over:?} in the body");
}

/// The triangle (9, 5) (21, 5) (15, 35): its apex half-angle h = atan(0.2) (22.62 deg whole).
const TRIANGLE: [[f64; 2]; 3] = [[9.0, 5.0], [21.0, 5.0], [15.0, 35.0]];

/// R2 at the triangle's apex edge, r 0.3, 0.5 and 1: the fill's ends lie on both sides of
/// R1's tangent line y 34 (the feet at 35 - r cot h cos h), its added volume the closed form
/// under the flat top and R1's cylinder (r 0.5: 9.06371).
#[test]
fn the_apex_round_fills_under_the_top_and_the_earlier_round() {
    let b = part(&TRIANGLE);
    let h = fmath::atan(0.2);
    let edge = Point3::new(15.0, 35.0, top(35.0) / 2.0);
    for r in [0.3, 0.5, 1.0] {
        let feet = 35.0 - r / fmath::tan(h) * fmath::cos(h);
        assert!(feet < R1_Y, "r {r}");
        // a point of the fill under the flat top: on the bisector, past the ball's top
        let flat = Point3::new(15.0, 35.0 - r / fmath::sin(h) + r + 0.01, 0.0);
        assert!(flat.y < R1_Y);
        assert_fill(&b, edge, (r, false), fill(35.0, h, r), flat);
    }
}

/// The 90-deg corner of the pocket x 10..20, y 10..35 at (10, 35), rounded r3: the fill y 32..35
/// lies under the flat top below y 34 and under R1 past it. Closed form 19.26081 (the pin
/// 19.2608); at (10.1, 33.2) the top is the flat top z 10.
#[test]
fn the_pocket_corner_round_fills_under_the_top_and_the_earlier_round() {
    let b = part(&[[10.0, 10.0], [20.0, 10.0], [20.0, 35.0], [10.0, 35.0]]);
    let edge = Point3::new(10.0, 35.0, top(35.0) / 2.0);
    // the corner (10, 35) with sides along +x and -y: the fill is the 3 x 3 square at the
    // corner less the quarter disc about (13, 32); over y = 32 + 3 sin t its width is
    // 3 - 3 cos t, split at R1's tangent line (sin t = 2 / 3) so each piece is smooth
    let strip = |t: f64| {
        let y = 32.0 + 3.0 * fmath::sin(t);
        (3.0 - 3.0 * fmath::cos(t)) * top(y) * 3.0 * fmath::cos(t)
    };
    let split = fmath::asin(2.0 / 3.0);
    let v = simpson(strip, 0.0, split, 20_000)
        + simpson(strip, split, std::f64::consts::FRAC_PI_2, 20_000);
    assert!((v - 19.260_808).abs() < 1e-6, "{v}");
    assert_fill(&b, edge, (3.0, false), v, Point3::new(10.1, 33.2, 0.0));
}

/// The equal chamfer d 1.5 at the pocket's corner (row PF5188): the fill is the triangle
/// (10, 35) (11.5, 35) (10, 33.5) the chamfer cuts off the corner, its width at y `y - 33.5`,
/// under the flat top below y 34 and R1 past it; the pin builds +11.2151218559. (At the
/// triangle's apex the pin refuses d 1.5 as too large, a fit of 1.0198, and scx refuses it as
/// a concave chain's lip: beyond the pin, left to its own row.)
#[test]
fn the_pocket_corner_chamfer_fills_under_the_top_and_the_earlier_round() {
    let b = part(&[[10.0, 10.0], [20.0, 10.0], [20.0, 35.0], [10.0, 35.0]]);
    let d = 1.5;
    let low = 35.0 - d;
    let strip = |y: f64| (y - low) * top(y);
    let v = simpson(strip, low, R1_Y, 20_000) + simpson(strip, R1_Y, 35.0, 20_000);
    assert!((v - 11.215_121_856).abs() < 1e-6, "{v}");
    let edge = Point3::new(10.0, 35.0, top(35.0) / 2.0);
    assert_fill(&b, edge, (d, true), v, Point3::new(10.1, 33.8, 0.0));
}
