// Written for solidcorex. Apache-2.0.
//! The pin's rim round where a pocket's walls stand on the outer rounds' tangent lines
//! (`solidcore-ops/tests/tangent_rollover.rs`, #28689; row PF4949).
//!
//! A rim round where a pocket's walls stand on the outer rounds' tangent lines.
//!
//! The slab is 100 x 100 x 20 with every edge rounded 10, so its sides are half cylinders and
//! its top is flat only for |x|, |y| <= 40. The pocket 80 x 80 through it puts its walls on
//! those tangent lines. Its upright corners are rounded 22, and each round's cap at z = 20 is a
//! flat face between the round and the two outer rounds' tangent lines: at the corner round's
//! end it comes to a point, the line y = 40 (or x = -40) leaving the vertex along the rim. The
//! rim round of radius 2 along the wall's top touches the outer round, not the cap, from its
//! straight edge on into the corner, and rolls onto the cap partway along the corner's arc, at
//! the angle acos(22 / 24) from the arc's end, where its ball's contact crosses that line. Its
//! Join at the arc's end is on one ball for both rounds. It was refused ("no corner where its
//! rounds meet could be built at this size", the Join's rail missing the smooth edge it looked
//! for its end on).
//!
//! The removed volume is the round's: the material the ball, rolling on the wall and the top,
//! cannot reach, the solid less its opening by the ball. A point of the solid is removed when
//! its distance to E, the ball centres whose ball stays in the solid, exceeds the radius. Near a
//! corner E is the centres at least 24 from the corner round's axis and at least 2 below the top,
//! the flat cap or an outer round. The straight rim's section is in closed form, and so is the
//! corner's where the ball touches the cap (its section is the square's spandrel 4 - pi there);
//! where it touches the outer round, the corner's section is integrated by quadrature of that
//! definition. A tip of the open pocket, where the wall stands on the centre of the slab
//! corner's sphere, removes the straight section turned half a turn about the sphere's centre.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const SLAB: f64 = 50.0;
const THICK: f64 = 20.0;
const OUTER: f64 = 10.0;
const POCKET: f64 = 40.0;
const CORNER: f64 = 22.0;
const RIM: f64 = 2.0;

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
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| scx_make::block(&f, size.map(mm), cx))
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `p` at its middle.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - p).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-3, "no edge at {p:?}: nearest {}", best.0);
    best.1.unwrap()
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|d| d.done.body)
}

/// The slab with its edges rounded, less the pocket, its upright corners rounded. `open`: the
/// side at +x is cut away too (the pocket runs out there, a U), and only the corners at -x are
/// rounded.
fn rounded_pocket(open: bool) -> Brep {
    let slab = block([-SLAB, -SLAB, 0.0], [2.0 * SLAB, 2.0 * SLAB, THICK]);
    let mut outer = Vec::new();
    for z in [0.0, THICK] {
        for q in [[0.0, -SLAB], [0.0, SLAB], [-SLAB, 0.0], [SLAB, 0.0]] {
            outer.push(edge_at(&slab, [q[0], q[1], z]));
        }
    }
    for q in [[SLAB, SLAB], [-SLAB, SLAB], [SLAB, -SLAB], [-SLAB, -SLAB]] {
        outer.push(edge_at(&slab, [q[0], q[1], THICK / 2.0]));
    }
    let slab = round(&slab, outer, OUTER).unwrap();
    let pocket = block(
        [-POCKET, -POCKET, -1.0],
        [2.0 * POCKET, 2.0 * POCKET, THICK + 2.0],
    );
    let mut b = cut(&slab, &pocket);
    let corners: &[[f64; 2]] = if open {
        let side = block([POCKET, -POCKET, -1.0], [SLAB, 2.0 * POCKET, THICK + 2.0]);
        b = cut(&b, &side);
        &[[-POCKET, POCKET], [-POCKET, -POCKET]]
    } else {
        &[
            [POCKET, POCKET],
            [-POCKET, POCKET],
            [POCKET, -POCKET],
            [-POCKET, -POCKET],
        ]
    };
    let uprights = corners
        .iter()
        .map(|q| edge_at(&b, [q[0], q[1], THICK / 2.0]))
        .collect();
    round(&b, uprights, CORNER).unwrap()
}

/// The rounded pocket's volume: the slab (its section a stadium: the flat 80 x 80 by 20, the
/// half cylinders along its sides, a sphere at its corners), less the pocket (and, open, the
/// half cylinder 80 long the side cut takes), with the corner rounds' fill.
fn pocket_volume(open: bool) -> f64 {
    let flat = 2.0 * (SLAB - OUTER);
    let slab = THICK * flat * flat
        + PI * OUTER * OUTER / 2.0 * 4.0 * flat
        + 4.0 / 3.0 * PI * fmath::powi(OUTER, 3);
    let side = if open {
        2.0 * POCKET * PI * OUTER * OUTER / 2.0
    } else {
        0.0
    };
    let corners = if open { 2.0 } else { 4.0 };
    slab - THICK * fmath::powi(2.0 * POCKET, 2) - side
        + corners * THICK * CORNER * CORNER * (1.0 - PI / 4.0)
}

/// The straight rim's removed section: in a plane x = const, between the wall y = 40 (the
/// material at y >= 40), the outer round (centre (40, 10), radius 10) and the ball (centre
/// (42, 10 + sqrt 60), radius 2, touching the round at y = 42.5): with u = y - 40,
/// the integral over [0, 2.5] of 10 + sqrt(100 - u^2) - (10 + sqrt 60) - sqrt(4 - (u - 2)^2).
fn straight_area() -> f64 {
    let a = fmath::asin(0.25);
    25.0 + (2.5 * 93.75_f64.sqrt() + 100.0 * a) / 2.0
        - 2.5 * (10.0 + 60.0_f64.sqrt())
        - ((0.5 * 3.75_f64.sqrt() + 4.0 * a) / 2.0 + PI)
}

/// The straight section's first moment about the line through the outer round's centre along
/// the rim (the tip's axis): the integral over [0, 2.5] of (circle^2 - ball^2) / 2,
/// 20 - 2u - sqrt 60 sqrt(4 - (u - 2)^2).
fn straight_moment() -> f64 {
    let a = fmath::asin(0.25);
    50.0 - 6.25 - 60.0_f64.sqrt() * ((0.5 * 3.75_f64.sqrt() + 4.0 * a) / 2.0 + PI)
}

/// The corner's axis, for the corner at (-40, 40).
const AX: [f64; 2] = [-(POCKET - CORNER), POCKET - CORNER];
/// The ball centres' distance from the corner's axis.
const RS: f64 = CORNER + RIM;

/// The point at radius `r`, angle `th` about the corner's axis (0 toward +y, the straight rim's
/// end; pi/2 toward -x).
fn polar(r: f64, th: f64) -> [f64; 2] {
    [AX[0] - r * fmath::sin(th), AX[1] + r * fmath::cos(th)]
}

/// The top at (x, y) by the corner: the flat cap for x >= -40, y <= 40, else an outer round.
fn top_z(x: f64, y: f64) -> f64 {
    let z0 = THICK - OUTER;
    if y > POCKET {
        z0 + (OUTER * OUTER - fmath::powi(y - POCKET, 2)).max(0.0).sqrt()
    } else if x < -POCKET {
        z0 + (OUTER * OUTER - fmath::powi(x + POCKET, 2)).max(0.0).sqrt()
    } else {
        THICK
    }
}

/// The ball centres' surface below the top, at (x, y).
fn centre_z(x: f64, y: f64) -> f64 {
    let (z0, d) = (THICK - OUTER, OUTER - RIM);
    if y > POCKET {
        z0 + (d * d - fmath::powi(y - POCKET, 2)).max(0.0).sqrt()
    } else if x < -POCKET {
        z0 + (d * d - fmath::powi(x + POCKET, 2)).max(0.0).sqrt()
    } else {
        THICK - RIM
    }
}

/// The spine, E's edge: the straight rim's for `t < 0` (along +x), the corner's for `t` in
/// [0, pi/2] (the angle about its axis).
fn spine(t: f64) -> [f64; 3] {
    if t < 0.0 {
        let zc = THICK - OUTER + ((OUTER - RIM) * (OUTER - RIM) - RIM * RIM).sqrt();
        return [AX[0] - t * RS, POCKET + RIM, zc];
    }
    let [x, y] = polar(RS, t);
    [x, y, centre_z(x, y)]
}

/// The distance from `p` to the spine near angle `th`: a scan, then golden sections.
fn spine_distance(p: [f64; 3], th: f64) -> f64 {
    let d2 = |t: f64| {
        let q = spine(t);
        fmath::powi(p[0] - q[0], 2) + fmath::powi(p[1] - q[1], 2) + fmath::powi(p[2] - q[2], 2)
    };
    let (span, n) = (0.4, 40);
    let h = 2.0 * span / f64::from(n);
    let mut best = (f64::INFINITY, th);
    for i in 0..=n {
        let t = th - span + h * f64::from(i);
        let d = d2(t);
        if d < best.0 {
            best = (d, t);
        }
    }
    let g = (5.0_f64.sqrt() - 1.0) / 2.0;
    let (mut a, mut b) = (best.1 - h, best.1 + h);
    let (mut c, mut d) = (b - g * (b - a), a + g * (b - a));
    let (mut fc, mut fd) = (d2(c), d2(d));
    for _ in 0..80 {
        if fc < fd {
            (b, d, fd) = (d, c, fc);
            c = b - g * (b - a);
            fc = d2(c);
        } else {
            (a, c, fc) = (c, d, fd);
            d = a + g * (b - a);
            fd = d2(d);
        }
    }
    fc.min(fd).sqrt()
}

/// The distance from the point at radius `r`, angle `th` and height `z` to E: to its edge, the
/// spine; to its face r = 24 level with the point (where that is below the top's offset); or to
/// the top's offset, over r >= 24.
fn distance_to_centres(r: f64, th: f64, z: f64) -> f64 {
    let [x, y] = polar(r, th);
    let mut d = spine_distance([x, y, z], th);
    if r < RS {
        let [qx, qy] = polar(RS, th);
        if z <= centre_z(qx, qy) {
            d = d.min(RS - r);
        }
    } else if y > POCKET {
        let (u, w) = (y - POCKET, z - (THICK - OUTER));
        let n = fmath::hypot(u, w);
        let qy = POCKET + (OUTER - RIM) * u / n;
        if qy > POCKET && fmath::hypot(x - AX[0], qy - AX[1]) >= RS {
            d = d.min((n - (OUTER - RIM)).abs());
        }
    } else {
        d = d.min((z - (THICK - RIM)).abs());
    }
    d
}

/// The margin a top point's distance to E must exceed the ball's radius by to be removed. Past
/// the ball's contact the top stands exactly the radius off E (the top's offset is E's face), so
/// rounding alone would decide it; inside the contact the distance grows as the square of the
/// way in, so the margin moves the contact by less than 1e-4 and the volume by less than 1e-10.
const TOP_MARGIN: f64 = 1e-9;

/// How much of the line at radius `r`, angle `th` the round removes: from the top down to where
/// the distance to E comes down to the ball's radius.
fn removed_length(r: f64, th: f64) -> f64 {
    let [x, y] = polar(r, th);
    let t = top_z(x, y);
    if distance_to_centres(r, th, t) <= RIM + TOP_MARGIN {
        return 0.0;
    }
    let (mut lo, mut hi) = (t - 3.0 * RIM, t);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if distance_to_centres(r, th, m) > RIM {
            hi = m;
        } else {
            lo = m;
        }
    }
    t - hi
}

/// Composite Gauss-Legendre, eight points on each of `n` panels.
fn gauss(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    const X: [f64; 4] = [
        0.183_434_642_495_649_8,
        0.525_532_409_916_329,
        0.796_666_477_413_626_7,
        0.960_289_856_497_536_3,
    ];
    const W: [f64; 4] = [
        0.362_683_783_378_362,
        0.313_706_645_877_887_3,
        0.222_381_034_453_374_5,
        0.101_228_536_290_376_3,
    ];
    let h = (b - a) / f64::from(n);
    let mut s = 0.0;
    for i in 0..n {
        let m = a + (f64::from(i) + 0.5) * h;
        for (x, w) in X.iter().zip(W) {
            s += w * (f(m + 0.5 * h * x) + f(m - 0.5 * h * x));
        }
    }
    s * 0.5 * h
}

/// The corner's section moment about its axis at angle `th`: the integral over r of r times
/// the removed length, r = 22 + u^2 near the wall (where the ball's section leaves it as a
/// square root), split where the top's seam y = 40 crosses and ended where the ball touches
/// the top (the top's point stops being removed).
fn corner_section_moment(th: f64, n: u32) -> f64 {
    let top_removed = |r: f64| {
        let [x, y] = polar(r, th);
        distance_to_centres(r, th, top_z(x, y)) > RIM + TOP_MARGIN
    };
    let (mut lo, mut hi) = (CORNER, RS + RIM);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if top_removed(m) {
            lo = m;
        } else {
            hi = m;
        }
    }
    let rm = lo;
    let f = |r: f64| removed_length(r, th) * r;
    let g = |u: f64| f(CORNER + u * u) * 2.0 * u;
    let rk = (POCKET - AX[1]) / fmath::cos(th);
    if CORNER < rk && rk < rm {
        gauss(g, 0.0, (rk - CORNER).sqrt(), n) + gauss(f, rk, rm, n)
    } else {
        gauss(g, 0.0, (rm - CORNER).sqrt(), n)
    }
}

/// The angle from the arc's end at which the ball leaves the outer round for the cap.
fn leaves_round() -> f64 {
    fmath::acos((POCKET - AX[1]) / RS)
}

/// The flat cap's section moment, in closed form: the spandrel r in [22, 24], z from
/// 18 + sqrt(4 - (r - 24)^2) to 20, its integral of r: 92 - 24 pi + 8/3.
fn spandrel_moment() -> f64 {
    let (a, b) = (CORNER, RS);
    RIM * (b * b - a * a) / 2.0 - (RS * PI * RIM * RIM / 4.0 - fmath::powi(RIM, 3) / 3.0)
}

/// One corner's removed volume: twice its half up to the diagonal, the ball on the outer round
/// up to [`leaves_round`], on the cap past it.
fn corner_volume() -> f64 {
    let ts = leaves_round();
    let rolled = gauss(|th| corner_section_moment(th, 2), 0.0, ts, 3);
    2.0 * (rolled + (PI / 4.0 - ts) * spandrel_moment())
}

#[test]
fn the_rim_oracle_meets_its_closed_forms() {
    // the straight section's area and moment against the quadrature of their integrands
    let area = gauss(
        |w| {
            let u = w * w;
            ((OUTER * OUTER - u * u).sqrt()
                - 60.0_f64.sqrt()
                - (4.0 - fmath::powi(u - 2.0, 2)).max(0.0).sqrt())
                * 2.0
                * w
        },
        0.0,
        2.5_f64.sqrt(),
        200,
    );
    assert!(
        (area - straight_area()).abs() < 1e-12,
        "{area} {}",
        straight_area()
    );
    // at the arc's end the corner's section is the straight one: its moment about the
    // corner's axis, 22 + u from it
    let moment = gauss(
        |w| {
            let u = w * w;
            let len = (OUTER * OUTER - u * u).sqrt()
                - 60.0_f64.sqrt()
                - (4.0 - fmath::powi(u - 2.0, 2)).max(0.0).sqrt();
            len * (CORNER + u) * 2.0 * w
        },
        0.0,
        2.5_f64.sqrt(),
        200,
    );
    let at_end = corner_section_moment(0.0, 2);
    assert!((at_end - moment).abs() < 1e-8, "{at_end} {moment}");
    // past the angle where the ball leaves the round, the spandrel's
    for th in [leaves_round(), 0.6, PI / 4.0] {
        let m = corner_section_moment(th, 2);
        assert!(
            (m - spandrel_moment()).abs() < 1e-8,
            "{th}: {m} {}",
            spandrel_moment()
        );
    }
    // the moment of the tip's section: its quadrature
    let tip = gauss(
        |w| {
            let u = w * w;
            (20.0 - 2.0 * u - 60.0_f64.sqrt() * (4.0 - fmath::powi(u - 2.0, 2)).max(0.0).sqrt())
                * 2.0
                * w
        },
        0.0,
        2.5_f64.sqrt(),
        200,
    );
    assert!(
        (tip - straight_moment()).abs() < 1e-12,
        "{tip} {}",
        straight_moment()
    );
}

/// The rim's edges in the order its tangent chain runs (as SolidCraft hands a chain over): round
/// the top, and, open, on round its tip at -y, back along the bottom and round the tip at +y.
/// Which round comes first at each Join follows the order, and both orders are run.
fn rim_edges(b: &Brep, open: bool) -> Vec<EdgeId> {
    let m = POCKET - CORNER + CORNER * core::f64::consts::FRAC_1_SQRT_2;
    let s = OUTER * core::f64::consts::FRAC_1_SQRT_2;
    let (top, bottom, mid) = (THICK, 0.0, THICK / 2.0);
    let points: Vec<[f64; 3]> = if open {
        // the straights along y run from the corner round's end at x = -18 to the tip at 40
        let x = (POCKET - (POCKET - CORNER)) / 2.0;
        vec![
            [x, POCKET, top],
            [-m, m, top],
            [-POCKET, 0.0, top],
            [-m, -m, top],
            [x, -POCKET, top],
            [POCKET + s, -POCKET, mid + s],
            [POCKET + s, -POCKET, mid - s],
            [x, -POCKET, bottom],
            [-m, -m, bottom],
            [-POCKET, 0.0, bottom],
            [-m, m, bottom],
            [x, POCKET, bottom],
            [POCKET + s, POCKET, mid - s],
            [POCKET + s, POCKET, mid + s],
        ]
    } else {
        vec![
            [0.0, POCKET, top],
            [m, m, top],
            [POCKET, 0.0, top],
            [m, -m, top],
            [0.0, -POCKET, top],
            [-m, -m, top],
            [-POCKET, 0.0, top],
            [-m, m, top],
        ]
    };
    points.iter().map(|&p| edge_at(b, p)).collect()
}

/// How far the rounds' fitted pieces may make the removed volume differ from the oracle's.
///
/// The round is exact (a cylinder, a torus, a procedural round by its definition) except where
/// its ball rolls on an outer round: from each end of a corner's arc to [`leaves_round`], two
/// pieces an arc, `pieces` in all, which are fitted. A fitted piece lies within its solver's
/// approximation tolerance `fit` of the round, and the volume between them is at most the
/// piece's area times `fit`. A piece's area is at most its section's arc times its spine's
/// length times the ratio of the round's farthest point from the corner's axis to its spine's
/// (26 / 24): the section turns from the wall's normal to the outer round's, a quarter turn and
/// at most asin(2.5 / 10) more (the contact 2.5 past the tangent line at the arc's end), on the
/// ball of radius 2; the spine runs `24 leaves_round()` round the axis and climbs from
/// z = 10 + sqrt 60 to 18.
fn fitted_bound(pieces: f64, fit: f64) -> f64 {
    let turn = PI / 2.0 + fmath::asin(RIM * OUTER / (OUTER - RIM) / OUTER);
    let climb =
        (THICK - RIM) - (THICK - OUTER + ((OUTER - RIM) * (OUTER - RIM) - RIM * RIM).sqrt());
    let spine = RS * leaves_round() + climb;
    pieces * RIM * turn * spine * (RS + RIM) / RS * fit
}

/// The solver's approximation tolerance for the rim's edges of `b`: `SetFilletParameters` fits
/// a round to 4 times how accurately its edge is known (`TOL_FACTOR`), which is at most the

/// The Joins where the rim's straight meets a corner's arc, at `z_wall` and `z_top` (the
/// ball's contacts on the wall and on the outer round): each a vertex on the wall's upright
/// seam and one on the outer round, the one ball both rounds share there
/// (`10 + sqrt 60`, `10 + sqrt 60 * 10 / 8` at the top; mirrored at the bottom).
fn join_points(open: bool) -> Vec<[f64; 3]> {
    let zw = THICK - OUTER + ((OUTER - RIM) * (OUTER - RIM) - RIM * RIM).sqrt();
    let zt = THICK - OUTER + 60.0_f64.sqrt() * OUTER / (OUTER - RIM);
    let out = POCKET + RIM * OUTER / (OUTER - RIM);
    let a = POCKET - CORNER;
    let levels: &[(f64, f64)] = if open {
        &[(zw, zt), (THICK - zw, THICK - zt)]
    } else {
        &[(zw, zt)]
    };
    let xs: &[f64] = if open { &[-1.0] } else { &[-1.0, 1.0] };
    let mut points = Vec::new();
    for &(w, t) in levels {
        for &sx in xs {
            for sy in [-1.0, 1.0] {
                points.push([sx * a, sy * POCKET, w]);
                points.push([sx * a, sy * out, t]);
                points.push([sx * POCKET, sy * a, w]);
                points.push([sx * out, sy * a, t]);
            }
        }
    }
    points
}

/// How far the pin lets a rim's fitted piece lie from its round here: 4 times the body's
/// tolerance (`rim_fit_tolerance`, `TOL_FACTOR`).
const FIT: f64 = 4.0e-5;

fn assert_rim_round(open: bool, removed: f64) {
    let v0 = pocket_volume(open);
    let b = rounded_pocket(open);
    let before = vol(&b);
    assert!(
        (before - v0).abs() < 1e-6 * v0,
        "open {open}: {before} {v0}"
    );
    // two fitted pieces at each corner arc: four arcs either way
    let bound = fitted_bound(8.0, FIT);
    for reversed in [false, true] {
        let case = format!("open {open}, reversed {reversed}");
        let mut rim = rim_edges(&b, open);
        if reversed {
            rim.reverse();
        }
        let made = round(&b, rim, RIM).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Import)).unwrap();
        assert!(report.list.is_empty(), "{case}: {:?}", report.list);
        assert_eq!(report.class, Class::Solid, "{case}");
        let taken = before - vol(&made);
        assert!(
            (taken - removed).abs() <= bound,
            "{case}: took {taken}, the round takes {removed} (within {bound} for its fitted pieces)"
        );
        // each Join ends both rounds on their one ball: its vertices at the ball's contacts
        for q in join_points(open) {
            let p = Point3::new(q[0], q[1], q[2]);
            let nearest = made
                .vertices()
                .map(|v| (v.point() - p).length())
                .fold(f64::INFINITY, f64::min);
            assert!(
                nearest <= FIT,
                "{case}: the Join's vertex {q:?} is {nearest} off"
            );
        }
    }
}

#[test]
fn a_rim_round_on_the_outer_round_rolls_onto_the_corner_round_s_cap_partway() {
    let straight = 2.0 * (POCKET - CORNER);
    assert_rim_round(
        false,
        4.0 * straight * straight_area() + 4.0 * corner_volume(),
    );
}

#[test]
fn a_rim_round_round_a_pocket_that_runs_out_takes_its_tips() {
    // the walls along y from the corner round's end to the tip, and the wall at -x between
    // its corner rounds, top and bottom; the corners top and bottom; each tip half a turn
    let along = POCKET + (POCKET - CORNER);
    let across = 2.0 * (POCKET - CORNER);
    let removed = 2.0 * ((2.0 * along + across) * straight_area() + 2.0 * corner_volume())
        + 2.0 * PI * straight_moment();
    assert_rim_round(true, removed);
}
