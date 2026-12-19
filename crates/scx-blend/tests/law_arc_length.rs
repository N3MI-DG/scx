// Written for solidcorex. Apache-2.0.
//! A variable round's law runs evenly along its edge's arc length (the pin's #34847, row
//! `PF5833`): a law linear from one radius to another is linear in the distance along the
//! edge, whatever the edge curve's parameter.
//!
//! scx's lines and circles are parametrised in proportion to their length (a circle by its
//! angle), so on them the law read in the edge's parameter is the law along the arc length:
//! the pin's half-cylinder rim, its 120 degree rim of a cut cylinder (a rational arc in the
//! pin, whose parameter does not run with its angle) and its straight edge turned 45 degrees
//! all match the pin's answers here with no code change. A rational conic edge (the quarter
//! ellipse below) is where the two differ in scx too.
//!
//! The rails give a closed form for the law: the edges here are between a flat top and a
//! wall square to it, so every rolling ball's foot on the top is the edge's point moved in by
//! the ball's radius, square to the edge in the top's plane, and lies on the ball's circle of
//! contact (`(p - c) . c' + r r' = 0` holds there, `c` the centre `r` under the foot). The
//! round's rail on the top is therefore the edge's offset in that plane by the law's radius
//! at the foot's arc length.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{LawRound, Measure, Section};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1.0)
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The prism of the region `segs` from `z = 0` to `h`.
fn prism(segs: Vec<Segment>, h: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    with_cx(|cx| extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), cx))
        .unwrap()
        .body
}

/// The points of `curve` at nine evenly spaced parameters of `interval`, ends included.
fn samples(curve: &Curve, interval: Extent1d) -> Vec<Point3> {
    (0..=8)
        .map(|k| {
            curve.point(interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.0)
        })
        .collect()
}

/// The one edge of `body` whose middle `on` holds for.
fn edge_where(body: &Brep, on: impl Fn(Point3) -> bool) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            on(curve.point(0.5 * (interval.min() + interval.max())))
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "{found:?}");
    found[0]
}

fn vertex_at(body: &Brep, p: [f64; 3]) -> VertexId {
    body.vertices()
        .find(|v| {
            let q = v.point();
            (q.x - p[0]).abs() < 1e-6 && (q.y - p[1]).abs() < 1e-6 && (q.z - p[2]).abs() < 1e-6
        })
        .unwrap()
        .id()
}

/// `body` with `edge` rounded by the rolling ball's linear law from `radii[0]` at `from` to
/// `radii[1]` at the edge's other end (the pin's `fillet_variable_from`, degree 1, knots
/// `0 0 1 1`), checked as a solid and under the contract.
fn round(body: &Brep, edge: EdgeId, from: VertexId, radii: [f64; 2]) -> Brep {
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[mm(radii[0]), mm(radii[1])],
        from,
    )
    .unwrap();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::law(law),
        section: Section::Circle,
    };
    let out = with_cx(|cx| blend_with(body, &[ask], &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("{radii:?}: {e:?}"))
        .done
        .body;
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{radii:?}");
    with_cx(|cx| scx_check::contract(&out, cx, Contacts::Refused)).unwrap();
    out
}

/// The sample points of the edges of `body` on the plane `z = h` that are not lines and
/// that `keep` holds for at their middle.
fn top_points(body: &Brep, h: f64, keep: impl Fn(Point3) -> bool) -> Vec<Point3> {
    body.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } if !matches!(curve, Curve::Line(_)) => {
                let pts = samples(curve, *interval);
                (pts.iter().all(|q| (q.z - h).abs() < 1e-9) && keep(pts[4])).then_some(pts)
            }
            _ => None,
        })
        .flatten()
        .collect()
}

/// The pin's `a_variable_round_of_a_semicircular_rim_builds` (#34847; brep-bench's
/// `fillet/variable-radius-semicircular-rim`): the top rim of a half cylinder (radius 5 about
/// the z axis, 6 high, its flat side the plane x = 0) rounded by a rolling ball whose radius
/// runs linearly along the rim from 1 at (0, -5, 6) to 2 at (0, 5, 6), the other way, and
/// from 0.5 to 3. The volumes are the pin test's, the rolling ball's computed apart from
/// either kernel (its doc: the half cylinder's 75 pi less the corner left outside the balls'
/// union, Gauss-Legendre in the rim's angle), held to 1e-9 of the whole; each lies between
/// the constant rounds' of its least and largest radius, 75 pi less
/// pi (5 (1 - pi / 4) r^2 - (5 / 6 - pi / 4) r^3) (Pappus). The half cylinder is its own mirror
/// image in y = 0, which takes 1 to 2 from the rim's start to 2 to 1. (The pin built them once
/// it read the law along the rim's length and capped the trace's run-on past the rim's ends,
/// `VariableRadiusFs::cap_run_on`; scx's circle runs with its angle and its run-on past an open
/// end stops where the law falls to half its least value, so it builds them as it was.)
#[test]
fn a_variable_round_of_a_semicircular_rim_builds() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let half_cylinder = || {
        prism(
            vec![
                Segment::arc(p(0.0, 0.0), p(0.0, -5.0), p(0.0, 5.0), Sense::Forward),
                Segment::line(p(0.0, 5.0), p(0.0, -5.0)),
            ],
            6.0,
        )
    };
    let constant = |r: f64| {
        75.0 * PI - PI * (5.0 * (1.0 - PI / 4.0) * r * r - (5.0 / 6.0 - PI / 4.0) * r * r * r)
    };
    let mut volumes = Vec::new();
    for (radii, expected) in [
        ([1.0, 2.0], 228.334_125_350_053),
        ([2.0, 1.0], 228.334_125_350_053),
        ([0.5, 3.0], 224.941_128_206_371),
    ] {
        let b = half_cylinder();
        let e = edge_where(&b, |q| (q.x - 5.0).abs() < 1e-9 && (q.z - 6.0).abs() < 1e-9);
        let v = vol(&round(&b, e, vertex_at(&b, [0.0, -5.0, 6.0]), radii));
        let (least, most) = (radii[0].min(radii[1]), radii[0].max(radii[1]));
        assert!(constant(most) < v && v < constant(least), "{radii:?}: {v}");
        assert!(rel(v, expected) < 1e-9, "{radii:?}: {v} against {expected}");
        volumes.push(v);
    }
    assert!(rel(volumes[0], volumes[1]) < 1e-9, "{volumes:?}");
}

/// The pin's `a_variable_round_of_a_straight_edge_reads_the_same_turned_45_degrees`
/// (#34847): the top edge of a 10 x 10 x 10 prism rounded 1 to 2, the prism square to the
/// axes and turned 45 degrees about z, takes the same volume to 1e-9; both are the pin's
/// 995.009058307879 to 1e-12 (its probe at the pin, square and turned). A line's parameter
/// runs with its length, so here arc-length-even is parameter-even.
#[test]
fn a_variable_round_of_a_straight_edge_reads_the_same_turned_45_degrees() {
    let (c, s) = (
        core::f64::consts::FRAC_1_SQRT_2,
        core::f64::consts::FRAC_1_SQRT_2,
    );
    let cube = |turn: bool| {
        let at = |x: f64, y: f64| {
            if turn {
                Point2::new(c * x - s * y, s * x + c * y)
            } else {
                Point2::new(x, y)
            }
        };
        let q = [at(0.0, 0.0), at(10.0, 0.0), at(10.0, 10.0), at(0.0, 10.0)];
        let b = prism(
            (0..4)
                .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
                .collect(),
            10.0,
        );
        let m = at(5.0, 0.0);
        let e = edge_where(&b, |p| {
            (p.x - m.x).abs() < 1e-9 && (p.y - m.y).abs() < 1e-9 && (p.z - 10.0).abs() < 1e-9
        });
        vol(&round(
            &b,
            e,
            vertex_at(&b, [q[0].x, q[0].y, 10.0]),
            [1.0, 2.0],
        ))
    };
    let (square, turned) = (cube(false), cube(true));
    assert!(rel(square, turned) < 1e-9, "{square} vs {turned}");
    let pin = 995.009_058_307_879;
    assert!(rel(square, pin) < 1e-12, "{square} vs the pin's {pin}");
}

/// The kernel half of the pin's SolidCraft test
/// `a_variable_round_on_an_arc_saved_by_0_67_1_says_it_came_out_differently` (#34847): a
/// cylinder of radius 5 and height 6 cut by a box to the part with x >= 2.5, whose top rim
/// is then an arc of 120 degrees, rounded with a variable radius from 0.5 at (2.5, -4.33, 6)
/// to 0.8 at the other end. The pin made the arc a rational curve, whose parameter does not
/// run with its angle; it now reads the law along the arc's length and gives
/// 91.2083836369298 (its probe at the pin, on the part extruded from the arc and the chord:
/// the pin's cut leaves its rim split at the cylinder's seam), apart from the 91.38762101234768
/// SolidCraft 0.67.1 saved. The other way round, 0.8 to 0.5, is the same volume (the part is
/// its own mirror image in y = 0).
///
/// The closed form (module docs): the rail on the top is the arc moved in by the law, so at
/// the angle `phi` from the start it is at `5 - r` from the axis, `r = 0.5 + 0.3 phi / (2 pi / 3)`.
#[test]
fn a_variable_round_on_a_120_degree_arc_runs_with_its_angle() {
    let y = (25.0_f64 - 2.5 * 2.5).sqrt();
    let doc = Document::default();
    let cylinder = with_cx(|cx| scx_make::cylinder(&Frame::WORLD, mm(5.0), mm(6.0), cx))
        .unwrap()
        .body;
    let cut =
        with_cx(|cx| scx_make::block(&at(-6.0, -6.0, -1.0), [mm(8.5), mm(12.0), mm(8.0)], cx))
            .unwrap()
            .body;
    let part = boolean(
        &cylinder,
        &cut,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let rim = |b: &Brep| edge_where(b, |q| (q.x - 5.0).abs() < 1e-9 && (q.z - 6.0).abs() < 1e-9);
    let pin = 91.208_383_636_929_8;
    let saved = 91.387_621_012_347_68;
    for radii in [[0.5, 0.8], [0.8, 0.5]] {
        let start = if radii[0] < radii[1] { -y } else { y };
        let out = round(
            &part,
            rim(&part),
            vertex_at(&part, [2.5, start, 6.0]),
            radii,
        );
        let v = vol(&out);
        assert!(rel(v, pin) < 1e-9, "{radii:?}: {v} against the pin's {pin}");
        assert!((v - saved).abs() > 1e-6, "{radii:?}: {v}");
        // the rail on the top, at 5 - r(phi) from the axis
        let rail = top_points(&out, 6.0, |q| {
            let rho = fmath::hypot(q.x, q.y);
            rho > 4.1 && rho < 4.6
        });
        assert!(rail.len() >= 9, "{radii:?}: {}", rail.len());
        let worst = rail
            .iter()
            .map(|q| {
                let phi = fmath::atan2(q.y, q.x);
                let from_start = if start < 0.0 {
                    phi + PI / 3.0
                } else {
                    PI / 3.0 - phi
                };
                let r = radii[0] + (radii[1] - radii[0]) * from_start / (2.0 * PI / 3.0);
                ((5.0 - fmath::hypot(q.x, q.y)) - r).abs()
            })
            .fold(0.0_f64, f64::max);
        assert!(
            worst < 1e-9,
            "{radii:?}: the rail is {worst} off 5 - r(phi)"
        );
    }
}

/// The arc length of the ellipse `(8 cos t, 5 sin t)` from `t = 0` to `t` (64 pieces of
/// 8-point Gauss-Legendre: the speed is analytic, so this is exact to rounding).
fn ellipse_length(t: f64) -> f64 {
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
    let speed = |u: f64| fmath::hypot(8.0 * fmath::sin(u), 5.0 * fmath::cos(u));
    let n = 64;
    let h = t / f64::from(n);
    let mut sum = 0.0;
    for i in 0..n {
        let mid = h * (f64::from(i) + 0.5);
        for (x, w) in X.iter().zip(W) {
            sum += w * (speed(mid - 0.5 * h * x) + speed(mid + 0.5 * h * x));
        }
    }
    sum * 0.5 * h
}

/// The angle `t` of the point of the ellipse `(8 cos t, 5 sin t)` nearest `(x, y)` in its
/// first quadrant: a coarse scan, then Newton on `d/dt |e(t) - q|^2 / 2`.
fn ellipse_foot(x: f64, y: f64) -> f64 {
    let gap = |t: f64| fmath::hypot(8.0 * fmath::cos(t) - x, 5.0 * fmath::sin(t) - y);
    let mut t = (0..=1000)
        .map(|i| 0.5 * PI * f64::from(i) / 1000.0)
        .min_by(|a, b| gap(*a).total_cmp(&gap(*b)))
        .unwrap();
    for _ in 0..50 {
        let (c, s) = (fmath::cos(t), fmath::sin(t));
        let f = (8.0 * c - x) * (-8.0 * s) + (5.0 * s - y) * (5.0 * c);
        let df =
            64.0 * s * s + (8.0 * c - x) * (-8.0 * c) + 25.0 * c * c + (5.0 * s - y) * (-5.0 * s);
        t -= f / df;
    }
    t
}

/// A curved edge whose parameter does not run with its length: the prism 6 high over the
/// quarter of the ellipse of semi-axes 8 and 5 in the first quadrant (a rational quadratic,
/// middle weight 1 / sqrt 2), its top elliptic edge rounded 1 to 2 from (8, 0, 6) and 2 to 1.
/// The pin (#34847) reads the law along the edge's length: 183.549179620518 and
/// 183.698369662401 (its probe at the pin); read in the rational parameter, scx gives
/// 183.280232282597 and 183.982163630359. Its constant rounds agree with the pin's to 3e-8
/// (1: 186.35046, 2: 180.21636). The closed form (module docs): each point of the rail on the
/// top is `1 + s / L` from the ellipse, `s` its foot's arc length from (8, 0) and `L` the
/// quarter's (the law from 1 at the start), and `2 - s / L` the other way.
#[test]
#[ignore = "PF5833 slice 2: scx reads a law in a rational edge's own parameter, not its arc length"]
fn a_variable_round_of_a_quarter_ellipse_runs_with_its_length() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let quarter = || {
        prism(
            vec![
                Segment::conic(p(8.0, 0.0), p(8.0, 5.0), p(0.0, 5.0), w).unwrap(),
                Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
                Segment::line(p(0.0, 0.0), p(8.0, 0.0)),
            ],
            6.0,
        )
    };
    let whole = ellipse_length(0.5 * PI);
    for (radii, pin) in [
        ([1.0, 2.0], 183.549_179_620_518),
        ([2.0, 1.0], 183.698_369_662_401),
    ] {
        let b = quarter();
        let e = edge_where(&b, |q| (q.z - 6.0).abs() < 1e-9 && q.x > 0.1 && q.y > 0.1);
        let out = round(&b, e, vertex_at(&b, [8.0, 0.0, 6.0]), radii);
        let v = vol(&out);
        assert!(rel(v, pin) < 1e-9, "{radii:?}: {v} against the pin's {pin}");
        let rail = top_points(&out, 6.0, |q| {
            let t = ellipse_foot(q.x, q.y);
            let d = fmath::hypot(8.0 * fmath::cos(t) - q.x, 5.0 * fmath::sin(t) - q.y);
            q.x > 0.1 && q.y > 0.1 && d > 0.5 && d < 2.5
        });
        assert!(rail.len() >= 9, "{radii:?}: {}", rail.len());
        let worst = rail
            .iter()
            .map(|q| {
                let t = ellipse_foot(q.x, q.y);
                let d = fmath::hypot(8.0 * fmath::cos(t) - q.x, 5.0 * fmath::sin(t) - q.y);
                let r = radii[0] + (radii[1] - radii[0]) * ellipse_length(t) / whole;
                (d - r).abs()
            })
            .fold(0.0_f64, f64::max);
        assert!(worst < 1e-9, "{radii:?}: the rail is {worst} off 1 + s / L");
    }
}
