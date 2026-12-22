// Written for solidcorex. Apache-2.0.
//! Blends from solidcore's tests of the pin's repin-c16 range (row `PF6456`), as geometry
//! checks on closed forms: a knob with scalloped sides (#34094), a lens-shaped boss (#34094),
//! a tab flush with its plate's side (#33974), two-distance rounds of a ball's rim (#33476), a
//! round reaching a void ball between its stations (#34696), a chamfer cut off by an overhang
//! (#34792) and a varying round's end arc and rim (#34931).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4, PI, SQRT_2};

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeLaw, EdgeTurn, InsertError, Size, TurnChoice, blend_with,
    two_distance_conic,
};
use scx_bodyq::closest_to_point;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::bodies::made;

/// The share of a square a quarter circle leaves out.
const CORNER: f64 = 1.0 - FRAC_PI_4;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(q: [f64; 3]) -> Point3 {
    Point3::new(q[0], q[1], q[2])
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

/// `b` is one solid that checks clean.
fn sound(b: &Brep, what: &str) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got}, not {want}"
    );
}

fn up(o: [f64; 3]) -> Frame {
    Frame::new(p(o), Vec3::Z, Vec3::X).unwrap()
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    made::block(&up(o), size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    made::cylinder(&up(o), mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

fn ball(o: [f64; 3], r: f64) -> Brep {
    made::sphere(&up(o), mm(r), &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx)).unwrap().body
}

/// How far `q` lies from the curve of `e`: the nearest of its samples, refined.
fn off_edge(body: &Brep, e: EdgeId, q: Point3) -> f64 {
    let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
        return f64::INFINITY;
    };
    let d = |t: f64| (curve.point(t) - q).length();
    let h = interval.length() / 64.0;
    let best = (0..=64)
        .map(|i| interval.min() + h * f64::from(i))
        .min_by(|a, b| d(*a).total_cmp(&d(*b)))
        .unwrap();
    let (mut lo, mut hi) = (
        (best - h).max(interval.min()),
        (best + h).min(interval.max()),
    );
    for _ in 0..80 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if d(a) < d(b) { hi = b } else { lo = a }
    }
    d(0.5 * (lo + hi))
}

/// The one edge of `body` through `q`.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let hits: Vec<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| off_edge(body, e, p(q)) < 1e-3)
        .collect();
    assert_eq!(hits.len(), 1, "edges through {q:?}: {hits:?}");
    hits[0]
}

/// The edges of `body` that lie whole in the plane z = `z`.
fn level_edges(body: &Brep, z: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4).all(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 4.0;
                (curve.point(t).z - z).abs() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vertex_at(body: &Brep, q: [f64; 3]) -> bool {
    body.vertices().any(|v| (v.point() - p(q)).length() < 1e-4)
}

/// How far `q` lies from the surface of `body`.
fn off_body(body: &Brep, q: [f64; 3]) -> f64 {
    let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    closest_to_point(
        body,
        &faces,
        &[],
        p(q),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap()
    .distance
    .mm()
}

fn round_ask(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn chamfer_ask(edges: &[EdgeId], d: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

fn run(b: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Brep, InsertError> {
    with_cx(|cx| blend_with(b, asks, opts, cx)).map(|d| d.done.body)
}

fn blend(b: &Brep, asks: &[BlendAsk]) -> Result<Brep, InsertError> {
    run(b, asks, &BlendOptions::default())
}

/// A knob of radius 20 and height 15 with `count` scallops of radius 8 cut 13 deep about axes
/// on its rim, each scallop's floor arc rounded 5 (the first at `phase` from +y); its top rim;
/// and, for scallop `which`, the five edges round its outside: its two walls, the floor round's
/// two feet on the side and the floor's arc between them. `frame` turns (0, 20) to its axis.
struct Knob {
    body: Brep,
    rim: Vec<EdgeId>,
    walls: Vec<EdgeId>,
    frame: (f64, f64),
}

/// Where the knob's side (radius 20 about the origin) crosses the scallop (radius 8 about
/// (0, 20)): `y = (400 + 400 - 64) / 40`.
const WALL_Y: f64 = 18.4;

fn turned(frame: (f64, f64), [u, v, z]: [f64; 3]) -> [f64; 3] {
    let (sin, cos) = frame;
    [u * cos - v * sin, u * sin + v * cos, z]
}

fn knob(count: u32, phase: f64, which: u32) -> Knob {
    let step = 2.0 * PI / f64::from(count);
    let axis = |i: u32| {
        let a = f64::from(i) * step + phase;
        (fmath::sin(a), fmath::cos(a))
    };
    let mut body = cylinder([0.0; 3], 20.0, 15.0);
    for i in 0..count {
        let cut = cylinder(turned(axis(i), [0.0, 20.0, 2.0]), 8.0, 14.0);
        body = op(&body, &cut, BooleanOp::Subtract);
        let floor = edge_at(&body, turned(axis(i), [0.0, 12.0, 2.0]));
        body = blend(&body, &[round_ask(&[floor], 5.0)]).expect("a scallop's floor round");
    }
    let frame = axis(which);
    let wall_x = (400.0 - WALL_Y * WALL_Y).sqrt();
    // the floor round is the torus of tube 5 about the circle of radius 3 at z = 7: 5.5 from
    // the scallop's axis its foot on the side lies at y = (800 - 5.5^2) / 40
    let foot_y: f64 = (800.0 - 5.5 * 5.5) / 40.0;
    let foot_x = (400.0 - foot_y * foot_y).sqrt();
    let foot_z = 7.0 - (25.0_f64 - 2.5 * 2.5).sqrt();
    let walls = [
        [wall_x, WALL_Y, 9.25],
        [foot_x, foot_y, foot_z],
        [0.0, 20.0, 2.0],
        [-foot_x, foot_y, foot_z],
        [-wall_x, WALL_Y, 9.25],
    ]
    .map(|q| edge_at(&body, turned(frame, q)))
    .to_vec();
    Knob {
        rim: level_edges(&body, 15.0),
        body,
        walls,
        frame,
    }
}

/// The knob's rim rounded 3.5 and the scallop's outside edges `r`, asked together: the rim's
/// turns mitred, the walls' mitred first.
fn round_knob(k: &Knob, r: f64) -> Result<Brep, InsertError> {
    let turns = |edges: &[EdgeId], turn, group| {
        edges
            .iter()
            .map(|&e| EdgeTurn::new(e, turn, group))
            .collect::<Vec<_>>()
    };
    let mut edge_turns = turns(&k.rim, TurnChoice::Mitre, 0);
    edge_turns.extend(turns(&k.walls, TurnChoice::MitreFirst, 1));
    let opts = BlendOptions {
        turn: TurnChoice::MitreFirst,
        edge_turns,
        ..BlendOptions::default()
    };
    run(
        &k.body,
        &[round_ask(&k.rim, 3.5), round_ask(&k.walls, r)],
        &opts,
    )
}

/// The rim's rails on the top, the circles of radius 20 - 3.5 about the knob's axis and
/// 8 + 3.5 about the scallop's, cross at `y = (400 + 16.5^2 - 11.5^2) / 40`.
fn tips(k: &Knob) -> [[f64; 3]; 2] {
    let y = (400.0 + 16.5 * 16.5 - 11.5 * 11.5) / 40.0;
    let x = (16.5_f64 * 16.5 - y * y).sqrt();
    [x, -x].map(|x| turned(k.frame, [x, y, 15.0]))
}

/// The pin's `the_wall_edges_of_a_scalloped_knob_round_without_setbacks` (#34094). Five
/// scallops leave too little side between two of them for a setback corner where a wall meets
/// the rim, so each wall's round runs on up the rim's mitre to the tip where the rails cross on
/// the top. Up the wall the ball's centre lies on the two offset circles; above z = 11.5 on the
/// offsets of the rim's two tori (tube 3.5 about the circles of radius 16.5 and 11.5), of tube
/// `3.5 - r`, a height `s` over them; the round's middle is `r` from it along the bisector of
/// the two contact normals.
#[test]
fn the_wall_edges_of_a_scalloped_knob_round_up_the_rims_mitres() {
    let k = knob(5, 0.0, 3);
    let rim_only = run(
        &k.body,
        &[round_ask(&k.rim, 3.5)],
        &BlendOptions {
            turn: TurnChoice::Mitre,
            ..BlendOptions::default()
        },
    )
    .expect("the rim's round");
    for r in [1.0, 0.5, 0.25] {
        let what = format!("r {r}");
        let out = round_knob(&k, r).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&out, &what);
        assert!(vol(&out) < vol(&rim_only), "{what}");
        let tube = 3.5 - r;
        let middle = |sign: f64, s: f64, z: f64| {
            let q = (tube * tube - s * s).max(0.0).sqrt();
            let (outer, inner) = (16.5 + q, 11.5 - q);
            let y = (400.0 + outer * outer - inner * inner) / 40.0;
            let x = sign * (outer * outer - y * y).sqrt();
            let n = [
                q * x / outer - q * x / inner,
                q * y / outer + q * (20.0 - y) / inner,
                2.0 * s,
            ];
            let scale = r / (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            turned(
                k.frame,
                [x + n[0] * scale, y + n[1] * scale, z + n[2] * scale],
            )
        };
        for sign in [-1.0, 1.0] {
            for (s, z) in [
                (0.0, 9.25),
                (0.0, 11.5),
                (0.5 * tube, 11.5 + 0.5 * tube),
                (tube, 11.5 + tube),
            ] {
                let q = middle(sign, s, z);
                let off = off_body(&out, q);
                assert!(off <= 1e-4, "{what} at {q:?}: {off}");
            }
            // the scallop on +y was not picked: its crossing with the side is still sharp
            let sharp = [sign * (400.0 - WALL_Y * WALL_Y).sqrt(), WALL_Y, 9.25];
            assert!(off_body(&out, sharp) <= 1e-4, "{what}");
        }
        for q in tips(&k) {
            assert!(vertex_at(&out, q), "{what}: a tip at {q:?}");
        }
    }
}

/// The pin's `a_scalloped_knob_with_four_scallops_rounds_its_walls_too` (#34094): four
/// scallops, turned by half of one; the walls' rounds run up the rim's mitres to the tips.
#[test]
fn a_scalloped_knob_with_four_scallops_rounds_its_walls_too() {
    let k = knob(4, FRAC_PI_4, 1);
    let out = round_knob(&k, 1.0).unwrap_or_else(|e| panic!("{e:?}"));
    sound(&out, "four scallops");
    for q in tips(&k) {
        assert!(vertex_at(&out, q), "a tip at {q:?}");
    }
}

/// The pin's `a_lens_boss_keeps_its_setback_corners_and_its_refusal` (#34094): two cylinders
/// of radius 10 about (0, -6) and (0, 6), 15 high, crossed. The top's two arcs rounded 2 and
/// the two uprights at (+-8, 0) rounded 1 or 0.5 meet in setback corners, so nothing reaches
/// the point where the rails cross on the top, `x = sqrt((10 - 2)^2 - 36)`; at 4 and 2 the
/// corner has no room.
#[test]
fn a_lens_boss_keeps_its_setback_corners_and_its_refusal() {
    let lens = op(
        &cylinder([0.0, -6.0, 0.0], 10.0, 15.0),
        &cylinder([0.0, 6.0, 0.0], 10.0, 15.0),
        BooleanOp::Intersect,
    );
    let rim = level_edges(&lens, 15.0);
    let walls = [[8.0, 0.0, 7.5], [-8.0, 0.0, 7.5]].map(|q| edge_at(&lens, q));
    let round =
        |outer: f64, inner: f64| blend(&lens, &[round_ask(&rim, outer), round_ask(&walls, inner)]);
    let before = vol(&lens);
    // the lens's section: two circular segments of half angle acos(6 / 10)
    let half = fmath::acos(0.6);
    near(
        before,
        15.0 * 2.0 * (100.0 * half - 6.0 * 8.0),
        1e-9,
        "the lens",
    );
    for (outer, inner) in [(2.0, 1.0), (2.0, 0.5)] {
        let what = format!("{outer} / {inner}");
        let out = round(outer, inner).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&out, &what);
        assert!(vol(&out) < before, "{what}");
        let x = ((10.0 - outer) * (10.0 - outer) - 36.0_f64).sqrt();
        for x in [x, -x] {
            assert!(!vertex_at(&out, [x, 0.0, 15.0]), "{what} at {x}");
        }
    }
    let refused = round(4.0, 2.0);
    assert!(refused.is_err(), "4 / 2 built");
}

/// The pin's `a_blend_at_a_flush_tab_s_foot_builds_beside_a_rounded_boss_with_chamfered_feet`
/// (#33974, solidcore#3741): a plate 60 x 40 x 3, a tab x 20..30, y 32..40, 10 high, its back
/// flush with the plate's side, and a 10 mm boss whose uprights are rounded 4 and whose foot's
/// four flat runs are chamfered 1. Before: 7200 + 800, the boss 1000 less four corners of
/// `10 (16 - 4 pi)`, plus four feet of `2 / 2`: `8364 + 160 pi`. Along the tab's side, 8 long,
/// a chamfer `d` adds `4 d^2` and a round `8 r^2 (1 - pi / 4)`: one face, three edges and two
/// vertices more.
#[test]
fn a_blend_at_a_flush_tabs_foot_builds_beside_a_boss_with_chamfered_feet() {
    let plate = block([0.0, 0.0, -3.0], [60.0, 40.0, 3.0]);
    let tab = block([20.0, 32.0, 0.0], [10.0, 8.0, 10.0]);
    let boss = block([5.0, 5.0, 0.0], [10.0, 10.0, 10.0]);
    let b = op(&plate, &tab, BooleanOp::Union);
    let b = op(&b, &boss, BooleanOp::Union);
    let upright =
        [[5.0, 5.0], [15.0, 5.0], [5.0, 15.0], [15.0, 15.0]].map(|[x, y]| edge_at(&b, [x, y, 5.0]));
    let b = blend(&b, &[round_ask(&upright, 4.0)]).unwrap();
    let feet = [[10.0, 5.0], [10.0, 15.0], [5.0, 10.0], [15.0, 10.0]]
        .map(|[x, y]| edge_at(&b, [x, y, 0.0]));
    let b = blend(&b, &[chamfer_ask(&feet, 1.0)]).unwrap();
    let base = 8364.0 + 160.0 * PI;
    near(vol(&b), base, 1e-10, "before");
    let counts = |b: &Brep| [b.faces().count(), b.edges().count(), b.vertices().count()];
    let before = counts(&b);
    for (x, side, chamfer, d) in [
        (30.0, 1.0, true, 1.0),
        (30.0, 1.0, true, 4.0),
        (30.0, 1.0, false, 4.0),
        (20.0, -1.0, true, 4.0),
    ] {
        let what = format!("chamfer {chamfer} {d} at x = {x}");
        let e = [edge_at(&b, [x, 36.0, 0.0])];
        let (ask, added) = if chamfer {
            (chamfer_ask(&e, d), 4.0 * d * d)
        } else {
            (round_ask(&e, d), 8.0 * d * d * CORNER)
        };
        let out = blend(&b, &[ask]).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&out, &what);
        near(vol(&out), base + added, 1e-10, &what);
        let after = counts(&out);
        assert_eq!(
            after,
            [before[0] + 1, before[1] + 3, before[2] + 2],
            "{what}"
        );
        for y in [32.0, 40.0] {
            assert!(vertex_at(&out, [x + side * d, y, 0.0]), "{what} at y = {y}");
            assert!(vertex_at(&out, [x, y, d]), "{what} at y = {y}");
        }
    }
}

/// What a tangent conic takes off a ball of radius 5 at a rim, turned about z, by
/// `V = |closed integral of pi rho^2 dz|`: down the ball's meridian from the rim at the angle
/// `rim` to the foot `on_ball` away (a chord), along the conic to `foot` on the other face,
/// whose unit normal is `n2`, and `back` along that face to the rim. The conic is the rational
/// quadratic through the tangents' corner with middle weight `sqrt((1 + n1 . n2) / 2)`.
fn rim_conic_takes(rim: f64, on_ball: f64, foot: [f64; 2], n2: [f64; 2], back: f64) -> f64 {
    // the foot on the ball lies on the material's side of the rim: below it
    let at = rim - 2.0 * fmath::asin(on_ball / 10.0);
    let along = |a: f64| fmath::sin(a) - fmath::sin(a) * fmath::sin(a) * fmath::sin(a) / 3.0;
    let meridian = 125.0 * PI * (along(at) - along(rim));
    let f1 = [5.0 * fmath::cos(at), 5.0 * fmath::sin(at)];
    let dot = |a: [f64; 2], b: [f64; 2]| a[0] * b[0] + a[1] * b[1];
    let towards = |n: [f64; 2], d: [f64; 2]| if dot(n, d) < 0.0 { [-n[0], -n[1]] } else { n };
    let chord = [foot[0] - f1[0], foot[1] - f1[1]];
    let n1 = towards([-fmath::cos(at), -fmath::sin(at)], chord);
    let n2 = towards(n2, [-chord[0], -chord[1]]);
    let t1 = [-n1[1], n1[0]];
    let s = dot(chord, n2) / dot(t1, n2);
    let corner = [f1[0] + s * t1[0], f1[1] + s * t1[1]];
    let w = (0.5 * (1.0 + dot(n1, n2))).sqrt();
    let slice = |t: f64| {
        let (b0, b1, b2) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * w, t * t);
        let (d0, d1, d2) = (-2.0 * (1.0 - t), 2.0 * w * (1.0 - 2.0 * t), 2.0 * t);
        let (den, dden) = (b0 + b1 + b2, d0 + d1 + d2);
        let rho = (b0 * f1[0] + b1 * corner[0] + b2 * foot[0]) / den;
        let z = b0 * f1[1] + b1 * corner[1] + b2 * foot[1];
        let dz = d0 * f1[1] + d1 * corner[1] + d2 * foot[1];
        PI * rho * rho * (dz * den - z * dden) / (den * den)
    };
    // Simpson on 4000 pieces: under 1e-13 on this smooth integrand
    let h = 1.0 / 4000.0;
    let inner: f64 = (1..4000)
        .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * slice(h * f64::from(i)))
        .sum();
    let conic = h / 3.0 * (slice(0.0) + inner + slice(1.0));
    (meridian + conic + back).abs()
}

fn two_distances(b: &Brep, edges: &[EdgeId], d: [f64; 2]) -> Result<Brep, String> {
    let asks = two_distance_conic(
        b,
        edges,
        d.map(mm),
        false,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("{e:?}"))?;
    blend(b, &asks).map_err(|e| format!("{e:?}"))
}

/// The pin's `a_bored_balls_rim_takes_a_two_distance_round_to_its_closed_form` and
/// `a_bored_balls_rim_conic_round_keeps_the_distances_asked` (#33476): the ball of radius 5
/// with a bore of radius 2 through it (`28 sqrt 21 pi`), its upper rim rounded by the tangent
/// conic between a foot on the ball and one down the bore; and the rod the bore took out, capped
/// by the ball.
#[test]
fn a_bored_balls_rim_takes_a_two_distance_round_to_its_closed_form() {
    let root21 = 21.0_f64.sqrt();
    let rod = cylinder([0.0, 0.0, -6.0], 2.0, 12.0);
    let bored = op(&ball([0.0; 3], 5.0), &rod, BooleanOp::Subtract);
    let whole = 28.0 * root21 * PI;
    near(vol(&bored), whole, 1e-10, "the bored ball");
    let rim = [edge_at(&bored, [0.0, 2.0, root21])];
    for d in [[0.5, 0.5], [1.0, 1.0], [2.0, 1.0], [1.0, 2.0], [1.0, 3.0]] {
        let what = format!("{d:?}");
        let out = two_distances(&bored, &rim, d).unwrap_or_else(|e| panic!("{what}: {e}"));
        sound(&out, &what);
        let takes = rim_conic_takes(
            fmath::atan2(root21, 2.0),
            d[0],
            [2.0, root21 - d[1]],
            [1.0, 0.0],
            4.0 * PI * d[1],
        );
        near(vol(&out), whole - takes, 1e-8, &what);
    }
    let capped = op(&rod, &ball([0.0; 3], 5.0), BooleanOp::Intersect);
    let rim = [edge_at(&capped, [0.0, 2.0, root21])];
    let out = two_distances(&capped, &rim, [0.5, 0.5]).expect("the capped rod");
    sound(&out, "the capped rod");
}

/// The pin's `a_ball_segments_flat_rim_takes_a_two_distance_round_to_its_closed_form` (#33476):
/// the ball of radius 5 cut level at `top`, its flat rim rounded by the tangent conic between a
/// foot in along the flat face and one down the ball.
#[test]
fn a_ball_segments_flat_rim_takes_a_two_distance_round_to_its_closed_form() {
    for (top, d) in [
        (3.0, [0.5, 0.5]),
        (3.0, [1.0, 1.0]),
        (0.0, [0.5, 0.5]),
        (-2.0, [0.5, 0.5]),
    ] {
        let what = format!("cut at {top}, {d:?}");
        let above = block([-10.0, -10.0, top], [20.0, 20.0, 10.0]);
        let body = op(&ball([0.0; 3], 5.0), &above, BooleanOp::Subtract);
        let before = PI * (250.0 / 3.0 + 25.0 * top - top * top * top / 3.0);
        near(vol(&body), before, 1e-10, &what);
        let a = (25.0 - top * top).sqrt();
        let takes = rim_conic_takes(fmath::atan2(top, a), d[1], [a - d[0], top], [0.0, 1.0], 0.0);
        let out = two_distances(&body, &level_edges(&body, top), d)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        sound(&out, &what);
        near(vol(&out), before - takes, 1e-8, &what);
    }
}

/// The pin's `a_round_into_an_internal_void_sphere_is_refused_as_breaking_through` (#34696): a
/// 40 x 30 x 20 block, its uprights rounded 5, with a void ball of radius 1.9 whose centre is
/// 1.91 in from the front and the top. The top rim's round reaches the ball at the radius `r`
/// where the round's middle does: `(r - 1.91) sqrt 2 + 1.9 = r`, 1.934144. At 2 it breaks in
/// over 0.64 mm of a 30 mm edge; at 1.92 it builds and takes
/// `100 r^2 (1 - pi / 4) + 2 pi r^2 (5 (1 - pi / 4) - (5 / 6 - pi / 4) r)`.
#[test]
fn a_round_reaching_a_void_ball_is_refused_and_one_short_of_it_builds() {
    let b = block([0.0; 3], [40.0, 30.0, 20.0]);
    let uprights = [[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]]
        .map(|[x, y]| edge_at(&b, [x, y, 10.0]));
    let b = blend(&b, &[round_ask(&uprights, 5.0)]).unwrap();
    let b = op(&b, &ball([20.0, 1.91, 18.09], 1.9), BooleanOp::Subtract);
    let rim = level_edges(&b, 20.0);
    assert_eq!(rim.len(), 8);
    let limit = (1.91 * SQRT_2 - 1.9) / (SQRT_2 - 1.0);
    let e = blend(&b, &[round_ask(&rim, 2.0)]).expect_err("2 opens the void");
    let InsertError::BreaksThrough(t) = &e else {
        panic!("{e:?}")
    };
    if let Some(fit) = t.fit() {
        let fit = fit.mm();
        assert!(fit < limit && fit > limit - 0.05, "{fit} against {limit}");
    }
    let r = 1.92;
    let out = blend(&b, &[round_ask(&rim, r)]).unwrap();
    sound(&out, "1.92");
    let takes = r * r * (100.0 * CORNER + 2.0 * PI * (5.0 * CORNER - (5.0 / 6.0 - FRAC_PI_4) * r));
    let got = vol(&b) - vol(&out);
    assert!((got - takes).abs() < 1e-6, "{got}, not {takes}");
}

/// The pin's `a_chamfer_larger_than_a_plain_cube_is_still_refused` (#34792).
#[test]
fn a_chamfer_larger_than_a_plain_cube_is_refused() {
    let b = block([0.0; 3], [10.0; 3]);
    let e = [edge_at(&b, [5.0, 0.0, 0.0])];
    assert!(blend(&b, &[chamfer_ask(&e, 20.0)]).is_err());
}

/// A block x -30..60, y 0..30, z 0..20 with an overhang y -5..0 over x -30..40 above the plane
/// P, `z = x t - y`: for x in 0..40 the side shows a wedge between the bottom and P's foot.
fn overhung_block(t: f64) -> Brep {
    let unit = |v: Vec3| v * (1.0 / v.length());
    let x = unit(Vec3::new(1.0, 0.0, t));
    let z = unit(Vec3::new(-t, 1.0, 1.0));
    let y = z.cross(x);
    let corner = Point3::ORIGIN - x * 200.0 - y * 200.0 - z * 400.0;
    let below = made::block(
        &Frame::new(corner, z, x).unwrap(),
        [mm(400.0); 3],
        &Document::default(),
    )
    .unwrap()
    .body;
    let shelf = block([-30.0, -5.0, 0.0], [70.0, 5.0, 20.0]);
    let overhang = op(&shelf, &below, BooleanOp::Subtract);
    op(
        &block([-30.0, 0.0, 0.0], [90.0, 30.0, 20.0]),
        &overhang,
        BooleanOp::Union,
    )
}

/// The pin's `a_chamfer_beside_a_wedge_under_an_overhang_stops_on_the_overhangs_plane`
/// (#34792, solidcore#3466): the 1 mm chamfer of the bottom's edge with the side is cut off by
/// the overhang's plane carried on through the side. For x in 0..40 it takes the triangle of
/// legs `min(x t, 1)`, for x in 40..60 the whole of `1 / 2`.
#[test]
fn a_chamfer_beside_a_wedge_under_an_overhang_stops_on_the_overhangs_plane() {
    for (t, takes) in [
        (0.005, 0.005 * 0.005 * 64000.0 / 6.0 + 10.0),
        (0.05, 1.0 / 0.3 + 10.0 + 10.0),
    ] {
        let what = format!("t {t}");
        let b = overhung_block(t);
        sound(&b, &what);
        let e = [edge_at(&b, [30.0, 0.0, 0.0])];
        let out = blend(&b, &[chamfer_ask(&e, 1.0)]).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&out, &what);
        let got = vol(&b) - vol(&out);
        assert!((got - takes).abs() < 1e-7, "{what}: {got}, not {takes}");
    }
}

/// The pin's `a_round_square_to_its_edge_meets_its_end_face_in_its_radius` (#34931): a cube's
/// upright edge at (10, 10) rounded from `r` at the bottom to `s` at the top, each section
/// square to the edge a circle: the middle of the end arc on the bottom is `r` from
/// `(10 - r, 10 - r, 0)`. The volume taken is `(1 - pi / 4) 10 (r^2 + r s + s^2) / 3`.
#[test]
fn a_varying_round_meets_its_end_faces_in_circles_of_its_radius() {
    for (r, s) in [(1.0, 2.0), (2.0, 1.0)] {
        let what = format!("{r} to {s}");
        let b = block([0.0; 3], [10.0; 3]);
        let e = edge_at(&b, [10.0, 10.0, 5.0]);
        let from = b
            .edge(e)
            .unwrap()
            .ends()
            .into_iter()
            .find(|&v| b.vertex(v).unwrap().point().z.abs() < 1e-9)
            .unwrap();
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::CrossSection,
            &[mm(r), mm(s)],
            from,
        )
        .unwrap();
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::law(law),
            section: Section::Circle,
        };
        let out = blend(&b, &[ask]).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&out, &what);
        let takes = CORNER * 10.0 * (r * r + r * s + s * s) / 3.0;
        near(vol(&out), 1000.0 - takes, 1e-9, &what);
        for (r, z) in [(r, 0.0), (s, 10.0)] {
            let m = 10.0 - r + r * FRAC_1_SQRT_2;
            let off = out
                .edges()
                .map(|e| off_edge(&out, e.id(), p([m, m, z])))
                .fold(f64::INFINITY, f64::min);
            assert!(off < 1e-6, "{what} at z = {z}: {off}");
        }
    }
}

/// The pin's `a_variable_round_of_a_cylinder_rim_builds_either_way` (#34931): the top rim of a
/// cylinder of radius 20 rounded by a cubic law of 2 at its seam and up to 3 halfway round:
/// between the constant rounds of 2 and 4, which take `2 pi r^2 (20 (1 - pi / 4) -
/// (5 / 6 - pi / 4) r)`.
#[test]
fn a_varying_round_of_a_cylinders_rim_lies_between_its_least_and_greatest() {
    let b = cylinder([0.0; 3], 20.0, 60.0);
    let rim = level_edges(&b, 60.0);
    assert_eq!(rim.len(), 1);
    let from = b.edge(rim[0]).unwrap().ends()[0];
    let whole = 24000.0 * PI;
    let takes = |r: f64| 2.0 * PI * r * r * (20.0 * CORNER - (5.0 / 6.0 - FRAC_PI_4) * r);
    for r in [2.0, 4.0] {
        let out = blend(&b, &[round_ask(&rim, r)]).unwrap();
        near(vol(&out), whole - takes(r), 1e-9, "a constant round");
    }
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::CrossSection,
        3,
        &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
        &[2.0, 2.0, 4.0, 2.0, 2.0].map(mm),
        from,
    )
    .unwrap();
    let ask = BlendAsk {
        edges: rim,
        size: Size::law(law),
        section: Section::Circle,
    };
    let out = blend(&b, &[ask]).unwrap_or_else(|e| panic!("{e:?}"));
    sound(&out, "the varying round");
    let took = whole - vol(&out);
    assert!(
        takes(2.0) < took && took < takes(4.0),
        "{took} not between {} and {}",
        takes(2.0),
        takes(4.0)
    );
}
