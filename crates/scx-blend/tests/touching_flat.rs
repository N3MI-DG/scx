// Written for solidcorex. Apache-2.0.
//! Row `PF6586` (SolidCraft #26813's body): a flat that just touches a cone's top rim, or passes
//! a little inside or outside it, rounded along its outline and the rim.
//!
//! The cone has radius 100 at z 0 and 50 at z 100; the upright flat y = 50 touches the top
//! rim at (0, 50, 100) only, where the flat's outline (a hyperbola on y = 50) and the rim leave
//! along one line. The two rounds run into each other and are each cut where they meet, in a
//! sharp line, through the touch (decision D97). The pin rolls one ball over the touch and
//! refuses both sides of it: docs/12 `pin-round-at-a-cone-rim-s-touch-rolled`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    made::block(&frame, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx)).unwrap().body
}

/// The edge whose curve passes nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=256)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 256.0)) - at).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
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

/// The tangent chain through the flat's outline at z 50 (where the cone's radius is 75),
/// within half a degree, as SolidCraft picks it: both halves of the outline and the rim (the
/// pin's Boolean splits the rim at the touching point; scx's leaves it one closed edge
/// through it, which the chain takes whole, row PF2209).
fn chain(body: &Brep) -> Vec<EdgeId> {
    let pick = edge_at(body, [3125.0_f64.sqrt(), 50.0, 50.0]);
    let chain = scx_bodyq::tangent_edge_chain(
        body,
        &[pick],
        &[],
        scx_bodyq::ChainAngles::one(0.5_f64.to_radians()),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(chain.undecided.is_empty(), "{:?}", chain.undecided);
    assert!(chain.edges.contains(&edge_at(body, [-50.0, 0.0, 100.0])));
    chain.edges
}

/// SolidCraft #26813's body: the cone cut by the upright flat y = 50, which touches the top
/// rim at (0, 50, 100) only.
fn cone_with_a_flat_touching_its_rim() -> Brep {
    let cone = made::cone(
        &Frame::WORLD,
        [mm(100.0), mm(50.0)],
        mm(100.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let beyond = block([-150.0, 50.0, -10.0], [300.0, 200.0, 120.0]);
    op(&cone, &beyond, BooleanOp::Subtract)
}

/// The body before: the frustum, pi h (R^2 + R r + r^2) / 3, less the segment beyond y = 50,
/// the pin's 1 602 067.7916.
const BEFORE: f64 = 1_602_067.791_6;

/// The volumes of the chain rounded at whole radii 1 to 20 (index r - 1): the body less what
/// each round takes off made alone, integrated between the two rounds' surfaces by Gauss's rule
/// over height and width. Radii 1 to 11 and 14 are also solidcore's own Booleans' on the two
/// rounds made apart, to 1e-6 mm^3.
const ROUNDED: [f64; 20] = [
    1_602_038.865_470,
    1_601_952.087_246,
    1_601_807.310_106,
    1_601_604.300_182,
    1_601_342.766_550,
    1_601_022.369_700,
    1_600_642.724_462,
    1_600_203.400_572,
    1_599_703.921_927,
    1_599_143.765_014,
    1_598_522.356_686,
    1_597_839.071_402,
    1_597_093.227_974,
    1_596_284.085_815,
    1_595_410.840_686,
    1_594_472.619_912,
    1_593_468.477_004,
    1_592_397.385_658,
    1_591_258.233_036,
    1_590_049.812_246,
];

fn round(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<scx_blend::Blended, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx))
}

/// `body` with its rim and outline rounded `r`: a solid with nothing wrong, no ball rolled over
/// the touch (no cylinder, no sphere), every asked edge with a face of its own, and of the
/// volume `expected`, to 1e-3 mm^3 (the outline's round is a net within 5e-6 mm of the true one,
/// over less than 200 mm by 10 mm).
fn rounds_to(body: &Brep, edges: &[EdgeId], r: f64, expected: f64, what: &str) {
    let made = round(body, edges.to_vec(), r).unwrap_or_else(|e| panic!("{what}: {e} {e:?}"));
    let out = &made.done.body;
    let v = vol(out);
    assert!(
        (v - expected).abs() < 1e-3 * r.max(1.0),
        "{what}: {v} against {expected}"
    );
    let report = with_cx(|cx| scx_check::check(out, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    assert_eq!(report.class, Class::Solid, "{what}");
    let rolled = |s: &Surface| matches!(s, Surface::Cylinder(_) | Surface::Sphere(_));
    assert!(!out.faces().any(|f| rolled(f.surface())), "{what}");
    for e in edges {
        assert!(made.made.iter().any(|m| m.edge() == *e), "{what}: {e:?}");
    }
}

fn rounds_as_derived(r: usize) {
    let body = cone_with_a_flat_touching_its_rim();
    assert!((vol(&body) - BEFORE).abs() < 1e-3, "{}", vol(&body));
    let edges = chain(&body);
    rounds_to(&body, &edges, r as f64, ROUNDED[r - 1], &format!("r {r}"));
}

/// The edges of the cone with the top and with the flat y = `d`.
fn rim_and_outline(body: &Brep, d: f64) -> Vec<EdgeId> {
    let on = |f: scx_brep::FaceId| {
        let Surface::Plane(p) = body.face(f).unwrap().surface() else {
            return false;
        };
        let (o, n) = (p.frame().origin(), Vec3::from(p.frame().z()));
        (n.z.abs() > 0.5 && (o.z - 100.0).abs() < 1e-9)
            || (n.y.abs() > 0.5 && (o.y - d).abs() < 1e-9)
    };
    let cone = |f: scx_brep::FaceId| matches!(body.face(f).unwrap().surface(), Surface::Cone(_));
    body.edges()
        .filter(|e| e.fins().any(|f| on(f.face)) && e.fins().any(|f| cone(f.face)))
        .map(scx_brep::Edge::id)
        .collect()
}

fn cone_cut_at(d: f64) -> Brep {
    let cone = made::cone(
        &Frame::WORLD,
        [mm(100.0), mm(50.0)],
        mm(100.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let beyond = block([-150.0, d, -10.0], [300.0, 200.0, 120.0]);
    op(&cone, &beyond, BooleanOp::Subtract)
}

/// Half a millimetre either side of the touch: inside it the flat cuts a 14 mm edge off the top,
/// not asked, which the rounds use up; outside it the outline turns 1 mm below the rim. The
/// volumes, a size each, are the integral's and solidcore's Booleans' on the two rounds apart.
#[test]
fn a_flat_beside_a_cone_s_rim_rounds_with_it_on_both_sides_of_the_touch() {
    for (d, expected) in [
        (49.5, 1_595_947.324_257),
        (50.0, 1_601_342.766_550),
        (50.5, 1_606_677.580_648),
    ] {
        let body = cone_cut_at(d);
        let edges = rim_and_outline(&body, d);
        rounds_to(&body, &edges, 5.0, expected, &format!("d {d}"));
    }
}

/// Another feature across the outline's round, away from where it meets the rim's: a slot 4 wide
/// down the whole flat and cone at x 60 to 64. The rounds' own contact with the cone hides no
/// crossing of the slot's walls: the body rounded with the slot in it is the rounded body slotted.
#[test]
fn a_slot_across_the_outline_s_round_is_cut_by_it() {
    let slot = block([60.0, 0.0, -10.0], [4.0, 100.0, 120.0]);
    let whole = cone_with_a_flat_touching_its_rim();
    let edges = rim_and_outline(&whole, 50.0);
    let rounded = round(&whole, edges, 5.0).unwrap().done.body;
    let expected = vol(&op(&rounded, &slot, BooleanOp::Subtract));
    let body = op(&whole, &slot, BooleanOp::Subtract);
    let edges = rim_and_outline(&body, 50.0);
    assert!(edges.len() > 3, "{edges:?}");
    rounds_to(&body, &edges, 5.0, expected, "slotted");
}

/// Where a flat just touches a cone's top rim, at round 1 to 7.
#[test]
fn a_flat_touching_a_cone_s_rim_rounds_with_it_at_small_radii() {
    for r in 1..=7 {
        rounds_as_derived(r);
    }
}

/// As the small radii, radii 8 to 14.
#[test]
fn a_flat_touching_a_cone_s_rim_rounds_with_it_at_middle_radii() {
    for r in 8..=14 {
        rounds_as_derived(r);
    }
}

/// As the small radii, radii 15 to 20.
#[test]
fn a_flat_touching_a_cone_s_rim_rounds_with_it_at_large_radii() {
    for r in 15..=20 {
        rounds_as_derived(r);
    }
}

/// Nothing stands in for an edge between the flat and the top, so nothing is cut there: a block
/// beside the body (x from 92, clear of the flat and the top by 0.1) and a bar from it towards the
/// touching point, in the corner between the two planes, stay as they are, and the rounds take
/// off what they take without them. The pin, whose cut runs along that corner, refuses this
/// (`CornerUnsupported`).
#[test]
fn a_bar_in_the_corner_of_the_flat_and_the_top_stays() {
    let plain = cone_with_a_flat_touching_its_rim();
    let taken = vol(&plain) - ROUNDED[4];
    let body = op(
        &plain,
        &block([92.0, 0.0, 0.0], [48.0, 49.9, 99.9]),
        BooleanOp::Union,
    );
    let body = op(
        &body,
        &block([89.0, 49.0, 99.0], [6.0, 0.8, 0.8]),
        BooleanOp::Union,
    );
    let edges = rim_and_outline(&body, 50.0);
    rounds_to(&body, &edges, 5.0, vol(&body) - taken, "bar");
}
