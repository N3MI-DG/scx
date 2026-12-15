// Written for solidcorex. Apache-2.0.
//! PF4304: a coil swept about a tilted axis against the cylinders it meets or passes,
//! asked through `scx_bodyq::contact` as a Join preview asks it.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::Interiors;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment};
use scx_surface::Aim;
use scx_testkit::bodies::made::cylinder;

fn doc() -> Document {
    Document::default()
}

fn xy() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The rectangle from (12, 0) to (16, 4), SolidCraft's fixture profile.
fn rectangle() -> Region {
    let corners =
        [(12.0, 0.0), (16.0, 0.0), (16.0, 4.0), (12.0, 4.0)].map(|(x, y)| Point2::new(x, y));
    Region::new(
        (0..4)
            .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
            .collect(),
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

/// The coil of the rectangle about `axis` through the origin: 4 turns, pitch 8.
fn coil(axis: Vec3) -> Brep {
    sweep_helix(
        &rectangle(),
        &xy(),
        Point3::ORIGIN,
        axis,
        &Helix {
            pitch: 8.0,
            turns: 4.0,
            law: &[],
        },
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// A cylinder of radius 10 and height 5 standing on `(x, 0, 0)`.
fn post(x: f64) -> Brep {
    let at = Frame::new(
        Point3::new(x, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    cylinder(&at, Length::from_mm(10.0), Length::from_mm(5.0), &doc())
        .unwrap()
        .body
}

/// Whether `coil` and the post at `x` meet within `tol`, asked as a Join preview asks
/// it, with the work it spent; panics on a search that does not decide within `units`.
fn meets(coil: &Brep, x: f64, tol: f64, units: u64) -> (bool, Interiors, u64) {
    let mut budget = Budget::new(units);
    let c = scx_bodyq::contact(coil, &post(x), Aim::Against(tol), &mut budget, &Stop::new())
        .unwrap_or_else(|e| panic!("post at {x}, within {tol}: {e}"));
    let m = c
        .meets(tol)
        .unwrap_or_else(|| panic!("post at {x}: undecided {c:?}"));
    (m, c.interiors, budget.used())
}

/// PF4304: the coil about a tilted axis runs round the post at the origin 0.28 off it at
/// the least (its inner wall is 11.46 from the axis at the least, the post 11.18 at the
/// most). Before, the witness's certified inversions and the boxes of the turning walls
/// spent 20M units undecided; now it decides in a few hundred thousand.
#[test]
fn a_tilted_coil_round_a_post_is_apart_from_it() {
    let coil = coil(Vec3::new(1.0, 2.0, 3.0));
    for tol in [0.0, 1e-3, 1e-2] {
        let (m, interiors, _) = meets(&coil, 0.0, tol, 2_000_000);
        assert!(!m, "within {tol}");
        assert_eq!(interiors, Interiors::Disjoint);
    }
    assert!(!meets(&coil, 30.0, 0.0, 10_000).0);
}

/// About the post's own axis the coil's walls keep 12 to 16 from it and the post 10 at
/// the most: the band of distances closes the pair at once, where the boxes of a quarter
/// turn reach in to the axis.
#[test]
fn a_coil_round_a_coaxial_post_is_apart_from_it_at_once() {
    let coil = coil(Vec3::new(0.0, 0.0, 1.0));
    let (m, interiors, used) = meets(&coil, 0.0, 0.0, 20_000);
    assert!(!m);
    assert_eq!(interiors, Interiors::Disjoint);
    assert!(used < 5_000, "{used}");
}

/// About an axis across the post the coil's inner wall is a cylinder 0.82 outside the
/// post's farthest corner.
#[test]
fn a_coil_across_a_post_is_apart_from_it_at_once() {
    let (m, _, used) = meets(&coil(Vec3::new(0.0, 1.0, 0.0)), 0.0, 0.0, 20_000);
    assert!(!m);
    assert!(used < 2_000, "{used}");
}

/// The coil about x reaches 20 from the origin along x on its outer wall, where the post at
/// 30 stands: they touch, as the pin's mesh test says too.
#[test]
fn a_coil_touching_a_post_meets_it() {
    let (m, _, _) = meets(&coil(Vec3::new(1.0, 0.0, 0.0)), 30.0, 1e-3, 20_000);
    assert!(m);
}

/// The work the turned-post pairs may spend: about twice what they take (40k, 0.86M and
/// 66k units; on main, before the circles' exact boxes and the kept cell sides, 413k,
/// 1.1M and 82k).
const UNITS_Y: u64 = 100_000;
const UNITS_TILTED: u64 = 1_800_000;
const UNITS_TILTED_30: u64 = 150_000;

/// The post at `(x, 0, 0)` as SolidCraft hands it over (PF4304's records): radius 10, height
/// 5, its frame turned about z so its seam stands at 35 degrees, not on x.
fn turned_post(x: f64) -> Brep {
    let at = Frame::new(
        Point3::new(x, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.817_868_193_157_977_4, 0.575_405_612_260_173_8, 0.0),
    )
    .unwrap();
    cylinder(&at, Length::from_mm(10.0), Length::from_mm(5.0), &doc())
        .unwrap()
        .body
}

/// The Join preview's question as SolidCraft asks it: within `gap` (twice a ten-thousandth
/// of the larger body), aimed [`Aim::near`]; the answer and the work spent, panicking past
/// `units`.
fn preview(coil: &Brep, post: &Brep, gap: f64, units: u64) -> (bool, u64) {
    let mut budget = Budget::new(units);
    let c = scx_bodyq::contact(coil, post, Aim::near(gap), &mut budget, &Stop::new())
        .unwrap_or_else(|e| panic!("within {gap}: {e}"));
    let m = c.meets(gap).unwrap_or_else(|| panic!("undecided {c:?}"));
    (m, budget.used())
}

/// PF4304's slowest pairs, with the posts turned as SolidCraft makes them (on the posts
/// TC1 tested, square to the axes, the boxes of the caps' edges are exact; turned, their
/// interval form boxed a cap 13.9 about its axis and the coil about y took 413k units):
/// the coil about y is 0.82 off the post at the origin (its inner wall against the post's
/// far top corner), the tilted coil 0.28 off it and 3 off the post at 30, the coil about z
/// 1 off it; the coil about x reaches the post at 30.
#[test]
fn coils_round_turned_posts_decide_within_their_work() {
    let cases = [
        (
            Vec3::new(0.0, 1.0, 0.0),
            0.0,
            1.156_944_743_842_67e-2,
            UNITS_Y,
        ),
        (
            Vec3::new(1.0, 2.0, 3.0),
            0.0,
            1.358_446_704_095_084_1e-2,
            UNITS_TILTED,
        ),
        (
            Vec3::new(1.0, 2.0, 3.0),
            30.0,
            1.358_446_704_095_084_1e-2,
            UNITS_TILTED_30,
        ),
        (
            Vec3::new(0.0, 0.0, 1.0),
            0.0,
            1.131_804_033_333_682_5e-2,
            20_000,
        ),
    ];
    for (axis, x, gap, units) in cases {
        let (m, used) = preview(&coil(axis), &turned_post(x), gap, units);
        assert!(!m, "{axis:?} post at {x}: {used}");
    }
    let (m, _) = preview(
        &coil(Vec3::new(1.0, 0.0, 0.0)),
        &turned_post(30.0),
        7.944_739_005_734_034e-3,
        20_000,
    );
    assert!(m);
}
