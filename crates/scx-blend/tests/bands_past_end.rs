// Written for solidcorex. Apache-2.0.
//! A rail inside another round's band past that round's edge's end (the pin's past-end band,
//! SolidCraft #18563: `inside_band_past_run_end`, `geometry_bands_clear_other_rails`).
//!
//! The part is #18563's: the block `[-30, 30] x [-20, 20] x [0, 25]` cut by the sphere of
//! radius 35.75 about `(0, 0, 12.5)`, which trims its four upright edges away, so the top
//! edge on `x = 30` ends on the sphere at `y = +-sqrt(rho^2 - 900)`, about 14.893, with
//! `rho^2 = 35.75^2 - 12.5^2`. A round of radius 2 on it runs on past those ends with its
//! rail on the top face, the line `x = 28`, to the sphere: its band there is the strip
//! `28 < x < 30`, past the edge's end. A drill of radius 0.1 through the part at
//! `(29, 15.6)`, inside that strip past the end, has its top rim rounded 0.05 with it: the
//! rim's rail lies in the band, so the pair is refused before the build (the pin: `NoRoom`),
//! and each round alone builds. At radius 1 the rails cross instead (the rail `x = 29` runs
//! through the drill) and the pair is crease-trimmed, where the pin refuses. So it is wherever
//! the rails cross or touch, through the drill or not (row `PF3120`). A drill at
//! `(27, 15.6)`, outside the strip, builds with it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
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
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The edge passing through `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let n = 4000;
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at = |i: u32| {
                    curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n))
                };
                let step = (1..=n)
                    .map(|i| (at(i) - at(i - 1)).length())
                    .fold(0.0, f64::max);
                (0..=n).any(|i| (at(i) - p).length() <= 0.51 * step + 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

/// #18563's part drilled through at `(x, y)` with radius `hole`.
fn drilled(x: f64, y: f64, hole: f64) -> Brep {
    let mut cx = PlainCx::new();
    let doc = Document::default();
    let block = scx_make::block(
        &frame([-30.0, -20.0, 0.0]),
        [60.0, 40.0, 25.0].map(mm),
        &mut cx.cx(&doc),
    )
    .unwrap()
    .body;
    let ball = scx_make::sphere(&frame([0.0, 0.0, 12.5]), mm(35.75), &mut cx.cx(&doc))
        .unwrap()
        .body;
    let part = op(&block, &ball, BooleanOp::Intersect);
    let drill = scx_make::cylinder(&frame([x, y, -1.0]), mm(hole), mm(30.0), &mut cx.cx(&doc))
        .unwrap()
        .body;
    op(&part, &drill, BooleanOp::Subtract)
}

fn round(edges: &[EdgeId], sizes: &[f64], body: &Brep) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = edges
        .iter()
        .zip(sizes)
        .map(|(&e, &r)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    with_cx(|cx| blend(body, &asks, cx)).map(|b| b.done.body)
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// The drill's rim inside the `x = 30` edge's round's band past its end is refused with it
/// at radius 2 by the band test, as the pin refuses (`NoRoom`); each alone builds.
#[test]
fn a_rim_inside_a_rounds_band_past_its_edges_end_is_refused_with_it() {
    let part = drilled(29.0, 15.6, 0.1);
    let edge = edge_at(&part, [30.0, -10.0, 25.0]);
    let rim = edge_at(&part, [29.0, 15.7, 25.0]);
    let err = round(&[edge, rim], &[2.0, 0.05], &part).expect_err("round 2 with the rim is built");
    assert!(matches!(err, InsertError::BandsCross { .. }), "{err:?}");
    let alone = round(&[edge], &[2.0], &part).unwrap();
    assert_eq!(class(&alone), Class::Solid);
    let alone = round(&[rim], &[0.05], &part).unwrap();
    assert_eq!(class(&alone), Class::Solid);
}

/// At radius 1 the round's rail, the line `x = 29`, runs through the drill and crosses the
/// rim's rail (the circle of radius 0.15) on the top face: the pair is crease-trimmed, each
/// round taking off what it takes alone and what both take once (the body is the two single
/// rounds' intersection, as at a mitre, PF2689), where the pin refuses (`NoRoom`). Full clean,
/// in either order, at the volume built with no kernel figure: the part and the round alone
/// from the pin's closed form of #18563 (`mitred_sphere_block_volume`) less the drill, the
/// rim alone by Pappus, and the volume both take off (the rim's spandrel above the round's
/// cylinder `z = 24 + sqrt(1 - (x - 29)^2)`, `4.400877e-5`) by quadrature:
/// `59819.533745902`. Main refused it only because a far cylinder's `to_nurbs` read its
/// box's rounding past the turn as outside its domain (PF3011).
#[test]
fn a_rim_whose_rail_crosses_a_rounds_rail_past_its_edges_end_is_crease_trimmed() {
    let part = drilled(29.0, 15.6, 0.1);
    let edge = edge_at(&part, [30.0, -10.0, 25.0]);
    let rim = edge_at(&part, [29.0, 15.7, 25.0]);
    let truth = 59_819.533_745_902;
    for (edges, sizes) in [([edge, rim], [1.0, 0.05]), ([rim, edge], [0.05, 1.0])] {
        let got = round(&edges, &sizes, &part).unwrap();
        let full = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
        assert!(full.is_clean(), "{full:?}");
        assert_eq!(full.class, Class::Solid);
        assert!((vol(&got) - truth).abs() <= 1e-11 * truth, "{}", vol(&got));
    }
    let alone = round(&[edge], &[1.0], &part).unwrap();
    assert_eq!(class(&alone), Class::Solid);
}

/// A drill outside the band (at `x = 27`, the rail at 28) builds with the round, at the pin's
/// volume (59798.571959666646, to 1e-9).
#[test]
fn a_rim_outside_a_rounds_band_past_its_edges_end_builds_with_it() {
    let part = drilled(27.0, 15.6, 0.1);
    let edge = edge_at(&part, [30.0, -10.0, 25.0]);
    let rim = edge_at(&part, [27.0, 15.7, 25.0]);
    let got = round(&[edge, rim], &[2.0, 0.05], &part).unwrap();
    assert_eq!(class(&got), Class::Solid);
    let pin = 59_798.571_959_666_646;
    assert!((vol(&got) - pin).abs() <= 1e-9 * pin, "{}", vol(&got));
}

/// The two rounds' volume with no kernel figure, for a drill of radius 0.1 at `(x, y)` and the
/// round `r` on the `x = 30` edge, its rim rounded 0.05 (row `PF3120`): each round takes off
/// what it takes alone and what both take once (the two single rounds' intersection, ruling
/// `PF2689`). The part with the round, `mitred_sphere_block_volume`, less the drill where the
/// round has not taken it already (the drill's column, `25 pi 0.1^2`, less the part of it
/// above the round's cylinder `z = 25 - r + sqrt(r^2 - (x - 30 + r)^2)`), less the rim's
/// spandrel turned about the drill (Pappus: its area `s^2 (1 - pi / 4)` at
/// `0.1 + s (10 - 3 pi) / (3 (4 - pi))` from the axis, `s = 0.05`), plus what of the spandrel
/// lies above the round's cylinder too. The two last by the midpoint rule over the drill's
/// disc and the rim's annulus in polar steps, fine enough that their error is far below the
/// tolerance asked of the body's volume.
fn both_rounds_volume(x: f64, r: f64) -> f64 {
    use core::f64::consts::PI;
    let (hole, s) = (0.1, 0.05);
    // the round's cylinder over the top face, 25 where the round takes nothing
    let round = |px: f64| {
        let d = px - (30.0 - r);
        if d <= 0.0 {
            25.0
        } else {
            25.0 - r + (r * r - d * d).max(0.0).sqrt()
        }
    };
    // the rim's torus over the annulus `hole..hole + s` about the drill's axis
    let rim = |rho: f64| {
        25.0 - s
            + (s * s - (hole + s - rho) * (hole + s - rho))
                .max(0.0)
                .sqrt()
    };
    let polar = |lo: f64, hi: f64, depth: &dyn Fn(f64, f64) -> f64| {
        let (nr, nt) = (300_u32, 3000_u32);
        let mut sum = 0.0;
        for i in 0..nr {
            let rho = lo + (hi - lo) * (f64::from(i) + 0.5) / f64::from(nr);
            for j in 0..nt {
                let t = 2.0 * PI * (f64::from(j) + 0.5) / f64::from(nt);
                sum += depth(rho, x + rho * scx_num::fmath::cos(t)) * rho;
            }
        }
        sum * (hi - lo) / f64::from(nr) * 2.0 * PI / f64::from(nt)
    };
    let drill_taken = polar(0.0, hole, &|_, px| 25.0 - round(px));
    let both = polar(hole, hole + s, &|rho, px| {
        (25.0 - rim(rho).max(round(px))).max(0.0)
    });
    let spandrel =
        2.0 * PI * (hole + s * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI))) * s * s * (1.0 - PI / 4.0);
    crate::pin_move_pm1_3cbd::mitred_sphere_block_volume(r, [true, false, false, false])
        - (25.0 * PI * hole * hole - drill_taken)
        - spandrel
        + both
}

/// Row `PF3120`: the pair is built where the round's rail crosses the rim's rail, whether or
/// not it runs through the drill. Main refused it (`BandsCross`) where the rail missed the
/// drill, as at `r 0.9` with the drill at `x = 29` and at `r 1` with it at `x = 28.9` (the rail
/// tangent to the drill), and built it where the rail ran through the drill (`r 1` at 29,
/// `r 1.1` at 28.9: the rail leaves the top face there and the crease trim takes the pair).
/// The pin refuses every such pair (`NoRoom`); its rounds alone build. Both sides of each flip
/// in either order and at two drill places along `y`: Full clean, at the volume of
/// [`both_rounds_volume`], which the two single rounds' Boolean intersection gives too (to
/// `2e-11` on main's own builds).
#[test]
fn a_rim_whose_rail_crosses_a_rounds_rail_builds_whether_or_not_the_rail_runs_through_the_drill() {
    for (x, r) in [(29.0, 0.9), (29.0, 1.0), (28.9, 1.0), (28.9, 1.1)] {
        let truth = both_rounds_volume(x, r);
        for y in [15.6, 15.3] {
            let part = drilled(x, y, 0.1);
            let edge = edge_at(&part, [30.0, -10.0, 25.0]);
            let rim = edge_at(&part, [x, y + 0.1, 25.0]);
            for (edges, sizes) in [([edge, rim], [r, 0.05]), ([rim, edge], [0.05, r])] {
                let got = round(&edges, &sizes, &part)
                    .unwrap_or_else(|e| panic!("({x}, {y}) r {r} {edges:?}: {e:?}"));
                let full = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
                assert!(full.is_clean(), "({x}, {y}) r {r}: {full:?}");
                assert_eq!(full.class, Class::Solid);
                let v = vol(&got);
                assert!(
                    (v - truth).abs() <= 1e-11 * truth,
                    "({x}, {y}) r {r}: {v} against {truth}"
                );
            }
        }
    }
}

/// Row `PF3120`: at `r 0.85` with the drill at `x = 29` the round's rail, `x = 29.15`, touches
/// the rim's rail (the circle of radius 0.15) at one point and the two regions only touch
/// there: the pair is built at the sum of what each takes alone (main refused it
/// `BandsCross`), Full clean, at [`both_rounds_volume`] (nothing taken twice).
#[test]
fn a_rim_whose_rail_touches_a_rounds_rail_builds_both_rounds() {
    let truth = both_rounds_volume(29.0, 0.85);
    let part = drilled(29.0, 15.6, 0.1);
    let edge = edge_at(&part, [30.0, -10.0, 25.0]);
    let rim = edge_at(&part, [29.0, 15.7, 25.0]);
    for (edges, sizes) in [([edge, rim], [0.85, 0.05]), ([rim, edge], [0.05, 0.85])] {
        let got = round(&edges, &sizes, &part).unwrap();
        let full = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
        assert!(full.is_clean(), "{full:?}");
        let v = vol(&got);
        assert!((v - truth).abs() <= 1e-11 * truth, "{v} against {truth}");
    }
}

/// Row `PF3120`: at `r 1.1` with the drill at `x = 29` the round's rail, `x = 28.9`, is tangent
/// to the drill on the round's side, and the round alone refuses (`Consumed`). Rim first, the
/// pair is built at [`both_rounds_volume`], Full clean. Edge first the crease trim refuses its
/// end cap and the insert refuses the crossing (`BandsCross`) as before: the order dependence
/// of row `PF3121`, not asserted here.
#[test]
fn a_rim_first_with_a_round_tangent_to_its_drill_builds_at_both_rounds_volume() {
    let truth = both_rounds_volume(29.0, 1.1);
    let part = drilled(29.0, 15.6, 0.1);
    let edge = edge_at(&part, [30.0, -10.0, 25.0]);
    let rim = edge_at(&part, [29.0, 15.7, 25.0]);
    let got = round(&[rim, edge], &[0.05, 1.1], &part).unwrap();
    let full = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
    assert!(full.is_clean(), "{full:?}");
    let v = vol(&got);
    assert!((v - truth).abs() <= 1e-11 * truth, "{v} against {truth}");
}

/// Row `PF3120`: a crossing near a free end of only one of the two edges. The drill at
/// `(29, 14.5)` lies inside the `x = 30` edge's run (it ends at `y` about 14.893), so the feet
/// of the rails' crossings (`y` 14.35 and 14.65 on the rail `x = 29.1` of `r 0.9`) are on the
/// edge, within the crossing's distance of its free end: near it, not past it (the pin's
/// `near_free_end`, #19967). The rim is closed and has no end, so the crossing is neither
/// past nor near free ends of both edges (`crossing_in_turns`'s case) and the pair is
/// crease-trimmed: Full clean in either order, at [`both_rounds_volume`] (the drill and the
/// rim lie where the round is a plain cylinder, so the figure does not depend on `y`).
#[test]
fn a_rim_whose_rail_crosses_a_rounds_rail_near_its_edges_free_end_builds_both_rounds() {
    let truth = both_rounds_volume(29.0, 0.9);
    let part = drilled(29.0, 14.5, 0.1);
    let edge = edge_at(&part, [30.0, -10.0, 25.0]);
    let rim = edge_at(&part, [29.0, 14.6, 25.0]);
    for (edges, sizes) in [([edge, rim], [0.9, 0.05]), ([rim, edge], [0.05, 0.9])] {
        let got = round(&edges, &sizes, &part).unwrap_or_else(|e| panic!("{edges:?}: {e:?}"));
        let full = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
        assert!(full.is_clean(), "{full:?}");
        assert_eq!(full.class, Class::Solid);
        let v = vol(&got);
        assert!((v - truth).abs() <= 1e-11 * truth, "{v} against {truth}");
    }
}
