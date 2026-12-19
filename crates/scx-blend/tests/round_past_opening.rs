// Written for solidcorex. Apache-2.0.
//! A concave round whose end lies on the wall of a pocket cut beside it (row PF4577, the
//! pin's `past_opening::round_past_opening`, SolidCraft #20515, pin #31193): the round runs on
//! across the pocket, as if the pocket were cut after the round. The pin's tests of
//! `solidcore-ops/tests/blend.rs` restated on [`scx_blend::blend`]; each names its pin test.
//!
//! The part (the pin's `ring_with_step_and_pocket`): the profile (r, z) = (5, 0), (5, -20),
//! (12, -20), (12, -6), (6, 0) turned about z (bore r 5, outer wall r 12, top cone r + z = 6),
//! less a step for x > 2 above the cone r + z = 2 (its wall the plane x = 2, its floor that
//! cone), less a pocket about (0, 11) above the cone r + z = -2.5. The step's floor edge (the
//! plane x = 2 meets the cone r + z = 2) runs from the bore to the pocket's wall.
//!
//! Expected volumes are the pin's hand construction (the round on the ring with no pocket,
//! then the pocket's column subtracted with one Boolean), and scx's own hand construction
//! built the same way; for circle 2.5 also the pin's second derivation: the pocketed body
//! 5599.690802516 plus the fillet's section (1 - pi/4) r^2 integrated along the run-on across
//! the column, 0.870339 by a Simpson sum (its own error 2e-5).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::{Brep, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::hypot;
use scx_planar::{Segment, Sense};

use crate::sc::{
    block, chain, common, cut, cylinder, edge_at, extrude_xy, frame, line, mm, p2, p3, revolve_in,
    round, sound, vol, with_cx,
};

/// The closed polygon of (r, z) points turned a whole turn about z, drawn in the YZ plane.
fn ring_turned(pts: &[[f64; 2]]) -> Brep {
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let n = pts.len();
    let outer: Vec<Segment> = (0..n).map(|i| line(pts[i], pts[(i + 1) % n])).collect();
    revolve_in(&f, outer)
}

/// What lies above the cone r + z = `c`, up to z = 5.
fn ring_above(c: f64) -> Brep {
    ring_turned(&[[0.0, 5.0], [40.0, 5.0], [40.0, c - 40.0], [0.0, c]])
}

/// The pocket beside the step's floor edge.
#[derive(Clone, Copy, Debug)]
enum Pocket {
    /// None: the step's floor edge runs on to the outer wall.
    None,
    /// A round pocket about (0, 11) of this radius.
    Circle(f64),
    /// An arch about (0, 11): an outer arc about the axis closed by three arcs of radius 2.5,
    /// each tangent to the next (the middle one about (0, 11), the side ones about (+-4.6,
    /// 9.04041), meeting the middle one at x = +-2.3), the side ones internally tangent to the
    /// outer arc.
    Arch,
}

/// The pocket's column, z -30 to 0, before it is cut down to the cone r + z = -2.5.
fn column(pocket: Pocket) -> Option<Brep> {
    match pocket {
        Pocket::None => None,
        Pocket::Circle(r) => Some(cylinder([0.0, 11.0, -30.0], [0.0, 0.0, 1.0], r, 30.0)),
        Pocket::Arch => {
            let (mr, tx, cy) = (2.5_f64, 2.3_f64, 11.0_f64);
            let h = (4.0 * mr * mr - 4.0 * tx * tx).sqrt();
            let (sx, sy) = (2.0 * tx, cy - h);
            let ty = f64::midpoint(cy, sy);
            let d = hypot(sx, sy);
            let ro = d + mr;
            let cusp = [sx * ro / d, sy * ro / d];
            let arc = |c: [f64; 2], a: [f64; 2], b: [f64; 2], s: Sense| {
                Segment::arc(p2(c[0], c[1]), p2(a[0], a[1]), p2(b[0], b[1]), s)
            };
            let (o, l, m, rr) = ([0.0, 0.0], [-sx, sy], [0.0, cy], [sx, sy]);
            let (cu_r, cu_l) = (cusp, [-cusp[0], cusp[1]]);
            let (tp_r, tp_l) = ([tx, ty], [-tx, ty]);
            let outer = vec![
                // the outer arc, right cusp to left cusp, anticlockwise
                arc(o, cu_r, cu_l, Sense::Forward),
                // the left side arc, left cusp down to its tangent point, clockwise
                arc(l, cu_l, tp_l, Sense::Reversed),
                // the middle arc, under its centre, anticlockwise
                arc(m, tp_l, tp_r, Sense::Forward),
                // the right side arc, its tangent point up to the right cusp, clockwise
                arc(rr, tp_r, cu_r, Sense::Reversed),
            ];
            Some(extrude_xy(outer, Vec::new(), -30.0, 0.0))
        }
    }
}

/// The pocket's tool: its column above the cone r + z = -2.5.
fn pocket_tool(pocket: Pocket) -> Option<Brep> {
    column(pocket).map(|c| common(&c, &ring_above(-2.5)))
}

/// The ring with the step, its wall the plane x = 2, or (`bow` not 0) a quadratic B-spline
/// from (2, -20) through the control point (2 + `bow`, 10) to (2, 40) along z.
fn ring_with_bowed_step(pocket: Pocket, bow: f64) -> Brep {
    let disc = ring_turned(&[
        [5.0, 0.0],
        [5.0, -20.0],
        [12.0, -20.0],
        [12.0, -6.0],
        [6.0, 0.0],
    ]);
    let step = if bow == 0.0 {
        block([2.0, -20.0, -30.0], [20.0, 40.0, 30.0])
    } else {
        // the quadratic raised to its cubic: c1 = p0 + 2/3 (p1 - p0), c2 = p2 + 2/3 (p1 - p2)
        let wall = Segment::cubic(
            p2(2.0, -20.0),
            p2(2.0 + bow * 2.0 / 3.0, 0.0),
            p2(2.0 + bow * 2.0 / 3.0, 20.0),
            p2(2.0, 40.0),
        );
        let outer = vec![
            wall,
            line([2.0, 40.0], [22.0, 40.0]),
            line([22.0, 40.0], [22.0, -20.0]),
            line([22.0, -20.0], [2.0, -20.0]),
        ];
        extrude_xy(outer, Vec::new(), -30.0, 0.0)
    };
    let b = cut(&disc, &common(&step, &ring_above(2.0)));
    match pocket_tool(pocket) {
        Some(tool) => cut(&b, &tool),
        None => b,
    }
}

/// The point of the step's floor edge (x = 2 on the cone r + z = 2) at `y`.
fn step_edge_at(y: f64) -> [f64; 3] {
    [2.0, y, 2.0 - hypot(y, 2.0)]
}

/// The step's floor edge near the bore (the pin picks the edge nearest (2, 6.848, -5.165)).
fn floor_edge(b: &Brep) -> EdgeId {
    edge_at(b, step_edge_at(6.848))
}

/// The round of `radius` on the step's floor edge and its tangent chain, checked sound.
fn round_step(b: &Brep, radius: f64) -> Result<Brep, scx_blend::InsertError> {
    let edges = chain(b, &[floor_edge(b)]);
    let done = round(b, &edges, radius)?;
    sound("round", &done);
    Ok(done)
}

fn round_ring_step(pocket: Pocket, radius: f64) -> Result<Brep, scx_blend::InsertError> {
    round_step(&ring_with_bowed_step(pocket, 0.0), radius)
}

/// The distance from `p` to the nearest edge of `b`.
fn edge_distance(b: &Brep, p: [f64; 3]) -> f64 {
    let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    scx_bodyq::closest_to_point(
        b,
        &[],
        &edges,
        p3(p),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap()
    .distance
    .mm()
}

/// Pin `a_round_ending_on_a_pocket_wall_runs_on_across_the_pocket`: the 1 mm rounds main
/// refused build as the round before the pocket was cut; the controls (no pocket, and rounds
/// small enough to end on the pocket's wall) are unchanged.
#[test]
fn a_round_ending_on_a_pocket_wall_runs_on_across_the_pocket() {
    for (pocket, expected) in [
        (Pocket::Circle(2.5), 5600.561134245321),
        (Pocket::Circle(2.75), 5582.369631252544),
        (Pocket::Arch, 5590.54245650455),
    ] {
        let b = round_ring_step(pocket, 1.0).unwrap_or_else(|e| panic!("{pocket:?}: {e:?}"));
        let v = vol(&b);
        assert!((v - expected).abs() < 1e-6, "{pocket:?}: {v} vs {expected}");
    }
    // the second derivation for circle 2.5, to the Simpson sum's own error
    let v = vol(&round_ring_step(Pocket::Circle(2.5), 1.0).unwrap());
    assert!((v - (5599.690802516 + 0.870339)).abs() < 2e-5, "{v}");
    // controls
    let v = vol(&round_ring_step(Pocket::None, 1.0).unwrap());
    assert!((v - 5719.196306276).abs() < 1e-6, "{v}");
    let v = vol(&round_ring_step(Pocket::Circle(2.5), 0.3).unwrap());
    assert!((v - 5599.770285748).abs() < 1e-6, "{v}");
    let v = vol(&round_ring_step(Pocket::Arch, 0.3).unwrap());
    assert!((v - 5589.769027206).abs() < 1e-6, "{v}");
}

/// Pin `a_round_run_on_across_a_pocket_stays_inside_the_outer_wall`: the pocket's circle
/// reaches past the outer wall (r 12); nothing of the result lies outside r 12, and outside
/// the pocket's column the result is the round on the part with no pocket.
#[test]
fn a_round_run_on_across_a_pocket_stays_inside_the_outer_wall() {
    let unpocketed = round_ring_step(Pocket::None, 1.0).unwrap();
    for r in [2.5, 2.75] {
        assert!(11.0 + r > 12.0);
        let b = round_ring_step(Pocket::Circle(r), 1.0).unwrap();
        let outline = cylinder([0.0, 0.0, -30.0], [0.0, 0.0, 1.0], 12.0, 40.0);
        let inside = common(&b, &outline);
        assert!((vol(&inside) - vol(&b)).abs() < 1e-6, "r {r}");
        let col = column(Pocket::Circle(r)).unwrap();
        let (v, e) = (vol(&cut(&b, &col)), vol(&cut(&unpocketed, &col)));
        assert!((v - e).abs() < 1e-6, "r {r}: {v} vs {e}");
    }
}

/// Pin `a_round_run_on_across_a_pocket_rounds_only_the_span_picked`: a rib across the step's
/// floor edge leaves two spans of it between the same two faces; the round picked on the span
/// ending on the pocket's wall runs on across the pocket, and the other span stays a sharp
/// edge. Expected: the ribbed ring with no pocket rounded on the same span, then the pocket
/// cut.
#[test]
fn a_round_run_on_across_a_pocket_rounds_only_the_span_picked() {
    let ribbed = |pocket| {
        let rib = block([1.0, 7.0, -10.0], [3.0, 0.5, 7.0]);
        crate::sc::union(&ring_with_bowed_step(pocket, 0.0), &rib)
    };
    let (picked_at, other_at) = (step_edge_at(8.3), step_edge_at(6.0));
    let round_span = |b: &Brep| {
        let picked = edge_at(b, picked_at);
        assert_ne!(picked, edge_at(b, other_at), "two spans");
        round(b, &[picked], 1.0)
    };
    let b = ribbed(Pocket::Circle(2.5));
    assert!(edge_distance(&b, other_at) < 1e-6);
    let done = round_span(&b).unwrap_or_else(|e| panic!("{e:?}"));
    sound("ribbed", &done);
    assert!(
        edge_distance(&done, other_at) < 1e-6,
        "the span not picked was rounded"
    );
    let hand = round_span(&ribbed(Pocket::None)).unwrap();
    let expected = cut(&hand, &pocket_tool(Pocket::Circle(2.5)).unwrap());
    let (v, e) = (vol(&done), vol(&expected));
    assert!((v - e).abs() < 1e-6, "{v} vs {e}");
}

/// The ring cut by a pocket of radius 1.3 about (1, 9.5) across the step's floor edge, which
/// parts that edge in two spans; both spans rounded at `radius`.
fn split_round(radius: f64) -> Result<Brep, scx_blend::InsertError> {
    let b = cut(&ring_with_bowed_step(Pocket::None, 0.0), &split_pocket());
    let spans = [
        edge_at(&b, step_edge_at(7.9)),
        edge_at(&b, step_edge_at(11.2)),
    ];
    assert_ne!(spans[0], spans[1], "two spans");
    let done = round(&b, &spans, radius)?;
    sound("split", &done);
    Ok(done)
}

/// The pocket of [`split_round`]: the pin's `split_step_pocket`, a column of radius 1.3 about
/// (1, 9.5) above the cone r + z = -2.5. Its wall's seam lies where the pin's `make_cylinder`
/// puts it, on the frame's x axis (the line x = 2.3, y = 9.5), clear of both rounds' ends on
/// the wall (row PF5205). [`cylinder`] puts it 0.6131 rad round (SolidCraft's), at (2.063,
/// 10.248), between the second span's rail ends on the wall: there the pin refuses R0.3 too
/// (`CalcFilletIntSideFace` fails), a case beyond the pin.
fn split_pocket() -> Brep {
    let column = with_cx(|cx| {
        scx_make::cylinder(
            &frame([1.0, 9.5, -30.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(1.3),
            mm(30.0),
            cx,
        )
        .unwrap()
        .body
    });
    common(&column, &ring_above(-2.5))
}

/// Pin `rounds_either_side_of_a_pocket_across_their_edge_run_on_across_it`: a pocket cut
/// across the step's floor edge parts it in two spans, both rounded; above the radius where
/// their ends overflow on the pocket's wall the round runs on across the pocket. Expected:
/// the ring with no pocket, its whole step floor edge rounded, less the pocket.
#[test]
fn rounds_either_side_of_a_pocket_across_their_edge_run_on_across_it() {
    for radius in [0.6, 1.0] {
        let b = split_round(radius).unwrap_or_else(|e| panic!("{radius}: {e:?}"));
        let hand = round_ring_step(Pocket::None, radius).unwrap();
        let (v, e) = (vol(&b), vol(&cut(&hand, &split_pocket())));
        assert!((v - e).abs() < 1e-6, "{radius}: {v} vs {e}");
    }
}

/// The same pin test's R0.3 case: the two rounds end on the pocket's wall, with no overflow,
/// so the run-on is not asked (the pin's 5674.269312593932). Row PF5205: the port had the
/// pocket's seam between the second span's rail ends on the wall, where scx and the pin both
/// refuse; on the pin's own pocket ([`split_pocket`]) it builds.
#[test]
fn rounds_either_side_of_a_pocket_end_on_its_wall_below_the_overflow() {
    let v = vol(&split_round(0.3).unwrap_or_else(|e| panic!("{e:?}")));
    assert!((v - 5674.269312593932).abs() < 1e-6, "{v}");
}

/// Pin `a_round_past_a_pocket_beside_a_wall_only_near_a_plane_stays_refused`: a step wall
/// that is a B-spline bowed 1e-6 off the plane x = 2 is not the plane: the round is not
/// carried on across the pocket from it and stays refused.
#[test]
fn a_round_past_a_pocket_beside_a_wall_only_near_a_plane_stays_refused() {
    let b = ring_with_bowed_step(Pocket::Circle(2.5), 1e-6);
    let edges = chain(&b, &[floor_edge(&b)]);
    let made = round(&b, &edges, 1.0);
    assert!(
        made.is_err(),
        "built, volume {}",
        made.map_or(0.0, |d| vol(&d))
    );
}

/// Pin `a_round_run_on_across_a_pocket_under_a_stepped_rim_is_the_round_before_the_cut`: the
/// part's top over the pocket lowered to the cone r + z = 4.5 for x < 1, y > 8: the fill is
/// capped by both tops, and the result is still the stepped part with no pocket rounded, then
/// the pocket cut.
#[test]
fn a_round_run_on_across_a_pocket_under_a_stepped_rim_is_the_round_before_the_cut() {
    let lowered = |b: &Brep| {
        cut(
            b,
            &common(
                &block([-20.0, 8.0, -30.0], [21.0, 20.0, 60.0]),
                &ring_above(4.5),
            ),
        )
    };
    let b = lowered(&ring_with_bowed_step(Pocket::Circle(2.5), 0.0));
    let done = round_step(&b, 1.0).unwrap_or_else(|e| panic!("{e:?}"));
    let hand = round_step(&lowered(&ring_with_bowed_step(Pocket::None, 0.0)), 1.0).unwrap();
    let expected = cut(&hand, &pocket_tool(Pocket::Circle(2.5)).unwrap());
    let (v, e) = (vol(&done), vol(&expected));
    assert!((v - e).abs() < 1e-6, "{v} vs {e}");
}

/// The volume the T-7369 foot round of radius `r` adds (the pin's closed form): at depth
/// `s = 95 - y` from the wall the round adds `h(s) = r - sqrt(r^2 - (r - s)^2)` of height
/// along the foot's run of 90, less the pocket's chord `2 sqrt(R^2 - (y - 82.5)^2)` there,
/// integrated by Simpson's rule with `s = r t^2` taking off the root at 0.
fn foot_round_added(r: f64) -> f64 {
    let (rim, centre_y, run) = (12.5_f64, 82.5_f64, 90.0_f64);
    let n = 20_000_u32;
    let dt = 1.0 / f64::from(n);
    let mut sum = 0.0;
    for i in 0..=n {
        let t = f64::from(i) * dt;
        let s = r * t * t;
        let weight = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let h = r - (r * r - (r - s) * (r - s)).max(0.0).sqrt();
        let y = 95.0 - s;
        let chord = 2.0
            * (rim * rim - (y - centre_y) * (y - centre_y))
                .max(0.0)
                .sqrt();
        sum += weight * h * (run - chord) * 2.0 * r * t;
    }
    sum * dt / 3.0
}

/// T-7369's shape from plain values: a 100 x 100 x 25 block, a cavity `[5, 95]^2` down to
/// the floor z = 15, and a pocket R 12.5 about (50, 82.5) cut 5 deep into the floor, its rim
/// touching the foot of the cavity's wall y = 95 at (50, 95, 15).
fn cavity_with_touching_pocket() -> Brep {
    let part = block([0.0; 3], [100.0, 100.0, 25.0]);
    let part = cut(&part, &block([5.0, 5.0, 15.0], [90.0, 90.0, 20.0]));
    cut(
        &part,
        &cylinder([50.0, 82.5, 10.0], [0.0, 0.0, 1.0], 12.5, 5.0),
    )
}

/// Pin `a_cavity_walls_foot_rounded_past_a_pocket_touching_it_runs_on_across_the_pocket`
/// (#34594, T-7369, row PF5524): the wall's foot, two edges either side of the pocket's
/// touch, rounded at 0.5, 1, 1.5 and 2 builds Full clean and adds the round's section along
/// the foot less the pocket's chord, in closed form, to 1e-9. The pin refused it before
/// #34594 (its Join at the touch, `RingEdgesShareNoFace`) and now builds it past the opening
/// (fill, round, cut, cusp heal); scx's blend builds it directly, never refusing, so the
/// round past an opening is not tried here.
#[test]
fn a_cavity_walls_foot_rounded_past_a_pocket_touching_it_runs_on_across_the_pocket() {
    let b = cavity_with_touching_pocket();
    let before = vol(&b);
    let edges = [
        edge_at(&b, [27.5, 95.0, 15.0]),
        edge_at(&b, [72.5, 95.0, 15.0]),
    ];
    assert_ne!(edges[0], edges[1]);
    for r in [0.5, 1.0, 1.5, 2.0] {
        let done = round(&b, &edges, r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        sound("t7369", &done);
        let (got, want) = (vol(&done) - before, foot_round_added(r));
        assert!(((got - want) / want).abs() < 1e-9, "r {r}: {got} vs {want}");
    }
}
