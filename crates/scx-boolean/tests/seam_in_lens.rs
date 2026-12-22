// Written for solidcorex. Apache-2.0.
//! Two parallel rods sunk a hair into each other, a seam of one or both standing in the lens
//! they share (PF6253).
//!
//! The walls cross in two lines, at the zone's depth 1.4e-2 apart, and between them each wall is
//! within the resolution of the other. Where a cylinder's seam stands is the chart's choice:
//! every operation, in both orders, gives the lens its closed form gives (two circular segments
//! over the common height), whatever way either rod is turned about its own axis.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Findings, Scope, Undecided, Why};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

/// A rod standing at `(x, 0)` from `z` up by `h`, its seam `turn` radians round from `+x`.
#[derive(Clone, Copy)]
struct Rod {
    x: f64,
    r: f64,
    z: f64,
    h: f64,
    turn: f64,
    /// Whether each cap's plane has its frame at a corner of the cap's box, x along +-y, as a
    /// flat cap laid over a rod's end gives it, not at the rod's axis.
    boxed: bool,
}

impl Rod {
    fn body(self, doc: Document) -> Brep {
        let frame = Frame::new(
            Point3::new(self.x, 0.0, self.z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(fmath::cos(self.turn), fmath::sin(self.turn), 0.0),
        )
        .unwrap();
        let rod = made::cylinder(
            &frame,
            Length::from_mm(self.r),
            Length::from_mm(self.h),
            &doc,
        )
        .unwrap();
        if !self.boxed {
            return rod.body;
        }
        // The corner of a square a tenth past the rim, its half side carried by sqrt 2; the
        // plane leans by a rounding, which a cap fitted through its corners has.
        let s = self.r * 1.1 * core::f64::consts::SQRT_2;
        let lean = 4.567_541_697_989_161e-16;
        let mut draft = rod.body.into_draft();
        for (id, z, up) in [
            (rod.faces.top, self.z + self.h, 1.0),
            (rod.faces.bottom, self.z, -1.0),
        ] {
            let plane = Frame::new(
                Point3::new(self.x + s, -s, z),
                Vec3::new(lean, -lean, up),
                if up > 0.0 {
                    Vec3::new(0.0, 1.0, lean)
                } else {
                    Vec3::new(-1.0, 0.0, -lean)
                },
            )
            .unwrap();
            let plane = Surface::Plane(Plane::new(plane));
            let rim: Vec<_> = draft
                .face(id)
                .unwrap()
                .uses()
                .map(|u| (u.edge().unwrap().id(), u.sense()))
                .collect();
            let loops = draft.exact_loops(&plane, &[rim], &doc).unwrap();
            let cap = draft.face_mut(id).unwrap();
            cap.surface = plane;
            cap.loops = loops;
        }
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    fn volume(self) -> f64 {
        core::f64::consts::PI * self.r * self.r * self.h
    }
}

/// The area the two rods' circles share: for each, the segment past the common chord, its
/// sagitta `s = (r + q - d)(q + d - r) / 2d` (`q` the other radius), so its half angle `t` has
/// `sin(t / 2)^2 = s / 2r`, and its area `r^2 (2t - sin 2t) / 2` summed as a series (`2t` is a
/// few thousandths: the difference taken directly would lose ten digits).
fn shared_area(p: Rod, q: Rod) -> f64 {
    let d = (q.x - p.x).abs();
    let depth = p.r + q.r - d;
    let segment = |r: f64, q: f64| {
        let s = depth * (q + d - r) / (2.0 * d);
        let t = 4.0 * fmath::asin((s / (2.0 * r)).sqrt());
        r * r / 2.0
            * (fmath::powi(t, 3) / 6.0 - fmath::powi(t, 5) / 120.0 + fmath::powi(t, 7) / 5040.0)
    };
    segment(p.r, q.r) + segment(q.r, p.r)
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-13).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What is wrong with the operation on `p` and `q`, whose walls cross: nothing where it gives
/// one clean solid of the closed form's volume that names and records nothing lost.
fn wrong(p: Rod, q: Rod, op: BooleanOp) -> Option<String> {
    let doc = Document::default();
    let common = (p.z + p.h).min(q.z + q.h) - p.z.max(q.z);
    let lens = shared_area(p, q) * common;
    off_by(
        [(&p.body(doc), p.volume()), (&q.body(doc), q.volume())],
        lens,
        op,
    )
}

/// What is wrong with the operation on the two bodies, each with its volume, that share `lens`
/// ([`wrong`]).
fn off_by(two: [(&Brep, f64); 2], lens: f64, op: BooleanOp) -> Option<String> {
    off_by_in(1, two, lens, op)
}

/// [`off_by`] where the result is `pieces` solids.
fn off_by_in(
    pieces: usize,
    [(a, va), (b, vb)]: [(&Brep, f64); 2],
    lens: f64,
    op: BooleanOp,
) -> Option<String> {
    let doc = Document::default();
    let (want, tol) = match op {
        BooleanOp::Union => (va + vb - lens, 1e-8),
        BooleanOp::Subtract => (va - lens, 1e-8),
        BooleanOp::Intersect => (lens, lens * 1e-7),
    };
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = match boolean(a, b, op, &mut cx) {
        Ok(done) => done,
        Err(e) => return Some(format!("{e:?}").chars().take(160).collect()),
    };
    let body = &done.body;
    let solids = body.regions().filter(|r| r.is_solid()).count();
    if solids != pieces {
        return Some(format!("{solids} solids, removed {:?}", body.removed()));
    }
    let v = volume(body);
    if (v - want).abs() > tol {
        return Some(format!(
            "volume {v:.12} for {want:.12} (off {:e}), removed {:?}",
            v - want,
            body.removed()
        ));
    }
    let named = done
        .report
        .warnings
        .iter()
        .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }));
    if named || !body.removed().is_empty() {
        return Some(format!("a loss named: {:?}", body.removed()));
    }
    if let Err(e) = scx_check::contract(body, &mut cx, Contacts::Refused) {
        return Some(format!("{e:?}").chars().take(160).collect());
    }
    // the lens alone: every point of it is near another face
    if op != BooleanOp::Intersect {
        return None;
    }
    match scx_check::check(body, &mut cx, Scope::Full) {
        Ok(found) if found.is_clean() || at_the_zone_alone(body, &found) => None,
        found => Some(format!("full check: {found:?}").chars().take(400).collect()),
    }
}

/// Whether nothing is found against the body, and all the check leaves open is whether the two arcs of
/// a lens's end are one edge: a lens exactly the resolution deep, whose arcs stand that far apart, which
/// neither rounding nor a search tells from less, so the gap found holds the resolution itself (D103
/// keeps the lens; it is not a clean one). Where a parting of one wall ends on its arc, the other arc
/// is asked against the two pieces, a chain ([`one_arc_in_two`]), and whether it crosses the piece may
/// be left open too ([`arcs_that_do_not_cross`]).
fn at_the_zone_alone(body: &Brep, found: &Findings) -> bool {
    found.list.is_empty()
        && !found.undecided.is_empty()
        && found.undecided.iter().all(|u| {
            let whole = match u {
                Undecided::EdgeAlongChain { edge, chain, .. } => {
                    one_arc_in_two(body, *edge, *chain)
                }
                _ => true,
            };
            matches!(
                u,
                Undecided::EdgesWithinCoincidence { why: Why::AtAllowance, gap, allowed, .. }
                | Undecided::EdgeAlongChain { why: Why::AtAllowance, gap, allowed, .. }
                    if whole
                        && (allowed.mm() - 1e-5).abs() < 1e-12
                        && (gap.lower()..=gap.upper()).contains(&allowed.mm())
                        && gap.upper() - gap.lower() < 1e-8
            ) || arcs_that_do_not_cross(body, u).is_some()
        })
}

/// An edge's circle, its interval, and the arc's start, middle and end.
fn arc(body: &Brep, e: scx_brep::EdgeId) -> Option<(Circle, Extent1d, [Point3; 3])> {
    match body.edge(e)?.shape() {
        scx_brep::EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } => {
            let at = [interval.min(), interval.mid(), interval.max()].map(|t| c.point(t));
            Some((*c, *interval, at))
        }
        _ => None,
    }
}

/// Whether the two edges of `chain` are one arc of one circle in two pieces, which meet at an end of
/// each and nowhere else, and reach from one end of the arc `edge` to its other: the two pieces cover
/// what `edge` runs along, no more and no less.
fn one_arc_in_two(body: &Brep, edge: scx_brep::EdgeId, chain: [scx_brep::EdgeId; 2]) -> bool {
    let [Some(e), Some(p), Some(q)] = [edge, chain[0], chain[1]].map(|e| arc(body, e)) else {
        return false;
    };
    let near = |x: Point3, y: Point3| x.distance(y) < 1e-9;
    let one = near(p.0.frame().origin(), q.0.frame().origin())
        && (p.0.radius().mm() - q.0.radius().mm()).abs() < 1e-12;
    // the far ends once the shared one is taken out: from there the pieces run opposite ways
    let far = |p: &[Point3; 3], q: &[Point3; 3]| {
        [(0, 0), (0, 2), (2, 0), (2, 2)]
            .into_iter()
            .find(|&(i, j)| near(p[i], q[j]))
            .map(|(i, j)| (p[i], p[2 - i], q[2 - j]))
    };
    let Some((mid, start, end)) = far(&p.2, &q.2) else {
        return false;
    };
    let opposite = (start - mid).dot(end - mid) < 0.0;
    let reach =
        near(start, e.2[0]) && near(end, e.2[2]) || near(start, e.2[2]) && near(end, e.2[0]);
    one && opposite && reach
}

/// Whether two arcs of a lens's end leave open at one place only whether they cross, and cross nowhere:
/// the arcs are of the two rods' circles in one flat end, those circles' two crossings are each at an
/// end of an arc or off it, never inside one, and the place is by an end of one arc that is neither
/// crossing. That end is a corner a seam or a parting makes on one side of a lens exactly the
/// resolution deep, as far from the other arc as the check tells two edges apart by. Gives how each
/// crossing stands to the two arcs, `E` an end and `O` off it. Anything else undecided about two edges
/// (a tangent departure, a turn, a crossing elsewhere) is `None`.
fn arcs_that_do_not_cross(body: &Brep, u: &Undecided) -> Option<[String; 2]> {
    let Undecided::LoopsCross {
        face,
        a,
        b,
        near,
        why: Why::Precision,
        ..
    } = u
    else {
        return None;
    };
    let arc = |e| arc(body, e);
    let (x, y) = (arc(*a)?, arc(*b)?);
    let (o, q) = (x.0.frame().origin(), y.0.frame().origin());
    let (r, s, d) = (x.0.radius().mm(), y.0.radius().mm(), o.distance(q));
    let flat = matches!(body.face(*face)?.surface(), Surface::Plane(_));
    if !flat || (o.z - q.z).abs() > 1e-12 || d < r.max(s) {
        return None;
    }
    // the two circles' crossings, from the line of their centres
    let axis = (q - o) * (1.0 / d);
    let along = (d * d + r * r - s * s) / (2.0 * d);
    let half = (r * r - along * along).sqrt();
    let square = Vec3::new(-axis.y, axis.x, 0.0) * half;
    let crossings = [1.0, -1.0].map(|k| o + axis * along + square * k);
    let mut told = [String::new(), String::new()];
    for (c, interval, [lo, mid, hi]) in [&x, &y] {
        for (at, told) in crossings.iter().zip(&mut told) {
            if at.distance(*lo).min(at.distance(*hi)) < 1e-9 {
                told.push('E');
                continue;
            }
            // the angle from the arc's middle, by its chord
            let turn = 2.0 * fmath::asin((at.distance(*mid) / (2.0 * c.radius().mm())).min(1.0));
            if turn * 2.0 <= interval.length() {
                return None;
            }
            told.push('O');
        }
    }
    let ends = [x.2[0], x.2[2], y.2[0], y.2[2]];
    ends.iter()
        .filter(|p| crossings.iter().all(|c| c.distance(**p) > 1e-9))
        .any(|p| p.distance(*near) < 1.01e-5)
        .then_some(told)
}

/// The rod with its wall parted into strips by planes through its axis.
fn parted(r: Rod) -> Brep {
    let doc = Document::default();
    let whole = r.body(doc);
    let wall = whole
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let planes: Vec<Surface> = (0..8)
        .map(|k| {
            let turn = 0.05 + core::f64::consts::PI * f64::from(k) / 8.0;
            let frame = Frame::new(
                Point3::new(r.x, 0.0, 0.0),
                Vec3::new(-fmath::sin(turn), fmath::cos(turn), 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap();
            Surface::Plane(Plane::new(frame))
        })
        .collect();
    let tools: Vec<Tool<'_>> = planes.iter().map(Tool::Surface).collect();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    split_faces(&whole, &[wall], &tools, &mut cx).unwrap().body
}

/// Every operation on the two rods in both orders, each failure on a line.
fn sweep(rods: impl IntoIterator<Item = (Rod, Rod)>) {
    let mut bad = Vec::new();
    let mut run = 0;
    for (p, q) in rods {
        for (name, op) in [
            ("union", BooleanOp::Union),
            ("intersect", BooleanOp::Intersect),
            ("subtract", BooleanOp::Subtract),
        ] {
            for (order, a, b) in [("ab", p, q), ("ba", q, p)] {
                run += 1;
                if let Some(why) = wrong(a, b, op) {
                    bad.push(format!(
                        "depth {:.3e} r {} {} z {} {} turns {:e} {:e} {name} {order}: {why}",
                        p.r + q.r - (q.x - p.x),
                        p.r,
                        q.r,
                        p.z,
                        q.z,
                        p.turn,
                        q.turn - core::f64::consts::PI
                    ));
                }
            }
        }
    }
    assert!(
        bad.is_empty(),
        "{} of {run} wrong:\n{}",
        bad.len(),
        bad.join("\n")
    );
}

/// The first rod at `x = 26`, the second sunk `depth` into it, each turned so its seam stands
/// `turns` radians round from the line of centres.
fn rods(depth: f64, r: [f64; 2], turns: [f64; 2], z: [f64; 2], h: [f64; 2]) -> (Rod, Rod) {
    let rod = |i: usize, x: f64, turn: f64| Rod {
        x,
        r: r[i],
        z: z[i],
        h: h[i],
        turn,
        boxed: false,
    };
    (
        rod(0, 26.0, turns[0]),
        rod(
            1,
            26.0 + r[0] + r[1] - depth,
            core::f64::consts::PI + turns[1],
        ),
    )
}

/// The half angle the lens spans on the first rod.
fn half_angle(depth: f64, r: [f64; 2]) -> f64 {
    let d = r[0] + r[1] - depth;
    2.0 * fmath::asin((depth * (r[1] + d - r[0]) / (4.0 * d * r[0])).sqrt())
}

#[test]
fn a_seam_in_the_lens_changes_nothing() {
    sweep(
        [1e-5, 1.05e-5, 1.2e-5, 1.5e-5]
            .into_iter()
            .flat_map(|depth| {
                [
                    [0.0, 1.0],
                    [5e-4, 1.0],
                    [-1e-3, 1.0],
                    [1.0, 1e-3],
                    [0.0, 0.0],
                    [1e-3, -5e-4],
                    [1e-3, 1e-3],
                    // The two seams nearer each other than the resolution, a hair of lens between.
                    [1e-3, -1e-3],
                    // Just outside the lens, within the resolution of the other wall.
                    [2e-3, 1.0],
                    [1.0, -2e-3],
                ]
                .map(|turns| rods(depth, [5.0; 2], turns, [-30.0; 2], [60.0; 2]))
            }),
    );
}

/// A seam a hair past the merge's reach of a crossing (2e-6 radians along the wall) is its own
/// line beside it, on either side of the crossing. Within the reach it is that crossing's, not
/// built yet (PF6253, second slice).
#[test]
fn a_seam_just_past_a_crossing_s_reach_stands_beside_it() {
    let depth = 1e-5;
    let at = half_angle(depth, [5.0; 2]);
    sweep(
        [2.1e-6, -2.1e-6, 1e-5, -1e-5]
            .into_iter()
            .flat_map(|off| [[at + off, 1.0], [1.0, -at + off], [at + off, at + off]])
            .map(|turns| rods(depth, [5.0; 2], turns, [-30.0; 2], [60.0; 2])),
    );
}

#[test]
fn a_seam_in_the_lens_of_unequal_and_staggered_rods_changes_nothing() {
    let depth = 1.1e-5;
    sweep(
        [[0.0, 1.0], [1.0, 1e-3], [5e-4, 5e-4]]
            .into_iter()
            .flat_map(|turns| {
                [
                    rods(depth, [5.0, 2.0], turns, [-30.0; 2], [60.0; 2]),
                    rods(depth, [5.0; 2], turns, [-30.0, -10.0], [60.0, 20.0]),
                    rods(depth, [5.0; 2], turns, [-30.0, 0.0], [60.0; 2]),
                ]
            }),
    );
}

/// Rods sunk by exactly the zone, one running past the other's ends, a seam of the longer in the
/// lens: the seam runs through the other rod's caps between the two lines, and each cap's own rim
/// there, inside the longer rod, lies on no wall of it.
#[test]
fn a_longer_rod_s_seam_in_the_lens_runs_through_the_shorter_one_s_caps() {
    let depth = 1e-5;
    let pairs = [
        // Three faces of each. Edges: the longer rod's two rims and its seam's two pieces, the
        // other's two rims, the two lines, and at each end the wall's arc in the seam's two pieces.
        (
            rods(depth, [5.0; 2], [0.0, 1.0], [-30.0, -10.0], [60.0, 20.0]),
            [6, 12],
        ),
        // Flush at the top, one face there. Edges: the longer rod's lower rim and its seam below
        // the lens, the other's lower rim, the two lines, that end's arc in the seam's two pieces,
        // and the top's two arcs. The short rod's seam parts one open wall and goes.
        // 0.2 of the lens's half angle.
        (
            rods(
                depth,
                [5.0; 2],
                [1.0, 2.828_427_360_332_161e-4],
                [-30.0, -50.0],
                [60.0, 80.0],
            ),
            [5, 9],
        ),
    ];
    sweep(pairs.map(|(rods, _)| rods));
    let doc = Document::default();
    for ((p, q), want) in pairs {
        let (a, b) = (p.body(doc), q.body(doc));
        for (x, y) in [(&a, &b), (&b, &a)] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(x, y, BooleanOp::Union, &mut cx).unwrap().body;
            assert_eq!([got.faces().count(), got.edges().count()], want);
        }
    }
}

/// The two walls parted into strips by planes through their axes, the lens within one strip of
/// each and a seam in it or away: more edges on the same solids. A wall parted at its seam in the
/// lens has one line on each side of it, on a face that does not hold the middle of the lens.
///
/// Not asked: what the rods share where both have a seam in the lens. Two pieces of the parted walls
/// there are nowhere the resolution apart, and most such common parts are refused by name
/// (`ThinnerThanResolution`) though the lens as a whole is as deep as the resolution.
#[test]
fn walls_parted_into_many_faces_share_the_same_lens() {
    let mut bad = Vec::new();
    for depth in [1e-5, 1.2e-5] {
        for turns in [
            [1.0, 1.0],
            [0.0, 1.0],
            [1e-3, -5e-4],
            [1e-3, 5e-4],
            [1e-3, -1e-3],
        ] {
            let both = turns.iter().all(|t| *t < 0.5);
            for (z, h) in [
                ([-30.0; 2], [60.0; 2]),
                ([-30.0, -10.0], [60.0, 20.0]),
                ([-30.0, -50.0], [60.0, 80.0]),
            ] {
                let (p, q) = rods(depth, [5.0; 2], turns, z, h);
                let lens = shared_area(p, q) * h[1].min(h[0]);
                let (a, b) = (parted(p), parted(q));
                let (a, b) = ((&a, p.volume()), (&b, q.volume()));
                for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
                    if both && op == BooleanOp::Intersect {
                        continue;
                    }
                    for (order, two) in [("ab", [a, b]), ("ba", [b, a])] {
                        if let Some(why) = off_by(two, lens, op) {
                            bad.push(format!("{depth:e} {turns:?} {h:?} {op:?} {order}: {why}"));
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}

/// The same rods with their caps' planes framed at a corner of the cap's box: where a plane's
/// frame stands is the chart's choice as a seam's place is, and the flush caps share the lens's
/// ends whichever way it lies. (The pin's `two_cylinders_overlapping_by_up_to_the_tolerance_
/// unite_as_touching`, its rods both with their seams at +x, is one of these.)
#[test]
fn a_cap_s_frame_changes_nothing() {
    sweep(
        [1e-5, 1.2e-5]
            .into_iter()
            .flat_map(|depth| {
                [
                    [0.0, 0.0],
                    [0.0, core::f64::consts::PI],
                    [0.0, 1.0],
                    [1.0, 1.0],
                ]
                .map(|turns| rods(depth, [5.0; 2], turns, [-30.0; 2], [60.0; 2]))
            })
            .flat_map(|(p, q)| {
                [[true, true], [true, false], [false, true]]
                    .map(|[a, b]| (Rod { boxed: a, ..p }, Rod { boxed: b, ..q }))
            }),
    );
}

/// A rod ending in a cone from its rim up, sunk into a plain one that ends flat at that rim: a
/// chamfer of 45 degrees, and a flat one. The cone comes nearer the other rod's rim than the wall does
/// (`depth / sqrt 2`, and a tenth of the depth), and meets it only where the two rims cross: every
/// operation keeps the lens of the walls, whichever rod is first, wherever the seams stand and
/// wherever the other ends lie. Sunk 2e-5 with the plain rod's seam in the lens, that rod's corner is past
/// the resolution from the wall and within it of the 45 degree cone.
#[test]
fn a_chamfered_rod_shares_the_same_lens() {
    let doc = Document::default();
    let mut bad = Vec::new();
    for (top, rise) in [(4.0, 1.0), (2.0, 0.3)] {
        for depth in [1e-5, 1.2e-5, 1.4e-5, 2e-5] {
            for (turns, (z, h)) in [
                [1.0, 1.0],
                [0.0, 1.0],
                [1.0, 1e-3],
                [1e-3, -5e-4],
                [6e-4, -1.2e-3],
            ]
            .into_iter()
            .flat_map(|t| [(-30.0, 60.0), (-10.0, 20.0), (-50.0, 80.0)].map(|span| (t, span)))
            {
                let (p, q) = rods(depth, [5.0; 2], turns, [-30.0, z], [60.0, h]);
                let frame = Frame::new(
                    Point3::new(p.x, 0.0, p.z + p.h),
                    Vec3::new(0.0, 0.0, 1.0),
                    Vec3::new(fmath::cos(p.turn), fmath::sin(p.turn), 0.0),
                )
                .unwrap();
                let radii = [p.r, top].map(Length::from_mm);
                let cone = made::cone(&frame, radii, Length::from_mm(rise), &doc)
                    .unwrap()
                    .body;
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let a = boolean(&p.body(doc), &cone, BooleanOp::Union, &mut cx)
                    .unwrap()
                    .body;
                let b = q.body(doc);
                // the frustum: pi h (R^2 + R r + r^2) / 3
                let frustum =
                    core::f64::consts::PI * rise * (p.r * p.r + p.r * top + top * top) / 3.0;
                let lens = shared_area(p, q) * p.h.min(h);
                let (a, b) = ((&a, p.volume() + frustum), (&b, q.volume()));
                for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
                    for (order, two) in [("ab", [a, b]), ("ba", [b, a])] {
                        if let Some(why) = off_by(two, lens, op) {
                            bad.push(format!(
                                "cone to {top} {depth:e} {turns:?} {h} {op:?} {order}: {why}"
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}

/// One rod less the other, sunk by exactly the resolution, a seam or a parting of either in the lens.
/// The body is built, of the closed form's volume, and all the check leaves open is the lens's own end:
/// its two arcs' distance, and whether one crosses the piece of the other that ends there, where the
/// circles themselves cross at the two corners alone ([`arcs_that_do_not_cross`]). The arc is whole
/// against one piece, against the piece in the middle, or two pieces from opposite corners. A
/// twentieth deeper, nothing is open.
#[test]
fn what_is_open_in_a_notch_exactly_the_resolution_deep_is_its_own_two_arcs() {
    let doc = Document::default();
    let mut seen = std::collections::BTreeSet::new();
    let (low, short) = ((-50.0, 80.0), (-10.0, 20.0));
    for depth in [1e-5, 1.05e-5] {
        for (cut, turns, (z, h), swapped) in [
            (false, [1.0, 2.828_427_360_332_161e-4], low, true),
            (false, [4.242_641e-4, -8.485_282e-4], short, false),
            (false, [4.242_641e-4, -8.485_282e-4], low, true),
            (true, [1e-3, -5e-4], low, true),
            (true, [1e-3, -5e-4], short, false),
        ] {
            let (p, q) = rods(depth, [5.0; 2], turns, [-30.0, z], [60.0, h]);
            let [a, b] = [p, q].map(|r| if cut { parted(r) } else { r.body(doc) });
            let common = (p.z + p.h).min(z + h) - p.z.max(z);
            let lens = shared_area(p, q) * common;
            for (x, y, v, tied) in [
                (&a, &b, p.volume(), !swapped),
                (&b, &a, q.volume(), swapped),
            ] {
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = boolean(x, y, BooleanOp::Subtract, &mut cx).unwrap().body;
                scx_check::contract(&got, &mut cx, Contacts::Refused).unwrap();
                let tag = format!("{depth:e} {cut} {turns:?} {z} {tied}");
                assert!((volume(&got) - (v - lens)).abs() <= 1e-8, "{tag}");
                let found = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
                let at_zone = depth == 1e-5;
                assert!(
                    found.is_clean() || at_zone && at_the_zone_alone(&got, &found),
                    "{tag}: {found:?}"
                );
                let open = found.undecided.iter();
                let mut told: Vec<_> = open
                    .filter_map(|u| arcs_that_do_not_cross(&got, u))
                    .collect();
                assert_eq!(!told.is_empty(), at_zone && tied, "{tag}: {found:?}");
                for pair in &mut told {
                    pair.sort();
                }
                seen.extend(told);
            }
        }
    }
    let seen: Vec<_> = seen.iter().map(|[x, y]| format!("{x} {y}")).collect();
    assert_eq!(seen, ["EE EO", "EE OO", "EO OE"], "{seen:?}");
}

/// What the rods share is their two walls between the two lines and the two flat ends, however
/// thin: four faces on six edges (two lines, two arcs at each end), with the caps framed either way.
/// Volume and contract alone also pass a lens whose ends were closed onto their rims.
#[test]
fn the_lens_keeps_its_two_flat_ends() {
    let doc = Document::default();
    for depth in [1e-5, 1.2e-5] {
        for boxed in [false, true] {
            let (p, q) = rods(depth, [5.0; 2], [1.0; 2], [-30.0; 2], [60.0; 2]);
            let [a, b] = [p, q].map(|r| Rod { boxed, ..r }.body(doc));
            for (x, y) in [(&a, &b), (&b, &a)] {
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = boolean(x, y, BooleanOp::Intersect, &mut cx).unwrap().body;
                let flat = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_));
                let count = [
                    got.faces().filter(|f| flat(f)).count(),
                    got.faces().filter(|f| !flat(f)).count(),
                    got.edges().count(),
                ];
                assert_eq!(count, [2, 2, 6], "depth {depth:e} boxed {boxed}");
            }
        }
    }
}

/// The first rod's top cut in two faces by the chord through one corner of the lens, square to the
/// line of centres' plane: the smaller face touches the lens at that corner alone, though its rim and
/// the other rod's cap's both run through it, and the larger holds the whole lens's end.
#[test]
fn a_cap_split_at_a_corner_of_the_lens_changes_nothing() {
    let doc = Document::default();
    let mut bad = Vec::new();
    for depth in [1e-5, 1.2e-5] {
        for turns in [[1.0, 1.0], [0.0, 1.0], [1e-3, -5e-4]] {
            let (p, q) = rods(depth, [5.0; 2], turns, [-30.0; 2], [60.0; 2]);
            let half = (q.x - p.x) / 2.0;
            let chord = Frame::new(
                Point3::new(p.x, ((p.r - half) * (p.r + half)).sqrt(), 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let chord = Surface::Plane(Plane::new(chord));
            let (whole, b) = (p.body(doc), q.body(doc));
            let top = whole
                .faces()
                .find(|f| {
                    f.uses().all(|u| {
                        u.edge()
                            .ends()
                            .iter()
                            .all(|&v| whole.vertex(v).unwrap().point().z > 0.0)
                    })
                })
                .unwrap()
                .id();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let a = split_faces(&whole, &[top], &[Tool::Surface(&chord)], &mut cx)
                .unwrap()
                .body;
            assert_eq!(a.faces().count(), whole.faces().count() + 1);
            let lens = shared_area(p, q) * p.h;
            let (a, b) = ((&a, p.volume()), (&b, q.volume()));
            for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
                for (order, two) in [("ab", [a, b]), ("ba", [b, a])] {
                    if let Some(why) = off_by(two, lens, op) {
                        bad.push(format!("{depth:e} {turns:?} {op:?} {order}: {why}"));
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}

/// What two rods sunk exactly the resolution share is kept (D103), one solid of its closed form's
/// volume with nothing found against it. The full check cannot call it clean: the two arcs at each
/// end are the resolution apart at their middles, to rounding. A hair deeper it is clean.
#[test]
fn a_lens_exactly_the_resolution_deep_is_kept_with_its_ends_undecided() {
    let doc = Document::default();
    for (depth, at_zone) in [(1e-5, true), (1.05e-5, false)] {
        let (p, q) = rods(depth, [5.0; 2], [1.0; 2], [-30.0; 2], [60.0; 2]);
        let lens = shared_area(p, q) * p.h;
        for (x, y) in [(p, q), (q, p)] {
            let (a, b) = (x.body(doc), y.body(doc));
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(&a, &b, BooleanOp::Intersect, &mut cx).unwrap().body;
            assert_eq!(got.regions().filter(|r| r.is_solid()).count(), 1);
            assert!((volume(&got) - lens).abs() <= lens * 1e-7, "{depth:e}");
            let found = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
            assert_eq!(
                (found.is_clean(), at_the_zone_alone(&got, &found)),
                (!at_zone, at_zone),
                "{depth:e}: {found:?}"
            );
        }
    }
}

/// The area two circles of radii `r` and `q`, `d` apart, share.
fn common_area(r: f64, q: f64, d: f64) -> f64 {
    let half = |r: f64, q: f64| fmath::acos((d * d + r * r - q * q) / (2.0 * d * r));
    let kite = (r + q - d) * (d + r - q) * (d - r + q) * (d + r + q);
    r * r * half(r, q) + q * q * half(q, r) - kite.sqrt() / 2.0
}

/// A tube of radii 5 and 3 whose top is a round lip, half a ring from the outer rim over to the inner
/// one, both at `z = 0`. The outer wall ends where the lip starts, but the lip comes back to that level
/// at the inner rim, where a flat-ended rod's rim at the level meets it a second time: the two lines the
/// outer walls cross in do not answer for the lip. The rod's seam stands away, or beside a line.
#[test]
fn a_lip_that_comes_back_to_its_rim_s_level_is_met_at_both_its_rims() {
    use core::f64::consts::PI;
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let rod = |x: f64, r: f64, z: f64, h: f64, turn: f64| Rod {
        x,
        r,
        z,
        h,
        turn,
        boxed: false,
    };
    let (outer, bore) = (
        rod(0.0, 5.0, -30.0, 30.0, 2.0).body(doc),
        rod(0.0, 3.0, -40.0, 80.0, 2.0).body(doc),
    );
    let tube = boolean(&outer, &bore, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(2.0), fmath::sin(2.0), 0.0),
    )
    .unwrap();
    let ring = made::torus(&frame, Length::from_mm(4.0), Length::from_mm(1.0), &doc)
        .unwrap()
        .body;
    let lipped = boolean(&tube, &ring, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    // the tube's ring by its height, and half the ring torus: pi^2 R r^2
    let volume_of = PI * 16.0 * 30.0 + PI * PI * 4.0;
    assert!((volume(&lipped) - volume_of).abs() < 1e-8);
    let d = 3.0;
    let line = fmath::acos((d / 2.0 - d) / 5.0);
    let mut bad = Vec::new();
    for turn in [1.0, line + 2.6e-6, line - 2.6e-6] {
        let flat = rod(d, 5.0, -20.0, 20.0, turn);
        let shared = (common_area(5.0, 5.0, d) - common_area(3.0, 5.0, d)) * flat.h;
        let b = flat.body(doc);
        let (a, b) = ((&lipped, volume_of), (&b, flat.volume()));
        for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
            for (order, two) in [("ab", [a, b]), ("ba", [b, a])] {
                // the rod less the tube: what stands in the bore, and what stands outside
                let pieces = 1 + usize::from(op == BooleanOp::Subtract && order == "ba");
                if let Some(why) = off_by_in(pieces, two, shared, op) {
                    bad.push(format!("turn {turn} {op:?} {order}: {why}"));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}
