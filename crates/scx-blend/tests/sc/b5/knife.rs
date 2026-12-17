// Written for solidcorex. Apache-2.0.
//! SolidCraft's #851 tests (`crates/kernel-solidcore/src/issue_851_tests.rs` at 3ca17ff6e4):
//! fillets and chamfers where a curved wall runs out into a flat face in a knife edge. The part
//! is [`super::arc_wall`]'s, built here by Booleans three ways (its faces in other orders, so
//! the plane and the wall swap sides at the knife edge). SolidCraft read its volumes off a
//! display mesh; here they are exact. Where SolidCraft wrote a corner's overlap as a number it
//! had integrated (0.766957, 0.699134, 0.759, 2.69, 0.682379, 67.05), the overlap is integrated
//! here from the corner's own regions ([`super::arc_wall::corner_volume`]), or is the closed
//! form, and that number is only a comment.

use core::f64::consts::{FRAC_PI_4, PI};
use scx_num::fmath;

use scx_blend::InsertError;
use scx_brep::Brep;
use scx_num::vector3d::Point3;

use super::arc_wall::{
    arc_part_volume, chamfer_overlap, corner_volume, off_all_three, off_arc, off_long, off_upright,
};
use super::{block, cut, cylinder, faces, fillet, full_clean, p3, round_or_chamfer, union, vol};
use super::{close_abs, mirror, moved, no_findings};

const R_WALL: f64 = 21.0;
const HEIGHT: f64 = 10.0;
/// x of the knife edge: the arc wall's far end.
const TIP_X: f64 = 62.0 + 1.0 / 6.0;

/// A 41⅙ × 21 plate plus the corner a circle of radius 21 leaves, extruded 10 mm: the arc wall
/// meets the front face square and runs out into the back face (y = 0) in a knife edge at
/// (`TIP_X`, 0).
fn part() -> Brep {
    let x0 = TIP_X - R_WALL;
    let plate = block([0.0, -R_WALL, 0.0], [x0, 0.0, HEIGHT]);
    let corner = block([x0, -R_WALL, 0.0], [TIP_X, 0.0, HEIGHT]);
    let disc = cylinder([TIP_X, -R_WALL, 0.0], [0.0, 0.0, 1.0], R_WALL, HEIGHT);
    union(&plate, &cut(&corner, &disc))
}

/// The same part with the corner joined first.
fn part_other_order() -> Brep {
    let x0 = TIP_X - R_WALL;
    let plate = block([0.0, -R_WALL, 0.0], [x0, 0.0, HEIGHT]);
    let corner = block([x0, -R_WALL, 0.0], [TIP_X, 0.0, HEIGHT]);
    let disc = cylinder([TIP_X, -R_WALL, 0.0], [0.0, 0.0, 1.0], R_WALL, HEIGHT);
    cut(&union(&corner, &plate), &disc)
}

/// The same solid as one box less the wall's cylinder.
fn part_cut_from_a_box() -> Brep {
    let slab = block([0.0, -R_WALL, 0.0], [TIP_X, 0.0, HEIGHT]);
    let disc = cylinder([TIP_X, -R_WALL, 0.0], [0.0, 0.0, 1.0], R_WALL, HEIGHT);
    cut(&slab, &disc)
}

fn parts() -> [(&'static str, Brep); 3] {
    [
        ("plate first", part()),
        ("corner first", part_other_order()),
        ("cut from a box", part_cut_from_a_box()),
    ]
}

/// Area a ball of radius `r` takes off the cusp: the quadrilateral tip–wall-contact–wall-centre–
/// ball-centre-contact, less the wall's sector and the ball's.
fn removed_area(r: f64) -> f64 {
    let beta = fmath::acos((R_WALL - r) / (R_WALL + r));
    let o = (TIP_X - (4.0 * R_WALL * r).sqrt(), -r);
    let c = (TIP_X, -R_WALL);
    let tip = (TIP_X, 0.0);
    let t1 = (o.0, 0.0);
    let pts = [t1, tip, c, o];
    let quad: f64 = (0..4)
        .map(|i| pts[i].0 * pts[(i + 1) % 4].1 - pts[(i + 1) % 4].0 * pts[i].1)
        .sum::<f64>()
        .abs()
        / 2.0;
    quad - 0.5 * R_WALL * R_WALL * beta - 0.5 * r * r * (PI - beta)
}

fn knife() -> Point3 {
    p3(TIP_X, 0.0, HEIGHT / 2.0)
}

/// `issue_851_tests.rs::fillet_the_knife_edge`. The knife edge rounded 0.5, 2 and 5 on each
/// build of the part: one blend face more, and the volume the ball's cusp area takes along the
/// height (closed form, [`removed_area`]).
#[test]
fn fillet_the_knife_edge() {
    for (name, body) in parts() {
        let before = vol(&body);
        for r in [0.5, 2.0, 5.0] {
            let rounded =
                fillet(&body, &[knife()], r).unwrap_or_else(|e| panic!("{name} r={r}: {e:?}"));
            full_clean(&rounded, &format!("{name} r={r}"));
            assert_eq!(
                faces(&rounded),
                faces(&body) + 1,
                "{name} r={r}: one blend face"
            );
            let expected = before - HEIGHT * removed_area(r);
            close_abs(
                vol(&rounded),
                expected,
                1e-3 * expected,
                &format!("{name} r={r}"),
            );
        }
    }
}

/// `issue_851_tests.rs::knife_edge_blends_the_same_in_a_mirror`. Mirrored parts reverse the
/// edge and its faces' use of it: the blend is the same.
#[test]
fn knife_edge_blends_the_same_in_a_mirror() {
    let body = part();
    let reference = vol(&fillet(&body, &[knife()], 2.0).unwrap());
    for (axis, at) in [
        (0, p3(-TIP_X, 0.0, 5.0)),
        (1, p3(TIP_X, 0.0, 5.0)),
        (2, p3(TIP_X, 0.0, -5.0)),
    ] {
        let mirrored = moved(&body, &mirror(axis));
        let made = fillet(&mirrored, &[at], 2.0).unwrap_or_else(|e| panic!("mirror {axis}: {e:?}"));
        full_clean(&made, &format!("mirror {axis}"));
        close_abs(vol(&made), reference, 1e-6, &format!("mirror {axis}"));
    }
}

/// A point on the arc's top edge (half way round the wall).
fn arc_top() -> Point3 {
    let (s, c) = (fmath::sin(FRAC_PI_4), fmath::cos(FRAC_PI_4));
    p3(TIP_X - R_WALL * c, -R_WALL + R_WALL * s, HEIGHT)
}

/// Volume the arc's top edge takes off, by integrating the corner of the blend over the wall's
/// angle: the part of the sweep above the back face (y = 0) is not material. Rounds: the corner
/// between the wall and the top, less the ball's quarter disc; chamfers: its triangle.
fn arc_top_removed(size: f64, round: bool) -> f64 {
    let n = 2000;
    let step = size / f64::from(n);
    let mut total = 0.0;
    for i in 0..n {
        let rho = R_WALL + (f64::from(i) + 0.5) * step;
        for j in 0..n {
            let z = HEIGHT - size + (f64::from(j) + 0.5) * step;
            let inside = if round {
                fmath::powi(rho - (R_WALL + size), 2) + fmath::powi(z - (HEIGHT - size), 2)
                    >= size * size
            } else {
                (rho - R_WALL) + (HEIGHT - z) <= size
            };
            if inside {
                total += rho * fmath::asin(R_WALL / rho) * step * step;
            }
        }
    }
    total
}

/// `issue_851_tests.rs::fillet_and_chamfer_the_arc_top_edge`. The arc's top edge runs out
/// tangent to the back face at the knife edge's top: the blend is cut by that face along a curve
/// that touches the wall's contact at the tip. One blend face more; what it takes off is
/// [`arc_top_removed`], within SolidCraft's 1 % and 0.01.
#[test]
fn fillet_and_chamfer_the_arc_top_edge() {
    let bodies = parts();
    for r in [0.5, 2.0, 4.0, 8.0] {
        for round in [true, false] {
            let expected = arc_top_removed(r, round);
            for (name, body) in &bodies {
                let what = if round { "fillet" } else { "chamfer" };
                let made = round_or_chamfer(body, &[arc_top()], r, round)
                    .unwrap_or_else(|e| panic!("{name} {what} r={r}: {e:?}"));
                full_clean(&made, &format!("{name} {what} r={r}"));
                assert_eq!(
                    faces(&made),
                    faces(body) + 1,
                    "{name} {what} r={r}: one blend face"
                );
                let removed = vol(body) - vol(&made);
                assert!(
                    (removed - expected).abs() < 0.01 * expected + 0.01,
                    "{name} {what} r={r}: removed {removed}, expected {expected}"
                );
            }
        }
    }
}

/// `issue_851_tests.rs::the_arc_top_edge_blends_the_same_in_a_mirror`. Mirrored parts take the
/// edge the other way round and the tip at the other end of the chain.
#[test]
fn the_arc_top_edge_blends_the_same_in_a_mirror() {
    let body = part();
    let reference = vol(&fillet(&body, &[arc_top()], 2.0).unwrap());
    let at = arc_top();
    for (axis, p) in [
        (0, p3(-at.x, at.y, at.z)),
        (1, p3(at.x, -at.y, at.z)),
        (2, p3(at.x, at.y, -at.z)),
    ] {
        let mirrored = moved(&body, &mirror(axis));
        let made = fillet(&mirrored, &[p], 2.0).unwrap_or_else(|e| panic!("mirror {axis}: {e:?}"));
        full_clean(&made, &format!("mirror {axis}"));
        close_abs(
            vol(&made),
            reference,
            1e-4 * reference,
            &format!("mirror {axis}"),
        );
    }
}

/// The front's top edge.
fn tf() -> Point3 {
    p3(20.0, -R_WALL, HEIGHT)
}

/// The front's left upright.
fn fl() -> Point3 {
    p3(0.0, -R_WALL, HEIGHT / 2.0)
}

/// The front upright at the arc.
fn fu() -> Point3 {
    p3(TIP_X - R_WALL, -R_WALL, HEIGHT / 2.0)
}

/// What the rounds (or chamfers) of size 2 at each pick alone take off `body`.
fn alone(body: &Brep, p: Point3, round: bool) -> f64 {
    let made = round_or_chamfer(body, &[p], 2.0, round).unwrap_or_else(|e| panic!("{p:?}: {e:?}"));
    vol(body) - vol(&made)
}

/// `made` is clean and takes `want` off `body`, within `tol`.
fn takes(body: &Brep, made: Result<Brep, InsertError>, want: f64, tol: f64, how: &str) -> usize {
    let made = made.unwrap_or_else(|e| panic!("{how}: {e:?}"));
    full_clean(&made, how);
    let removed = vol(body) - vol(&made);
    assert!(
        (removed - want).abs() < tol,
        "{how}: removed {removed}, expected {want}"
    );
    faces(&made)
}

/// `issue_851_tests.rs::fillet_the_top_front_edge_and_the_front_left_upright`. The front's top
/// edge and its left upright meet at a box corner. In either order, and picked together, the
/// rounds end in each other: the body is each alone less the corner both would take. In the
/// corner's 2 mm cube, with a, b and c the depths from the three faces, that is where
/// a² + b² > 4 and b² + c² > 4: ∫₀² (2 − √(4 − b²))² db = 16 − 8/3 − 4π (SolidCraft's
/// 0.766957). The face counts agree.
#[test]
fn fillet_the_top_front_edge_and_the_front_left_upright() {
    let body = part();
    let overlap = 16.0 - 8.0 / 3.0 - 4.0 * PI;
    let want = alone(&body, tf(), true) + alone(&body, fl(), true) - overlap;
    let first = fillet(&body, &[tf()], 2.0).unwrap();
    let second = fillet(&body, &[fl()], 2.0).unwrap();
    let counts = [
        takes(
            &body,
            fillet(&first, &[fl()], 2.0),
            want,
            0.02,
            "top front, then the upright",
        ),
        takes(
            &body,
            fillet(&second, &[tf()], 2.0),
            want,
            0.02,
            "upright, then the top front",
        ),
        takes(
            &body,
            fillet(&body, &[tf(), fl()], 2.0),
            want,
            0.02,
            "together",
        ),
    ];
    assert!(
        counts.iter().all(|f| *f == counts[0]),
        "face counts {counts:?}"
    );
}

/// `issue_851_tests.rs::fillet_the_top_front_edge_and_the_front_upright_at_the_arc`. The front's
/// top edge and the front upright at the arc meet at the wall. Either way round and picked
/// together, the body is each alone less the corner both would take (integrated; SolidCraft's
/// 0.699134).
#[test]
fn fillet_the_top_front_edge_and_the_front_upright_at_the_arc() {
    let body = part();
    let overlap = corner_volume(|x, y, z| off_long(x, y, z) && off_upright(x, y, z));
    let want = alone(&body, tf(), true) + alone(&body, fu(), true) - overlap;
    let first = fillet(&body, &[tf()], 2.0).unwrap();
    takes(
        &body,
        fillet(&first, &[fu()], 2.0),
        want,
        0.02,
        "top front, then the upright",
    );
    takes(
        &body,
        fillet(&body, &[tf(), fu()], 2.0),
        want,
        0.02,
        "together",
    );
    takes(
        &body,
        fillet(&body, &[fu(), tf()], 2.0),
        want,
        0.02,
        "together, the other way",
    );
}

/// `issue_851_tests.rs::blend_the_arc_top_edge_and_the_top_front_edge`. The arc's top edge and
/// the front's top edge meet at the wall, where the wall's edge with the front stays sharp: the
/// blend of each ends in the other. Either way round, picked together or one after the other,
/// the body is each alone less the corner the two take together (integrated: rounds
/// SolidCraft's 0.759, chamfers its 2.69).
#[test]
fn blend_the_arc_top_edge_and_the_top_front_edge() {
    let body = part();
    for (name, round, overlap) in [
        (
            "fillet",
            true,
            corner_volume(|x, y, z| off_long(x, y, z) && off_arc(x, y, z)),
        ),
        ("chamfer", false, chamfer_overlap()),
    ] {
        let want = alone(&body, tf(), round) + alone(&body, arc_top(), round) - overlap;
        let a = round_or_chamfer(&body, &[arc_top()], 2.0, round).unwrap();
        let t = round_or_chamfer(&body, &[tf()], 2.0, round).unwrap();
        let tol = 0.06;
        for (how, first, then) in [
            ("arc, then the front", &a, tf()),
            ("front, then the arc", &t, arc_top()),
        ] {
            let what = format!("{name} {how}");
            if round {
                // PF3032: the check leaves two round faces of these undecided (`FacesCross`).
                let made = round_or_chamfer(first, &[then], 2.0, round).unwrap();
                no_findings(&made, &what, "PF3032");
                close_abs(vol(&body) - vol(&made), want, tol, &what);
            } else {
                takes(
                    &body,
                    round_or_chamfer(first, &[then], 2.0, round),
                    want,
                    tol,
                    &what,
                );
            }
        }
        takes(
            &body,
            round_or_chamfer(&body, &[tf(), arc_top()], 2.0, round),
            want,
            tol,
            &format!("{name} together"),
        );
        takes(
            &body,
            round_or_chamfer(&body, &[arc_top(), tf()], 2.0, round),
            want,
            tol,
            &format!("{name} together, the other way"),
        );
    }
}

/// PF3032: the arc's top edge and the front's top edge rounded 2 one after the other, either
/// way round, check clean in full.
#[test]
fn the_arc_top_and_the_front_rounded_in_turn_check_clean() {
    let body = part();
    for (first, then) in [(arc_top(), tf()), (tf(), arc_top())] {
        let one = round_or_chamfer(&body, &[first], 2.0, true).unwrap();
        full_clean(
            &round_or_chamfer(&one, &[then], 2.0, true).unwrap(),
            "one after the other",
        );
    }
}

/// `issue_851_tests.rs::fillet_the_arc_top_edge_and_the_front_upright_at_the_arc`. The arc's
/// top edge and the front upright at the arc meet at the same corner, with the front's top edge
/// sharp: again the body is each alone less the corner both take (integrated; SolidCraft's
/// 0.682379). The upright first, then the arc as a feature of its own, SolidCraft leaves out.
#[test]
fn fillet_the_arc_top_edge_and_the_front_upright_at_the_arc() {
    let body = part();
    let overlap = corner_volume(|x, y, z| off_arc(x, y, z) && off_upright(x, y, z));
    let want = alone(&body, arc_top(), true) + alone(&body, fu(), true) - overlap;
    let a = fillet(&body, &[arc_top()], 2.0).unwrap();
    takes(
        &body,
        fillet(&a, &[fu()], 2.0),
        want,
        0.06,
        "arc, then the upright",
    );
    takes(
        &body,
        fillet(&body, &[arc_top(), fu()], 2.0),
        want,
        0.06,
        "together",
    );
    takes(
        &body,
        fillet(&body, &[fu(), arc_top()], 2.0),
        want,
        0.06,
        "together, the other way",
    );
}

/// `issue_851_tests.rs::fillet_the_three_edges_at_the_arcs_front_corner`. The three edges at
/// the arc's front corner end in a sphere of the rounds' radius: the body's six faces, the three
/// rounds and the sphere's patch. What they take off: each alone less what it takes about the
/// corner, plus what no ball inside the part reaches there (integrated; SolidCraft's 67.05).
#[test]
fn fillet_the_three_edges_at_the_arcs_front_corner() {
    let body = part();
    let want = alone(&body, tf(), true) - corner_volume(off_long) + alone(&body, arc_top(), true)
        - corner_volume(off_arc)
        + alone(&body, fu(), true)
        - corner_volume(off_upright)
        + corner_volume(off_all_three);
    for (name, picks) in [
        ("as picked", [tf(), arc_top(), fu()]),
        ("another order", [fu(), tf(), arc_top()]),
        ("a third", [arc_top(), fu(), tf()]),
    ] {
        let n = takes(&body, fillet(&body, &picks, 2.0), want, 0.12, name);
        assert_eq!(n, 10, "{name}");
    }
}

/// `issue_851_tests.rs::unfilleted_knife_edge_input_has_a_closed_display_plan` (#1263). The
/// input itself, each way it is built: its exact volume is the rectangle and the corner the
/// circle leaves, and it checks clean. (SolidCraft's display mesh and its chord bound are the
/// app's; the solid is the kernel's.)
#[test]
fn unfilleted_knife_edge_input_has_a_closed_display_plan() {
    let want = HEIGHT * ((TIP_X - R_WALL) * R_WALL + R_WALL * R_WALL * (1.0 - PI / 4.0));
    close_abs(want, arc_part_volume(), 1e-9, "the two closed forms");
    for (name, body) in parts() {
        full_clean(&body, name);
        close_abs(vol(&body), want, 1e-9 * want, name);
    }
}

/// `issue_851_tests.rs::a_corner_failure_of_a_huge_round_is_too_large_and_a_reduced_one_builds`.
/// A round of radius 1000 on the three edges at the arc's front corner is refused as too large.
/// Where scx names a size that fits, that size builds (SolidCraft's `fit: reduce` search found
/// one between 2 and 10).
#[test]
fn a_corner_failure_of_a_huge_round_is_too_large_and_a_reduced_one_builds() {
    let body = part();
    let picks = [tf(), arc_top(), fu()];
    match fillet(&body, &picks, 1000.0) {
        Err(InsertError::TooLarge { fits, .. }) => {
            assert!(fits > 0.0 && fits < 10.0, "fits {fits}");
            let made = fillet(&body, &picks, fits).unwrap_or_else(|e| panic!("at {fits}: {e:?}"));
            full_clean(&made, "the size that fits");
        }
        Err(e) => assert_eq!(
            e.kind(),
            scx_num::error::ErrorKind::Refused,
            "refused, not failed: {e:?}"
        ),
        Ok(b) => panic!("a round of 1000 built: {} faces", faces(&b)),
    }
}

/// Area a round of radius `r` wider than the wall takes off the part's section (row PF4426):
/// the ball off the plane `y = 0` on the wall's side, outside the wall's circle (centre
/// `(TIP_X - sqrt(4 R r), -r)`, `R + r` from the wall's axis), its contact on the wall past
/// the wall's face, so the round is cut by the front face `y = -R` (and past `r = TIP_X² / 4R`
/// by the end face `x = 0` too). What stays is the section under the round's arc.
fn kept_area(r: f64) -> f64 {
    let cx = TIP_X - (4.0 * R_WALL * r).sqrt();
    let reach = (r * r - (r - R_WALL) * (r - R_WALL)).sqrt();
    // the integral of `sqrt(r² - u²)` from 0 to `u`
    let f = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r));
    let from = (-cx).max(0.0);
    R_WALL * cx.max(0.0) + f(reach) - f(from) - (r - R_WALL) * (reach - from)
}

/// Row PF4426 (SolidCraft's `knife_edge_sizes_never_panic` at 40, sc-calls case
/// `blend_with-bded18ac83dc`). A round wider than the wall (past 21) continues the wall past
/// its face, as the pin's `continued_surface` does, and is cut where it meets the front face
/// (the crease trim): one face fewer than a round that stays on the wall, the wall taken
/// whole; past 46.0 (`TIP_X² / 4R`) the round also takes the plane's face and runs out of the
/// end face. Volumes are [`kept_area`]'s, which the pin's equal to 1e-9 (6144.955871533 at
/// 40). At 1000 nothing is kept, refused as too large naming the wall's fit as the pin does.
#[test]
fn a_round_wider_than_the_wall_runs_on_past_it_and_is_cut_at_the_front() {
    for (name, body) in parts() {
        for (r, want) in [(25.0, 6), (40.0, 6), (46.0, 6), (47.0, 5), (100.0, 5)] {
            let how = format!("{name} r={r}");
            let made = fillet(&body, &[knife()], r).unwrap_or_else(|e| panic!("{how}: {e:?}"));
            full_clean(&made, &how);
            assert_eq!(faces(&made), want, "{how}: faces");
            close_abs(vol(&made), HEIGHT * kept_area(r), 1e-6, &how);
        }
        match fillet(&body, &[knife()], 1000.0) {
            Err(InsertError::TooLarge { fits, .. }) => close_abs(fits, 20.99, 1e-9, name),
            other => panic!("{name} r=1000: {:?}", other.map(|b| faces(&b))),
        }
    }
}

/// The edge between the front's r 2 round and the arc wall, on `rounded` (the part with its
/// front top edge rounded r 2): the edge nearest SolidCraft's pick on it.
fn round_wall_edge(rounded: &Brep) -> scx_brep::EdgeId {
    use scx_num::budget::{Budget, Stop};
    let q = p3(
        41.174_866_883_630_82,
        -20.413_218_067_968_56,
        9.415_188_112_149_071,
    );
    let edges = crate::sc::pick_edges(rounded, q);
    let near = scx_bodyq::closest_to_point(
        rounded,
        &[],
        &edges,
        q,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    let scx_brep::Entity::Edge(e) = near.member else {
        panic!("{:?}", near.member)
    };
    e
}

/// Row PF5355: the knife of
/// [`a_ball_nearly_as_wide_as_the_round_it_rolls_on_builds_and_at_the_round_is_refused`]
/// under `Proofs::Prove`. PF5143's seam-ball route (the cylinder pair bounded, the seamed
/// run's unread crossing and its stall's far-end crossings read) is the caller's Sample only,
/// so Prove keeps the edge's plane and refuses as before PF5143: at 1.95 the overflow onto the
/// round's curved edge, at 1.99 a station the certified march does not prove. solidcore builds
/// both (open: a certified march that does not floor over the round's still tail); this test
/// changes when Prove builds them.
#[test]
fn under_prove_the_knife_keeps_the_edge_plane() {
    let rounded = fillet(&part(), &[tf()], 2.0).unwrap();
    let e = round_wall_edge(&rounded);
    match super::blend(&rounded, &[super::round_ask(vec![e], 1.95)]) {
        Err(InsertError::Unrolled {
            why: scx_blend::RollWhy::NotLine { .. },
            ..
        }) => {}
        got => panic!("1.95: {:?}", got.map(|b| faces(&b))),
    }
    match super::blend(&rounded, &[super::round_ask(vec![e], 1.99)]) {
        Err(InsertError::Plan(scx_blend::PlanError::Trace {
            cause: scx_blend::TraceError::Station { .. },
            ..
        })) => {}
        got => panic!("1.99: {:?}", got.map(|b| faces(&b))),
    }
}

/// `issue_851_tests.rs::a_ball_as_wide_as_the_round_it_rolls_on_is_refused_saying_why` (row
/// PF5143). The front's top edge rounded r 2, then the edge between that round and the arc
/// wall rounded at nearly the round's radius: the ball's centre stays within `2 - r` of the
/// round's axis, so the edge's own normal planes near its top end hold no ball on the round
/// and the wall, and the run starts at the seam ball where the round's rail reaches the top
/// face (tangent to the round there) and rolls on over it to the End. It is asked under SolidCraft's
/// proofs (`Proofs::Sample`; the certified march at 1.99 stalls on the round's still tail
/// and is refused as such). solidcore builds 1.95, 1.98 and 1.99, taking off 1.892797608,
/// 1.943143357 and 1.960018580 (1.98 is not asked again here); scx takes the same,
/// within the blend's fitted surface's bound: the approximation tolerance over a bound on
/// the faces' area (the ball's sphere and the round's quarter over the ball's width). At the
/// round's own radius the ball's centre is fixed on the axis and no round ends at the edge's
/// top end: refused as a collapsed offset, naming a radius below 2 that builds (solidcore
/// names 1.96, also below the 1.99 it builds; scx names the one its fit build proves).
/// Past solidcore, 1.999 builds too (solidcore refuses it).
#[test]
fn a_ball_nearly_as_wide_as_the_round_it_rolls_on_builds_and_at_the_round_is_refused() {
    let rounded = fillet(&part(), &[tf()], 2.0).unwrap();
    let e = round_wall_edge(&rounded);
    let approx = rounded.resolution().approx().mm();
    for (r, pin) in [(1.95, 1.892_797_608), (1.99, 1.960_018_580)] {
        let tol = approx * (4.0 * PI * r * r + PI * r);
        let how = format!("r {r}");
        let made = super::blend_sampled(&rounded, &[super::round_ask(vec![e], r)]);
        let made = made.unwrap_or_else(|e| panic!("{how}: {e:?}"));
        super::full_clean_sampled(&made, &how);
        let removed = vol(&rounded) - vol(&made);
        assert!(
            (removed - pin).abs() < tol,
            "{how}: removed {removed}, expected {pin}"
        );
    }
    // past solidcore (docs/12 `ball-near-round-radius-refused-continuing-into-the-upright`):
    // at 1.999 it refuses the round as running on into the front's upright; scx builds it
    // clean, its removal on the trend of solidcore's own (1.674 to 1.687 per mm from 1.95 to
    // 1.99, growing): more than at 1.99 and less than 1.99's plus 0.009 mm at 1.7 per mm
    let made = super::blend_sampled(&rounded, &[super::round_ask(vec![e], 1.999)]);
    let made = made.unwrap_or_else(|e| panic!("r 1.999: {e:?}"));
    super::full_clean_sampled(&made, "r 1.999");
    let removed = vol(&rounded) - vol(&made);
    assert!(
        removed > 1.960_018_580 && removed < 1.960_018_580 + 0.009 * 1.7,
        "r 1.999 removed {removed}"
    );
    match super::blend_sampled(&rounded, &[super::round_ask(vec![e], 2.0)]) {
        Err(InsertError::Plan(scx_blend::PlanError::Trace {
            cause: scx_blend::TraceError::OffsetCollapses { fits, .. },
            ..
        })) => assert!(fits > 1.9 && fits < 2.0, "names {fits}"),
        got => panic!("{:?}", got.map(|b| faces(&b))),
    }
}
