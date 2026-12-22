// Written for solidcorex. Apache-2.0.
//! The side of a face's far edge a rail falls on, in wedges whose stored numbers give no exact
//! length: the comparison with the slack is exact ([`Wedge::reaches`]).

#![allow(clippy::unwrap_used)]

use super::*;

const O: Point3 = Point3::ORIGIN;

/// The wedge of a round of `r` between the plane through the origin with normal `n0`, the rail's,
/// and the one through `o1` with normal `n1`, the rail toward `over`.
fn wedge(n0: Vec3, (o1, n1): (Point3, Vec3), r: f64, over: Vec3) -> Wedge {
    Wedge::between([(O, n0), (o1, n1)], (O, n0.cross(n1)), r, over).unwrap()
}

/// `x` and the doubles after it, `n` steps on.
fn up(x: f64, n: usize) -> f64 {
    (0..n).fold(x, |x, _| x.next_up())
}

/// t2's control. The normals `(0, 0, 1)` and `(0.6, 0.8, 0)` are perpendicular as stored, so the
/// setback is `r`; the face's far point at the origin lies `(6, 8) . n1 / |n1| = 10 - 9.9e-33`
/// deep. The rail is past it by `r - 10` to that, and the coordinates' rounding is `1.3323e-14`:
/// seven doubles past 10 (`1.2434e-14`) are the round as wide as the face, eight (`1.4211e-14`)
/// and twelve (`2.1316e-14`) are off it.
#[test]
fn a_turned_rail_past_its_edge_by_more_than_the_stored_rounding_is_off_the_face() {
    let left = |r: f64| {
        let n1 = Vec3::new(0.6, 0.8, 0.0);
        let other = (Point3::new(-6.0, -8.0, 0.0), n1);
        wedge(Vec3::new(0.0, 0.0, 1.0), other, r, Vec3::new(6.0, 8.0, 0.0)).left(O)
    };
    for steps in 0..=13 {
        let r = up(10.0, steps);
        let l = left(r);
        assert!((l.slack - 1.332_267_6e-14).abs() < 1e-20, "{l:?}");
        assert_eq!(l.on_face(), steps <= 7, "{steps} doubles past 10: {l:?}");
        // the depth's own enclosure holds the exact value
        assert!(l.depth.lo <= 10.0 - r && 10.0 - r <= l.depth.hi, "{l:?}");
    }
    assert!(left(10_f64.next_down()).on_face());
}

/// Whether `w` of plane 0 is reached within `slack` by the wedge's rail.
fn reached(g: &Wedge, w: Point3, slack: f64) -> bool {
    let [n0, n1] = &g.n;
    let [r0, r1] = [between(w, g.origins[0]), between(w, g.origins[1])];
    let from = dot(n0, n0)
        .mul(&dot(n1, &r1))
        .sub(&g.cosine.mul(&dot(n0, &r0)));
    // the quick reading, where it tells, is the squared-out one
    let over = g.over(&from, slack);
    let exact = over.exact();
    assert_eq!(over.near().unwrap_or(exact), exact);
    let on = g.reaches(&from, slack);
    assert_eq!(on, exact >= 0);
    on
}

/// A 3-4-5 wedge, every length whole: normals `(0, 0, 5)` and `(0, 4, 3)`, the round of 2 with
/// its setback 1 on the one side (`2 * 20 / (25 + 15)`) and 4 on the other (`2 * 20 / (25 - 15)`).
/// A deficit equal to the slack is on the face, and the doubles either side of it fall either side.
#[test]
fn a_deficit_of_exactly_the_slack_is_on_the_face_in_a_leaning_wedge() {
    for (setback, y) in [(1.0, 0.75), (4.0, 3.75)] {
        let g = wedge(
            Vec3::new(0.0, 0.0, 5.0),
            (O, Vec3::new(0.0, 4.0, 3.0)),
            2.0,
            Vec3::new(0.0, setback, 0.0),
        );
        let w = Point3::new(0.0, y, 0.0);
        assert!(reached(&g, w, 0.25), "{setback}");
        assert!(reached(&g, w, 0.25_f64.next_up()), "{setback}");
        assert!(!reached(&g, w, 0.25_f64.next_down()), "{setback}");
        // nothing over, and no slack asked
        let at = Point3::new(0.0, setback, 0.0);
        assert!(reached(&g, at, 0.0), "{setback}");
        let short = Point3::new(0.0, setback.next_down(), 0.0);
        assert!(!reached(&g, short, 0.0), "{setback}");
    }
}

/// A leaning wedge as stored, `(0, 0, 1)` and `(0, 0.8, 0.6)`, whose second normal is no unit: the
/// deficit `r (|n1| -+ 0.6) / 0.8 - y`, evaluated apart to 80 digits, lies between two
/// neighbouring doubles, and the side turns between those two.
#[test]
fn a_leaning_rail_changes_side_between_the_doubles_about_its_deficit() {
    for (r, setback, y, under) in [
        (3.0, 1.5, 0.99, 0.51),
        (3.0, 1.5, 0.7, 0.8),
        (3.0, 6.0, 5.9, 0.099_999_999_999_999_31),
        (0.1, 0.05, 0.03, 0.020_000_000_000_000_004),
    ] {
        let g = wedge(
            Vec3::new(0.0, 0.0, 1.0),
            (O, Vec3::new(0.0, 0.8, 0.6)),
            r,
            Vec3::new(0.0, setback, 0.0),
        );
        let w = Point3::new(0.0, y, 0.0);
        assert!(!reached(&g, w, under), "r {r} y {y}");
        assert!(reached(&g, w, under.next_up()), "r {r} y {y}");
    }
}

/// Sums of square roots that cancel exactly, which no enclosure tells from their neighbours:
/// `3 sqrt(2) - sqrt(18)`, and `6 + 5 sqrt(2) - sqrt(2) (5 + 3 sqrt(2))`.
#[test]
fn a_sum_of_roots_that_cancels_is_zero() {
    let of = Expansion::of;
    let roots =
        |p: f64, q: f64, r: f64| sign_with_roots(&of(p), [&of(q), &of(2.0)], [&of(r), &of(18.0)]);
    assert_eq!(roots(0.0, 3.0, -1.0), 0);
    assert_eq!(roots(0.0, 3.0_f64.next_down(), -1.0), -1);
    assert_eq!(roots(1e-300, 3.0, -1.0), 1);
    assert_eq!(roots(-1e-300, 3.0, -1.0), -1);
    assert_eq!(roots(5.0, -3.0, -1.0), -1);
    // 6 + 5 sqrt(2) - sqrt(2) (5 + 3 sqrt(2))
    let over = |p: f64| Over {
        p: of(p),
        q: of(5.0),
        u: of(-5.0),
        v: of(-3.0),
        a: of(2.0),
        b: of(2.0),
        s: of(2.0),
    };
    assert_eq!(over(6.0).exact(), 0);
    assert_eq!(over(6.0_f64.next_up()).exact(), 1);
    assert_eq!(over(6.0_f64.next_up()).near(), Some(1));
    assert_eq!(over(6.0_f64.next_down()).near(), Some(-1));
}
