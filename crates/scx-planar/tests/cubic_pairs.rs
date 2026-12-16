// Written for solidcorex. Apache-2.0.
//! Crossings of two Bézier curves, and of a Bézier and a flat conic arc (PF4894), against
//! closed forms: two parabolas through each other, a wave and its mirror (a crossing at the
//! halving point and two exact corners), a wave over its own first half (one shared
//! stretch), the wave's two halves (one tangent joint), two parabolas leaving one point
//! along one tangent (an exact double meet), a cubic through a flat conic, and two cubics on
//! one line (pending).
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::error::ErrorKind;
use scx_num::fmath::hypot;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{CrossError, Crossings, Curve2, Overlap, Pending, crossings, crossings_under};

const RES: f64 = 1e-6;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(RES)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn bezier(points: &[Point2]) -> Curve2 {
    Curve2::Bezier {
        points: points.to_vec(),
        weights: vec![1.0; points.len()],
    }
}

fn cross(a: &Curve2, b: &Curve2) -> Crossings {
    crossings(a, b, res(), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn dist(a: Point2, b: Point2) -> f64 {
    hypot(a.x - b.x, a.y - b.y)
}

/// `(a, b)` and `(b, a)` give the same meets and stretches, brackets swapped.
fn symmetric(a: &Curve2, b: &Curve2) -> Crossings {
    let c = cross(a, b);
    let mut s = cross(b, a);
    for m in &mut s.meets {
        core::mem::swap(&mut m.a, &mut m.b);
    }
    s.meets
        .sort_by(|x, y| x.a[0].total_cmp(&y.a[0]).then(x.a[1].total_cmp(&y.a[1])));
    assert_eq!(c.meets.len(), s.meets.len(), "{c:?} {s:?}");
    for (x, y) in c.meets.iter().zip(&s.meets) {
        assert_eq!(
            (x.a, x.b, x.multiplicity, x.exact),
            (y.a, y.b, y.multiplicity, y.exact)
        );
    }
    assert_eq!(c.overlaps.len(), s.overlaps.len(), "{c:?} {s:?}");
    c
}

/// `y = x^2` over `[0, 1]`, raised to a cubic.
fn cup() -> Curve2 {
    bezier(&[
        p(0.0, 0.0),
        p(1.0 / 3.0, 0.0),
        p(2.0 / 3.0, 1.0 / 3.0),
        p(1.0, 1.0),
    ])
}

/// `y = 1 - x^2` over `[0, 1]`, raised to a cubic.
fn cap() -> Curve2 {
    bezier(&[
        p(0.0, 1.0),
        p(1.0 / 3.0, 1.0),
        p(2.0 / 3.0, 2.0 / 3.0),
        p(1.0, 0.0),
    ])
}

/// `x = 3 t`, `y = 6 t (1 - t) (1 - 2 t)`.
fn wave() -> Curve2 {
    bezier(&[p(0.0, 0.0), p(1.0, 2.0), p(2.0, -2.0), p(3.0, 0.0)])
}

/// The wave over `t` in `[0, 1/2]` and `[1/2, 1]` (de Casteljau at 1/2, exact).
fn halves() -> (Curve2, Curve2) {
    (
        bezier(&[p(0.0, 0.0), p(0.5, 1.0), p(1.0, 0.5), p(1.5, 0.0)]),
        bezier(&[p(1.5, 0.0), p(2.0, -0.5), p(2.5, -1.0), p(3.0, 0.0)]),
    )
}

#[test]
fn two_parabolas_as_cubics_cross_once() {
    // x^2 = 1 - x^2: x = 1 / sqrt 2, y = 1/2, at t = x on both.
    let x = core::f64::consts::FRAC_1_SQRT_2;
    let c = symmetric(&cup(), &cap());
    assert!(c.overlaps.is_empty(), "{c:?}");
    assert_eq!(c.meets.len(), 1, "{c:?}");
    let m = c.meets[0];
    assert_eq!((m.multiplicity, m.exact), (1, true), "{m:?}");
    assert!(dist(m.at, p(x, 0.5)) <= 2.0 * RES, "{m:?}");
    assert!(m.a[0] <= x + RES && x - RES <= m.a[1], "{m:?}");
    assert!(m.b[0] <= x + RES && x - RES <= m.b[1], "{m:?}");
}

#[test]
fn a_wave_and_its_mirror_meet_at_both_ends_and_cross_at_the_halving_point() {
    let mirror = bezier(&[p(0.0, 0.0), p(1.0, -2.0), p(2.0, 2.0), p(3.0, 0.0)]);
    let c = symmetric(&wave(), &mirror);
    assert!(c.overlaps.is_empty(), "{c:?}");
    assert_eq!(c.meets.len(), 3, "{c:?}");
    let [first, middle, last] = [c.meets[0], c.meets[1], c.meets[2]];
    // corners: the end tangents (1, 2) and (1, -2) are not parallel
    assert_eq!(
        (first.a, first.b, first.multiplicity, first.exact),
        ([0.0, 0.0], [0.0, 0.0], 1, true)
    );
    assert_eq!(
        (last.a, last.b, last.multiplicity, last.exact),
        ([1.0, 1.0], [1.0, 1.0], 1, true)
    );
    // the crossing at t = 1/2 on both, the halving point of either range
    assert_eq!((middle.multiplicity, middle.exact), (1, true), "{middle:?}");
    assert!(middle.a[0] <= 0.5 && 0.5 <= middle.a[1], "{middle:?}");
    assert!(middle.b[0] <= 0.5 && 0.5 <= middle.b[1], "{middle:?}");
    assert!(dist(middle.at, p(1.5, 0.0)) <= RES, "{middle:?}");
}

#[test]
fn a_wave_over_its_own_first_half_is_one_stretch() {
    let (half, _) = halves();
    let c = symmetric(&wave(), &half);
    assert!(c.meets.is_empty(), "{c:?}");
    assert_eq!(c.overlaps.len(), 1, "{c:?}");
    let o = c.overlaps[0];
    assert_eq!(o.a[0], 0.0, "{o:?}");
    assert!((o.a[1] - 0.5).abs() <= RES, "{o:?}");
    assert_eq!(o.b, [0.0, 1.0], "{o:?}");
    // the half reversed runs the other way
    let Curve2::Bezier {
        mut points,
        weights,
    } = half
    else {
        unreachable!()
    };
    points.reverse();
    let c = cross(&wave(), &Curve2::Bezier { points, weights });
    assert_eq!(c.overlaps.len(), 1, "{c:?}");
    assert_eq!(c.overlaps[0].b, [1.0, 0.0], "{c:?}");
}

#[test]
fn the_two_halves_of_a_wave_meet_once_at_their_tangent_joint() {
    let (first, second) = halves();
    let c = symmetric(&first, &second);
    assert!(c.overlaps.is_empty(), "{c:?}");
    assert_eq!(c.meets.len(), 1, "{c:?}");
    let m = c.meets[0];
    // one carrier: the contact is of higher order than 2, so 2 is not the exact count
    assert_eq!(
        (m.a, m.b, m.multiplicity, m.exact),
        ([1.0, 1.0], [0.0, 0.0], 2, false)
    );
    assert_eq!(m.at, p(1.5, 0.0));
}

#[test]
fn two_parabolas_leaving_one_point_along_one_tangent_are_one_double_meet() {
    // y = x^2 and y = 2 x^2 from the origin: tangent there, curvatures 2 and 4, apart
    // elsewhere.
    let steep = bezier(&[
        p(0.0, 0.0),
        p(1.0 / 3.0, 0.0),
        p(2.0 / 3.0, 2.0 / 3.0),
        p(1.0, 2.0),
    ]);
    let c = symmetric(&cup(), &steep);
    assert!(c.overlaps.is_empty(), "{c:?}");
    assert_eq!(c.meets.len(), 1, "{c:?}");
    let m = c.meets[0];
    assert_eq!(
        (m.a, m.b, m.multiplicity, m.exact),
        ([0.0, 0.0], [0.0, 0.0], 2, true)
    );
}

#[test]
fn a_cubic_crosses_a_flat_conic() {
    // y = 1 - x^2 through y = x (the flat conic from (0, 0) to (2, 2)): x^2 + x = 1.
    let x = 0.5 * (5.0_f64.sqrt() - 1.0);
    let flat = Curve2::Conic {
        start: p(0.0, 0.0),
        apex: p(1.0, 1.0),
        end: p(2.0, 2.0),
        weight: 0.7,
    };
    let c = symmetric(&cap(), &flat);
    assert_eq!(c.meets.len(), 1, "{c:?}");
    let m = c.meets[0];
    assert_eq!((m.multiplicity, m.exact), (1, true), "{m:?}");
    assert!(dist(m.at, p(x, x)) <= 2.0 * RES, "{m:?}");
}

#[test]
fn two_cubics_on_one_line_wait() {
    let a = bezier(&[p(0.0, 0.0), p(1.0, 1.0), p(2.0, 2.0), p(3.0, 3.0)]);
    let b = bezier(&[p(1.0, 1.0), p(1.5, 1.5), p(3.0, 3.0), p(4.0, 4.0)]);
    let e = crossings(&a, &b, res(), &mut Budget::unlimited(), &Stop::new()).unwrap_err();
    assert_eq!(e, CrossError::Pending(Pending::BezierPair));
    assert_eq!(e.kind(), ErrorKind::Unsupported);
}

/// The seven pairs above, as `(a, b)`.
fn pairs() -> Vec<(&'static str, Curve2, Curve2)> {
    let (first, second) = halves();
    let (half, _) = halves();
    vec![
        ("cup/cap", cup(), cap()),
        (
            "wave/mirror",
            wave(),
            bezier(&[p(0.0, 0.0), p(1.0, -2.0), p(2.0, 2.0), p(3.0, 0.0)]),
        ),
        ("wave/half", wave(), half),
        ("halves", first, second),
        ("cup/steep", cup(), steep()),
        (
            "s1/s2",
            bezier(&[p(0.0, 0.0), p(1.0, 1.0), p(2.0, -1.0), p(3.0, 0.0)]),
            bezier(&[p(0.0, 0.25), p(1.0, -1.0), p(2.0, 1.25), p(3.0, -0.25)]),
        ),
        (
            "cap/flat",
            cap(),
            Curve2::Conic {
                start: p(0.0, 0.0),
                apex: p(1.0, 1.0),
                end: p(2.0, 2.0),
                weight: 0.7,
            },
        ),
    ]
}

/// `y = 2 x^2` over `[0, 1]`, raised to a cubic.
fn steep() -> Curve2 {
    bezier(&[
        p(0.0, 0.0),
        p(1.0 / 3.0, 0.0),
        p(2.0 / 3.0, 2.0 / 3.0),
        p(1.0, 2.0),
    ])
}

#[test]
fn the_pins_route_gives_the_same_meets_under_sample() {
    // PF4960: under Sample the pin's seeded search (global_curve_intersect) meets the pairs;
    // its meets are the certified ones, each within the resolution, with the same
    // multiplicities, and the answer owes CrossPairSeeded. Under Prove it owes nothing.
    for (name, a, b) in pairs() {
        for (x, y) in [(&a, &b), (&b, &a)] {
            let proved = cross(x, y);
            assert_eq!(proved.owed, None, "{name}");
            let sampled = crossings_under(
                Proofs::Sample,
                x,
                y,
                res(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(sampled.owed, Some(Owed::CrossPairSeeded), "{name}");
            assert_eq!(
                sampled.meets.len(),
                proved.meets.len(),
                "{name}: {sampled:?} {proved:?}"
            );
            for (s, c) in sampled.meets.iter().zip(&proved.meets) {
                assert!(dist(s.at, c.at) <= 2.0 * RES, "{name}: {s:?} {c:?}");
                assert_eq!(s.multiplicity, c.multiplicity, "{name}: {s:?} {c:?}");
                let near = |t: [f64; 2], r: [f64; 2]| r[0] - RES <= t[0] && t[1] <= r[1] + RES;
                assert!(near(s.a, c.a) && near(s.b, c.b), "{name}: {s:?} {c:?}");
            }
            // the seeded search may hand one stretch back in touching pieces where the pin
            // joins them (its merge_split_solutions); compared as joined
            let joined = joined(&sampled.overlaps);
            assert_eq!(
                joined.len(),
                proved.overlaps.len(),
                "{name}: {sampled:?} {proved:?}"
            );
            for (s, c) in joined.iter().zip(&proved.overlaps) {
                for (u, v) in s.a.iter().chain(&s.b).zip(c.a.iter().chain(&c.b)) {
                    assert!((u - v).abs() <= RES, "{name}: {s:?} {c:?}");
                }
            }
        }
    }
}

/// `overlaps` with each run of touching pieces (the next starting where the last ends, on both
/// curves) joined into one.
fn joined(overlaps: &[Overlap]) -> Vec<Overlap> {
    let mut sorted = overlaps.to_vec();
    sorted.sort_by(|x, y| x.a[0].total_cmp(&y.a[0]));
    let mut out: Vec<Overlap> = Vec::new();
    for x in sorted {
        match out.last_mut() {
            Some(last)
                if (last.a[1] - x.a[0]).abs() <= RES && (last.b[1] - x.b[0]).abs() <= RES =>
            {
                last.a[1] = x.a[1];
                last.b[1] = x.b[1];
            }
            _ => out.push(x),
        }
    }
    out
}

/// The most ranges the pairs at a tangent end may take: 89 (cup/steep) and 97 (halves) with
/// the tangent-end clearing, 361 and 185 halving down to the resolution without it.
const LIMIT: u64 = 150;

#[test]
fn the_pairs_at_a_tangent_end_stop_short_of_the_resolution() {
    // PF4960: two parabolas leaving one point along one tangent (curvatures 2 and 4), and the
    // two halves of one wave at their joint (leaving opposite ways): the pairs beside the end
    // are cleared of other meets a few halvings from it, not halved to the resolution there.
    let (first, second) = halves();
    for (a, b) in [(cup(), steep()), (first, second)] {
        let mut budget = Budget::unlimited();
        let c = crossings(&a, &b, res(), &mut budget, &Stop::new()).unwrap();
        assert_eq!(c.meets.len(), 1, "{c:?}");
        assert!(budget.used() <= LIMIT, "{} ranges", budget.used());
    }
}
