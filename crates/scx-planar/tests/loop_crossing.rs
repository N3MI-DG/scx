// Written for solidcorex. Apache-2.0.
//! A closed loop proved to cross itself ([`loop_crossing`]), against closed forms: four lines
//! with their corners out of order, the square of concave arcs whose neighbours cross past the
//! sag `10 (sqrt 2 - 1)` in each form a side can have, a cubic that crosses itself, and what is
//! no crossing: a corner on a side, and the cusps between circles that touch.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{LoopCrossing, Segment, loop_crossing};

const RES: f64 = 1e-5;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn asked(segments: &[Segment]) -> LoopCrossing {
    let res = Resolution::new(Length::from_mm(RES)).unwrap();
    loop_crossing(segments, res, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The two segments proved to cross, `None` where nothing is found; unresolved is neither.
fn found(segments: &[Segment]) -> Option<[usize; 2]> {
    match asked(segments) {
        LoopCrossing::NoneFound => None,
        LoopCrossing::Crosses { segments, .. } => Some(segments),
        other @ LoopCrossing::Unresolved { .. } => panic!("{other:?}"),
    }
}

/// The loop turned by `t` about the origin and moved by (3, 7), each number rounded there.
fn turned(loop_: &[Segment], t: f64) -> Vec<Segment> {
    let (s, c) = fmath::sin_cos(t);
    let at = |q: Point2| p(3.0 + c * q.x - s * q.y, 7.0 + s * q.x + c * q.y);
    let moved = |side: &Segment| match *side {
        Segment::Line { start, end } => Segment::line(at(start), at(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(at(centre), at(start), at(end), sense),
        // What a conic of weight below 1 is held as.
        Segment::Ellipse {
            centre,
            major: m,
            ratio,
            start,
            end,
            sense,
        } => {
            let major = Vec2::new(c * m.x - s * m.y, s * m.x + c * m.y);
            Segment::ellipse(at(centre), major, ratio, [at(start), at(end)], sense)
        }
        Segment::Cubic { start, c1, c2, end } => Segment::cubic(at(start), at(c1), at(c2), at(end)),
        Segment::Bezier(b) => {
            let q: Vec<Point2> = b.controls().iter().map(|&q| at(q)).collect();
            Segment::bezier(&q).unwrap()
        }
        _ => panic!("no such side here"),
    };
    loop_.iter().map(moved).collect()
}

/// The loop drawn the other way round.
fn reversed(loop_: &[Segment]) -> Vec<Segment> {
    loop_.iter().rev().map(Segment::reversed).collect()
}

fn lines(at: &[(f64, f64)]) -> Vec<Segment> {
    let to = at.iter().cycle().skip(1);
    let side = |(a, b): (&(f64, f64), &(f64, f64))| Segment::line(p(a.0, a.1), p(b.0, b.1));
    at.iter().zip(to).map(side).collect()
}

/// How a side of [`concave`] is written.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Form {
    Arc,
    /// The same arc as a rational quadratic.
    Conic,
    /// The cubic with the arc's ends, end tangents and middle.
    Cubic,
    /// That cubic at degree 5.
    Quintic,
}

const FORMS: [Form; 4] = [Form::Arc, Form::Conic, Form::Cubic, Form::Quintic];

/// The 20 x 20 square whose sides sag in by `sag` at their middles, each leaving its corner at
/// `2 atan(sag / 10)` to the side of the square. Neighbours are mirror images in the corner's
/// diagonal, so they cross exactly where that angle is past 45 degrees: `sag > 10 (sqrt 2 - 1)`.
fn concave(sag: f64, form: Form) -> Vec<Segment> {
    let r = (100.0 + sag * sag) / (2.0 * sag);
    let half = 2.0 * fmath::atan(sag / 10.0);
    let rise = 4.0 * sag / 3.0;
    let run = rise / fmath::tan(half);
    let turn = |k: usize, x: f64, y: f64| match k {
        0 => p(x, y),
        1 => p(-y, x),
        2 => p(-x, -y),
        _ => p(y, -x),
    };
    let side = |k: usize| {
        let (a, b) = (turn(k, -10.0, -10.0), turn(k, 10.0, -10.0));
        let (c, d) = (
            turn(k, -10.0 + run, -10.0 + rise),
            turn(k, 10.0 - run, -10.0 + rise),
        );
        match form {
            Form::Arc => Segment::arc(turn(k, 0.0, -10.0 + sag - r), a, b, Sense::Reversed),
            Form::Conic => {
                let apex = turn(k, 0.0, -10.0 + 10.0 * fmath::tan(half));
                Segment::conic(a, apex, b, fmath::cos(half)).unwrap()
            }
            Form::Cubic => Segment::cubic(a, c, d, b),
            Form::Quintic => {
                let up = |q: &[Point2]| {
                    let n = q.len() as f64;
                    let mut out = vec![q[0]];
                    for i in 1..q.len() {
                        let t = i as f64 / n;
                        out.push(q[i] + (q[i - 1] - q[i]) * t);
                    }
                    out.push(q[q.len() - 1]);
                    out
                };
                Segment::bezier(&up(&up(&[a, c, d, b]))).unwrap()
            }
        }
    };
    (0..4).map(side).collect()
}

#[test]
fn lines_with_their_corners_out_of_order_cross() {
    let square = [(-10.0, -10.0), (10.0, -10.0), (10.0, 10.0), (-10.0, 10.0)];
    assert_eq!(found(&lines(&square)), None);
    // The second side and the fourth cross at (0, 10/3).
    let bow = [(-10.0, -10.0), (10.0, -10.0), (-5.0, 10.0), (5.0, 10.0)];
    assert_eq!(found(&lines(&bow)), Some([1, 3]));
}

/// Both sides of `10 (sqrt 2 - 1) = 4.142136`, in every form. Past it the neighbours cross at
/// `2 r sin(a)` from the corner, `a` the angle past the diagonal: 3.1e-4 at 4.1422, 0.0042 at
/// 4.143, 0.038 at 4.15 (all within the corner's reach, where a region lets them pass).
#[test]
fn neighbours_past_the_diagonal_cross_in_every_form() {
    for form in FORMS {
        for sag in [2.0, 4.1, 4.14, 4.142, 4.1421] {
            assert_eq!(found(&concave(sag, form)), None, "{form:?} at {sag}");
        }
        for sag in [4.1422, 4.143, 4.15, 4.16, 4.2, 5.0, 7.0] {
            let got = found(&concave(sag, form));
            assert_eq!(got, Some([0, 1]), "{form:?} at {sag}");
        }
    }
}

/// The same, turned and drawn the other way round. The strip between the sides at 4.1422 is
/// 3.1e-4 long and 3e-9 wide, a hundred thousand times what the turning rounds.
#[test]
fn turning_or_reversing_the_square_changes_nothing() {
    for form in FORMS {
        for k in 0..12 {
            let t = f64::from(k) * 0.55;
            for (sag, crosses) in [(4.142, false), (4.1422, true), (4.2, true)] {
                let square = turned(&concave(sag, form), t);
                let what = format!("{form:?} at {sag}, turned {t}");
                let first = crosses.then_some([0, 1]);
                assert_eq!(found(&square), first, "{what}");
                assert_eq!(found(&reversed(&square)), first, "{what}, reversed");
            }
        }
    }
}

/// The gap between three circles of radius 10 that touch, their centres turned by `t`, in two
/// forms; its three corners are cusps. `off` moves the first circle's centre, or the first
/// conic's middle point, by so much towards the second circle (away from it when negative), as
/// drawing it to a few digits does; the corners stay.
///
/// Then every number is rounded to `digits` decimals.
fn gap(t: f64, form: Form, off: f64, digits: Option<i32>) -> Vec<Segment> {
    let round = |q: Point2| {
        digits.map_or(q, |digits| {
            let k = fmath::powi(10.0, digits);
            p((q.x * k).round() / k, (q.y * k).round() / k)
        })
    };
    let centre = |i: usize| {
        let t = t + core::f64::consts::TAU / 3.0 * i as f64;
        let r = 20.0 / 3.0_f64.sqrt();
        p(3.0 + r * fmath::cos(t), 7.0 + r * fmath::sin(t))
    };
    let mid = |a: Point2, b: Point2| a + (b - a) * 0.5;
    let toward = (centre(1) - centre(0)) * (off / 20.0);
    // Arc `i` lies on circle `i`, between its touches with the one before and the one after.
    let side = |i: usize| {
        let c = centre(i);
        let (a, b) = (mid(c, centre((i + 2) % 3)), mid(c, centre((i + 1) % 3)));
        let (a, b) = (round(a), round(b));
        let by = if i == 0 { toward } else { toward * 0.0 };
        match form {
            Form::Arc => Segment::arc(round(c + by), a, b, Sense::Reversed),
            // The tangents at both ends pass through the middle of the gap.
            Form::Conic => {
                let apex = round(p(3.0, 7.0) + by);
                Segment::conic(a, apex, b, 3.0_f64.sqrt() / 2.0).unwrap()
            }
            _ => panic!("{form:?}"),
        }
    };
    (0..3).map(side).collect()
}

fn crosses(got: LoopCrossing) -> bool {
    matches!(got, LoopCrossing::Crosses { .. })
}

/// A cusp is a profile's corner, whichever side of touching its numbers fall. Two circles of
/// radius 10 drawn `d` too close cross `sqrt(10 d)` from where they touch, past the resolution
/// from `d` = 1e-11 on; closed at the corner, as here and in a loft, they cross within a few `d`
/// of it, as the conics do, which pass through it.
#[test]
fn a_cusp_drawn_either_side_of_touching_does_not_cross() {
    for form in [Form::Arc, Form::Conic] {
        for k in 0..24 {
            let t = f64::from(k) * 0.1;
            for d in [0.0, 1e-14, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6] {
                for off in [d, -d] {
                    let gap = gap(t, form, off, None);
                    for (gap, way) in [(reversed(&gap), "reversed"), (gap, "as drawn")] {
                        let got = asked(&gap);
                        assert!(!crosses(got), "{form:?} {t} off {off} {way}: {got:?}");
                    }
                }
            }
            for digits in 5..=14 {
                let got = asked(&gap(t, form, 0.0, Some(digits)));
                assert!(!crosses(got), "{form:?} {t}, {digits} digits: {got:?}");
            }
        }
    }
}

/// Two circles of radius 1000 that touch at the origin, each drawn 10 along from there and closed
/// by a line. The upper one's far end is off its circle by `d`, which tilts it at the cusp by
/// about `d / 10`, so as the loop is closed the two cross again about `100 d` from it, far past
/// the resolution (or part, for the other sign). The arc's two radii differ by `d`, and the strip
/// between the sides is thinner than that by far: unresolved, and no crossing.
#[test]
fn a_flat_cusp_drawn_to_a_few_digits_is_unresolved() {
    let r = 1000.0;
    let y = r - f64::sqrt(r * r - 100.0);
    let cusp = |d: f64| {
        let (o, up, down) = (p(0.0, 0.0), p(10.0, y + d), p(10.0, -y));
        vec![
            Segment::arc(p(0.0, r), up, o, Sense::Reversed),
            Segment::arc(p(0.0, -r), o, down, Sense::Reversed),
            Segment::line(down, up),
        ]
    };
    let mut unresolved = 0;
    for k in 0..12 {
        let t = f64::from(k) * 0.55;
        for d in [0.0, 1e-12, 1e-9, 3e-7, 1e-6, 3e-6] {
            for d in [d, -d] {
                let loop_ = turned(&cusp(d), t);
                for loop_ in [reversed(&loop_), loop_] {
                    match asked(&loop_) {
                        LoopCrossing::NoneFound => {}
                        LoopCrossing::Unresolved { at: Some(at), .. } => {
                            // The corner, turned and moved.
                            let far = at.distance(p(3.0, 7.0));
                            assert!(far > RES && far < 400.0 * d.abs(), "{d} {t}: {far}");
                            unresolved += 1;
                        }
                        other => panic!("{d} {t}: {other:?}"),
                    }
                }
            }
        }
    }
    // One sign of the three largest, both ways round, at every turn.
    assert_eq!(unresolved, 12 * 2 * 3);
}

/// Joints left open by `gap` leave the sides unsure by as much. At 4.1422 the strip between
/// them is 3e-9 wide, so 1e-6 leaves the crossing unsettled, and it is said where; at 4.2 the
/// strip is 1e-3 wide and the crossing stands.
#[test]
fn an_open_joint_unsettles_only_a_shallow_crossing() {
    let open = |sag: f64, form: Form, gap: f64| {
        let mut square = concave(sag, form);
        // Outward along the side that starts at the corner.
        for (side, to) in square
            .iter_mut()
            .zip([(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)])
        {
            match side {
                Segment::Arc { end, .. }
                | Segment::Ellipse { end, .. }
                | Segment::Cubic { end, .. } => *end += Vec2::new(to.0, to.1) * gap,
                other => panic!("{other:?}"),
            }
        }
        square
    };
    for form in [Form::Arc, Form::Conic, Form::Cubic] {
        assert!(crosses(asked(&open(4.1422, form, 0.0))), "{form:?}");
        match asked(&open(4.1422, form, 1e-6)) {
            LoopCrossing::Unresolved {
                segments: [0, 1],
                at: Some(at),
            } => assert!(at.distance(p(10.0, -10.0)) < 0.1, "{form:?}: {at:?}"),
            other => panic!("{form:?}: {other:?}"),
        }
        assert_eq!(found(&open(4.2, form, 1e-6)), Some([0, 1]), "{form:?}");
    }
}

/// The cubic turns past a half turn, so it is halved, at (7.5, 5); the line through that very
/// point crosses it there.
#[test]
fn a_crossing_where_a_cubic_is_halved_is_found() {
    let bulge = Segment::cubic(p(0.0, 0.0), p(10.0, -1.0), p(10.0, 11.0), p(0.0, 10.0));
    let to = |end: f64| {
        let at = [
            p(0.0, 10.0),
            p(5.0, 5.0),
            p(end, 5.0),
            p(end, -5.0),
            p(0.0, -5.0),
            p(0.0, 0.0),
        ];
        let lines = at.windows(2).map(|w| Segment::line(w[0], w[1]));
        [bulge].into_iter().chain(lines).collect::<Vec<_>>()
    };
    assert_eq!(found(&to(10.0)), Some([0, 2]));
}

/// The cubic `(1, 0), (-2, 3), (3, 3), (0, 0)`, closed by a line, crosses itself:
/// `x = 1 - 9 t + 24 t² - 16 t³`, `y = 9 t (1 - t)`, equal at `t` and `1 - t` where
/// `(1 - 2 t) (1 - 16 t (1 - t)) = 0`, so at `t = (1 -+ sqrt(3/4)) / 2`. With its controls
/// uncrossed it does not.
#[test]
fn a_cubic_that_crosses_itself_is_named_twice() {
    let closed = |c1: Point2, c2: Point2| {
        let (a, b) = (p(1.0, 0.0), p(0.0, 0.0));
        [Segment::cubic(a, c1, c2, b), Segment::line(b, a)]
    };
    let own = closed(p(-2.0, 3.0), p(3.0, 3.0));
    assert_eq!(found(&own), Some([0, 0]));
    let plain = closed(p(3.0, 3.0), p(-2.0, 3.0));
    assert_eq!(found(&plain), None);
}

/// A corner that lies on another side touches it and crosses nothing.
#[test]
fn a_corner_on_a_side_is_no_crossing() {
    let at = [
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, 10.0),
        (5.0, 0.0),
        (0.0, 10.0),
    ];
    assert_eq!(found(&lines(&at)), None);
}

#[test]
fn a_spent_budget_is_an_error() {
    let res = Resolution::new(Length::from_mm(RES)).unwrap();
    let mut none = Budget::new(0);
    let e = loop_crossing(&concave(4.2, Form::Cubic), res, &mut none, &Stop::new()).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted);
}
