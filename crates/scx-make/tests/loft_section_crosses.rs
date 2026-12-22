// Written for solidcorex. Apache-2.0.
//! A loft of a section that crosses itself is refused by the section and the two segments
//! ([`LoftRefusal::SectionCrosses`], PF6707), whatever its ends, wherever the section stands and
//! in whatever form its sides are written; the sections just short of crossing build. The pin
//! does not look (`bug:loft-section-crosses-itself`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::loft::{
    Leave, Loft, LoftEnd, LoftError, LoftRefusal, Section, loft, loft_piecewise, loft_to_point,
};
use scx_make::{Made, MakeError};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn at(z: f64, segments: Vec<Segment>) -> Section {
    let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(Point3::new(0.0, 0.0, z), up, x).unwrap();
    Section::new(frame, segments)
}

fn circle(z: f64) -> Section {
    at(z, vec![Segment::circle(p(0.0, 0.0), 5.0, Sense::Forward)])
}

fn lines(z: f64, c: [(f64, f64); 4]) -> Section {
    let side = |i: usize| {
        let (a, b) = (c[i], c[(i + 1) % 4]);
        Segment::line(p(a.0, a.1), p(b.0, b.1))
    };
    at(z, (0..4).map(side).collect())
}

/// How a side of [`concave`] is written.
#[derive(Debug, Clone, Copy)]
enum Form {
    Arc,
    /// The same arc as a rational quadratic.
    Conic,
    /// The cubic with the arc's ends, end tangents and middle.
    Cubic,
}

const FORMS: [Form; 3] = [Form::Arc, Form::Conic, Form::Cubic];

/// The 20 x 20 square in z = `z` whose sides sag in by `sag` at their middles, each leaving its
/// corner at `2 atan(sag / 10)`: neighbours cross exactly where that is past 45 degrees,
/// `sag > 10 (sqrt 2 - 1) = 4.142136`.
fn concave(z: f64, sag: f64, form: Form) -> Section {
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
        match form {
            Form::Arc => Segment::arc(turn(k, 0.0, -10.0 + sag - r), a, b, Sense::Reversed),
            Form::Conic => {
                let apex = turn(k, 0.0, -10.0 + 10.0 * fmath::tan(half));
                Segment::conic(a, apex, b, fmath::cos(half)).unwrap()
            }
            Form::Cubic => Segment::cubic(
                a,
                turn(k, -10.0 + run, -10.0 + rise),
                turn(k, 10.0 - run, -10.0 + rise),
                b,
            ),
        }
    };
    at(z, (0..4).map(side).collect())
}

fn leaving() -> Loft {
    let leave = |degrees: f64| {
        LoftEnd::Leave(Leave {
            angle: degrees.to_radians(),
            strength: 1.0,
        })
    };
    Loft::new().with_ends(leave(15.0), leave(30.0))
}

fn made(sections: &[Section], how: &Loft) -> Result<Brep, MakeError> {
    let doc = Document::default();
    loft(sections, how, &mut PlainCx::new().cx(&doc)).map(|m| m.body)
}

fn assert_crosses<T>(got: Result<T, MakeError>, section: usize, segments: [usize; 2], what: &str) {
    match got {
        Err(MakeError::Loft(LoftError::Refused(why))) => assert_eq!(
            why,
            LoftRefusal::SectionCrosses { section, segments },
            "{what}"
        ),
        Err(other) => panic!("{what}: {other:?}"),
        Ok(_) => panic!("{what}: built"),
    }
}

fn full(b: &Brep) -> scx_check::Findings {
    let doc = Document::default();
    scx_check::check(b, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap()
}

fn assert_clean(b: &Brep, what: &str) {
    let found = full(b);
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
}

/// PF6707's case, both sides of the sag where the sides begin to cross, in each form. Before,
/// the free loft at 4.1422 and 4.143 was a body whose fins Full finds out of order at the
/// corners, and the one at 4.2 crossed itself.
#[test]
fn a_square_whose_sides_cross_at_its_corners_is_refused_in_every_form() {
    for form in FORMS {
        let short = made(&[concave(0.0, 4.1, form), circle(20.0)], &Loft::new()).unwrap();
        assert_clean(&short, &format!("{form:?}, sag 4.1"));
        // The corner is 0.008 degrees wide: Full finds nothing, and cannot decide the pairs of
        // faces that meet along it.
        let near = made(&[concave(0.0, 4.142, form), circle(20.0)], &Loft::new()).unwrap();
        let found = full(&near);
        assert!(found.list.is_empty(), "{form:?}: {:?}", found.list);
        for sag in [4.1422, 4.143, 4.2, 5.0] {
            let what = format!("{form:?}, sag {sag}");
            for how in [Loft::new(), leaving()] {
                let first = made(&[concave(0.0, sag, form), circle(20.0)], &how);
                assert_crosses(first, 0, [0, 1], &what);
                let last = made(&[circle(0.0), concave(20.0, sag, form)], &how);
                assert_crosses(last, 1, [0, 1], &what);
            }
        }
    }
}

/// Four corners out of order: the second side and the fourth cross, at (0, 10/3).
#[test]
fn a_bow_of_lines_is_refused_by_every_loft_through_it() {
    let bow = [(-10.0, -10.0), (10.0, -10.0), (-5.0, 10.0), (5.0, 10.0)];
    let square = [(-10.0, -10.0), (10.0, -10.0), (10.0, 10.0), (-10.0, 10.0)];
    let doc = Document::default();
    let through = [lines(0.0, square), lines(20.0, bow)];
    assert_crosses(made(&through, &Loft::new()), 1, [1, 3], "square to bow");
    let twice = [lines(0.0, bow), lines(20.0, bow)];
    assert_crosses(made(&twice, &Loft::new()), 0, [1, 3], "bow to bow");
    let pieces: Result<Made<_>, _> = loft_piecewise(&through, &mut PlainCx::new().cx(&doc));
    assert_crosses(pieces, 1, [1, 3], "piecewise");
    let apex = Point3::new(0.0, 0.0, 20.0);
    let mut plain = PlainCx::new();
    let point = loft_to_point(&[lines(0.0, bow)], apex, LoftEnd::Free, &mut plain.cx(&doc));
    assert_crosses(point, 0, [1, 3], "to a point");
    let plain = made(&[lines(0.0, square), lines(20.0, square)], &Loft::new()).unwrap();
    assert_clean(&plain, "square to square");
}

/// The gap between three circles of radius 10 that touch, on z = `z`: its corners are cusps, a
/// legal profile. Every coordinate is rounded to `digits` decimals.
fn gap(z: f64, form: Form, digits: i32) -> Section {
    let k = fmath::powi(10.0, digits);
    let at_digits = |q: Point2| p((q.x * k).round() / k, (q.y * k).round() / k);
    let centre = |i: usize| {
        let t = core::f64::consts::TAU / 3.0 * (i % 3) as f64 + 0.1;
        let r = 20.0 / 3.0_f64.sqrt();
        p(r * fmath::cos(t), r * fmath::sin(t))
    };
    let mid = |a: Point2, b: Point2| at_digits(a + (b - a) * 0.5);
    let side = |i: usize| {
        let c = centre(i);
        let (a, b) = (mid(c, centre(i + 2)), mid(c, centre(i + 1)));
        match form {
            Form::Conic => Segment::conic(a, p(0.0, 0.0), b, 3.0_f64.sqrt() / 2.0).unwrap(),
            _ => Segment::arc(at_digits(c), a, b, Sense::Reversed),
        }
    };
    at(z, (0..3).map(side).collect())
}

/// A section with cusps lofts, exact or drawn to a few digits, where its sides may stand for
/// circles that cross by as much. The prism over the gap holds
/// `20 (sqrt 3 - pi / 2) 100 = 322.508967`, and rounding by `d` moves its walls by at most `2 d`
/// over their length 31.4 and height 20.
#[test]
fn a_section_with_cusps_builds_however_it_is_rounded() {
    let truth = 2000.0 * (3.0_f64.sqrt() - core::f64::consts::FRAC_PI_2);
    for form in [Form::Arc, Form::Conic] {
        for digits in [14, 11, 9, 7, 6] {
            let what = format!("{form:?} to {digits} digits");
            let sections = [gap(0.0, form, digits), gap(20.0, form, digits)];
            let body = made(&sections, &Loft::new()).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let accuracy = RelAccuracy::new(1e-10).unwrap();
            let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
            let got = volume(&body, accuracy, &mut scratch, &mut budget, &Stop::new());
            let got = got.unwrap().value;
            let within = 1e-6 + 2.0 * fmath::powi(10.0, -digits) * 31.5 * 20.0;
            assert!(
                (got - truth).abs() <= within,
                "{what}: {got} against {truth}"
            );
        }
    }
}
