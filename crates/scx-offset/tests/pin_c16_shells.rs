// Written for solidcorex. Apache-2.0.
//! Prisms shelled open at the top, from solidcore's tests of #33419 (`prism::inset`, row
//! `PF6456`) as geometry checks: the shell is the outline's prism less the prism of the
//! outline moved in by the wall, standing on a floor of the wall's thickness, whatever the
//! outline: `A h - A' (h - t)`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::asin;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};

const HEIGHT: f64 = 12.0;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn polygon(points: &[[f64; 2]]) -> Vec<Segment> {
    let at = |i: usize| {
        let [x, y] = points[i % points.len()];
        Point2::new(x, y)
    };
    (0..points.len())
        .map(|i| Segment::line(at(i), at(i + 1)))
        .collect()
}

/// A `w x d` rectangle from the origin, its corners rounded `r`.
fn rounded(w: f64, d: f64, r: f64) -> Vec<Segment> {
    let p = Point2::new;
    let arc = |c, a, b| Segment::arc(c, a, b, Sense::Forward);
    vec![
        Segment::line(p(r, 0.0), p(w - r, 0.0)),
        arc(p(w - r, r), p(w - r, 0.0), p(w, r)),
        Segment::line(p(w, r), p(w, d - r)),
        arc(p(w - r, d - r), p(w, d - r), p(w - r, d)),
        Segment::line(p(w - r, d), p(r, d)),
        arc(p(r, d - r), p(r, d), p(0.0, d - r)),
        Segment::line(p(0.0, d - r), p(0.0, r)),
        arc(p(r, r), p(0.0, r), p(r, 0.0)),
    ]
}

/// The outline's prism shelled `t` in, open at the top, or why not.
fn shelled(outline: Vec<Segment>, t: f64) -> Result<Brep, String> {
    let region = Region::new(outline, vec![], Document::default().resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(HEIGHT));
    let made = with_cx(|cx| extrude(&region, &Frame::WORLD, span, cx)).unwrap();
    let top = made.faces.end;
    with_cx(|cx| shell(&made.body, &[top], Length::from_mm(-t), Join::Extend, cx))
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"))
}

/// The shell is one clean solid of `outer * h - inner * (h - t)`, with `faces` faces.
fn holds(what: &str, outline: Vec<Segment>, t: f64, outer: f64, inner: f64, faces: usize) {
    let b = shelled(outline, t).unwrap_or_else(|e| panic!("{what}: {e}"));
    let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    let want = outer * HEIGHT - inner * (HEIGHT - t);
    let got = vol(&b);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{what}: {got}, not {want}"
    );
    assert_eq!(b.faces().count(), faces, "{what}");
}

/// The pin's `a_rectangle_moves_in_by_the_wall_on_every_side`: 10 x 6 by 1 leaves 8 x 4.
#[test]
fn a_rectangular_prism_shells_to_its_rectangle_less_the_walls() {
    let outline = polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0]]);
    holds("10 x 6 by 1", outline, 1.0, 60.0, 32.0, 11);
}

/// The outlines the pin's inset leaves to its general route
/// (`a_loop_the_inset_does_not_cover_is_not_inset`): an L, whose reflex corner moves out into
/// its arms, and half a disc, whose line meets its arc at a corner. The half disc of radius 5
/// moved in by 1 is the part of the disc of radius 4 more than 1 from the flat:
/// `16 (pi / 2 - asin(1 / 4)) - sqrt 15`.
#[test]
fn an_l_and_a_half_disc_shell_to_their_outlines_moved_in() {
    let l = polygon(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 4.0],
        [4.0, 4.0],
        [4.0, 10.0],
        [0.0, 10.0],
    ]);
    // the arms 2 wide: 8 x 2 along x and 2 x 8 along y, sharing 2 x 2
    holds("the L", l, 1.0, 64.0, 28.0, 15);
    let p = Point2::new;
    let half = vec![
        Segment::line(p(0.0, 5.0), p(0.0, -5.0)),
        Segment::arc(p(0.0, 0.0), p(0.0, -5.0), p(0.0, 5.0), Sense::Forward),
    ];
    let inner = 16.0 * (PI / 2.0 - asin(0.25)) - 15.0_f64.sqrt();
    holds("the half disc", half, 1.0, 12.5 * PI, inner, 7);
}

/// The pin's `a_wall_that_closes_a_side_or_an_arc_is_not_inset`: corners rounded 3 shelled 2.9
/// keep arcs of 0.1; shelled 3 the arcs close to points and the cavity is the sharp 14 x 14
/// square; a wall of half the width or more leaves a rectangle no cavity, and is refused.
#[test]
fn a_wall_that_closes_the_corner_arcs_leaves_a_sharp_cavity_and_one_past_half_is_refused() {
    let area = |w: f64, r: f64| w * w - (4.0 - PI) * r * r;
    let outer = area(20.0, 3.0);
    let inner = area(20.0 - 5.8, 0.1);
    holds("by 2.9", rounded(20.0, 20.0, 3.0), 2.9, outer, inner, 19);
    holds("by 3", rounded(20.0, 20.0, 3.0), 3.0, outer, 196.0, 15);
    for t in [3.0, 4.0] {
        let outline = polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0]]);
        assert!(shelled(outline, t).is_err(), "10 x 6 by {t} built");
    }
}
