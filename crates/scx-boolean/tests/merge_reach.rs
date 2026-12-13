// Written for solidcorex. Apache-2.0.
//! Row `PF3679`: an edge's piece between two crossings less than the resolution apart, and
//! the strip of face it bounds, is gone with a warning (Brett's 12-12 sub-resolution ruling),
//! never refused and never removed silently. A box `x [0, 20 - w]`, `y [-1, 21]`,
//! `z [0, 20 - w]` intersected with a triangular prism over `(-1, -1), (20, 20), (-1, 20)`
//! keeps the box's `x = 20 - w` face as a strip `w` wide between the prism's slanted face and
//! its `y = 20` face. The box's edges along `y` on that face cross the two prism faces `w`
//! apart, and pass the prism's upright edge at `(20, 20)` `w` off. Every volume is judged
//! against the closed form, never the pin.
//!
//! Main merged the two crossings into one point only up to about `8.9e-6` (where the
//! crossings' contact midpoints stood within the reach, `w sqrt(5) / 2`), silently; from there
//! to the zone it built the strip's ends as edges shorter than the resolution and refused at
//! the finish (`ShorterThanResolution`, PF1574). The pin builds the triangle (5 faces) up to
//! `1.4e-5` wide, a wrong volume from `1.5e-5` to `1.8e-5` and refuses `2e-5`
//! (`bug:strip-corner-intersect-wrong-volume`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

fn prism(profile: &[[f64; 2]], span: [f64; 2]) -> Brep {
    let doc = Document::default();
    let segs = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(span[0]), Length::from_mm(span[1]));
    extrude(&region, &Frame::WORLD, span, &doc).unwrap().body
}

/// The box `w` short of 20 in x and z, intersected with the prism, held to the contract.
fn strip(w: f64) -> Done<NoItems> {
    let s = 20.0 - w;
    let a = prism(&[[0.0, -1.0], [s, -1.0], [s, 21.0], [0.0, 21.0]], [0.0, s]);
    let b = prism(&[[-1.0, -1.0], [20.0, 20.0], [-1.0, 20.0]], [-1.0, 22.0]);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done =
        boolean(&a, &b, BooleanOp::Intersect, &mut cx).unwrap_or_else(|e| panic!("w {w}: {e:?}"));
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("w {w}: contract {e:?}"));
    done
}

/// The exact intersection's volume: the plan `(0, 0), (s, s), (s, 20), (0, 20)` over height
/// `s`, `s = 20 - w`.
fn exact(w: f64) -> f64 {
    let s = 20.0 - w;
    s * (20.0 * s - 0.5 * s * s)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The warnings naming a feature left out.
fn removed_warnings(done: &Done<NoItems>) -> Vec<Removal> {
    done.report
        .warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::FeatureRemoved { how } => Some(how),
            _ => None,
        })
        .collect()
}

/// Under the resolution (the zone, 1e-5, included: the two crossings lie within the reach,
/// the zone and the rounding of copies) the strip is gone: the triangle's 5 faces, its
/// volume within the recorded bound of the exact one, each removal named (`Collapsed`) and
/// recorded. Main refused 9e-6 to 1e-5 and built 8.5e-6 and less with no warning.
#[test]
fn a_strip_narrower_than_the_resolution_is_gone_with_a_warning() {
    for w in [1e-5, 9.9e-6, 9.5e-6, 9e-6, 8.6e-6, 8.5e-6, 5e-6, 1e-6] {
        let done = strip(w);
        assert_eq!(done.body.faces().count(), 5, "w {w}");
        let names = removed_warnings(&done);
        assert!(
            !names.is_empty() && names.iter().all(|&h| h == Removal::Collapsed),
            "w {w}: {names:?}"
        );
        let records = done.body.removed();
        assert!(
            !records.is_empty() && records.iter().all(|r| r.how == Removal::Collapsed),
            "w {w}: {records:?}"
        );
        let bound: f64 = records.iter().map(|r| r.bound).sum();
        let v = volume(&done.body);
        assert!(
            (v - exact(w)).abs() <= bound,
            "w {w}: volume {v} against {}, bound {bound}",
            exact(w)
        );
    }
}

/// Past the zone the strip is a face of the result: 6 faces, the exact volume, nothing left
/// out. From 1.5e-5 to 1.8e-5 the pin builds a wrong volume (4399.996 at 1.5e-5); at 2e-5 it
/// refuses.
#[test]
fn a_strip_past_the_resolution_is_kept() {
    for w in [1.0001e-5, 1.1e-5, 1.5e-5, 1.8e-5, 2e-5] {
        let done = strip(w);
        assert_eq!(done.body.faces().count(), 6, "w {w}");
        assert!(removed_warnings(&done).is_empty(), "w {w}");
        assert!(done.body.removed().is_empty(), "w {w}");
        let v = volume(&done.body);
        assert!(
            (v - exact(w)).abs() <= 1e-9 * exact(w),
            "w {w}: volume {v} against {}",
            exact(w)
        );
    }
}

/// At `w = 0` the box's side holds the prism's upright edge: the crossings of the box's edges
/// are one exact place (within the rounding of copies and the parameters' numeric zero), so
/// nothing is removed and nothing is warned. The triangle, at the closed form.
#[test]
fn a_strip_of_no_width_is_an_exact_touch_with_no_warning() {
    let done = strip(0.0);
    assert_eq!(done.body.faces().count(), 5);
    assert!(removed_warnings(&done).is_empty());
    assert!(done.body.removed().is_empty());
    let v = volume(&done.body);
    assert!((v - exact(0.0)).abs() <= 1e-9 * exact(0.0), "volume {v}");
}
