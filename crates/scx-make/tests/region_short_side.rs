// Written for solidcorex. Apache-2.0.
//! PF4835: a face's region with a side no longer than the resolution's zone among longer
//! ones. The sub-resolution rule removes such a side with a warning, never refuses it: its
//! ends are made one vertex, the body records the removal (`Removal::Collapsed`) and the
//! maker's warnings name it (`FeatureRemoved`). A region thinner than the resolution across
//! stays refused (`Refusal::SideTooShort`): a maker cannot return nothing.
//!
//! The cases are regions on a sphere of radius `r` between the meridians `0` and `phi` whose
//! lower side is the ring at latitude `-pi/2 + d`, `r sin d phi` long: under the zone for the
//! `d` and `phi` here, a hair above the south pole. The pin (`face_on` over the same box)
//! makes the four-sided face with that ring as an edge; its area is the same zone of the
//! sphere, `r^2 phi (sin t1 - sin t0)` between latitudes `t0` and `t1`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_brep::op::{Cx, NoTrace, Outcome, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_curve::arcs::Arcs;
use scx_make::{Bound, MakeError, Refusal, face};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::{Sphere, Surface};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn sphere(r: f64) -> Surface {
    Surface::Sphere(Sphere::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap())
}

/// The region `[0, u] x [v0, v1]` of the sphere's uv, counter-clockwise.
fn rectangle(u: f64, v0: f64, v1: f64) -> Region {
    let p = |x, y| Point2::new(x, y);
    let corners = [p(0.0, v0), p(u, v0), p(u, v1), p(0.0, v1)];
    let segments = (0..4)
        .map(|i| Segment::Line {
            start: corners[i],
            end: corners[(i + 1) % 4],
        })
        .collect();
    Region::new(segments, vec![], Document::default().resolution()).unwrap()
}

/// `u` of the meridian at longitude `phi`, `v` of the latitude `t`.
fn u_at(phi: f64) -> f64 {
    Arcs::turn(1.0).parameter(phi)
}

fn v_at(t: f64) -> f64 {
    Arcs::half().parameter(t)
}

fn area(b: &Brep) -> f64 {
    let f = b.faces().next().unwrap();
    face_area(
        f,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Full-clean, one face of `edges` edges and vertices, one `Collapsed` record per side left
/// out and a `FeatureRemoved` warning for each.
fn made_with(cx: &mut Cx<'_>, b: &Bound, edges: usize, removed: usize) -> Brep {
    let made = face(&sphere(10.0), b, cx).unwrap();
    let found = scx_check::check(&made.body, cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
    assert_eq!(made.body.faces().count(), 1);
    assert_eq!(made.body.edges().count(), edges);
    assert_eq!(made.body.vertices().count(), edges);
    let records = made.body.removed();
    assert_eq!(records.len(), removed, "{records:?}");
    for r in records {
        assert_eq!(r.how, Removal::Collapsed);
        // within the zone of the vertex: a disc of at most half a zone's radius
        assert!(r.area > 0.0 && r.area <= 1e-10, "{r:?}");
    }
    let warned = made
        .warnings()
        .iter()
        .filter(|w| {
            w.kind
                == WarningKind::FeatureRemoved {
                    how: Removal::Collapsed,
                }
        })
        .count();
    assert_eq!(warned, removed);
    made.body
}

/// A ring `r sin d phi = 6e-6` long above the south pole closes a region between two
/// meridians and the equator: it is left out with a warning, and the face is the three-sided
/// zone, its area the closed form's `r^2 phi cos d`.
#[test]
fn a_regions_ring_shorter_than_the_resolution_is_left_out() {
    let (phi, d) = (0.03, 2e-5);
    let region = rectangle(u_at(phi), v_at(-FRAC_PI_2 + d), 0.5);
    with_cx(|cx| {
        let b = made_with(cx, &Bound::Region(region), 3, 1);
        let truth = 100.0 * phi * scx_num::fmath::cos(d);
        let a = area(&b);
        assert!((a - truth).abs() <= 1e-9 * truth, "{a} against {truth}");
    });
}

/// Both rings short (a hair from each pole): the two meridians left meet at both merged
/// ends, a lune `r phi = 0.3` wide at the equator, its area `2 r^2 phi cos d`.
#[test]
fn a_lune_whose_rings_are_both_short_is_made_of_its_meridians() {
    let (phi, d) = (0.03, 2e-5);
    let region = rectangle(u_at(phi), v_at(-FRAC_PI_2 + d), v_at(FRAC_PI_2 - d));
    with_cx(|cx| {
        let b = made_with(cx, &Bound::Region(region), 2, 2);
        let truth = 200.0 * phi * scx_num::fmath::cos(d);
        let a = area(&b);
        assert!((a - truth).abs() <= 1e-9 * truth, "{a} against {truth}");
    });
}

/// A region thinner than the resolution across stays refused: on a sphere of radius 0.1,
/// meridians `7.5e-5` apart in longitude stand `7.5e-6` apart at the equator, so both rings
/// are short and the two meridians left lie within the zone of each other.
#[test]
fn a_region_thinner_than_the_resolution_across_is_refused() {
    let phi = 7.5e-5;
    assert!(u_at(phi) > 1e-5, "the region holds in uv");
    let region = rectangle(u_at(phi), 0.25, 0.75);
    with_cx(|cx| {
        let e = face(&sphere(0.1), &Bound::Region(region), cx)
            .map(|_| ())
            .unwrap_err();
        assert!(
            matches!(e, MakeError::Refused(Refusal::SideTooShort { .. })),
            "{e:?}"
        );
    });
}

/// The same zone as a box: a box clear of seams and poles is built as its four-sided region,
/// so its short ring is left out too (the pin's `face_on` merges the ring's ends as well,
/// three edges and three vertices, but at one end, which its own check finds a gap of 6e-6
/// past its 5e-6 tolerance).
#[test]
fn a_boxs_ring_shorter_than_the_resolution_is_left_out() {
    let (phi, d) = (0.03, 2e-5);
    let b = scx_num::extent2d::Extent2d::from_bounds(0.0, v_at(-FRAC_PI_2 + d), u_at(phi), 0.5)
        .unwrap();
    with_cx(|cx| {
        let body = made_with(cx, &Bound::Box(b), 3, 1);
        let truth = 100.0 * phi * scx_num::fmath::cos(d);
        let a = area(&body);
        assert!((a - truth).abs() <= 1e-9 * truth, "{a} against {truth}");
    });
}
