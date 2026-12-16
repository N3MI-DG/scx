// Written for solidcorex. Apache-2.0.
//! Row PF4956 (unclear-probe-2, slice 2): the pin's own case of #28516 (#851's knife edge, solidcraft
//! #28364), the smooth-edge test of every edge of a slab less a cylinder whose side runs out
//! tangent into the slab's back face at its far end. Along the tip's vertical edge the two faces
//! are folded back on each other (normals opposite, an angle of pi). At the smooth-edge test's
//! angle (half a degree) every edge is decided in a few points and none is left undecided; the
//! pin read the cusp's angle as `-pi` at every point (`atan2(-0.0, -1)`), so no point was a
//! witness that the faces part and it spent 90 105 points (about 1.1 s in a release build) to
//! leave the edge undecided.
//!
//! The pin's second test, `angle_lower_end` of exactly opposite normals, is a private function
//! of its tangent-edge module: not portable (scx has no such function; its decision's own
//! witnesses are covered here through the public one).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_bodyq::{Tangency, tangent_all_along};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R: f64 = 21.0;
const H: f64 = 10.0;

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The slab 62 1/6 by 21 by 10 less the cylinder of radius 21 about (tip, -21): its plan.
fn knife(tip: f64) -> Brep {
    let doc = Document::default();
    let segs = vec![
        Segment::line(q(0.0, 0.0), q(0.0, -R)),
        Segment::line(q(0.0, -R), q(tip - R, -R)),
        Segment::arc(q(tip, -R), q(tip - R, -R), q(tip, 0.0), Sense::Reversed),
        Segment::line(q(tip, 0.0), q(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(H)),
        &doc,
    )
    .unwrap()
    .body
}

/// Pin `a_knife_edge_is_decided_not_tangent_in_few_points` (#28516): at 0.5 degrees every edge
/// of the knife body is decided and none is `Undecided`; the pin's bounds were at least 9
/// edges not tangent and no edge over 1000 points (here, over 1000 units of budget).
#[test]
fn a_knife_edge_is_decided_not_tangent_in_few_points() {
    let body = knife(62.0 + 1.0 / 6.0);
    let (mut not_tangent, mut most) = (0, 0);
    for e in body.edges() {
        let mut budget = Budget::new(1000);
        let got = tangent_all_along(
            &body,
            e.id(),
            0.5_f64.to_radians(),
            &mut budget,
            &Stop::new(),
        )
        .unwrap_or_else(|err| panic!("{:?}: {err:?}", e.id()));
        assert!(
            !matches!(got, Tangency::Undecided { .. }),
            "{:?} left undecided after {} units: {got:?}",
            e.id(),
            budget.used()
        );
        not_tangent += usize::from(matches!(got, Tangency::NotTangent { .. }));
        most = most.max(budget.used());
    }
    assert!(not_tangent >= 9, "{not_tangent} edges not tangent");
    assert!(most <= 1000, "an edge took {most} units");
}
