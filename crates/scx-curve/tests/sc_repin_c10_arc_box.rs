// Written for solidcorex. Apache-2.0.
//! The pin's `interval_hull_box_of_a_short_arc_is_the_arcs_not_its_circles` (#32534, for
//! SolidCraft #32127) on [`Curve::enclose_over`], the enclosure scx's edge boxes are made of:
//! two short arcs on opposite sides of one large circle (a gear's tooth tips on its outer
//! circle) have boxes apart, each its own arc's and not the whole circle's, and each box holds
//! every point of its arc. The whole circle keeps its whole box. The pin needed a change for
//! this (its arc box was its whole ellipse's); scx's interval evaluation of the circle over the
//! arc's angles gives it.

#![allow(clippy::unwrap_used)]

use core::f64::consts::TAU;

use scx_curve::{Circle, Curve};
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::Point3;

fn width(i: Ivl) -> f64 {
    i.hi - i.lo
}

fn apart(a: &Point3<Ivl>, b: &Point3<Ivl>, gap: f64) -> bool {
    let sep = |p: Ivl, q: Ivl| p.hi + gap < q.lo || q.hi + gap < p.lo;
    sep(a.x, b.x) || sep(a.y, b.y) || sep(a.z, b.z)
}

#[test]
fn interval_hull_box_of_a_short_arc_is_the_arcs_not_its_circles() {
    let circle =
        Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(38.0), Sense::Forward).unwrap());
    let arc = |from: f64, to: f64| (from * TAU, to * TAU);
    let (near, far) = (arc(0.0, 0.01), arc(0.5, 0.51));
    let near_box = circle.enclose_over(near.0, near.1);
    let far_box = circle.enclose_over(far.0, far.1);
    assert!(apart(&near_box, &far_box, 1e-3), "{near_box:?} {far_box:?}");
    assert!(
        width(near_box.x) < 1.0 && width(near_box.y) < 3.0,
        "{near_box:?}"
    );
    for ((a, b), bx) in [(near, &near_box), (far, &far_box)] {
        for i in 0..=16 {
            let p = circle.point(a + (b - a) * f64::from(i) / 16.0);
            for (c, iv) in [(p.x, bx.x), (p.y, bx.y), (p.z, bx.z)] {
                assert!(
                    iv.lo - 1e-12 <= c && c <= iv.hi + 1e-12,
                    "{p:?} outside {bx:?}"
                );
            }
        }
    }
    let whole = circle.enclose_over(0.0, TAU);
    assert!(
        (width(whole.x) - 76.0).abs() < 1e-9 && (width(whole.y) - 76.0).abs() < 1e-9,
        "{whole:?}"
    );
}
