// Written for solidcorex. Apache-2.0.
//! PF4211: two prisms over z -1..0, a crack between them. One is the box [0, 10] x [0, 1];
//! the other's lower side runs from (-5, 1 - d/2) to (10, 1 + d), through the box's corner
//! (0, 1), so it stands `d x / 10` over the box's top: `d` is 1.5 zones, and the crack is
//! under the resolution from x = 0 to x = 10 / 1.5. The two walls' band ends there, where
//! the box's top edge leaves the other's face and the other's lower edge leaves the box's
//! top, at one place: the merge made the point on the box's edge and the other's face only
//! (the other's edge 7.7e-18 past the reach), and the other's edge, read along its own, had
//! no piece between the point and the corner (`Defect(UndecidedSpan)` on all five calls).
//! Both edges are cut there now. A second case, two prisms meeting at a sharp corner, their
//! sides as close, refused the same way with the other prism first.
//!
//! In place, the union closes the crack where it is under the resolution (a removal
//! recorded with its bound); turned, it keeps the crack between two solids, as the pin does
//! in both. The subtractions and the intersection are exact. The crack in place, and
//! turned and moved; the corners in place (turned, their union keeps the wedge under the
//! resolution between two solids, which the Full check leaves undecided: a row of its own).
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_arithmetic
)]

use crate::corner_spur::{area, clipped, prism};
use scx_boolean::{BooleanOp, boolean_with};
use scx_brep::Document;
use scx_brep::op::{MergeFaces, PlainCx, Scratch};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};

/// Every call on `a` and `b` (union and subtraction both ways, intersection) builds a body
/// that passes its Full check, of the volume of the outlines' areas, 1 high: within the
/// removal's recorded bound for a union that closes the crack; in place, and turned and
/// moved where `frames` holds `true`.
fn all_calls(name: &str, a: &[[f64; 2]], b: &[[f64; 2]], frames: &[bool]) {
    let ov = area(&clipped(a, b));
    let (aa, ab) = (area(a), area(b));
    for &moved in frames {
        let (x, y) = (prism(a, moved), prism(b, moved));
        for (p, q, op, way, want) in [
            (&x, &y, BooleanOp::Union, "union", aa + ab - ov),
            (&x, &y, BooleanOp::Subtract, "subtract", aa - ov),
            (&x, &y, BooleanOp::Intersect, "intersect", ov),
            (&y, &x, BooleanOp::Union, "union reversed", aa + ab - ov),
            (&y, &x, BooleanOp::Subtract, "subtract reversed", ab - ov),
        ] {
            let what = format!("{name}, {way}, moved {moved}");
            let doc = Document::default();
            let done = boolean_with(
                p,
                q,
                op,
                MergeFaces::AcrossOperandEdges,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let got = scx_mass::volume(
                &done.body,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let off = (got - want).abs();
            if off > 1e-9 * want.max(1.0) {
                crate::x::removal_recorded(&done, off, &what);
            }
            let r =
                scx_check::check(&done.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(r.is_clean(), "{what}: {r:?}");
        }
    }
}

#[test]
fn a_crack_whose_walls_leave_each_other_at_one_place_builds_every_call() {
    let d = 1.5 * Document::default().resolution().zone().mm();
    let a = [[0.0, 0.0], [10.0, 0.0], [10.0, 1.0], [0.0, 1.0]];
    let b = [
        [-5.0, 1.0 - 0.5 * d],
        [10.0, 1.0 + d],
        [10.0, 5.0],
        [-5.0, 5.0],
    ];
    all_calls("crack", &a, &b, &[false, true]);
}

#[test]
fn two_sharp_corners_whose_sides_leave_each_other_at_one_place_build_every_call() {
    let d = 1.5 * Document::default().resolution().zone().mm();
    let a = [[0.0, 0.0], [100.0, 0.0], [0.0, 1.0]];
    let b = [[100.0, 0.0], [100.0, 3.0], [0.0, 3.0], [0.0, 1.0 + d]];
    all_calls("corners", &a, &b, &[false]);
}
