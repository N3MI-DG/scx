// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel tests of a union and a contact that scx held no case of (rows PF6481
//! and PF6484), judged against closed forms:
//!
//! - a lip on a ring, their equal walls a hair apart (`crates/smlib` `core/boolean_tests.rs`);
//! - a body of two pieces, one held inside the other body (`crates/kernel-solidcore`
//!   `tests.rs`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_bodyq::{Interiors, contact};
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_surface::Aim;
use scx_testkit::bodies::made::Segment;

use crate::sc::{clean, frame, near, p, polygon, prism, run, volume};

/// SolidCraft's `a_ring_and_a_lip_with_walls_nearly_together` (rig booleans/2928): a ring of
/// radii 3 and 5, 2 high, and on it half a ring of radii 4 and 5, 18 high, its centre `e` off
/// the ring's. The two circles of radius 5 cross; they do not lie on each other. The lip stands
/// on the ring and shares no volume with it: `16 pi 2 + (9 pi / 2) 18 = 113 pi` for every `e`.
#[test]
fn a_lip_on_a_ring_with_its_wall_a_hair_off_the_rings_joins() {
    let whole = |r: f64| vec![Segment::circle(p(0.0, 10.0), r, Sense::Forward)];
    let ring = prism(whole(5.0), vec![whole(3.0)], &Frame::WORLD, 0.0, 2.0);
    for e in [0.0, 1e-4, 1e-3, 1e-2] {
        let c = p(e, 10.0);
        let at = |x: f64| p(e + x, 10.0);
        let lip = prism(
            vec![
                Segment::arc(c, at(5.0), at(-5.0), Sense::Forward),
                Segment::line(at(-5.0), at(-4.0)),
                Segment::arc(c, at(-4.0), at(4.0), Sense::Reversed),
                Segment::line(at(4.0), at(5.0)),
            ],
            vec![],
            &Frame::WORLD,
            2.0,
            20.0,
        );
        for (a, b) in [(&ring, &lip), (&lip, &ring)] {
            let u = run(a, b, BooleanOp::Union);
            clean(&u, 1, &format!("e {e}"));
            near(volume(&u), 113.0 * PI, 1e-9, &format!("e {e}"));
        }
    }
}

/// SolidCraft's `body_contact_checks_every_material_region_for_containment`: a body of two
/// blocks, one 2 inside a 10 cube on every side and one wholly outside it, meets the cube,
/// though neither boundary crosses the other, whichever block comes first, square or turned.
/// The far block alone does not. (One held block: `scx-bodyq` `sc_repin_c10_contact.rs`.)
#[test]
fn a_body_with_one_piece_held_inside_another_meets_it_by_its_interior() {
    let aim = 1e-3;
    let ask = |a: &Brep, b: &Brep| {
        contact(
            a,
            b,
            Aim::Against(aim),
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
        .unwrap()
    };
    for angle in [0.0, 0.6] {
        let x = [fmath::cos(angle), fmath::sin(angle), 0.0];
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], x);
        let boxed = |lo: [f64; 3], hi: [f64; 3]| {
            let base = [
                [lo[0], lo[1]],
                [hi[0], lo[1]],
                [hi[0], hi[1]],
                [lo[0], hi[1]],
            ];
            prism(polygon(&base), vec![], &f, lo[2], hi[2])
        };
        let outer = boxed([0.0; 3], [10.0; 3]);
        let inner = boxed([2.0; 3], [8.0; 3]);
        let far = boxed([-20.0, 0.0, 0.0], [-15.0, 5.0, 5.0]);
        for (one, two) in [(&inner, &far), (&far, &inner)] {
            let pieces = run(one, two, BooleanOp::Union);
            clean(&pieces, 2, "two pieces");
            assert_eq!(pieces.faces().len(), 12);
            for (a, b) in [(&outer, &pieces), (&pieces, &outer)] {
                let c = ask(a, b);
                assert_eq!(c.interiors, Interiors::Overlap, "{c:?} at {angle}");
                assert_eq!(c.meets(aim), Some(true), "{c:?} at {angle}");
            }
        }
        assert_eq!(ask(&outer, &far).meets(aim), Some(false), "at {angle}");
    }
}
