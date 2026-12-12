// Written for solidcorex. Apache-2.0.
//! A long coil checks clean (row PF3298): SolidCraft's V section (`helix.rs`'s
//! `a_coil_of_more_than_200_turns_builds`), a V 1 wide at radius 8.5 with its point at 7.2,
//! screwed about the X axis from x = -1 at a pitch of 1.25. Past about 35 turns its caps'
//! planes met the walls' rulings a hundred turns on, where the rows round at the angle's own
//! size; past about 100 turns the edges' radial order and loop-crossing searches ran out of
//! pieces. A fraction of a turn over puts the samples of the lift check off the net's
//! stations, where a wall's net row stands its recorded bound off the wall's definition.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Screw, ScrewAxis, screw};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

fn coil(turns: f64) -> Brep {
    let doc = Document::default();
    let c = [(-1.5, 8.5), (-0.5, 8.5), (-1.0, 7.2)];
    let lines = (0..3)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 3]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let v = Region::new(lines, Vec::new(), doc.resolution()).unwrap();
    // SolidCraft's XZ plane: x along X, y along Z.
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let plane = Frame::new(Point3::ORIGIN, x.cross(y), x).unwrap();
    let axis = ScrewAxis {
        origin: Point3::new(-1.0, 0.0, 0.0),
        direction: x,
    };
    let motion = Screw {
        pitch: 1.25,
        turns,
        law: Vec::new(),
    };
    screw(&v, &plane, axis, &motion, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn clean(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    let doc = Document::default();
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
}

/// 40 turns: the caps' planes hold a wall ruling at every whole turn, 250 radians on.
#[test]
fn a_coil_of_forty_turns_checks_clean() {
    clean(&coil(40.3));
}

/// 202 turns, SolidCraft's count: each helix edge runs 1269 radians, over 400 half turns.
#[test]
fn a_coil_of_202_turns_checks_clean() {
    clean(&coil(202.3));
}
