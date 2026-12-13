// Written for solidcorex. Apache-2.0.
//! A union that fills a body's zero-thickness line along part of it keeps no slit (row
//! `PF3771`).
//!
//! A cradle: two ridges along `y` (triangles 100 wide, 60 high), their sharp edges meeting on
//! the floor `z = 0` along `x` 100, from `y` 2 to the end at 100, and a 2 mm wall across
//! their start (SolidCraft's cradle before Extrude3, whose trough reaches the floor along one
//! line). The floor runs on across the line and uses its edge twice, out and back on one
//! pcurve, the ridges' two faces parting the uses: an edge of four fins, a spur from the
//! floor's edge. A rib laid in the groove over `y` 80 to 100, its V on the ridges' faces and
//! its point on the line, is united with it: over the rib the ridges' faces there go, and
//! the line's piece there bounds nothing but the floor on both sides, a slit
//! ([`scx_check::Finding::Slit`], PF3668) where the solid has no edge at all. The union
//! takes it out: the floor runs on under the rib, every check clean, and the line's piece
//! past the rib keeps its four fins, now a loop of its own in the floor.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn block(origin: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vec3::Z,
        Vec3::X,
    )
    .unwrap();
    made::block(&f, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// The polygon `corners` (in `x, z`, counter-clockwise) swept along `y` from `y0` to 100.
fn ridge(corners: &[[f64; 2]], y0: f64) -> Brep {
    let doc = Document::default();
    let n = corners.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // frame z along -y, x along x: its y is the world's z
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    made::extrude(
        &region,
        &f,
        Span::new(Length::from_mm(-y0), Length::from_mm(-100.0)),
        &doc,
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, kind: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, kind, &mut cx).unwrap().body
}

fn clean(b: &Brep, what: &str) {
    for scope in [Scope::Feature, Scope::Full] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = check(b, &mut cx, scope).unwrap();
        assert!(found.list.is_empty(), "{what} {scope:?}: {:?}", found.list);
    }
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-13).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edges no other face shares with a face that uses them twice, and the edges of four
/// fins or more.
fn twice_and_contacts(b: &Brep) -> (usize, usize) {
    let (mut alone, mut contacts) = (0, 0);
    for e in b.edges() {
        let faces: Vec<_> = e.uses().map(|u| u.face().id()).collect();
        if faces.len() == 2 && faces[0] == faces[1] {
            alone += 1;
        }
        if faces.len() >= 4 {
            contacts += 1;
        }
    }
    (alone, contacts)
}

#[test]
fn a_rib_filling_part_of_a_cradles_zero_thickness_line_leaves_no_slit() {
    let halves = op(
        &ridge(&[[0.0, 0.0], [100.0, 0.0], [0.0, 60.0]], 2.0),
        &ridge(&[[100.0, 0.0], [200.0, 0.0], [200.0, 60.0]], 2.0),
        BooleanOp::Union,
    );
    let cradle = op(
        &halves,
        &block([0.0, 0.0, 0.0], [200.0, 2.0, 60.0]),
        BooleanOp::Union,
    );
    clean(&cradle, "cradle");
    assert_eq!(cradle.lumps().count(), 1, "cradle");
    assert_eq!(twice_and_contacts(&cradle), (0, 1), "the cradle's line");
    // the groove's bottom filled over y 80 to 100: its V on the ridges' faces, its point on
    // the line
    let rib = ridge(
        &[
            [100.0, 0.0],
            [110.0, 6.0],
            [110.0, 10.0],
            [90.0, 10.0],
            [90.0, 6.0],
        ],
        80.0,
    );
    for (a, b, order) in [
        (&cradle, &rib, "cradle, rib"),
        (&rib, &cradle, "rib, cradle"),
    ] {
        let u = op(a, b, BooleanOp::Union);
        clean(&u, order);
        assert_eq!(u.lumps().count(), 1, "{order}");
        assert_eq!(
            twice_and_contacts(&u),
            (0, 1),
            "{order}: no slit, the line past the rib"
        );
        // the rib, (200 - 2 x 30) x 20, beside the cradle
        let (vc, vu) = (volume(&cradle), volume(&u));
        assert!(
            (vu - (vc + 2800.0)).abs() < 1e-9 * vu,
            "{order}: {vu} against {vc}"
        );
    }
}
