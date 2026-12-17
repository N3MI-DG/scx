// Written for solidcorex. Apache-2.0.
//! SolidCraft's `copies_of_an_offset_face_on_one_body_keep_the_pieces_of_split_faces_apart`
//! (and its saved-by-0.61.0 twin, row `PF5300`): a 40 x 40 x 10 block whose four sides are
//! split at half height, and the upper piece of each side moved 1 out, one side after the
//! other. Each moved piece adds 40 x 5 x 1 = 200; two moved pieces that meet at a corner add
//! the 1 x 1 x 5 = 5 between them. So the volumes are 16200, 16405, 16610 and 16820. Each move
//! leaves one ledge, a step wall at z = 5 between the moved piece and the lower one, so the
//! block's 10 faces become 11, 12, 13 and 14 (the pin's counts too). From the second move on,
//! the split edge's end meets the ledge an earlier move left, coplanar with the new wall (row
//! `PF5333`, `scx_local`'s step end on four edges).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::block;

fn run<T>(doc: Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The planar faces of `body` square to the axis of `n` (their box flat along it) whose box lies in
/// `lo`..`hi`.
fn faces(body: &Brep, n: [f64; 3], lo: [f64; 3], hi: [f64; 3]) -> Vec<FaceId> {
    let axis = n.iter().position(|c| c.abs() > 0.5).unwrap();
    body.faces()
        .filter(|f| {
            let bx = f.surface_box().unwrap();
            let (a, b) = (bx.min(), bx.max());
            let (a, b) = ([a.x, a.y, a.z], [b.x, b.y, b.z]);
            matches!(f.surface(), Surface::Plane(_))
                && (b[axis] - a[axis]).abs() < 1e-9
                && (0..3).all(|i| a[i] >= lo[i] - 1e-9 && b[i] <= hi[i] + 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// The upper piece of side `k` (0: +x, 1: +y, 2: -x, 3: -y), wherever earlier moves left it.
fn upper(body: &Brep, k: usize) -> FaceId {
    let (n, lo, hi) = match k {
        0 => ([1.0, 0.0, 0.0], [39.0, -2.0, 5.0], [42.0, 42.0, 10.0]),
        1 => ([0.0, 1.0, 0.0], [-2.0, 39.0, 5.0], [42.0, 42.0, 10.0]),
        2 => ([-1.0, 0.0, 0.0], [-2.0, -2.0, 5.0], [1.0, 42.0, 10.0]),
        _ => ([0.0, -1.0, 0.0], [-2.0, -2.0, 5.0], [42.0, 1.0, 10.0]),
    };
    let found = faces(body, n, lo, hi);
    assert_eq!(found.len(), 1, "side {k}: {found:?}");
    found[0]
}

fn split_block(doc: Document) -> Brep {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = block(&f, [40.0, 40.0, 10.0].map(Length::from_mm), &doc)
        .unwrap()
        .body;
    let sides: Vec<FaceId> = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
        .iter()
        .flat_map(|n| faces(&body, *n, [-1.0; 3], [41.0; 3]))
        .collect();
    assert_eq!(sides.len(), 4);
    let mid = Frame::new(
        Point3::new(0.0, 0.0, 5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cut = Surface::Plane(Plane::new(mid));
    run(doc, |cx| {
        split_faces(&body, &sides, &[Tool::Surface(&cut)], cx)
    })
    .unwrap()
    .body
}

#[test]
fn upper_pieces_of_split_sides_move_out_one_after_the_other() {
    let doc = Document::default();
    let mut body = split_block(doc);
    assert!((vol(&body) - 16000.0).abs() < 1e-9 * 16000.0);
    for (k, want) in [16200.0, 16405.0, 16610.0, 16820.0].into_iter().enumerate() {
        let face = upper(&body, k);
        let done = run(doc, |cx| {
            offset_faces(&body, &[(face, Length::from_mm(1.0))], Join::Extend, cx)
        });
        body = match done {
            Ok(d) => d.body,
            Err(e) => panic!("copy {k}: {e}"),
        };
        let got = vol(&body);
        assert!(
            (got - want).abs() < 1e-9 * want,
            "copy {k}: {got} vs {want}"
        );
        assert_eq!(body.faces().count(), 11 + k, "copy {k}: one ledge more");
        let found = run(doc, |cx| {
            scx_check::check(&body, cx, scx_check::Scope::Full)
        })
        .unwrap();
        assert!(found.is_clean(), "copy {k}: {found:?}");
    }
}
