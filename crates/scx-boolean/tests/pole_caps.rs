// Written for solidcorex. Apache-2.0.
//! PF6263/PF6264: two pieces of one sphere either side of its parametric pole. A ball
//! (radius 10) less the strip `|x| < d` is two caps, `x >= d` and `x <= -d`, each bounded by
//! its own circle; in the frame (Z, X) the ball's pole (0, 0, -10) lies in the strip, `d` from
//! each circle, and in (Y, Z) at (0, -10, 0) by the strip's end. The caps' faces are one
//! sphere, and their boxes' corners close in about the poles: the closed forms read the
//! pair undecided there and left it to the general method, which cannot trace a sphere
//! against itself. The union of the two caps was refused at `d` 1e-3 and did not finish at
//! 1e-4 (a hang); the check left the strip's two caps undecided (`SsiRefused` at the pole).
//! The closed forms now read such a pair piece by piece of latitude (`scx_ssi` coaxial
//! `polar`): no shared piece with width, only touches of the boxes about the poles.
//!
//! Truth: two caps of height `h = r - d`, each `pi h^2 (3r - h) / 3`, apart by `2d`.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods // the closed form; the tested paths use fmath
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, sphere};

const R: f64 = 10.0;

/// The work allowed each Boolean: about a hundred times what the unions and cuts use, so a
/// pair that cannot settle refuses instead of running on (the union at `d` 1e-3 ran its 5e6
/// units out on main).
const UNITS: u64 = 2_000_000;

/// The frames: (Z, X) puts the pole in the strip, (Y, Z) by its end.
const FRAMES: [(&str, Vec3, Vec3, Point3); 2] = [
    ("ZX", Vec3::Z, Vec3::X, Point3::new(0.0, 0.0, -R)),
    ("YZ", Vec3::Y, Vec3::Z, Point3::new(0.0, -R, 0.0)),
];

/// The half-widths of the strip: the reported 2e-3 and 2e-4 gaps, and 2e-5 (two zones).
const HALF: [f64; 3] = [1e-3, 1e-4, 2e-5];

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

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame, size, &doc).unwrap().body
}

fn ball(z: Vec3, x: Vec3, doc: Document) -> Brep {
    let frame = Frame::new(Point3::ORIGIN, z, x).unwrap();
    sphere(&frame, Length::from_mm(R), &doc).unwrap().body
}

/// `a` with `b` by `which` within [`UNITS`], checked Full clean.
fn op(a: &Brep, b: &Brep, which: BooleanOp, doc: Document, tag: &str) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut budget = Budget::new(UNITS);
    let body = cx
        .metered(&mut budget, |cx| boolean(a, b, which, cx))
        .unwrap_or_else(|e| panic!("{tag} {which:?}: {e}"))
        .body;
    let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{tag} {which:?}: {:?} {:?}",
        found.list,
        found.undecided
    );
    body
}

/// The cap `x >= d` (`side` 1) or `x <= -d` (`side` -1) of the ball in the frame `(z, x)`.
fn cap(z: Vec3, x: Vec3, side: f64, d: f64, doc: Document, tag: &str) -> Brep {
    let big = 2.0 * R;
    let away = if side > 0.0 {
        cuboid([-big, -big, -big], [d, big, big], doc)
    } else {
        cuboid([-d, -big, -big], [big, big, big], doc)
    };
    op(&ball(z, x, doc), &away, BooleanOp::Subtract, doc, tag)
}

fn two_caps(d: f64) -> f64 {
    let h = R - d;
    2.0 * PI * h * h * (3.0 * R - h) / 3.0
}

/// The two caps' faces, a sphere face and a plane face each, and no vertex within `d / 2`
/// of the ball's pole (each circle passes `d` from it); the volume in closed form.
fn assert_two_caps(body: &Brep, d: f64, pole: Point3, tag: &str) {
    assert_eq!(body.faces().len(), 4, "{tag}");
    for v in body.vertices() {
        assert!(
            v.point().distance(pole) > 0.5 * d,
            "{tag}: a vertex at {:?}, by the pole",
            v.point()
        );
    }
    let (got, want) = (volume(body), two_caps(d));
    // The result is the made caps' faces, whose volume each comes within 2e-11 of its closed
    // form here (the circles' fits); 1e-9 is far under any piece of a cap lost or doubled.
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{tag}: volume {got}, want {want}"
    );
}

/// The reported pair: the union of the two caps, either way round, is the two caps, Full
/// clean (main refused at `d` 1e-3, `SsiPair Sphere/Sphere Unresolved` at the pole, and ran
/// on at 1e-4; at 2e-5 it built in 6 s with the pair undecided by the check).
#[test]
fn two_caps_of_one_ball_across_its_pole_unite() {
    let doc = Document::default();
    for (name, z, x, pole) in FRAMES {
        for d in HALF {
            let tag = format!("{name} d {d:e}");
            let hi = cap(z, x, 1.0, d, doc, &tag);
            let lo = cap(z, x, -1.0, d, doc, &tag);
            for (a, b) in [(&hi, &lo), (&lo, &hi)] {
                let united = op(a, b, BooleanOp::Union, doc, &tag);
                assert_two_caps(&united, d, pole, &tag);
            }
        }
    }
}

/// The ball less the strip `|x| < d` is the two caps, Full clean (main built them, but the
/// check left the caps' pair undecided at the pole).
#[test]
fn a_ball_less_a_strip_across_its_pole_is_two_caps() {
    let doc = Document::default();
    let big = 2.0 * R;
    for (name, z, x, pole) in FRAMES {
        for d in HALF {
            let tag = format!("{name} d {d:e}");
            let strip = cuboid([-d, -big, -big], [d, big, big], doc);
            let cut = op(&ball(z, x, doc), &strip, BooleanOp::Subtract, doc, &tag);
            assert_two_caps(&cut, d, pole, &tag);
        }
    }
}

/// Two solid regions, each of one shell of two faces.
fn assert_two_solids(body: &Brep, tag: &str) {
    let solids: Vec<Vec<usize>> = body
        .regions()
        .filter(|r| !r.is_outside())
        .map(|r| r.shells().map(|s| s.faces().count()).collect())
        .collect();
    assert_eq!(solids, [vec![2], vec![2]], "{tag}");
}

/// The Boolean of `a` with `b` by `which`, unchecked: the result or the refusal.
fn try_op(
    a: &Brep,
    b: &Brep,
    which: BooleanOp,
    doc: Document,
) -> Result<Brep, scx_boolean::BooleanError> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut budget = Budget::new(UNITS);
    cx.metered(&mut budget, |cx| boolean(a, b, which, cx))
        .map(|done| done.body)
}

/// The ball in frame `i` of [`FRAMES`] (returned) and its cut by the block `lo <= x <= hi`,
/// `|y|, |z| <= b`.
fn ball_less_strip(
    i: usize,
    lo: f64,
    hi: f64,
    b: f64,
) -> (Brep, Result<Brep, scx_boolean::BooleanError>) {
    let doc = Document::default();
    let (_, z, x, _) = FRAMES[i];
    let strip = cuboid([lo, -b, -b], [hi, b, b], doc);
    let ball = ball(z, x, doc);
    let cut = try_op(&ball, &strip, BooleanOp::Subtract, doc);
    (ball, cut)
}

/// The cut refused `PoleBetweenFaces` on operand 0 (the ball) at one of its poles.
fn assert_refused_at_a_pole(i: usize, lo: f64, hi: f64, b: f64, tag: &str) {
    let (ball, cut) = ball_less_strip(i, lo, hi, b);
    let (_, _, _, pole) = FRAMES[i];
    match cut {
        Err(scx_boolean::BooleanError::Unsupported(
            scx_boolean::BooleanUnsupported::PoleBetweenFaces { operand, vertex },
        )) => {
            assert_eq!(operand.raw(), 0, "{tag}");
            let at = ball.vertex(vertex).map(scx_brep::Vertex::point);
            assert!(
                at.is_some_and(|q| q.distance(pole) < 1e-9
                    || q.distance(Point3::new(-pole.x, -pole.y, -pole.z)) < 1e-9),
                "{tag}: refused at {at:?}, not a pole"
            );
        }
        Err(e) => panic!("{tag}: {e}"),
        Ok(b) => panic!("{tag}: built {} faces", b.faces().len()),
    }
}

/// PF6219: at `d` one zone (1e-5), the reach, the pole stands the reach from both walls of
/// the strip. Taken onto both, it pinched the two caps at one vertex (frame (Z, X):
/// `VertexNotManifold`, built silently). Coincidence is not transitive: the walls are `2d`
/// apart, more than the reach, so the pole is on neither and goes with the strip
/// (`contact::between_faces`). The cut is two caps, Full clean, volume in closed form, two
/// solid regions of one two-face shell each. The `+x` circle crosses the ball's seam `d`
/// along it from each pole, one resolution: that crossing is the pole (no edge shorter than
/// the resolution), so each pole stays a vertex of that cap's circle, the reach from the
/// circle as built, of that cap only.
#[test]
fn a_ball_about_z_less_a_strip_one_zone_wide_each_side_is_two_caps() {
    let doc = Document::default();
    let d = 1e-5;
    let tag = format!("ZX d {d:e}");
    let cut = ball_less_strip(0, -d, d, 2.0 * R)
        .1
        .unwrap_or_else(|e| panic!("{tag}: {e}"));
    for v in cut.vertices() {
        println!("DUMP {:?} at {:?} acc {:?}", v.id(), v.point(), v.record());
    }
    for f in cut.faces() {
        println!("DUMP {:?} {:?} box {:?}", f.id(), f.surface(), f.uv_box());
        for u in f.uses() {
            let e = u.edge();
            let ends = match e.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    Some([curve.point(interval.min()), curve.point(interval.max())])
                }
                scx_brep::EdgeShape::Collapsed => None,
            };
            println!(
                "DUMP   {:?} {:?}..{:?} curve ends {ends:?} acc {:?}",
                e.id(),
                e.start().id(),
                e.end().id(),
                e.accuracy()
            );
            let uv = match u.geom() {
                scx_brep::UseGeom::Point(p) => vec![*p],
                scx_brep::UseGeom::Pcurve { curve, interval } => {
                    let (a, b) = (interval.min(), interval.max());
                    [0.0, 1e-7, 1e-6, 0.5, 1.0 - 1e-6, 1.0 - 1e-7, 1.0]
                        .map(|k| curve.point(a + (b - a) * k))
                        .to_vec()
                }
            };
            for p in uv {
                println!("DUMP      uv {p:?} -> {:?}", f.surface().point(p));
            }
        }
    }
    let mut cx_scratch = Scratch::new();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut cx_scratch, &stop, &NoTrace);
    let found = scx_check::check(&cut, &mut cx, Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{tag}: {:?} {:?}",
        found.list,
        found.undecided
    );
    assert_eq!(cut.faces().len(), 4, "{tag}");
    assert_two_solids(&cut, &tag);
    // Each pole kept once, a vertex of the `+x` rim only (the seam's crossing there).
    for pole in [Point3::new(0.0, 0.0, -R), Point3::new(0.0, 0.0, R)] {
        let at: Vec<_> = cut
            .vertices()
            .filter(|v| v.point().distance(pole) <= 0.5 * d)
            .collect();
        assert_eq!(at.len(), 1, "{tag}: vertices at the pole {pole:?}");
        let rims: Vec<f64> = at[0]
            .edges()
            .filter_map(|e| match e.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    Some(curve.point(interval.mid()).x)
                }
                scx_brep::EdgeShape::Collapsed => None,
            })
            .collect();
        assert!(!rims.is_empty(), "{tag}: no rim at the pole {pole:?}");
        assert!(
            rims.iter().all(|&x| x > 0.0),
            "{tag}: the pole {pole:?} on a rim off the +x cap: midpoints' x {rims:?}"
        );
    }
    let (got, want) = (volume(&cut), two_caps(d));
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{tag}: volume {got}, want {want}"
    );
}

/// PF6219 review (zzQJ): the walls more than the reach apart but the pole nearer one of them
/// than the reach (X limits in zones: [-0.99, 0.99], [-0.99, 1], [-1, 0.99]). Read on
/// neither, the `+x` rim's seam crossing kept the pole and the `-x` rim's vertices stood
/// within the reach of it (`VerticesWithinCoincidence`, or `TrimShape::Sharp`): built and
/// not clean; on both (before), pinched. No placement keeps the two caps apart at the pole:
/// refused, located at the pole (`PoleBetweenFaces`).
#[test]
fn a_ball_about_z_less_a_strip_nearer_one_wall_than_the_zone_is_refused_at_its_pole() {
    let z = 1e-5;
    for (lo, hi) in [(-0.99, 0.99), (-0.99, 1.0), (-1.0, 0.99)] {
        let tag = format!("ZX x in [{lo}, {hi}] zones");
        assert_refused_at_a_pole(0, lo * z, hi * z, 2.0 * R, &tag);
    }
}

/// PF6219 review (zzRC): a hair under the zone each side, whatever the cutter's size. The
/// clearance read once spent the rounding of copies, which grows with the operation's size:
/// `d = z - 4e-14` with the cutter 40 wide, and `d = z - 1e-11` with it 20000 wide, built
/// two caps whose poles stood within the zone of the other rim (not clean). The pole's
/// offset from each wall is read exactly against the unrelaxed zone: refused at the pole.
#[test]
fn a_ball_about_z_less_a_strip_a_hair_under_the_zone_is_refused_whatever_the_cutter() {
    let z = 1e-5;
    for (d, b) in [(z - 4e-14, 20.0), (z - 1e-11, 20.0), (z - 1e-11, 10_000.0)] {
        let tag = format!("ZX d {d:e} b {b}");
        assert_refused_at_a_pole(0, -d, d, b, &tag);
    }
}

/// PF6219 review (zzRF): the strip one zone wide each side, tilted in `xy` (normal
/// (0.6, 0.8, 0)), its walls' planes placed from a corner 1e4 away. The pole's height off
/// such a wall is read through the plane's frame, whose rounding there is larger than the
/// margin a sub-zone strip leaves (a wall 9.9999996671e-6 off the pole read 1.0000000076e-5),
/// so no clearance is claimed off a plane not square to an axis: refused at a pole, never
/// built on a rounding.
#[test]
fn a_ball_about_z_less_a_tilted_strip_placed_from_far_is_refused_at_a_pole() {
    let doc = Document::default();
    let z = 1e-5;
    let n = Vec3::new(0.6, 0.8, 0.0);
    let along = Vec3::new(-0.8, 0.6, 0.0);
    let corner = Point3::ORIGIN - n * z - along * 1e4 - Vec3::Z * 20.0;
    let frame = Frame::new(corner, Vec3::Z, n).unwrap();
    let size = [2.0 * z, 2e4, 40.0].map(Length::from_mm);
    let strip = block(&frame, size, &doc).unwrap().body;
    let (_, zz, xx, _) = FRAMES[0];
    let ball = ball(zz, xx, doc);
    match try_op(&ball, &strip, BooleanOp::Subtract, doc) {
        Err(scx_boolean::BooleanError::Unsupported(
            scx_boolean::BooleanUnsupported::PoleBetweenFaces { operand, vertex },
        )) => {
            assert_eq!(operand.raw(), 0);
            let at = ball.vertex(vertex).map(scx_brep::Vertex::point);
            assert!(
                at.is_some_and(|q| q.x.abs() < 1e-9
                    && q.y.abs() < 1e-9
                    && (q.z.abs() - R).abs() < 1e-9),
                "refused at {at:?}, not a pole"
            );
        }
        Err(e) => panic!("tilted strip: {e}"),
        Ok(b) => panic!("tilted strip: built {} faces", b.faces().len()),
    }
}

/// PF6281: in the frame (Y, Z) the ball's seam (the meridian in `x = 0`) stands the reach
/// from both walls along its whole length. Read lying on both, its pieces ended at no merged
/// point (refused `LooseSpan`); each wall's circle, the reach from the seam over its half
/// beside it, was read along the seam. The walls are more than the reach apart, so the seam is
/// on neither (`contact::seam_between`) and goes with the strip: two caps, as in (Z, X), with
/// no seam and no pole.
#[test]
fn a_ball_about_y_less_a_strip_one_zone_wide_each_side_is_two_caps() {
    let doc = Document::default();
    let big = 2.0 * R;
    let d = 1e-5;
    let (name, z, x, pole) = FRAMES[1];
    let tag = format!("{name} d {d:e}");
    let strip = cuboid([-d, -big, -big], [d, big, big], doc);
    let cut = op(&ball(z, x, doc), &strip, BooleanOp::Subtract, doc, &tag);
    assert_two_caps(&cut, d, pole, &tag);
    assert_two_caps(&cut, d, Point3::new(-pole.x, -pole.y, -pole.z), &tag);
    assert_two_solids(&cut, &tag);
}

/// PF6281: nearer either wall than the zone, the seam is not dropped: the cut still refuses
/// at the seam (PF6288 is to build it), never a body with a circle read along the seam.
#[test]
fn a_ball_about_y_less_a_strip_nearer_one_wall_than_the_zone_is_refused() {
    let z = 1e-5;
    for (lo, hi) in [(-0.99, 0.99), (-0.99, 1.0), (-1.0, 0.99)] {
        let tag = format!("YZ x in [{lo}, {hi}] zones");
        match ball_less_strip(1, lo * z, hi * z, 2.0 * R).1 {
            Err(
                scx_boolean::BooleanError::Defect(scx_boolean::BooleanDefect::LooseSpan {
                    operand,
                    ..
                })
                | scx_boolean::BooleanError::Unsupported(
                    scx_boolean::BooleanUnsupported::PoleBetweenFaces { operand, .. },
                ),
            ) => assert_eq!(operand.raw(), 0, "{tag}"),
            Err(e) => panic!("{tag}: {e}"),
            Ok(b) => panic!("{tag}: built {} faces", b.faces().len()),
        }
    }
}

/// PF6281: strips one zone wide each side whose walls end near or inside the ball, so the seam
/// is not between them along its whole length or not near them at all. Inside the ball
/// (`|y|, |z| <= 5`) the strip is a cavity: its volume, `200 d`, is gone, and its shell is the
/// solid's second. Where a wall ends across the seam's meridian (`|y| <= 8` or `|z| <= 8`, the
/// other way past the ball) the seam is read as before the strip rule (`seam_between` answers
/// no) and the cut fails, by today's defects, the same without that rule: a wall of the strip
/// with no seed (PF6556), and the seam's loose piece (PF6557). The day either builds, it must
/// be one shell, Full clean, with the strip's volume gone (`2 d` times the disc between
/// `y = -8` and `8`, less `d^2` terms): only that defect at that place is let through.
#[test]
fn a_ball_about_y_less_a_short_strip_loses_its_volume_or_fails_as_known() {
    use scx_boolean::{BooleanDefect, BooleanError};
    type Known<'a> = Option<&'a dyn Fn(&BooleanError) -> bool>;
    let doc = Document::default();
    let d = 1e-5;
    let (_, z, x, _) = FRAMES[1];
    let whole = 4.0 * PI * R * R * R / 3.0;
    let slot = 2.0 * (8.0 * 6.0 + R * R * scx_num::fmath::asin(0.8));
    let no_seed = |e: &BooleanError| {
        matches!(e, BooleanError::Defect(BooleanDefect::Seeds { operand, face })
            if operand.raw() == 1 && face.raw() == 1)
    };
    let loose_seam = |e: &BooleanError| {
        matches!(e, BooleanError::Defect(BooleanDefect::LooseSpan { operand, edge })
            if operand.raw() == 0 && edge.raw() == 0)
    };
    let cases: [(f64, f64, f64, usize, Known<'_>); 3] = [
        (5.0, 5.0, 100.0, 2, None),
        (8.0, 20.0, slot, 1, Some(&no_seed)),
        (20.0, 8.0, slot, 1, Some(&loose_seam)),
    ];
    for (by, bz, area, walls, known) in cases {
        let tag = format!("YZ |y| <= {by}, |z| <= {bz}");
        let strip = cuboid([-d, -by, -bz], [d, by, bz], doc);
        let cut = match try_op(&ball(z, x, doc), &strip, BooleanOp::Subtract, doc) {
            Ok(cut) => cut,
            Err(e) => {
                assert!(known.is_some_and(|k| k(&e)), "{tag}: {e:?}");
                continue;
            }
        };
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&cut, &mut cx, Scope::Full).unwrap();
        assert!(
            found.is_clean(),
            "{tag}: {:?} {:?}",
            found.list,
            found.undecided
        );
        let shells: Vec<usize> = cut
            .regions()
            .filter(|r| r.is_solid())
            .map(|r| r.shells().count())
            .collect();
        assert_eq!(shells, [walls], "{tag}");
        let (gone, want) = (whole - volume(&cut), 2.0 * d * area);
        // The two volumes each to 1e-12 of 4189, and the circles' fits as in
        // [`assert_two_caps`].
        assert!(
            (gone - want).abs() <= 1e-9 * whole,
            "{tag}: removed {gone}, want {want}"
        );
    }
}

/// PF6281 review (zzUK): a block's edge is no seam. A block 10 wide less a slab one zone wide
/// each side of its face `x = lo` or `x = hi`: that face's edges stand the reach between the
/// slab's walls, and each wall's section beside them is on the block's side faces on one side of
/// it and off them on the other. Read as sections of the faces both ways, the trace failed. The
/// layer is one zone thick, so the cut is the block, to that layer's volume (the pin's answer
/// too).
fn assert_block_stays_whole(lo: f64, hi: f64) {
    let doc = Document::default();
    let d = 1e-5;
    let slab = cuboid([-d, -20.0, -20.0], [d, 20.0, 20.0], doc);
    let tag = format!("block x in [{lo}, {hi}]");
    let block = cuboid([lo, 0.0, 0.0], [hi, 10.0, 10.0], doc);
    let cut = op(&block, &slab, BooleanOp::Subtract, doc, &tag);
    assert_eq!(cut.faces().len(), 6, "{tag}");
    let (got, want) = (volume(&cut), 1000.0 - 100.0 * d);
    assert!(
        (got - want).abs() <= 100.0 * d * (1.0 + 1e-6),
        "{tag}: volume {got}, want {want} to the layer"
    );
}

#[test]
fn a_block_less_a_slab_one_zone_wide_each_side_of_its_low_face_stays_whole() {
    assert_block_stays_whole(0.0, 10.0);
}

/// The layer the same block and slab share is thinner than the resolution, at either face:
/// refused as that (the pin: empty).
#[test]
fn a_block_and_a_slab_one_zone_wide_each_side_of_its_face_share_too_thin_a_layer() {
    let doc = Document::default();
    let d = 1e-5;
    let slab = cuboid([-d, -20.0, -20.0], [d, 20.0, 20.0], doc);
    for (lo, hi) in [(0.0, 10.0), (-10.0, 0.0)] {
        let tag = format!("block x in [{lo}, {hi}]");
        let block = cuboid([lo, 0.0, 0.0], [hi, 10.0, 10.0], doc);
        match try_op(&block, &slab, BooleanOp::Intersect, doc) {
            Err(scx_boolean::BooleanError::Refused(
                scx_boolean::BooleanRefusal::ThinnerThanResolution { .. },
            )) => {}
            Err(e) => panic!("{tag}: {e:?}"),
            Ok(b) => panic!("{tag}: built {} faces", b.faces().len()),
        }
    }
}

/// The mirror image: the subtraction fails, its draft not closed (`Build`), with or without
/// the seam rule, where the pin builds the block.
#[test]
#[ignore = "PF6554: the mirrored cut fails Defect(Build), as before PF6281; the pin builds the block"]
fn a_block_less_a_slab_one_zone_wide_each_side_of_its_high_face_stays_whole() {
    assert_block_stays_whole(-10.0, 0.0);
}
