// Written for solidcorex. Apache-2.0.
//! SolidCraft's weld tacks (row PF3376): each tack a ball scaled to a dome, cut by the plate and
//! the stem it joins. The name follows SolidCraft's test.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::many_single_char_names,
    clippy::too_many_arguments
)]

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn run(a: &Brep, b: &Brep, which: BooleanOp) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, which, &mut cx).map(|d| d.body)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    made::block(
        &frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        size,
        &Document::default(),
    )
    .unwrap()
    .body
}

fn is_clean(b: &Brep) {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let r = scx_check::check(b, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(r.list.is_empty(), "{:?}", r.list);
}

// ---- PF3376: weld tack ---------------------------------------------------------------

/// SolidCraft `weld_build::tests::tacks_build_from_their_record` and
/// `weld_motion_tests::tacks_follow_their_stem_and_plate_read_back`: a plate block
/// (-50, -30, -8)..(50, 30, 0) and a stem block (-50, -4, 0)..(50, 4, 40); a tack weld along
/// their line (x, -4, 0), count mode, length 10, 3 tacks, centred at -45, 0, 45. Each tack is
/// the unit ball taken by the map with columns (t L/2, into r, side r), r = L/2.25, where
/// `into` = (0, -1, 1)/sqrt 2 and `side` is `into` turned -90 degrees about the path tangent
/// `t` (a reflection for t = +x), cut by the plate and then the stem.
fn tack(centre_x: f64, sign: f64, there: bool, pole: usize) -> Result<Brep, BooleanError> {
    tack_upto(centre_x, sign, there, pole, 4)
}

/// [`tack`]'s body after its first `ops` operations (1: the dome less the plate).
fn tack_upto(
    centre_x: f64,
    sign: f64,
    there: bool,
    pole: usize,
    ops: usize,
) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let (l, r) = (10.0, 10.0 / 2.25);
    let h = 0.5_f64.sqrt();
    let t = Vec3::new(sign, 0.0, 0.0);
    let into = Vec3::new(0.0, -h, h);
    // `into` turned -90 degrees about t = +x: (0, z, -y)
    let side = Vec3::new(0.0, sign * h, sign * h);
    // the parts "turned and moved" as the SolidCraft test does: 37 degrees about (1, 2, 3)
    // through the origin, then by (10, -20, 5)
    let moved = if there {
        Affine::translation(Vec3::new(10.0, -20.0, 5.0))
            * Affine::rotation(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(1.0, 2.0, 3.0),
                37f64.to_radians(),
            )
            .unwrap()
    } else {
        Affine::IDENTITY
    };
    let map = moved
        * Affine::from_axes(
            t * (l / 2.0),
            into * r,
            side * r,
            Point3::new(centre_x, -4.0, 0.0),
        );
    let place = |b: &Brep| {
        let mut d = b.edit();
        d.transform(&moved, &doc).unwrap();
        d.finish(&doc).unwrap().0
    };
    // the unit ball's pole axis and seam direction: where SolidCraft's ball has them is not
    // known here, so each of the three axes is tried
    let (pole_axis, seam) = [
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        ([0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
    ][pole];
    let unit = made::sphere(&frame([0.0; 3], pole_axis, seam), mm(1.0), &doc)
        .unwrap()
        .body;
    let mut d = unit.edit();
    d.transform(&map, &doc).unwrap();
    let dome = d.finish(&doc).unwrap().0;
    let plate = place(&cuboid([-50.0, -30.0, -8.0], [50.0, 30.0, 0.0]));
    let stem = place(&cuboid([-50.0, -4.0, 0.0], [50.0, 4.0, 40.0]));
    let cut = run(&dome, &plate, BooleanOp::Subtract)?;
    if ops == 1 {
        return Ok(cut);
    }
    let mut body = run(&cut, &stem, BooleanOp::Subtract)?;
    // `half_space(&body, plane, true)` for each flat face: the dome kept on the side of the
    // face's plane (through the foot) that its outward normal points to
    let foot = moved.apply(Point3::new(centre_x, -4.0, 0.0));
    for n in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, -1.0, 0.0)] {
        let n = moved.apply_vec(n);
        body = run(&body, &halfspace(n, foot), BooleanOp::Intersect)?;
    }
    Ok(body)
}

/// The half-space n.(x - at) >= 0 as a block 400 on a side.
fn halfspace(n: Vec3, at: Point3) -> Brep {
    let x = if n.y.abs() < 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    }
    .cross(n);
    let x = x * (1.0 / x.length());
    let y = n.cross(x);
    let s = 400.0;
    let o = at - x * (s / 2.0) - y * (s / 2.0);
    made::block(
        &Frame::new(o, n, x).unwrap(),
        [mm(s); 3],
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The three tacks of the weld, the path running +x or -x, the parts here or turned and moved,
/// each cut by the plate, by the stem and then kept on the inner side of the two faces' planes
/// (the `half_space` of SolidCraft's `dome`).
#[test]
fn tacks_build_from_their_record() {
    let mut refused = Vec::new();
    for there in [false, true] {
        for sign in [1.0, -1.0] {
            // the last tack's middle as the kernel's rounding leaves it: 1e-13 past 45, the ball's
            // pole 1e-13 beyond the plate's end face (the refusal of PF3376)
            for x in [-45.0, 0.0, 45.0, 45.0 + 1e-13] {
                match tack(x, sign, there, 0) {
                    Ok(b) => is_clean(&b),
                    Err(e) => refused.push(format!("x {x} sign {sign} moved {there}: {e}")),
                }
            }
        }
    }
    assert!(refused.is_empty(), "{refused:?}");
}

/// PF3434 step 2 (the coordinator's 12-12 ruling, tack-pole-2 Q1 (a)): the last tack's pole
/// past the plate's end face by `e` under the resolution, its path running -x. The dome less
/// the plate keeps a wafer past the end face, thinner than the resolution, between the end
/// face's half-disc and the dome: it is closed with the plate's top plane continued past the
/// end, so the body is the dome's half above that plane (volume (2/3) pi (L/2) r^2), Full
/// clean, with the wafer named [`scx_brep::op::Removal::Opened`] and recorded.
#[test]
fn a_wafer_past_the_plate_end_is_closed_by_the_top_plane() {
    let (l, r) = (10.0_f64, 10.0 / 2.25);
    let half = 2.0 / 3.0 * core::f64::consts::PI * (l / 2.0) * r * r;
    let mut failed = Vec::new();
    for e in [1e-9, 1e-8, 1e-7, 1e-6] {
        for there in [false, true] {
            let key = format!("e {e:e} moved {there}");
            let b = match tack_upto(45.0 + e, -1.0, there, 0, 1) {
                Ok(b) => b,
                Err(x) => {
                    failed.push(format!("{key}: {x}"));
                    continue;
                }
            };
            is_clean(&b);
            assert_eq!(b.faces().count(), 2, "{key}");
            let removed: f64 = b.removed().iter().map(|x| x.bound).sum();
            assert!(
                b.removed()
                    .iter()
                    .any(|x| x.how == scx_brep::op::Removal::Opened),
                "{key}"
            );
            let spec = scx_mass::MassSpec::new(scx_mass::RelAccuracy::new(1e-12).unwrap());
            let v = scx_mass::mass(
                &b,
                &spec,
                &mut Scratch::new(),
                &mut scx_num::budget::Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .volume;
            assert!(
                (v - half).abs() <= removed + 1e-9 * half,
                "{key}: {v} vs {half}"
            );
        }
    }
    assert!(failed.is_empty(), "{failed:?}");
}

/// PF3434 step 2 (the coordinator's 12-12 ruling on the tack-pole-8 trace, option (A); Brett's
/// 12-12 sub-resolution rule): the last tack's pole 1e-9 past the plate's end face, its path
/// running -x, in both frames. Once the plate has cut the dome (its wafer closed), the stem's
/// end face x = 50 leaves a sliver of the tip 1e-9 thick past it, and the stem's corner edge
/// lies on the tip within 1e-9 from the plate's top up to where it leaves the tip, 8.9e-5 up:
/// the one crossing of that edge with the tip inside the edge, its other past the edge's end
/// (`LineDip::Past`), and the wall between the edge and the tip proved under the resolution
/// all along it (`net_line_depth`). The sliver is gone with a warning and a record, never
/// refused: the stem's cut records one more removal than the plate's, and the four
/// operations leave the dome's quarter, (1/3) pi (L/2) r^2, Full clean (main builds the moved
/// frame so by a wider touch at op 0; the pin refuses op 1).
#[test]
fn a_sliver_past_the_stem_end_is_gone_with_a_record() {
    let (l, r) = (10.0_f64, 10.0 / 2.25);
    let quarter = core::f64::consts::PI * (l / 2.0) * r * r / 3.0;
    let e = 1e-9;
    for there in [false, true] {
        let opened = |b: &Brep| {
            b.removed()
                .iter()
                .filter(|x| x.how == scx_brep::op::Removal::Opened)
                .count()
        };
        let plate = tack_upto(45.0 + e, -1.0, there, 0, 1).unwrap();
        let stem = tack_upto(45.0 + e, -1.0, there, 0, 2).unwrap();
        is_clean(&stem);
        assert!(opened(&stem) > opened(&plate), "moved {there}");
        let b = tack_upto(45.0 + e, -1.0, there, 0, 4).unwrap();
        is_clean(&b);
        assert_eq!(b.faces().count(), 3, "moved {there}");
        let removed: f64 = b.removed().iter().map(|x| x.bound).sum();
        let spec = scx_mass::MassSpec::new(scx_mass::RelAccuracy::new(1e-12).unwrap());
        let v = scx_mass::mass(
            &b,
            &spec,
            &mut Scratch::new(),
            &mut scx_num::budget::Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .volume;
        assert!(
            (v - quarter).abs() <= removed + 1e-9 * quarter,
            "moved {there}: {v} vs {quarter}"
        );
    }
}

// ---- PF3434 (tack-review-1): an oblique cut beside an unrelated crossing --------------

/// The prism over `pts` (a closed polygon in `f`'s x, y plane), z 0..1 in `f`.
fn prism(pts: &[[f64; 2]], f: &Frame) -> Brep {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let segs = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    scx_make::extrude(
        &region,
        f,
        scx_make::Span::new(mm(0.0), mm(1.0)),
        &mut scx_brep::op::PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// `∫ -y (c0 + c1 y) dy` over `[a, b]`.
fn moment(a: f64, b: f64, c0: f64, c1: f64) -> f64 {
    -(c0 * (b * b - a * a) / 2.0 + c1 * (b * b * b - a * a * a) / 3.0)
}

/// tack-review-1 (PF3434): an oblique contact vertex beside an unrelated crossing keeps
/// main's outcome, in both frames. A is the prism over the flat roof (0, yv), (±2, yv - 0.2)
/// on the floor y = -2, z 0..1: its top face's ridge vertex stands `yv` (2e-5 to 8e-5) off
/// the line y = 0, z = 1 where B's bottom face, the plane through (0, 0, 1) tilted by
/// `tan` (0.1, 0.05) about x, crosses it at 5.7 or 2.9 degrees, so the vertex is cut onto
/// that section only obliquely. B is the block x in [-3, xb] over that plane: its side
/// edge on the plane crosses the section at x = xb (5e-6 to 1e-4), a crossing with no edge
/// to the vertex. Where it lies nearer the vertex's cut than the vertex itself (past the
/// reach and its gap), it may not stand in for the vertex's contact (the cut stays as on
/// main). Each answer is refused, as on main, or a Full-clean body at the closed form
/// `|A ∩ B| = tan ∫∫ -y` over A's section ∩ {y <= 0} ∩ {x <= xb}; the answers main builds
/// (the crossing within the reach of the cut, or past the roof's own crossings) build.
#[test]
fn an_oblique_vertex_beside_an_unrelated_crossing_keeps_its_cut() {
    let doc = Document::default();
    let turned = Affine::translation(Vec3::new(10.0, -20.0, 5.0))
        * Affine::rotation(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 2.0, 3.0),
            37f64.to_radians(),
        )
        .unwrap();
    for (moved, m) in [(false, Affine::IDENTITY), (true, turned)] {
        let place = |b: &Brep| {
            let mut d = b.edit();
            d.transform(&m, &doc).unwrap();
            d.finish(&doc).unwrap().0
        };
        for tan in [0.1_f64, 0.05] {
            for yv in [2e-5, 5e-5, 8e-5] {
                for xb in [5e-6, 1e-5, 2e-5, 4e-5, 1e-4] {
                    let roof = [
                        [0.0, yv],
                        [-2.0, yv - 0.2],
                        [-2.0, -2.0],
                        [2.0, -2.0],
                        [2.0, yv - 0.2],
                    ];
                    let a = place(&prism(&roof, &Frame::WORLD));
                    let c = 1.0 / (1.0 + tan * tan).sqrt();
                    let tilted = frame([0.0, 0.0, 1.0], [0.0, -tan * c, c], [1.0, 0.0, 0.0]);
                    let side = [[-3.0, -3.0], [xb, -3.0], [xb, 3.0], [-3.0, 3.0]];
                    let b = place(&prism(&side, &tilted));
                    // A's section at y is |x| <= w = 10 (yv - y) under the roof, cut at xb:
                    // width w + xb where xb < w, 2 w past it, and xb + 2 below the roof
                    let (eaves, past) = (yv - 0.2, yv - xb / 10.0);
                    let mut s = moment(-2.0, eaves, xb + 2.0, 0.0);
                    if past < 0.0 {
                        s += moment(eaves, past, 10.0 * yv + xb, -10.0)
                            + moment(past, 0.0, 20.0 * yv, -20.0);
                    } else {
                        s += moment(eaves, 0.0, 10.0 * yv + xb, -10.0);
                    }
                    let both = tan * s;
                    let builds = xb <= 1e-5 || (yv < 3e-5 && xb > 5e-5);
                    for (op, truth) in [
                        (BooleanOp::Intersect, both),
                        (BooleanOp::Subtract, 7.6 + 4.0 * yv - both),
                    ] {
                        let at = format!("moved {moved} tan {tan} yv {yv} xb {xb} {op:?}");
                        let Ok(r) = run(&a, &b, op) else {
                            assert!(!builds, "{at}: refused");
                            continue;
                        };
                        is_clean(&r);
                        let v = scx_mass::volume(
                            &r,
                            scx_mass::RelAccuracy::new(1e-12).unwrap(),
                            &mut Scratch::new(),
                            &mut scx_num::budget::Budget::unlimited(),
                            &Stop::new(),
                        )
                        .unwrap()
                        .value;
                        assert!((v - truth).abs() <= 1e-11, "{at}: {v} vs {truth}");
                    }
                }
            }
        }
    }
}
