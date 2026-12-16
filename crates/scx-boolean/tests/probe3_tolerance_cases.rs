// Written for solidcorex. Apache-2.0.
//! Pin boolean PRs of the unclear-probe-3 slice (#28498, #28534, #29303), each pin test run as
//! an scx test. The pin's tests, their inputs and what they assert are in each test's doc.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Done<NoItems>, BooleanError> {
    with_cx(|cx| boolean(a, b, op, cx))
}

fn vol(b: &Brep, rel: f64) -> f64 {
    volume(
        b,
        RelAccuracy::new(rel).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The Full check finds nothing and the body is a solid.
fn sound(b: &Brep, what: &str) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
}

/// Pin #28498, `solidcore-ops/tests/boolean.rs::two_small_crossing_cylinders_with_close_seams_close_their_loop`:
/// two cylinders of radius 0.05 and `r2` in {0.05001, 0.050003, 0.04999}, 0.3 long, crossing at
/// right angles through the origin (axes x and y, from -0.15), the first's seam at 0.6131 rad
/// about x (direction (0, cos, sin)) and the second's at (-cos, 0, sin). The curve where the
/// walls meet crosses the two seams 8.1e-6 apart. The pin's asserts: intersection and
/// difference are built, valid at the Full check, the intersection's volume between the
/// Steinmetz volumes `16 r^3 / 3` of the smaller and the larger radius, and
/// intersection + difference = the first cylinder, `pi r1^2 0.3`, to 1e-9 relative.
#[test]
#[ignore = "PF5035 #28498 VertexNotManifold"]
fn probe3_small_crossing_cylinders_with_close_seams_close_their_loop() {
    let (s, c) = (fmath::sin(0.6131), fmath::cos(0.6131));
    let doc = Document::default();
    let cylinder = |base: [f64; 3], axis: [f64; 3], seam: [f64; 3], radius: f64| {
        made::cylinder(&frame(base, axis, seam), mm(radius), mm(0.3), &doc)
            .unwrap()
            .body
    };
    let r1 = 0.05;
    for r2 in [0.05001, 0.050003, 0.04999] {
        let a = cylinder([-0.15, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, c, s], r1);
        let b = cylinder([0.0, -0.15, 0.0], [0.0, 1.0, 0.0], [-c, 0.0, s], r2);
        let mut got = [0.0; 2];
        for (slot, op) in [BooleanOp::Intersect, BooleanOp::Subtract]
            .into_iter()
            .enumerate()
        {
            let out = run(&a, &b, op)
                .unwrap_or_else(|e| panic!("{r2} {op:?}: {e:?}"))
                .body;
            sound(&out, &format!("{r2} {op:?}"));
            got[slot] = vol(&out, 1e-12);
        }
        let (lo, hi) = if r2 > r1 { (r1, r2) } else { (r2, r1) };
        let steinmetz = |r: f64| 16.0 * r * r * r / 3.0;
        assert!(
            steinmetz(lo) <= got[0] && got[0] <= steinmetz(hi),
            "{r2}: intersection {} outside [{}, {}]",
            got[0],
            steinmetz(lo),
            steinmetz(hi)
        );
        let first = PI * r1 * r1 * 0.3;
        assert!(
            (got[0] + got[1] - first).abs() <= 1e-9 * first,
            "{r2}: intersection {} + difference {} against {first}",
            got[0],
            got[1]
        );
    }
}

/// A line of the pin's cavity outline.
fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
}

/// The cavity's target of pin #28534 (`solidcore-ops/tests/boolean.rs::cylinder_cut_end_face_tangent_to_cavity_cylinder`):
/// the square -20..20 less a hole outline of lines and two clockwise arcs (centre
/// (5e-5, -1e-4) radius 6.85 from 297.34 to 292.66 degrees, and centre
/// (4.410682195484292e-5, -9.999244314007482e-5) radius 7.999902733372651 from -75 to -105
/// degrees), extruded -50 to 50. The arcs run between the neighbouring lines' ends as given.
fn grazing_target() -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let outer = vec![
        line([-20.0, -20.0], [20.0, -20.0]),
        line([20.0, -20.0], [20.0, 20.0]),
        line([20.0, 20.0], [-20.0, 20.0]),
        line([-20.0, 20.0], [-20.0, -20.0]),
    ];
    let hole = vec![
        line([8.0, -4.93], [4.93, -8.0]),
        line([4.93, -8.0], [3.1460482294880463, -6.084933205607042]),
        Segment::arc(
            p(5e-5, -0.0001),
            p(3.1460482294880463, -6.084933205607042),
            p(2.6390940664145384, -6.321330054451896),
            Sense::Reversed,
        ),
        line(
            [2.6390940664145384, -6.321330054451896],
            [2.070550139026354, -7.72741831861739],
        ),
        Segment::arc(
            p(4.410682195484292e-5, -9.999244314007482e-5),
            p(2.070550139026354, -7.72741831861739),
            p(-2.070544229719008, -7.727396265010318),
            Sense::Reversed,
        ),
        line([-2.070544229719008, -7.727396265010318], [-4.93, -8.0]),
        line([-4.93, -8.0], [-8.0, -4.93]),
        line([-8.0, -4.93], [8.0, -4.93]),
    ];
    let doc = Document::default();
    let region = Region::new(outer, vec![hole], doc.resolution()).unwrap();
    made::extrude(
        &region,
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Span::new(mm(-50.0), mm(50.0)),
        &doc,
    )
    .unwrap()
    .body
}

/// The cutting cylinder of #28534: radius 9, seam at 0.6131 rad, base at (0, 21, 25) on the
/// sketch plane with x (1, 0, 0), y (0, 0, 1), so its axis runs along -y, `height` long.
fn grazing_cutter(height: f64) -> Brep {
    let (s, c) = (fmath::sin(0.6131), fmath::cos(0.6131));
    made::cylinder(
        &frame([0.0, 21.0, 25.0], [0.0, -1.0, 0.0], [c, 0.0, s]),
        mm(9.0),
        mm(height),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// Pin #28534 (solidcraft#27975), `solidcore-ops/tests/boolean.rs::cylinder_cut_end_face_tangent_to_cavity_cylinder`:
/// a blind cylinder cut whose flat end lands at y = -8.0, grazing the cavity's cylindrical arc
/// face (`y_min` about -8.0000027, inside the 1e-5 contact tolerance), splits the cavity face
/// cleanly: a valid, one-solid result whose volume falls strictly from height 28.99 to 29.0 to
/// 29.01.
#[test]
fn probe3_cylinder_cut_end_face_tangent_to_cavity_cylinder() {
    let cut_at = |height: f64| {
        let out = run(
            &grazing_target(),
            &grazing_cutter(height),
            BooleanOp::Subtract,
        )
        .unwrap_or_else(|e| panic!("height {height}: {e:?}"))
        .body;
        sound(&out, &format!("height {height}"));
        let solids = out.regions().filter(|r| r.is_solid()).count();
        assert_eq!(solids, 1, "height {height}");
        vol(&out, 1e-10)
    };
    let (v_short, v_tangent, v_deep) = (cut_at(28.99), cut_at(29.0), cut_at(29.01));
    assert!(
        v_short > v_tangent && v_tangent > v_deep,
        "volumes must decrease monotonically across tangency: 28.99={v_short}, 29.0={v_tangent}, 29.01={v_deep}"
    );
}

/// Pin #28534, the same test's second half: the graze depth `d` swept across the contact
/// tolerance band (1e-6, 2.7258e-6, 4e-6, 5e-6, 6e-6, 8e-6, 2e-5 above the arc face's lowest
/// point, `height = 21 - (ymin + d)`): every depth gives a valid one-solid body whose volume
/// increases with `d`, or (only at 6e-6) a clean refusal, never an invalid body.
#[test]
#[ignore = "PF5036 #28534 FacesCross undecided"]
fn probe3_cylinder_cut_graze_depths_across_the_contact_band() {
    let ymin = -9.999244314007482e-5 - 7.999902733372651;
    let mut prev: Option<(f64, f64)> = None;
    for (d, must_succeed) in [
        (1e-6, true),
        (2.7258e-6, true),
        (4e-6, true),
        (5e-6, true),
        (6e-6, false),
        (8e-6, true),
        (2e-5, true),
    ] {
        let height = 21.0 - (ymin + d);
        match run(
            &grazing_target(),
            &grazing_cutter(height),
            BooleanOp::Subtract,
        ) {
            Ok(done) => {
                assert!(done.body.faces().next().is_some(), "d={d:e}: empty cut");
                sound(&done.body, &format!("d={d:e} (height {height})"));
                let solids = done.body.regions().filter(|r| r.is_solid()).count();
                assert_eq!(solids, 1, "d={d:e}");
                let v = vol(&done.body, 1e-10);
                if let Some((pd, pv)) = prev {
                    assert!(
                        v > pv,
                        "volume did not increase from d={pd:e} ({pv}) to d={d:e} ({v})"
                    );
                }
                prev = Some((d, v));
            }
            Err(e) => assert!(
                !must_succeed,
                "d={d:e} (height {height}): expected a valid cut, got {e:?}"
            ),
        }
    }
}

/// The tiny box and torus of pin #29303: the box at (5e-5, -5e-5, -1e-4) of 1e-4 x 1e-4 x
/// 2e-4 and the torus at the origin, major 1e-4, minor 3e-5, with their intersection and
/// difference.
fn tiny(op: BooleanOp) -> Brep {
    let doc = Document::default();
    let b = made::block(
        &frame([5e-5, -5e-5, -1e-4], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [mm(1e-4), mm(1e-4), mm(2e-4)],
        &doc,
    )
    .unwrap()
    .body;
    let t = made::torus(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(1e-4),
        mm(3e-5),
        &doc,
    )
    .unwrap()
    .body;
    run(&b, &t, op)
        .unwrap_or_else(|e| panic!("tiny-scale box / torus {op:?} failed: {e:?}"))
        .body
}

/// Pin #29303, `solidcore/tests/max_solve_branches_tiny_torus.rs::max_solve_branches_tiny_torus_booleans_finish`
/// (nightly there): the intersection and the difference of the tiny box and torus are valid
/// solids of the analytic volumes, 2.97483218427e-13 (the intersection; the overlap is
/// integrated over the box's x >= a and |y| <= a with a = R / 2, torus height
/// `2 sqrt(r^2 - (rho - R)^2)`) and `2e-12 - overlap` (the difference), to 1e-4 relative.
#[test]
#[ignore = "PF5028 #29303 volume off"]
fn probe3_tiny_box_and_torus_booleans_close() {
    let overlap = 2.974_832_184_27e-13;
    for (op, want) in [
        (BooleanOp::Intersect, overlap),
        (BooleanOp::Subtract, 2e-12 - overlap),
    ] {
        let out = tiny(op);
        sound(&out, &format!("{op:?}"));
        let v = vol(&out, 1e-8);
        assert!(
            (v - want).abs() <= 1e-4 * want,
            "{op:?}: volume {v:e}, expected {want:e}"
        );
    }
}

/// Pin #29303, the same test's counts: the intersection has 6 faces, 11 edges and 7 vertices
/// (six cut arcs and three seam edges, plus two chords and four planar faces); the difference
/// 8 faces, 23 edges and 15 vertices (the box's six faces and eight corners, two box edges
/// replaced by two segments each: fourteen straight edges). scx counts its own faces, edges
/// and vertices, so this may differ without the body being wrong; it is its own test so the
/// volume test above stands apart.
#[test]
#[ignore = "PF5028 #29303 counts differ"]
fn probe3_tiny_box_and_torus_counts() {
    for (op, want) in [
        (BooleanOp::Intersect, (6, 11, 7)),
        (BooleanOp::Subtract, (8, 23, 15)),
    ] {
        let out = tiny(op);
        assert_eq!(
            (out.faces().len(), out.edges().len(), out.vertices().len()),
            want,
            "{op:?}: face, edge and vertex counts"
        );
    }
}
