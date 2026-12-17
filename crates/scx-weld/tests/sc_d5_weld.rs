// Written for solidcorex. Apache-2.0.
//! The kernel half of SolidCraft's fillet-weld tests on a notched tee (batch D5 of the test
//! delta, PF5057; SolidCraft `crates/feature-weld/src/weld_fillet.rs`, #28970 review). The
//! feature's face pick that finds the joint past the notch is SolidCraft's: here the two
//! stretches are the two edges of the inside corner, beside the notch, and their beads are
//! held to the triangles along them and to their legs' reach.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_weld::{BeadEnd, BeadJoint, BeadRun, Crown, Joint, Legs, Weld, beads};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// A box with a corner at `o`, sized `s`.
fn slab(o: [f64; 3], s: [f64; 3]) -> Brep {
    let d = Document::default();
    let seg = |a: [f64; 2], b: [f64; 2]| Segment::Line {
        start: Point2::new(a[0], a[1]),
        end: Point2::new(b[0], b[1]),
    };
    let r = [[0.0, 0.0], [s[0], 0.0], [s[0], s[1]], [0.0, s[1]]];
    let outer = (0..4).map(|i| seg(r[i], r[(i + 1) % 4])).collect();
    let region = Region::new(outer, Vec::new(), d.resolution()).unwrap();
    let frame = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    extrude(
        &region,
        &frame,
        Span::new(Length::ZERO, mm(s[2])),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    boolean(a, b, how, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// SolidCraft's `notched_tee`: a web 10 thick and 50 high on a base 100 x 100 x 10, one
/// body, with a notch cut from the base's edge to under the web's foot (x -1 to 47, y 45 to
/// 55, z -1 to 11). The inside corner at x = 45, z = 10 is two edges, y 0 to 45 and 55 to
/// 100.
fn notched_tee() -> Brep {
    let tee = op(
        &slab([0.0; 3], [100.0, 100.0, 10.0]),
        &slab([45.0, 0.0, 10.0], [10.0, 100.0, 50.0]),
        BooleanOp::Union,
    );
    op(
        &tee,
        &slab([-1.0, 45.0, -1.0], [48.0, 10.0, 12.0]),
        BooleanOp::Subtract,
    )
}

/// The straight edge through `q` (its midpoint).
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        } = e.shape()
        {
            let d = (l.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

/// The face of `edge` whose plane passes through `q`.
fn face_on(body: &Brep, edge: EdgeId, q: [f64; 3]) -> FaceId {
    let q = Point3::new(q[0], q[1], q[2]);
    body.edge(edge)
        .unwrap()
        .uses()
        .map(scx_brep::Use::face)
        .find(|f| match f.surface() {
            Surface::Plane(p) => (q - p.frame().origin()).dot(p.frame().z().as_vec()).abs() < 1e-9,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

/// The joint on the corner edge through `mid`, legs `legs`, the first along the web
/// (`web_first`) or the base.
fn joint(body: &Brep, mid: [f64; 3], legs: [f64; 2], web_first: bool) -> Joint {
    let edge = edge_at(body, mid);
    let web = face_on(body, edge, [45.0, mid[1], 30.0]);
    let base = face_on(body, edge, [20.0, mid[1], 10.0]);
    let (along, across) = if web_first { (web, base) } else { (base, web) };
    Joint {
        edge,
        legs: Legs::Distances(legs.map(mm)),
        along: Some(along),
        across: Some(across),
    }
}

/// The welds of `joints`, every one alone (no corner between them): their bodies, each a
/// solid under the full check.
fn welded(body: &Brep, joints: &[Joint], along: &BeadRun) -> Vec<Brep> {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let joints: Vec<BeadJoint> = joints
        .iter()
        .map(|&joint| BeadJoint::Edge { part: 0, joint })
        .collect();
    let welds = beads(&[body], &joints, Crown::Flat, along, &mut cx).unwrap();
    welds
        .into_iter()
        .map(|w| match w {
            Weld::Alone { bead, .. } => {
                let b = bead.done.body;
                let class = scx_check::check(&b, &mut cx, Scope::Import).unwrap().class;
                assert_eq!(class, Class::Solid);
                b
            }
            Weld::Corners { joints, .. } => panic!("joints {joints:?} meet at a corner"),
        })
        .collect()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The bounds of the bodies' vertices together.
fn bounds(bs: &[Brep]) -> ([f64; 3], [f64; 3]) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for b in bs {
        for v in b.vertices() {
            let p = v.point();
            for (i, c) in [p.x, p.y, p.z].into_iter().enumerate() {
                lo[i] = lo[i].min(c);
                hi[i] = hi[i].max(c);
            }
        }
    }
    (lo, hi)
}

fn close(got: f64, want: f64, case: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{case}: got {got}, want {want}"
    );
}

/// `weld_fillet.rs::intermittent_lengths_and_spans_past_a_notch_keep_to_the_stretch_picked`:
/// legs 6 and 6 on the stretch y 0 to 45 only, in either face order: two lengths of 10 at a
/// pitch of 25 (spans 0 to 10/45 and 25/45 to 35/45) give the triangle 18 along 20; the span
/// 0.2 to 0.8 gives it along 27, from y = 9 to 36. Nothing past y = 45.
#[test]
fn intermittent_lengths_and_spans_past_a_notch_keep_to_the_stretch_picked() {
    let one = notched_tee();
    for web_first in [true, false] {
        let j = joint(&one, [45.0, 22.5, 10.0], [6.0, 6.0], web_first);
        let row = BeadRun::new(
            &[(0.0, 10.0 / 45.0), (25.0 / 45.0, 35.0 / 45.0)],
            [BeadEnd::Square; 2],
        )
        .unwrap();
        let got = welded(&one, &[j], &row);
        let case = format!("row, web first {web_first}");
        close(got.iter().map(vol).sum(), 18.0 * 20.0, &case);
        let (_, hi) = bounds(&got);
        assert!(hi[1] <= 45.0 + 1e-6, "{case}: {hi:?}");
        let span = BeadRun::new(&[(0.2, 0.8)], [BeadEnd::Square; 2]).unwrap();
        let got = welded(&one, &[j], &span);
        let case = format!("span, web first {web_first}");
        close(got.iter().map(vol).sum(), 18.0 * 45.0 * 0.6, &case);
        let (lo, hi) = bounds(&got);
        assert!(
            lo[1] >= 9.0 - 1e-6 && hi[1] <= 36.0 + 1e-6,
            "{case}: {lo:?} {hi:?}"
        );
    }
}

/// `weld_fillet.rs::unequal_legs_past_a_notch_stay_each_on_its_own_face`: legs 6 and 4, the
/// first on the face named first, on both stretches: the triangle 12 along 90; web first, the
/// web's 6 up to z = 16 and the base's 4 out to x = 41; base first, the base's 6 out to x = 39
/// and the web's 4 up to z = 14; the beads over y 0 to 100.
#[test]
fn unequal_legs_past_a_notch_stay_each_on_its_own_face() {
    let one = notched_tee();
    for (web_first, [x_min, z_max]) in [(true, [41.0, 16.0]), (false, [39.0, 14.0])] {
        let joints = [
            joint(&one, [45.0, 22.5, 10.0], [6.0, 4.0], web_first),
            joint(&one, [45.0, 77.5, 10.0], [6.0, 4.0], web_first),
        ];
        let got = welded(&one, &joints, &BeadRun::whole());
        let case = format!("web first {web_first}");
        assert_eq!(got.len(), 2, "{case}");
        close(got.iter().map(vol).sum(), 12.0 * 90.0, &case);
        let (lo, hi) = bounds(&got);
        assert!(
            (lo[0] - x_min).abs() <= 1e-6 && (hi[2] - z_max).abs() <= 1e-6,
            "{case}: {lo:?} {hi:?}"
        );
        assert!(
            lo[1] <= 1e-6 && hi[1] >= 100.0 - 1e-6,
            "{case}: {lo:?} {hi:?}"
        );
    }
}
