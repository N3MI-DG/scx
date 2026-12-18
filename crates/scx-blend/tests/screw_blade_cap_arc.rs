// Written for solidcorex. Apache-2.0.
//! Rounds on the inner cap arcs of a screw blade (row PF5466, a SolidCraft user's design):
//! an ellipse (semi-axes 10 along y and 5 along x) swept 10 mm up Z with a 270 degree twist,
//! bored by an r 6 cylinder about Z, which leaves two congruent blades. Each blade's inner cap
//! arc is a 90 degree edge between the bore and a flat cap; it ends at both corners against the
//! helicoid flanks, meeting them at about 28 degrees in the cap.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, cylinder, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use core::f64::consts::{FRAC_PI_2, PI};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The ellipse about the origin, major semi-axis 10 along y, minor 5, in two halves meeting
/// at the major tips.
fn profile() -> Region {
    let doc = Document::default();
    let (top, bottom) = (Point2::new(0.0, 10.0), Point2::new(0.0, -10.0));
    let half = |from: Point2, to: Point2| {
        Segment::ellipse(
            Point2::new(0.0, 0.0),
            Vec2::new(0.0, 10.0),
            0.5,
            [from, to],
            Sense::Forward,
        )
    };
    Region::new(
        vec![half(top, bottom), half(bottom, top)],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap()
}

/// The two blades: the ellipse swept 10 up Z turning 270 degrees, less the r 6 bore from
/// `z = 0` up 20 (SolidCraft's cylinder).
fn blades() -> Brep {
    let doc = Document::default();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::new(0.0, 0.0, 0.0),
            to: Point3::new(0.0, 0.0, 10.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let frame = PathFrame::Shaped(Shape {
        twist: 270.0_f64.to_radians(),
        ..Shape::PLAIN
    });
    let swept = sweep(
        &profile(),
        &plane,
        &path,
        &frame,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let bore = cylinder(
        &at,
        Length::from_mm(6.0),
        Length::from_mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| {
        boolean(&swept, &bore, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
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

/// The edges passing within 1e-6 of `at`.
fn edges_at(b: &Brep, at: Point3) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let near = |t: f64| (curve.point(t) - at).length();
            let (mut lo, mut hi) = (interval.min(), interval.max());
            let n = 4096;
            let (mut best, mut bt) = (f64::INFINITY, lo);
            for i in 0..=n {
                let t = lo + (hi - lo) * f64::from(i) / f64::from(n);
                if near(t) < best {
                    (best, bt) = (near(t), t);
                }
            }
            let step = (hi - lo) / f64::from(n);
            (lo, hi) = (
                (bt - step).max(interval.min()),
                (bt + step).min(interval.max()),
            );
            for _ in 0..80 {
                let (a, c) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if near(a) < near(c) {
                    hi = c;
                } else {
                    lo = a;
                }
            }
            near(0.5 * (lo + hi)) < 1e-6
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, String> {
    with_cx(|cx| round_in(b, edges, r, cx))
}

/// [`round`] under `proofs`.
fn round_under(b: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> Result<Brep, String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    round_in(b, edges, r, &mut cx)
}

fn round_in(b: &Brep, edges: Vec<EdgeId>, r: f64, cx: &mut Cx<'_>) -> Result<Brep, String> {
    {
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        blend_with(b, &asks, &BlendOptions::default(), cx)
            .map(|d| d.done.body)
            .map_err(|e| format!("{e}"))
    }
}

/// A clean solid at the import check: the full check's face-pair intersections leave the
/// swept flanks (procedural surfaces) undecided, with or without the round.
fn clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Import)).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
}

/// One blade's volume, `10` times its slice `integral of rho span(rho)` over `6 <= rho <= 10`
/// (read to 1e-9 by the substitution `rho = 10 - s^2`, which takes away the square root at
/// the major tip).
const BLADE: f64 = 272.622_873_486;

/// The angle the blade spans at radius `rho` (6 to 10): the ellipse `x^2/25 + y^2/100 = 1`
/// turned by any angle holds the arc of the circle `rho` about its major axis, from
/// `theta0` to `pi - theta0` with `cos^2 theta0 = (100 / rho^2 - 1) / 3`.
fn span(rho: f64) -> f64 {
    let c = ((100.0 / (rho * rho) - 1.0) / 3.0).sqrt();
    PI - 2.0 * fmath::acos(c)
}

/// Simpson's rule of `f` over `[a, b]` in `n` (even) parts.
fn simpson(a: f64, b: f64, n: u32, f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a) / f64::from(n);
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

/// What the round of radius `r` takes from one blade, the truth (the user case's
/// derivation): the blade is carried to itself by the screw (27 degrees per mm up Z), so at
/// every height its slice holds the same span `span(rho)` of each circle `rho`, turned. The
/// round of the cap's r 6 rim is a torus about Z (its tube `r` about the circle
/// `rho = 6 + r` at `z = r`, or at `10 - r` on the top cap), cut off where the helicoid
/// flanks cross it, so it takes the spandrel under the tube, `6 <= rho <= 6 + r`, from every
/// half-plane through Z the blade holds there: `rho span(rho)` over the spandrel, read at
/// `rho = 6 + r - r cos t`, `z = r - r sin t`. The pin's volumes (272.482945, 272.068809,
/// 270.449762, 264.257194 at r 0.25, 0.5, 1, 2) are the blade's less these.
fn taken(r: f64) -> f64 {
    simpson(0.0, FRAC_PI_2, 4000, |t| {
        let rho = 6.0 + r - r * fmath::cos(t);
        rho * span(rho) * (r - r * fmath::sin(t)) * r * fmath::sin(t)
    })
}

/// The screw blade's inner cap arcs at the start (z = 0) and end (z = 10) caps, rounded
/// r 0.25, 0.5 and 1 (row PF5466; scx refused all, the start in `loop 0 of face f23 is open
/// in uv`, the end in `the fins ... name different shells`): each end of the round is cut
/// by a helicoid flank, and at one end of each the marched rib ran three quarters of the
/// way round the torus's tube. And r 2 (row PF5487; scx refused `the overflow is not built:
/// the face is not a plane`): the flanks turn 54 degrees up the bore by the rail's height, so
/// the bore rail is off the bore at the edge's middle (by under 4 degrees) and the round is
/// traced from a quarter in (its bore foot at the middle stands behind a flank, an end
/// face), its rails leaving onto the flanks.
///
/// Each builds a solid, clean at the import check, at the truth, within 1e-6 mm^3:
/// the marched ribs stand within the part's approximation tolerance (1e-7 mm here) of both
/// surfaces, which moves each end face by no more than that over its area (under 4 mm^2).
#[test]
fn inner_cap_arcs_round_at_the_truth() {
    let b = blade();
    let whole = vol(&b);
    assert!((whole - BLADE).abs() <= 1e-6, "{whole}");
    for at in [Point3::new(0.0, 6.0, 0.0), Point3::new(6.0, 0.0, 10.0)] {
        let edges = edges_at(&b, at);
        assert_eq!(edges.len(), 1, "{at:?}");
        for r in [0.25, 0.5, 1.0, 2.0] {
            let done = round(&b, edges.clone(), r).unwrap_or_else(|e| panic!("{at:?} r {r}: {e}"));
            let (got, want) = (vol(&done), whole - taken(r));
            assert!(
                (got - want).abs() <= 1e-6,
                "{at:?} r {r}: {got} against {want}"
            );
            clean(&done);
        }
    }
}

/// One blade of [`blades`]: the one whose start cap's inner arc passes (0, 6, 0).
fn blade() -> Brep {
    let both = blades();
    let doc = Document::default();
    let lump = both.lumps().find(|&l| {
        let part = both.part(&[l], &doc).unwrap().0;
        edges_at(&part, Point3::new(0.0, 6.0, 0.0)).len() == 1
    });
    both.part(&[lump.unwrap()], &doc).unwrap().0
}

/// Row PF5487 (t2 1218zd): the r 2 round, traced from a quarter in because its bore foot at
/// the middle stands behind a helicoid flank proved curved (no plane within the part's
/// approximation holds the flank over its face and the foot's point on it), builds at the
/// truth 264.2571936523 mm^3 at both caps under Prove and under Sample alike. Its twin, an
/// end face proved a plane though written as a NURBS net, is scx-difftest's
/// `t_fillets::a_wall_round_past_a_back_plane_written_as_a_net_builds_as_on_the_plane`.
#[test]
fn inner_cap_arcs_round_r_2_in_both_modes() {
    const TRUTH: f64 = 264.257_193_652_3;
    let b = blade();
    assert!((vol(&b) - taken(2.0) - TRUTH).abs() <= 1e-6);
    for at in [Point3::new(0.0, 6.0, 0.0), Point3::new(6.0, 0.0, 10.0)] {
        let edges = edges_at(&b, at);
        assert_eq!(edges.len(), 1, "{at:?}");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let done = round_under(&b, edges.clone(), 2.0, proofs)
                .unwrap_or_else(|e| panic!("{at:?} {proofs:?}: {e}"));
            let got = vol(&done);
            assert!(
                (got - TRUTH).abs() <= 1e-6,
                "{at:?} {proofs:?}: {got} against {TRUTH}"
            );
            clean(&done);
        }
    }
}
