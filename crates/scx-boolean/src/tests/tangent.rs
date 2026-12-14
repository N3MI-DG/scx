// Written for solidcorex. Apache-2.0.
//! Tangent contacts through the whole Boolean (BO22, 75 §13.13): a line or circle where
//! the operands' faces touch with one normal and part again. Each case is judged against
//! its closed-form volume, in all four operations (the fourth with the operands swapped).
//!
//! The rule is D5's: a touch along a line or circle that ends on edges of the faces on
//! both sides is an edge of four fins, built and ordered by bend ([`crate::pinch`]). A
//! ruling that ends inside a face (short of its rims) where both sides of it are kept is
//! the same edge of four fins, the face slit along it (`BO31b`), except where a union's
//! crevice beside a cylinder lying along a plane or a parallel cylinder is thinner than the
//! resolution and the two sides are joined elsewhere: it is closed instead (PF2957, PF2995;
//! free solids keep the edge, its line their sole link, PF3356, PF3404);
//! a whole circle inside a
//! face cuts it in two and is a circular edge of four fins with no slit. A point touch
//! inside a face is a point loop (BO25). Where the wall between a cavity and the outside is
//! thinner than the resolution beside a ruling, it is opened instead (PF2887). An
//! operation that keeps one side of the touch builds. The point touches of a sphere against
//! a cylinder or torus off its axis are in [`super::contacts`]'s point contacts.

use std::f64::consts::PI;

use scx_brep::{Brep, Document};

use super::contacts::{result, ring};
use super::cuboid;
use super::face_face::{X, Z, ball, cyl};
use super::whole::{INTERSECT, SUBTRACT, UNION, volume};
use crate::BooleanOp;

const Y: [f64; 3] = [0.0, 1.0, 0.0];

/// What one operation answers: a body of this volume (zero is empty) and the number of
/// edges of four fins on it. Since `BO31b` every case here builds; the refusal that remains
/// (a line too far off the face for an exact pcurve) is in `tests/ops_cases.rs`.
#[derive(Clone, Copy, Debug)]
struct Want {
    volume: f64,
    pinched: usize,
}

const fn built(volume: f64, pinched: usize) -> Want {
    Want { volume, pinched }
}

/// `a ∪ b`, `a − b`, `a ∩ b` and `b − a`, each as `want`.
fn case(name: &str, a: &Brep, b: &Brep, want: [Want; 4], doc: Document) {
    let ops: [(BooleanOp, bool); 4] = [
        (UNION, false),
        (SUBTRACT, false),
        (INTERSECT, false),
        (SUBTRACT, true),
    ];
    for ((which, swapped), w) in ops.into_iter().zip(want) {
        let (x, y) = if swapped { (b, a) } else { (a, b) };
        let tag = format!("{name} {which:?} swapped {swapped}");
        let Want { volume: v, pinched } = w;
        let body = result(x, y, which, doc);
        let fours = body.edges().filter(|e| e.fins().len() == 4).count();
        assert_eq!(fours, pinched, "{tag}: edges of four fins");
        if v == 0.0 {
            assert_eq!(body.faces().count(), 0, "{tag}: empty");
        } else {
            let got = volume(&body);
            assert!((got - v).abs() <= 1e-9 * v, "{tag}: {got} against {v}");
        }
    }
}

/// The box [0, 10]^3, and a z = 2 cylinder of length 6 along y.
fn box_and_cylinder_volumes() -> (f64, f64) {
    (1000.0, PI * 4.0 * 6.0)
}

#[test]
fn a_cylinder_lying_on_a_box_touches_its_top_along_a_ruling_inside_it() {
    // The ruling runs from y = 2 to 8 on the top face z = 10: its ends are on the
    // cylinder's cap rims but inside the top face. The cylinder lies free on the box, the
    // ruling the sole link between the two, so the union slits the top face along it: one
    // edge of four fins between two solids (D5, BO31b; PF3404 by PF3356's rule, where
    // PF2957 to PF3407 closed the crevice beside it into one solid). The pin builds two
    // solids sharing nothing, docs/12 near-touch-union-two-lumps. The other operations keep
    // one side.
    let doc = Document::default();
    let (vb, vc) = box_and_cylinder_volumes();
    let bx = cuboid([0.0; 3], [10.0; 3], doc);
    let c = cyl([2.0, 5.0, 12.0], X, Y, 2.0, 6.0, doc);
    let want = [built(vb + vc, 1), built(vb, 0), built(0.0, 0), built(vc, 0)];
    case("cylinder on top", &bx, &c, want, doc);
    for (x, y) in [(&bx, &c), (&c, &bx)] {
        let joined = result(x, y, UNION, doc);
        assert_eq!(joined.regions().filter(|r| r.is_solid()).count(), 2);
        assert_eq!(joined.edges().filter(|e| e.fins().len() == 4).count(), 1);
        assert!(joined.removed().is_empty(), "{:?}", joined.removed());
    }
}

#[test]
fn a_cylinder_inside_a_box_touching_its_top_opens_its_mouth_as_a_cavity() {
    // The same ruling from inside: the box less the cylinder is a cavity meeting the outer
    // boundary along it. The wall between them is thinner than the resolution beside the
    // ruling, so it is opened (PF2887; Brett's sub-resolution ruling (a), (b)): a manifold
    // solid whose mouth closes on the cylinder's cap rims, one wall recorded `Opened`, its
    // volume within the bound (which the case's 1e-9 holds). Before PF2887 an edge of four
    // fins in the slit top face (`BO31b`, as the pin builds it).
    let doc = Document::default();
    let (vb, vc) = box_and_cylinder_volumes();
    let bx = cuboid([0.0; 3], [10.0; 3], doc);
    let c = cyl([2.0, 5.0, 8.0], X, Y, 2.0, 6.0, doc);
    let want = [built(vb, 0), built(vb - vc, 0), built(vc, 0), built(0.0, 0)];
    case("cylinder under top", &bx, &c, want, doc);
    let cut = result(&bx, &c, SUBTRACT, doc);
    let [r] = cut.removed() else {
        panic!("{:?}", cut.removed());
    };
    assert_eq!(r.how, scx_brep::op::Removal::Opened);
    let got = volume(&cut);
    assert!(
        (got - (vb - vc)).abs() <= r.bound,
        "{got} against {}",
        vb - vc
    );
}

#[test]
fn a_sphere_in_a_cylinder_of_its_radius_touches_the_wall_along_a_circle() {
    // The equator, a whole circle on the wall: the cylinder less the sphere is two pieces
    // meeting along it, an edge of four fins (the wall's two halves and the sphere's).
    let doc = Document::default();
    let cy = cyl([0.0, 0.0, -5.0], Z, X, 2.0, 10.0, doc);
    let s = ball([0.0; 3], 2.0, doc);
    let (vcy, vs) = (PI * 4.0 * 10.0, 4.0 / 3.0 * PI * 8.0);
    let want = [
        built(vcy, 0),
        built(vcy - vs, 1),
        built(vs, 0),
        built(0.0, 0),
    ];
    case("sphere in cylinder", &cy, &s, want, doc);
}

#[test]
fn parallel_cylinders_touching_along_a_whole_ruling_unite_at_one_edge() {
    // Equal and level, so the tangent ruling runs cap rim to cap rim on both; on the left
    // one it is the wall's seam, and either difference cuts and rejoins that wall there.
    let doc = Document::default();
    let v = PI * 4.0 * 10.0;
    let l = cyl([0.0; 3], Z, X, 2.0, 10.0, doc);
    let r = cyl([4.0, 0.0, 0.0], Z, X, 2.0, 10.0, doc);
    let want = [built(2.0 * v, 1), built(v, 0), built(0.0, 0), built(v, 0)];
    case("level cylinders", &l, &r, want, doc);
}

#[test]
fn parallel_cylinders_touching_along_part_of_a_ruling_unite_at_one_edge() {
    // Offset by 2.5 along the axis: the touch ends inside each wall, which the union slits
    // along it (BO31b), an edge of four fins; the other operations keep one side. The ruling is the left
    // wall's seam, so it reaches the right wall as an edge lying in it, not a section.
    let doc = Document::default();
    let v = PI * 4.0 * 10.0;
    let l = cyl([0.0; 3], Z, X, 2.0, 10.0, doc);
    let r = cyl([4.0, 0.0, 2.5], Z, X, 2.0, 10.0, doc);
    let want = [built(2.0 * v, 1), built(v, 0), built(0.0, 0), built(v, 0)];
    case("offset cylinders", &l, &r, want, doc);
}

#[test]
fn parallel_cylinders_touching_inside_both_walls_unite_at_one_edge() {
    // PF3056: offset by 2.5 along the axis, the seams a quarter turn off the ruling, so the
    // touch ends inside both walls and neither holds it as an edge: the union slits both
    // along it, one edge of four fins (before, neither was slit and the two solids touched
    // inside their faces). The other operations keep one side.
    let doc = Document::default();
    let v = PI * 4.0 * 10.0;
    let l = cyl([0.0; 3], Z, Y, 2.0, 10.0, doc);
    let r = cyl([4.0, 0.0, 2.5], Z, Y, 2.0, 10.0, doc);
    let want = [built(2.0 * v, 1), built(v, 0), built(0.0, 0), built(v, 0)];
    case("offset cylinders, seams off the ruling", &l, &r, want, doc);
    let joined = result(&r, &l, UNION, doc);
    assert_eq!(joined.edges().filter(|e| e.fins().len() == 4).count(), 1);
}

#[test]
fn a_cylinder_inside_a_bigger_one_touches_its_wall_from_within() {
    // r = 2 in r = 3, the axes 1 apart: the larger less the smaller is a wall meeting
    // itself along the ruling, bending apart (curvatures 1/3 and 1/2 on one side).
    let doc = Document::default();
    let (vbig, vc) = (PI * 9.0 * 10.0, PI * 4.0 * 6.0);
    let big = cyl([0.0; 3], Z, X, 3.0, 10.0, doc);
    let small = cyl([1.0, 0.0, 2.0], Z, X, 2.0, 6.0, doc);
    let want = [
        built(vbig, 0),
        built(vbig - vc, 1),
        built(vc, 0),
        built(0.0, 0),
    ];
    case("cylinder in cylinder", &big, &small, want, doc);
}

#[test]
fn a_ball_inside_a_box_touching_its_top_opens_a_mouth_there() {
    // A point touch inside the top face: the box less the ball thins the top to nothing
    // there, under the resolution, so since PF2787 the wall is opened, a mouth where the top
    // and the ball part by the zone, recorded as removed (it met itself there before, a point
    // loop on each face, BO25). No edge of four fins either way.
    let doc = Document::default();
    let bx = cuboid([0.0; 3], [10.0; 3], doc);
    let b = ball([5.0, 5.0, 7.0], 3.0, doc);
    let vb = 4.0 / 3.0 * PI * 27.0;
    let want = [
        built(1000.0, 0),
        built(1000.0 - vb, 0),
        built(vb, 0),
        built(0.0, 0),
    ];
    case("ball under top", &bx, &b, want, doc);
    let cut = result(&bx, &b, SUBTRACT, doc);
    assert_eq!(cut.removed().len(), 1, "ball under top: the mouth's record");
}

#[test]
fn a_torus_lying_on_a_box_touches_its_top_along_a_whole_circle_at_one_edge() {
    // R 4, r 1 about z, on the box's top z = -1: its lowest circle lies inside the top face.
    // A closed contact does not dangle: it cuts the top into a disc and a ring, so the
    // union keeps it as one circular edge of four fins without a slit (BO22's refusal is
    // for a contact that ends inside the face). The other operations keep one side: the
    // box, nothing, the torus (2 pi^2 R r^2).
    let doc = Document::default();
    let bx = cuboid([-10.0, -10.0, -10.0], [10.0, 10.0, -1.0], doc);
    let t = ring(4.0, 1.0, doc);
    let (vb, vt) = (20.0 * 20.0 * 9.0, 2.0 * PI * PI * 4.0);
    let want = [built(vb + vt, 1), built(vb, 0), built(0.0, 0), built(vt, 0)];
    case("torus on top", &bx, &t, want, doc);
}

/// A cone from radius 4 to 1 over height 6 about `z`, and a radius-1 cylinder of length 3
/// lying on it along the ruling through `(0, 4, 0)`, from 1.5 along it: the cylinder's axis
/// stands 1 off the ruling along the cone's outward normal there, so the two are tangent
/// along a piece of the ruling that ends inside both walls (both seams are off it).
fn cylinder_on_a_cone_ruling(doc: Document) -> (Brep, Brep) {
    cylinder_by_a_cone_ruling(1.0, doc)
}

/// [`cylinder_on_a_cone_ruling`] with the cylinder's axis `off` along the cone's outward
/// normal from the ruling: `1` outside, `-1` inside the cone, both tangent along it.
fn cylinder_by_a_cone_ruling(off: f64, doc: Document) -> (Brep, Brep) {
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    let s5 = 5.0f64.sqrt();
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let radii = [Length::from_mm(4.0), Length::from_mm(1.0)];
    let cone = scx_testkit::bodies::made::cone(&f, radii, Length::from_mm(6.0), &doc)
        .unwrap()
        .body;
    // the ruling's direction and the cone's outward normal along it
    let (d, n) = ([0.0, -1.0 / s5, 2.0 / s5], [0.0, 2.0 / s5, 1.0 / s5]);
    let o = [0.0, 4.0 + 1.5 * d[1] + off * n[1], 1.5 * d[2] + off * n[2]];
    (cone, cyl(o, d, X, 1.0, 3.0, doc))
}

#[test]
fn a_cylinder_lying_on_a_cone_ruling_unites_at_one_edge() {
    // PF3335: the cylinder and the cone meet along their shared ruling's piece alone (each
    // lies on its own side of the cone's tangent plane there), so the union's volume is the
    // sum, 42 pi + 3 pi, and the contact is an edge of four fins, each wall slit along it as
    // PF3056 slits two cylinders'. Before, the pair's closed form called the ruling a
    // crossing, so no slit was made and the full check found the faces crossing on it. The
    // pin builds the union too (7 faces, valid).
    let doc = Document::default();
    let (vcone, vc) = (42.0 * PI, 3.0 * PI);
    let (cone, c) = cylinder_on_a_cone_ruling(doc);
    let want = [
        built(vcone + vc, 1),
        built(vcone, 0),
        built(0.0, 0),
        built(vc, 0),
    ];
    case("cylinder on a cone ruling", &cone, &c, want, doc);
    let want = [
        built(vcone + vc, 1),
        built(vc, 0),
        built(0.0, 0),
        built(vcone, 0),
    ];
    case("cone under a cylinder", &c, &cone, want, doc);
    for (x, y) in [(&cone, &c), (&c, &cone)] {
        let joined = result(x, y, UNION, doc);
        let mut scratch = scx_brep::op::Scratch::new();
        let (stop, settings) = (scx_num::budget::Stop::new(), scx_brep::op::Settings::new());
        let mut cx =
            scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let found = scx_check::check(&joined, &mut cx, scx_check::Scope::Full).unwrap();
        // Full clean (before PF3335: FacesCross on the ruling, the two shells meeting
        // inside both faces). The four-fin edge's radial order is decided by the faces'
        // sides of their shared tangent plane (`radial::sides`, PF3355): the cone lies on
        // its axis's side, the cylinder on the other, so each tied pair parts in order.
        assert!(found.list.is_empty(), "{found:?}");
        assert!(found.undecided.is_empty(), "{found:?}");
        assert!(joined.edges().any(|e| e.fins().len() == 4));
        assert_eq!(joined.regions().filter(|r| r.is_solid()).count(), 2);
    }
}

#[test]
fn a_cylinder_inside_a_cone_ruling_is_never_ordered_wrongly() {
    // PF3355: the cylinder lies inside the cone along a ruling, so both faces are on the
    // axis's side of their shared tangent plane, which cannot order them: whatever each
    // operation builds, the full check finds no radial order wrong along the ruling (it is
    // decided correctly or left undecided).
    let doc = Document::default();
    let (cone, c) = cylinder_by_a_cone_ruling(-1.0, doc);
    for (x, y) in [(&cone, &c), (&c, &cone)] {
        for which in [UNION, SUBTRACT, INTERSECT] {
            let Ok(done) = super::whole::op(x, y, which, doc) else {
                continue;
            };
            let mut scratch = scx_brep::op::Scratch::new();
            let (stop, settings) = (scx_num::budget::Stop::new(), scx_brep::op::Settings::new());
            let mut cx =
                scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
            let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(
                !found
                    .list
                    .iter()
                    .any(|f| matches!(f, scx_check::Finding::RadialOrder { .. })),
                "{which:?}: {found:?}"
            );
        }
    }
}

/// The radius-1 rod of [`cylinder_on_a_cone_ruling`]'s cone, from `from` along the ruling for
/// `len`, its axis turned about the ruling by `w` (from the cone's outward normal towards
/// `x`), so it lies tangent along the ruling only at `w = 0`.
fn rod_turned_on_a_cone_ruling(from: f64, len: f64, w: f64, doc: Document) -> Brep {
    let s5 = 5.0f64.sqrt();
    let (d, n) = ([0.0, -1.0 / s5, 2.0 / s5], [0.0, 2.0 / s5, 1.0 / s5]);
    let (sw, cw) = (scx_num::fmath::sin(w), scx_num::fmath::cos(w));
    let side = [sw, n[1] * cw, n[2] * cw];
    let o = [side[0], 4.0 + from * d[1] + side[1], from * d[2] + side[2]];
    cyl(o, d, X, 1.0, len, doc)
}

#[test]
fn a_rod_turned_a_hair_about_a_cone_ruling_still_unites_at_one_edge() {
    // PF3390: turned by 3e-6 about the ruling the rod crosses the cone along the ruling and
    // along the rest of their quartic, which stands under the resolution (1e-5) off the ruling
    // inside both faces (the chord `2 w` over the summed curvatures, about 4e-6): the lens
    // between them is one place with the ruling, so the pair touches along it as at w = 0
    // (`a_cylinder_lying_on_a_cone_ruling_unites_at_one_edge`). Before, the closed form
    // called the ruling a crossing and left the rest to the tracer, whose two edges came out
    // within coincidence of each other: an `EdgesWithinCoincidence` finding on the union and
    // the rod less the cone (length 3), and a pair the full check could not intersect
    // (`SsiRefused`, length 10). The pin builds all four, valid, the same volumes (union 7
    // faces, the intersection empty). The rod's length 10 runs past both of the cone's ends.
    let doc = Document::default();
    let vcone = 42.0 * PI;
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in [(1.5, 3.0), (-2.0, 10.0)] {
        let rod = rod_turned_on_a_cone_ruling(from, len, 3e-6, doc);
        let vrod = len * PI;
        let want = [
            built(vcone + vrod, 1),
            built(vcone, 0),
            built(0.0, 0),
            built(vrod, 0),
        ];
        case(&format!("rod {len} turned 3e-6"), &cone, &rod, want, doc);
        for which in [UNION, SUBTRACT] {
            for (x, y) in [(&cone, &rod), (&rod, &cone)] {
                let body = result(x, y, which, doc);
                let mut scratch = scx_brep::op::Scratch::new();
                let (stop, settings) =
                    (scx_num::budget::Stop::new(), scx_brep::op::Settings::new());
                let mut cx = scx_brep::op::Cx::new(
                    &doc,
                    &settings,
                    &mut scratch,
                    &stop,
                    &scx_brep::op::NoTrace,
                );
                let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(found.list.is_empty(), "{len} {which:?}: {found:?}");
                // The union's four-fin edge's radial order stays undecided, as at w = 0
                // (PF3355); nothing else is.
                assert!(
                    found.undecided.iter().all(|u| matches!(
                        u,
                        scx_check::Undecided::RadialOrder {
                            why: scx_check::Why::Tangent,
                            ..
                        }
                    )),
                    "{len} {which:?}: {found:?}"
                );
            }
        }
    }
}

#[test]
fn a_rod_turned_further_about_a_cone_ruling_touches_across_the_crescent() {
    // PF3410: turned by 1e-5 to 3e-3 either way, the rest of the pair's quartic stands past
    // the tolerance off the ruling (up to about 8e-5 at w = 1e-4) but the crescent between
    // them parts the walls by no more than the tolerance (the two sagittas over that chord):
    // the band reading, one touch along the ruling. Before, the closed form left the pair to
    // the tracer, whose two crossings came out within coincidence of each other:
    // `EdgesWithinCoincidence`, `Slit` and `LoopsCross` findings on the union and on the rod
    // less the cone, the differences and the intersection refused (`SsiPair` uncertified, or
    // `ThinWall` at 3e-3). All four build clean now. The union's four-fin edge, its walls
    // leaving up to about `w` apart against their bends, is ordered by bend: the faces part
    // by no more than the reach between their two crossings (`scx_brep::radial_tie`), and
    // the Full check reads it by the same rule, decided. The intersection is the crescent
    // the touch reading leaves out: empty, the lens recorded `Opened` with a warning. The pin
    // builds 3e-6 and 1e-5 valid and loses the rod's volume or refuses past them (research
    // 88, `cone-ruling-turned-rod-loses-rod`).
    let doc = Document::default();
    let vcone = 42.0 * PI;
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in [(1.5, 3.0), (-2.0, 10.0), (-1.0, 9.0), (0.2, 2.0)] {
        for w in [-1e-4, -1e-5, 1e-5, 3e-5, 1e-4, 1e-3, 3e-3] {
            let rod = rod_turned_on_a_cone_ruling(from, len, w, doc);
            let vrod = len * PI;
            let want = [
                built(vcone + vrod, 1),
                built(vcone, 0),
                built(0.0, 0),
                built(vrod, 0),
            ];
            case(&format!("rod {len} turned {w:e}"), &cone, &rod, want, doc);
            for which in [UNION, SUBTRACT] {
                for (x, y) in [(&cone, &rod), (&rod, &cone)] {
                    let body = result(x, y, which, doc);
                    let found = full_check(&body, doc);
                    assert!(found.list.is_empty(), "{len} {w:e} {which:?}: {found:?}");
                    assert!(
                        found.undecided.is_empty(),
                        "{len} {w:e} {which:?}: {found:?}"
                    );
                }
            }
            // The crescent left out of the intersection: recorded, with a warning (Brett's
            // 12-12 sub-resolution rule).
            let done = super::whole::op(&cone, &rod, INTERSECT, doc).unwrap();
            let removed = done.body.removed();
            assert!(
                !removed.is_empty()
                    && removed
                        .iter()
                        .all(|r| r.how == scx_brep::op::Removal::Opened),
                "{len} {w:e}: {removed:?}"
            );
            assert!(
                done.report.warnings.iter().any(|x| matches!(
                    x.kind,
                    scx_brep::op::WarningKind::FeatureRemoved {
                        how: scx_brep::op::Removal::Opened
                    }
                )),
                "{len} {w:e}: {:?}",
                done.report.warnings
            );
        }
    }
}

#[test]
fn a_rod_turned_past_the_band_about_a_cone_ruling_is_traced_as_main_traces_it() {
    // PF3410 review FIX1: past the band reading (the crescent parting the walls by more than
    // the tolerance) the pair is traced as before. At (1.5, 3) w 5e-3 the trace refuses
    // `ThinWall` and at 5.5e-3 builds all four, the intersection a lens of about 5.9e-8 pi;
    // at (-2, 10) both are `SsiPair` refusals. Main answers each the same. Read within twice
    // the tolerance the band took these pairs and the circle edges' two crossings left the
    // seeds wrong: `Defect(Seeds)` at all of them. No operation here is a defect.
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in [(1.5, 3.0), (-2.0, 10.0)] {
        for w in [5e-3, 5.5e-3] {
            let rod = rod_turned_on_a_cone_ruling(from, len, w, doc);
            for (which, (x, y)) in [
                (UNION, (&cone, &rod)),
                (SUBTRACT, (&cone, &rod)),
                (INTERSECT, (&cone, &rod)),
                (SUBTRACT, (&rod, &cone)),
            ] {
                let got = super::whole::op(x, y, which, doc);
                assert!(
                    !matches!(got, Err(crate::BooleanError::Defect(_))),
                    "{from} {w:e} {which:?}: {:?}",
                    got.err()
                );
            }
        }
    }
    let rod = rod_turned_on_a_cone_ruling(1.5, 3.0, 5.5e-3, doc);
    let want = [
        built(45.0 * PI, 0),
        built(42.0 * PI, 0),
        built(5.890_07e-8 * PI, 0),
        built(3.0 * PI, 0),
    ];
    for ((which, (x, y)), w) in [
        (UNION, (&cone, &rod)),
        (SUBTRACT, (&cone, &rod)),
        (INTERSECT, (&cone, &rod)),
        (SUBTRACT, (&rod, &cone)),
    ]
    .into_iter()
    .zip(want)
    {
        let body = super::whole::op(x, y, which, doc).unwrap().body;
        let got = volume(&body);
        assert!(
            (got - w.volume).abs() <= 1e-5 * w.volume,
            "{which:?}: {got} against {}",
            w.volume
        );
    }
}

#[test]
fn a_cut_beside_a_turned_rods_four_fin_edge_answers_as_beside_a_lying_one() {
    // PF3410 review FIX3: the union's four-fin edge keeps the generator's own accuracy (the
    // crescent's chord, up to about 6e-3 at w 4e-3, is never its reach), so a box cut 1e-3
    // to 4e-3 off the edge does not meet it within a loose span (`LooseSpan`). The cut
    // answers as it does beside the rod lying on the ruling (w = 0): the same outcome,
    // whatever it is (today `LoopSense` on the two solids' body at either w, main's answer
    // at w = 0 too).
    let doc = Document::default();
    let cone = cylinder_on_a_cone_ruling(doc).0;
    let joined = |w: f64| {
        let rod = rod_turned_on_a_cone_ruling(1.5, 3.0, w, doc);
        super::whole::op(&cone, &rod, UNION, doc).unwrap().body
    };
    let flat = joined(0.0);
    for w in [1e-3, 2e-3, 3e-3, 4e-3] {
        let turned = joined(w);
        for d in [1e-3, 2e-3, 4e-3] {
            for x0 in [d, -d - 20.0] {
                let bx = cuboid([x0, -10.0, -10.0], [x0 + 20.0, 20.0, 20.0], doc);
                let got = super::whole::op(&turned, &bx, SUBTRACT, doc);
                let at_zero = super::whole::op(&flat, &bx, SUBTRACT, doc);
                assert!(
                    !matches!(
                        got,
                        Err(crate::BooleanError::Defect(
                            crate::error::BooleanDefect::LooseSpan { .. }
                        ))
                    ),
                    "{w:e} {x0:e}: {:?}",
                    got.err()
                );
                assert_eq!(
                    got.as_ref().err().map(core::mem::discriminant),
                    at_zero.as_ref().err().map(core::mem::discriminant),
                    "{w:e} {x0:e}"
                );
            }
        }
    }
}

/// `body`'s Full check.
fn full_check(body: &Brep, doc: Document) -> scx_check::Findings {
    let mut scratch = scx_brep::op::Scratch::new();
    let (stop, settings) = (scx_num::budget::Stop::new(), scx_brep::op::Settings::new());
    let mut cx =
        scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
    scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap()
}

#[test]
fn a_rod_turned_about_a_cone_ruling_through_both_ends_unites_either_way() {
    // PF3390 (cross-review-1): turned by 5e-6 or 6e-6 either way, the rest of the pair's
    // quartic stands up to 8.2e-6 off the ruling at the cone's base (radius 4) and 5.3e-6 at
    // its top (radius 1), inside the tolerance: the pair touches along the ruling. The rims'
    // vertices merge midway between the ruling's and the rest's feet, so the cone's face,
    // cut along the ruling, covers its top end twice over about 3e-6 mm of it and its base
    // end not at all. The face check held the base rim to the top's width in `u`, four times
    // as long there (a zone past), and refused the union's draft (`Defect(Build)`) wherever
    // the top's width was the wider; the pin builds all four, valid.
    let doc = Document::default();
    let vcone = 42.0 * PI;
    let cone = cylinder_on_a_cone_ruling(doc).0;
    for (from, len) in [(-2.0, 10.0), (-1.0, 9.0)] {
        for w in [-6e-6, -5e-6, 5e-6, 6e-6] {
            let rod = rod_turned_on_a_cone_ruling(from, len, w, doc);
            let vrod = len * PI;
            let want = [
                built(vcone + vrod, 1),
                built(vcone, 0),
                built(0.0, 0),
                built(vrod, 0),
            ];
            case(&format!("rod {len} turned {w:e}"), &cone, &rod, want, doc);
            let body = result(&cone, &rod, UNION, doc);
            let mut scratch = scx_brep::op::Scratch::new();
            let (stop, settings) = (scx_num::budget::Stop::new(), scx_brep::op::Settings::new());
            let mut cx =
                scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
            let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.list.is_empty(), "{len} {w:e}: {found:?}");
        }
    }
}
