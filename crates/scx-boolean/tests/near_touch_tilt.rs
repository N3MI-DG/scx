// Written for solidcorex. Apache-2.0.
//! A pin's end tilted under the resolution against a block's face (PF3191).
//!
//! A cylinder of radius 0.07 and height 0.14 hangs from the bottom face `z = 0` of the block
//! `[-2, 2]^2 x [0, 1]`, its axis tilted `t` about x through its foot, so its end cap leans
//! `t` against the face: the cap crosses the face along a chord through its middle, at most
//! `0.07 sin t` off it. For `t` up to 1e-4 that is under the resolution over the whole cap,
//! so the cap and the face are one place there (Brett's 12-10 sub-resolution ruling, (a)):
//! the union is one solid, the pin joined to the block along its rim. The two planes were
//! read as one only from the block's face's extent, where they part by up to `2 sin t`, so
//! stage 4 cut the cap along the chord and kept two sub-resolution wedges, a lens shell the
//! build could not link (`Defect(Build)`). The pin builds the same one solid.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, FaceId};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made;

const R: f64 = 0.07;
const H: f64 = 0.14;

/// A frame at `o` whose z is `z`, its x the world's x made square to it.
fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let zz = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let x = x - zz * (x.dot(zz) / zz.dot(zz));
    Frame::new(Point3::new(o[0], o[1], o[2]), zz, x).unwrap()
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body
}

fn contract(body: &Brep, contacts: Contacts) -> Result<(), String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(body, &mut cx, contacts)
        .map(|_| ())
        .map_err(|e| format!("{e:?}"))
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

fn block() -> Brep {
    let mm = Length::from_mm;
    made::block(
        &frame([-2.0, -2.0, 0.0], [0.0, 0.0, 1.0]),
        [4.0, 4.0, 1.0].map(mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// A pin of radius `R` and height `H` from its foot at `(1.5, y, -H)`, its axis tilted `t`
/// about x.
fn pin(y: f64, t: f64) -> Brep {
    made::cylinder(
        &frame([1.5, y, -H], [0.0, fmath::sin(t), fmath::cos(t)]),
        Length::from_mm(R),
        Length::from_mm(H),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// How far the union's volume may stand from the block's and the pin's summed: the two
/// wedges between the cap and the face, each the half disc's first moment times `sin t`.
fn wedges(t: f64) -> f64 {
    2.0 * (2.0 * R * R * R / 3.0) * fmath::sin(t)
}

/// The block and one tilted pin, in both orders: one manifold solid, no edge of four fins,
/// the summed volume within the wedges the face and the cap close over.
#[test]
fn a_pin_end_tilted_under_the_resolution_joins_the_face() {
    for t in [1e-5, 3e-5, 1e-4] {
        let (a, b) = (block(), pin(0.07, t));
        for (x, y, order) in [(&a, &b, "block pin"), (&b, &a, "pin block")] {
            let what = format!("t {t:e} {order}");
            let body = union(x, y);
            assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
            contract(&body, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_eq!(body.faces().count(), 8, "{what}");
            let (got, want) = (volume(&body), 16.0 + PI * R * R * H);
            assert!(
                (got - want).abs() <= wedges(t) + 1e-12,
                "{what}: volume {got} against {want}"
            );
        }
    }
}

/// Past the resolution the cap crosses the face: the chord is cut, the cap's half above
/// the face goes, and the union is one solid. Near the chord's ends a short arc of the rim
/// (7e-5 long at 1e-3) lies within the resolution of the face and keeps an edge of four
/// fins, valid only under `Contacts::Radial` (PF3241, as on main before PF3191).
#[test]
fn a_pin_end_tilted_past_the_resolution_crosses_the_face() {
    let t = 1e-3;
    let body = union(&block(), &pin(0.07, t));
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1);
    contract(&body, Contacts::Radial).unwrap();
    let got = volume(&body);
    let want = 16.0 + PI * R * R * H - wedges(t) / 2.0;
    // within the sub-resolution slivers by the chord (5.4e-10 measured)
    assert!((got - want).abs() <= 1e-9, "{got} against {want}");
}

/// The case PF3191 was found on: two pins touching along a line, the second tilted 1e-5 or
/// 3e-5 rad about x, united with the block one after the other. One solid, its volume the
/// block's and the pins' (the pin builds the same: 16.004310265120832 at 1e-5).
#[test]
fn two_touching_pins_one_tilted_under_the_resolution_unite_with_a_block() {
    for t in [1e-5, 3e-5] {
        let body = union(&union(&block(), &pin(-0.07, 0.0)), &pin(0.07, t));
        assert_eq!(
            body.regions().filter(|r| r.is_solid()).count(),
            1,
            "t {t:e}"
        );
        contract(&body, Contacts::Radial).unwrap_or_else(|e| panic!("t {t:e}: {e}"));
        let (got, want) = (volume(&body), 16.0 + 2.0 * PI * R * R * H);
        assert!(
            (got - want).abs() <= wedges(t) + 1e-9,
            "t {t:e}: volume {got} against {want}"
        );
    }
}

/// The pin of [`pin`] at `y = 0.07`, its foot moved `d` along z: the cap's middle stands
/// about `d` off the face, its rim `d -+ R sin t`.
fn pin_at(d: f64, t: f64) -> Brep {
    made::cylinder(
        &frame([1.5, 0.07, d - H], [0.0, fmath::sin(t), fmath::cos(t)]),
        Length::from_mm(R),
        Length::from_mm(H),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// `op` of `a` and `b`, built clean as one solid; its volume.
fn built(a: &Brep, b: &Brep, op: BooleanOp, what: &str) -> f64 {
    volume(&built_done(a, b, op, what).body)
}

/// `op` of `a` and `b`, built clean as one solid: the whole answer, with its report.
fn built_done(a: &Brep, b: &Brep, op: BooleanOp, what: &str) -> Done<NoItems> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let body = &done.body;
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
    contract(body, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e}"));
    done
}

/// PF3261, PF3262: a cap tilted 1e-4 whose rim runs from within the resolution of the face to
/// past it on one side only (`d` -5e-6: 1.2e-5 under the face at its lowest), or past it by a
/// sliver narrower than the resolution in the plane (`d` -3e-6: 7e-10 past, folded into the
/// band). The band about the crossing is one place with the face (the 12-12 ruling, option
/// C): the union and the subtraction build clean, within the band's area times the
/// resolution of the volumes the cap meeting the face flush would give (main: `LooseSection`
/// at -5e-6; the pin's union 16.002155131466786 there). The intersection, a lump under the
/// resolution, is PF3173's.
#[test]
fn a_cap_past_the_tolerance_on_one_side_unites_and_subtracts() {
    let slack = PI * R * R * 1e-5;
    let pin_volume = PI * R * R * H;
    for (d, union_too) in [(-5e-6, true), (-3e-6, false)] {
        let (a, b) = (block(), pin_at(d, 1e-4));
        let mut want = vec![
            ((&a, &b, BooleanOp::Subtract, "block less pin"), 16.0),
            ((&b, &a, BooleanOp::Subtract, "pin less block"), pin_volume),
        ];
        if union_too {
            want.push((
                (&a, &b, BooleanOp::Union, "block and pin"),
                16.0 + pin_volume,
            ));
            want.push((
                (&b, &a, BooleanOp::Union, "pin and block"),
                16.0 + pin_volume,
            ));
        }
        for ((x, y, op, order), v) in want {
            let what = format!("d {d:e} {order}");
            let got = built(x, y, op, &what);
            assert!((got - v).abs() <= slack, "{what}: volume {got} against {v}");
        }
    }
}

/// Not built yet (PF3261/PF3262's two-sided band): a cap tilted at 0, its rims parting past
/// the resolution either side of the crossing by under twice it, keeps the plain crossing as
/// main does: the subtraction and the intersection build clean, the intersection the wedge
/// over the face, `tan t` times the half disc's first moment less the cap's drop
/// `H (1 - cos t)` over the half disc.
#[test]
fn a_cap_past_the_tolerance_on_both_sides_keeps_the_crossing() {
    for t in [1.45e-4, 2e-4] {
        let (a, b) = (block(), pin_at(0.0, t));
        let (s, c) = fmath::sin_cos(t);
        let wedge = 2.0 * R * R * R / 3.0 * (s / c) - H * (1.0 - c) * PI * R * R / 2.0;
        for (x, y, order) in [(&a, &b, "block pin"), (&b, &a, "pin block")] {
            let what = format!("t {t:e} {order}");
            let got = built(x, y, BooleanOp::Intersect, &what);
            assert!(
                (got - wedge).abs() <= 1e-12,
                "{what}: {got} against {wedge}"
            );
        }
        let got = built(&a, &b, BooleanOp::Subtract, &format!("t {t:e}"));
        assert!((got - (16.0 - wedge)).abs() <= 1e-11, "t {t:e}: {got}");
    }
}

/// The intersection of the cap of [`pin_at`] (`d`, `t`) with the block: the wedge of the pin
/// above the face, `sin t` times the first moment of the disc's part past the crossing about
/// it (the cap's middle `d - H (1 - cos t)` off the face; the walls' tilt is below rounding).
fn cap_lump(d: f64, t: f64) -> f64 {
    let (s, c) = fmath::sin_cos(t);
    let mid = d - H * (1.0 - c);
    let y0 = (-mid / s).clamp(-R, R);
    let root = (R * R - y0 * y0).sqrt();
    let half = y0 * root + R * R * fmath::asin(y0 / R);
    s * (2.0 / 3.0 * root * root * root - y0 * (PI / 2.0 * R * R - half))
}

/// PF3261, PF3262 with PF3173 (the 12-12 ruling "intersect lumps"): where the band makes the
/// cap one place with the face, the intersection is the lump of the cap past the face, on
/// the band's side, proved under the resolution (`d` -5e-6: 2e-6 at most; -3e-6: 4e-6; `t`
/// 1.4286e-4 with its middle on the face: 9.9988e-6): gone, the result empty, named and
/// recorded (main built the last two as lumps of 5.975e-9 and 3.2656e-8, and refused the
/// first `LooseSection`). Its depth is read on its own side of the crossing only, where the
/// cap parts past the resolution on the other, and over a dropped piece's rim arcs.
#[test]
fn a_cap_band_intersection_under_the_resolution_is_gone() {
    for (d, t) in [(-5e-6, 1e-4), (-3e-6, 1e-4), (0.0, 1.4286e-4)] {
        let (a, b) = (block(), pin_at(d, t));
        let exact = cap_lump(d, t);
        for (x, y, order) in [(&a, &b, "block pin"), (&b, &a, "pin block")] {
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let what = format!("d {d:e} t {t:e} {order}");
            let done = boolean(x, y, BooleanOp::Intersect, &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            crate::x::gone(&done, exact, &what);
        }
    }
}

/// The pin of [`pin_at`], its axis tilted `t` about the horizontal axis `az` from x rather
/// than about x, and its cap's frame turned `spin` about the axis (cap-review-3's variants):
/// the same cap, so the same lump, read through other frames.
fn pin_turned(d: f64, t: f64, az: f64, spin: f64) -> Brep {
    let (sa, ca) = fmath::sin_cos(az);
    let z = Vec3::new(-sa * fmath::sin(t), ca * fmath::sin(t), fmath::cos(t));
    let x0 = Vec3::new(ca, sa, 0.0);
    let x0 = x0 - z * (x0.dot(z) / z.dot(z));
    let x0 = x0 * (1.0 / x0.dot(x0).sqrt());
    let y0 = z.cross(x0) * (1.0 / z.dot(z).sqrt());
    let (ss, cs) = fmath::sin_cos(spin);
    made::cylinder(
        &Frame::new(Point3::new(1.5, 0.07, d - H), z, x0 * cs + y0 * ss).unwrap(),
        Length::from_mm(R),
        Length::from_mm(H),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// cap-review-3 F1: the cap of `d` +2.9e-6, `t` 1e-4 stands at most 9.9e-6 past the face, so
/// its intersection is gone (as unturned), whatever the frames: the cap's frame turned 0.7
/// rad about its axis (its disc read by its uv box over-covered it by up to 2^(1/2) off its
/// axes, 1.28e-5, and refused `ThinnerThanResolution`), and the tilt about an axis 0.6 rad
/// from x.
#[test]
fn a_turned_cap_band_intersection_under_the_resolution_is_gone() {
    let (d, t) = (2.9e-6, 1e-4);
    let exact = cap_lump(d, t);
    for (az, spin) in [(0.0, 0.0), (0.0, 0.7), (0.6, 0.0)] {
        let (a, b) = (block(), pin_turned(d, t, az, spin));
        for (x, y, order) in [(&a, &b, "block pin"), (&b, &a, "pin block")] {
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let what = format!("az {az} spin {spin} {order}");
            let done = boolean(x, y, BooleanOp::Intersect, &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            crate::x::gone(&done, exact, &what);
        }
    }
}

/// cap-review-3 F2, PF3331 and PF3832: a cap whose rim stands past the resolution beyond the
/// band's far end (`d` +3.01e-6: 1.001e-5 at its highest; +3.05e-6: 1.005e-5; +3.16e-6:
/// 1.016e-5, where the wall's section was read along the rim and refused `Defect(Loops)`;
/// +3.2e-6: 1.02e-5; +5e-6: 1.2e-5) keeps the lens of its wall between the rim, proved off the
/// face's plane, and the face's trace: every operation builds clean in each frame, the
/// intersection the closed-form lump (within the band's area times the resolution here; to
/// 1e-7 of it in [`a_cap_band_intersection_builds_the_whole_lump`]), the subtractions the
/// operands less exactly that, the
/// union within the same of the summed volume less it. (Main built some of these and failed
/// the rest; the band failed them all `Defect(Trace)`: the lens's end jets read the trace as
/// crossing back out of its rim.)
#[test]
fn a_cap_band_lens_past_the_resolution_builds() {
    let pin_volume = PI * R * R * H;
    let slack = PI * R * R * 1e-5;
    for d in [3.01e-6, 3.05e-6, 3.1e-6, 3.16e-6, 3.2e-6, 5e-6] {
        let t = 1e-4;
        let lump = cap_lump(d, t);
        for (az, spin) in [(0.0, 0.0), (0.0, 0.7), (0.6, 0.0)] {
            let (a, b) = (block(), pin_turned(d, t, az, spin));
            let at = |what: &str| format!("d {d:e} az {az} spin {spin} {what}");
            let i = built(&a, &b, BooleanOp::Intersect, &at("block and pin"));
            let i2 = built(&b, &a, BooleanOp::Intersect, &at("pin and block"));
            assert!(
                i > 0.0 && (i - lump).abs() <= slack,
                "{}: {i} against {lump}",
                at("I")
            );
            assert!(
                (i - i2).abs() <= 1e-18,
                "{}: {i} against {i2}",
                at("I orders")
            );
            let s = built(&a, &b, BooleanOp::Subtract, &at("block less pin"));
            assert!(
                (s + i - 16.0).abs() <= 1e-12,
                "{}: {s}",
                at("block less pin")
            );
            let s = built(&b, &a, BooleanOp::Subtract, &at("pin less block"));
            assert!(
                (s + i - pin_volume).abs() <= 1e-15,
                "{}: {s}",
                at("pin less block")
            );
            for (x, y, order) in [(&a, &b, "block and pin"), (&b, &a, "pin and block")] {
                let u = built(x, y, BooleanOp::Union, &at(order));
                let want = 16.0 + pin_volume - i;
                assert!(
                    (u - want).abs() <= slack,
                    "{}: {u} against {want}",
                    at(order)
                );
            }
        }
    }
}

/// How the removals `d` names and records were made: each warning's way of leaving out and
/// each record's, in turn.
fn removals<I>(d: &Done<I>) -> (Vec<Removal>, Vec<Removal>) {
    let named = d
        .report
        .warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::FeatureRemoved { how } => Some(how),
            _ => None,
        })
        .collect();
    (named, d.body.removed().iter().map(|r| r.how).collect())
}

/// PF3875 (the 12-12 sub-resolution rule): a cap's lump past the face, thinner than the
/// resolution, is gone from the subtractions too, named and recorded as the intersection and the
/// union record theirs. The block less the pin and the pin less the block both leave the lump
/// uncut (the build reads the cap and the face as one place there), a void the result fills
/// ([`Removal::Closed`]): the warning and the record's bound cover the exact volume's
/// difference. Past the resolution (the lump's top at or over 1e-5: `t` 1e-4 from `d` 3.01e-6,
/// 1.4e-4 from 2.1e-7, 2e-4 from -3.9e-6) the whole lump is cut and nothing is named. Where
/// the cap stands wholly off the face (`d` -1e-5 at 1e-4) there is no lump to name.
#[test]
fn a_cap_dent_under_the_resolution_is_named_and_recorded_in_both_subtractions() {
    let pin_volume = PI * R * R * H;
    // (t, d): the lump's top 1e-5 or less past the face, then more.
    let gone = [
        (1e-4, 2.9e-6),
        (1e-4, 3e-6),
        (1e-4, -2e-6),
        (1.4e-4, 1e-7),
        (1.4e-4, 2e-7),
        (2e-4, -5e-6),
        (2e-4, -4.1e-6),
        (2e-4, -4e-6),
    ];
    let built = [
        (1e-4, 3.01e-6),
        (1e-4, 3.1e-6),
        (1e-4, 5e-6),
        (1.4e-4, 2.1e-7),
        (1.4e-4, 1e-6),
        (2e-4, -3.9e-6),
        (2e-4, 0.0),
    ];
    for (t, d) in gone.into_iter().chain(built) {
        let lump = cap_lump(d, t);
        let is_gone = gone.contains(&(t, d));
        let (a, b) = (block(), pin_at(d, t));
        for (x, y, order, whole) in [
            (&a, &b, "block less pin", 16.0),
            (&b, &a, "pin less block", pin_volume),
        ] {
            let what = format!("t {t:e} d {d:e} {order}");
            let s = built_done(x, y, BooleanOp::Subtract, &what);
            let v = volume(&s.body);
            let want = whole - lump;
            if is_gone {
                // the lump stays uncut: the volume is the whole's, the record covers the lump
                let (named, recorded) = removals(&s);
                assert!(
                    !named.is_empty() && named.iter().all(|&h| h == Removal::Closed),
                    "{what}: {named:?}"
                );
                assert_eq!(recorded, [Removal::Closed], "{what}");
                assert!((v - whole).abs() <= 1e-9, "{what}: {v} against {whole}");
                crate::x::removal_recorded(&s, (v - want).abs(), &what);
            } else {
                assert_eq!(removals(&s), (vec![], vec![]), "{what}");
                assert!(
                    (v - want).abs() <= 1e-7 * lump,
                    "{what}: {v} against {want}"
                );
            }
        }
    }
    // the cap wholly off the face: no lump, nothing to name
    let (a, b) = (block(), pin_at(-1e-5, 1e-4));
    for (x, y) in [(&a, &b), (&b, &a)] {
        let s = built_done(x, y, BooleanOp::Subtract, "cap off the face");
        assert_eq!(removals(&s), (vec![], vec![]));
    }
}

/// PF3832 (the 12-10 sub-resolution ruling (e): geometry at or past the resolution stays):
/// a cap whose rim stands past the resolution, from just past it (`d` +3.01e-6: 1.001e-5 at
/// its highest; +3.1e-6: 1.01e-5) on, intersects to the whole closed-form lump, nothing left
/// out, in each frame and order. The band about the crossing of the two planes ends at the
/// crossing on the lump's side, so the lump's stretch between the crossing and the band's old
/// end line (within the tolerance of the face, but a part of the lump, no film of its own) is
/// built, not opened and recorded as the 12-12 "PF3261 band intersection" ruling had it (main
/// built 4.455e-10 of 5.4529e-8 at +3.2e-6). Just past the resolution the rim's top stands past
/// the reach of the face between the samples of the wall's section, which are within it: the
/// section stays the wall's, not the rim's (it was read along the rim, and the rim, joined on
/// the face's piece, could not be written on it: `Defect(Loops)`). The union closes the gap
/// the band spans on the cap's other side ([`Removal::Closed`]), recorded so its volume and the
/// bound cover the exact union; the subtractions are the operands less exactly the lump.
#[test]
fn a_cap_band_intersection_builds_the_whole_lump() {
    let pin_volume = PI * R * R * H;
    for d in [3.01e-6, 3.1e-6, 3.2e-6, 5e-6] {
        let t = 1e-4;
        let lump = cap_lump(d, t);
        for (az, spin) in [(0.0, 0.0), (0.0, 0.7), (0.6, 0.0)] {
            let (a, b) = (block(), pin_turned(d, t, az, spin));
            for (x, y, order) in [(&a, &b, "block and pin"), (&b, &a, "pin and block")] {
                let at = |op: &str| format!("d {d:e} az {az} spin {spin} {op} {order}");
                let what = at("I");
                let i = built_done(x, y, BooleanOp::Intersect, &what);
                assert_eq!(removals(&i), (vec![], vec![]), "{what}");
                // the closed form holds the wall upright: its lean is below 1e-7 of the lump
                let v = volume(&i.body);
                assert!(
                    (v - lump).abs() <= 1e-7 * lump,
                    "{what}: {v} against {lump}"
                );

                let what = at("U");
                let u = built_done(x, y, BooleanOp::Union, &what);
                let (named, recorded) = removals(&u);
                assert!(
                    !named.is_empty() && named.iter().all(|&h| h == Removal::Closed),
                    "{what}: {named:?}"
                );
                assert_eq!(recorded, [Removal::Closed], "{what}");
                let exact = 16.0 + pin_volume - lump;
                let v = volume(&u.body);
                crate::x::removal_recorded(&u, (v - exact).abs(), &what);

                let what = at("S");
                let s = built_done(x, y, BooleanOp::Subtract, &what);
                assert_eq!(removals(&s), (vec![], vec![]), "{what}");
                let want = if order == "block and pin" {
                    16.0
                } else {
                    pin_volume
                } - lump;
                let v = volume(&s.body);
                assert!(
                    (v - want).abs() <= 1e-7 * lump,
                    "{what}: {v} against {want}"
                );
            }
        }
    }
}

/// cap-review-4 FIX 1: a cap tilted 1.42e-4 whose lump reaches the resolution at its rim
/// (`d` 6.151151341e-8: 1.00000e-5 deep; 6.241151341e-8: 1.0001e-5), the piece past the band
/// narrower than the resolution in the plane. That piece is the lump's (the block's and the
/// pin's material between the faces), at or above the resolution, so it is not folded into
/// the band (which read the whole lump as one place and refused `ThinnerThanResolution`):
/// the plain crossing stands and the intersection builds the closed-form lump clean in each
/// frame and order, as main does.
#[test]
fn a_cap_lump_reaching_the_resolution_past_the_band_builds() {
    let t = 1.42e-4;
    for d in [6.151151341e-8, 6.241151341e-8] {
        let lump = cap_lump(d, t);
        for (az, spin) in [(0.0, 0.0), (0.6, 0.0)] {
            let (a, b) = (block(), pin_turned(d, t, az, spin));
            for (x, y, order) in [(&a, &b, "block and pin"), (&b, &a, "pin and block")] {
                let what = format!("d {d:e} az {az} {order}");
                let i = built_done(x, y, BooleanOp::Intersect, &what);
                assert_eq!(removals(&i), (vec![], vec![]), "{what}");
                let v = volume(&i.body);
                assert!((v - lump).abs() <= 1e-14, "{what}: {v:e} against {lump:e}");
            }
        }
    }
}

/// cap-review-4 FIX 3: a cap tilted 6e-5 sunk wholly into the block's top (`d`
/// 5.300252003e-6: 1.1e-6 to 9.5e-6 deep) has no crossing on its disc. Its turned
/// frames read it by its uv box, whose image runs past the disc to a crossing, and built a
/// band whose union named and recorded a closed gap where none is. Read by its rim, no frame
/// has a band: the union names nothing, exact unturned and tilted about 0.6 rad (the turned
/// frames refuse `ThinWall` there, as main does).
#[test]
fn a_cap_sunk_wholly_into_the_face_is_no_band_in_any_frame() {
    let (d, t) = (5.300252003e-6, 6e-5);
    for (az, spin) in [(0.0, 0.0), (0.0, 0.7), (0.6, 0.0), (PI / 4.0, 1.9)] {
        let (a, b) = (block(), pin_turned(d, t, az, spin));
        // The whole cap is in the block: the lump is the slanted disc over its middle's depth.
        let exact = 16.0 + PI * R * R * (H - (d - H * (1.0 - fmath::cos(t))));
        for (x, y, order) in [(&a, &b, "block and pin"), (&b, &a, "pin and block")] {
            let what = format!("az {az} spin {spin} {order}");
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match boolean(x, y, BooleanOp::Union, &mut cx) {
                Ok(u) => {
                    assert_eq!(removals(&u), (vec![], vec![]), "{what}");
                    contract(&u.body, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e}"));
                    let v = volume(&u.body);
                    assert!((v - exact).abs() <= 1e-12, "{what}: {v} against {exact}");
                }
                Err(e) => assert!(spin != 0.0, "{what}: {e:?}"),
            }
        }
    }
}

/// cap-review-4 FIX 2: a cap tilted 6e-5 wholly off the block's top on its gap side, 1.6e-6
/// to 1.001e-5 (and 1.0001e-5) off it, its rim's low side lying on the top within the
/// tolerance. The piece of the top that rim bounds was read off the cap's plane by the rim's
/// points (on that plane), not by its own plane's (the top's), proved 5.6e-15 off, and dropped
/// as a sheet under the resolution in one order: the intersection came out empty. Read on its
/// own plane it stands past the resolution, so both orders refuse it alike, as main does.
#[test]
fn a_cap_past_a_face_to_the_resolution_refuses_in_both_orders() {
    let t = 6e-5;
    for d in [5.810252003e-6, 5.801252003e-6] {
        let (a, b) = (block(), pin_turned(d, t, 0.0, 0.0));
        for (x, y, faces) in [(&a, &b, [0, 2]), (&b, &a, [2, 0])] {
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(x, y, BooleanOp::Intersect, &mut cx).map(|r| volume(&r.body));
            assert!(
                matches!(
                    got,
                    Err(BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { faces: f }))
                        if f.map(FaceId::raw) == faces
                ),
                "d {d:e} {faces:?}: {got:?}"
            );
        }
    }
}

/// The pin of [`pin_turned`] with its cap's middle over `(x, y)` rather than `(1.5, 0.07)`.
fn pin_over(x: f64, y: f64, d: f64, t: f64, az: f64) -> Brep {
    let (sa, ca) = fmath::sin_cos(az);
    let z = Vec3::new(-sa * fmath::sin(t), ca * fmath::sin(t), fmath::cos(t));
    let x0 = Vec3::new(ca, sa, 0.0);
    let x0 = x0 - z * (x0.dot(z) / z.dot(z));
    made::cylinder(
        &Frame::new(Point3::new(x, y, d - H), z, x0).unwrap(),
        Length::from_mm(R),
        Length::from_mm(H),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// [`block`]'s 4 x 4 x 1 plate with one round hole of radius `r` about `(x, y)`.
fn plate(x: f64, y: f64, r: f64) -> Brep {
    let mm = Length::from_mm;
    made::plate(
        &frame([-2.0, -2.0, 0.0], [0.0, 0.0, 1.0]),
        [4.0, 4.0],
        mm(1.0),
        &[made::Hole {
            centre: [x + 2.0, y + 2.0],
            radius: r,
        }],
        &Document::default(),
    )
    .unwrap()
    .body
}

/// cap-review-5 FIX 1: a band is one place of two faces only where both faces are there. A
/// plate's hole of radius 0.09 holding the whole cap (`d` 3.2e-6, `t` 1e-4): the faces share
/// no region, so nothing is between them; the intersection is empty and names nothing (the
/// band over the uv boxes refused `ThinnerThanResolution`). A hole of radius 0.07 under the
/// cap's high half: the intersection is the lump over the plate (the strip integral of the
/// cap's gap over cap and plate, 1.42127e-8; the band refused it). Its deepest point is where
/// the hole's rim crosses the cap's, `3.2e-6 + 0.035 sin 1e-4 = 6.7e-6` into the plate, under
/// the resolution: built clean before PF3270, gone now, named and recorded (the result-wide
/// check proves it within a slab `6.7e-6` thick over the plate's top).
#[test]
fn a_cap_over_a_plate_hole_is_no_band_where_the_plate_is_not() {
    let (d, t) = (3.2e-6, 1e-4);
    let pin = pin_at(d, t);
    let held = plate(1.5, 0.07, 0.09);
    for (x, y, order) in [(&held, &pin, "plate pin"), (&pin, &held, "pin plate")] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(x, y, BooleanOp::Intersect, &mut cx)
            .unwrap_or_else(|e| panic!("{order}: {e:?}"));
        assert_eq!(done.body.faces().count(), 0, "{order}");
        let (named, recorded) = removals(&done);
        assert!(named.is_empty() && recorded.is_empty(), "{order}");
    }
    let half = plate(1.5, 0.0, 0.07);
    let exact = 1.421_273_908_455_780e-8;
    for (x, y, order) in [(&half, &pin, "plate pin"), (&pin, &half, "pin plate")] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(x, y, BooleanOp::Intersect, &mut cx)
            .unwrap_or_else(|e| panic!("{order}: {e:?}"));
        crate::x::gone(&done, exact, order);
    }
}

/// cap-review-5 FIX 2: a cap on a radius-2 disc face at `(1.4, 1.4)`, inside the disc's uv box
/// but partly past its round rim (`d` 5e-6, `t` 1e-4 about an axis 0.6 rad from x): the band
/// would run where the disc is not, so the plain crossing stands and the intersection is the
/// lump over the disc, built clean (the strip integral, 5.65193e-8; the band answered
/// `Defect(Trace)`).
#[test]
fn a_cap_across_a_disc_faces_rim_is_no_band() {
    let mm = Length::from_mm;
    let disc = made::cylinder(
        &frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        mm(2.0),
        mm(1.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let pin = pin_over(1.4, 1.4, 5e-6, 1e-4, 0.6);
    let exact = 5.651_933_729_047_764e-8;
    for (x, y, order) in [(&disc, &pin, "disc pin"), (&pin, &disc, "pin disc")] {
        let v = built(x, y, BooleanOp::Intersect, order);
        assert!((v - exact).abs() <= 1e-6 * exact, "{order}: {v:e}");
    }
}

/// A rigid motion of the scene: turned `angle` about the unit axis `axis` through the
/// origin, then moved by `by`.
struct Motion {
    m: [[f64; 3]; 3],
    by: Vec3,
}

impl Motion {
    fn new(axis: [f64; 3], angle: f64, by: [f64; 3]) -> Self {
        let n = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
        let [x, y, z] = axis.map(|c| c / n);
        let (s, c) = fmath::sin_cos(angle);
        let k = 1.0 - c;
        Self {
            m: [
                [c + x * x * k, x * y * k - z * s, x * z * k + y * s],
                [y * x * k + z * s, c + y * y * k, y * z * k - x * s],
                [z * x * k - y * s, z * y * k + x * s, c + z * z * k],
            ],
            by: Vec3::new(by[0], by[1], by[2]),
        }
    }

    fn v(&self, v: Vec3) -> Vec3 {
        let m = &self.m;
        Vec3::new(
            m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
            m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
            m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z,
        )
    }

    fn frame(&self, o: Point3, z: Vec3, x: Vec3) -> Frame {
        let p = self.v(Vec3::new(o.x, o.y, o.z)) + self.by;
        Frame::new(Point3::new(p.x, p.y, p.z), self.v(z), self.v(x)).unwrap()
    }
}

/// cap-review-5 FIX 3: the cap of `d` -5e-6, `t` 1e-4 (its frame turned 0.7 rad about its
/// axis) leaves a lump 2e-6 deep on its solid side of the crossing, so its intersection is
/// gone wherever the scene stands: as built, moved 5000 off the origin, and turned and moved.
/// Moved, the band's tolerance (the coincidence reach, with the rounding of copies at the
/// coordinates' magnitude) put its end 1.8e-11 past the zone, and the band piece, read on
/// both sides of the crossing, refused `ThinnerThanResolution`; the lump lies on one side.
#[test]
fn a_cap_band_intersection_is_gone_wherever_the_scene_stands() {
    let (d, t, spin) = (-5e-6, 1e-4, 0.7);
    let exact = cap_lump(d, t);
    let z = Vec3::new(0.0, fmath::sin(t), fmath::cos(t));
    let x0 = Vec3::new(1.0, 0.0, 0.0);
    let y0 = z.cross(x0);
    let (ss, cs) = fmath::sin_cos(spin);
    let up = Vec3::new(0.0, 0.0, 1.0);
    for (name, motion) in [
        ("as built", Motion::new([0.0, 0.0, 1.0], 0.0, [0.0; 3])),
        (
            "moved",
            Motion::new([0.0, 0.0, 1.0], 0.0, [5000.0, 5000.0, -3000.0]),
        ),
        (
            "turned and moved",
            Motion::new([1.0, 2.0, 3.0], 0.9, [1000.0, -2000.0, 500.0]),
        ),
    ] {
        let doc = Document::default();
        let a = made::block(
            &motion.frame(Point3::new(-2.0, -2.0, 0.0), up, x0),
            [4.0, 4.0, 1.0].map(Length::from_mm),
            &doc,
        )
        .unwrap()
        .body;
        let b = made::cylinder(
            &motion.frame(Point3::new(1.5, 0.07, d - H), z, x0 * cs + y0 * ss),
            Length::from_mm(R),
            Length::from_mm(H),
            &doc,
        )
        .unwrap()
        .body;
        for (x, y, order) in [(&a, &b, "block pin"), (&b, &a, "pin block")] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let what = format!("{name} {order}");
            let done = boolean(x, y, BooleanOp::Intersect, &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            crate::x::gone(&done, exact, &what);
        }
    }
}

/// The triangle of circumradius `R` (a vertex along the frame's y), extruded `H` from its foot
/// at `(1.5, 0.07, d - H)` along its axis, tilted `t` about the horizontal axis `az` from x.
fn prism_turned(d: f64, t: f64, az: f64) -> Brep {
    let (sa, ca) = fmath::sin_cos(az);
    let z = Vec3::new(-sa * fmath::sin(t), ca * fmath::sin(t), fmath::cos(t));
    let x0 = Vec3::new(ca, sa, 0.0);
    let x0 = x0 - z * (x0.dot(z) / z.dot(z));
    let doc = Document::default();
    let p = [0.0, 1.0, 2.0].map(|k: f64| {
        let (s, c) = fmath::sin_cos(PI / 2.0 + 2.0 * PI * k / 3.0);
        Point2::new(R * c, R * s)
    });
    let segs = vec![
        Segment::line(p[0], p[1]),
        Segment::line(p[1], p[2]),
        Segment::line(p[2], p[0]),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(
        &region,
        &Frame::new(Point3::new(1.5, 0.07, d - H), z, x0).unwrap(),
        made::Span::new(Length::from_mm(0.0), Length::from_mm(H)),
        &doc,
    )
    .unwrap()
    .body
}

/// cap-review-5 FIX 4: a triangle cap tilted 1e-4 (`d` -3e-6: its far corner 7e-10 past the
/// resolution under the face, a gap narrower than the resolution in the plane, folded into
/// the band). The band takes the whole cap, so the cap's side rims, which cross the face
/// inside it, lie on the face end to end, and so does its far corner: the union cuts the
/// triangle out of the face and joins the prism there (it slit the face along the cap's near
/// rim alone and refused `NonManifold`). It closes the band's gap, named and recorded, the
/// volume within the bound of the closed form (the reviewer's 16.00089113999176, the prism
/// less the lump 1.4873e-10).
#[test]
fn a_triangle_cap_band_taking_the_whole_cap_unites() {
    let (d, t) = (-3e-6, 1e-4);
    let exact = 16.0 + 0.75 * 3.0_f64.sqrt() * R * R * H - 1.487_348_602_165_737e-10;
    for az in [0.0, 0.6] {
        let (a, b) = (block(), prism_turned(d, t, az));
        for (x, y, order) in [(&a, &b, "block and prism"), (&b, &a, "prism and block")] {
            let what = format!("az {az} {order}");
            let u = built_done(x, y, BooleanOp::Union, &what);
            let (named, recorded) = removals(&u);
            assert!(
                !named.is_empty() && named.iter().all(|&h| h == Removal::Closed),
                "{what}: {named:?}"
            );
            assert_eq!(recorded, [Removal::Closed], "{what}");
            crate::x::removal_recorded(&u, (volume(&u.body) - exact).abs(), &what);
        }
    }
}

/// A cap of [`pin_turned`]'s shape, its foot at `(at, d - H)`.
fn pin_turned_at(at: [f64; 2], d: f64, t: f64, az: f64, spin: f64) -> Brep {
    let (sa, ca) = fmath::sin_cos(az);
    let z = Vec3::new(-sa * fmath::sin(t), ca * fmath::sin(t), fmath::cos(t));
    let x0 = Vec3::new(ca, sa, 0.0);
    let x0 = x0 - z * (x0.dot(z) / z.dot(z));
    let x0 = x0 * (1.0 / x0.dot(x0).sqrt());
    let y0 = z.cross(x0) * (1.0 / z.dot(z).sqrt());
    let (ss, cs) = fmath::sin_cos(spin);
    made::cylinder(
        &Frame::new(Point3::new(at[0], at[1], d - H), z, x0 * cs + y0 * ss).unwrap(),
        Length::from_mm(R),
        Length::from_mm(H),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The cylinder of radius 2 standing on `z = 0` over the origin, height 1: its bottom a disc.
fn disc_base() -> Brep {
    made::cylinder(
        &frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        Length::from_mm(2.0),
        Length::from_mm(1.0),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The parameters `r` at which the line `c + r p` (`p` a unit vector) meets the circle of
/// radius `rho` about `o`, in order; `None` where it misses.
fn chord(c: [f64; 2], p: [f64; 2], o: [f64; 2], rho: f64) -> Option<(f64, f64)> {
    let q = [c[0] - o[0], c[1] - o[1]];
    let b = q[0] * p[0] + q[1] * p[1];
    let disc = b * b - (q[0] * q[0] + q[1] * q[1] - rho * rho);
    (disc > 0.0).then(|| (-b - disc.sqrt(), -b + disc.sqrt()))
}

/// The intersection of [`pin_turned_at`]'s cap (`at`, `d`, `t`, `az`) with [`disc_base`]: the
/// cap's height past the face, `d - H (1 - cos t) - s tan t` at `s` along the tilt's
/// gradient, over the cap's disc within the base's, summed by strips square to the gradient
/// (each strip's chord exact; the midpoint rule across them, to about 1e-7 of the whole).
fn disc_lump(at: [f64; 2], d: f64, t: f64, az: f64) -> f64 {
    let (sa, ca) = fmath::sin_cos(az);
    let (st, ct) = fmath::sin_cos(t);
    // the cap's centre, on the axis H up from the foot
    let c = [at[0] - sa * st * H, at[1] + ca * st * H];
    let (u, p) = ([-sa, ca], [ca, sa]);
    let (mid, slope) = (d - H * (1.0 - ct), st / ct);
    let n = 40_000;
    let ds = 2.0 * R / f64::from(n);
    (0..n)
        .map(|i| {
            let s = -R + (f64::from(i) + 0.5) * ds;
            let g = mid - slope * s;
            let w = [c[0] + s * u[0], c[1] + s * u[1]];
            let len = match (chord(w, p, c, R), chord(w, p, [0.0, 0.0], 2.0)) {
                (Some(a), Some(b)) => (a.1.min(b.1) - a.0.max(b.0)).max(0.0),
                _ => 0.0,
            };
            g.max(0.0) * len * ds
        })
        .sum()
}

/// The intersection of [`pin_at`]'s cap (`d`, `t`) with [`plate`]'s plate holed by radius
/// `r` about `hole` (the cap's centre over `(1.5, 0.07)`): as [`disc_lump`], each strip's
/// chord of the cap less its chord of the hole.
fn holed_lump(hole: [f64; 2], r: f64, d: f64, t: f64) -> f64 {
    let (st, ct) = fmath::sin_cos(t);
    let c = [1.5, 0.07 + st * H];
    let (mid, slope) = (d - H * (1.0 - ct), st / ct);
    let n = 40_000;
    let ds = 2.0 * R / f64::from(n);
    (0..n)
        .map(|i| {
            let s = -R + (f64::from(i) + 0.5) * ds;
            let g = mid - slope * s;
            let w = [c[0], c[1] + s];
            let Some(a) = chord(w, [1.0, 0.0], c, R) else {
                return 0.0;
            };
            let gone = chord(w, [1.0, 0.0], hole, r)
                .map_or(0.0, |h| (a.1.min(h.1) - a.0.max(h.0)).max(0.0));
            g.max(0.0) * (a.1 - a.0 - gone) * ds
        })
        .sum()
}

/// PF3261/PF3262 (cap-review-6 FIX 1): a cap tilted 1e-4 (`d` 3.2e-6) past the circular rim
/// of a disc base's bottom (the cap at 1.95 from the axis, its rim out to 2.02). The cap's
/// rim crosses the bottom at a small angle twice, the crossings' vertices holding gaps of
/// 4.1e-6 and 1e-5; between them, round most of a turn, it stands up to 1.02e-5 off the
/// bottom, past the coincidence. That window was proved within the coincidence plus the
/// larger end's gap over its whole length, so the rim lay on the bottom there: an extra lens
/// and an edge of four fins (`NonManifoldEdge`) where main refused. Each end's gap now covers
/// only the stretch next to it: the intersection is the lump past the face, one solid, clean,
/// in both orders and both frames of the cap.
#[test]
fn a_cap_tilted_past_a_disc_rim_intersects_clean() {
    let (at, d, t) = ([1.95, 0.0], 3.2e-6, 1e-4);
    let exact = disc_lump(at, d, t, 0.0);
    for spin in [0.0, 0.7] {
        let (a, b) = (disc_base(), pin_turned_at(at, d, t, 0.0, spin));
        for (x, y, order) in [(&a, &b, "base pin"), (&b, &a, "pin base")] {
            let what = format!("spin {spin} {order}");
            let v = built(x, y, BooleanOp::Intersect, &what);
            assert!(
                (v - exact).abs() <= 1e-6 * exact,
                "{what}: {v:e} vs {exact:e}"
            );
        }
    }
    // The cap partly outside the disc at 45 degrees round it, tilted about axes 0.6 rad and
    // pi/4 from x: the base and the pin. (The pin and the base refuse `Defect(Build)` here, as
    // on main: PF3261's G10 pb rows.)
    let at = [1.4, 1.4];
    for (az, spin) in [(0.6, 0.0), (PI / 4.0, 1.9)] {
        let exact = disc_lump(at, d, t, az);
        let (a, b) = (disc_base(), pin_turned_at(at, d, t, az, spin));
        let what = format!("at 1.4 az {az} spin {spin}");
        let v = built(&a, &b, BooleanOp::Intersect, &what);
        assert!(
            (v - exact).abs() <= 1e-6 * exact,
            "{what}: {v:e} vs {exact:e}"
        );
    }
}

/// PF3261/PF3262 (cap-band-13): a cap tilted 1e-4 (`d` 3.2e-6) over a plate whose hole of
/// radius 0.02 at `(1.5, 0.12)` lies under the cap's high half, 1.4e-5 inside its rim. The
/// line of the cap's top and the plate's bottom runs through the hole; the hole's rim lies
/// within the coincidence of the cap's top, and the cap's rim of the plate's bottom, so no
/// contact cut the line where it crosses them. Read whole, its middle in the hole, it was
/// dropped, and the lump below the crossing was counted inverted: the intersection 5.151e-8
/// (exact 5.45268e-8), the union and both differences 3.0e-9 off, all built clean (main
/// refused `LoopSense`). The line is now cut where it meets each lying edge: the
/// intersection and both differences build exact in both orders. The union is not cut (cut, it
/// keeps the hole's rim as an edge of four fins, PF3631); read whole, the line is dropped
/// across the hole's crossings, so it refuses `NonManifold` rather than build wrong, as main
/// refuses (the pin refuses all six).
#[test]
fn a_cap_over_a_plate_hole_inside_its_rim_cuts_the_line_at_the_hole() {
    let (d, t) = (3.2e-6, 1e-4);
    let (pin, holed) = (pin_at(d, t), plate(1.5, 0.12, 0.02));
    let exact = 5.452_684_020_985_145e-8;
    let (vp, vh) = (PI * R * R * H, 16.0 - PI * 0.02 * 0.02);
    for (x, y, order) in [(&holed, &pin, "plate pin"), (&pin, &holed, "pin plate")] {
        let v = built(x, y, BooleanOp::Intersect, order);
        assert!((v - exact).abs() <= 1e-6 * exact, "{order}: {v:e}");
    }
    for (x, y, whole, order) in [
        (&holed, &pin, vh, "plate pin"),
        (&pin, &holed, vp, "pin plate"),
    ] {
        let v = built(x, y, BooleanOp::Subtract, order);
        let want = whole - exact;
        assert!(
            (v - want).abs() <= 1e-3 * exact,
            "{order}: {v:e} vs {want:e}"
        );
    }
    for (x, y, order) in [(&holed, &pin, "plate pin"), (&pin, &holed, "pin plate")] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = boolean(x, y, BooleanOp::Union, &mut cx).map(|d| volume(&d.body));
        assert!(
            matches!(
                got,
                Err(BooleanError::Unsupported(
                    scx_boolean::BooleanUnsupported::NonManifold { .. }
                ))
            ),
            "{order}: union {got:?}"
        );
    }
}

/// PF3631 (cap-review-7): a cap tilted 2e-4 or 3e-4 (`d` 0 to 3e-6) over a plate whose hole of
/// radius 0.03 lies under the cap's middle, the crossing line through it. Cut where it meets
/// the hole's lying rim (PF3261, PF3262), the union kept the rim on the side where the faces
/// part as an edge of four fins (the cap's top either side of the rim, the hole's wall, the
/// plate's floor): the body failed its Full check (`NonManifoldEdge { fins: 4 }`) or the build
/// refused `Defect(Build)`. The union reads the line as before the cut: it refuses, or builds
/// one clean solid.
#[test]
fn a_union_over_a_lying_hole_never_keeps_its_rim_as_four_fins() {
    let holed = plate(1.5, 0.07, 0.03);
    let (vp, vh) = (PI * R * R * H, 16.0 - PI * 0.03 * 0.03);
    for (d, t) in [(0.0, 3e-4), (1e-6, 2e-4), (3e-6, 2e-4)] {
        let pin = pin_at(d, t);
        for (x, y, order) in [(&holed, &pin, "plate pin"), (&pin, &holed, "pin plate")] {
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            if let Ok(done) = boolean(x, y, BooleanOp::Union, &mut cx) {
                contract(&done.body, Contacts::Refused)
                    .unwrap_or_else(|e| panic!("d {d:e} t {t:e} {order}: {e}"));
                // Built, it is the union, within what it records (cap-review-8 FIX 5): a
                // union that dropped the line across the hole is off by the lump.
                let want = vh + vp - holed_lump([1.5, 0.07], 0.03, d, t);
                let bound: f64 = done.body.removed().iter().map(|r| r.bound).sum();
                let v = volume(&done.body);
                assert!(
                    (v - want).abs() <= bound + 1e-12,
                    "d {d:e} t {t:e} {order}: {v:e} vs {want:e}, recorded {bound:e}"
                );
            }
        }
    }
}

/// cap-review-8 FIX 2: the cap of [`a_cap_over_a_plate_hole_inside_its_rim_cuts_the_line_at_the_hole`]
/// turned to frame (pi/4, 1) (`t` 1e-4, `d` 2.95e-6 and 3e-6), its crossing line leaving the
/// plate past the hole. Cut at the hole, the line's kept piece ended on the hole's lying rim and
/// the subtraction refused `Defect(Seeds)` in both orders; read whole, as before the cut, both
/// subtractions build clean and agree on the lump they remove.
#[test]
fn a_cap_line_leaving_the_plate_past_a_lying_hole_subtracts_clean() {
    let holed = plate(1.5, 0.12, 0.02);
    let (vp, vh) = (PI * R * R * H, 16.0 - PI * 0.02 * 0.02);
    for d in [2.95e-6, 3e-6] {
        let pin = pin_turned_at([1.5, 0.07], d, 1e-4, PI / 4.0, 1.0);
        let off_plate = vh - built(&holed, &pin, BooleanOp::Subtract, "plate pin");
        let off_pin = vp - built(&pin, &holed, BooleanOp::Subtract, "pin plate");
        assert!(
            (0.0..1e-7).contains(&off_plate) && (off_plate - off_pin).abs() <= 1e-9,
            "d {d:e}: plate loses {off_plate:e}, pin {off_pin:e}"
        );
    }
}
