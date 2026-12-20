// Written for solidcorex. Apache-2.0.
//! Inward shells whose walls cross (row PF6018, found by shell-cavity-1 under PF6010): a cup
//! (a tube of radii 8 and 12, 10 tall, with a 4 mm floor), the 45-degree cone ring of
//! `cavity_walls_meet`, a tube with a slanted open top, and a 4 x 4.0002 x 10 box open at its
//! top. Past a wall of 2 mm their opposite walls cross: no point of the body lies the wall from
//! every closed face, so no cavity stays, and the shell is refused by name, never built inside
//! out (a defect) and never the body returned whole or with a sliver cavity.
//!
//! Before PF6018 the cup, the ring and the slanted tube failed as a defect at every crossing
//! (the offset's top annulus kept its two circles with the outer one inside the hole, and the
//! replacement checked the orientation of a body that encloses nothing), and the box open at
//! its top came back with a cavity `0.2 x 0.1998 x 7.9` (its four turned walls read as a
//! floor) and no warning. The pin (040be9a512) builds each at 1.9 mm to the volumes below and
//! refuses the crossings (`WallLeavesNoRoom`; the 30-degree slanted tube at 2 mm plus a zone
//! `Unsound`); the 45-degree slanted tube it refuses at every wall (`EdgeVanishes`), which scx
//! builds to its closed form (docs/12).
//!
//! The walls a quarter and a half zone past the meeting are within the zone of it, the gone
//! band of PF6010 (rows PF6019, PF6030 own that answer): here only never a defect.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};

use scx_brep::op::Done;
use scx_brep::{Brep, FaceId};
use scx_num::error::ErrorKind;
use scx_offset::{Join, OffsetError, Shelled, shell};

use crate::sc_b11::{at, block, cut, cylinder, face_at, frame, mm, rel, sound, vol, with_cx};

fn shelled(b: &Brep, open: &[FaceId], t: f64) -> Result<Done<Shelled>, OffsetError> {
    with_cx(|cx| shell(b, open, mm(-t), Join::Extend, cx))
}

/// The walls built (closed form `cavity`, to `tol` relative), crossing within the zone (never
/// a defect) and crossing past it (refused).
fn walls(case: &str, b: &Brep, open: &[FaceId], cavity: &dyn Fn(f64) -> f64, tol: f64) {
    let zone = b.resolution().zone().mm();
    let whole = vol(b);
    for t in [1.0, 1.9] {
        let case = format!("{case} wall {t}");
        let made = shelled(b, open, t).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        sound(&case, &made.body);
        let want = whole - cavity(t);
        assert!(
            rel(vol(&made.body), want) < tol,
            "{case}: {} vs {want}",
            vol(&made.body)
        );
    }
    for t in [2.0 + zone / 4.0, 2.0 + zone / 2.0] {
        if let Err(e) = shelled(b, open, t) {
            assert_ne!(e.kind(), ErrorKind::Defect, "{case} wall {t}: {e:?}");
        }
    }
    for t in [2.0 + zone, 2.1, 2.5] {
        let case = format!("{case} wall {t}");
        match shelled(b, open, t) {
            Ok(made) => panic!(
                "{case}: built, volume {} of {whole}, {} faces",
                vol(&made.body),
                made.body.faces().count()
            ),
            Err(e) => assert!(
                matches!(e, OffsetError::NoRoom { .. } | OffsetError::NoSolid),
                "{case}: {e:?}"
            ),
        }
    }
}

/// A cup: the tube of radii 8 and 12, 10 tall, its bore from a 4 mm floor up, open at its top
/// or closed. Its cavity at a wall `t < 2` is the disc of radius `12 - t` from `z = t` to the
/// floor's inset `4 - t`, and above that the annulus `8 + t .. 12 - t` up to the top (10 open,
/// `10 - t` closed).
#[test]
fn a_cup_whose_walls_cross_is_refused() {
    let b = cut(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 10.0),
        &cylinder([0.0, 0.0, 4.0], [0.0, 0.0, 1.0], 8.0, 8.0),
    );
    let top = face_at(&b, [10.0, 0.0, 10.0]);
    let cavity = |t: f64, hi: f64| {
        let (out, bore) = (12.0 - t, 8.0 + t);
        PI * out * out * (4.0 - 2.0 * t) + PI * (out * out - bore * bore) * (hi - (4.0 - t))
    };
    walls("cup open", &b, &[top], &|t| cavity(t, 10.0), 1e-9);
    walls("cup closed", &b, &[], &|t| cavity(t, 10.0 - t), 1e-9);
}

/// The ring between two cones at 45 degrees, 4 mm apart square to them (`cavity_walls_meet`'s),
/// opened at its top or closed: its section a parallelogram, the cavity a wall `t < 2` leaves
/// is the parallelogram `sqrt 2 (4 - 2 t)` wide radially from `z = t` (closed: to `10 - t`),
/// revolved about its centroid (Pappus).
#[test]
fn a_cone_ring_whose_walls_cross_is_refused() {
    let g = 4.0 * SQRT_2;
    let cone = |z: f64, r: [f64; 2], h: f64| {
        with_cx(|cx| {
            scx_make::cone(&at([0.0, 0.0, z]), [mm(r[0]), mm(r[1])], mm(h), cx)
                .unwrap()
                .body
        })
    };
    let b = cut(
        &cone(0.0, [12.0, 22.0], 10.0),
        &cone(-1.0, [11.0 - g, 23.0 - g], 12.0),
    );
    let top = face_at(&b, [22.0 - g / 2.0, 0.0, 10.0]);
    let cavity = |t: f64, hi: f64| {
        let area = SQRT_2 * (4.0 - 2.0 * t) * (hi - t);
        2.0 * PI * (12.0 - g / 2.0 + 0.5 * (t + hi)) * area
    };
    walls("cone ring open", &b, &[top], &|t| cavity(t, 10.0), 1e-9);
    walls("cone ring closed", &b, &[], &|t| cavity(t, 10.0 - t), 1e-9);
}

/// The tube of radii 8 and 12 standing on `z = 0`, its top cut by the plane through
/// `(0, 0, 10)` leaning by `asin s` about the y axis.
fn slanted(s: f64) -> Brep {
    let tube = cut(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, 40.0),
        &cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 8.0, 42.0),
    );
    let c = (1.0 - s * s).sqrt();
    // the half-space above the plane, normal (s, 0, c)
    let f = frame(
        [-50.0 * c, -50.0, 10.0 + 50.0 * s],
        [s, 0.0, c],
        [c, 0.0, -s],
    );
    let above = with_cx(|cx| {
        scx_make::block(&f, [mm(100.0), mm(100.0), mm(50.0)], cx)
            .unwrap()
            .body
    });
    cut(&tube, &above)
}

/// `int max(0, h + k x) dA` over the disc of radius `r` about the axis: the plane's height
/// over the cavity's floor, `h` on the axis, rising `k` along x, where it stands above it.
/// With `|h| < k r` the disc's part `x > -h / k` (the segment's area and moment in closed
/// form), else all of it or none.
fn under_plane(r: f64, h: f64, k: f64) -> f64 {
    let c = h / k;
    if c >= r {
        return PI * r * r * h;
    }
    if c <= -r {
        return 0.0;
    }
    let root = (r * r - c * c).sqrt();
    let area = PI * r * r - r * r * scx_num::fmath::acos(c / r) + c * root;
    k * (c * area + 2.0 / 3.0 * root * root * root)
}

/// A tube with a slanted open top, at 30 and 45 degrees: its cavity is the annulus
/// `8 + t .. 12 - t` from `z = t` up to the top's plane, which stays (at 45 degrees the plane
/// dips under the bottom's inset beside the axis, the cavity clipped there). The walls cross
/// past 2 mm as the tube's do.
#[test]
fn a_tube_with_a_slanted_open_top_builds_and_its_crossing_is_refused() {
    for s in [0.5, FRAC_1_SQRT_2] {
        let b = slanted(s);
        let top = face_at(&b, [0.0, 10.0, 10.0]);
        let k = s / (1.0 - s * s).sqrt();
        let cavity =
            |t: f64| under_plane(12.0 - t, 10.0 - t, k) - under_plane(8.0 + t, 10.0 - t, k);
        // at 45 degrees an edge of the build is sampled (a `Sampled` warning), its volume
        // to 1e-8
        walls(&format!("slanted {s}"), &b, &[top], &cavity, 1e-8);
    }
}

/// t2 zzJX: a 4 x 4.0002 x 10 box open at its top. Shelled 1.9 its cavity is the box
/// `0.2 x 0.2002 x 8.1`; shelled 2.1 or 2.5 its x walls cross by 0.2 (1) and its y walls by
/// 0.1998 (0.9998), so no cavity stays: refused for its room (as the pin), not built with the
/// box `0.2 x 0.1998 x 7.9` the walls' turned faces enclosed (the product of the two reversed
/// widths and the surviving height).
#[test]
fn a_box_open_at_its_top_whose_walls_cross_both_ways_is_refused() {
    let b = block([0.0; 3], [4.0, 4.0002, 10.0]);
    let top = face_at(&b, [2.0, 2.0001, 10.0]);
    let made = shelled(&b, &[top], 1.9).unwrap();
    sound("near square 1.9", &made.body);
    let want = 4.0 * 4.0002 * 10.0 - 0.2 * 0.2002 * 8.1;
    assert!(
        rel(vol(&made.body), want) < 1e-9,
        "near square 1.9: {}",
        vol(&made.body)
    );
    for t in [2.1, 2.5] {
        match shelled(&b, &[top], t) {
            Ok(made) => panic!("near square {t}: built, volume {}", vol(&made.body)),
            Err(e) => assert!(
                matches!(e, OffsetError::NoRoom { .. }),
                "near square {t}: {e:?}"
            ),
        }
    }
}
