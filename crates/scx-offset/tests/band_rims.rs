// Written for solidcorex. Apache-2.0.
//! Row PF3398's band cavity (a rod's cavity from the zone to two zones across) by how far
//! apart its rims stand (shell-cavity-review-1). F1: the rims' true distance, not the gap along
//! a generator, decides whether the cavity stays: beside ends slanted to the axis, rims under
//! the zone apart square to their planes along every generator leave a cavity thinner than the
//! zone between its ends, gone with a warning as a square disc's under the zone is (the 12-12
//! sub-resolution ruling), never built thin; a wedge under the zone only at its thinnest
//! generator keeps a part past the zone, so it is not gone whole but refused naming the room,
//! as the pin refuses it (PF3398 fix round; building that part is row PF3889); at the zone and
//! over it is built, its volume the closed form. F2: short rods whose rims stand one to two zones apart build exact with the full check
//! finding nothing; it may leave the rims' pair undecided at its precision only under two zones
//! (row PF3867 decides it).

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_brep::op::{NotHonoured, Warning, WarningKind};
use scx_brep::{Brep, Entity, FaceId};
use scx_check::{Class, Scope, Undecided, Why};
use scx_offset::{Join, OffsetError, WallLimit, shell};

use crate::sc_b11::{
    block, cut, cylinder, extrude_in, face_at, frame, mm, polygon, sound, vol, with_cx,
};

/// The zone of the default resolution every body here is made in.
fn zone() -> f64 {
    block([0.0; 3], [1.0; 3]).resolution().zone().mm()
}

/// A rod of radius `r` along (0.8, 0, 0.6), its ends cut square to z at `z = a` (bottom) and
/// `z = b` (top), each end slanted to the axis (`|n . z| = 0.6`), with its top face.
fn slanted(r: f64, a: f64, b: f64) -> (Brep, FaceId) {
    let d = [0.8, 0.0, 0.6];
    // the axis from `2 r` below the bottom to `2 r` above the top, its own caps cut off
    let t = (a - 2.0 * r) / 0.6;
    let rod = cylinder([0.8 * t, 0.0, 0.6 * t], d, r, (b - a + 4.0 * r) / 0.6);
    let big = 10.0 * (b - a + 10.0 * r) + 10.0 * b.abs();
    let rod = cut(&rod, &block([-big, -big, b], [2.0 * big, 2.0 * big, big]));
    let rod = cut(
        &rod,
        &block([-big, -big, a - big], [2.0 * big, 2.0 * big, big]),
    );
    let top = face_at(&rod, [0.8 * b / 0.6, 0.0, b]);
    (rod, top)
}

/// A rod of radius `r` along z, its bottom its own cap at z = 0, square to the axis, its top
/// cut by the plane through (0, 0, `h`) whose normal `(sin a, 0, cos a)` stands at the angle
/// `a` (`sin a`, `cos a` given) to the axis, the top `z = h - x tan a`: the two ends a wedge.
/// With its top face.
fn wedge(r: f64, h: f64, (sin, cos): (f64, f64)) -> (Brep, FaceId) {
    let rod = cylinder([0.0; 3], [0.0, 0.0, 1.0], r, h + 4.0 * r);
    let f = frame([0.0, 0.0, h], [sin, 0.0, cos], [cos, 0.0, -sin]);
    let big = 10.0 * (h + 10.0 * r);
    let knife = extrude_in(
        &f,
        polygon(&[[-big, -big], [big, -big], [big, big], [-big, big]]),
        Vec::new(),
        0.0,
        big,
    );
    let rod = cut(&rod, &knife);
    let top = face_at(&rod, [0.0, 0.0, h]);
    (rod, top)
}

/// The shell of `rod` by the wall `w`, `open` open, is gone: the rod whole, Full clean, with
/// the warning of walls that meet (an open face named, or the solid region where none is).
fn gone(case: &str, rod: &Brep, open: &[FaceId], w: f64) {
    let done = with_cx(|cx| shell(rod, open, mm(-w), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
    let region = rod.regions().find(|g| g.is_solid()).unwrap().id();
    let want: Vec<Warning> = if open.is_empty() {
        vec![Warning {
            entity: Entity::Region(region),
            kind: WarningKind::CavityGone,
        }]
    } else {
        open.iter()
            .map(|&f| Warning {
                entity: Entity::Face(f),
                kind: WarningKind::PickNotHonoured {
                    why: NotHonoured::ShellWallsMeet,
                },
            })
            .collect()
    };
    assert_eq!(done.report.warnings, want, "{case}");
    assert_eq!(vol(&done.body), vol(rod), "{case}: the rod whole");
    sound(case, &done.body);
}

/// The shell of `rod` by the wall `w`, `open` open, is refused naming the room of the rod's
/// wall (`WallTooThin`, the asked wall `w` past it), as the pin refuses it: a cavity that is
/// neither gone whole nor written.
fn refused(case: &str, rod: &Brep, open: &[FaceId], w: f64) {
    match with_cx(|cx| shell(rod, open, mm(-w), Join::Extend, cx)) {
        Err(OffsetError::WallTooThin {
            face: Some(_),
            room,
            asked,
            limit: WallLimit::Room,
        }) => {
            assert_eq!(asked.mm(), w, "{case}");
            assert!(room.mm() < w, "{case}: room {} vs {w}", room.mm());
        }
        other => panic!("{case}: {:?}", other.map(|d| d.report.warnings)),
    }
}

/// The shell of `rod` by the wall `w`, `open` open, builds its cavity, of volume `cavity`, with
/// no warning; the full check finds nothing, a solid, and leaves undecided at most the rims'
/// pair at its precision (`LoopsCross`), and only where they stand under two zones apart
/// (`apart`, row PF3867).
fn built(case: &str, rod: &Brep, open: &[FaceId], w: f64, cavity: f64, apart: f64) {
    let done = with_cx(|cx| shell(rod, open, mm(-w), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
    assert!(
        done.report.warnings.is_empty(),
        "{case}: {:?}",
        done.report.warnings
    );
    // the cavity's faces are there (at radius 1 its volume is under the rounding of the rod's)
    assert!(
        done.body.faces().count() > rod.faces().count(),
        "{case}: no cavity"
    );
    // `vol` is held to 1e-12 of the volume, both sides
    let (whole, got) = (vol(rod), vol(&done.body));
    let slack = 2.5e-12 * whole;
    assert!(
        ((whole - got) - cavity).abs() <= slack,
        "{case}: {} vs {cavity} (slack {slack})",
        whole - got
    );
    // at 50 zones of radius the cavity's volume is well over the rounding: held to 1e-5 of it
    if cavity > 1e5 * slack {
        assert!(
            ((whole - got) - cavity).abs() <= 1e-5 * cavity,
            "{case}: {} vs {cavity}",
            whole - got
        );
    }
    let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
    let undecided_ok = report.undecided.iter().all(|u| {
        apart < 2.0 * zone()
            && matches!(
                u,
                Undecided::LoopsCross {
                    why: Why::Precision,
                    ..
                }
            )
    });
    assert!(
        report.list.is_empty() && report.class == Class::Solid && undecided_ok,
        "{case}: {report:?}"
    );
}

/// F1: a rod of radius 1 along (0.8, 0, 0.6), both ends cut by planes square to z (`|n . z|
/// = 0.6`), shelled to a cavity of radius 0.6, 0.75 and 0.95 zones, open at the top or
/// closed, its rims 0.7 and 0.9 zones apart square to the planes (1.17 and 1.5 zones along a
/// generator, which the guard read before): the cavity is thinner than the zone between its
/// ends and gone with a warning, where it was built, the top-open 0.9 one failing Full
/// (`FacesCross`). From one zone apart it is built, its volume `pi c^2 D / 0.6` for rims `D`
/// apart.
#[test]
fn slanted_parallel_ends_under_the_zone_apart_are_gone() {
    let zone = zone();
    for k in [0.6, 0.75, 0.95] {
        let c = k * zone;
        let w = 1.0 - c;
        for apart in [0.7, 0.9, 1.05, 1.5] {
            let d = apart * zone;
            for open_top in [true, false] {
                // the bottom at z = 2 moved up `w`; the top at `b`, moved down `w` if closed
                let b = 2.0 + w + d + if open_top { 0.0 } else { w };
                let (rod, top) = slanted(1.0, 2.0, b);
                let open = if open_top { vec![top] } else { vec![] };
                let case = format!("slanted, cavity {k} zone, rims {apart} zone, open {open_top}");
                if apart < 1.0 {
                    gone(&case, &rod, &open, w);
                } else {
                    built(&case, &rod, &open, w, PI * c * c * d / 0.6, d);
                }
            }
        }
    }
}

/// F1 and the fix round: a rod of radius 1 along z, square at its bottom, its top cut at 45
/// degrees to the axis: the moved ends a wedge, its cavity of radius 0.75 zone. Its rims'
/// least gap along a generator (`D sqrt 2` for rims `D` apart, at the generator up the slope)
/// and its greatest (that and `2 c`, 1.5 zones more) never both stand under the zone: where
/// the rims stand 0.7 and 0.9 zones apart at the thinnest, and where that gap is 1.05 to 1.4
/// zones (0.74 to 0.99 zones apart, which the guard built before), the cavity is under the
/// zone only along some generators, so it is not gone whole (that removed geometry past the
/// zone) but refused naming the room, as the pin and main refuse it. From one zone apart it is
/// built, its volume `pi c^2` times its height on the axis (the top's height is linear across
/// the disc).
#[test]
fn a_wedge_under_the_zone_only_at_its_thinnest_is_refused() {
    let zone = zone();
    let s = FRAC_1_SQRT_2;
    let s2 = 2.0_f64.sqrt();
    let c = 0.75 * zone;
    let w = 1.0 - c;
    let along = [1.05, 1.2, 1.4].map(|g| g / s2);
    for apart in [0.7, 0.9].into_iter().chain(along).chain([1.05, 1.5]) {
        let d = apart * zone;
        // least gap along a generator, at x = c: from the bottom moved up `w` to the top
        // `z = h' - x`, `h'` the top's height on the axis (moved down `w sqrt 2` if closed)
        let g = d * s2;
        for open_top in [true, false] {
            let axis_top = w + g + c;
            let h = axis_top + if open_top { 0.0 } else { w * s2 };
            let (rod, top) = wedge(1.0, h, (s, s));
            let open = if open_top { vec![top] } else { vec![] };
            let case = format!("wedge, rims {apart} zone, open {open_top}");
            if apart < 1.0 {
                refused(&case, &rod, &open, w);
            } else {
                built(&case, &rod, &open, w, PI * c * c * (axis_top - w), d);
            }
        }
    }
}

/// The fix round: a shallow wedge, its top cut at `tan a = 0.1` to the axis, its cavity of
/// radius 0.75 zone, so its greatest gap along a generator stands `2 c tan a` (0.15 zone) over
/// its least. Least gaps of 0.5 and 0.8 zone leave the rims under the zone along every
/// generator: the cavity is thinner than the zone between its ends and gone with a warning,
/// Full clean. A least gap of 0.9 zone (0.896 zone apart square to the top, 1.05 zones along
/// the thickest generator) is under the zone only along some: refused naming the room. From
/// one zone apart at the thinnest it is built, its volume `pi c^2` times its height on the
/// axis.
#[test]
fn a_wedge_under_the_zone_along_every_generator_is_gone() {
    let zone = zone();
    let (sin, cos) = (0.1 / 1.01_f64.sqrt(), 1.0 / 1.01_f64.sqrt());
    let c = 0.75 * zone;
    let w = 1.0 - c;
    for (gap, want) in [
        (0.5, "gone"),
        (0.8, "gone"),
        (0.9, "refused"),
        (1.05 / cos, "built"),
        (1.5 / cos, "built"),
    ] {
        let g = gap * zone;
        for open_top in [true, false] {
            // the top `z = h' - 0.1 x`, least gap at x = c (moved down `w / cos a` if closed)
            let axis_top = w + g + 0.1 * c;
            let h = axis_top + if open_top { 0.0 } else { w / cos };
            let (rod, top) = wedge(1.0, h, (sin, cos));
            let open = if open_top { vec![top] } else { vec![] };
            let case = format!("shallow wedge, least gap {gap} zone, open {open_top}");
            match want {
                "gone" => gone(&case, &rod, &open, w),
                "refused" => refused(&case, &rod, &open, w),
                _ => built(&case, &rod, &open, w, PI * c * c * (axis_top - w), g * cos),
            }
        }
    }
}

/// F2: short rods whose cavity of radius 0.75 zone is 1.05, 1.2, 1.5 and 2.1 zones long between
/// its rims, open at the top or closed, with square ends (along z) and slanted ends (along
/// (0.8, 0, 0.6), the length square to the planes), at radius 1 and at 50 zones (where the
/// cavity's volume shows against the rod's): each builds exact, the full check finding nothing;
/// under two zones it may leave the rims' pair undecided at its precision (row PF3867).
#[test]
fn short_band_cavities_build_exact() {
    let zone = zone();
    let c = 0.75 * zone;
    for r in [1.0, 50.0 * zone] {
        let w = r - c;
        for apart in [1.05, 1.2, 1.5, 2.1] {
            let d = apart * zone;
            for open_top in [true, false] {
                let len = d + w + if open_top { 0.0 } else { w };
                let rod = cylinder([0.0; 3], [0.0, 0.0, 1.0], r, len);
                let top = face_at(&rod, [0.0, 0.0, len]);
                let open = if open_top { vec![top] } else { vec![] };
                let case = format!("square, r {r}, rims {apart} zone, open {open_top}");
                built(&case, &rod, &open, w, PI * c * c * d, d);
                let a = 2.0 * r;
                let (rod, top) = slanted(r, a, a + len);
                let open = if open_top { vec![top] } else { vec![] };
                let case = format!("slanted, r {r}, rims {apart} zone, open {open_top}");
                built(&case, &rod, &open, w, PI * c * c * d / 0.6, d);
            }
        }
    }
}
