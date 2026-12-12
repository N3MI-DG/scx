// Written for solidcorex. Apache-2.0.
//! The shell's up-front cavity certificates (`cavity_gone`) past the one-face rod: a cylinder
//! split into faces (PF3416), a ball and a rod with rounded ends (PF3417), and the room of a
//! disc whose end walls meet before its radius does (PF3415, PF3418). Every cavity whose
//! diameter is under the zone is gone with a warning (the owner's 12-12 ruling); a rod's from
//! the zone to two zones is refused naming the room, a ball's is built (shell-review-1); a wall
//! that leaves no cavity names the wall at which it vanishes less two zones, which builds, its
//! volume a closed form.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{NotHonoured, Warning, WarningKind};
use scx_brep::{Brep, Entity, FaceId};
use scx_num::frame::Sense;
use scx_offset::{Join, OffsetError, shell};
use scx_planar::Segment;
use scx_surface::Surface;

use crate::sc_b11::{
    cylinder, extrude_xy, face_at, fillet, mm, p2, rel, sound, sphere, vol, with_cx,
};

fn shell_by(
    b: &Brep,
    open: &[FaceId],
    w: f64,
    join: Join,
) -> Result<scx_brep::op::Done<scx_offset::Shelled>, OffsetError> {
    with_cx(|cx| shell(b, open, mm(-w), join, cx))
}

/// The first face of `b` on a surface `of` picks.
fn first(b: &Brep, of: impl Fn(&Surface) -> bool) -> FaceId {
    b.faces().find(|f| of(f.surface())).unwrap().id()
}

/// `b` whole, with `warnings`, Full clean.
fn gone(case: &str, b: &Brep, open: &[FaceId], w: f64, join: Join, warnings: &[Warning]) {
    let done = shell_by(b, open, w, join).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    assert_eq!(vol(&done.body), vol(b), "{case}: the body whole");
    assert_eq!(done.report.warnings, warnings, "{case}");
    sound(case, &done.body);
}

/// Refused `WallTooThin` naming `face` and the room `room`.
fn refused(
    case: &str,
    b: &Brep,
    open: &[FaceId],
    w: f64,
    join: Join,
    face: Option<FaceId>,
    room: f64,
) {
    match shell_by(b, open, w, join) {
        Err(OffsetError::WallTooThin {
            face: f,
            room: r,
            asked,
        }) => {
            assert_eq!(f, face, "{case}");
            assert_eq!(r.mm(), room, "{case}");
            assert_eq!(asked.mm(), w, "{case}");
        }
        other => panic!(
            "{case}: {:?}",
            other.map(|d| (vol(&d.body), d.report.warnings))
        ),
    }
}

/// Built with no warning, Full clean, its volume `want` within `tol` relative.
fn built(case: &str, b: &Brep, open: &[FaceId], w: f64, want: f64, tol: f64) {
    let done = shell_by(b, open, w, Join::Extend).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    assert!(
        done.report.warnings.is_empty(),
        "{case}: {:?}",
        done.report.warnings
    );
    sound(case, &done.body);
    assert!(
        rel(vol(&done.body), want) < tol,
        "{case}: {} vs {want}",
        vol(&done.body)
    );
}

/// A rod of radius `r` and height 10 about the z axis through (`x`, `y`), its wall two
/// half-cylinder faces (an extrude of two arcs).
fn two_face_rod(x: f64, y: f64, r: f64) -> Brep {
    extrude_xy(
        vec![
            Segment::arc(p2(x, y), p2(x + r, y), p2(x - r, y), Sense::Forward),
            Segment::arc(p2(x, y), p2(x - r, y), p2(x + r, y), Sense::Forward),
        ],
        0.0,
        10.0,
    )
}

/// Row PF3416 (shell-review-3 N1): a rod whose wall is a cylinder in two faces is read as the
/// one-face rod is. Cavity diameters under the zone (0.3, 0.49 zones of radius) are gone with a
/// warning naming the first wall face, open at the top or closed, where they came back whole
/// with no warning (open) or `NoSolid` (closed); from the zone to two zones (0.51 to 0.99 zone of
/// radius) the wall is refused naming the room `r - 2 zone`; past that (1.01, 1.5) the cavity
/// builds, exact. Exactly half a zone and one zone are left out: the float of `r - w` decides
/// there (at one zone far off, a hair over, the cavity is dropped silently on main and branch
/// alike: the band's upper edge, row PF3398).
#[test]
fn a_cylinder_in_two_faces_is_read_as_one_rod() {
    for (x, y, r) in [(0.0, 0.0, 1.0), (500.0, -300.0, 0.3)] {
        let rod = two_face_rod(x, y, r);
        let zone = rod.resolution().zone().mm();
        assert_eq!(rod.faces().count(), 4);
        let side = first(&rod, |s| matches!(s, Surface::Cylinder(_)));
        // the radius the arcs give (500.3 - 500 is not 0.3)
        let r = match rod.face(side).unwrap().surface() {
            Surface::Cylinder(c) => c.radius().mm(),
            _ => unreachable!(),
        };
        let top = face_at(&rod, [x, y + 0.1 * r, 10.0]);
        for k in [0.3, 0.49, 0.51, 0.75, 0.99, 1.01, 1.5] {
            let w = r - k * zone;
            for open in [vec![top], vec![]] {
                let case = format!("r {r} at ({x}, {y}), cavity {k} zone, open {}", open.len());
                if 2.0 * (r - w) < zone {
                    let warning = if open.is_empty() {
                        Warning {
                            entity: Entity::Face(side),
                            kind: WarningKind::CavityGone,
                        }
                    } else {
                        Warning {
                            entity: Entity::Face(top),
                            kind: WarningKind::PickNotHonoured {
                                why: NotHonoured::ShellCavityGone { face: side },
                            },
                        }
                    };
                    gone(&case, &rod, &open, w, Join::Extend, &[warning]);
                } else if r - w <= zone {
                    refused(
                        &case,
                        &rod,
                        &open,
                        w,
                        Join::Extend,
                        Some(side),
                        r - 2.0 * zone,
                    );
                } else {
                    let c = r - w;
                    let len = if open.is_empty() {
                        10.0 - 2.0 * w
                    } else {
                        10.0 - w
                    };
                    built(
                        &case,
                        &rod,
                        &open,
                        w,
                        PI * r * r * 10.0 - PI * c * c * len,
                        1e-11,
                    );
                }
            }
        }
    }
}

/// Row PF3417 (shell-review-3 N3): a ball shelled closed with a wall that leaves its cavity a
/// diameter under the zone is the ball whole with one `CavityGone` naming its solid region (as
/// at a wall of its radius), where it was refused `TopologyChanges`. At or above the zone
/// (0.51 to 1 zone of radius, and 2; at exactly half a zone the float of `r - w` decides) the
/// cavity is built, as main builds it (shell-review-1 FIX 1, 12-10 (e): nothing at or above
/// the resolution is removed): two faces, the solid's two shells, Full clean, the volume the
/// closed form `4/3 pi (r^3 - (r - w)^3)`, with either join, at the origin and far off.
#[test]
fn a_ball_s_cavity_under_the_zone_is_gone() {
    for (c, r) in [
        ([0.0; 3], 10.0),
        ([400.0, 3.0, -77.0], 0.37),
        ([1000.0, -700.0, 300.0], 0.37),
    ] {
        let ball = sphere(c, r);
        let zone = ball.resolution().zone().mm();
        let region = ball.regions().find(|g| g.is_solid()).unwrap().id();
        for k in [0.0, 0.3, 0.49] {
            let case = format!("ball r {r} at {c:?}, cavity {k} zone");
            let warning = Warning {
                entity: Entity::Region(region),
                kind: WarningKind::CavityGone,
            };
            for join in [Join::Extend, Join::Round] {
                gone(
                    &format!("{case}, {join:?}"),
                    &ball,
                    &[],
                    r - k * zone,
                    join,
                    &[warning],
                );
            }
        }
        for k in [0.51, 0.75, 0.99, 2.0] {
            let w = r - k * zone;
            let left = r - w;
            let want = 4.0 / 3.0 * PI * (r * r * r - left * left * left);
            for join in [Join::Extend, Join::Round] {
                let case = format!("ball r {r} at {c:?}, cavity {k} zone, {join:?}");
                let done =
                    shell_by(&ball, &[], w, join).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                assert!(
                    done.report.warnings.is_empty(),
                    "{case}: {:?}",
                    done.report.warnings
                );
                sound(&case, &done.body);
                assert_eq!(done.body.faces().count(), 2, "{case}: the cavity's sphere");
                let solid = done.body.regions().find(|g| g.is_solid()).unwrap();
                assert_eq!(solid.shells().count(), 2, "{case}: the cavity's shell");
                assert!(
                    rel(vol(&done.body), want) < 1e-12,
                    "{case}: {} vs {want}",
                    vol(&done.body)
                );
            }
        }
    }
}

/// Row PF3417 (shell-review-3 N3): a rod of radius 1 and height 10 with both end rims rounded
/// 0.2, shelled closed. The wall drops the rounds from the cavity's source (the pin's collapsed
/// face drop), whose cavity is the sharp rod's: a diameter under the zone is gone, the rod whole
/// with one `CavityGone` naming its wall, where it was refused `ClosesBand`; from the zone to two
/// zones the wall is refused naming the room, where it was `TopologyChanges`; past that it
/// builds the sharp rod's cavity.
#[test]
fn a_rounded_rod_s_cavity_under_the_zone_is_gone() {
    let rod = fillet(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 1.0, 10.0),
        &[[1.0, 0.0, 0.0], [1.0, 0.0, 10.0]],
        0.2,
    );
    let zone = rod.resolution().zone().mm();
    let side = first(&rod, |s| matches!(s, Surface::Cylinder(_)));
    for k in [0.3, 0.49] {
        let warning = Warning {
            entity: Entity::Face(side),
            kind: WarningKind::CavityGone,
        };
        gone(
            &format!("cavity {k} zone"),
            &rod,
            &[],
            1.0 - k * zone,
            Join::Extend,
            &[warning],
        );
    }
    for k in [0.51, 0.75, 0.99] {
        refused(
            &format!("cavity {k} zone"),
            &rod,
            &[],
            1.0 - k * zone,
            Join::Extend,
            Some(side),
            1.0 - 2.0 * zone,
        );
    }
    let w = 1.0 - 1.5 * zone;
    let c = 1.5 * zone;
    built(
        "cavity 1.5 zone",
        &rod,
        &[],
        w,
        vol(&rod) - PI * c * c * (10.0 - 2.0 * w),
        1e-11,
    );
}

/// Rows PF3415 and PF3418 (shell-review-3 F1, N4): a disc of radius 1 and height 0.5. Closed,
/// its end walls meet at a wall of 0.25, before the radius: a wall of 2 is refused naming the
/// room 0.25 less two zones and no face (the walls' meeting sets it, as for a convex body of
/// planes), where it named 1 less two zones, which does not build; the room builds, its cavity
/// a disc of radius 0.75 + 2 zones and height 4 zones. Open at the top, its floor meets the
/// opening at 0.5: a wall of 0.6, 0.999985 or 1 less 0.7 zone is refused naming 0.5 less two zones,
/// where it came back unchanged with no warning (the last was
/// `a_disc_whose_end_walls_meet_is_not_refused_as_a_rod_too_thin`, removed: it pinned that and
/// `NoSolid` closed); the room builds. A floor within half a zone of the opening
/// leaves a flat cavity under the zone: gone, the top named `ShellWallsMeet`.
#[test]
fn a_disc_names_the_room_its_end_walls_leave() {
    let disc = cylinder([0.0; 3], [0.0, 0.0, 1.0], 1.0, 0.5);
    let zone = disc.resolution().zone().mm();
    let top = face_at(&disc, [0.0, 0.1, 0.5]);
    let whole = vol(&disc);
    for w in [2.0, 1.0 - 0.7 * zone, 0.3] {
        refused(
            &format!("closed {w}"),
            &disc,
            &[],
            w,
            Join::Extend,
            None,
            0.25 - 2.0 * zone,
        );
    }
    let w = 0.25 - 2.0 * zone;
    built(
        "closed room",
        &disc,
        &[],
        w,
        whole - PI * (1.0 - w) * (1.0 - w) * (0.5 - 2.0 * w),
        1e-11,
    );
    for w in [2.0, 1.0 - 0.7 * zone, 0.999_985, 0.6] {
        refused(
            &format!("open {w}"),
            &disc,
            &[top],
            w,
            Join::Extend,
            None,
            0.5 - 2.0 * zone,
        );
    }
    let w = 0.5 - 2.0 * zone;
    built(
        "open room",
        &disc,
        &[top],
        w,
        whole - PI * (1.0 - w) * (1.0 - w) * (0.5 - w),
        1e-11,
    );
    let warning = Warning {
        entity: Entity::Face(top),
        kind: WarningKind::PickNotHonoured {
            why: NotHonoured::ShellWallsMeet,
        },
    };
    gone(
        "open flat",
        &disc,
        &[top],
        0.5 - 0.4 * zone,
        Join::Extend,
        &[warning],
    );
}
