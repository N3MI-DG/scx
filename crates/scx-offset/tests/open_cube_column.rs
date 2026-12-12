// Written for solidcorex. Apache-2.0.
//! A cube shelled to a cavity column a few zones wide (row PF3361): open at its top and closed,
//! the two agree. A column whose width is under the zone is gone, the body returned with a
//! warning; one at or above it is built, Full clean, its volume the closed form's.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{NotHonoured, Warning, WarningKind};
use scx_brep::{Brep, Entity};
use scx_offset::{Join, offset_faces, shell};

use crate::sc_b11::{block, face_at, mm, rel, vol, with_cx};

fn full_clean(case: &str, b: &Brep) {
    let r = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full).unwrap());
    assert!(
        r.is_clean() && r.class == scx_check::Class::Solid,
        "{case}: {r:?}"
    );
}

/// The wall of a cube 20 that leaves a column `k` zones wide, and the width it leaves as the
/// planes stand (`20 - 2 t`, exact by Sterbenz near `t = 10`). For `k = 1` the wall is the
/// largest whose width is not under the zone (the plain quotient rounds a hair under it).
fn wall(k: f64, zone: f64) -> (f64, f64) {
    let width = |t: f64| (20.0 - t) - t;
    let mut t = (20.0 - k * zone) / 2.0;
    while k >= 1.0 && width(t) < zone {
        t = t.next_down();
    }
    (t, width(t))
}

/// Widths 0.5, 0.99, 1, 1.02, 1.5 and 1.98 zones: under the zone the cavity is gone, open
/// (`ShellWallsMeet` on the top) and closed (`CavityGone` on the solid region) alike; from the
/// zone up both build (Full clean past it; at it the check leaves the edges' length undecided), the open cube with its top ringed round the column's mouth (11 faces),
/// the closed one with a cubic cavity (12 faces). Before PF3361 the open cube refused
/// `TopologyChanges` from one to two zones (the replacement read an edge of the column under the
/// section tolerance as flipped) while the closed cube built.
#[test]
fn an_open_cube_s_cavity_column_builds_where_the_closed_cube_s_does() {
    let cube = block([0.0; 3], [20.0, 20.0, 20.0]);
    let zone = cube.resolution().zone().mm();
    let top = face_at(&cube, [10.0, 10.0, 20.0]);
    let region = cube
        .regions()
        .find(|r| r.is_solid())
        .map(scx_brep::Region::id)
        .unwrap();
    for k in [0.5, 0.99, 1.0, 1.02, 1.5, 1.98] {
        let (t, w) = wall(k, zone);
        let open = with_cx(|cx| shell(&cube, &[top], mm(-t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("open k {k}: {e:?}"));
        let closed = with_cx(|cx| shell(&cube, &[], mm(-t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("closed k {k}: {e:?}"));
        if w < zone {
            assert_eq!(
                open.report.warnings,
                [Warning {
                    entity: Entity::Face(top),
                    kind: WarningKind::PickNotHonoured {
                        why: NotHonoured::ShellWallsMeet
                    },
                }],
                "open k {k}"
            );
            assert_eq!(
                closed.report.warnings,
                [Warning {
                    entity: Entity::Region(region),
                    kind: WarningKind::CavityGone,
                }],
                "closed k {k}"
            );
            assert_eq!(vol(&open.body), 8000.0, "open k {k}");
            assert_eq!(vol(&closed.body), 8000.0, "closed k {k}");
        } else {
            assert!(open.report.warnings.is_empty(), "open k {k}");
            assert!(closed.report.warnings.is_empty(), "closed k {k}");
            assert_eq!(open.body.faces().len(), 11, "open k {k}");
            assert_eq!(closed.body.faces().len(), 12, "closed k {k}");
            let want = 8000.0 - w * w * (20.0 - t);
            assert!(rel(vol(&open.body), want) < 1e-12, "open k {k}");
            if k > 1.0 {
                full_clean(&format!("open k {k}"), &open.body);
                full_clean(&format!("closed k {k}"), &closed.body);
            } else {
                // At the zone itself the column's edges are the zone long to rounding: the
                // check finds nothing, and leaves their length against the zone undecided
                // (`DegenerateEdge`, `Why::Enclosure`), the knife edge of the measure.
                for (case, b) in [("open", &open.body), ("closed", &closed.body)] {
                    let r = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full).unwrap());
                    assert!(
                        r.list.is_empty() && r.class == scx_check::Class::Solid,
                        "{case}: {r:?}"
                    );
                    assert!(
                        r.undecided.iter().all(|u| matches!(
                            u,
                            scx_check::Undecided::DegenerateEdge {
                                why: scx_check::Why::Enclosure,
                                ..
                            }
                        )),
                        "{case}: {r:?}"
                    );
                }
            }
        }
    }
}

/// The replacement under the shell: the cube's four sides offset in to leave a bar 1.02 and
/// 1.5 zones square builds (edges that short have two ends), Full clean, its volume exact.
#[test]
fn four_sides_offset_in_to_a_bar_under_two_zones_wide_build() {
    let cube = block([0.0; 3], [20.0, 20.0, 20.0]);
    let zone = cube.resolution().zone().mm();
    let sides: Vec<_> = [
        [0.0, 10.0, 10.0],
        [20.0, 10.0, 10.0],
        [10.0, 0.0, 10.0],
        [10.0, 20.0, 10.0],
    ]
    .iter()
    .map(|&q| face_at(&cube, q))
    .collect();
    for k in [1.02, 1.5] {
        let (t, w) = wall(k, zone);
        let asks: Vec<_> = sides.iter().map(|&f| (f, mm(-t))).collect();
        let done = with_cx(|cx| offset_faces(&cube, &asks, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("k {k}: {e:?}"));
        assert_eq!(done.body.faces().len(), 6, "k {k}");
        assert!(rel(vol(&done.body), w * w * 20.0) < 1e-9, "k {k}");
        full_clean(&format!("bar k {k}"), &done.body);
    }
}
