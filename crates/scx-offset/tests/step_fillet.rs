// Written for solidcorex. Apache-2.0.
//! A round on a step's tread carried through the tread's offset onto the top (row PF3484).
//!
//! A step's tread raised to within the zone of its top lands there: the tread and the top are
//! one face (`passes::landing`). A round on the tread's edge is taken off for the move and
//! made again on its supports' new edge (`blends::follow`); the tread's place is the top's
//! now, so the round follows it there. Where the tread's edge has become one with the top's
//! own sharp edge (its back or front edge), the round goes back on the stretch it was asked on
//! alone, ending against the top's sharp half with a flat end wall (row PF3859), never over
//! the part nobody picked.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use core::f64::consts::FRAC_PI_4;

use scx_brep::Brep;
use scx_brep::op::{Removal, WarningKind};
use scx_offset::{Join, offset_faces};

use crate::sc_b11::{edge_at, extrude_xy, face_at, fillet, mm, polygon, sound, vol, with_cx};

/// An L-section bar 10 deep: a floor 20 wide at `y = 10`, its left half raised by a riser 3
/// zones tall; the top's height.
fn step(zone: f64) -> (Brep, f64) {
    let top = 10.0 + 3.0 * zone;
    let b = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, top],
            [0.0, top],
        ]),
        0.0,
        10.0,
    );
    (b, top)
}

/// The tread's end edge (on `x = 20`, 10 long) rounded, radius 0.5 and 2, then the tread
/// raised by `3 - k` zones. Under the zone (`|k| < 1`) it lands on the top: the round is made
/// again on the top's end edge, 7 faces, Full clean, the volume the box's less the round's;
/// the step left is gone with its warning (none landed exactly). From the zone up the step
/// stands and the round with it, 9 faces. Main refused every landing `Blend { NoEdge }`.
#[test]
fn a_round_on_the_treads_end_edge_lands_with_the_tread() {
    let zone = scx_brep::Document::default().resolution().zone().mm();
    let (b, top) = step(zone);
    for r in [0.5, 2.0] {
        let rounded = fillet(&b, &[[20.0, 10.0, 5.0]], r);
        let tread = face_at(&rounded, [15.0, 10.0, 5.0]);
        let cut = 10.0 * r * r * (1.0 - FRAC_PI_4);
        for k in [1.5, 1.02, 0.5, 0.2, 0.0, -0.5, -1.5] {
            let case = format!("r {r} k {k}");
            let d = (3.0 - k) * zone;
            let made = with_cx(|cx| offset_faces(&rounded, &[(tread, mm(d))], Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &made.body);
            let v = vol(&made.body);
            let landed = k.abs() < 1.0;
            let truth = if landed {
                10.0 * 20.0 * top - cut
            } else {
                10.0 * (20.0 * (10.0 + d) + 10.0 * (top - 10.0 - d)) - cut
            };
            assert!((v - truth).abs() <= 1e-9 * truth, "{case}: {v} {truth}");
            let faces = made.body.faces().len();
            assert_eq!(faces, if landed { 7 } else { 9 }, "{case}");
            let removed = made
                .report
                .warnings
                .iter()
                .filter(|w| {
                    w.kind
                        == WarningKind::FeatureRemoved {
                            how: Removal::Collapsed,
                        }
                })
                .count();
            let warns = usize::from(landed && k != 0.0);
            assert_eq!(removed, warns, "{case}: {:?}", made.report.warnings);
            assert_eq!(made.body.removed().len(), warns, "{case}");
        }
    }
}

/// The tread's back or front edge (on `z = 10` or `z = 0`, `x` 10 to 20) rounded, radius 0.5
/// and 2, then the tread raised by `3 - k` zones (row PF3859, Brett's ruling (a)). Landed, that
/// edge is one with the top's own sharp edge there, 20 long: the round goes back on its own
/// stretch alone (`x` 10 to 20) and ends against the top's sharp half with a flat end wall, as
/// it ended against the riser: the shape it had, moved by no more than the landing. The
/// volume is the landed bar's less a round 10 long (one 20 long, over the top's half nobody
/// picked, would take as much again), and within the tread's area times the distance landed
/// (the move and the step left) of the rounded step's; Full clean; the top's half of that
/// edge stays one sharp edge. Standing (`k = 1.5`), the round is carried as it was, 9 faces.
/// Main refused every landing `Blend { NoEdge }`.
#[test]
fn a_round_on_the_treads_back_edge_keeps_its_own_stretch() {
    let zone = scx_brep::Document::default().resolution().zone().mm();
    let (b, top) = step(zone);
    for z in [10.0, 0.0] {
        for r in [0.5, 2.0] {
            let rounded = fillet(&b, &[[15.0, 10.0, z]], r);
            let before = vol(&rounded);
            let tread = face_at(&rounded, [15.0, 10.0, 5.0]);
            let cut = 10.0 * r * r * (1.0 - FRAC_PI_4);
            for k in [1.5, 0.5, 0.2, 0.0, -0.5] {
                let case = format!("z {z} r {r} k {k}");
                let d = (3.0 - k) * zone;
                let made =
                    with_cx(|cx| offset_faces(&rounded, &[(tread, mm(d))], Join::Extend, cx))
                        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &made.body);
                let v = vol(&made.body);
                if k.abs() >= 1.0 {
                    assert_eq!(made.body.faces().len(), 9, "{case}");
                    continue;
                }
                let truth = 10.0 * 20.0 * top - cut;
                assert!((v - truth).abs() <= 1e-9 * truth, "{case}: {v} {truth}");
                // the shape it had, moved by the landing alone: the tread's move and the step
                // left, over the tread's area
                let landed = 100.0 * (d + k.abs() * zone);
                assert!(
                    (v - before).abs() <= landed * (1.0 + 1e-9),
                    "{case}: {v} {before}"
                );
                // the top's half of the edge is still one sharp edge, on the line
                let sharp = edge_at(&made.body, [5.0, top, z]);
                let e = made.body.edge(sharp).unwrap();
                let xs: Vec<f64> = e
                    .ends()
                    .iter()
                    .map(|&v| made.body.vertex(v).unwrap().point().x)
                    .collect();
                assert!(
                    xs.iter().all(|x| (-1e-9..=10.0 + 1e-9).contains(x)),
                    "{case}: {xs:?}"
                );
            }
        }
    }
}
