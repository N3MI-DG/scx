// Written for solidcorex. Apache-2.0.
//! Row `PF5718` (Brett's case-lab case `sphere_box_fillet`, `cross=corner`): a box standing out
//! of the top of a sphere, united with it, the whole junction loop rounded, where the sphere's
//! seam runs up through one of the box's vertical corner edges.
//!
//! The sphere has radius 10 about the origin, its poles on z and its seam the meridian through
//! +x. The box is `w` by `d`, its bottom 1 below the junction's lowest point and its top 3
//! above the sphere's, turned about z so that its corner `(w/2, d/2)` lies on +x: the seam
//! meets the junction loop exactly at that corner's vertex. There the two rounds of the
//! corner's faces turn (a Turn), mitred across the box's corner edge, and the seam is the
//! sphere's own edge between them (row PF4882's turn seam).
//!
//! On an oblong box the mitre's plane is not the seam's: the two rounds' rails on the sphere
//! meet off the seam, and the seam crosses one round's rail short of the corner. It is
//! re-ended at that crossing and carried across the rail in the sphere's loop. Before, it
//! was re-ended only at the rails' common end, and the round was refused (`blend_trim`) in
//! both modes. The pin refuses it too (`NotSolidBecause(PointersInvalid)`, docs/12).
//!
//! A seam meeting the loop on a face within a round of a corner is crossed by the next
//! round's rail, past the Turn's mitre, and is cut there the same way.
//!
//! Truth: the solid does not depend on where the sphere's seam lies, so the turned box's round
//! has the volume of the same box square to x (seam through the middle of a face), which scx
//! and the pin build alike (4268.3279692979 for 6 x 4, fillet 1; 4239.4612837793 for 4 x 4,
//! fillet 0.5). The counts are the seam-free solid's (box top and four sides, the sphere, four
//! tori: 10 faces) with the sphere's seam from its bottom pole to the loop: on the oblong box
//! the seam's crossing splits one rail (one vertex and one edge more than where the seam meets
//! the rails' common end, as on the square box).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

const R: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The sphere united with the `w` by `d` box, turned by `turn` radians about z.
fn joined(w: f64, d: f64, turn: f64, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let ball = sphere(&Frame::WORLD, mm(R), cx).unwrap().body;
        let hd = fmath::hypot(w, d) / 2.0;
        let bottom = (R * R - hd * hd).sqrt() - 1.0;
        let top = R + 3.0;
        let (s, c) = fmath::sin_cos(turn);
        // the box's own corner (-w/2, -d/2), turned
        let at = Point3::new(
            -0.5 * w * c + 0.5 * d * s,
            -0.5 * w * s - 0.5 * d * c,
            bottom,
        );
        let f = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let b = block(&f, [mm(w), mm(d), mm(top - bottom)], cx)
            .unwrap()
            .body;
        boolean(&ball, &b, BooleanOp::Union, cx).unwrap().body
    })
}

/// The junction loop: the edges between the sphere and a plane.
fn junction(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let mut kinds = e
                .fins()
                .map(|f| matches!(body.face(f.face).unwrap().surface(), Surface::Sphere(_)));
            let (a, b) = (kinds.next(), kinds.next());
            matches!(
                (a, b),
                (Some(true), Some(false)) | (Some(false), Some(true))
            )
        })
        .map(scx_brep::Edge::id)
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

/// The junction rounded with `fillet` under `proofs`: built, Full-clean, and its counts.
fn rounded(w: f64, d: f64, turn: f64, fillet: f64, proofs: Proofs) -> (Brep, [usize; 3]) {
    rounded_in(w, d, turn, fillet, proofs, false)
}

/// [`rounded`], the junction's edges asked in the body's order or, with `reversed`, the
/// other way round.
fn rounded_in(
    w: f64,
    d: f64,
    turn: f64,
    fillet: f64,
    proofs: Proofs,
    reversed: bool,
) -> (Brep, [usize; 3]) {
    let body = joined(w, d, turn, proofs);
    let mut edges = junction(&body);
    if reversed {
        edges.reverse();
    }
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(fillet)),
        section: Section::Circle,
    }];
    let out = with_cx(proofs, |cx| {
        blend_with(&body, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("{w} x {d} turned {turn}, {proofs:?}: {e}"))
            .done
            .body
    });
    let found = with_cx(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{w} x {d} turned {turn}, {proofs:?}: {found:?}"
    );
    let counts = [out.faces().len(), out.edges().len(), out.vertices().len()];
    (out, counts)
}

/// The turn that puts the box's corner `(w/2, d/2)` on +x, the sphere's seam.
fn corner_turn(w: f64, d: f64) -> f64 {
    -fmath::atan2(d, w)
}

/// The turned box's rounded junction and the truth, the volume of the same box square to x
/// (the solid does not depend on where the seam lies; scx and the pin build that one alike),
/// agree within what two builds may differ by: the resolution (1e-5) over the rounds' faces,
/// each side, those faces' area under the loop's length 2 (w + d) <= 20 times a quarter turn
/// of the fillet (pi/2 x 1): 2 x 1e-5 x 32.
fn same_solid(v: f64, truth: f64) {
    let within = 2.0 * 1e-5 * 32.0;
    assert!((v - truth).abs() <= within, "{v} vs {truth}");
}

#[test]
fn a_sphere_seam_through_an_oblong_box_corner_rounds_in_both_modes() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (out, counts) = rounded(6.0, 4.0, corner_turn(6.0, 4.0), 1.0, proofs);
        // the seam-free solid's 10 faces; the seam splits one rail
        assert_eq!(counts, [10, 27, 18], "{proofs:?}");
        same_solid(vol(&out), 4_268.327_969_297_9);
    }
}

#[test]
fn a_sphere_seam_through_a_square_box_corner_meets_the_mitre() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (out, counts) = rounded(4.0, 4.0, corner_turn(4.0, 4.0), 0.5, proofs);
        // on a square box the mitre's plane is the seam's: no rail is split
        assert_eq!(counts, [10, 22, 13], "{proofs:?}");
        same_solid(vol(&out), 4_239.461_283_779_3);
    }
}

/// The seam meets the 8-long face 0.4 from its corner, inside the round of 0.5: neither rail
/// of the plain join there reaches it (the short link's ends at the Turn's mitre), and the
/// round on the 2-wide face, past the mitre, crosses it. That rail is cut there and the seam
/// carried across it. Before, `blend_trim` in both modes; the pin refuses it (`NoRoom`) and
/// builds the box square to x at 4242.1762111694. The joint's section, the seam's crossing
/// and the Turn's mitre are three vertices on the sphere: 11 faces (the joint splits one
/// round in two), 30 edges, 20 vertices, as where the seam crosses the face 0.2 from its
/// corner on the 6 x 4 box.
#[test]
fn a_sphere_seam_beside_a_box_corner_crosses_the_next_round() {
    let (w, d) = (2.0, 8.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (out, counts) = rounded(w, d, -fmath::atan2(0.9 * d, w), 0.5, proofs);
        assert_eq!(counts, [11, 30, 20], "{proofs:?}");
        same_solid(vol(&out), 4_242.176_211_169_4);
    }
}

/// The 2 x 8 box turned so the seam meets one of its 8-long faces `a` of the way from the face's
/// middle to its corner (`sign` picks which corner): the seam meets the junction loop there,
/// a plain join. The corner of the box extended to the ball's centre stands (1.5, 4.5) from the
/// face's middle, so the Turn's mitre lies on the seam at `a = 0.75`.
fn on_face(a: f64, sign: f64) -> f64 {
    sign * fmath::atan2(a * 8.0, 2.0)
}

/// At `a = 0.75` the seam runs through the rails' common end at the mitre, on neither round's
/// run (t2 review 1218zzDZ found it refused, `Trim`, in either pick order). That end's vertex
/// is the seam's new end: the seam-free solid's 10 faces and the joint's split of one round,
/// 29 edges and 19 vertices (one vertex and edge fewer than where the seam crosses a rail, as
/// at `a = 0.9`). A millionth either side the seam passes the mitre within the zone (1e-5),
/// one place with it, and ends there the same way. The pin refuses all of them (`NoRoom`).
#[test]
fn a_sphere_seam_through_a_box_corner_s_mitre_ends_at_it() {
    for sign in [1.0, -1.0] {
        for reversed in [false, true] {
            for (a, proofs) in [
                (0.75, Proofs::Prove),
                (0.75, Proofs::Sample),
                (0.749_999, Proofs::Prove),
                (0.750_001, Proofs::Prove),
            ] {
                let (out, counts) = rounded_in(2.0, 8.0, on_face(a, sign), 0.5, proofs, reversed);
                let at = format!("a {a}, sign {sign}, reversed {reversed}, {proofs:?}");
                assert_eq!(counts, [11, 29, 19], "{at}");
                same_solid(vol(&out), 4_242.176_211_169_4);
            }
        }
    }
}

/// Either side of the mitre, beyond the reach, the seam crosses one of the two rails at the
/// Turn: the join's own short rail (`a = 0.6`, `0.7499`), or the next round's past the mitre
/// (`a = 0.7501`, `0.91`), in either pick order. The next round's search for the seam accounts
/// for every place where its rail comes within reach of the seam (a crossing, or the rail's
/// offset across the seam keeping one sign there), so the Prove build owes no rail end (row
/// PF853's `RailEnd`) for it.
#[test]
fn a_sphere_seam_beside_a_box_corner_s_mitre_crosses_one_rail_in_either_order() {
    for sign in [1.0, -1.0] {
        for a in [0.6, 0.749_9, 0.750_1, 0.91] {
            for reversed in [false, true] {
                let proofs = Proofs::Prove;
                let (out, counts) = rounded_in(2.0, 8.0, on_face(a, sign), 0.5, proofs, reversed);
                let at = format!("a {a}, sign {sign}, reversed {reversed}");
                assert_eq!(counts, [11, 30, 20], "{at}");
                same_solid(vol(&out), 4_242.176_211_169_4);
                let owed = scx_brep::op::sampled_warnings(&out);
                assert!(
                    owed.iter().all(|x| !matches!(
                        x.kind,
                        WarningKind::Sampled {
                            owed: Owed::RailEnd
                        }
                    )),
                    "{at}: {owed:?}"
                );
            }
        }
    }
}

/// Whether the Prove build owes a rail end (row PF853's `RailEnd`).
fn owes_rail_end(out: &Brep) -> bool {
    scx_brep::op::sampled_warnings(out).iter().any(|x| {
        matches!(
            x.kind,
            WarningKind::Sampled {
                owed: Owed::RailEnd
            }
        )
    })
}

/// t2 review 1218zzEP: a 0.5 x 12 box, round 0.04, the seam within the zone of the Turn's
/// mitre (9.0e-6 off its rail end) but crossing the join's own short rail at a slant 2.3e-4
/// from it. The seam ends at the mitre's vertex (11/29/19), and the join's scan passes over
/// that rail (the seam met within reach of its end), so the Turn's search of it is all that
/// reads it there: a search that proves nothing about it leaves the mitre owing its rail end.
/// The 2 x 8 box's round of 0.5 with the seam 5e-6 short of the mitre reads its one place
/// there proved: no rail end owed.
#[test]
fn a_seam_passed_over_at_the_mitre_is_read_by_the_turn() {
    let (w, d, a) = (0.5, 12.0, 0.867_789_020_852_308_5);
    let (out, counts) = rounded_in(w, d, -fmath::atan2(d * a, w), 0.04, Proofs::Prove, true);
    assert_eq!(counts, [11, 29, 19]);
    // the same solid wherever the seam lies (t2's build, matched by the seam-free placement
    // to the tolerance of [`same_solid`])
    same_solid(vol(&out), 4_210.630_201_480_22);
    assert!(owes_rail_end(&out), "the passed-over search is unproved");
    let (out, counts) = rounded_in(2.0, 8.0, on_face(0.749_995, 1.0), 0.5, Proofs::Prove, true);
    assert_eq!(counts, [11, 29, 19]);
    same_solid(vol(&out), 4_242.176_211_169_4);
    assert!(!owes_rail_end(&out), "one proved place at the mitre");
}

/// t2 review 1218zzEY (row PF5806): a 0.5 x 14 box, round 0.1, the seam 9.0e-6 off the
/// Turn's mitre at its rail end, which the seam ends at, recorded so (the owed rail end). The
/// mitre's edge between the two rounds ends at that vertex. Its band was read at the vertex's
/// record on both sides, `2 x 9e-6 + 9e-6` past the allowance (1e-5), so none was laid, and
/// the rounds were asked whole where the mitre closes onto the sphere: refused, unresolved
/// (`SsiRefused`), in either pick order. The vertex's record bounds where the seam ends, not
/// how far the rounds' trims lie from the mitre's edge (measured at 4.6e-6 and 5.4e-6, as at
/// the box's other corner, which has no record): the band is laid on those, and the pair is
/// decided. The record is kept.
#[test]
fn a_mitre_ending_where_a_seam_was_carried_is_decided() {
    let (w, d, a) = (0.5, 14.0, 0.724_470_957_035_081_2);
    for reversed in [false, true] {
        let (out, counts) = rounded_in(w, d, fmath::atan2(d * a, w), 0.1, Proofs::Prove, reversed);
        assert_eq!(counts, [11, 29, 19], "reversed {reversed}");
        // the same box square to x (turn 0, the seam across a 14-long face's middle) builds
        // this volume in both modes, 11/29/19
        same_solid(vol(&out), 4_216.095_492_983_03);
        assert!(
            owes_rail_end(&out),
            "reversed {reversed}: the record is kept"
        );
    }
}
