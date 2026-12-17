// Written for solidcorex. Apache-2.0.
//! Several faces rebuilt at once ([`edit_faces`], PF4576): the pin's `solidcore-ops`
//! `tests/face_cvs.rs` multi-face cases, on panels built here from plain values. Each result is
//! held to the check, its shared rows to bit-for-bit equality, its held rows and edges to the
//! input's own numbers, and each refusal by name.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_local::{
    EdgeKind, EditLimits, EditReport, FaceRebuild, LocalCause, LocalError, LocalRefusal,
    NetRefusal, NetUnsupported, edit_faces, tied_points,
};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::rebuild::{knots_onto, row_of, uniform_on};
use scx_nurbs_surface::{Boundary, Net, NurbsSurface, ParamAxis};
use scx_stitch::{Want, stitch};
use scx_surface::Surface;

use crate::common::with_cx;

fn clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, Class::Sheet);
}

fn sheet(s: NurbsSurface<3>) -> Brep {
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn joined(sheets: &[&Brep]) -> Brep {
    with_cx(|cx| stitch(sheets, Want::Sheets, cx).unwrap())
        .done
        .body
}

fn nurbs_of(b: &Brep, face: FaceId) -> NurbsSurface<3> {
    let Surface::Nurbs(s) = b.face(face).unwrap().surface() else {
        panic!("not a NURBS face");
    };
    (**s).clone()
}

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// The edges of `b` two faces use.
fn shared(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| e.uses().len() == 2)
        .map(scx_brep::Edge::id)
        .collect()
}

fn kinds(report: &EditReport) -> Vec<(EdgeId, EdgeKind)> {
    report.edges.iter().map(|e| (e.edge, e.kind)).collect()
}

/// A rebuild of face `face` of `b` into its own space: its degrees and spans.
fn own(b: &Brep, face: FaceId) -> FaceRebuild {
    let s = nurbs_of(b, face);
    let d = [s.degree(ParamAxis::U), s.degree(ParamAxis::V)];
    let n = [s.points().nrows(), s.points().ncols()];
    FaceRebuild {
        face,
        degree: d,
        spans: [n[0] - d[0], n[1] - d[1]],
    }
}

fn bezier(d: usize) -> KnotVector {
    let mut k = vec![0.0; d + 1];
    k.extend(vec![1.0; d + 1]);
    KnotVector::new(d, k).unwrap()
}

/// A cubic along x at `y`, its four control points at heights `z` (the pin's `cubic`).
fn cubic(y: f64, z: [f64; 4]) -> Vec<[f64; 3]> {
    (0..4).map(|i| [i as f64, y, z[i]]).collect()
}

/// The seam's cubic, at `y = 1`.
fn seam_cubic() -> Vec<[f64; 3]> {
    cubic(1.0, [0.0, 0.5, -0.5, 0.0])
}

/// A panel quadratic across its three sections (rows by u along y), each a cubic along x (v).
fn panel(sections: [Vec<[f64; 3]>; 3]) -> Brep {
    let pts: Vec<[f64; 3]> = sections.into_iter().flatten().collect();
    sheet(NurbsSurface::new(bezier(2), bezier(3), Net::new(3, 4, pts).unwrap(), None).unwrap())
}

/// Two panels (the pin's `sewn_panels`): `y` 0 to 1 and 1 to 2, sewn along the seam's cubic
/// at `y = 1`; with the faces, the first (`y <= 1`) first, and the seam edge.
fn sewn_panels() -> (Brep, [FaceId; 2], EdgeId) {
    let a = panel([
        cubic(0.0, [0.0; 4]),
        cubic(0.5, [0.2, 0.0, 0.0, 0.2]),
        seam_cubic(),
    ]);
    let b = panel([
        seam_cubic(),
        cubic(1.5, [0.0, 0.3, 0.3, 0.0]),
        cubic(2.0, [0.0; 4]),
    ]);
    let body = joined(&[&a, &b]);
    let fs = faces(&body);
    assert_eq!(fs.len(), 2);
    let y = |f| nurbs_of(&body, f).points().get(0, 0).unwrap()[1];
    let pair = if y(fs[0]) < y(fs[1]) {
        [fs[0], fs[1]]
    } else {
        [fs[1], fs[0]]
    };
    let [seam] = shared(&body)[..] else {
        panic!("one shared edge")
    };
    (body, pair, seam)
}

/// The pin's `sewn_panels_rebuilt_together_share_their_seam`: two sewn panels rebuilt
/// together into their own spaces share their seam: it is inner, its two rows one curve's
/// (tied), each panel within rounding of itself, and the open edges free.
#[test]
fn sewn_panels_rebuilt_together_share_their_seam() {
    let (body, [fa, fb], seam) = sewn_panels();
    let limits = EditLimits { tolerance: 1e-9 };
    let done =
        with_cx(|cx| edit_faces(&body, &[own(&body, fa), own(&body, fb)], &limits, cx)).unwrap();
    let kinds = kinds(&done.report);
    assert!(kinds.contains(&(seam, EdgeKind::Inner)), "{kinds:?}");
    assert_eq!(
        kinds.iter().filter(|k| k.1 == EdgeKind::Free).count(),
        6,
        "{kinds:?}"
    );
    assert!(done.report.faces.iter().all(|f| f.bound <= 1e-9));
    let after = &done.done.body;
    // the two rows along the seam are the same numbers
    let (sa, sb) = (nurbs_of(after, fa), nurbs_of(after, fb));
    assert_eq!(
        row_of(sa.points(), Boundary::UMax),
        row_of(sb.points(), Boundary::UMin)
    );
    let tied = tied_points(after).unwrap();
    assert!(
        tied.iter().any(|t| t.edge == seam && t.ties.is_ok()),
        "{tied:?}"
    );
    clean(after);
}

/// The pin's `a_panel_rebuilt_alone_holds_its_seam_or_names_it`: one sewn panel rebuilt alone
/// to a target that refines its seam's cubic (two spans) holds the seam exactly: the edge's
/// curve and the neighbour's surface are the input's own. A quadratic along the seam cannot
/// hold the cubic and the panel beside is no plane, so it is refused naming that panel; both
/// panels asked with other span counts along the seam are refused naming the seam and both.
#[test]
fn a_panel_rebuilt_alone_holds_its_seam_or_names_it() {
    let (body, [fa, fb], seam) = sewn_panels();
    let limits = EditLimits { tolerance: 1.0 };
    let refining = FaceRebuild {
        face: fa,
        degree: [2, 3],
        spans: [2, 2],
    };
    let done = with_cx(|cx| edit_faces(&body, &[refining], &limits, cx)).unwrap();
    let held = done.report.edges.iter().find(|e| e.edge == seam).unwrap();
    assert_eq!((held.kind, held.moved_at_most), (EdgeKind::Held, 0.0));
    let after = &done.done.body;
    assert_eq!(
        after.edge(seam).unwrap().shape(),
        body.edge(seam).unwrap().shape()
    );
    assert_eq!(nurbs_of(after, fb), nurbs_of(&body, fb));
    clean(after);
    // a quadratic along the seam (v) cannot hold the cubic
    let quadratic = FaceRebuild {
        degree: [2, 2],
        ..refining
    };
    let refused = with_cx(|cx| edit_faces(&body, &[quadratic], &limits, cx)).unwrap_err();
    assert!(
        matches!(
            refused,
            LocalError::Unsupported(LocalCause::Net(NetUnsupported::Neighbour { face })) if face == fb
        ),
        "{refused:?}"
    );
    // both panels, other span counts along the seam
    let wider = FaceRebuild {
        face: fb,
        degree: [2, 3],
        spans: [2, 3],
    };
    let refused = with_cx(|cx| edit_faces(&body, &[refining, wider], &limits, cx)).unwrap_err();
    let mut want = [fa, fb];
    want.sort_unstable();
    assert!(
        matches!(
            refused,
            LocalError::Refused(LocalRefusal::Net(NetRefusal::SpansDiffer { edge, faces }))
                if edge == seam && faces == want
        ),
        "{refused:?}"
    );
}

/// A cubic's control points along x from `a` to `b`, as many as `knots` take, lifted by
/// `bow` most at the middle (the pin's `bowed_on`).
fn bowed_on(a: [f64; 3], b: [f64; 3], bow: f64, knots: &[f64]) -> Vec<[f64; 3]> {
    let n = knots.len() - 4;
    (0..n)
        .map(|i| {
            let t = i as f64 / (n - 1) as f64;
            let lift = 1.0 - (2.0 * t - 1.0).abs();
            [
                a[0] + (b[0] - a[0]) * t,
                a[1] + (b[1] - a[1]) * t,
                a[2] + (b[2] - a[2]) * t + bow * lift,
            ]
        })
        .collect()
}

/// Panels in a strip across y (the pin's `knot_strip`): panel `k` from `y = k` to `y = k + 1`,
/// straight across (u, degree 1) between two bowed cubics along x (v) on the knots
/// `knots[k]`, stitched. With the body and its panels' faces in order of y.
fn knot_strip(knots: &[&[f64]]) -> (Brep, Vec<FaceId>) {
    let line = |y: usize, k: &[f64]| {
        let z = [[0.5, 0.0], [0.0, 0.0], [0.0, 1.0], [0.0, 0.0], [0.5, 0.0]][y];
        let y = y as f64;
        bowed_on([0.0, y, z[0]], [4.0, y, z[1]], 0.3, k)
    };
    let panels: Vec<Brep> = knots
        .iter()
        .enumerate()
        .map(|(k, kn)| {
            let mut pts = line(k, kn);
            pts.extend(line(k + 1, kn));
            let cols = kn.len() - 4;
            sheet(
                NurbsSurface::new(
                    bezier(1),
                    KnotVector::new(3, kn.to_vec()).unwrap(),
                    Net::new(2, cols, pts).unwrap(),
                    None,
                )
                .unwrap(),
            )
        })
        .collect();
    let body = joined(&panels.iter().collect::<Vec<_>>());
    let mut fs = faces(&body);
    assert_eq!(fs.len(), knots.len());
    let y = |f| nurbs_of(&body, f).points().get(0, 0).unwrap()[1];
    fs.sort_by(|&a, &b| y(a).total_cmp(&y(b)));
    for (k, &f) in fs.iter().enumerate() {
        assert_eq!(nurbs_of(&body, f).knots(ParamAxis::V), knots[k]);
    }
    (body, fs)
}

/// Two cubic knot vectors along x: on `[0, 1]` with its middle knot at a half, and the same
/// with that knot `ulps` units in the last place up, on a domain starting at `from` (the pin's
/// `two_knot_vectors`).
fn two_knot_vectors(from: f64, ulps: usize) -> ([f64; 9], [f64; 9]) {
    let first = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let middle = (0..ulps).fold(from + 0.5, |k, _| f64::next_up(k));
    let to = from + 1.0;
    (first, [from, from, from, from, middle, to, to, to, to])
}

/// The pin's `held_knots_that_differ_are_refused_naming_the_faces`: two rebuilt faces sharing
/// an edge, each holding its curved outer row on a face not picked, whose held knots along the
/// shared edge differ, cannot share one knot vector without moving one held boundary: refused
/// naming the two faces. One unit in the last place apart on `[0, 1]`, or eight on a domain at
/// `1e7` (within the rounding a held row allows for placing a knot there).
#[test]
fn held_knots_that_differ_are_refused_naming_the_faces() {
    held_knots_refused(0.0, 1);
}

/// The far half of [`held_knots_that_differ_are_refused_naming_the_faces`]: eight ulps on a
/// domain at `1e7`.
#[test]
#[ignore = "scx stitch fits a cubic pcurve, not the iso line, on an edge between faces on different domains, so the face reads as trimmed; reported to main for a PF row"]
fn held_knots_that_differ_far_off_are_refused_naming_the_faces() {
    held_knots_refused(1e7, 8);
}

fn held_knots_refused(from: f64, ulps: usize) {
    {
        let (first, second) = two_knot_vectors(from, ulps);
        let (body, fs) = knot_strip(&[&first, &first, &second, &second]);
        let (a, b) = (fs[1], fs[2]);
        let limits = EditLimits { tolerance: 1e-3 };
        let refused = with_cx(|cx| edit_faces(&body, &[own(&body, a), own(&body, b)], &limits, cx))
            .unwrap_err();
        let mut want = [a, b];
        want.sort_unstable();
        match refused {
            LocalError::Refused(LocalRefusal::Net(NetRefusal::SpansDiffer {
                mut faces, ..
            })) => {
                faces.sort_unstable();
                assert_eq!(faces, want, "{from} {ulps}");
            }
            other => panic!("{from} {ulps}: {other:?}"),
        }
    }
}

/// The pin's `a_held_boundary_is_kept_bit_for_bit_and_gives_its_knots`: with one held boundary
/// on the shared edge's knots and the other face refitted, the refitted face takes the held
/// face's knots (an ulp from its own) and the edit is made. The held boundary comes out bit for
/// bit: its face's knots, its row's points and its edge's curve, so the reported movement of 0
/// is exact; the two faces' shared rows are the same numbers, and every edge ties.
#[test]
fn a_held_boundary_is_kept_bit_for_bit_and_gives_its_knots() {
    let (first, second) = two_knot_vectors(0.0, 1);
    let (body, fs) = knot_strip(&[&first, &first, &second]);
    let (a, b) = (fs[1], fs[2]);
    let limits = EditLimits { tolerance: 1e-6 };
    let done =
        with_cx(|cx| edit_faces(&body, &[own(&body, a), own(&body, b)], &limits, cx)).unwrap();
    let held: Vec<_> = done
        .report
        .edges
        .iter()
        .filter(|e| e.kind == EdgeKind::Held)
        .collect();
    let [held] = held[..] else {
        panic!("one held edge: {:?}", done.report)
    };
    assert_eq!(held.moved_at_most, 0.0);
    let after = &done.done.body;
    assert_eq!(
        after.edge(held.edge).unwrap().shape(),
        body.edge(held.edge).unwrap().shape()
    );
    let (was, na, nb) = (nurbs_of(&body, a), nurbs_of(after, a), nurbs_of(after, b));
    assert_eq!(na.knots(ParamAxis::V), was.knots(ParamAxis::V));
    assert_eq!(na.knots(ParamAxis::U), was.knots(ParamAxis::U));
    // the held row: `a`'s first across the strip (at y = 1)
    assert_eq!(row_of(was.points(), Boundary::UMin)[0][1], 1.0);
    assert_eq!(
        row_of(na.points(), Boundary::UMin),
        row_of(was.points(), Boundary::UMin)
    );
    // `b` takes `a`'s knots along the shared edge, and the rows there are one
    assert_eq!(nb.knots(ParamAxis::V), na.knots(ParamAxis::V));
    assert_eq!(
        row_of(na.points(), Boundary::UMax),
        row_of(nb.points(), Boundary::UMin)
    );
    let tied = tied_points(after).unwrap();
    assert_eq!(tied.len(), 2, "{tied:?}");
    assert!(tied.iter().all(|t| t.ties.is_ok()), "{tied:?}");
    clean(after);
}

/// The pin's `knots_carried_an_ulp_off_are_the_knots_counted_and_kept`: two panels on `[0, 3]`
/// and `[0, 1]` along the shared edge, five cubic spans each, rebuilt into their own spaces:
/// the knots go from the face of least id onto the other's domain (`knots_onto`), off its own
/// uniform knots by an ulp at 0.2, 0.4 and 0.6 one way round. The edit is made either way round,
/// each face on exactly the knots planned for it, the shared rows tied.
#[test]
#[ignore = "scx stitch fits a cubic pcurve, not the iso line, on an edge between faces on different domains, so the face reads as trimmed; reported to main for a PF row"]
fn knots_carried_an_ulp_off_are_the_knots_counted_and_kept() {
    let mut off = false;
    for domains in [[[0.0, 3.0], [0.0, 1.0]], [[0.0, 1.0], [0.0, 3.0]]] {
        let own_knots: Vec<Vec<f64>> = domains
            .iter()
            .map(|&d| uniform_on(8, 3, d).unwrap())
            .collect();
        let (body, fs) = knot_strip(&[&own_knots[0], &own_knots[1]]);
        let lead = usize::from(fs[1] < fs[0]);
        let carried = knots_onto(&own_knots[lead], &own_knots[1 - lead], false).unwrap();
        let mut planned = [own_knots[0].clone(), own_knots[1].clone()];
        planned[1 - lead] = carried;
        off |= (0..2).any(|k| planned[k] != own_knots[k]);
        let rebuild = |face| FaceRebuild {
            face,
            degree: [3, 3],
            spans: [5, 5],
        };
        let limits = EditLimits { tolerance: 1e-6 };
        let done = with_cx(|cx| edit_faces(&body, &[rebuild(fs[0]), rebuild(fs[1])], &limits, cx))
            .unwrap();
        for k in 0..2 {
            let n = nurbs_of(&done.done.body, fs[k]);
            assert_eq!(
                n.knots(ParamAxis::V),
                planned[k].as_slice(),
                "{domains:?} {k}"
            );
        }
        let tied = tied_points(&done.done.body).unwrap();
        assert!(tied.iter().all(|t| t.ties.is_ok()), "{tied:?}");
    }
    assert!(off, "a knot carried an ulp off its face's own");
}

/// Arguments are refused before anything is read: no faces, a face twice, and more samples
/// than one face takes (the pin's `a_rebuild_s_arguments_are_refused_before_it_runs`, its
/// multi-face half).
#[test]
fn a_multi_face_rebuild_s_arguments_are_refused_before_it_runs() {
    let (body, [fa, _], _) = sewn_panels();
    let limits = EditLimits { tolerance: 1.0 };
    let refused =
        |edits: &[FaceRebuild]| with_cx(|cx| edit_faces(&body, edits, &limits, cx)).unwrap_err();
    for edits in [&[][..], &[own(&body, fa), own(&body, fa)][..]] {
        assert!(
            matches!(
                refused(edits),
                LocalError::Refused(LocalRefusal::Net(NetRefusal::Rebuild))
            ),
            "{edits:?}"
        );
    }
    let dense = FaceRebuild {
        face: fa,
        degree: [3, 3],
        spans: [300, 300],
    };
    // 303 points each way, 1213 samples each way: 1213 squared
    assert!(matches!(
        refused(&[dense]),
        LocalError::Refused(LocalRefusal::Net(NetRefusal::TooManySamples {
            samples: 1_471_369,
            max: 1_048_576
        }))
    ));
}

/// A panel with a corner at the origin (the pin's `corner_panel`), quadratic each way: three
/// rows across, row `t` the quadratic from `across * t` to `along + across * t` bowed at its
/// middle by `bow * t`, so a spline, not a plane; its corner point at the origin moved by
/// `nudge`.
fn corner_panel(along: [f64; 3], across: [f64; 3], bow: [f64; 3], nudge: [f64; 3]) -> Brep {
    let mut pts = Vec::new();
    for t in [0.0, 0.5, 1.0] {
        let from: [f64; 3] = across.map(|x| x * t);
        let to: [f64; 3] = [0, 1, 2].map(|i| along[i] + from[i]);
        let mid: [f64; 3] = [0, 1, 2].map(|i| 0.5 * (from[i] + to[i]) + bow[i] * t);
        pts.extend([from, mid, to]);
    }
    for k in 0..3 {
        pts[0][k] += nudge[k];
    }
    sheet(NurbsSurface::new(bezier(2), bezier(2), Net::new(3, 3, pts).unwrap(), None).unwrap())
}

/// The net points of face `f` of `b` within a micrometre of the origin.
fn corner_points(b: &Brep, f: FaceId) -> Vec<[f64; 3]> {
    let s = nurbs_of(b, f);
    let n = s.points();
    (0..n.nrows())
        .flat_map(|i| (0..n.ncols()).map(move |j| (i, j)))
        .filter_map(|(i, j)| n.get(i, j).copied())
        .filter(|p| p.iter().all(|x| x.abs() < 1e-6))
        .collect()
}

/// The pin's `corner_agreed`: the panels stitched in the order `order` (which sets the body's
/// face and edge ids), the first two's corner points at the origin a nanometre or two off it
/// (within the stitch's tolerance, so the input is shut), all rebuilt together into their own
/// spaces: every edge between them is inner, every refit's corner point there is one point
/// bit for bit, and each inner edge ties.
fn corner_agreed(panels: &[([f64; 3], [f64; 3], [f64; 3])], order: &[usize]) {
    let nudges = [[1e-9, 0.0, 0.0], [0.0, 0.0, -2e-9]];
    let sheets: Vec<Brep> = panels
        .iter()
        .enumerate()
        .map(|(k, &(along, across, bow))| {
            corner_panel(
                along,
                across,
                bow,
                nudges.get(k).copied().unwrap_or([0.0; 3]),
            )
        })
        .collect();
    let given: Vec<&Brep> = order.iter().map(|&k| &sheets[k]).collect();
    let body = joined(&given);
    let fs = faces(&body);
    assert_eq!(fs.len(), panels.len());
    let before: Vec<_> = fs.iter().map(|&f| corner_points(&body, f)).collect();
    assert!(before.iter().all(|c| c.len() == 1), "{order:?}: {before:?}");
    let distinct = before.iter().filter(|c| c[0] != [0.0; 3]).count();
    assert_eq!(distinct, 2, "the corners differ to begin with: {before:?}");
    let all: Vec<FaceRebuild> = fs.iter().map(|&f| own(&body, f)).collect();
    let limits = EditLimits { tolerance: 1e-6 };
    let done = with_cx(|cx| edit_faces(&body, &all, &limits, cx)).unwrap();
    let inner: Vec<EdgeId> = kinds(&done.report)
        .iter()
        .filter(|(_, kind)| *kind == EdgeKind::Inner)
        .map(|&(e, _)| e)
        .collect();
    assert_eq!(inner.len(), panels.len(), "{:?}", done.report);
    let after = &done.done.body;
    let at: Vec<_> = fs.iter().map(|&f| corner_points(after, f)).collect();
    assert!(
        at.iter().all(|c| c.len() == 1 && c[0] == at[0][0]),
        "{order:?}, one corner: {at:?}"
    );
    let tied = tied_points(after).unwrap();
    for e in &inner {
        assert!(
            tied.iter().any(|t| t.edge == *e && t.ties.is_ok()),
            "{order:?}, {e:?}: {tied:?}"
        );
    }
    clean(after);
}

/// Every order of `0..n`.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut all = Vec::new();
    for shorter in orders(n - 1) {
        for at in 0..n {
            let mut o = shorter.clone();
            o.insert(at, n - 1);
            all.push(o);
        }
    }
    all
}

/// The pin's `three_faces_rebuilt_at_one_corner_agree_on_it`: three panels at a box's corner,
/// on `z = 0`, `y = 0` and `x = 0`, rebuilt together: the rows copied across their shared
/// edges end at one agreed corner, whichever order the panels have their ids in.
#[test]
fn three_faces_rebuilt_at_one_corner_agree_on_it() {
    let panels = [
        ([3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 0.5]),
        ([3.0, 0.0, 0.0], [0.0, 0.0, 3.0], [0.0, 0.5, 0.0]),
        ([0.0, 3.0, 0.0], [0.0, 0.0, 3.0], [0.5, 0.0, 0.0]),
    ];
    for order in orders(3) {
        corner_agreed(&panels, &order);
    }
}

/// The pin's `four_faces_rebuilt_round_one_corner_agree_on_it`: four panels, one in each
/// quadrant round the origin, bowed up, agree on it too, whichever order: with two faces that
/// do not meet both before the two between them, a copy across one edge must not overwrite a
/// corner an earlier copy across another set.
#[test]
fn four_faces_rebuilt_round_one_corner_agree_on_it() {
    let bow = [0.0, 0.0, 0.5];
    let panels = [
        ([3.0, 0.0, 0.0], [0.0, 3.0, 0.0], bow),
        ([0.0, 3.0, 0.0], [-3.0, 0.0, 0.0], bow),
        ([-3.0, 0.0, 0.0], [0.0, -3.0, 0.0], bow),
        ([0.0, -3.0, 0.0], [3.0, 0.0, 0.0], bow),
    ];
    for order in orders(4) {
        corner_agreed(&panels, &order);
    }
}
