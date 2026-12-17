// Written for solidcorex. Apache-2.0.
//! Truth tests for stitching NURBS sheets (row ST1): the kept edge's pcurve on the face that
//! loses its own edge, as the pin's glue and `create_uv_trim_curve` write it. An edge that
//! is the face's iso curve gets the exact iso line; one that is not (the same curve at
//! another parameter) gets a fitted pcurve, whose lift is checked against the bound the use
//! records. Every expected value is a closed form (the iso's parameter, the surface
//! evaluated there) or the recorded bound checked by dense lifts; none is read from the pin.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::Surface;
use scx_tess::{TessSpec, display_plan};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn sheet(s: NurbsSurface<3>) -> Brep {
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn bezier(d: usize) -> KnotVector {
    let mut k = vec![0.0; d + 1];
    k.extend(vec![1.0; d + 1]);
    KnotVector::new(d, k).unwrap()
}

/// The shared row: a quadratic arc-like curve in the plane `x = 10`.
const ROW: [[f64; 3]; 3] = [[10.0, 0.0, 0.0], [10.0, 5.0, 3.0], [10.0, 10.0, 0.0]];

/// A biquadratic on `x` in `[x0, x0 + 10]` (rows along u, `x0 + 5 i`) whose row at the
/// `edge` side (`i = 0` or `2`) is [`ROW`]; rational with column weights `w` when given.
fn patch(x0: f64, edge: usize, w: Option<[f64; 3]>) -> NurbsSurface<3> {
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let p = if i == edge {
                ROW[j]
            } else {
                let x = x0 + 5.0 * i as f64;
                [
                    x,
                    5.0 * j as f64,
                    if j == 1 { 3.0 } else { 0.0 } + 0.5 * (i % 2) as f64,
                ]
            };
            pts.push(p);
            ws.push(w.map_or(1.0, |w| w[j]));
        }
    }
    NurbsSurface::new(
        bezier(2),
        bezier(2),
        Net::new(3, 3, pts).unwrap(),
        w.map(|_| Net::new(3, 3, ws).unwrap()),
    )
    .unwrap()
}

fn clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, Class::Sheet);
}

/// The one edge two faces use, and those faces.
fn shared(b: &Brep) -> (EdgeId, Vec<FaceId>) {
    let e = b.edges().find(|e| e.uses().len() == 2).unwrap();
    (e.id(), e.uses().map(|u| u.face().id()).collect())
}

/// The largest lift gap `|S(p(t)) - C(t)|` of `face`'s use of `edge` over 200 steps, and
/// the use's recorded bound (`None`: within the resolution's zone).
fn lift(b: &Brep, edge: EdgeId, face: FaceId) -> (Curve2, f64, Option<f64>) {
    let e = b.edge(edge).unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("a collapsed edge")
    };
    let f = b.face(face).unwrap();
    let u = f.uses().find(|u| u.edge().id() == edge).unwrap();
    let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
        panic!("not a pcurve")
    };
    let s: &Surface = f.surface();
    let mut worst: f64 = 0.0;
    for k in 0..=200 {
        let t = interval.min() + (interval.max() - interval.min()) * (k as f64 / 200.0);
        worst = worst.max((s.point(pc.point(t)) - curve.point(t)).length());
    }
    let bound = u.bound().map(|r| r.acc.length().mm());
    (pc.clone(), worst, bound)
}

#[test]
fn sheets_sharing_an_iso_row_stitch_on_exact_iso_lines() {
    // Each sheet's side row is the other's: both faces' uses of the kept edge are the iso
    // lines of their own sides, u = 1 on the first and u = 0 on the second.
    for w in [None, Some([1.0, 0.7, 1.0])] {
        let a = sheet(patch(0.0, 2, w));
        let b = sheet(patch(10.0, 0, w));
        let done = with_cx(|cx| stitch(&[&a, &b], Want::Sheets, cx).unwrap()).done;
        let body = done.body;
        assert_eq!(body.edges().count(), 7);
        let (edge, faces) = shared(&body);
        assert_eq!(faces.len(), 2);
        for f in faces {
            let (pc, gap, bound) = lift(&body, edge, f);
            let Curve2::Line(l) = pc else {
                panic!("not an iso line: {pc:?}")
            };
            let o = l.origin();
            assert!(o.x == 0.0 || o.x == 1.0, "{o:?}");
            assert_eq!(l.direction().x, 0.0);
            assert!(gap <= 1e-12, "{gap}");
            assert_eq!(bound, None);
        }
        clean(&body);
    }
}

#[test]
fn a_row_at_another_parameter_stitches_on_a_fitted_pcurve_within_its_bound() {
    // The second sheet's side row is the same arc with weights (1, c, c^2): the same points
    // at another parameter, `t -> t / (t + c (1 - t))` of the first's. On the face that loses
    // its edge, the kept curve is no iso line at its own parameter: its pcurve is fitted,
    // and lifts onto it within the bound the use records (or the zone).
    let zone = Document::default().resolution().zone().mm();
    let c = 1.6;
    let a = sheet(patch(0.0, 2, None));
    let b = sheet(patch(10.0, 0, Some([1.0, c, c * c])));
    let done = with_cx(|cx| stitch(&[&a, &b], Want::Sheets, cx).unwrap()).done;
    let body = done.body;
    assert_eq!(body.edges().count(), 7);
    let (edge, faces) = shared(&body);
    let mut fitted = 0;
    for f in faces {
        let (pc, gap, bound) = lift(&body, edge, f);
        let within = bound.unwrap_or(0.0).max(zone);
        assert!(gap <= within, "lift {gap} past {within}");
        if !matches!(pc, Curve2::Line(_)) {
            fitted += 1;
        }
    }
    assert_eq!(
        fitted, 1,
        "one face keeps its iso line, the other is fitted"
    );
    clean(&body);
}

/// A Duffy triangle with its pole at `apex` over the side `b c`: quadratic across (`u`),
/// linear along (`v`), its side `u = 0` collapsed to `apex` and bulged by 0.3 between.
fn duffy(apex: [f64; 3], b: [f64; 3], c: [f64; 3]) -> NurbsSurface<3> {
    let mid = |p: [f64; 3]| [0.5 * (apex[0] + p[0]), p[1], 0.3];
    let pts = vec![apex, apex, mid(b), mid(c), b, c];
    NurbsSurface::new(bezier(2), bezier(1), Net::new(3, 2, pts).unwrap(), None).unwrap()
}

/// Two Duffy triangles sewn on their far sides, run opposite ways (the pole triangles a
/// singular subdivision corner is recharted into, PF2699), mesh for display. The stitch
/// wrote each pole's use again as a point: with no period along the pole there is no turn
/// to choose, and the loop jumped from where it meets the pole to where it leaves. The
/// mesher took the jump for a side of the face with both ends at the pole's vertex, so a
/// triangle had that vertex twice, and the plan refused the face (a chord of its triangles
/// is another face's too). Now each pole is used along the net's collapsed side and the
/// loop closes in uv.
#[test]
fn sewn_pole_triangles_mesh() {
    let (b, c) = ([0.0, 0.0, 0.0], [0.0, 2.0, 0.0]);
    let left = sheet(duffy([-1.0, 1.0, 0.0], b, c));
    let right = sheet(duffy([1.0, 1.0, 0.0], c, b));
    let out = with_cx(|cx| stitch(&[&left, &right], Want::Sheets, cx).unwrap());
    let body = &out.done.body;
    clean(body);
    assert_eq!(shared(body).1.len(), 2);
    let spec = TessSpec::new(Length::from_mm(0.01), body.resolution()).unwrap();
    let (_, stats) = display_plan(
        body,
        &spec,
        scx_num::cert::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
}

/// SolidCraft's form cells (PF5265, `Profile::fit`'s partition): one biquadratic stored
/// rational with every weight 1 (a polynomial surface), cut into four cells by a 3 x 3 grid of
/// uv guides whose middle one is moved off the grid, so the inner cell edges are oblique lines
/// of the surface, each extracted once from either end by its two cells. Under `Proofs::Prove`
/// each joined pair's gap is read off the two curves' Bezier points (both polynomial), at the
/// rounding of the points, far below the 1e-9 a search runs to (9.4e-10 before PF5265): the
/// two extractions of one line agree to rounding. The sheets sew into one sheet of four
/// faces, clean.
#[test]
fn form_cells_cut_by_oblique_lines_stitch_with_their_gaps_read_off_the_points() {
    let kv = KnotVector::new(2, vec![0., 0., 0., 0.5, 1., 1., 1.]).unwrap();
    let mut pts = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            let (x, y) = (f64::from(i), f64::from(j));
            let bump = if (1..3).contains(&i) && (1..3).contains(&j) {
                0.4
            } else {
                0.0
            };
            pts.push([x - 1.5, 1.5 * y - 2.25, bump + 0.01 * x * y]);
        }
    }
    let surface = NurbsSurface::new(
        kv.clone(),
        kv,
        Net::new(4, 4, pts).unwrap(),
        Some(Net::new(4, 4, vec![1.0; 16]).unwrap()),
    )
    .unwrap();
    // the guides, row-major: the middle one moved off the grid as a sculpt moves it
    let guide = |i: usize, j: usize| {
        if (i, j) == (1, 1) {
            Point2::new(0.53, 0.46)
        } else {
            Point2::new(0.5 * i as f64, 0.5 * j as f64)
        }
    };
    let doc = Document::default();
    let sheets: Vec<Brep> = [(0, 0), (1, 0), (0, 1), (1, 1)]
        .into_iter()
        .map(|(i, j)| {
            let corners = [
                guide(i, j),
                guide(i + 1, j),
                guide(i + 1, j + 1),
                guide(i, j + 1),
            ];
            let segments = (0..4)
                .map(|k| Segment::Line {
                    start: corners[k],
                    end: corners[(k + 1) % 4],
                })
                .collect();
            let region = Region::new(segments, vec![], doc.resolution()).unwrap();
            scx_make::nurbs_sheet(
                surface.clone(),
                Some(&scx_make::Bound::Region(region)),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body
        })
        .collect();
    let refs: Vec<&Brep> = sheets.iter().collect();
    let out = with_cx(|cx| stitch(&refs, Want::Sheets, cx).unwrap());
    assert_eq!(out.done.body.faces().count(), 4);
    assert_eq!(out.report.joined.len(), 4, "the four inner edges");
    for j in &out.report.joined {
        // rounding of the extracted points (degree 4, about 100 operations on coordinates
        // under 3: 100 x 2.2e-16 x 3 = 7e-14), against the 1e-9 a search runs to
        assert!(j.gap.mm() <= 1e-13, "{j:?}");
    }
    clean(&out.done.body);
}
