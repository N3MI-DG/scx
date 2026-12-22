// Written for solidcorex. Apache-2.0.
//! `fair_faces` (research 88 PT31) on a block whose top is a bumpy bicubic patch: the
//! fairness energy never rises and is the body's own, the edges and the other faces stay bit
//! for bit, and the volume is the closed form of the faired net (`∫∫ z dx dy` over a top
//! whose `x` and `y` are linear in its parameters). Each refusal by name.
//!
//! The same on open sheets (rows PF5359 and PF5003): one face, and a ring of eight faces
//! round a hole. The open and the shared edges stay where they were, every face still lies
//! on its edges, and a sheet with a flat border fairs to the flat sheet, whose area is known.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId, FaceSide, ShellRecord, Touch, UseGeom};
use scx_curve::{Curve, Curve2, Line2};
use scx_local::{LocalCause, LocalError, NetUnsupported};
use scx_make::Bound;
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::sin;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::fair::{FairOptions, fairness_energy};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surfacing::fair::{FairCause, Hold, fair_faces};
use scx_surfacing::patches::patch_sheet;
use scx_surfacing::{FeatureError, Finished, Stage};

const N: usize = 7;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// Clamped uniform cubic knots for `N` points on `[0, 1]`.
fn knots() -> KnotVector {
    let inner = N - 3;
    let mut k = vec![0.0; 4];
    for i in 1..inner {
        k.push(i as f64 / inner as f64);
    }
    k.extend([1.0; 4]);
    KnotVector::new(3, k).unwrap()
}

/// The Greville abscissae: control points at `10 g` make `x`, `y` exactly `10 u`, `10 v`.
fn greville(kv: &KnotVector) -> Vec<f64> {
    let k = kv.knots();
    (0..N)
        .map(|i| k[i + 1..=i + 3].iter().sum::<f64>() / 3.0)
        .collect()
}

/// `∫ N_i` over the knots, `(t_{i+4} - t_i) / 4`.
fn basis_integrals(kv: &KnotVector) -> Vec<f64> {
    let k = kv.knots();
    (0..N).map(|i| (k[i + 4] - k[i]) / 4.0).collect()
}

/// The top of the 10 mm block: flat (`z = 10`) along its border, bumped and noisy inside.
fn bumpy_top() -> NurbsSurface<3> {
    let kv = knots();
    let g = greville(&kv);
    let mut pts = Vec::new();
    for i in 0..N {
        for j in 0..N {
            let border = i == 0 || j == 0 || i == N - 1 || j == N - 1;
            let z = if border {
                10.0
            } else {
                11.0 + 0.6 * sin((3 * i + 5 * j) as f64)
            };
            pts.push([10.0 * g[i], 10.0 * g[j], z]);
        }
    }
    NurbsSurface::new(kv.clone(), kv, Net::new(N, N, pts).unwrap(), None).unwrap()
}

/// The 10 x 10 x 10 block with its top the bumpy patch, and the top's id. The top's
/// pcurves are its edges' lines in the patch's uv, `(x / 10, y / 10)`: exact axis lines, as
/// a control-net edit reads a whole box.
fn block() -> (Brep, FaceId) {
    let doc = Document::default();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let m = scx_make::block(
        &frame,
        [Length::from_mm(10.0); 3],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let top = m.faces.top;
    let mut draft = m.body.edit();
    let mut lines = Vec::new();
    for u in m.body.face(top).unwrap().uses() {
        let EdgeShape::Curve {
            curve: Curve::Line(l),
            ..
        } = u.edge().shape()
        else {
            panic!("a block edge is a line");
        };
        let (o, d) = (l.origin(), l.direction());
        lines.push(
            Line2::new(
                Point2::new(o.x / 10.0, o.y / 10.0),
                Vec2::new(d.x / 10.0, d.y / 10.0),
            )
            .unwrap(),
        );
    }
    let rec = draft.face_mut(top).unwrap();
    rec.surface = Surface::Nurbs(Arc::new(bumpy_top()));
    for (use_, line) in rec.loops[0].uses.iter_mut().zip(lines) {
        let UseGeom::Pcurve { curve, .. } = &mut use_.geom else {
            panic!("a block use has a pcurve");
        };
        *curve = Curve2::Line(line);
    }
    (draft.finish(&doc).unwrap().0, top)
}

fn nurbs_of(b: &Brep, face: FaceId) -> NurbsSurface<3> {
    let Surface::Nurbs(s) = b.face(face).unwrap().surface() else {
        panic!("not a NURBS face");
    };
    (**s).clone()
}

/// The closed-form volume under the top: `100 Σ z_ij a_i a_j`, `a` the basis integrals.
fn closed_volume(top: &NurbsSurface<3>) -> f64 {
    let a = basis_integrals(top.knot_vector(scx_nurbs_surface::ParamAxis::U));
    let net = top.points();
    let mut v = 0.0;
    for i in 0..N {
        for j in 0..N {
            v += net.get(i, j).unwrap()[2] * a[i] * a[j];
        }
    }
    100.0 * v
}

#[test]
fn a_faired_top_lowers_its_energy_under_fixed_edges() {
    let (body, top) = block();
    let before = nurbs_of(&body, top);
    assert!((vol(&body) - closed_volume(&before)).abs() <= 1e-9 * vol(&body));
    for hold in [Hold::Boundary, Hold::Tangent] {
        let tol = 0.8;
        let opts = FairOptions::new(1.0, 10, hold, tol).unwrap();
        let out = with_cx(|cx| fair_faces(&body, &[top], &opts, cx)).unwrap();
        assert!(out.body.solid().is_some(), "a solid stays proved");
        let faired = out.body.body();
        let after = nurbs_of(faired, top);
        let r = &out.fairing;
        // The energy never rises and is the body's surface's own.
        let mut last = r.energy_before;
        for &e in &r.energy_trace {
            assert!(e <= last);
            last = e;
        }
        assert!(r.energy_after < r.energy_before);
        assert_eq!(r.energy_before, fairness_energy(&before).unwrap());
        assert_eq!(r.energy_after, fairness_energy(&after).unwrap());
        assert!(r.movement <= tol);
        // The held rows bit for bit, so the edges and the walls are the same.
        let keep = hold.layers();
        for i in 0..N {
            for j in 0..N {
                if i < keep || j < keep || i >= N - keep || j >= N - keep {
                    assert_eq!(before.points().get(i, j), after.points().get(i, j));
                }
            }
        }
        for (a, b) in body.edges().zip(faired.edges()) {
            assert_eq!(a.id(), b.id());
            assert_eq!(a.shape(), b.shape());
        }
        for f in body.faces().filter(|f| f.id() != top) {
            assert_eq!(f.surface(), faired.face(f.id()).unwrap().surface());
        }
        // The body's volume is the faired net's closed form.
        let v = vol(faired);
        assert!((v - closed_volume(&after)).abs() <= 1e-9 * v, "{v}");
        // Picking the face twice is picking it once.
        let twice = with_cx(|cx| fair_faces(&body, &[top, top], &opts, cx)).unwrap();
        assert_eq!(twice.fairing, out.fairing);
    }
}

#[test]
fn refusals_name_their_cause() {
    let (body, top) = block();
    let opts = FairOptions::default();
    let e = with_cx(|cx| fair_faces(&body, &[], &opts, cx)).unwrap_err();
    assert!(matches!(
        e,
        FeatureError::Op {
            cause: FairCause::NoFaces,
            ..
        }
    ));
    assert_eq!(e.step().stage, Stage::Params);
    // A planar wall has no net: unsupported, by the net's own cause.
    let wall = body.faces().find(|f| f.id() != top).unwrap().id();
    let e = with_cx(|cx| fair_faces(&body, &[top, wall], &opts, cx)).unwrap_err();
    assert!(
        matches!(&e, FeatureError::Op { cause: FairCause::Net { face, .. }, .. } if *face == wall)
    );
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    assert!(
        std::error::Error::source(match &e {
            FeatureError::Op { cause, .. } => cause,
            _ => unreachable!(),
        })
        .is_some()
    );
}

/// Clamped uniform cubic knots for `n` points on `[from, from + 1]`.
fn knots_on(from: usize, n: usize) -> KnotVector {
    let spans = n - 3;
    let mut k = vec![from as f64; 4];
    k.extend((1..spans).map(|i| from as f64 + i as f64 / spans as f64));
    k.extend([(from + 1) as f64; 4]);
    KnotVector::new(3, k).unwrap()
}

/// The patch over the cell `[a, a + 1] x [b, b + 1]` of a 10 mm grid: `x = 10 u`, `y = 10 v`,
/// its heights `height` at the control points' places, those inside it `noise` higher or
/// lower. Two patches side by side have one row of control points along their side.
fn cell(
    a: usize,
    b: usize,
    n: usize,
    noise: f64,
    height: impl Fn(f64, f64) -> f64,
) -> NurbsSurface<3> {
    let (ku, kv) = (knots_on(a, n), knots_on(b, n));
    let at = |k: &KnotVector, i: usize| 10.0 * k.knots()[i + 1..=i + 3].iter().sum::<f64>() / 3.0;
    let mut points = Vec::new();
    for i in 0..n {
        for j in 0..n {
            let (x, y) = (at(&ku, i), at(&kv, j));
            let inside = i > 0 && j > 0 && i < n - 1 && j < n - 1;
            let bump = if inside {
                noise * sin((3 * i + 5 * j + a + 2 * b) as f64)
            } else {
                0.0
            };
            points.push([x, y, height(x, y) + bump]);
        }
    }
    NurbsSurface::new(ku, kv, Net::new(n, n, points).unwrap(), None).unwrap()
}

/// The ring of the eight outer cells of a 3 x 3 grid, sewn: a 30 mm sheet with a 10 mm
/// square hole. Eight edges are shared; twelve bound the sheet and four the hole.
fn ring(height: impl Fn(f64, f64) -> f64) -> Brep {
    let mut patches = Vec::new();
    for a in 0..3 {
        for b in 0..3 {
            if (a, b) != (1, 1) {
                patches.push(cell(a, b, N, 0.8, &height));
            }
        }
    }
    with_cx(|cx| patch_sheet(&patches, cx)).unwrap().into_body()
}

/// Heights curved along every edge of the ring.
fn saddle(x: f64, y: f64) -> f64 {
    0.01 * (x - 12.0) * (y - 17.0) + 0.02 * x * x
}

fn faces_of(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

fn sheet_area(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// How many edges have two uses, and how many one.
fn shared_and_open(b: &Brep) -> (usize, usize) {
    let uses: Vec<usize> = b.edges().map(|e| e.uses().count()).collect();
    assert!(uses.iter().all(|&n| n == 1 || n == 2));
    (
        uses.iter().filter(|&&n| n == 2).count(),
        uses.iter().filter(|&&n| n == 1).count(),
    )
}

/// For stations along every use of every edge: the farthest the face's surface is from the
/// edge's curve there, and the face's unit normal.
fn along_edges(b: &Brep) -> (f64, Vec<Vec3>) {
    let (mut gap, mut normals) = (0.0_f64, Vec::new());
    for f in b.faces() {
        let (box_u, box_v) = {
            let Surface::Nurbs(s) = f.surface() else {
                panic!("a NURBS face")
            };
            (s.domain().x_interval(), s.domain().y_interval())
        };
        for u in f.uses() {
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                panic!("an edge with a curve")
            };
            let UseGeom::Pcurve { curve: trim, .. } = u.geom() else {
                panic!("a use with a pcurve")
            };
            for k in 0..=16 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 16.0;
                let uv = trim.point(t);
                let side = [(uv.x, box_u.max()), (uv.y, box_v.max())].map(|(w, end)| {
                    if w >= end {
                        Approach::Below
                    } else {
                        Approach::Above
                    }
                });
                gap = gap.max((f.surface().point(uv) - curve.point(t)).length());
                normals.push(f.surface().normal(uv, side).unwrap().into());
            }
        }
    }
    (gap, normals)
}

/// Every edge and vertex of `after` is `before`'s, bit for bit.
fn assert_same_edges(before: &Brep, after: &Brep) {
    assert_eq!(before.edges().len(), after.edges().len());
    for (a, b) in before.edges().zip(after.edges()) {
        assert_eq!((a.id(), a.shape(), a.ends()), (b.id(), b.shape(), b.ends()));
        for v in a.ends() {
            assert_eq!(
                before.vertex(v).unwrap().point(),
                after.vertex(v).unwrap().point()
            );
        }
    }
}

/// The pin's `a_body_face_is_faired_with_its_edges_untouched_and_its_history_kept` (its sheet
/// half), with the area.
#[test]
fn a_sheet_with_a_flat_border_fairs_to_the_flat_sheet() {
    let bumpy = cell(0, 0, N, 0.8, |_, _| 10.0);
    let sheet = with_cx(|cx| scx_make::nurbs_sheet(bumpy, None, cx))
        .unwrap()
        .body;
    let face = faces_of(&sheet)[0];
    assert!(sheet_area(&sheet) > 100.1);
    let opts = FairOptions::new(1.0, 6, Hold::Boundary, 50.0).unwrap();
    let out = with_cx(|cx| fair_faces(&sheet, &[face], &opts, cx)).unwrap();
    assert!(matches!(out.body, Finished::Sheet(_)));
    let faired = out.body.body();
    assert_same_edges(&sheet, faired);
    assert_eq!(out.body.changes().faces.touch(face), Some(Touch::Geometry));
    // The flat net is the one of least energy on this border, and that energy is zero.
    assert!(out.fairing.energy_after < 1e-9 * out.fairing.energy_before);
    for p in nurbs_of(faired, face).points().points() {
        assert!((p[2] - 10.0).abs() < 1e-9, "{p:?}");
    }
    assert!((sheet_area(faired) - 100.0).abs() < 1e-7);
}

/// The block's bumpy top as a sheet, against the pin's own answers (kernel `fair_faces`, pin
/// 784a872481): the energies, the steps and the movement.
#[test]
fn a_bumpy_sheet_fairs_to_the_pins_energies() {
    let sheet = with_cx(|cx| scx_make::nurbs_sheet(bumpy_top(), None, cx))
        .unwrap()
        .body;
    let face = faces_of(&sheet)[0];
    for (hold, energy) in [
        (Hold::Boundary, 844.036_396_627),
        (Hold::Tangent, 2_978.460_474_640),
    ] {
        let opts = FairOptions::new(1.0, 10, hold, 0.8).unwrap();
        let out = with_cx(|cx| fair_faces(&sheet, &[face], &opts, cx)).unwrap();
        assert_same_edges(&sheet, out.body.body());
        let r = &out.fairing;
        assert!((r.energy_before - 3_400.139_997_934).abs() < 1e-8);
        assert!((r.energy_after - energy).abs() < 1e-8, "{}", r.energy_after);
        assert_eq!(r.steps, 1);
        assert!((r.movement - 0.8).abs() < 1e-12);
    }
}

#[test]
fn a_flat_ring_of_faces_round_a_hole_fairs_flat() {
    let sheet = ring(|_, _| 10.0);
    assert_eq!(shared_and_open(&sheet), (8, 16));
    let opts = FairOptions::new(1.0, 6, Hold::Boundary, 50.0).unwrap();
    let out = with_cx(|cx| fair_faces(&sheet, &faces_of(&sheet), &opts, cx)).unwrap();
    let faired = out.body.body();
    assert_same_edges(&sheet, faired);
    assert_eq!(shared_and_open(faired), (8, 16));
    // 30 x 30 less the 10 x 10 hole.
    assert!(sheet_area(&sheet) > 801.0);
    assert!((sheet_area(faired) - 800.0).abs() < 1e-6);
}

/// Position alone is held with [`Hold::Boundary`]; with [`Hold::Tangent`] the tangent plane
/// along every edge too, open or shared.
#[test]
fn a_curved_ring_keeps_its_edges_and_with_tangent_its_normals_there() {
    let sheet = ring(saddle);
    let (gap, normals) = along_edges(&sheet);
    assert!(gap < 1e-9, "{gap}");
    for hold in [Hold::Boundary, Hold::Tangent] {
        let tol = 0.5;
        let opts = FairOptions::new(1.0, 10, hold, tol).unwrap();
        let out = with_cx(|cx| fair_faces(&sheet, &faces_of(&sheet), &opts, cx)).unwrap();
        let faired = out.body.body();
        assert!(matches!(out.body, Finished::Sheet(_)));
        assert_same_edges(&sheet, faired);
        assert_eq!(shared_and_open(faired), (8, 16));
        let r = &out.fairing;
        assert!(r.energy_after < r.energy_before && r.movement <= tol);
        // The energies are the faces' own, summed.
        let energy = |b: &Brep| -> f64 {
            faces_of(b)
                .into_iter()
                .map(|f| fairness_energy(&nurbs_of(b, f)).unwrap())
                .sum()
        };
        assert!((r.energy_before - energy(&sheet)).abs() <= 1e-12 * r.energy_before);
        assert!((r.energy_after - energy(faired)).abs() <= 1e-12 * r.energy_before);
        // Each face still lies on its edges, so the ones shared are still joined.
        let (gap, after) = along_edges(faired);
        assert!(gap < 1e-9, "{gap}");
        let turned = normals
            .iter()
            .zip(&after)
            .fold(0.0_f64, |m, (a, b)| m.max((*a - *b).length()));
        if hold == Hold::Tangent {
            assert!(turned < 1e-12, "{turned}");
        } else {
            assert!(turned > 1e-3, "{turned}");
        }
    }
}

#[test]
fn fairing_one_face_of_a_sheet_leaves_the_others() {
    let sheet = ring(saddle);
    let picked = faces_of(&sheet)[3];
    let opts = FairOptions::new(1.0, 10, Hold::Boundary, 0.5).unwrap();
    let out = with_cx(|cx| fair_faces(&sheet, &[picked], &opts, cx)).unwrap();
    let faired = out.body.body();
    assert_same_edges(&sheet, faired);
    for f in sheet.faces() {
        let same = f.surface() == faired.face(f.id()).unwrap().surface();
        assert_eq!(same, f.id() != picked);
    }
}

/// The pin's `a_face_whose_edges_hold_its_whole_net_is_left_as_it_is`.
#[test]
fn a_sheet_whose_edges_hold_its_whole_net_is_left_as_it_is() {
    let mut net = cell(0, 0, 4, 0.0, |_, _| 0.0);
    net = net
        .with_points_moved(&[((1, 1), [10.0 / 3.0, 10.0 / 3.0, 2.0])], 0.0)
        .unwrap();
    let sheet = with_cx(|cx| scx_make::nurbs_sheet(net, None, cx))
        .unwrap()
        .body;
    let face = faces_of(&sheet)[0];
    let opts = FairOptions::new(1.0, 10, Hold::Tangent, 1.0).unwrap();
    let out = with_cx(|cx| fair_faces(&sheet, &[face], &opts, cx)).unwrap();
    assert!(matches!(out.body, Finished::Sheet(_)));
    assert_same_edges(&sheet, out.body.body());
    assert_eq!(nurbs_of(out.body.body(), face), nurbs_of(&sheet, face));
    let r = &out.fairing;
    assert_eq!((r.steps, r.movement), (0, 0.0));
    assert!(r.energy_before > 0.0 && r.energy_after == r.energy_before);
}

/// A hole cut inside one face's surface: its edges are not the net's border, which is all
/// the fairing holds, so the face is refused by name rather than moved off them (the pin moves
/// it: docs/12, `pin-fair-moves-a-holed-face-off-its-hole`).
#[test]
fn a_face_with_a_hole_inside_its_net_is_refused() {
    let line =
        |a: [f64; 2], b: [f64; 2]| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]));
    let square = |c: [[f64; 2]; 4]| {
        (0..4)
            .map(|k| line(c[k], c[(k + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let region = Region::new(
        square([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]),
        vec![square([
            [0.35, 0.35],
            [0.35, 0.65],
            [0.65, 0.65],
            [0.65, 0.35],
        ])],
        Document::default().resolution(),
    )
    .unwrap();
    let bumpy = cell(0, 0, N, 0.8, |_, _| 10.0);
    let sheet = with_cx(|cx| scx_make::nurbs_sheet(bumpy, Some(&Bound::Region(region)), cx))
        .unwrap()
        .body;
    let face = faces_of(&sheet)[0];
    let e = with_cx(|cx| fair_faces(&sheet, &[face], &FairOptions::default(), cx)).unwrap_err();
    assert!(
        matches!(
            &e,
            FeatureError::Op {
                cause: FairCause::Net {
                    cause: LocalError::Unsupported(LocalCause::Net(NetUnsupported::Holes(f))),
                    ..
                },
                ..
            } if *f == face
        ),
        "{e:?}"
    );
}

/// The bumpy top's points, 1.5 mm along x and then moved by `by`, as the homogeneous points of
/// a rational net of weights `weight(i, j)`; the corner `(0, 0)` is `(1.5, 0, 7.1)` at weight
/// 0.71, whose point times its weight is not 1.5 in `f64`.
fn rational_top(by: [f64; 3], weight: impl Fn(usize, usize) -> f64) -> NurbsSurface<3> {
    let (mut weighted, mut weights) = (Vec::new(), Vec::new());
    for (k, p) in bumpy_top().points().points().iter().enumerate() {
        let (p, w) = if k == 0 {
            ([1.5, 0.0, 7.1], 0.71)
        } else {
            let w = weight(k / N, k % N);
            ([(p[0] + 1.5) * w, p[1] * w, p[2] * w], w)
        };
        weighted.push([p[0] + by[0] * w, p[1] + by[1] * w, p[2] + by[2] * w]);
        weights.push(w);
    }
    NurbsSurface::from_homogeneous(
        knots(),
        knots(),
        Net::new(N, N, weighted).unwrap(),
        Net::new(N, N, weights).unwrap(),
    )
    .unwrap()
}

/// The rows the hold names are the face's own control points, weights and all: on a rational
/// sheet their homogeneous points stay bit for bit, so its border (and with
/// [`Hold::Tangent`] its tangent plane there) is the same curve and not one rounding off.
#[test]
fn a_rational_sheet_keeps_its_held_rows_bit_for_bit() {
    let unit = |_: usize, _: usize| 1.0;
    let uneven = |i: usize, j: usize| 0.71 + 0.03 * ((2 * i + 3 * j) % 7) as f64;
    let far = [100.3, -40.7, 3.1];
    for net in [
        rational_top([0.0; 3], unit),
        rational_top(far, unit),
        rational_top([0.0; 3], uneven),
        rational_top(far, uneven),
    ] {
        let sheet = with_cx(|cx| scx_make::nurbs_sheet(net, None, cx))
            .unwrap()
            .body;
        let face = faces_of(&sheet)[0];
        let before = nurbs_of(&sheet, face);
        let was = before.weighted_points().unwrap();
        for (hold, held) in [(Hold::Boundary, 1), (Hold::Tangent, 2)] {
            let opts = FairOptions::new(1.0, 10, hold, 0.8).unwrap();
            let out = with_cx(|cx| fair_faces(&sheet, &[face], &opts, cx)).unwrap();
            assert!(out.fairing.movement > 0.0);
            assert_same_edges(&sheet, out.body.body());
            let after = nurbs_of(out.body.body(), face);
            assert_eq!(after.weights(), before.weights());
            let now = after.weighted_points().unwrap();
            for (i, j) in (0..N).flat_map(|i| (0..N).map(move |j| (i, j))) {
                if i.min(j).min(N - 1 - i).min(N - 1 - j) < held {
                    assert_eq!(now.get(i, j), was.get(i, j), "{hold:?} ({i}, {j})");
                }
            }
            assert_ne!(now, was);
        }
    }
}

/// `solid` with the one face of `sheet` loose in the void about it, and that face's id.
fn beside(solid: &Brep, sheet: &Brep) -> (Brep, FaceId) {
    let void = solid.regions().find(|r| !r.is_solid()).unwrap().id();
    let mut draft = solid.edit();
    let shell = draft.add_shell(ShellRecord::new(void)).unwrap();
    let vertices: Vec<_> = sheet
        .vertices()
        .map(|v| (v.id(), draft.add_vertex(v.record().clone()).unwrap()))
        .collect();
    let edges: Vec<_> = sheet
        .edges()
        .map(|e| {
            let mut geom = e.geometry().clone();
            geom.ends = geom
                .ends
                .map(|v| vertices.iter().find(|(old, _)| *old == v).unwrap().1);
            (e.id(), draft.add_edge(geom).unwrap())
        })
        .collect();
    let mut face = sheet.faces().next().unwrap().record().clone();
    face.sides = [shell; 2];
    for use_ in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
        use_.edge = edges.iter().find(|(old, _)| *old == use_.edge).unwrap().1;
    }
    let face = draft.add_face(face).unwrap();
    (draft.finish(&Document::default()).unwrap().0, face)
}

/// A solid and a loose sheet in one body: the contract can't prove it and a sheet's exit would
/// let the solid by unproved, so it is refused by name whichever part is picked.
#[test]
fn a_solid_with_a_loose_sheet_is_refused_whichever_is_picked() {
    let (solid, top) = block();
    let bumpy = cell(4, 0, N, 0.8, |_, _| 10.0);
    let sheet = with_cx(|cx| scx_make::nurbs_sheet(bumpy, None, cx))
        .unwrap()
        .body;
    let (mixed, loose) = beside(&solid, &sheet);
    assert_eq!(mixed.faces().len(), 7);
    let shell = |side| mixed.face(loose).unwrap().shell(side).region().is_solid();
    assert!(!shell(FaceSide::Front) && !shell(FaceSide::Back));
    let opts = FairOptions::new(1.0, 10, Hold::Boundary, 0.8).unwrap();
    for picks in [vec![loose], vec![top], vec![top, loose]] {
        let e = with_cx(|cx| fair_faces(&mixed, &picks, &opts, cx)).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Unsupported);
        assert!(
            matches!(
                &e,
                FeatureError::Op { step, cause: FairCause::Mixed(f) }
                    if step.stage == Stage::Params && *f == loose
            ),
            "{e:?}"
        );
    }
    // Each part alone is faired.
    assert!(with_cx(|cx| fair_faces(&solid, &[top], &opts, cx)).is_ok());
    assert!(with_cx(|cx| fair_faces(&sheet, &faces_of(&sheet), &opts, cx)).is_ok());
}
