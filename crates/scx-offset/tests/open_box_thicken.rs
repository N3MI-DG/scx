// Written for solidcorex. Apache-2.0.
//! An open box of five spline sides thickened into a closed wall (row PF3141; SolidCraft's
//! `forms_prototype::a_finished_open_box_thickens_into_a_closed_wall`, #24961: a Forms box
//! 40 x 40 x 40 of one segment, its top deleted, committed at 0.02 and thickened -0.8; SolidCraft
//! and the pin count 14 faces, 28 edges and 16 vertices).
//!
//! The thickened solid's lip is one planar ring face, 11/24/16: the four rim edges' walls lie in
//! the one plane of the rim, and adjacent coplanar rim walls fold into one face, as the sharp
//! cornered open box and a sheet's flat end (ruled 12-14, "thicken rim walls, final"). The pin
//! builds one side wall per edge use (`create_edge_edge_blend`), four coplanar lip faces, and
//! SolidCraft's test counts those (14/28/16); its count moves to 11/24/16 with the ruling. The
//! sides proved one to one only past the proof's pairs (`TopologyChanges` on face 0) until each
//! box's frame was read in axes turned onto it.
//!
//! Data: the committed sheet SolidCraft thickens (`data/open_box_form.scx.txt`), five bicubic
//! patches whose knots bunch at the box's corners. Its patch-to-patch edges are near G1 only
//! (the normals agree at the ends and middle of each, up to 1.9e-3 rad apart near its ends),
//! so the offset sides part across each edge by up to 1.5e-3 mm at 0.8. Read as smooth, the
//! edge kept one side's image and the Full check found 8 `EdgeOffFace` (6.8e-4) and 8
//! `PcurveOffEdge` (row PF3975). Each such edge is now a near-G1 crease, met on both offsets
//! (row PF4144): the Full check finds nothing, either side, at 0.3 to 1.5 and in a far frame.
//! It leaves 8 corners undecided (`SsiRefused`, as before), where three offset sides meet
//! tangent.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, Undecided};
use scx_curve::Curve;
use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_offset::{Join, Thicken, thicken};
use scx_surface::Surface;

fn thick(sheet: &Brep, how: Thicken) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    thicken(sheet, how, Join::Extend, &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

fn planes(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count()
}

fn full(b: &Brep) -> scx_check::Findings {
    scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap()
}

/// SolidCraft's committed open box thickens -0.8 (inward) into 11 faces, 24 edges and 16
/// vertices, its lip one planar ring (SolidCraft and the pin: 14/28/16, four coplanar lip
/// faces; ruled 12-14, module docs), and +0.8 the same.
///
/// Volumes: the truths are the integrals of the normal sweep over the record's five patches,
/// 3231.855647 (-0.8) and 3451.241992 (+0.8), computed independently by the PF3141(a) review
/// (the pin, 1dd23931a8: 3231.8545 and 3451.2429). Each offset side is a fit within the
/// resolution's aim (5e-6 mm) of the true offset over about 4 000 mm^2 a side, so the volume is
/// within 2 x 4 000 x 5e-6 = 0.04 of the truth. The fits sit one side of the offset, so scx
/// lies about 5.7e-6 relative (0.018 and 0.020) below the truth (row PF4045), inside that bound.
/// Full-check clean (row PF4144, module docs); built with 16 findings before it (PF3975).
#[test]
fn a_finished_open_box_thickens_into_a_closed_wall() {
    let doc = Document::default();
    let sheet = scx_record::read_text(
        include_str!("data/open_box_form.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    assert_eq!(counts(&sheet), [5, 12, 8]);
    let inward = thick(&sheet, Thicken::In(Length::from_mm(0.8)));
    assert_eq!(counts(&inward), [11, 24, 16]);
    assert_eq!(planes(&inward), 1);
    let v = vol(&inward);
    assert!((v - 3231.855647).abs() < 0.04, "{v}");
    clean(&full(&inward));
    let outward = thick(&sheet, Thicken::Out(Length::from_mm(0.8)));
    assert_eq!(counts(&outward), [11, 24, 16]);
    assert_eq!(planes(&outward), 1);
    let v = vol(&outward);
    assert!((v - 3451.241992).abs() < 0.04, "{v}");
    clean(&full(&outward));
}

/// The box turned 0.7 about `(1, 2, 3)` and moved about 1e4 out thickens +0.8 as in the world
/// frame (row PF4144): its near-G1 creases' meets lie past both offset sides there, on the
/// nets continued past them, about 1e4 mm from the origin.
#[test]
fn a_far_open_box_thickens_out_clean() {
    let doc = Document::default();
    let sheet = scx_record::read_text(
        include_str!("data/open_box_form.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    let turn = Affine::rotation(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let far = Affine::translation(Vec3::new(8e3, -5e3, 3e3)) * turn;
    let mut d = sheet.edit();
    d.transform(&far, &doc).unwrap();
    let sheet = d.finish(&doc).unwrap().0;
    let outward = thick(&sheet, Thicken::Out(Length::from_mm(0.8)));
    assert_eq!(counts(&outward), [11, 24, 16]);
    assert_eq!(planes(&outward), 1);
    let v = vol(&outward);
    assert!((v - 3451.241992).abs() < 0.04, "{v}");
    clean(&full(&outward));
}

/// The Full check on the thickened Forms box: no findings, class Solid (row PF4144; 8
/// `EdgeOffFace` and 8 `PcurveOffEdge` before it, PF3975), and 8 undecided `SsiRefused` at
/// the corners, where three offset sides meet tangent (as before).
fn clean(found: &scx_check::Findings) {
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!(
        found.undecided.len() == 8
            && found
                .undecided
                .iter()
                .all(|u| matches!(u, Undecided::SsiRefused { .. })),
        "{:?}",
        found.undecided
    );
}

/// The quarter turn about z, `k` times: exact.
fn quarter(k: usize, [x, y]: [f64; 2]) -> [f64; 2] {
    (0..k).fold([x, y], |[x, y], _| [-y, x])
}

/// One side of a rounded square of half width `a` and corner radius `r`, extruded from z = 0
/// to `h`: from the middle of one corner's arc, along the straight, to the middle of the
/// next's (rational quadratic arcs of 45 degrees and a line, joined tangent), turned by `k`
/// quarters. Its natural normal points out.
fn side(k: usize, a: f64, r: f64, h: f64) -> NurbsSurface<3> {
    let c = a - r;
    let s = FRAC_1_SQRT_2;
    let t = scx_num::fmath::tan(PI / 8.0);
    let w = scx_num::fmath::cos(PI / 8.0);
    let section = [
        ([c + r * s, -c - r * s], 1.0),
        ([a, -c - r * t], w),
        ([a, -c], 1.0),
        ([a, 0.0], 1.0),
        ([a, c], 1.0),
        ([a, c + r * t], w),
        ([c + r * s, c + r * s], 1.0),
    ];
    let mut pts = Vec::new();
    let mut weights = Vec::new();
    for (p, wt) in section {
        let [x, y] = quarter(k, p);
        for z in [0.0, h] {
            pts.push([x, y, z]);
            weights.push(wt);
        }
    }
    NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(7, 2, pts).unwrap(),
        Some(Net::new(7, 2, weights).unwrap()),
    )
    .unwrap()
}

/// A band of four faces made here: the sides of a rounded square, each from the middle of a
/// corner to the middle of the next so neighbours join tangent along their uprights, as the
/// Forms box's patches join, open at the top and bottom. (With a flat bottom its corners mix
/// a crease and smooth edges, which `thicken` refuses as `Corner` on main and here.)
fn band(a: f64, r: f64, h: f64) -> Brep {
    let sides: Vec<NurbsSurface<3>> = (0..4).map(|k| side(k, a, r, h)).collect();
    let iso = |k: usize, axis, at| Curve::Nurbs(Arc::new(sides[k].iso(axis, at).unwrap()));
    let edge = |curve, to, ends| SplineEdge {
        curve,
        interval: Extent1d::new(0.0, to).unwrap(),
        ends,
        accuracy: None,
    };
    // Points: bottom k (0..4) and top 4 + k, at the start of side k.
    let corner = |k: usize, z: f64| {
        let [x, y] = quarter(k, [a - r + r * FRAC_1_SQRT_2, -(a - r) - r * FRAC_1_SQRT_2]);
        Point3::new(x, y, z)
    };
    let points: Vec<Point3> = [0.0, h]
        .iter()
        .flat_map(|&z| (0..4).map(move |k| corner(k, z)))
        .collect();
    // Edges: bottom k (0..4), top 4 + k, upright 8 + k at the start of side k.
    let mut edges = Vec::new();
    for k in 0..4 {
        edges.push(edge(iso(k, ParamAxis::V, 0.0), 3.0, [k, (k + 1) % 4]));
    }
    for k in 0..4 {
        edges.push(edge(
            iso(k, ParamAxis::V, 1.0),
            3.0,
            [4 + k, 4 + (k + 1) % 4],
        ));
    }
    for k in 0..4 {
        edges.push(edge(iso(k, ParamAxis::U, 0.0), 1.0, [k, 4 + k]));
    }
    let (f, b) = (Sense::Forward, Sense::Reversed);
    let faces: Vec<SplineFace> = (0..4)
        .map(|k| SplineFace {
            surface: Surface::Nurbs(Arc::new(sides[k].clone())),
            front: f,
            loops: vec![vec![(k, f), (8 + (k + 1) % 4, f), (4 + k, b), (8 + k, b)]],
            pcurves: Vec::new(),
        })
        .collect();
    let body = SplineBody {
        points,
        edges,
        collapsed: Vec::new(),
        faces,
        kind: BodyKind::Sheet,
    };
    scx_make::spline_body(&body, &PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The area of a rounded square of half width `a` and corner radius `r`.
fn rounded(a: f64, r: f64) -> f64 {
    4.0 * a * a - (4.0 - PI) * r * r
}

/// A hand-made band of four sides joined tangent, thickened 0.8 inward: one planar ring wall
/// per rim loop (the four rim edges' walls of each loop lie in one plane and fold into one
/// face, ruled 12-14), 10 faces, 24 edges and 16 vertices, the volume of the rounded square less its offset (half width and radius 0.8
/// less) times the height, Full clean.
#[test]
fn a_band_of_tangent_sides_thickens_with_one_ring_wall_per_rim() {
    let (a, r, h, t) = (10.0, 4.0, 15.0, 0.8);
    let sheet = band(a, r, h);
    assert_eq!(counts(&sheet), [4, 12, 8]);
    let solid = thick(&sheet, Thicken::In(Length::from_mm(t)));
    assert_eq!(counts(&solid), [10, 24, 16]);
    assert_eq!(planes(&solid), 2);
    let want = (rounded(a, r) - rounded(a - t, r - t)) * h;
    let v = vol(&solid);
    assert!((v - want).abs() < 1e-3, "{v} vs {want}");
    let found = full(&solid);
    assert_eq!(found.class, Class::Solid);
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
}

/// Which of the open box's patch edges are near G1 (row PF4188) is the decision site
/// `PartingSamples`: under Prove it is proved over each whole edge (`stations::parting`), so
/// the thickened box owes nothing for it, only its crease meets' stations
/// (`Owed::CreaseStations`); under Sample (SolidCraft's) the parting is read at the stations
/// (`sampled::parting`), each such edge's decision recorded on the result as a decided
/// mark on the edge (`scx_brep::op::decided`). Both arms read the same creases here: the bodies agree in faces.
#[test]
fn the_open_box_thicken_proves_its_partings_or_owes_them_under_sample() {
    let doc = Document::default();
    let sheet = scx_record::read_text(
        include_str!("data/open_box_form.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    let how = Thicken::In(Length::from_mm(0.8));
    let made = thick(&sheet, how);
    let owed: Vec<_> = scx_brep::op::sampled_warnings(&made)
        .into_iter()
        .filter(|w| {
            !matches!(
                w.kind,
                scx_brep::op::WarningKind::Sampled {
                    owed: scx_num::cert::Owed::CreaseStations
                }
            )
        })
        .collect();
    assert!(owed.is_empty(), "{how:?}: {owed:?}");
    let sampled = {
        let (settings, mut scratch, stop) = (
            Settings::new().with_proofs(scx_num::Proofs::Sample),
            Scratch::new(),
            Stop::new(),
        );
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        thicken(&sheet, how, Join::Extend, &mut cx)
            .unwrap_or_else(|e| panic!("{e:?}"))
            .body
    };
    let parted = scx_brep::op::decided(&sampled)
        .iter()
        .filter(|(_, owed)| *owed == scx_num::cert::Owed::PartingSamples)
        .count();
    assert!(parted >= 1, "{how:?}: no PartingSamples under Sample");
    assert_eq!(made.faces().count(), sampled.faces().count());
}
