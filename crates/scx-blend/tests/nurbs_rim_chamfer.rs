// Written for solidcorex. Apache-2.0.
//! Row PF4182: a rim whose round arcs are stored as rational quadratic NURBS curves (as an
//! import or the pin's records write them) is chamfered as the arcs are: each corner's chamfer
//! is the exact cone about the arc's axis (the pin's #17875 classes the chord `Circle` from its
//! supports whatever the spine is stored as), its rails the spine's coaxial copies, not a
//! net fitted to the general march.
//!
//! A rounded square of half-width 20 and corner radius 8, extruded 30 up z, has its top rim
//! chamfered 3. The straight sides cut off the triangle of area `9 / 2` along their 96 of
//! length, and each corner's cone cuts it off turned about the corner's axis, its centroid
//! `8 - 1` from it (Pappus): the body is the prism less `9 / 2 (96 + 2 pi 7)`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

const H: f64 = 30.0;
const R: f64 = 8.0;
const D: f64 = 3.0;

/// The rounded square of half-width 20 and corner radius [`R`] extruded to [`H`].
fn rounded_square() -> Brep {
    let p = Point2::new;
    let k = 20.0 - R;
    let arc = |c: [f64; 2], a: [f64; 2], b: [f64; 2]| {
        Segment::arc(p(c[0], c[1]), p(a[0], a[1]), p(b[0], b[1]), Sense::Forward)
    };
    let segs = vec![
        Segment::line(p(-k, -20.0), p(k, -20.0)),
        arc([k, -k], [k, -20.0], [20.0, -k]),
        Segment::line(p(20.0, -k), p(20.0, k)),
        arc([k, k], [20.0, k], [k, 20.0]),
        Segment::line(p(k, 20.0), p(-k, 20.0)),
        arc([-k, k], [-k, 20.0], [-20.0, k]),
        Segment::line(p(-20.0, k), p(-20.0, -k)),
        arc([-k, -k], [-20.0, -k], [-k, -20.0]),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(H));
    scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// `body` with every circle edge written as the rational NURBS form of its arc over its own
/// interval, its faces' pcurves fitted again.
fn arcs_as_nurbs(body: &Brep) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    for g in body.edges() {
        let EdgeShape::Curve {
            curve: curve @ Curve::Circle(_),
            interval,
        } = g.shape()
        else {
            continue;
        };
        let nurbs = curve.nurbs_over(*interval).unwrap();
        draft.edge_mut(g.id()).unwrap().shape = EdgeShape::Curve {
            interval: *interval,
            curve: Curve::Nurbs(Arc::new(nurbs)),
        };
    }
    for f in body.faces() {
        draft
            .write_pcurves_fitting(
                f.id(),
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// `body`'s top rim chamfered by [`D`].
fn chamfered(body: &Brep) -> Brep {
    let edges = body
        .edges()
        .filter(|e| (e.start().point().z - H).abs() < 1e-9 && (e.end().point().z - H).abs() < 1e-9)
        .map(scx_brep::Edge::id)
        .collect::<Vec<_>>();
    assert_eq!(edges.len(), 8);
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(D))),
        section: Section::Chord,
    };
    with_cx(|cx| blend(body, &[ask], cx)).unwrap().done.body
}

#[test]
fn a_rim_with_its_arcs_stored_as_nurbs_is_chamfered_by_exact_cones() {
    let body = arcs_as_nurbs(&rounded_square());
    let nurbs = body
        .edges()
        .filter(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                }
            )
        })
        .count();
    assert_eq!(nurbs, 8);
    let got = chamfered(&body);
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let prism = H * (1600.0 - (4.0 - PI) * R * R);
    let want = prism - 0.5 * D * D * (4.0 * 2.0 * (20.0 - R) + 2.0 * PI * (R - D / 3.0));
    let v = volume(
        &got,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() < 1e-9 * want, "volume {v}, not {want}");
    // no face is a fitted net; each corner's chamfer is the cone of half-angle 45 degrees about
    // its arc's axis, its apex `R - D` above the top
    assert!(
        got.faces()
            .all(|f| !matches!(f.surface(), Surface::Nurbs(_)))
    );
    let mut apexes: Vec<Point3> = got
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Cone(c) => {
                assert!((c.half_angle().abs() - 0.25 * PI).abs() < 1e-12);
                let z: Vec3 = c.frame().z().into();
                Some(c.frame().origin() + z * (-c.radius().mm() / c.slope()))
            }
            _ => None,
        })
        .collect();
    assert_eq!(apexes.len(), 4);
    let k = 20.0 - R;
    for want in [[k, k], [-k, k], [-k, -k], [k, -k]] {
        let at = Point3::new(want[0], want[1], H + R - D);
        let i = apexes.iter().position(|a| (*a - at).length() < 1e-9);
        assert!(i.is_some(), "no apex at {at:?}: {apexes:?}");
        apexes.swap_remove(i.unwrap());
    }
    // the same body as its arcs build: the same faces
    let arcs = chamfered(&rounded_square());
    assert_eq!(got.faces().count(), arcs.faces().count());
}
