// Written for solidcorex. Apache-2.0.
//! Row PF5393 (SolidCraft's `a_curved_cut_away_from_the_profile_does_not_refuse_the_wrap`):
//! a post of radius 20 cut by a slanted plane, its rim rounded by 0.5. The round runs a whole
//! turn round the post between the cylinder and the slanted plane, so it is a blend's face
//! (no torus), closed along its spine with no period, met by its seam edge once each way.
//! SolidCraft rebuilds such a body face by face (an emboss wrapped onto the post): every
//! vertex, edge and face fed back through the shared finishing step, each use's pcurve written
//! anew from its edge. The round's seam is a fitted pcurve on its net's end; the loop is placed
//! across that seam as on a periodic surface (`scx_brep::pcurve`'s `Seams`), so the body
//! comes back whole: the same faces, Import-clean, the same volume (the finishing step moves no
//! geometry, so the truth is the body it was fed, to the mass rounding).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::BTreeMap;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceSide};
use scx_check::Scope;
use scx_make::{Span, cylinder, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_step::assemble::{Assembler, BoundSpec, EdgeSpec, FaceSpec, ShellSpec};
use scx_step::{ShellRole, SolidOrSheet, Uncertainty};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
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

/// The post, radius 20 and 40 high, less everything above the plane through (0, 0, 30) whose
/// normal is (-0.2, 0, 1) (SolidCraft's slant: the plane spanned by (1, 0, 0.2) and y); its
/// rim on that plane, one ellipse round the post, rounded by 0.5.
fn rounded_post() -> Brep {
    let doc = Document::default();
    let post = cylinder(
        &Frame::WORLD,
        mm(20.0),
        mm(40.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let up = Vec3::new(-0.2, 0.0, 1.0);
    let slant = Frame::new(Point3::new(0.0, 0.0, 30.0), up, Vec3::new(1.0, 0.0, 0.2)).unwrap();
    let square = Region::new(
        vec![
            Segment::line(pt(-40.0, -40.0), pt(40.0, -40.0)),
            Segment::line(pt(40.0, -40.0), pt(40.0, 40.0)),
            Segment::line(pt(40.0, 40.0), pt(-40.0, 40.0)),
            Segment::line(pt(-40.0, 40.0), pt(-40.0, -40.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let above = extrude(
        &square,
        &slant,
        Span::new(mm(0.0), mm(40.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let cut = with_cx(|cx| {
        boolean(&post, &above, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    // the rim: the edges on the slanted plane and the post's wall
    let n = up * (1.0 / up.length());
    let rim: Vec<EdgeId> = cut
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                (p - Point3::new(0.0, 0.0, 30.0)).dot(n).abs() < 1e-9
                    && (scx_num::fmath::hypot(p.x, p.y) - 20.0).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!rim.is_empty());
    let asks = [BlendAsk {
        edges: rim,
        size: Size::Radius(mm(0.5)),
        section: Section::Circle,
    }];
    with_cx(|cx| {
        blend_with(&cut, &asks, &BlendOptions::default(), cx)
            .unwrap()
            .done
            .body
    })
}

/// `b` fed back vertex by vertex, edge by edge and face by face, as SolidCraft's face-by-face
/// rebuild feeds it: each edge its curve between its vertices, each face its surface and its
/// loops seen from outside, no pcurves.
fn refed(b: &Brep) -> Brep {
    with_cx(|cx| {
        let shells: Vec<ShellSpec> = vec![ShellSpec {
            entity: 0,
            role: ShellRole::Outer,
            reversed: false,
        }];
        let mut asm = Assembler::new(
            cx.doc,
            SolidOrSheet::Solid,
            Uncertainty::Stated(b.resolution().zone().mm()),
            scx_step::ProvedTo::Document,
            shells,
            None,
        );
        let mut budget = cx.budget();
        let mut corners = BTreeMap::new();
        for (i, v) in b.vertices().enumerate() {
            corners.insert(v.id(), asm.add_vertex(i as u64, v.point()).unwrap());
        }
        let mut edges = BTreeMap::new();
        for (i, e) in b.edges().enumerate() {
            let EdgeShape::Curve { curve, .. } = e.shape() else {
                continue;
            };
            let [s, t] = e.ends();
            let spec = EdgeSpec {
                entity: i as u64,
                curve_entity: i as u64,
                curve: curve.clone(),
                start: corners[&s],
                end: corners[&t],
                same_sense: true,
            };
            edges.insert(e.id(), asm.add_edge(spec, &mut budget, cx.stop).unwrap());
        }
        for (fi, f) in b.faces().enumerate() {
            let natural = !f.shell(FaceSide::Front).region().is_solid();
            let mut bounds = Vec::new();
            for (li, l) in f.loops().enumerate() {
                let mut uses: Vec<(EdgeId, Sense)> = l
                    .uses()
                    .filter(|u| !matches!(u.edge().shape(), EdgeShape::Collapsed))
                    .map(|u| {
                        let (id, sense) = edges[&u.edge().id()];
                        (
                            id,
                            if u.sense() == Sense::Forward {
                                sense
                            } else {
                                sense.reversed()
                            },
                        )
                    })
                    .collect();
                if !natural {
                    uses = uses.iter().rev().map(|&(e, s)| (e, s.reversed())).collect();
                }
                bounds.push(BoundSpec {
                    uses,
                    outer: li == 0,
                    pcurves: Vec::new(),
                });
            }
            asm.add_face(FaceSpec {
                entity: fi as u64,
                shell: 0,
                surface: f.surface().clone(),
                natural,
                bounds,
                points: Vec::new(),
            });
        }
        let (body, _) = asm.finish(cx).unwrap_or_else(|e| panic!("finish: {e}"));
        let findings = scx_check::check(&body, cx, Scope::Import).unwrap();
        assert!(findings.is_clean(), "{findings:?}");
        body
    })
}

#[test]
fn a_whole_turn_round_on_a_slanted_post_is_rebuilt_face_by_face() {
    let b = rounded_post();
    // the round is one face, a blend's (not a torus), closed round the post
    let blends = b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Procedural(_)))
        .count();
    assert_eq!(blends, 1);
    let again = refed(&b);
    assert_eq!(again.faces().count(), b.faces().count());
    let (want, got) = (vol(&b), vol(&again));
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
}
