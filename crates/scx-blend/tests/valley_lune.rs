// Written for solidcorex. Apache-2.0.
//! Row PF5338's minimal case: a block whose top is one degree-1 NURBS face folded down by
//! 0.36 degrees along `x = XK` (two planes, a `C0` knot line between them), its front edge
//! rounded 6.1. Under the top the ball meets the far plane before its contact reaches the
//! fold: at the change-over it touches the front wall and both planes at once, the two top
//! feet `2 r sin(theta / 2)` apart (a valley's lune, [`scx_surface::blend::ValleyLune`]).

#![allow(clippy::unwrap_used, clippy::panic)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The block's length along `x`, its depth along `y` and its height at the front-left.
const L: f64 = 40.0;
const W: f64 = 20.0;
const H: f64 = 20.0;
/// Where the top folds.
const XK: f64 = 20.0;
/// The round's radius.
const R: f64 = 6.1;

/// The block whose top falls by `deg` degrees past `x = XK`, its top one degree-1 NURBS
/// surface over both planes (`u = x`, `v = y`), merged into one face.
fn folded(deg: f64) -> Brep {
    let doc = Document::default();
    let drop = (L - XK) * fmath::tan(deg.to_radians());
    let profile = [[0.0, 0.0], [L, 0.0], [L, H - drop], [XK, H], [0.0, H]];
    let p: Vec<Point2> = profile.iter().map(|&[x, z]| Point2::new(x, z)).collect();
    let next = p.iter().cycle().skip(1);
    let sides = p.iter().zip(next).map(|(a, b)| Segment::line(*a, *b));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    // the profile on the plane y = 0 (its y the body's z), swept toward +y
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(-W), Length::ZERO);
    let body = made::extrude(&region, &frame, span, &doc).unwrap().body;
    let u = KnotVector::new(1, vec![0.0, 0.0, XK, L, L]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, W, W]).unwrap();
    let rows = [0.0, XK, L].map(|x| {
        let z = H - (x - XK).max(0.0) * fmath::tan(deg.to_radians());
        [[x, 0.0, z], [x, W, z]]
    });
    let net = Net::new(3, 2, rows.concat()).unwrap();
    let top = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
    let tops: Vec<_> = body
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(q) => {
                let m: Vec3 = q.frame().z().into();
                m.z.abs() > 0.5 && q.frame().origin().z > 1.0
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(tops.len(), 2, "{tops:?}");
    let mut draft = body.edit();
    for f in &tops {
        draft.face_mut(*f).unwrap().surface = top.clone();
    }
    draft.merge_faces(&BTreeSet::new(), &doc).unwrap();
    for f in body.faces() {
        // the top face merged away is not live
        if draft.face_mut(f.id()).is_none() {
            continue;
        }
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

fn edge_near(b: &Brep, q: Point3) -> EdgeId {
    let d = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=400)
            .map(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 400.0;
                (curve.point(t) - q).length()
            })
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges().min_by(|x, y| d(x).total_cmp(&d(y))).unwrap().id()
}

/// The front edge on side `x` of the fold alone, rounded `R` under `proofs`.
fn one(b: &Brep, x: f64, proofs: Proofs) -> Result<Brep, scx_blend::InsertError> {
    let ask = BlendAsk {
        edges: vec![edge_near(b, Point3::new(x, 0.0, H))],
        size: Size::Radius(Length::from_mm(R)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx).map(|r| r.done.body)
}

/// Row PF5338 (s3 as built): each front edge alone, rounded 6.1 under `Proofs::Sample`, is
/// traced to its valley and refused over its one lune, at the change-over station. With
/// `a = r tan(theta / 2)` the ball touches the wall, the top and the fallen plane at once
/// with its centre at `x = XK - a`: on the left edge (`x` from `XK` down to 0) the section
/// there is the plane `x = XK - a`; on the right edge (from `L` to `XK`, along `d = (cos
/// theta, 0, -sin theta)`) the plane square to `d` through that centre meets the edge at
/// `x = XK + cos theta (r sin theta - a cos theta)`. The sampled march finds the change-over
/// where the ball's reach into the other piece is within the tolerance traced to (5e-6), so
/// along `x` within `5e-6 / sin theta`, which bounds `t` here (both edges are 20 long, their
/// parameters running from 0 to 1).
#[test]
fn a_folded_top_s_front_edge_is_refused_over_its_lune_at_the_change_over() {
    let theta = 0.36_f64.to_radians();
    let b = folded(0.36);
    let a = R * fmath::tan(0.5 * theta);
    let near = (XK - (XK - a)) / 20.0;
    let far =
        (L - (XK + fmath::cos(theta) * (R * fmath::sin(theta) - a * fmath::cos(theta)))) / 20.0;
    let within = 5e-6 / fmath::sin(theta) / 20.0;
    for (x, want) in [(10.0, near), (30.0, far)] {
        let e = one(&b, x, Proofs::Sample).map(|_| ()).unwrap_err();
        let d = format!("{e:?}");
        let t: f64 = d
            .split("KnotLine { t: [")
            .nth(1)
            .and_then(|r| r.split(',').next())
            .and_then(|t| t.parse().ok())
            .unwrap_or_else(|| panic!("{e} {d}"));
        assert!(d.contains(&format!("[{t:?}, {t:?}]")), "{d}");
        assert!(
            (t - want).abs() <= within,
            "{x}: {t} for {want} within {within}"
        );
    }
}
