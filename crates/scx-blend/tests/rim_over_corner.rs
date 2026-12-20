// Written for solidcorex. Apache-2.0.
//! Picking a corner with the arc of its old round gives the same
//! section as rounding the corner before the rim.
#![allow(clippy::unwrap_used, clippy::panic)]
use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend, blend_with};
use scx_brep::{
    Brep, Document, EdgeId,
    op::{PlainCx, Scratch},
};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    units::Length,
    vector2d::Point2,
    vector3d::Point3,
};
use scx_planar::{Region, Segment};
use scx_surface::{Surface, blend::Section};
fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}
fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    blend(
        b,
        &[ask(edges, r)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .done
    .body
}
fn edge(b: &Brep, a: Point3, c: Point3) -> EdgeId {
    b.edges()
        .find(|e| {
            let p = e.start().point();
            let q = e.end().point();
            (p.distance(a) < 1e-7 && q.distance(c) < 1e-7)
                || (p.distance(c) < 1e-7 && q.distance(a) < 1e-7)
        })
        .unwrap()
        .id()
}
fn top(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            (e.start().point().z - 20.).abs() < 1e-6 && (e.end().point().z - 20.).abs() < 1e-6
        })
        .map(scx_brep::Edge::id)
        .collect()
}
fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}
fn check(b: &Brep, expected: &Brep) {
    assert_eq!(b.faces().len(), expected.faces().len());
    assert!((vol(b) - vol(expected)).abs() < 1e-7);
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let proof = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(proof.is_clean() && proof.class == scx_check::Class::Solid);
    scx_check::contract(b, cx, scx_check::Contacts::Manifold).unwrap();
}

#[test]
fn lower_edges_and_the_opposite_corner_survive_a_saved_round() {
    let p = Point3::new;
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx)
        .unwrap()
        .body;
    let r = 4.7;
    let rim = round(&b, top(&b), r);
    let start = p(0., 0., 0.);
    let picks = |b: &Brep, z, mask| {
        let mut edges = vec![edge(b, start, p(0., 0., z))];
        if mask & 1 != 0 {
            edges.push(edge(b, start, p(20., 0., 0.)));
        }
        if mask & 2 != 0 {
            edges.push(edge(b, start, p(0., 20., 0.)));
        }
        edges
    };
    let arc = edge(&rim, p(0., 0., 20. - r), p(r, r, 20.));
    for mask in 0..4 {
        let mut edges = picks(&rim, 20. - r, mask);
        edges.push(arc);
        let got = blend(&rim, &[ask(edges, 8.)], cx).unwrap();
        let raw = round(&b, picks(&b, 20., mask), 8.);
        let expected = round(&raw, top(&raw), r);
        check(&got.done.body, &expected);
        assert!(got.made.iter().any(|m| m.edge() == arc));
        assert!(
            got.made
                .iter()
                .all(|m| got.done.body.face(m.face()).is_some() && rim.edge(m.edge()).is_some())
        );
        if mask != 0 {
            continue;
        }
        let saved = scx_record::encode(&got.done.body).unwrap();
        let read = scx_record::decode(&saved, &d, scx_record::Limits::default()).unwrap();
        let bottom = p(20., 20., 0.);
        let end = p(20., 20., 20. - r);
        let next = round(
            &read,
            vec![
                edge(&read, bottom, end),
                edge(&read, end, p(20. - r, 20. - r, 20.)),
            ],
            12.,
        );
        let pair = round(&raw, vec![edge(&raw, bottom, p(20., 20., 20.))], 12.);
        check(&next, &round(&pair, top(&pair), r));
    }
}

fn channel() -> Brep {
    let outline = [
        (0., 0.),
        (72., 0.),
        (72., 48.),
        (48., 48.),
        (48., 24.),
        (24., 24.),
        (24., 48.),
        (0., 48.),
    ];
    let point = |&(x, y)| Point2::new(x, y);
    let edges = outline
        .iter()
        .zip(outline.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(point(a), point(b)))
        .collect();
    let d = Document::default();
    let section = Region::new(edges, vec![], d.resolution()).unwrap();
    extrude(
        &section,
        &Frame::WORLD,
        Span::new(mm(0.), mm(20.)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

#[test]
fn two_reentrant_corners_have_no_flat_ledge() {
    let p = Point3::new;
    let b = channel();
    let rim = round(&b, top(&b), 2.);
    let mut picks = Vec::new();
    let mut verticals = Vec::new();
    for (x, sign) in [(24., -1.), (48., 1.)] {
        let foot = p(x, 24., 0.);
        let end = p(x, 24., 18.);
        verticals.push(edge(&b, foot, p(x, 24., 20.)));
        picks.extend([
            edge(&rim, foot, end),
            edge(&rim, end, p(x, 22., 20.)),
            edge(&rim, end, p(x + sign * 2., 24., 20.)),
        ]);
    }
    let raw = round(&b, verticals, 6.);
    let got = round(&rim, picks, 6.);
    check(&got, &round(&raw, top(&raw), 2.));
    assert_eq!(
        got.faces()
            .filter(|f| matches!(f.surface(),Surface::Torus(t) if (t.major().mm()-8.).abs()<1e-7))
            .count(),
        2
    );
}

/// Leave the opposite corner of the channel alone, including its
/// mitre. The inner rail remains regular on both sides of R = r.
#[test]
fn a_single_inside_corner_keeps_the_other_turn() {
    let b = channel();
    let p = Point3::new;
    let foot = p(24., 24., 0.);
    let end = p(24., 24., 18.);
    for turn in [TurnChoice::Mitre, TurnChoice::Auto] {
        let options = BlendOptions {
            turn,
            ..Default::default()
        };
        let roll = |body: &Brep, edges: Vec<EdgeId>, size| {
            blend_with(
                body,
                &[ask(edges, size)],
                &options,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap()
            .done
            .body
        };
        let rim = roll(&b, top(&b), 2.);
        let mut picks = vec![edge(&rim, foot, end)];
        picks.extend(
            rim.edges()
                .filter(|e| {
                    let at = e.start().point().distance(end) < 1e-7
                        || e.end().point().distance(end) < 1e-7;
                    at && e.start().point().z.max(e.end().point().z) > 19.
                })
                .map(scx_brep::Edge::id),
        );
        assert!(picks.len() >= 2);
        for size in [1., 2., 6.] {
            let raw = roll(&b, vec![edge(&b, foot, p(24., 24., 20.))], size);
            let expected = roll(&raw, top(&raw), 2.);
            let made = roll(&rim, picks.clone(), size);
            check(&made, &expected);
            assert!(made.faces().any(
                |f| matches!(f.surface(), Surface::Torus(t) if (t.major().mm()-size-2.).abs()<1e-7)
            ));
        }
    }
}
