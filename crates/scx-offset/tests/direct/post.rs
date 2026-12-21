// Written for solidcorex. Apache-2.0.
//! A bevel whose short move stops before a return on a round post.
#![allow(clippy::unwrap_used)]
use scx_blend::{BlendAsk, Size};
use scx_brep::{Brep, FaceId, op::Cx};
use scx_num::{
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_surface::{Surface, blend::Section};

pub(super) fn bevelled(cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let mm = Length::from_mm;
    let frame = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let b = scx_make::block(
        &frame(-11.5, -11.375, -9.25),
        [mm(23.), mm(22.75), mm(18.5)],
        cx,
    )
    .unwrap()
    .body;
    let post = scx_make::cylinder(&frame(-11., 3., -1.5), mm(7.), mm(13.), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&b, &post, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.x + 11.5).abs() < 1e-8 && p.y > 9.9 && p.y < 10.
            })
        })
        .unwrap();
    let cut = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges: vec![edge.id()],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0;
    let bevel = |b: &Brep| {
        b.faces()
            .find(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let n = p.frame().z().as_vec();
                n.x.abs() > 0.1 && n.y.abs() > 0.1
            })
            .unwrap()
            .id()
    };
    let id = bevel(&cut);
    (cut, id)
}
