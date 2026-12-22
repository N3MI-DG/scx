#![allow(
    warnings,
    clippy::all,
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used
)]
use crate::sc::*;
use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_planar::{Corner, Region};
use scx_surface::blend::Section;
use scx_taper::{Span, Taper};
fn cx<T>(p: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) =
        (Settings::new().with_proofs(p), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}
fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}
fn go(p: Proofs, b: &Brep, asks: &[BlendAsk]) -> Brep {
    let opts = BlendOptions {
        turn: TurnChoice::MitreFirst,
        ..BlendOptions::default()
    };
    cx(p, |cx| blend_with(b, asks, &opts, cx))
        .unwrap()
        .done
        .body
}
#[test]
fn zz_look() {
    let t = 1.0_f64.to_radians().tan();
    let f = frame([0.0, 0.0, 10.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let pocket = with_cx(|cx| {
        let region = Region::new(
            rect([-15.0, -10.0], [15.0, 10.0]),
            Vec::new(),
            cx.doc.resolution(),
        )
        .unwrap();
        scx_taper::extrude(
            &region,
            &f,
            Span::new(mm(0.0), mm(5.0)),
            Taper::new(1.0_f64.to_radians(), Corner::Extend),
            cx,
        )
        .unwrap()
        .body
    });
    let base = cut(&block([-30.0, -30.0, 0.0], [60.0, 60.0, 10.0]), &pocket);
    let (fx, fy) = (15.0 - 5.0 * t, 10.0 - 5.0 * t);
    let floor: Vec<[f64; 3]> = vec![
        [fx, 0.0, 5.0],
        [-fx, 0.0, 5.0],
        [0.0, fy, 5.0],
        [0.0, -fy, 5.0],
    ];
    let e: Vec<EdgeId> = floor.iter().map(|&q| edge_at(&base, q)).collect();
    let up = edge_at(&base, [15.0 - 2.0 * t, 10.0 - 2.0 * t, 8.0]);
    let one = go(Proofs::Sample, &base, &[ask(vec![up], 2.0)]);
    // the whole floor loop of the first pass's body, its arc included
    let loop_: Vec<EdgeId> = one
        .edges()
        .filter(|x| matches!(x.shape(), scx_brep::EdgeShape::Curve { curve, interval }
            if [0.0, 0.3, 0.7, 1.0].iter().all(|k| { let q = curve.point(interval.min() + k * interval.length()); (q.z - 5.0).abs() < 1e-6 && q.x.abs() < 20.0 && q.y.abs() < 20.0 })))
        .map(|x| x.id())
        .collect();
    std::hint::black_box(go(Proofs::Prove, &one, &[ask(loop_.clone(), 1.0)]));
    panic!("look");
}
