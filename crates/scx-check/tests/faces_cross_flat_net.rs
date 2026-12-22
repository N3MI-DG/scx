// Written for solidcorex. Apache-2.0.
//! Row `PF6926`: a flat face held as a NURBS net, and a wall that leaves it along a shared edge.
//! The sheet is the trapezium `(-1, -3) (12, -3) (10, 0) (0, 0)` in `z = 0`, so its partials turn
//! within its plane. The wall stands on the sheet's side `y = 0`:
//! `(10 u, -w t, a t + b t^2)` for `t` in `0..1`, over the sheet, its chart sheared so that the
//! shared edge runs across its box and lies on no side of it. It meets `z = 0` at `t = 0`, the
//! shared edge, and at `t = -a / b`, the line `y = w a / b`, inside both faces where that lies in
//! `0..1`: a crossing as deep as the line lies from the edge.

#![allow(missing_docs, clippy::unwrap_used)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, FaceRecord, Given, RegionId, ShellRecord,
    VertexRecord,
};
use scx_check::{Finding, Findings, faces_cross};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

/// The wall's `w`, `a` and `b`.
#[derive(Clone, Copy)]
struct Wall {
    w: f64,
    a: f64,
    b: f64,
}

/// Leaves the sheet at 45 degrees and bends on up: the shared edge is all they share.
const CLEAR: Wall = Wall {
    w: 1.0,
    a: 1.0,
    b: 1.0,
};
/// Starts down, 45 degrees under the sheet, and comes up through it half a millimetre in.
const THROUGH: Wall = Wall {
    w: 1.0,
    a: -1.0,
    b: 2.0,
};
/// Starts down at 0.2 to the sheet and comes up through it at `y = -8e-4`, 80 times the
/// resolution from the edge; between the two it lies up to `a^2 / 4 b = 4e-5` under it.
const HAIR: Wall = Wall {
    w: 0.2,
    a: -0.04,
    b: 10.0,
};

/// How far the wall's chart is sheared: the shared edge is `v = SHEAR u` there.
const SHEAR: f64 = 0.2;

/// The two faces mapped by `m`, the wall the lower face id where `wall_first`.
fn body(wall: Wall, m: &Affine, wall_first: bool) -> Brep {
    let Wall { w, a, b } = wall;
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let put = |p: [f64; 3]| m.apply(Point3::from(p)).to_array();
    let unit = || Extent1d::new(0.0, 1.0).unwrap();
    let knots = |degree: usize| {
        let ends = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
        KnotVector::new(degree, ends).unwrap()
    };
    // A, B on the shared edge; C, D the sheet's far corners; E, F the wall's top over B, A.
    let top = |x: f64| [x, -w, a + b];
    let at = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [-1.0, -3.0, 0.0],
        [12.0, -3.0, 0.0],
        top(10.0),
        top(0.0),
    ];
    let v = at.map(|p| d.add_vertex(VertexRecord::new(put(p).into())).unwrap());
    let mut edge = |curve: Curve, from: usize, to: usize| {
        let shape = EdgeShape::Curve {
            curve,
            interval: unit(),
        };
        d.add_edge(EdgeGeom::new(shape, [v[from], v[to]])).unwrap()
    };
    let line = |from: usize, to: usize| {
        let (p, q) = (Point3::from(put(at[from])), Point3::from(put(at[to])));
        Curve::Line(Line::new(p, q - p).unwrap())
    };
    let side = |x: f64| {
        let points = [[x, 0.0, 0.0], [x, -0.5 * w, 0.5 * a], top(x)];
        let points = points.map(put).to_vec();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots(2), points, None).unwrap()))
    };
    let ab = edge(line(0, 1), 0, 1);
    let (cd, db, ac) = (
        edge(line(2, 3), 2, 3),
        edge(line(3, 1), 3, 1),
        edge(line(0, 2), 0, 2),
    );
    let (be, fe, af) = (
        edge(side(10.0), 1, 4),
        edge(line(5, 4), 5, 4),
        edge(side(0.0), 0, 5),
    );

    let sheet = {
        let net = Net::new(2, 2, [2, 0, 3, 1].map(|k| put(at[k])).to_vec()).unwrap();
        NurbsSurface::new(knots(1), knots(1), net, None).unwrap()
    };
    // `t = V v - SHEAR u` over the unit square, `V = 1 + SHEAR`: the control points of a
    // polynomial of degree 2 each way read `u` as `i / 2`, `u^2` as 1 at `i = 2` only and `u v`
    // as `i j / 4`.
    let high = 1.0 + SHEAR;
    let net = {
        let last = |i: usize| if i == 2 { 1.0 } else { 0.0 };
        let points = (0..3).flat_map(|i| (0..3).map(move |j| (i, j)));
        let points = points.map(|(i, j)| {
            let (u, v) = (i as f64 / 2.0, j as f64 / 2.0);
            let t = high * v - SHEAR * u;
            let tt = high * high * last(j) - 2.0 * high * SHEAR * u * v + SHEAR * SHEAR * last(i);
            put([10.0 * u, -w * t, a * t + b * tt])
        });
        Net::new(3, 3, points.collect()).unwrap()
    };
    let leaf = NurbsSurface::new(knots(2), knots(2), net, None).unwrap();
    let (slope, up) = (SHEAR / high, 1.0 / high);
    // Each edge's sense in the loop, and its line in the chart: where from, and which way.
    let sheet_uses = vec![
        (cd, Sense::Forward, [0.0, 0.0], [1.0, 0.0]),
        (db, Sense::Forward, [1.0, 0.0], [0.0, 1.0]),
        (ab, Sense::Reversed, [0.0, 1.0], [1.0, 0.0]),
        (ac, Sense::Forward, [0.0, 1.0], [0.0, -1.0]),
    ];
    let wall_uses = vec![
        (ab, Sense::Forward, [0.0, 0.0], [1.0, slope]),
        (be, Sense::Forward, [1.0, slope], [0.0, up]),
        (fe, Sense::Reversed, [0.0, up], [1.0, slope]),
        (af, Sense::Reversed, [0.0, 0.0], [0.0, up]),
    ];
    let mut faces = vec![(sheet, sheet_uses), (leaf, wall_uses)];
    if wall_first {
        faces.reverse();
    }
    for (surface, uses) in faces {
        let surface = Surface::Nurbs(Arc::new(surface));
        let given: Vec<Given> = uses
            .iter()
            .map(|&(edge, sense, [u, v], [du, dv])| Given {
                edge,
                sense,
                pcurve: Curve2::Line(Line2::new(Point2::new(u, v), Vec2::new(du, dv)).unwrap()),
                interval: unit(),
                bound: None,
            })
            .collect();
        let round = uses.iter().map(|u| (u.0, u.1)).collect();
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let (loops, _) = d
            .fitted_loops(
                &surface,
                &[round],
                &given,
                &doc,
                Proofs::Prove,
                budget,
                &stop,
            )
            .unwrap();
        d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    }
    d.finish(&doc).unwrap().0
}

/// The body where it lies, turned, and turned and carried out to `x = 2000`; each both ways
/// round.
fn each_place(wall: Wall, read: impl Fn(&str, &Findings)) {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let far = Affine::translation(Vec3::new(2000.0, 0.0, 0.0)) * turn;
    for (place, m) in [
        ("in place", Affine::IDENTITY),
        ("turned", turn),
        ("far", far),
    ] {
        for wall_first in [false, true] {
            let b = body(wall, &m, wall_first);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let doc = Document::with_resolution(b.resolution());
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::default(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let found = faces_cross(&b, &mut cx).unwrap();
                read(
                    &format!("{place}, wall first {wall_first}, {proofs:?}"),
                    &found,
                );
            }
        }
    }
}

#[test]
fn a_wall_off_a_flat_net_is_decided_beside_their_edge() {
    each_place(CLEAR, |name, f| {
        assert!(f.list.is_empty() && f.undecided.is_empty(), "{name}: {f:?}");
        assert!(f.spent.work < WORK, "{name}: {}", f.spent.work);
    });
}

#[test]
fn a_wall_that_comes_back_through_a_flat_net_crosses_it() {
    for (wall, depth) in [(THROUGH, 0.5), (HAIR, 8e-4)] {
        each_place(wall, |name, f| {
            let crossed = |x: &Finding| matches!(x, Finding::FacesCross { .. });
            assert!(f.list.iter().any(crossed), "{name}, {depth} in: {f:?}");
        });
    }
}

/// Units of work: some times what the cells beside the edge take, and far under a sweep's.
const WORK: u64 = 4_000;
