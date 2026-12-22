// Written for solidcorex. Apache-2.0.
//! Bodies whose verdicts are printed.
#![allow(
    missing_docs,
    clippy::all,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_check::{Scope, check, faces_cross};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};
use std::sync::Arc;

fn rec(mm: f64) -> Option<Arc<Recorded>> {
    (mm > 0.).then(|| {
        Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: Basis::Measured,
        })
    })
}
fn show(name: &str, b: &Brep) {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f = faces_cross(b, &mut cx).unwrap();
    println!(
        "== {name}\n  cross: list {:?}\n   undecided {:?} work {}",
        f.list, f.undecided, f.spent.work
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match check(b, &mut cx, Scope::Full) {
        Ok(f) => println!("  full: list {:?}\n   undecided {:?}", f.list, f.undecided),
        Err(e) => println!("  full: err {e:?}"),
    }
}
fn line(d: &mut Draft, a: VertexId, b: VertexId, acc: f64) -> EdgeId {
    let (p, q) = (d.vertex(a).unwrap().point(), d.vertex(b).unwrap().point());
    curve(
        d,
        Curve::Line(Line::new(p, q - p).unwrap()),
        0.,
        1.,
        [a, b],
        acc,
    )
}
fn curve(d: &mut Draft, curve: Curve, lo: f64, hi: f64, ends: [VertexId; 2], acc: f64) -> EdgeId {
    let mut g = EdgeGeom::new(
        EdgeShape::Curve {
            curve,
            interval: Extent1d::new(lo, hi).unwrap(),
        },
        ends,
    );
    g.accuracy = rec(acc);
    d.add_edge(g).unwrap()
}
fn floor(d: &mut Draft, shell: ShellId, doc: &Document, c: [[f64; 2]; 4]) {
    let v = c.map(|[x, y]| {
        d.add_vertex(VertexRecord::new(Point3::new(x, y, 0.)))
            .unwrap()
    });
    let uses: Vec<_> = (0..4)
        .map(|i| (line(d, v[i], v[(i + 1) % 4], 0.), Sense::Forward))
        .collect();
    let s = Surface::Plane(Plane::new(
        Frame::new(Point3::new(0., 0., 0.), Vec3::Z, Vec3::X).unwrap(),
    ));
    let loops = d.exact_loops(&s, &[uses], doc).unwrap();
    d.add_face(FaceRecord::new(s, [shell, shell], loops))
        .unwrap();
}
fn put(edge: EdgeId, sense: Sense, from: [f64; 2], dir: [f64; 2], on: [f64; 2]) -> EdgeUse {
    EdgeUse::new(
        edge,
        sense,
        UseGeom::Pcurve {
            curve: Curve2::Line(
                Line2::new(Point2::new(from[0], from[1]), Vec2::new(dir[0], dir[1])).unwrap(),
            ),
            interval: Extent1d::new(on[0], on[1]).unwrap(),
        },
    )
}
/// A square tube, u up from z=-d to 2, v round (period 4); the face is one side's part, `turn` periods on.
/// Its rim edge lies `e` below the rim.
fn rim(turn: f64, dip: f64, e: f64, acc: f64, one: bool) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let other = if one {
        shell
    } else {
        d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap()
    };
    floor(
        &mut d,
        other,
        &doc,
        [[-3., -3.], [3., -3.], [3., 3.], [-3., 3.]],
    );
    let ring = [[1., -1.], [1., 1.], [-1., 1.], [-1., -1.], [1., -1.]];
    let pts = [-dip, 2.]
        .iter()
        .flat_map(|&z| ring.map(|[x, y]| [x, y, z]))
        .collect();
    let net = NurbsSurface::new(
        KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(),
        KnotVector::new(1, vec![0., 0., 1., 2., 3., 4., 4.]).unwrap(),
        Net::new(2, 5, pts).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::V)
    .unwrap();
    let (v0, v1) = (0.25, 0.75);
    let y = |v: f64| -1. + 2. * v;
    let v = [(v0, -dip - e), (v1, -dip - e), (v1, 2.), (v0, 2.)].map(|(v, z)| {
        d.add_vertex(VertexRecord::new(Point3::new(1., y(v), z)))
            .unwrap()
    });
    let k = turn * 4.;
    let es = [0, 1, 2, 3].map(|i| line(&mut d, v[i], v[(i + 1) % 4], acc));
    let uses = vec![
        put(es[0], Sense::Forward, [0., v0 + k], [0., v1 - v0], [0., 1.]),
        put(es[1], Sense::Forward, [0., v1 + k], [1., 0.], [0., 1.]),
        put(es[2], Sense::Forward, [1., v1 + k], [0., v0 - v1], [0., 1.]),
        put(es[3], Sense::Forward, [1., v0 + k], [-1., 0.], [0., 1.]),
    ];
    d.add_face(FaceRecord::new(
        Surface::Nurbs(Arc::new(net)),
        [shell, shell],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}
/// A closed section along y; the face runs over the seam, whose first span dips through z = 0.
fn seam(rolled: bool, scale: f64, acc: f64) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let other = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    floor(
        &mut d,
        other,
        &doc,
        [[-1., -0.5], [1., -0.5], [1., 0.5], [-1., 0.5]],
    );
    let (l, h) = (4e-3 * scale, 5e-4 * scale);
    let dd = 0.3 / 0.7 * h;
    let one = [
        [0., h],
        [l / 5., -dd],
        [l * 0.4, -dd],
        [l * 0.6, -dd],
        [l * 0.8, h],
        [l, h],
        [3., 1.],
        [3., 3.],
        [-3., 3.],
        [-3., 1.],
    ];
    let row = |n: usize| {
        (0..=10 * n)
            .map(|i| one[i % 10])
            .flat_map(|[x, z]| [[x, -1., z], [x, 1., z]])
            .collect::<Vec<_>>()
    };
    let kv = |n: usize| {
        let mut k = vec![0.; 6];
        for i in 1..2 * n {
            k.extend([i as f64 / 2.; 5]);
        }
        k.extend([n as f64; 6]);
        KnotVector::new(5, k).unwrap()
    };
    let v = || KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
    let make = |n: usize| {
        NurbsSurface::new(kv(n), v(), Net::new(10 * n + 1, 2, row(n)).unwrap(), None).unwrap()
    };
    let long = make(2);
    let (u0, u1) = (0.75, 1.75);
    let iso = |t: f64| Curve::Nurbs(Arc::new(long.iso(ParamAxis::V, t).unwrap()));
    let (c0, c1) = (iso(0.), iso(1.));
    let p = |c: &Curve, t: f64| c.point(t);
    let u1 = u1 - 0.125;
    let vs = [p(&c0, u0), p(&c0, u1), p(&c1, u1), p(&c1, u0)]
        .map(|q| d.add_vertex(VertexRecord::new(q)).unwrap());
    let es = [
        curve(&mut d, c0, u0, u1, [vs[0], vs[1]], acc),
        line(&mut d, vs[1], vs[2], acc),
        curve(&mut d, c1, u0, u1, [vs[3], vs[2]], acc),
        line(&mut d, vs[3], vs[0], acc),
    ];
    let uses = vec![
        put(es[0], Sense::Forward, [0., 0.], [1., 0.], [u0, u1]),
        put(es[1], Sense::Forward, [u1, 0.], [0., 1.], [0., 1.]),
        put(es[2], Sense::Reversed, [0., 1.], [1., 0.], [u0, u1]),
        put(es[3], Sense::Forward, [u0, 1.], [0., -1.], [0., 1.]),
    ];
    let s = if rolled {
        make(1).with_period(ParamAxis::U).unwrap()
    } else {
        long.clone()
    };
    d.add_face(FaceRecord::new(
        Surface::Nurbs(Arc::new(s)),
        [shell, shell],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}
/// The box [0,3]^3 with a tetrahedral void from its corner (0,0,3), the void's edge to `b` on the top face.
fn void(drop: f64, nurbs: u8, share: bool) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = d.add_region(true).unwrap();
    let hollow = d.add_region(false).unwrap();
    let [wall, lining] = [0; 2].map(|_| d.add_shell(ShellRecord::new(solid)).unwrap());
    let void = d.add_shell(ShellRecord::new(hollow)).unwrap();
    let mut pts: Vec<Point3> = (0..8)
        .map(|i| {
            Point3::new(
                3. * f64::from(i & 1),
                3. * f64::from(i >> 1 & 1),
                3. * f64::from(i >> 2),
            )
        })
        .collect();
    pts.extend([
        Point3::new(2., 2., 3. - drop),
        Point3::new(1.5, 0.5, 1.5),
        Point3::new(0.5, 1.5, 1.5),
    ]);
    if !share {
        pts.push(Point3::new(0.2, 0.2, 3. - drop));
    }
    let v: Vec<VertexId> = pts
        .iter()
        .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
        .collect();
    let mut kept: std::collections::BTreeMap<(usize, usize), EdgeId> = Default::default();
    let mut face = |ring: &[usize], sides: [ShellId; 2], net: bool| {
        let uses: Vec<_> = (0..ring.len())
            .map(|i| {
                let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
                let key = (a.min(b), a.max(b));
                let e = *kept
                    .entry(key)
                    .or_insert_with(|| line(&mut d, v[key.0], v[key.1], 0.));
                (
                    e,
                    if a < b {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                )
            })
            .collect();
        let (p, q, r) = (pts[ring[0]], pts[ring[1]], pts[ring[2]]);
        let s = Surface::Plane(Plane::new(
            Frame::new(p, (q - p).cross(r - p), q - p).unwrap(),
        ));
        let loops = d.exact_loops(&s, &[uses], &doc).unwrap();
        let id = d.add_face(FaceRecord::new(s, sides, loops)).unwrap();
        (id, net)
    };
    let mut all = Vec::new();
    for r in [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ] {
        all.push(face(&r, [outside, wall], nurbs & 1 != 0));
    }
    let a = if share { 4 } else { 11 };
    // a, b=8, c=9, e=10; fronts outward of the tetrahedron.
    let o = (pts[a] + (pts[8] - pts[a]) * 0.25) + ((pts[9] - pts[a]) + (pts[10] - pts[a])) * 0.25;
    for [i, j, k] in [[a, 8, 9], [a, 8, 10], [a, 9, 10], [8, 9, 10]] {
        let n = (pts[j] - pts[i]).cross(pts[k] - pts[i]);
        let r = if n.dot(pts[i] - o) > 0. {
            [i, j, k]
        } else {
            [j, i, k]
        };
        all.push(face(&r, [lining, void], nurbs & 2 != 0));
    }
    let b = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let images: Vec<_> = all
        .iter()
        .filter(|x| x.1)
        .map(|x| {
            let f = b.face(x.0).unwrap();
            (x.0, f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap())
        })
        .collect();
    let mut d = b.into_draft();
    for (id, n) in images {
        d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(n));
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}
#[test]
fn verdicts_are_printed() {
    for one in [false, true] {
        for turn in [0., 1.] {
            for (dip, e, acc) in [(2.4e-3, 4.9e-3, 5e-3), (2.4e-3, 0., 5e-3), (0.1, 0., 0.)] {
                show(
                    &format!("rim one-shell {one} turn {turn} dip {dip} e {e}"),
                    &rim(turn, dip, e, acc, one),
                );
            }
        }
    }
    for (scale, acc) in [(1., 5e-3), (1., 0.), (2e-3, 0.)] {
        for rolled in [false, true] {
            show(
                &format!("seam rolled {rolled} scale {scale} acc {acc}"),
                &seam(rolled, scale, acc),
            );
        }
    }
    for share in [false, true] {
        for nurbs in 0..4 {
            for drop in [0., 1e-7] {
                show(
                    &format!("void share {share} nurbs {nurbs} drop {drop}"),
                    &void(drop, nurbs, share),
                );
            }
        }
    }
    panic!("printed");
}
