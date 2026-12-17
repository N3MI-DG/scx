// Written for solidcorex. Apache-2.0.
//! Row `PF5177`: the setback corner where three concave rounds meet at the saddle vertex of
//! three boxes (three_square).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let doc = Document::default();
    let c = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ]
    .map(|[x, y]| Point2::new(x, y));
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(lo[2]), mm(hi[2])),
        &doc,
    )
    .unwrap()
    .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The three boxes' union, 50000 mm^3.
fn three_square() -> Brep {
    let a = block([0.0, 0.0, 0.0], [25.0, 25.0, 20.0]);
    let b = block([25.0, 0.0, 0.0], [50.0, 25.0, 40.0]);
    let c = block([25.0, 25.0, 0.0], [50.0, 50.0, 20.0]);
    union(&union(&a, &b), &c)
}

/// The edge from `a` to `b` (either way).
fn edge(body: &Brep, a: Point3, b: Point3) -> EdgeId {
    let near = |x: Point3, y: Point3| (x - y).length() < 1e-9;
    body.edges()
        .find(|e| {
            let [s, t] = [e.start().point(), e.end().point()];
            (near(s, a) && near(t, b)) || (near(s, b) && near(t, a))
        })
        .map_or_else(|| panic!("no edge {a:?} {b:?}"), scx_brep::Edge::id)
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

/// Faces, edges with a curve, vertices.
fn counts(b: &Brep) -> [usize; 3] {
    [
        b.faces().count(),
        b.edges()
            .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
            .count(),
        b.vertices().count(),
    ]
}

/// The body passes scx's own Full check with no finding.
fn assert_clean(b: &Brep, name: &str) {
    with_cx(|cx| {
        let r = scx_check::check(b, cx, Scope::Full).unwrap();
        assert_eq!(r.class, Class::Solid, "{name}");
        assert!(r.list.is_empty(), "{name}: {:?}", r.list);
    });
}

/// The three concave edges at the saddle vertex, each with its length.
fn concave(body: &Brep) -> [(&'static str, EdgeId, f64); 3] {
    let at = p(25.0, 25.0, 20.0);
    [
        ("V", edge(body, p(25.0, 25.0, 0.0), at), 20.0),
        ("Y", edge(body, p(25.0, 0.0, 20.0), at), 25.0),
        ("X", edge(body, p(50.0, 25.0, 20.0), at), 25.0),
    ]
}

#[test]
#[ignore = "PF5177 design probe; ruling pending"]
fn probe_all_three() {
    let body = three_square();
    for r in [1.0, 2.0, 3.0] {
        let asks: Vec<BlendAsk> = concave(&body)
            .iter()
            .map(|&(_, e, _)| BlendAsk {
                edges: vec![e],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            })
            .collect();
        match with_cx(|cx| blend(&body, &asks, cx)) {
            Ok(d) => {
                let b = d.done.body;
                eprintln!("r={r}: built {:?} vol {:.6}", counts(&b), vol(&b));
                seams(&b);
                with_cx(|cx| {
                    let rep = scx_check::check(&b, cx, Scope::Full).unwrap();
                    eprintln!("  check {:?} {:?}", rep.class, rep.list);
                });
            }
            Err(e) => eprintln!("r={r}: refused {} {e}", e.name()),
        }
    }
}

fn kind(s: &scx_surface::Surface) -> &'static str {
    match s {
        scx_surface::Surface::Nurbs(_) => "N",
        scx_surface::Surface::Plane(_) => "P",
        scx_surface::Surface::Cylinder(_) => "C",
        _ => "?",
    }
}

/// Each edge beside a NURBS face: its faces' kinds and the angle (degrees) between their
/// normals at 15 stations inside it, largest and at each end station.
fn seams(body: &Brep) {
    use scx_nurbs::Approach;
    for e in body.edges() {
        let faces: Vec<_> = body
            .faces()
            .filter(|f| f.uses().any(|u| u.record().edge == e.id()))
            .map(|f| f.surface().clone())
            .collect();
        let [s0, s1] = faces.as_slice() else { continue };
        if kind(s0) != "N" && kind(s1) != "N" {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let mut angles = Vec::new();
        for k in 1..16 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 16.0;
            let p = curve.point(t);
            let normal = |s: &scx_surface::Surface| {
                let foot = s
                    .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
                let uv = foot.foot().at;
                s.normal(uv, [Approach::Above; 2]).unwrap().as_vec()
            };
            let (n0, n1) = (normal(s0), normal(s1));
            angles
                .push(scx_num::fmath::atan2(n0.cross(n1).length(), n0.dot(n1).abs()).to_degrees());
        }
        let a = curve.point(interval.min());
        let b = curve.point(interval.max());
        let big = angles.iter().fold(0.0f64, |m, x| m.max(*x));
        eprintln!(
            "  {}{} max {:7.3} ends {:7.3} {:7.3}  [{:.3} {:.3} {:.3}]->[{:.3} {:.3} {:.3}]",
            kind(s0),
            kind(s1),
            big,
            angles[0],
            angles[14],
            a.x,
            a.y,
            a.z,
            b.x,
            b.y,
            b.z
        );
    }
}

/// A Bezier (rational with `w`) over [0, 1].
fn bez(points: &[Point3], w: Option<Vec<f64>>) -> scx_make::PatchSide {
    let deg = points.len() - 1;
    let mut knots = vec![0.0; deg + 1];
    knots.resize(2 * (deg + 1), 1.0);
    let k = scx_nurbs::KnotVector::new(deg, knots).unwrap();
    let c =
        scx_nurbs::NurbsCurve::new(k, points.iter().map(|p| p.to_array()).collect(), w).unwrap();
    scx_make::PatchSide::new(
        scx_curve::Curve::Nurbs(std::sync::Arc::new(c)),
        scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The 9-sided hole of three_square at r, setbacks d and s on the sharp edges: each sharp
/// edge's spring split at C* into two halves, each on its own face; `cusp` puts their middle
/// control at K (tangent to the edge at C*), else halfway to K (an angle at C*).
#[allow(clippy::too_many_lines)]
fn nine(
    r: f64,
    d: f64,
    s: f64,
    cusp: bool,
) -> (
    Vec<scx_make::PatchSide>,
    Vec<scx_make::Neighbour>,
    Vec<String>,
) {
    use scx_make::Neighbour;
    use scx_num::vector3d::Vec3;
    let w = Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]);
    let plane = |x: f64, y: f64, z: f64| Neighbour::Plane {
        normal: Vec3::new(x, y, z),
    };
    let mid = |pp: Point3, k: Point3| {
        if cusp {
            k
        } else {
            p((pp.x + k.x) / 2.0, (pp.y + k.y) / 2.0, (pp.z + k.z) / 2.0)
        }
    };
    let mut sides = Vec::new();
    let mut nb = Vec::new();
    let mut names = Vec::new();
    // V
    let (v0, v1) = (p(25.0 - r, 25.0, 20.0 - d), p(25.0, 25.0 + r, 20.0 - d));
    sides.push(bez(&[v0, p(25.0, 25.0, 20.0 - d), v1], w.clone()));
    nb.push(Neighbour::Cylinder {
        origin: p(25.0 - r, 25.0 + r, 20.0 - d),
        axis: Vec3::new(0.0, 0.0, 1.0),
    });
    names.push("V".into());
    // Cy: C-x half, C-top half
    let (k, cs) = (p(25.0, 25.0 + r, 20.0), p(25.0, 25.0 + s, 20.0));
    let x0 = p(25.0 + d, 25.0 + r, 20.0);
    sides.push(bez(&[v1, mid(v1, k), cs], None));
    nb.push(plane(1.0, 0.0, 0.0));
    names.push("Cx".into());
    sides.push(bez(&[cs, mid(x0, k), x0], None));
    nb.push(plane(0.0, 0.0, 1.0));
    names.push("Ctop".into());
    // X
    let x1 = p(25.0 + d, 25.0, 20.0 + r);
    sides.push(bez(&[x0, p(25.0 + d, 25.0, 20.0), x1], w.clone()));
    nb.push(Neighbour::Cylinder {
        origin: p(25.0 + d, 25.0 + r, 20.0 + r),
        axis: Vec3::new(1.0, 0.0, 0.0),
    });
    names.push("X".into());
    // Bz: B-y half, B-x half
    let (k, cs) = (p(25.0, 25.0, 20.0 + r), p(25.0, 25.0, 20.0 + s));
    let y0 = p(25.0, 25.0 - d, 20.0 + r);
    sides.push(bez(&[x1, mid(x1, k), cs], None));
    nb.push(plane(0.0, 1.0, 0.0));
    names.push("By".into());
    sides.push(bez(&[cs, mid(y0, k), y0], None));
    nb.push(plane(1.0, 0.0, 0.0));
    names.push("Bx".into());
    // Y
    let y1 = p(25.0 - r, 25.0 - d, 20.0);
    sides.push(bez(&[y0, p(25.0, 25.0 - d, 20.0), y1], w));
    nb.push(Neighbour::Cylinder {
        origin: p(25.0 - r, 25.0 - d, 20.0 + r),
        axis: Vec3::new(0.0, 1.0, 0.0),
    });
    names.push("Y".into());
    // Ax: A-top half, A-y half
    let (k, cs) = (p(25.0 - r, 25.0, 20.0), p(25.0 - s, 25.0, 20.0));
    sides.push(bez(&[y1, mid(y1, k), cs], None));
    nb.push(plane(0.0, 0.0, 1.0));
    names.push("Atop".into());
    sides.push(bez(&[cs, mid(v0, k), v0], None));
    nb.push(plane(0.0, 1.0, 0.0));
    names.push("Ay".into());
    (sides, nb, names)
}

#[test]
#[ignore = "PF5177 design probe; ruling pending"]
fn probe_nine_sided() {
    for cusp in [false, true] {
        for r in [1.0, 2.0] {
            let (sides, nb, _names) = nine(r, 1.5 * r, 1.5 * r, cusp);
            match with_cx(|cx| scx_make::n_sided_tangent(&sides, &nb, cx)) {
                Ok(m) => {
                    eprintln!("cusp={cusp} r={r}: built {} faces", m.body.faces().count());
                    for (o, n) in m.faces.outer.iter().zip(&_names) {
                        let deg = match o.tangency {
                            scx_make::Tangency::Within { angle } => {
                                format!("within {:.4}", angle.to_degrees())
                            }
                            scx_make::Tangency::Unproven { sampled } => {
                                format!("UNPROVEN sampled {:.3}", sampled.to_degrees())
                            }
                        };
                        eprintln!("  outer {n}: {deg} flipped {}", o.flipped);
                    }
                    seams(&m.body);
                }
                Err(e) => eprintln!("cusp={cusp} r={r}: refused {e:?}"),
            }
        }
    }
}

/// Dumps the corner's edges and the fill's iso-lines near the vertex (for pictures) to the
/// file in `SETBACK_DUMP`, and prints the fill's deepest point inside each round's envelope.
#[test]
#[ignore = "PF5177 design probe; ruling pending"]
fn probe_dump() {
    use std::fmt::Write as _;
    let Ok(path) = std::env::var("SETBACK_DUMP") else {
        return;
    };
    let body = three_square();
    let mut out = String::new();
    for r in [1.0, 2.0, 3.0] {
        let d = 1.5 * r;
        let asks: Vec<BlendAsk> = concave(&body)
            .iter()
            .map(|&(_, e, _)| BlendAsk {
                edges: vec![e],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            })
            .collect();
        let b = with_cx(|cx| blend(&body, &asks, cx)).unwrap().done.body;
        let near = |q: Point3| (q - p(25.0, 25.0, 20.0)).length() < 4.0 * r;
        for e in b.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let pts: Vec<Point3> = (0..=40)
                .map(|k| {
                    curve.point(
                        interval.min() + (interval.max() - interval.min()) * f64::from(k) / 40.0,
                    )
                })
                .collect();
            if !pts.iter().any(|q| near(*q)) {
                continue;
            }
            let kinds: String = b
                .faces()
                .filter(|f| f.uses().any(|u| u.record().edge == e.id()))
                .map(|f| kind(f.surface()))
                .collect();
            write!(out, "{r} edge {kinds}").unwrap();
            for q in &pts {
                write!(out, " {:.6},{:.6},{:.6}", q.x, q.y, q.z).unwrap();
            }
            out.push('\n');
        }
        // the fill's iso-lines, and its depth inside each round's envelope (the round run on
        // to the vertex planes)
        let mut deepest = [0.0f64; 3];
        let mut where_ = [Point3::new(0.0, 0.0, 0.0); 3];
        for f in b.faces() {
            let s = f.surface();
            if kind(s) != "N" {
                continue;
            }
            let dom = s.domain();
            let (
                scx_num::domain::ParamDomain::Bounded(du),
                scx_num::domain::ParamDomain::Bounded(dv),
            ) = (dom.u, dom.v)
            else {
                continue;
            };
            let at = |a: f64, c: f64| {
                s.point(Point2::new(
                    du.min() + (du.max() - du.min()) * a,
                    dv.min() + (dv.max() - dv.min()) * c,
                ))
            };
            for k in 0..=6 {
                let a = f64::from(k) / 6.0;
                for (tag, line) in [
                    (
                        "isou",
                        (0..=30)
                            .map(|j| at(a, f64::from(j) / 30.0))
                            .collect::<Vec<_>>(),
                    ),
                    (
                        "isov",
                        (0..=30).map(|j| at(f64::from(j) / 30.0, a)).collect(),
                    ),
                ] {
                    write!(out, "{r} {tag}").unwrap();
                    for q in &line {
                        write!(out, " {:.6},{:.6},{:.6}", q.x, q.y, q.z).unwrap();
                    }
                    out.push('\n');
                }
            }
            for i in 0..=60 {
                for j in 0..=60 {
                    let q = at(f64::from(i) / 60.0, f64::from(j) / 60.0);
                    let tol = 1e-9;
                    // V: column x in [25-r,25], y in [25,25+r], z in [20-d,20]
                    if q.x >= 25.0 - r - tol
                        && q.x <= 25.0 + tol
                        && q.y >= 25.0 - tol
                        && q.y <= 25.0 + r + tol
                        && q.z >= 20.0 - d - tol
                        && q.z <= 20.0 + tol
                    {
                        let pen =
                            (((q.x - (25.0 - r)).hypot(q.y - (25.0 + r))) - r).min(20.0 - q.z);
                        if pen > deepest[0] {
                            deepest[0] = pen;
                            where_[0] = q;
                        }
                    }
                    // X: y in [25,25+r], z in [20,20+r], x in [25,25+d]
                    if q.y >= 25.0 - tol
                        && q.y <= 25.0 + r + tol
                        && q.z >= 20.0 - tol
                        && q.z <= 20.0 + r + tol
                        && q.x >= 25.0 - tol
                        && q.x <= 25.0 + d + tol
                    {
                        let pen =
                            (((q.y - (25.0 + r)).hypot(q.z - (20.0 + r))) - r).min(q.x - 25.0);
                        if pen > deepest[1] {
                            deepest[1] = pen;
                            where_[1] = q;
                        }
                    }
                    // Y: x in [25-r,25], z in [20,20+r], y in [25-d,25]
                    if q.x >= 25.0 - r - tol
                        && q.x <= 25.0 + tol
                        && q.z >= 20.0 - tol
                        && q.z <= 20.0 + r + tol
                        && q.y >= 25.0 - d - tol
                        && q.y <= 25.0 + tol
                    {
                        let pen =
                            (((q.x - (25.0 - r)).hypot(q.z - (20.0 + r))) - r).min(25.0 - q.y);
                        if pen > deepest[2] {
                            deepest[2] = pen;
                            where_[2] = q;
                        }
                    }
                }
            }
        }
        let v = vol(&b);
        let corner = v - 50_000.0 - (1.0 - core::f64::consts::PI / 4.0) * r * r * (70.0 - 3.0 * d);
        eprintln!(
            "r={r} counts {:?} vol {v:.9} corner/r^3 {:.9} deepest/r V {:.2e} X {:.2e} Y {:.2e}",
            counts(&b),
            corner / (r * r * r),
            deepest[0] / r,
            deepest[1] / r,
            deepest[2] / r
        );
        eprintln!("  deepest at {:?}", where_);
        writeln!(out, "{r} vol {v:.9}").unwrap();
    }
    std::fs::write(path, out).unwrap();
}
