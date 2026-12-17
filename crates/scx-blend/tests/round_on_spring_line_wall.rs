// Written for solidcorex. Apache-2.0.
//! Row PF5130: SolidCraft's `fillets_on_fillets`, one layer of it. A prism 10 high whose far
//! side is one spline (a wave of cubics) meeting the end walls obliquely has
//! that side's top edge rounded by 6. The next layer's sketch is the top face's outline (the
//! round's spring line, taken as a C1 chain of cubics broken at the spring line's own knots,
//! as SolidCraft projects it), extruded 10 up and joined. The concave edge where that wall
//! meets the round is then rounded by 2.
//!
//! The wall is the extrusion of the round's spring line, so along the r 2 round the wall's
//! knot lines and the round's own meet the rails at one station each time; at the oblique
//! end walls the run goes on past the wall's face, which is ruled past its domain (row
//! PF1955). Under `Proofs::Sample` the run is the pin's sampled trace, which steps over these
//! lines; the PF1955 guard sent ruled runs to the certified march, which crosses one line at
//! a time and refused ("a NURBS support's knot line is crossed", SolidCraft g964).
//!
//! **Truth.** The r 2 section is constant: in the plane square to the spring line, with the
//! wall the line `w = 0` above `z = 10` and the r 6 round the circle about `(0, 4)` (`w` toward
//! the round), the ball's centre is 2 from the wall and 8 from the circle's centre:
//! `(2, 4 + sqrt(60))`. The added area `A` is bounded by the wall from `z = 10` to the ball's
//! contact `4 + sqrt(60)`, the ball's arc to its contact with the circle, and the circle's arc
//! back to the spring line (closed form below). The far side is one whole period of a wave
//! between end walls one period's shift apart, so every offset of the spring line between the
//! walls is as long as it is (the period turns by 0), and the added volume is `A L`, `L` the
//! length of the wall's foot (Pappus).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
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

fn frame_at(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The prism on `segs` from `z` to `z + 10`, the free-form pieces from the third to the last
/// but one drawn as one spline (one wall, as SolidCraft's extrusion of a sketch spline).
fn prism(segs: Vec<Segment>, z: f64) -> Brep {
    let joins = vec![
        (0..segs.len())
            .map(|i| i > 2 && i + 1 < segs.len())
            .collect::<Vec<_>>(),
    ];
    let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    with_cx(Proofs::Prove, |cx| {
        scx_make::extrude_joined(
            &region,
            &joins,
            &frame_at(z),
            Span::new(mm(0.0), mm(10.0)),
            cx,
        )
    })
    .unwrap()
    .body
}

/// The far side's edges at `z = 10`: every edge lying at that height that runs along `x`
/// (not up an end wall) with its middle past `y = 15`. The layer's top edges, the round's
/// spring line or the wall's foot on it, each split where its pieces meet tangentially.
fn far_edges(b: &Brep) -> Vec<EdgeId> {
    let es: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let at = |i: u32| curve.point(interval.min() + interval.length() * f64::from(i) / 16.0);
            let mid = at(8);
            (0..=16).all(|i| (at(i).z - 10.0).abs() < 1e-6)
                && mid.y > 15.0
                && (at(0).x - at(16).x).abs() > 1e-6
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!es.is_empty(), "no far edges");
    es
}

/// The first layer: `(30, 0)` to `(60, 0)`, up to `(60, 30)`, the far side back to `(30, 30)`
/// as one spline, and down to the start. The far side is one period of a wave of cubics
/// between `y = 28.5` and `31.5` with level tangents at each (curvature radius at least 12.5,
/// past the round's 6 and the r 2 ball's offset), cut by the end walls at the middles of two
/// falling pieces, where it runs at a slope of 0.3 (the halves by de Casteljau): a rising
/// piece between them. Its far top edge rounded by 6.
fn first_layer() -> Brep {
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(30.0, 0.0), p(60.0, 0.0)),
        Segment::line(p(60.0, 0.0), p(60.0, 30.0)),
        Segment::cubic(p(60.0, 30.0), p(57.5, 29.25), p(55.0, 28.5), p(52.5, 28.5)),
        Segment::cubic(p(52.5, 28.5), p(47.5, 28.5), p(42.5, 31.5), p(37.5, 31.5)),
        Segment::cubic(p(37.5, 31.5), p(35.0, 31.5), p(32.5, 30.75), p(30.0, 30.0)),
        Segment::line(p(30.0, 30.0), p(30.0, 0.0)),
    ];
    let sharp = prism(segs, 0.0);
    let ask = BlendAsk {
        edges: far_edges(&sharp),
        size: Size::Radius(mm(6.0)),
        section: Section::Circle,
    };
    with_cx(Proofs::Sample, |cx| scx_blend::blend(&sharp, &[ask], cx))
        .unwrap()
        .done
        .body
}

/// The round's spring line on the top face: NURBS edges at `z = 10`, from `x = 60` to `x = 0`.
fn spring_line(b: &Brep) -> Vec<(std::sync::Arc<scx_nurbs::NurbsCurve<3>>, f64, f64)> {
    far_edges(b)
        .into_iter()
        .map(|e| {
            let edge = b.edge(e).unwrap();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                panic!("spring line {e:?} has no curve");
            };
            let Curve::Nurbs(n) = curve else {
                panic!("spring line {e:?} is not a NURBS: {curve:?}");
            };
            (n.clone(), interval.min(), interval.max())
        })
        .collect()
}

/// The second layer's profile: the spring line as C1 cubics broken at its own knots (each
/// piece's Hermite cubic, the projection SolidCraft makes), and the lines round the rest of
/// the top face. Also the foot's length.
fn second_layer(b: &Brep) -> (Brep, f64) {
    let mut pieces = Vec::new();
    for (n, lo, hi) in spring_line(b) {
        let mut ts: Vec<f64> = n
            .knot_vector()
            .breakpoints()
            .map(|(k, _)| k)
            .filter(|k| *k > lo && *k < hi)
            .collect();
        ts.insert(0, lo);
        ts.push(hi);
        let at = |t: f64| {
            let j = Curve::Nurbs(n.clone()).jet::<1>(t, Approach::Above);
            (Point2::new(j.point.x, j.point.y), [j.d[0].x, j.d[0].y])
        };
        let mut run = Vec::new();
        for w in ts.windows(2) {
            let (h, (p0, d0), (p1, d1)) = (w[1] - w[0], at(w[0]), at(w[1]));
            run.push(Segment::Cubic {
                start: p0,
                c1: Point2::new(p0.x + d0[0] * h / 3.0, p0.y + d0[1] * h / 3.0),
                c2: Point2::new(p1.x - d1[0] * h / 3.0, p1.y - d1[1] * h / 3.0),
                end: p1,
            });
        }
        // the profile runs counter-clockwise: the spring line from x = 60 to x = 0
        if at(lo).0.x < at(hi).0.x {
            run = run.into_iter().rev().map(|s| s.reversed()).collect();
        }
        pieces.extend(run);
    }
    // the edges in order of x, falling; each edge's pieces already run that way
    let mut runs: Vec<Vec<Segment>> = Vec::new();
    for s in pieces {
        match runs.last_mut() {
            Some(r) if (r.last().unwrap().end() - s.start()).length() < 1e-9 => r.push(s),
            _ => runs.push(vec![s]),
        }
    }
    runs.sort_by(|a, b| b[0].start().x.total_cmp(&a[0].start().x));
    let pieces: Vec<Segment> = runs.into_iter().flatten().collect();
    let (start, end) = (pieces[0].start(), pieces[pieces.len() - 1].end());
    let p = Point2::new;
    let mut segs = vec![
        Segment::line(p(30.0, 0.0), p(60.0, 0.0)),
        Segment::line(p(60.0, 0.0), start),
    ];
    segs.extend(pieces);
    segs.push(Segment::line(end, p(30.0, 0.0)));
    // the foot's length, by Gauss-Legendre over each piece
    let gl = [
        (-0.906_179_845_938_664, 0.236_926_885_056_189),
        (-0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.0, 0.568_888_888_888_889),
        (0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.906_179_845_938_664, 0.236_926_885_056_189),
    ];
    let mut length = 0.0;
    for s in &segs {
        let Segment::Cubic { start, c1, c2, end } = *s else {
            continue;
        };
        for sub in 0..64 {
            for (x, w) in gl {
                let s = (f64::from(sub) + 0.5 * (x + 1.0)) / 64.0;
                let u = 1.0 - s;
                let d = [
                    3.0 * (u * u * (c1.x - start.x)
                        + 2.0 * u * s * (c2.x - c1.x)
                        + s * s * (end.x - c2.x)),
                    3.0 * (u * u * (c1.y - start.y)
                        + 2.0 * u * s * (c2.y - c1.y)
                        + s * s * (end.y - c2.y)),
                ];
                length += 0.5 * w / 64.0 * fmath::hypot(d[0], d[1]);
            }
        }
    }
    (prism(segs, 10.0), length)
}

/// The r 2 section's area (module docs): the triangle of the spring line, the wall's contact
/// and the ball's contact with the round, less the ball's segment and the round's segment
/// over their chords (each arc bows into the triangle). 0.56149 (SolidCraft's estimate
/// 0.5615).
fn section_area() -> f64 {
    let (r, big) = (2.0_f64, 6.0_f64);
    // in (w, z): the round's circle about (0, 4), the ball about (2, zc)
    let zc = 4.0 + (fmath::powi(big + r, 2) - r * r).sqrt();
    let k = big / (big + r);
    let (qx, qz) = (r * k, 4.0 + (zc - 4.0) * k);
    let triangle = 0.5 * qx * (zc - 10.0);
    let segment = |rad: f64, chord: f64| {
        let a = 2.0 * fmath::asin(0.5 * chord / rad);
        0.5 * rad * rad * (a - fmath::sin(a))
    };
    triangle - segment(r, fmath::hypot(qx, qz - zc)) - segment(big, fmath::hypot(qx, qz - 10.0))
}

#[test]
fn a_round_where_a_wall_stands_on_a_rounds_spring_line_is_built_under_sample() {
    let first = first_layer();
    let (second, foot) = second_layer(&first);
    let body = with_cx(Proofs::Sample, |cx| {
        scx_boolean::boolean(&first, &second, scx_boolean::BooleanOp::Union, cx)
    })
    .unwrap()
    .body;
    let ask = BlendAsk {
        edges: far_edges(&body),
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let got = with_cx(Proofs::Sample, |cx| {
        blend_with(&body, &[ask], &BlendOptions::default(), cx)
    })
    .unwrap_or_else(|e| panic!("the r 2 round refused: {e}"))
    .done
    .body;
    let class = with_cx(Proofs::Sample, |cx| {
        scx_check::check(&got, cx, Scope::Full).unwrap().class
    });
    assert_eq!(class, Class::Solid);
    let added = vol(&got) - vol(&body);
    let want = section_area() * foot;
    // 5e-4 mm3: the round under it and the r 2 rails are sampled, and the second layer's
    // wall is the spring line's fit, not its exact offset. Read 2.0e-4 low on 12-17 over one
    // period and over two alike (so at the oblique ends); a lost or doubled stretch of round
    // is off by whole mm3
    assert!(
        (added - want).abs() <= 5e-4,
        "added {added} vs A L {want} (A {}, L {foot})",
        section_area()
    );
}
