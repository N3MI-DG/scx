// Written for solidcorex. Apache-2.0.
//! The wireframe of the MK2 primitives and the block (research 72 TS1): each polyline runs
//! from its start vertex's index to its end vertex's, each sample lies on every adjacent
//! face through that face's pcurve at the same parameter, each circle edge holds the chord
//! against the exact circle with the closed-form count, and the result is a function of the
//! body alone. Spec, budget and stop refusals.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeShape, UseGeom};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_tess::{
    CurveSampleError, Mesh, TessError, TessRefusal, TessSpec, sample_curve, sample_edge,
    sample_edge_curve, wireframe,
};
use scx_testkit::bodies::made::{block, cone, cylinder, sphere, torus};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A frame turned off every world axis, at `o`.
fn tilted(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap()
}

/// Each primitive, at the origin and tilted off it.
fn bodies() -> Vec<(String, Brep)> {
    let doc = Document::default();
    let mut out = Vec::new();
    for (place, f) in [("at", at([0.0; 3])), ("tilted", tilted([40.0, -25.0, 7.0]))] {
        let mut add = |name: &str, body: Brep| out.push((format!("{name} {place}"), body));
        add(
            "block",
            block(&f, [mm(10.0), mm(20.0), mm(30.0)], &doc)
                .unwrap()
                .body,
        );
        add(
            "cylinder",
            cylinder(&f, mm(10.0), mm(20.0), &doc).unwrap().body,
        );
        add(
            "cone",
            cone(&f, [mm(10.0), mm(4.0)], mm(15.0), &doc).unwrap().body,
        );
        add(
            "apex cone",
            cone(&f, [mm(6.0), mm(0.0)], mm(9.0), &doc).unwrap().body,
        );
        add("sphere", sphere(&f, mm(7.0), &doc).unwrap().body);
        add("torus", torus(&f, mm(12.0), mm(3.0), &doc).unwrap().body);
    }
    out
}

fn spec(chord: f64) -> TessSpec {
    TessSpec::new(mm(chord), Resolution::DEFAULT).unwrap()
}

fn wire(body: &Brep, spec: &TessSpec) -> Result<Mesh, TessError> {
    wireframe(body, spec, &mut Budget::unlimited(), &Stop::new())
}

#[test]
fn polylines_run_from_their_start_vertex_to_their_end_vertex() {
    for (name, body) in bodies() {
        let mesh = wire(&body, &spec(0.01)).unwrap();
        assert_eq!(mesh.edges.len(), body.edges().len(), "{name}");
        assert!(
            mesh.triangles.is_empty() && mesh.face_of.is_empty(),
            "{name}"
        );
        for (line, e) in mesh.edges.iter().zip(body.edges()) {
            assert_eq!(line.edge, scx_tess::edge_index(e.id()), "{name}");
            let (first, last) = (line.points[0], *line.points.last().unwrap());
            assert_eq!(mesh.positions[first as usize], e.start().point(), "{name}");
            assert_eq!(mesh.positions[last as usize], e.end().point(), "{name}");
            let [s, t] = e.ends();
            assert_eq!(
                s == t,
                first == last,
                "{name} {}: a closed edge closes",
                e.id()
            );
            match e.shape() {
                EdgeShape::Collapsed => assert_eq!(line.points, vec![first, first], "{name}"),
                EdgeShape::Curve { .. } => {
                    assert!(line.points.len() >= 2, "{name}");
                    // Interior samples are the edge's own, each once.
                    let inner = &line.points[1..line.points.len() - 1];
                    assert!(inner.windows(2).all(|w| w[1] == w[0] + 1), "{name}");
                }
            }
        }
        // Every position is a vertex or one edge's sample.
        let named = mesh
            .edges
            .iter()
            .map(|l| l.points.len().saturating_sub(2))
            .sum::<usize>();
        assert_eq!(
            mesh.positions.len(),
            body.vertices().len() + named,
            "{name}"
        );
    }
}

#[test]
fn samples_lie_on_every_adjacent_face_through_its_pcurve() {
    let zone = Resolution::DEFAULT.zone().mm();
    for (name, body) in bodies() {
        for e in body.edges() {
            let s = sample_edge(e, &spec(0.01), &mut Budget::unlimited(), &Stop::new()).unwrap();
            for u in e.uses() {
                let UseGeom::Pcurve { curve, .. } = u.geom() else {
                    continue;
                };
                let surface = u.face().surface();
                for (&t, &p) in s.params().iter().zip(s.points()) {
                    let off = surface.point(curve.point(t)).distance(p);
                    assert!(off <= zone, "{name} {} at {t}: {off}", e.id());
                }
            }
        }
    }
}

/// The circle edges' closed-form counts at chord 0.01 mm, from `n = ceil(span / step)` with
/// `step = min(pi/2, 4 asin(sqrt(c / 2r)), L_f / r)`, `L_f = 0.8 sqrt(3) sqrt(c (2 rho - c))`
/// for the least radius of curvature `rho` of an adjacent face (none for a plane, cylinder or
/// cone; 7 for the sphere; 3 for the torus), at least 3 for a closed edge, raised to the pin's
/// halvings, four times the least power of two not below `n / 4` (PF4652): 71, 45, 55 and 43
/// are 128, 64, 64 and 64; the torus's 278 and 56 are 512 and 64.
#[test]
fn circle_edges_hold_the_chord_against_the_exact_circle_at_the_pins_halving_count() {
    let c = 0.01;
    for (name, body) in bodies() {
        let mesh = wire(&body, &spec(c)).unwrap();
        for (line, e) in mesh.edges.iter().zip(body.edges()) {
            let EdgeShape::Curve {
                curve: Curve::Circle(circle),
                ..
            } = e.shape()
            else {
                continue;
            };
            let (o, r) = (circle.frame().origin(), circle.radius().mm());
            let poly: Vec<Point3> = line
                .points
                .iter()
                .map(|&i| mesh.positions[i as usize])
                .collect();
            for p in &poly {
                assert!(
                    (p.distance(o) - r).abs() <= 1e-9 * r,
                    "{name}: off the circle"
                );
            }
            // A chord's farthest point from its arc is its midpoint's radial gap.
            let gap = poly
                .windows(2)
                .map(|w| {
                    let m = Point3::new(
                        0.5 * (w[0].x + w[1].x),
                        0.5 * (w[0].y + w[1].y),
                        0.5 * (w[0].z + w[1].z),
                    );
                    r - m.distance(o)
                })
                .fold(0.0, f64::max);
            assert!(
                gap <= line.chord.mm() * (1.0 + 1e-9) + 1e-12,
                "{name}: {gap}"
            );
            assert!(line.chord.mm() <= c, "{name}");
            let segments = line.points.len() - 1;
            let expected = match (name.split(' ').next().unwrap(), r) {
                ("cylinder" | "cone", 10.0) => 128,
                ("cone", 4.0) => 64,
                ("apex", 6.0) => 64,
                ("sphere", 7.0) => 64,
                ("torus", 15.0) => 512,
                ("torus", 3.0) => 64,
                other => panic!("{name}: no expected count for {other:?}"),
            };
            assert_eq!(segments, expected, "{name} r {r}");
        }
    }
}

#[test]
fn the_wireframe_is_a_function_of_the_body() {
    for (name, body) in bodies() {
        let a = wire(&body, &spec(0.003)).unwrap();
        let b = wire(&body.clone(), &spec(0.003)).unwrap();
        assert_eq!(a, b, "{name}");
        let bits = |m: &Mesh| {
            m.positions
                .iter()
                .flat_map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
                .collect::<Vec<_>>()
        };
        assert_eq!(bits(&a), bits(&b), "{name}");
    }
}

#[test]
fn a_finer_chord_never_gives_fewer_points() {
    for (name, body) in bodies() {
        let mut last = 0;
        for c in [0.1, 0.03, 0.01, 0.003] {
            let n = wire(&body, &spec(c)).unwrap().positions.len();
            assert!(n >= last, "{name} at {c}: {n} < {last}");
            last = n;
        }
    }
}

#[test]
fn the_spec_refuses_what_proves_nothing() {
    let res = Resolution::DEFAULT;
    let zone = res.zone();
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY, zone.mm()] {
        let e = TessSpec::new(mm(bad), res).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Refused, "{bad}");
        assert_eq!(e.name(), "chord");
    }
    for bad in [0.0, -0.1, f64::NAN, f64::INFINITY] {
        let e = spec(0.01).with_angle(bad).unwrap_err();
        assert_eq!(e.name(), "angle", "{bad}");
        let e = spec(0.01).with_edge_length(mm(bad)).unwrap_err();
        assert_eq!(e.name(), "edge_length", "{bad}");
    }
    let s = spec(0.01)
        .with_angle(0.2)
        .unwrap()
        .with_edge_length(mm(2.0))
        .unwrap();
    assert_eq!(
        (s.chord(), s.angle(), s.edge_length()),
        (mm(0.01), Some(0.2), Some(mm(2.0)))
    );
}

#[test]
fn a_body_of_another_resolution_is_refused() {
    let doc = Document::default();
    let body = cylinder(&at([0.0; 3]), mm(10.0), mm(20.0), &doc)
        .unwrap()
        .body;
    let other = Resolution::new(mm(1e-4)).unwrap();
    let e = wire(&body, &TessSpec::new(mm(0.01), other).unwrap()).unwrap_err();
    assert!(
        matches!(e, TessError::Refused(TessRefusal::Resolution { .. })),
        "{e}"
    );
}

#[test]
fn angle_and_edge_length_bounds_refine_the_count() {
    let doc = Document::default();
    let body = cylinder(&at([0.0; 3]), mm(10.0), mm(20.0), &doc)
        .unwrap()
        .body;
    let count = |s: &TessSpec| wire(&body, s).unwrap().positions.len();
    let plain = count(&spec(0.5));
    // 2 pi / 0.1 rad: 63 segments a circle, 64 by the pin's halvings (PF4652).
    let turned = count(&spec(0.5).with_angle(0.1).unwrap());
    // A 20 mm seam in 1 mm pieces, and 2 pi 10 / 1 mm: 63 a circle, so 64.
    let short = count(&spec(0.5).with_edge_length(mm(1.0)).unwrap());
    assert!(plain < turned && plain < short, "{plain} {turned} {short}");
    assert_eq!(turned, 2 + 2 * 63);
    assert_eq!(short, 2 + 2 * 63 + 19);
}

#[test]
fn an_empty_budget_or_a_set_stop_ends_the_wireframe() {
    let doc = Document::default();
    let body = torus(&at([0.0; 3]), mm(12.0), mm(3.0), &doc).unwrap().body;
    let e = wireframe(&body, &spec(0.01), &mut Budget::new(100), &Stop::new()).unwrap_err();
    assert_eq!(e, TessError::Exhausted { limit: 100 });
    let stop = Stop::new();
    stop.set();
    let e = wireframe(&body, &spec(0.01), &mut Budget::unlimited(), &stop).unwrap_err();
    assert_eq!(e, TessError::Cancelled);
    // The budget is one unit a segment: the torus's two circles, 278 and 56 by the closed
    // form, 512 and 64 by the pin's halvings (PF4652).
    let mut b = Budget::unlimited();
    wireframe(&body, &spec(0.01), &mut b, &Stop::new()).unwrap();
    assert_eq!(b.used(), 512 + 64);
}

/// `sample_edge_curve` (the pin's `curve_points`, PF2886): the edge's curve alone, by the same
/// rules. Every point lies on the curve at its parameter, inside the edge's interval in order,
/// each circle chord sags within the stated chord (the pin's quarter-circle test, on the
/// primitives' circles), and where no adjacent face asks for more (a plane, a cylinder, a
/// cone) the samples are `sample_edge`'s to the bit, at a chord alone and under the display
/// angle.
#[test]
fn curve_samples_lie_on_the_curve_and_are_the_edge_samples_where_no_face_asks_more() {
    let stop = Stop::new();
    for (name, body) in bodies() {
        let quiet = !(name.starts_with("sphere") || name.starts_with("torus"));
        for asked in [
            spec(0.1),
            spec(0.01),
            spec(0.001),
            spec(0.05).with_angle(scx_tess::DISPLAY_ANGLE).unwrap(),
        ] {
            for e in body.edges() {
                let s =
                    sample_edge_curve(e, &asked, Proofs::Prove, &mut Budget::unlimited(), &stop)
                        .unwrap();
                let w = sample_edge(e, &asked, &mut Budget::unlimited(), &stop).unwrap();
                assert!(s.chord() <= asked.chord(), "{name}: {:?}", s.chord());
                assert!(s.segments() <= w.segments(), "{name} {}", e.id());
                if quiet {
                    assert_eq!(s.params(), w.params(), "{name} {}", e.id());
                    assert_eq!(s.points(), w.points(), "{name} {}", e.id());
                    assert_eq!(s.chord(), w.chord(), "{name} {}", e.id());
                }
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    assert!(s.points().is_empty(), "{name}");
                    continue;
                };
                let (lo, hi) = (interval.min(), interval.max());
                assert!(s.params().windows(2).all(|p| p[0] < p[1]), "{name}");
                for (&t, &p) in s.params().iter().zip(s.points()) {
                    assert!(lo < t && t < hi, "{name}: {t} outside [{lo}, {hi}]");
                    assert_eq!(curve.point(t), p, "{name} at {t}");
                }
                if let Curve::Circle(circle) = curve {
                    let (o, r) = (circle.frame().origin(), circle.radius().mm());
                    let mut poly = vec![e.start().point()];
                    poly.extend_from_slice(s.points());
                    poly.push(e.end().point());
                    for w in poly.windows(2) {
                        let m = Point3::new(
                            0.5 * (w[0].x + w[1].x),
                            0.5 * (w[0].y + w[1].y),
                            0.5 * (w[0].z + w[1].z),
                        );
                        let gap = r - m.distance(o);
                        assert!(
                            gap <= s.chord().mm() * (1.0 + 1e-9) + 1e-12,
                            "{name}: {gap}"
                        );
                    }
                }
            }
        }
    }
}

/// The curve's samples read no face: on the sphere and the torus, whose faces ask for shorter
/// segments than their circles do at a coarse chord, `sample_edge` gives more segments and
/// `sample_edge_curve` keeps the circle's own count; a closed circle at a chord past its radius
/// is four segments, no segment over a quarter turn (the pin's closed curve from four
/// segments).
#[test]
fn curve_samples_keep_the_curves_own_count_where_a_face_asks_more() {
    let stop = Stop::new();
    let mut fewer = 0;
    for (name, body) in bodies() {
        for e in body.edges() {
            let s = sample_edge_curve(
                e,
                &spec(0.5),
                Proofs::Prove,
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
            let w = sample_edge(e, &spec(0.5), &mut Budget::unlimited(), &stop).unwrap();
            fewer += usize::from(s.segments() < w.segments());
            let [a, b] = e.ends();
            if a == b && matches!(e.shape(), EdgeShape::Curve { .. }) {
                let coarse = sample_edge_curve(
                    e,
                    &spec(100.0),
                    Proofs::Prove,
                    &mut Budget::unlimited(),
                    &stop,
                )
                .unwrap();
                assert_eq!(coarse.segments(), 4, "{name} {}", e.id());
            }
        }
    }
    assert!(fewer > 0);
}

/// The quarter circle of radius 10 about the origin in z = 0, a rational quadratic over [0, 1].
fn quarter_circle() -> Curve {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![[10.0, 0.0, 0.0], [10.0, 10.0, 0.0], [0.0, 10.0, 0.0]];
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, pts, Some(vec![1.0, w, 1.0])).unwrap(),
    ))
}

fn unit() -> Extent1d {
    Extent1d::new(0.0, 1.0).unwrap()
}

/// `curve`'s polyline over `interval` from `s`: its point at the start, the samples, its point
/// at the end.
fn polyline(curve: &Curve, interval: Extent1d, s: &scx_tess::EdgeSamples) -> Vec<Point3> {
    let mut poly = vec![curve.point(interval.min())];
    poly.extend_from_slice(s.points());
    poly.push(curve.point(interval.max()));
    poly
}

fn free(
    curve: &Curve,
    interval: Extent1d,
    spec: &TessSpec,
    proofs: Proofs,
) -> scx_tess::EdgeSamples {
    sample_curve(
        curve,
        interval,
        spec,
        proofs,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// A free curve's samples (PF3497, the pin's `curve_points` with no edge;
/// `a_curves_points_stay_within_the_tolerance_and_end_on_its_ends`): on the quarter circle at
/// three chords, under every mode, the polyline starts and ends on the curve's ends, each point
/// is on the circle, and every chord's middle sags within the chord asked (the stated chord under
/// Prove, the sag measured under Defer and Sample, which owe the edge chord's proof).
#[test]
fn a_free_curves_samples_hold_the_chord_and_end_on_its_ends() {
    let curve = quarter_circle();
    for chord in [0.1, 0.01, 0.001] {
        for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
            let s = free(&curve, unit(), &spec(chord), proofs);
            assert!(s.segments() >= 2, "{chord} {proofs:?}");
            assert!(
                s.chord() <= mm(chord),
                "{chord} {proofs:?}: {:?}",
                s.chord()
            );
            let sampled = proofs != Proofs::Prove;
            assert_eq!(
                s.owed(),
                sampled.then_some(scx_num::cert::Owed::SampledEdgeChord),
                "{proofs:?}"
            );
            let poly = polyline(&curve, unit(), &s);
            assert!(poly[0].distance(Point3::new(10.0, 0.0, 0.0)) < 1e-12);
            assert!(poly[poly.len() - 1].distance(Point3::new(0.0, 10.0, 0.0)) < 1e-12);
            for w in poly.windows(2) {
                for p in w {
                    assert!((p.distance(Point3::ORIGIN) - 10.0).abs() < 1e-9);
                }
                let m = Point3::new(0.5 * (w[0].x + w[1].x), 0.5 * (w[0].y + w[1].y), 0.0);
                let sag = 10.0 - m.distance(Point3::ORIGIN);
                assert!(sag <= chord * 1.0001, "{chord} {proofs:?}: {sag}");
            }
        }
    }
}

/// A straight spline is one chord under every mode (an open free curve has no floor of two
/// segments: no face needs a point inside it), and an interval of no width has no samples
/// (the pin refuses it; `Extent1d` cannot hold the pin's other refused intervals, a reversed or
/// not finite one) (`a_straight_spline_is_one_chord_and_a_bad_interval_is_refused`).
#[test]
fn a_free_straight_spline_is_one_chord_and_a_point_interval_has_no_samples() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let line = Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            knots,
            vec![[0.0; 3], [5.0, 0.0, 0.0], [10.0, 0.0, 0.0]],
            None,
        )
        .unwrap(),
    ));
    let display = spec(0.01).with_angle(scx_tess::DISPLAY_ANGLE).unwrap();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        assert_eq!(
            free(&line, unit(), &display, proofs).segments(),
            1,
            "{proofs:?}"
        );
        let point = free(&line, Extent1d::point(0.5).unwrap(), &display, proofs);
        assert!(point.params().is_empty() && point.points().is_empty());
    }
}

/// A closed free curve starts from four segments, as a closed edge does
/// (`a_closed_curve_starts_from_four_segments`): a full circle of four rational quadratic
/// quarters at a chord past its radius is four segments under Defer and Sample (the pin's
/// bisection, no segment over a quarter turn). Under Prove it is three, the closed floor: a
/// NURBS segment's turn is bounded only where an angle is asked (the edge module's rule, research
/// 72 §14.15), and the stated chord still holds.
#[test]
fn a_closed_free_curve_is_four_segments_at_a_coarse_chord() {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let knots = KnotVector::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
    )
    .unwrap();
    let pts = vec![
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
        [-10.0, 10.0, 0.0],
        [-10.0, 0.0, 0.0],
        [-10.0, -10.0, 0.0],
        [0.0, -10.0, 0.0],
        [10.0, -10.0, 0.0],
        [10.0, 0.0, 0.0],
    ];
    let ws = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
    let circle = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, Some(ws)).unwrap()));
    let whole = Extent1d::new(0.0, 4.0).unwrap();
    for (proofs, segments) in [(Proofs::Prove, 3), (Proofs::Defer, 4), (Proofs::Sample, 4)] {
        let s = free(&circle, whole, &spec(100.0), proofs);
        assert_eq!(s.segments(), segments, "{proofs:?}");
        assert!(s.chord() <= mm(100.0), "{proofs:?}");
    }
}

/// A closed B-spline on unclamped uniform knots (the pin's `closed_cv_curve` shape, its first
/// `degree` points repeated after its last), degrees 2, 3 and 5, at a chord and under the display
/// angle (`a_closed_curves_points_close_on_themselves_and_sag_within_tolerance_across_the_seam`):
/// the polyline closes on itself, has the segments of a polygon with area, and under Prove every
/// segment, the seam's among them, stays within the stated chord of its arc (checked at many
/// points), under Sample within the chord at the points the bisection reads.
#[test]
fn a_closed_free_spline_closes_on_itself_and_holds_the_chord_across_its_seam() {
    let hexagon = [
        [10.0, 0.0, 0.0],
        [5.0, 8.0, 1.0],
        [-5.0, 8.0, 0.0],
        [-10.0, 0.0, -1.0],
        [-5.0, -8.0, 0.0],
        [5.0, -8.0, 2.0],
    ];
    let n = hexagon.len();
    for degree in [2usize, 3, 5] {
        let mut pts = hexagon.to_vec();
        pts.extend_from_slice(&hexagon[..degree]);
        let count = pts.len() + degree + 1;
        let knots = (0..count)
            .map(|i| (i as f64 - degree as f64) / n as f64)
            .collect();
        let curve = Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), pts, None).unwrap(),
        ));
        for asked in [
            spec(0.01),
            spec(0.05).with_angle(scx_tess::DISPLAY_ANGLE).unwrap(),
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let s = free(&curve, unit(), &asked, proofs);
                let poly = polyline(&curve, unit(), &s);
                assert!(poly[0].distance(poly[poly.len() - 1]) < 1e-12, "{degree}");
                assert!(s.segments() >= 4, "{degree} {proofs:?}: {}", s.segments());
                let chord = asked.chord().mm();
                let mut ts = vec![0.0];
                ts.extend_from_slice(s.params());
                ts.push(1.0);
                let fractions: &[f64] = if proofs == Proofs::Prove {
                    &[0.1, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.75, 0.8, 0.9]
                } else {
                    &[0.25, 0.5, 0.75]
                };
                for (w, t) in poly.windows(2).zip(ts.windows(2)) {
                    for &f in fractions {
                        let q = curve.point(t[0] + f * (t[1] - t[0]));
                        let sag = to_segment(q, w[0], w[1]);
                        assert!(sag <= chord * (1.0 + 1e-9), "{degree} {proofs:?}: {sag}");
                    }
                }
            }
        }
    }
}

/// The distance from `q` to the segment `a`-`b`.
fn to_segment(q: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let len2 = ab.dot(ab);
    let t = if len2 > 0.0 {
        ((q - a).dot(ab) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    q.distance(a + ab * t)
}

/// A free curve's errors name no edge: past the budget it is `Exhausted`, stopped `Cancelled`,
/// and the edge path reports the same failure as the edge's `TessError`.
#[test]
fn a_free_curves_errors_name_no_edge() {
    let curve = quarter_circle();
    let e = sample_curve(
        &curve,
        unit(),
        &spec(0.001),
        Proofs::Prove,
        &mut Budget::new(2),
        &Stop::new(),
    )
    .unwrap_err();
    assert_eq!(e, CurveSampleError::Exhausted { limit: 2 });
    assert_eq!(e.kind(), ErrorKind::Exhausted);
    let stop = Stop::new();
    stop.set();
    let e = sample_curve(
        &curve,
        unit(),
        &spec(0.01),
        Proofs::Prove,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap_err();
    assert_eq!(e, CurveSampleError::Cancelled);
    let edge = scx_tess::EdgeIndex::new(7);
    assert_eq!(
        CurveSampleError::TooFine { needed: 1e300 }.on_edge(edge),
        TessError::Refused(TessRefusal::TooFine {
            edge,
            needed: 1e300
        })
    );
}

/// PF4324: a sampled curve past the pin's 20 000 segments (a straight spline 100 long at an
/// edge length of 0.0025, which asks 65 536) has its segments spread along all of it, each a
/// 16 384th or a 32 768th of it. The pin's bisection, depth first, laid the cap's segments
/// over the curve's start and kept the rest of it as the few long ones left on its stack
/// (docs/12 `divide-cap-starves-the-range-end`).
#[test]
fn a_sampled_curve_past_its_segment_cap_is_spread_along_it() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let line = Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            knots,
            vec![[0.0; 3], [50.0, 0.0, 0.0], [100.0, 0.0, 0.0]],
            None,
        )
        .unwrap(),
    ));
    let s = spec(0.01).with_edge_length(mm(0.0025)).unwrap();
    let samples = free(&line, unit(), &s, Proofs::Sample);
    let n = samples.segments();
    assert!((16_384..=20_000).contains(&n), "{n}");
    let mut params = vec![0.0];
    params.extend_from_slice(samples.params());
    params.push(1.0);
    let gaps: Vec<f64> = params.windows(2).map(|w| w[1] - w[0]).collect();
    let most = gaps.iter().copied().fold(0.0, f64::max);
    assert!(most <= 1.0 / 16_384.0 * (1.0 + 1e-9), "{most}");
}
