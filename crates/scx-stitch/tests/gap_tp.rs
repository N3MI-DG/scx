// Written for solidcorex. Apache-2.0.
//! Truth tests for the gaps a stitch reports (TP-sctests-a, research 81 §47; 83 §5): the pin's
//! `issue_2975_stitch_gap_report` conic and circle cases. Two planar sheets lie on two parallel
//! planes `g` apart and share a conic arc and its chord, one the other's copy moved by `g`
//! along the plane's normal. The symmetric Hausdorff distance between an arc and its copy
//! moved off its plane is exactly `g` (a point's distance to any point of the copy is at
//! least `g`, and the copy of the point itself is at `g`), whatever the conic. So the gap each
//! joined edge reports must hold `g` and stay within the search's width of it, each identified
//! vertex's spread is `g`, and at `g = 0` the stitch joins and raises nothing.
//! No number is read from the pin or from an earlier run of scx.
//!
//! Not ported, each by intent: the pin's shared edges of kinds scx has no curve for (a Hermite
//! cubic, an iso curve and a curve on a surface, a tangent field) and the pin's
//! `ClosedGap` / growth accounting (`stitch_and_orient_reported`), which `StitchReport` and the
//! `Raise` list replace.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Ellipse, Hyperbola, Line, Parabola};
use scx_num::budget::Stop;
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{Left, Stitched, Want, stitch};
use scx_surface::{Plane, Surface};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(z0: f64, up: bool) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z0),
        Vec3::new(0.0, 0.0, if up { 1.0 } else { -1.0 }),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn line(p: Point3, q: Point3) -> Curve {
    Curve::Line(Line::new(p, q - p).unwrap())
}

/// A sheet on the plane `z = z0` of one face bounded by `arc` over `[lo, hi]` and its chord.
/// `up` is the plane's side the face looks to: the arc then runs first and the chord closes
/// it, anticlockwise seen from above; a face looking down runs the chord first, then the arc
/// backwards.
fn sheet(arc: &Curve, lo: f64, hi: f64, z0: f64, up: bool) -> Brep {
    let doc = Document::default();
    let (p0, p1) = (arc.point(lo), arc.point(hi));
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let v: Vec<VertexId> = [p0, p1]
        .iter()
        .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
        .collect();
    let arc_edge = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: arc.clone(),
                interval: Extent1d::new(lo, hi).unwrap(),
            },
            [v[0], v[1]],
        ))
        .unwrap();
    let (chord, ends, uses) = if up {
        (line(p1, p0), [v[1], v[0]], None)
    } else {
        (line(p0, p1), [v[0], v[1]], Some(()))
    };
    let chord_edge = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: chord,
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            },
            ends,
        ))
        .unwrap();
    let origin = Point2::ORIGIN;
    let loop_uses = if uses.is_none() {
        vec![
            EdgeUse::new(arc_edge, Sense::Forward, UseGeom::Point(origin)),
            EdgeUse::new(chord_edge, Sense::Forward, UseGeom::Point(origin)),
        ]
    } else {
        vec![
            EdgeUse::new(chord_edge, Sense::Forward, UseGeom::Point(origin)),
            EdgeUse::new(arc_edge, Sense::Reversed, UseGeom::Point(origin)),
        ]
    };
    let plane = Surface::Plane(Plane::new(frame(z0, up)));
    let f = d
        .add_face(FaceRecord::new(
            plane,
            [shell, shell],
            vec![LoopRecord::new(loop_uses)],
        ))
        .unwrap();
    d.write_pcurves(f, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn run(a: &Brep, b: &Brep) -> Stitched {
    run_in(a, b, Proofs::Prove)
}

fn run_in(a: &Brep, b: &Brep, proofs: Proofs) -> Stitched {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_proofs(proofs);
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    stitch(&[a, b], Want::Sheets, &mut cx).unwrap()
}

/// `a` on `z = 0` and its copy on `z = gap` stitch into one edge pair whose gaps hold `gap`.
fn check(kind: &str, arc: &dyn Fn(f64) -> Curve, lo: f64, hi: f64) {
    for gap in [0.0, 1e-6, 4e-6] {
        let a = sheet(&arc(0.0), lo, hi, 0.0, true);
        let b = sheet(&arc(gap), lo, hi, gap, false);
        let out = run(&a, &b);
        let what = format!("{kind} gap {gap:e}");
        // the two vertices are identified, spread the gap; the arc and the chord are joined
        assert_eq!(out.report.identified.len(), 2, "{what}");
        for i in &out.report.identified {
            let s = i.spread.mm();
            assert!(
                (gap - 1e-12..=gap * (1.0 + 1e-6) + 1e-12).contains(&s),
                "{what}: spread {s:e}"
            );
        }
        assert_eq!(out.report.joined.len(), 2, "{what}: {:?}", out.report);
        for j in &out.report.joined {
            let g = j.gap.mm();
            // a certified bracket's upper bound: it holds the true gap and is within the
            // search's width of it, for a curved edge as for a line
            assert!(
                (gap - 1e-12..=gap + 1e-9).contains(&g),
                "{what}: joined gap {g:e}"
            );
        }
        assert!(out.report.left.is_empty(), "{what}");
        assert!(
            !out.report
                .left
                .iter()
                .any(|l| matches!(l, Left::Undecided { .. }))
        );
        if gap == 0.0 {
            // the chord and the arc both close to zero within the search's width
            assert!(
                out.report.joined.iter().all(|j| j.gap.mm() <= 1e-9),
                "{what}: {:?}",
                out.report.joined
            );
            assert!(
                out.done.report.raised.is_empty(),
                "{what}: an exact match raises {:?}",
                out.done.report.raised
            );
        }
        // each sheet's face is kept, the body has the two vertices and two edges
        assert_eq!(out.done.body.vertices().count(), 2, "{what}");
        assert_eq!(out.done.body.edges().count(), 2, "{what}");
        assert_eq!(out.done.body.faces().count(), 2, "{what}");
    }
}

#[test]
fn faces_split_by_an_ellipse_report_its_gap() {
    check(
        "ellipse",
        &|z| {
            Curve::Ellipse(Ellipse::new(frame(z, true), mm(2.0), mm(1.0), Sense::Forward).unwrap())
        },
        -PI / 3.0,
        PI / 3.0,
    );
}

#[test]
fn faces_split_by_a_parabola_report_its_gap() {
    check(
        "parabola",
        &|z| Curve::Parabola(Parabola::new(frame(z, true), mm(0.5), Sense::Forward).unwrap()),
        -1.0,
        1.0,
    );
}

#[test]
fn faces_split_by_a_hyperbola_report_its_gap() {
    check(
        "hyperbola",
        &|z| {
            Curve::Hyperbola(
                Hyperbola::new(frame(z, true), mm(2.0), mm(1.0), Sense::Forward).unwrap(),
            )
        },
        -1.0,
        1.0,
    );
}

/// The stacked halves of a cylinder: two half circles of one radius, `gap` apart along the
/// axis, report the circle gap `gap` (the pin's `stacked_cylinder_faces_report_the_circle_gap`
/// and, at gap 0, `..._that_match_exactly_report_no_growth`).
#[test]
fn stacked_circles_report_the_circle_gap() {
    check(
        "circle",
        &|z| Curve::Circle(Circle::new(frame(z, true), mm(1.5), Sense::Forward).unwrap()),
        0.0,
        PI,
    );
}

/// A conic's name, the conic in the plane at a height, and its arc's ends.
type Conic = (&'static str, fn(f64) -> Curve, f64, f64);

/// The Sample arm of a joined curved pair's reported gap (`Owed::JoinedGap`, row PF3498): each
/// conic and its copy `gap` off its plane (truth: exactly `gap` everywhere along it) report
/// the pin's sampled gap, which every sample reads as `gap`, so it holds `gap` to the
/// rounding; the curved edge owes the proof (deferred), the chord, a pair of lines, owes
/// nothing, and the body is the one Prove builds; under Sample the curved edge's join is the
/// pin's sampled test (`Owed::JoinMatch`, row PF3766), decided. Under Prove nothing is owed.
#[test]
fn a_sampled_stitch_reports_each_conics_gap_and_owes_its_proof() {
    let conics: [Conic; 2] = [
        (
            "circle",
            |z| Curve::Circle(Circle::new(frame(z, true), mm(1.5), Sense::Forward).unwrap()),
            0.0,
            PI,
        ),
        (
            "ellipse",
            |z| {
                Curve::Ellipse(
                    Ellipse::new(frame(z, true), mm(2.0), mm(1.0), Sense::Forward).unwrap(),
                )
            },
            -PI / 3.0,
            PI / 3.0,
        ),
    ];
    for (kind, arc, lo, hi) in &conics {
        let gap = 4e-6;
        let a = sheet(&arc(0.0), *lo, *hi, 0.0, true);
        let b = sheet(&arc(gap), *lo, *hi, gap, false);
        let proved = run(&a, &b);
        assert!(
            scx_brep::op::deferred(&proved.done.body).is_empty(),
            "{kind}"
        );
        for proofs in [Proofs::Defer, Proofs::Sample] {
            let out = run_in(&a, &b, proofs);
            let what = format!("{kind} {proofs:?}");
            assert_eq!(out.report.joined.len(), 2, "{what}");
            let owed = scx_brep::op::deferred(&out.done.body);
            let decided = scx_brep::op::decided(&out.done.body);
            // one curved pair joined: one gap owed
            let gaps = owed.iter().filter(|&&(_, o)| o == Owed::JoinedGap).count();
            assert_eq!(gaps, 1, "{what}: {owed:?}");
            for j in &out.report.joined {
                let g = j.gap.mm();
                assert!(
                    (gap * (1.0 - 1e-9)..=gap * (1.0 + 1e-9)).contains(&g),
                    "{what}: {g:e}"
                );
                let straight = matches!(
                    out.done.body.edge(j.edge).unwrap().shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                );
                // the gap is owed on the curved edge, or on an end of it where the edge
                // records the decision (one owed proof an entity); never on the chord
                let edge = out.done.body.edge(j.edge).unwrap();
                let ends = edge.ends().map(scx_brep::Entity::Vertex);
                let on_edge = owed.contains(&(scx_brep::Entity::Edge(j.edge), Owed::JoinedGap));
                let on_end = owed
                    .iter()
                    .any(|&(at, o)| o == Owed::JoinedGap && ends.contains(&at));
                if straight {
                    assert!(!on_edge, "{what}: {owed:?}");
                } else {
                    assert!(on_edge || on_end, "{what}: {owed:?}");
                }
                // the join itself is sampled only under Sample (a decision)
                let decided = decided.contains(&(scx_brep::Entity::Edge(j.edge), Owed::JoinMatch));
                assert_eq!(
                    decided,
                    !straight && proofs == Proofs::Sample,
                    "{what}: {decided:?}"
                );
            }
            assert_eq!(
                (
                    out.done.body.vertices().count(),
                    out.done.body.edges().count(),
                    out.done.body.faces().count()
                ),
                (2, 2, 2),
                "{what}"
            );
        }
    }
}

/// The pin's sampled join test keeps a pair apart as Prove does where the gap is past the
/// allowance: a half circle of radius 1.5 and a skewed parabola on the same ends whose
/// middle point (0.25, 1.5) and box top meet the circle's, so the pair is tested, but which
/// leaves the circle by about 0.3 elsewhere (the chords one line). Under Sample the arcs are
/// not joined, only the chords are, as under Prove, no edge owes a proof, and the body notes
/// the sampled decision.
#[test]
fn a_sampled_stitch_keeps_curves_past_the_allowance_apart() {
    let circle = Curve::Circle(Circle::new(frame(0.0, true), mm(1.5), Sense::Forward).unwrap());
    let skew = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[1.5, 0.0, 0.0], [0.5, 3.0, 0.0], [-1.5, 0.0, 0.0]],
        None,
    )
    .unwrap();
    let skew = Curve::Nurbs(std::sync::Arc::new(skew));
    let a = sheet(&circle, 0.0, PI, 0.0, true);
    let b = sheet(&skew, 0.0, 1.0, 0.0, false);
    let proved = run(&a, &b);
    let sampled = run_in(&a, &b, Proofs::Sample);
    assert_eq!(proved.report.joined.len(), 1, "{:?}", proved.report);
    assert_eq!(sampled.report.joined, proved.report.joined);
    // the body's decision is recorded on its first edge (one note, at body level)
    let decided = scx_brep::op::decided(&sampled.done.body);
    assert!(
        !decided.is_empty() && decided.iter().all(|&(_, o)| o == Owed::JoinMatch),
        "{decided:?}"
    );
    assert!(scx_brep::op::decided(&proved.done.body).is_empty());
    assert!(scx_brep::op::deferred(&sampled.done.body).is_empty());
    assert!(
        proved.done.body.noted().is_empty(),
        "{:?}",
        proved.done.body.noted()
    );
    assert!(
        !sampled.done.body.noted().is_empty(),
        "{:?} {:?}",
        sampled.report,
        sampled.done.report
    );
}

fn quad(d: Vec3) -> Brep {
    use scx_num::math::Affine;
    use scx_testkit::bodies::{Kind, generate};
    let mut draft = generate(Kind::QuadSheet, 0, 1).unwrap().draft;
    draft
        .transform(&Affine::translation(d), &Document::default())
        .unwrap();
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Two unit squares side by side, the second raised one `gap` and moved half along: each
/// one's corner is `gap` from the other's edge (the pin's
/// `an_interior_vertex_split_reports_the_original_curve_gap`). The stitch cuts each edge at
/// the other's corner and reports, per cut, the distance of the corner from the cut curve,
/// which is exactly `gap` for a line.
#[test]
fn an_interior_vertex_split_reports_the_distance_of_the_vertex_from_the_curve() {
    for gap in [1e-6, 4e-6, 9e-6] {
        let a = quad(Vec3::new(0.0, 0.0, 0.0));
        let b = quad(Vec3::new(0.5, 1.0 + gap, 0.0));
        let out = run(&a, &b);
        assert_eq!(out.report.split.len(), 2, "{gap:e}: {:?}", out.report);
        for s in &out.report.split {
            let g = s.gap.mm();
            assert!(
                (gap - 1e-12..=gap * (1.0 + 1e-6)).contains(&g),
                "{gap:e}: split gap {g:e}"
            );
        }
        // the overlap [0.5, 1] of the two cut edges is one joined edge, `gap` apart
        assert_eq!(out.report.joined.len(), 1, "{gap:e}");
        let g = out.report.joined[0].gap.mm();
        assert!(
            (gap - 1e-12..=gap * (1.0 + 1e-6)).contains(&g),
            "{gap:e}: {g:e}"
        );
    }
}
