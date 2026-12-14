// Written for solidcorex. Apache-2.0.
//! Truth ports of validation tests of the pin (research 81 §20, TP-brep-a), on testkit
//! blocks with one defect each: what a vertex's accuracy covers, what the refusal of a
//! far end names, and the validity limit of an edge's accuracy.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeShape, FinishCause, GeometryCause, VertexId};
use scx_check::{Finding, Findings, Scope};
use scx_curve::{Curve, Line};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Vec3;
use scx_testkit::bodies::{Kind, generate};

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

fn block() -> (Draft, VertexId) {
    let d = generate(Kind::Block, 0, 1).unwrap().draft;
    let v = d.vertices().next().unwrap().id();
    (d, v)
}

fn finish(d: Draft) -> Result<Brep, FinishCause> {
    d.finish(&Document::default())
        .map(|(b, _)| b)
        .map_err(|u| u.cause)
}

/// A block's first corner moved by `gap` along a diagonal, given accuracy `own`; the
/// vertex `other` (when given) has `own` too, instead.
fn moved(gap: f64, own: Option<f64>, widen_another: bool) -> Result<Brep, FinishCause> {
    let (mut d, v) = block();
    let w = d.vertices().nth(1).unwrap().id();
    let p = d.vertex(v).unwrap().point();
    let rec = d.vertex_mut(v).unwrap();
    rec.point = p + Vec3::new(1.0, 2.0, 2.0) * (gap / 3.0);
    if !widen_another {
        rec.accuracy = own.and_then(recorded);
    } else {
        d.vertex_mut(w).unwrap().accuracy = own.and_then(recorded);
    }
    finish(d)
}

/// The pin's `issue_476_loop_gap_uses_shared_vertex_tolerance`: an edge end off its corner
/// is covered by the accuracy of the vertex they share, and by no other vertex's. The end
/// is moved an exact length, so the truth is the comparison itself: it is allowed the
/// vertex's reach and the edge's (each at least one zone), so with `z` the zone a corner
/// moved `2.5 z` needs an accuracy of `1.5 z` or more, and `10 z` needs `9 z`.
#[test]
fn a_vertex_accuracy_covers_its_own_ends_and_no_other_vertexs() {
    let z = Document::default().resolution().zone().mm();
    for (gap, acc, ok) in [
        (2.5, Some(2.0), true),
        (2.5, Some(3.0), true),
        (2.5, None, false),
        (2.5, Some(1.0), false),
        (10.0, Some(3.0), false),
        (10.0, Some(20.0), true),
    ] {
        let acc = acc.map(|a| a * z);
        assert_eq!(moved(gap * z, acc, false).is_ok(), ok, "{gap} z, {acc:?}");
        // The same accuracy on an unrelated corner does not bridge it.
        assert!(
            moved(gap * z, acc, true).is_err(),
            "{gap} z, {acc:?} on another vertex"
        );
    }
}

/// The pin's `an_edge_end_off_its_vertex_reports_the_gap_and_the_tolerance`: the refusal
/// names the far end with the gap, which is the length it was moved, and the bound it
/// broke (the two reaches together), which the gap exceeds.
#[test]
fn a_far_end_is_refused_naming_the_gap_and_the_bound() {
    let zone = Document::default().resolution().zone().mm();
    let (mut d, v) = block();
    let p = d.vertex(v).unwrap().point();
    d.vertex_mut(v).unwrap().point = p + Vec3::new(0.0, 0.0, 0.25);
    let Err(FinishCause::Geometry(GeometryCause::EdgeEndOffVertex {
        vertex,
        gap,
        allowed,
        ..
    })) = finish(d)
    else {
        panic!("a far end is refused as EdgeEndOffVertex");
    };
    assert_eq!(vertex, v);
    assert!((gap.mm() - 0.25).abs() < 1e-9, "{}", gap.mm());
    assert!(allowed.mm() < gap.mm());
    assert!(allowed.mm() >= zone);
}

fn found(b: &Brep, scope: Scope) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let mut scratch = Scratch::default();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, scope).unwrap()
}

/// The validity limit holds an edge's accuracy as it holds a vertex's (09 §6): one zone
/// below the limit is clean, the limit itself and past it is a finding, and only under
/// `Full`.
#[test]
fn a_wide_edge_is_found_at_the_limit_under_full_only() {
    let zone = Document::default().resolution().zone().mm();
    for (ratio, wide) in [(999.0, false), (1000.0, true), (2050.0, true)] {
        let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
        let e = d.edges().next().unwrap().id();
        d.edge_mut(e).unwrap().accuracy = recorded(ratio * zone);
        let b = finish(d).unwrap();
        let f = found(&b, Scope::Full);
        let wides: Vec<_> = f
            .list
            .iter()
            .filter_map(|x| match x {
                Finding::WideEdge {
                    edge,
                    accuracy,
                    limit,
                } => Some((*edge, accuracy.mm(), limit.mm())),
                _ => None,
            })
            .collect();
        if wide {
            assert_eq!(wides, [(e, ratio * zone, 1000.0 * zone)], "{ratio}");
        } else {
            assert!(wides.is_empty(), "{ratio}: {:?}", f.list);
        }
        for scope in [Scope::Import, Scope::Stitched] {
            let f = found(&b, scope);
            assert!(
                f.list
                    .iter()
                    .all(|x| !matches!(x, Finding::WideEdge { .. })),
                "{ratio} {scope:?}"
            );
        }
    }
}

/// PF3406: an edge of our own result whose recorded accuracy is past the resolution is
/// [`Finding::LooseEdge`] under `Full` and `Feature`, whatever the gaps read (its own reach
/// would excuse them): at the zone it is clean, just past it and up to the ratio limit it is
/// loose, and at the limit it is [`Finding::WideEdge`] alone. An import's or a stitch's edge
/// may be raised past the zone (09 §6), so neither scope asks it.
#[test]
fn an_edge_past_the_zone_is_loose_where_its_curve_ends_off_its_vertex() {
    let zone = Document::default().resolution().zone().mm();
    // (edge record in zones, end shortened in zones, loose, wide): a record past the zone is
    // a construction's bound and stands alone (a chamfer's 4e-5); a curve ending off its
    // vertex past the zone, which only the edge's own record reaches across, is `PF3406`.
    // An importer's `Stated` record is its tube, as stated (09 §6): never loose.
    for (ratio, short, stated, loose, wide) in [
        (0.5, 0.0, false, false, false),
        (2.37, 0.0, false, false, false),
        (999.0, 0.0, false, false, false),
        (2.37, 0.5, false, false, false),
        (2.37, 1.5, false, true, false),
        (2.37, 1.5, true, false, false),
        (999.0, 500.0, false, true, false),
        (1000.0, 500.0, false, false, true),
    ] {
        let record = |mm: f64| {
            recorded(mm).map(|r| {
                Arc::new(Recorded {
                    basis: if stated { Basis::Stated } else { r.basis },
                    ..*r
                })
            })
        };
        let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
        let e = d.edges().next().unwrap().id();
        let g = d.edge_mut(e).unwrap();
        g.accuracy = record(ratio * zone);
        // The line slid along itself: still on both faces, its pcurves as they were, each end
        // `short` zones off its vertex.
        if let EdgeShape::Curve {
            curve: Curve::Line(l),
            ..
        } = &mut g.shape
        {
            let u = l.direction();
            *l = Line::new(l.origin() + u * (short * zone / u.length()), u).unwrap();
        } else {
            panic!("a block's edge is a line");
        }
        // Its pcurves, still on the line's old place, held by the same record.
        let faces: Vec<_> = d.faces().map(|f| f.id()).collect();
        for f in faces {
            for l in &mut d.face_mut(f).unwrap().loops {
                for u in l.uses.iter_mut().filter(|u| u.edge == e) {
                    u.bound = record(ratio * zone);
                }
            }
        }
        let b = finish(d).unwrap();
        for scope in [Scope::Full, Scope::Feature] {
            let f = found(&b, scope);
            let looses: Vec<_> = f
                .list
                .iter()
                .filter_map(|x| match x {
                    Finding::LooseEdge {
                        edge,
                        accuracy,
                        zone,
                    } => Some((*edge, accuracy.mm(), zone.mm())),
                    _ => None,
                })
                .collect();
            if loose {
                assert_eq!(
                    looses,
                    [(e, ratio * zone, zone)],
                    "{ratio} {short} {scope:?}"
                );
            } else {
                assert!(looses.is_empty(), "{ratio} {short} {scope:?}: {:?}", f.list);
            }
            assert_eq!(
                f.list.iter().any(|x| matches!(x, Finding::WideEdge { .. })),
                wide,
                "{ratio} {short} {scope:?}: {:?}",
                f.list
            );
            if !loose && !wide {
                assert!(f.list.is_empty(), "{ratio} {short} {scope:?}: {:?}", f.list);
            }
        }
        for scope in [Scope::Import, Scope::Stitched] {
            let f = found(&b, scope);
            assert!(
                f.list
                    .iter()
                    .all(|x| !matches!(x, Finding::LooseEdge { .. })),
                "{ratio} {short} {scope:?}"
            );
        }
    }
}
