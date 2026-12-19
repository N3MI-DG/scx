// Written for solidcorex. Apache-2.0.
//! The viewer's build of a case: the drawn mesh matches the lab's report of the body (faces,
//! edges, surface kinds), lies where the case's closed form puts it, and picks the faces a
//! ray must meet.

use std::collections::BTreeMap;

use scx_lab::run::Scope;
use scx_lab::{Mode, Point, Value, load};
use scx_lab_view::CASES;
use scx_lab_view::job::{Request, check, show};
use scx_lab_view::scene::{Scene, norm};
use scx_num::budget::Stop;

fn index(name: &str) -> usize {
    CASES
        .iter()
        .position(|(n, _)| *n == name)
        .unwrap_or(usize::MAX)
}

fn source(name: &str) -> &'static str {
    CASES
        .iter()
        .find(|(n, _)| *n == name)
        .map_or("", |(_, s)| s)
}

fn built(name: &str, point: Point, mode: Mode) -> (scx_lab::run::ModeReport, Scene) {
    let b = show(&Request {
        seq: 1,
        case: index(name),
        source: source(name),
        point,
        mode,
    });
    assert_eq!(b.seq, 1);
    assert!(b.failed.is_none(), "{:?}", b.failed);
    let case = b
        .case
        .unwrap_or_else(|e| unreachable!("{name}: case refused: {e}"));
    let report = check(&case, mode, Scope::Feature, &Stop::new());
    let scene = b
        .scene
        .unwrap_or_else(|e| unreachable!("{name}: no scene: {e}"));
    (report, scene)
}

/// The scene lists every face and edge of the body with the kinds the lab counted, meshes
/// every face, and draws every edge that has a curve.
fn agrees(report: &scx_lab::run::ModeReport, s: &Scene) {
    let [f, e, _] = report.counts.unwrap_or_default();
    assert_eq!(s.faces.len(), f);
    assert_eq!(s.edges.len(), e);
    let mut kinds = BTreeMap::new();
    for face in &s.faces {
        *kinds.entry(face.kind.to_string()).or_insert(0_usize) += 1;
    }
    assert_eq!(kinds, report.surfaces);
    assert!(s.unmeshed.is_empty(), "{:?}", s.unmeshed);
    for (i, face) in s.faces.iter().enumerate() {
        assert!(s.face_of.contains(&i), "face {} has no triangle", face.id);
    }
    for edge in &s.edges {
        if edge.kind != "collapsed" {
            assert!(edge.points.len() >= 2, "edge {} not drawn", edge.id);
        }
    }
}

#[test]
fn sphere_box_fillet_is_drawn_as_built_and_picked_where_its_faces_are() {
    // defaults: sphere radius 10 at the origin, box 6 x 4 with its top 3 above the sphere
    for mode in Mode::BOTH {
        let (report, s) = built("sphere_box_fillet", Point::new(), mode);
        assert!(report.not_made.is_none(), "{:?}", report.not_made);
        agrees(&report, &s);
        // Every point is within the farthest of the sphere (10) and the box's top corners
        // (sqrt(3² + 2² + 13²)), plus the display chord (far below 0.1 at this size).
        let reach = (3.0_f64 * 3.0 + 2.0 * 2.0 + 13.0 * 13.0).sqrt() + 0.1;
        assert!(s.positions.iter().all(|p| norm(*p) <= reach));
        // Straight down the axis: the box's top, a plane at z = 13.
        let (f, t) = s
            .pick_face([0.0, 0.0, 100.0], [0.0, 0.0, -1.0])
            .unwrap_or_else(|| unreachable!("the axis misses"));
        assert_eq!(s.faces.get(f).map(|f| f.kind), Some("plane"));
        assert!((t - 87.0).abs() < 1e-9, "{t}");
        // Along -x at z = -5: the sphere, at x = sqrt(100 - 25), within the chord.
        let (f, t) = s
            .pick_face([100.0, 0.0, -5.0], [-1.0, 0.0, 0.0])
            .unwrap_or_else(|| unreachable!("the side misses"));
        assert_eq!(s.faces.get(f).map(|f| f.kind), Some("sphere"));
        assert!((t - (100.0 - 75.0_f64.sqrt())).abs() < 0.1, "{t}");
        // The round's faces are there (the union alone has none).
        assert!(
            s.faces
                .iter()
                .any(|f| f.kind != "plane" && f.kind != "sphere")
        );
    }
}

#[test]
fn every_bundled_case_builds_at_its_defaults_and_is_drawn_as_built() {
    assert!(CASES.len() >= 2);
    for (name, _) in CASES {
        let (report, s) = built(name, Point::new(), Mode::Prove);
        agrees(&report, &s);
    }
}

#[test]
fn a_point_the_script_refuses_is_reported_and_nothing_is_drawn() {
    let mut p = Point::new();
    p.insert("no_such_parameter".into(), Value::Num(1.0));
    let b = show(&Request {
        seq: 2,
        case: index("sphere_box_fillet"),
        source: source("sphere_box_fillet"),
        point: p,
        mode: Mode::Sample,
    });
    assert!(b.case.is_err());
    assert!(b.scene.is_err());
    assert!(b.failed.is_none());
}

#[test]
fn a_failed_steps_inputs_are_drawn_as_they_stood_the_tool_tinted() {
    use scx_lab::case::Node;
    use scx_lab_view::job::{TOOL_TINT, failed_inputs};
    let case = load(source("sphere_box_fillet"), &Point::new())
        .unwrap_or_else(|e| unreachable!("{}", e.message));
    let node = |want: fn(&Node) -> bool| {
        case.nodes
            .iter()
            .position(want)
            .unwrap_or_else(|| unreachable!("no such node"))
    };
    // The round's input: the sphere and box united, before the round (6 faces: the sphere's
    // and five of the box's, its bottom inside the sphere).
    let blend = node(|n| matches!(n, Node::Blend { .. }));
    let (s, what) =
        failed_inputs(&case, blend, Mode::Sample).unwrap_or_else(|| unreachable!("no inputs"));
    assert_eq!(s.faces.len(), 6, "{what}");
    assert!(
        s.faces
            .iter()
            .all(|f| f.tint.is_none() && f.id.starts_with("input "))
    );
    assert!(s.faces.iter().any(|f| f.kind == "sphere"));
    // the edges the round took (scx_lab::run::blend_targets): the junction loop, marked
    let marked = s.edges.iter().filter(|e| e.target).count();
    assert!(marked >= 4, "{marked} marked");
    assert!(
        s.edges
            .iter()
            .filter(|e| e.target)
            .all(|e| e.points.len() >= 2)
    );
    // The union's inputs: the sphere as the body, the box as the tool, tinted.
    let union = node(|n| matches!(n, Node::Boolean { .. }));
    let (s, _) =
        failed_inputs(&case, union, Mode::Sample).unwrap_or_else(|| unreachable!("no inputs"));
    let tools: Vec<_> = s
        .faces
        .iter()
        .filter(|f| f.tint == Some(TOOL_TINT))
        .collect();
    assert_eq!(tools.len(), 6);
    assert!(
        tools
            .iter()
            .all(|f| f.kind == "plane" && f.id.starts_with("tool "))
    );
    assert_eq!(s.faces.len(), 7);
    // Picked where its parts are: the box's top (z = 13) straight down the axis.
    let (f, t) = s
        .pick_face([0.0, 0.0, 100.0], [0.0, 0.0, -1.0])
        .unwrap_or_else(|| unreachable!("the axis misses"));
    assert_eq!(s.faces.get(f).and_then(|f| f.tint), Some(TOOL_TINT));
    assert!((t - 87.0).abs() < 1e-9, "{t}");
}

#[test]
fn the_workers_answer_is_the_feature_check_of_the_case_asked() {
    use scx_lab::run::run_mode_check;
    use scx_lab_view::job::serve;
    use scx_lab_view::wire::{Ask, ask_text, report_of};
    let ask = Ask {
        seq: 5,
        scope: Scope::Feature,
        case: index("two_cylinders"),
        mode: Mode::Sample,
        point: Point::new(),
    };
    let answer = serve(&ask_text(&ask)).unwrap_or_else(|| unreachable!("no answer"));
    let (seq, scope, report) = report_of(&answer).unwrap_or_else(|| unreachable!("{answer}"));
    let case = load(source("two_cylinders"), &Point::new())
        .unwrap_or_else(|e| unreachable!("{}", e.message));
    let (direct, _) = run_mode_check(&case, Mode::Sample, Scope::Feature, &Stop::new());
    assert_eq!((seq, scope), (5, Scope::Feature));
    assert_eq!(report, direct);
    // a message it cannot read has no answer
    assert!(serve("ask\tnonsense").is_none());
}
