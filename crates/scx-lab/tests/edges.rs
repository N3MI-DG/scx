// Written for solidcorex. Apache-2.0.
//! The failure-edge sweep (PF5897): signatures, designs, bisection to a resolution, resuming
//! from a cache, sharding, the dependence of edges on the other parameters, and the
//! proposals. The evaluator is a closed-form map of regions, so each answer is known.

use scx_lab::case::{Param, Range};
use scx_lab::edges::report::{self, AGREE};
use scx_lab::edges::{
    self, Axis, Cache, Ctx, Design, Evaluator, Line, Sample, Spec, check_spec, contexts, parse_ctx,
    signature,
};
use scx_lab::json::Json;
use scx_lab::{Point, Value};

fn num(p: &Point, k: &str) -> f64 {
    match p.get(k) {
        Some(Value::Num(x)) => *x,
        _ => f64::NAN,
    }
}

fn s(failure: &str) -> Sample {
    Sample {
        failure: failure.to_string(),
        fine: failure.to_string(),
        note: Json::Null,
    }
}

/// The map: angle below `100 + 10 w` agrees; from there a refusal "R" up to 300, and beyond
/// 300 a second failure "Q" only where `fillet` is above 1.5. `d` moves nothing.
struct Map {
    evals: usize,
}

impl Evaluator for Map {
    fn eval(&mut self, p: &Point) -> Result<Sample, String> {
        self.evals += 1;
        let (a, w, f) = (num(p, "angle"), num(p, "w"), num(p, "fillet"));
        Ok(s(if a < 100.0 + 10.0 * w {
            AGREE
        } else if a < 300.0 || f <= 1.5 {
            "R"
        } else {
            "Q"
        }))
    }
}

fn params() -> Vec<Param> {
    let n = |name: &str, d: f64, lo: f64, hi: f64| Param {
        name: name.to_string(),
        default: Value::Num(d),
        range: Range::Number {
            min: lo,
            max: hi,
            unit: String::new(),
            whole: false,
        },
    };
    vec![
        n("angle", 0.0, 0.0, 359.0),
        n("w", 6.0, 1.0, 18.0),
        n("d", 4.0, 1.0, 18.0),
        n("fillet", 1.0, 0.1, 3.0),
    ]
}

fn defaults() -> Point {
    params().into_iter().map(|p| (p.name, p.default)).collect()
}

fn spec(ctx: &[&str], design: &Design) -> Spec {
    let ctx: Vec<(String, Ctx)> = ctx.iter().map(|c| parse_ctx(c).unwrap()).collect();
    Spec {
        defaults: defaults(),
        axes: vec![Axis::parse("angle=0:359:12:0.25").unwrap()],
        contexts: contexts(&defaults(), &ctx, design).unwrap(),
    }
}

fn run_all(spec: &Spec, cache: &mut Cache, shard: (usize, usize)) -> (Vec<Line>, usize) {
    let mut ev = Map { evals: 0 };
    let mut lines = Vec::new();
    edges::run(
        &mut ev,
        cache,
        &mut |_, _| {},
        &|| false,
        spec,
        shard,
        &mut |l| lines.push(l.clone()),
    );
    (lines, ev.evals)
}

#[test]
fn an_axis_reads_and_refuses_what_is_not_a_scan() {
    let a = Axis::parse("angle=0:359:24").unwrap();
    assert_eq!((a.lo, a.hi, a.n), (0.0, 359.0, 24));
    assert!((a.res - 359.0 / 23.0 / 64.0).abs() < 1e-12);
    assert_eq!(a.coarse().first(), Some(&0.0));
    assert_eq!(a.coarse().last(), Some(&359.0));
    assert_eq!(Axis::parse("angle=0:359:24:0.5").unwrap().res, 0.5);
    for bad in [
        "angle",
        "angle=0:359",
        "angle=359:0:5",
        "angle=0:359:1",
        "angle=0:359:2.5",
        "angle=0:359:5:0",
        "angle=0:x:5",
    ] {
        assert!(Axis::parse(bad).is_err(), "{bad}");
    }
    assert!(parse_ctx("w=3,6,12").is_ok() && parse_ctx("w=2:14").is_ok());
    assert!(parse_ctx("w=14:2").is_err() && parse_ctx("w=").is_err());
}

#[test]
fn an_edge_is_located_to_the_resolution_with_the_points_either_side() {
    let sp = spec(&[], &Design::OneAtATime);
    let (lines, evals) = run_all(&sp, &mut Cache::new(), (0, 1));
    let [l] = lines.as_slice() else {
        panic!("one scan")
    };
    // w = 6: agree below 160, R from 160 to 359
    let [e] = l.edges.as_slice() else {
        panic!("one edge: {:?}", l.edges)
    };
    assert!(
        e.hi - e.lo <= 0.25 && e.lo < 160.0 && 160.0 <= e.hi + 1e-9,
        "{} {}",
        e.lo,
        e.hi
    );
    assert_eq!((e.lo_sig.as_str(), e.hi_sig.as_str()), (AGREE, "R"));
    // 12 coarse values, then about log2(32.6 / 0.25) = 8 halvings
    assert!(evals <= 12 + 9, "{evals}");
    assert_eq!(l.samples.len(), evals);
    assert!(l.samples.windows(2).all(|w| w[0].0 < w[1].0));
    let rs = report::regions(l);
    assert_eq!(
        rs.iter().map(|r| r.sig.as_str()).collect::<Vec<_>>(),
        [AGREE, "R"]
    );
}

#[test]
fn two_edges_between_neighbours_are_both_found() {
    // agree, R, Q within one coarse step: the middle value splits it again
    let sp = spec(&["fillet=2"], &Design::Grid);
    let wide = Spec {
        axes: vec![Axis::parse("angle=0:359:3:0.25").unwrap()],
        ..sp
    };
    let (lines, _) = run_all(&wide, &mut Cache::new(), (0, 1));
    let l = lines.first().unwrap();
    let rs = report::regions(l);
    let sigs: Vec<&str> = rs.iter().map(|r| r.sig.as_str()).collect();
    assert_eq!(sigs, [AGREE, "R", "Q"], "{:?}", l.edges);
}

#[test]
fn a_run_resumes_from_its_cache_and_a_shard_split_gives_the_same_scans() {
    let sp = spec(&["w=3,12", "fillet=2"], &Design::OneAtATime);
    let mut cache = Cache::new();
    let (whole, first) = run_all(&sp, &mut cache, (0, 1));
    assert_eq!(whole.len(), 4);
    let (again, evals) = run_all(&sp, &mut cache, (0, 1));
    assert_eq!(
        (evals, &again),
        (0, &whole),
        "everything came from the cache"
    );
    let (mut a, mut b) = (Cache::new(), Cache::new());
    let (mut parts, ea) = run_all(&sp, &mut a, (0, 2));
    let (pb, eb) = run_all(&sp, &mut b, (1, 2));
    parts.extend(pb);
    parts.sort_by_key(|l| l.ctx);
    assert_eq!(parts, whole);
    assert_eq!(ea + eb, first);
}

#[test]
fn it_stops_when_asked_and_what_was_built_is_kept() {
    let sp = spec(&["w=3,12"], &Design::OneAtATime);
    let mut ev = Map { evals: 0 };
    let mut cache = Cache::new();
    let mut made = 0;
    let n = std::sync::atomic::AtomicUsize::new(0);
    let finished = edges::run(
        &mut ev,
        &mut cache,
        &mut |_, _| made += 1,
        &|| n.fetch_add(1, std::sync::atomic::Ordering::Relaxed) >= 25,
        &sp,
        (0, 1),
        &mut |_| {},
    );
    assert_eq!(finished, 1, "the first scan ended, the second was stopped");
    assert_eq!(made, cache.len());
    let (lines, evals) = run_all(&sp, &mut cache, (0, 1));
    assert_eq!(lines.len(), 3);
    assert!(
        evals < 3 * 21,
        "the cache's points were not built again: {evals}"
    );
}

#[test]
fn the_dependence_of_an_edge_on_each_parameter_is_read_from_pairs_of_scans() {
    let sp = spec(&["w=3,12", "d=2,9", "fillet=0.5,2"], &Design::OneAtATime);
    check_spec(&sp, &params()).unwrap();
    let (lines, _) = run_all(&sp, &mut Cache::new(), (0, 1));
    let sum = report::summarize(lines);
    let r = &sum.sigs["R"];
    // the edge agree -> R sits at 100 + 10 w: it moves with w (3 -> 12 shifts it 90) ...
    let w = &r.depends["w"];
    assert_eq!(w.word(), "moves", "{w:?}");
    assert!(
        (w.shift - 90.0).abs() <= 0.5 && (w.slope - 10.0).abs() < 0.1,
        "{w:?}"
    );
    // ... d does not move it ...
    assert_eq!(r.depends["d"].word(), "fixed");
    // ... and fillet does not move that edge, while it decides whether Q exists at all
    assert_eq!(
        r.depends["fillet"].word(),
        "presence",
        "R -> Q is the edge that comes and goes"
    );
    let q = &sum.sigs["Q"];
    assert_eq!(q.depends["fillet"].word(), "presence");
    // Q shows only in the fillet = 2 scan, which no scan differing in d alone pairs with
    assert!(!q.depends.contains_key("d"));
    let text = sum.text("map");
    assert!(
        text.contains("w: moves") && text.contains("d: fixed") && text.contains("fillet: presence"),
        "{text}"
    );
    assert!(sum.svg().starts_with("<svg") && sum.svg().contains("</svg>"));
}

#[test]
fn one_proposal_per_failure_signature_with_both_sides_of_its_edges() {
    let sp = spec(&["w=3,6,12"], &Design::OneAtATime);
    let (lines, _) = run_all(&sp, &mut Cache::new(), (0, 1));
    let sum = report::summarize(lines);
    let props = sum.proposals("map", "run1", "sample", "pin1");
    assert_eq!(props.len(), 1, "R only: three scans, one proposal");
    let p = props.first().unwrap();
    assert_eq!(p.get("source").and_then(Json::text), Some("sweep"));
    assert_eq!(p.get("signature").and_then(Json::text), Some("R"));
    let pts = p.get("points").unwrap().items();
    let roles: Vec<&str> = pts
        .iter()
        .filter_map(|x| x.get("role").and_then(Json::text))
        .collect();
    assert!(
        roles.starts_with(&["edge_lo", "edge_hi"]) && roles.contains(&"interior"),
        "{roles:?}"
    );
    // the first edge's two sides have the two signatures, every parameter written out
    assert_eq!(pts[0].get("failure").and_then(Json::text), Some(AGREE));
    assert_eq!(pts[1].get("failure").and_then(Json::text), Some("R"));
    assert_eq!(
        pts[0]
            .get("params")
            .unwrap()
            .get("fillet")
            .and_then(Json::num),
        Some(1.0)
    );
    // the same signature gets the same id on another run
    let again = sum.proposals("map", "run2", "sample", "pin1");
    assert_eq!(again[0].get("id"), p.get("id"));
}

#[test]
fn a_line_survives_its_json() {
    let sp = spec(&["w=3"], &Design::OneAtATime);
    let (lines, _) = run_all(&sp, &mut Cache::new(), (0, 1));
    for l in lines {
        let j = Json::parse(&l.json().line()).unwrap();
        assert_eq!(Line::from_json(&j), Some(l));
    }
}

#[test]
fn designs_are_deterministic_and_leave_the_defaults_first() {
    let d = defaults();
    let oat = contexts(
        &d,
        &[
            parse_ctx("w=6,3,12").unwrap(),
            parse_ctx("fillet=0.5,2").unwrap(),
        ],
        &Design::OneAtATime,
    )
    .unwrap();
    assert_eq!(
        oat.len(),
        1 + 2 + 2,
        "the default value of w gives no context of its own"
    );
    assert!(oat[0].is_empty());
    let grid = contexts(
        &d,
        &[
            parse_ctx("w=3,12").unwrap(),
            parse_ctx("fillet=0.5,2").unwrap(),
        ],
        &Design::Grid,
    )
    .unwrap();
    assert_eq!(grid.len(), 4);
    let ctx = [
        parse_ctx("w=2:14").unwrap(),
        parse_ctx("fillet=0.2:2.8").unwrap(),
    ];
    let s1 = contexts(&d, &ctx, &Design::Sample { count: 8, seed: 7 }).unwrap();
    assert_eq!(
        s1,
        contexts(&d, &ctx, &Design::Sample { count: 8, seed: 7 }).unwrap()
    );
    assert_ne!(
        s1,
        contexts(&d, &ctx, &Design::Sample { count: 8, seed: 8 }).unwrap()
    );
    // stratified: one w in each eighth of 2..14
    let mut strata: Vec<usize> = s1
        .iter()
        .map(|p| ((num(p, "w") - 2.0) / 1.5) as usize)
        .collect();
    strata.sort_unstable();
    assert_eq!(strata, (0..8).collect::<Vec<_>>());
    assert!(
        contexts(&d, &ctx, &Design::OneAtATime).is_err(),
        "a range needs the sample design"
    );
}

#[test]
fn a_spec_names_parameters_the_case_has() {
    let ok = spec(&["w=3"], &Design::OneAtATime);
    assert!(check_spec(&ok, &params()).is_ok());
    let mut bad = ok.clone();
    bad.axes = vec![Axis::parse("nope=0:1:3").unwrap()];
    assert!(check_spec(&bad, &params()).is_err());
    bad.axes = vec![Axis::parse("angle=0:400:3").unwrap()];
    assert!(check_spec(&bad, &params()).unwrap_err().contains("outside"));
    let mut both = ok.clone();
    both.contexts = vec![Point::from([("angle".to_string(), Value::Num(5.0))])];
    assert!(check_spec(&both, &params()).unwrap_err().contains("both"));
    let mut out = ok;
    out.contexts = vec![Point::from([("w".to_string(), Value::Num(99.0))])];
    assert!(check_spec(&out, &params()).is_err());
}

fn line(case: &str, scx: Json, pin: Json) -> Json {
    Json::obj()
        .with("case", case)
        .with("scx", scx)
        .with("pin", pin)
        .with("pin_vs_scx", "agree")
}

fn good_scx(volume: f64) -> Json {
    Json::obj()
        .with("outcome", "warned")
        .with("findings", Vec::<Json>::new())
        .with("undecided", 0_u64)
        .with("volume", volume)
        .with("volume_error", 1e-7)
        .with("faces", 11_u64)
        .with("edges", 30_u64)
        .with("owed", vec![Json::from("RailBand")])
}

fn good_pin(volume: f64) -> Json {
    Json::obj()
        .with("outcome", "valid")
        .with("valid", true)
        .with("volume", volume)
        .with("faces", 13_u64)
        .with("edges", 36_u64)
}

fn refused(node: u64, name: &str) -> Json {
    Json::obj().with("outcome", name).with(
        "not_made",
        Json::obj()
            .with("node", node)
            .with("kind", "defect")
            .with("name", name),
    )
}

#[test]
fn a_signature_names_the_failing_op_each_kernels_outcome_and_who_is_wrong() {
    // sampling debt, face counts and surface kinds are not failures
    let agree = signature::of(&line("c", good_scx(100.0), good_pin(100.0 + 3e-10)));
    assert_eq!(agree.failure, AGREE);
    assert!(
        agree.fine.contains("owed=RailBand") && agree.fine.contains("11f30e"),
        "{}",
        agree.fine
    );
    let other = signature::of(&line(
        "c",
        good_scx(100.0).with("owed", Vec::<Json>::new()),
        good_pin(100.0),
    ));
    assert_eq!(other.failure, agree.failure);
    assert_ne!(other.fine, agree.fine);
    // scx refuses where the pin builds
    let a = signature::of(&line("c", refused(3, "blend_trim"), good_pin(100.0)));
    assert_eq!(
        a.failure,
        "c|op=3|scx=refused:defect:blend_trim|pin=ok|wrong=scx"
    );
    // one more node's refusal is another signature
    let b = signature::of(&line("c", refused(4, "blend_trim"), good_pin(100.0)));
    assert_ne!(a.failure, b.failure);
    // the pin refuses where scx builds
    let c = signature::of(&line("c", good_scx(100.0), refused(2, "pin_fail")));
    assert!(c.failure.ends_with("wrong=pin"), "{}", c.failure);
    // both refuse
    let d = signature::of(&line("c", refused(3, "x"), refused(3, "y")));
    assert!(d.failure.ends_with("wrong=both"), "{}", d.failure);
    // scx's check finds a fault
    let e = signature::of(&line(
        "c",
        good_scx(100.0).with("findings", vec![Json::from("gap")]),
        good_pin(100.0),
    ));
    assert!(
        e.failure.contains("scx=invalid:gap") && e.failure.ends_with("wrong=scx"),
        "{}",
        e.failure
    );
    // both build and check, volumes 1 mm3 apart
    let f = signature::of(&line("c", good_scx(100.0), good_pin(101.0)));
    assert!(
        f.failure.ends_with("wrong=volume|volumes=differ"),
        "{}",
        f.failure
    );
    // the script's own refusal drops its numbers
    assert_eq!(
        signature::domain("the box's half-diagonal 8.3 reaches past 0.95").failure,
        signature::domain("the box's half-diagonal 9.12 reaches past 0.95").failure
    );
}
