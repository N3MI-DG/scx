// Written for solidcorex. Apache-2.0.
//! The lab's `revolve` and the case `spikes`: a spindle and a frustum by their closed forms, a
//! profile across the axis refused, the spindles counted with none standing twice, and the
//! union's volume by an integral over directions that no kernel takes part in.

use scx_lab::case::{Node, Value};
use scx_lab::points::MEASURE_GAP;
use scx_lab::run::{Mode, ModeReport, run};
use scx_lab::taper::Profile;
use scx_lab::{Case, Point, load};
use scx_num::fmath;

const CASE: &str = include_str!("../cases/spikes.rhai");
const PI: f64 = core::f64::consts::PI;

fn at(pairs: &[(&str, f64)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), Value::Num(*v)))
        .collect()
}

fn case(source: &str, point: &Point) -> Case {
    load(source, point).unwrap_or_else(|e| unreachable!("{e}"))
}

/// `case` under Sample: the shown body's report.
fn sample(case: &Case) -> ModeReport {
    let r = run(case, &[Mode::Sample]);
    r.modes.into_iter().next().unwrap_or_else(|| unreachable!())
}

fn volume(m: &ModeReport) -> f64 {
    m.volume.map_or(f64::NAN, |(v, _)| v)
}

fn close(got: f64, want: f64, rel: f64) -> bool {
    (got - want).abs() <= rel * want
}

/// The counts x, y, z1, z2 at a point.
fn counts(n: [f64; 4]) -> Point {
    at(&[("x", n[0]), ("y", n[1]), ("z1", n[2]), ("z2", n[3])])
}

/// The spindles of `case`: each one's axis (its frame's y).
fn spindles(case: &Case) -> Vec<[f64; 3]> {
    case.nodes
        .iter()
        .filter_map(|n| match n {
            Node::Revolved(r) => scx_lab::run::frame(&r.at),
            _ => None,
        })
        .map(|f| f.y().as_vec().to_array())
        .collect()
}

/// The arc's radius and its centre's distance past the axis.
fn arc(chord: f64, apothem: f64) -> (f64, f64) {
    let h = chord / 2.0;
    let r = (h * h + apothem * apothem) / (2.0 * apothem);
    (r, r - apothem)
}

/// The spindles of `case` with their sizes: axis, chord, apothem.
fn sized(case: &Case) -> Vec<([f64; 3], f64, f64)> {
    let sizes = case.nodes.iter().filter_map(|n| match n {
        Node::Revolved(r) => match &r.profile {
            Profile::ArcPolygon { corners, through } => {
                Some((corners.iter().map(|c| c[1].abs()).sum::<f64>(), through[0]))
            }
            _ => None,
        },
        _ => None,
    });
    spindles(case)
        .into_iter()
        .zip(sizes)
        .map(|(a, (c, s))| (a, c, s))
        .collect()
}

/// The volume of the union of `spindles` (axis, chord, apothem), by the midpoint rule over directions (polar angle and azimuth): each
/// spindle is star-shaped about the middle, its reach at the angle `p` from its axis the root `t`
/// of `(t sin p + d)^2 + (t cos p)^2 = r^2`.
fn star(spindles: &[([f64; 3], f64, f64)]) -> f64 {
    const N: usize = 700;
    let spindles: Vec<_> = spindles.iter().map(|&(b, c, a)| (b, arc(c, a))).collect();
    let mut sum = 0.0;
    for i in 0..N {
        let t = PI * (i as f64 + 0.5) / N as f64;
        let (z, w) = (fmath::cos(t), fmath::sin(t));
        for j in 0..2 * N {
            let a = PI * (j as f64 + 0.5) / N as f64;
            let v = [w * fmath::cos(a), w * fmath::sin(a), z];
            let reach = spindles
                .iter()
                .map(|&(b, (r, d))| {
                    let c = v[0] * b[0] + v[1] * b[1] + v[2] * b[2];
                    let s = (1.0 - c * c).max(0.0).sqrt();
                    (d * d * s * s + r * r - d * d).sqrt() - d * s
                })
                .fold(0.0, f64::max);
            sum += w * reach * reach * reach / 3.0;
        }
    }
    sum * (PI / N as f64) * (PI / N as f64)
}

#[test]
fn one_spindle_is_the_arc_turned_about_its_chord() {
    let c = case(CASE, &counts([1.0, 1.0, 0.0, 0.0]));
    assert_eq!(spindles(&c).len(), 1);
    let m = sample(&c);
    assert_eq!(m.outcome.rank, 4, "{:?}", m.outcome);
    // 2 pi int_0^h (sqrt(r^2 - z^2) - d)^2 / 2 dz, twice
    let (h, (r, d)) = (20.0, arc(40.0, 5.0));
    let want = 2.0
        * PI
        * (r * r * h - h * h * h / 3.0 - d * (h * d + r * r * fmath::asin(h / r)) + d * d * h);
    // SolidCraft's measure of the design's spindle
    assert!(close(want, 1705.1312236608435, 1e-9), "{want}");
    assert!(close(volume(&m), want, 1e-9), "{} {want}", volume(&m));
}

#[test]
fn the_axis_is_the_frames_y_and_a_line_off_it_makes_a_cone() {
    // a trapezium 3 wide at the bottom, 1 at the top, 6 high: the frustum pi 6 (9 + 3 + 1) / 3
    let script = |x: f64| {
        format!(
            "describe(\"t\", \"t\"); show(revolve(frame([1.0, 2.0, 3.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]), \
             polygon([[{x:?}, 0.0], [3.0, 0.0], [1.0, 6.0], [{x:?}, 6.0]])));"
        )
    };
    let c = case(&script(0.0), &Point::new());
    assert!(
        spindles(&c)
            .iter()
            .all(|a| close(a[2], 1.0, 1e-15) && a[0] == 0.0),
        "{:?}",
        spindles(&c)
    );
    let m = sample(&c);
    assert!(close(volume(&m), 26.0 * PI, 1e-9), "{}", volume(&m));
    // across the axis: refused at its node, never a body
    let m = sample(&case(&script(-1.0), &Point::new()));
    assert_eq!(m.outcome.rank, 0, "{:?}", m.outcome);
    assert_eq!(
        m.not_made.map(|n| (n.node, n.kind)),
        Some((0, "refused".to_string()))
    );
}

#[test]
fn a_spindle_standing_already_is_skipped() {
    for (n, want) in [
        // the design: z, x, y (z1 and z2 are z again)
        ([2.0, 2.0, 1.0, 1.0], 3),
        ([2.0, 2.0, 0.0, 0.0], 3),
        ([3.0, 2.0, 0.0, 0.0], 4),
        // the four rings share z alone: no other line lies in two of their planes
        ([2.0, 2.0, 2.0, 2.0], 5),
        ([12.0, 12.0, 12.0, 12.0], 45),
    ] {
        let axes = spindles(&case(CASE, &counts(n)));
        assert_eq!(axes.len(), want, "{n:?}");
        for (i, a) in axes.iter().enumerate() {
            for b in axes.iter().skip(i + 1) {
                let dot = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
                // the nearest two: 15 degrees from z in planes 45 degrees apart, over 10 degrees
                assert!(
                    dot.abs() < fmath::cos(10f64.to_radians()),
                    "{n:?}: {a:?} {b:?}"
                );
            }
        }
    }
}

#[test]
fn the_union_has_the_volume_of_its_directions() {
    // the integral itself, on one spindle
    let one = star(&[([0.0, 0.0, 1.0], 40.0, 5.0)]);
    assert!(close(one, 1705.1312236608435, MEASURE_GAP / 4.0), "{one}");
    // not y = 1 (two equal spindles touching at two points): its Full check takes over a minute
    // (the case's header)
    for n in [[2.0, 2.0, 1.0, 1.0], [2.0, 2.0, 2.0, 2.0]] {
        let c = case(CASE, &counts(n));
        let m = sample(&c);
        assert!(m.outcome.rank >= 3, "{n:?}: {:?}", m.outcome);
        let want = star(&sized(&c));
        assert!(
            close(volume(&m), want, MEASURE_GAP),
            "{n:?}: {} {want}",
            volume(&m)
        );
    }
}

#[test]
fn an_apothem_of_half_the_chord_is_refused() {
    let e = load(CASE, &at(&[("chord_y", 20.0), ("apothem_y", 10.0)]));
    assert!(e.is_err_and(|e| e.message.contains("half the chord")));
}

#[test]
fn each_direction_has_its_own_chord_and_apothem() {
    let mut p = counts([2.0, 2.0, 2.0, 1.0]);
    p.extend(at(&[
        ("chord_x", 60.0),
        ("apothem_x", 6.0),
        ("chord_y", 30.0),
        ("apothem_y", 4.0),
        ("chord_z", 50.0),
        ("apothem_z", 5.0),
    ]));
    let c = case(CASE, &p);
    let got = sized(&c);
    let q = 0.5f64.sqrt();
    // the one on z and z1's copy take z's
    for (axis, chord, apothem) in [
        ([0.0, 0.0, 1.0], 50.0, 5.0),
        ([1.0, 0.0, 0.0], 60.0, 6.0),
        ([0.0, 1.0, 0.0], 30.0, 4.0),
        ([q, q, 0.0], 50.0, 5.0),
    ] {
        let along = |a: [f64; 3]| (a[0] * axis[0] + a[1] * axis[1] + a[2] * axis[2]).abs();
        assert!(
            got.iter()
                .any(|&(a, c, s)| along(a) > 1.0 - 1e-12 && c == chord && s == apothem),
            "{axis:?}: {got:?}"
        );
    }
    assert_eq!(got.len(), 4);
    let m = sample(&c);
    assert!(m.outcome.rank >= 3, "{:?}", m.outcome);
    let want = star(&got);
    assert!(
        close(volume(&m), want, MEASURE_GAP),
        "{} {want}",
        volume(&m)
    );
}

#[test]
fn a_seam_turns_about_its_own_spindle_and_the_solid_stays() {
    // each spindle's seam side (its frame's x) with the point's seams, by its axis
    let seams = |p: &Point| -> Vec<([f64; 3], [f64; 3])> {
        case(CASE, p)
            .nodes
            .iter()
            .filter_map(|n| match n {
                Node::Revolved(r) => scx_lab::run::frame(&r.at),
                _ => None,
            })
            .map(|f| (f.y().as_vec().to_array(), f.x().as_vec().to_array()))
            .collect()
    };
    let near = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).all(|(p, q)| (p - q).abs() <= 1e-15);
    // on z, x and y: the design's seams, then x's turned a quarter, y's a half, z's an eighth
    let q = 0.5f64.sqrt();
    for (turn, want) in [
        (
            [0.0; 3],
            [[1.0, 0.0, 0.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]],
        ),
        (
            [90.0, 180.0, 45.0],
            [[q, q, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]],
        ),
    ] {
        let p = at(&[
            ("seam_x", turn[0]),
            ("seam_y", turn[1]),
            ("seam_z", turn[2]),
        ]);
        let got = seams(&p);
        assert_eq!(got.len(), 3);
        for (&(_, s), w) in got.iter().zip(want) {
            assert!(near(s, w), "{turn:?}: {got:?}");
        }
        for (&(a, _), w) in got
            .iter()
            .zip([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0]])
        {
            assert!(near(a, w), "{turn:?}: {got:?}");
        }
    }
    let c = case(
        CASE,
        &at(&[("seam_x", 30.0), ("seam_y", 75.0), ("seam_z", 200.0)]),
    );
    let m = sample(&c);
    assert!(m.outcome.rank >= 3, "{:?}", m.outcome);
    let want = star(&sized(&c));
    assert!(
        close(volume(&m), want, MEASURE_GAP),
        "{} {want}",
        volume(&m)
    );
}

#[test]
fn a_count_is_a_whole_number() {
    for (name, v) in [("x", 2.4), ("y", 1.5), ("z1", 0.5), ("z2", 11.999)] {
        let e = load(CASE, &at(&[(name, v)]));
        assert!(
            e.is_err_and(|e| e.message.contains("outside its range")),
            "{name} {v}"
        );
        assert!(load(CASE, &at(&[(name, 12.0)])).is_ok(), "{name}");
    }
    // the lab's own refusals: a sweep's value between, ends that are not whole, no true or false
    let script = |opts: &str, tail: &str| {
        format!(
            "describe(\"t\", \"t\"); let n = param(\"n\", 2.0, #{{ min: 1.0, {opts} }}); \
             show(sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), n)); {tail}"
        )
    };
    let bad = |s: String| load(&s, &Point::new()).err().map(|e| e.message);
    assert_eq!(bad(script("max: 3.0, whole: true", "")), None);
    assert_eq!(
        bad(script(
            "max: 3.5, whole: false",
            "sweep(\"s\", #{ n: [1.5] });"
        )),
        None
    );
    for s in [
        script("max: 3.0, whole: true", "sweep(\"s\", #{ n: [1.0, 1.5] });"),
        script("max: 3.0, whole: true", "gate(#{ n: 1.5 });"),
        script("max: 3.5, whole: true", ""),
        script("max: 3.0, whole: 1", ""),
    ] {
        assert!(bad(s.clone()).is_some(), "{s}");
    }
}
