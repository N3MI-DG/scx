// Written for solidcorex. Apache-2.0.
//! The proved gap between two edges (`scx_lab::gap`): a deviation between samples is found,
//! a run within the reach is proved, an exhausted budget proves nothing, and collapsed edges
//! are compared by where they are.

use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_lab::gap::{Gap, Track, gap};
use scx_lab::run::{Mode, shown_body};
use scx_lab::{Point, load};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};

/// Twice the default resolution (1e-5 mm): the reach of two bodies built at it.
const REACH: f64 = 2e-5;

fn line(y: f64) -> Curve {
    let Ok(l) = Line::through(Point3::new(0.0, y, 0.0), Point3::new(1.0, y, 0.0)) else {
        panic!("a line");
    };
    Curve::Line(l)
}

/// t2's cubic (1218zzCW): knots `[0 x4, .400, .4005, .401, .4015, .402, 1 x4]`, its poles
/// on the x axis at their Greville abscissae but pole 4 raised to y = `bump`. At t = .401
/// it stands `bump * 2/3` off the line (0.001 for 0.0015), between every sample of the old
/// sampled compare.
fn bumped(bump: f64) -> Curve {
    let knots = vec![
        0.0, 0.0, 0.0, 0.0, 0.400, 0.4005, 0.401, 0.4015, 0.402, 1.0, 1.0, 1.0, 1.0,
    ];
    let poles: Vec<[f64; 3]> = (0..9)
        .map(|i| {
            let g = knots
                .get(i + 1..i + 4)
                .map_or(0.0, |k| k.iter().sum::<f64>() / 3.0);
            [g, if i == 4 { bump } else { 0.0 }, 0.0]
        })
        .collect();
    let c = KnotVector::new(3, knots).and_then(|k| NurbsCurve::new(k, poles, None));
    let Ok(c) = c else {
        panic!("the cubic: {c:?}");
    };
    Curve::Nurbs(Arc::new(c))
}

fn gap_of(a: &Curve, b: &Curve, budget: u64) -> Gap {
    let (ta, tb) = (Track::curve(1, a, 0.0, 1.0), Track::curve(2, b, 0.0, 1.0));
    gap(&ta, &tb, REACH, &mut Budget::new(budget), &Stop::new())
}

#[test]
fn a_bump_between_the_samples_is_proved_apart() {
    let (cubic, flat) = (bumped(0.0015), line(0.0));
    // The old sampled compare reads the two as one curve: every dense point of the cubic
    // has y = 0.
    let (ta, tb) = (
        Track::curve(1, &cubic, 0.0, 1.0),
        Track::curve(2, &flat, 0.0, 1.0),
    );
    assert!(ta.sampled_gap(&tb) < 1e-12, "{}", ta.sampled_gap(&tb));
    // The proof finds the bump: a point of the cubic on the bump's spans proved past the
    // reach, and no farther than the bump's height.
    let g = gap_of(&cubic, &flat, scx_lab::gap::WORK);
    let Gap::Apart(w) = g else {
        panic!("not proved apart: {g:?}");
    };
    assert_eq!(w.side, 0, "{w:?}");
    assert!(w.t > 0.4 && w.t < 0.402, "{w:?}");
    assert!(w.at_least > REACH && w.at_least <= 1e-3 + 1e-12, "{w:?}");
    // Either way round.
    let g = gap_of(&flat, &cubic, scx_lab::gap::WORK);
    assert!(matches!(g, Gap::Apart(_)), "{g:?}");
}

#[test]
fn a_bump_inside_the_reach_is_proved_within() {
    // 1e-5 * 2/3 off at most: inside the reach.
    let g = gap_of(&bumped(1e-5), &line(0.0), scx_lab::gap::WORK);
    assert_eq!(g, Gap::Within);
    // The same cubic against itself.
    let c = bumped(0.0015);
    assert_eq!(gap_of(&c, &c, scx_lab::gap::WORK), Gap::Within);
}

#[test]
fn a_parallel_line_is_within_or_apart_by_its_offset() {
    assert_eq!(
        gap_of(&line(0.0), &line(1.5e-5), scx_lab::gap::WORK),
        Gap::Within
    );
    let g = gap_of(&line(0.0), &line(3e-5), scx_lab::gap::WORK);
    assert!(
        matches!(g, Gap::Apart(w) if w.at_least > REACH && w.at_least <= 3e-5),
        "{g:?}"
    );
}

#[test]
fn no_work_left_proves_nothing() {
    let c = bumped(0.0015);
    assert_eq!(gap_of(&c, &c, 0), Gap::Unresolved);
    assert_eq!(gap_of(&c, &line(0.0), 0), Gap::Unresolved);
}

#[test]
fn collapsed_edges_are_compared_where_they_are() {
    let source = "describe(\"ball\", \"a sphere\"); show(sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 2.0));";
    let body = load(source, &Point::new())
        .ok()
        .and_then(|c| shown_body(&c, Mode::Prove).ok());
    let Some(body) = body else {
        panic!("no sphere");
    };
    let tracks: Vec<Track<'_>> = body.edges().map(Track::of).collect();
    let poles: Vec<&Track<'_>> = tracks.iter().filter(|t| t.collapsed()).collect();
    let seam = tracks.iter().find(|t| !t.collapsed());
    let ([north, south], Some(seam)) = (poles.as_slice(), seam) else {
        panic!("a sphere has a seam and two poles: {tracks:?}");
    };
    let mut budget = Budget::new(scx_lab::gap::WORK);
    let stop = Stop::new();
    assert_eq!(gap(north, north, REACH, &mut budget, &stop), Gap::Within);
    // The two poles are a diameter apart, not one point.
    let g = gap(north, south, REACH, &mut budget, &stop);
    assert!(
        matches!(g, Gap::Apart(w) if (w.at_least - 4.0).abs() < 1e-9),
        "{g:?}"
    );
    assert_eq!(gap(north, seam, REACH, &mut budget, &stop), Gap::Unlike);
}
