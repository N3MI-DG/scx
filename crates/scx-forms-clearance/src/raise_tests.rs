// Written for solidcorex. Apache-2.0.
//! The pin's `form_clearance/raise.rs` tests (#32523) on the test kit's blocks; the second half
//! of the pin's `raises_of_what_is_not_there_are_refused`, on a sheet, is in
//! `scx-surfacing/tests/forms_clearance.rs` (a sheet is made by `scx-make`, a later layer).

use super::*;
use crate::clearance::{Answer, MAX_LOOKS, clearance};
use scx_brep::Document;
use scx_forms_model::cage::{Primitive, build};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_testkit::bodies::made::block;

const WANT: Want = Want {
    offset: 1.0,
    tolerance: 0.005,
};

fn cage(primitive: Primitive, size: f64, spans: usize) -> Cage {
    let made = build(primitive, [size; 3], [spans; 3], [0.0; 2], &[]).unwrap();
    Cage::new(made.points, made.faces)
}

/// A block from `corner` of `size` along the world's axes.
fn cuboid(corner: Vec3, size: [f64; 3]) -> Brep {
    let frame = Frame::new(Point3::ORIGIN + corner, Vec3::Z, Vec3::X).unwrap();
    block(&frame, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// A raise for every control point, along `way`.
fn each(cage: &Cage, way: impl Fn(Vec3) -> Vec3) -> Vec<Vec<(usize, Vec3)>> {
    let points = cage.points.iter().enumerate();
    points
        .map(|(i, &p)| vec![(i, way(p - Point3::ORIGIN))])
        .collect()
}

fn made(cage: &Cage, raises: &[Vec<(usize, Vec3)>], by: &[f64]) -> Cage {
    let mut out = cage.clone();
    for (moves, &r) in raises.iter().zip(by) {
        for &(i, way) in moves {
            out.points[i] += way * r;
        }
    }
    out
}

fn proof(body: &Brep, cage: &Cage, faces: &[usize], looks: &mut usize) -> crate::Clearance {
    clearance(body, (cage, 0.0), faces, WANT, looks, &Stop::new()).unwrap()
}

#[test]
fn a_flat_panel_is_lifted_by_what_is_missing() {
    let looks = &mut { MAX_LOOKS };
    let stop = Stop::new();
    let b = cuboid(Vec3::new(-50.0, -50.0, -20.0), [100.0, 100.0, 20.0]);
    let mut low = cage(Primitive::Plane, 40.0, 4);
    for p in &mut low.points {
        p.z = 0.7;
    }
    let all: Vec<usize> = (0..low.faces.len()).collect();
    let raises = each(&low, |_| Vec3::Z);
    let found = raise(&b, (&low, 0.0), &all, WANT, (&raises, 5.0), looks, &stop).unwrap();
    assert!(found.enough, "{found:?}");
    // 0.3 mm is missing everywhere: no point need rise by much more, and none is left out
    assert!(
        found.raises.iter().all(|r| (0.2..0.45).contains(r)),
        "{found:?}"
    );
    let lifted = made(&low, &raises, &found.raises);
    assert_eq!(proof(&b, &lifted, &all, looks).answer, Answer::Kept);
    // with a tenth of a millimetre to go it cannot be, and no raise goes past it
    let found = raise(&b, (&low, 0.0), &all, WANT, (&raises, 0.1), looks, &stop).unwrap();
    assert!(
        !found.enough && found.raises.iter().all(|&r| r <= 0.1),
        "{found:?}"
    );
    // one corner alone hardly moves the far side: given up at the first look
    let one = (&raises[..1], 5.0);
    let found = raise(&b, (&low, 0.0), &all, WANT, one, looks, &stop).unwrap();
    assert!(!found.enough && found.rounds == 1, "{found:?}");
    // a search takes no more than half of the looks left
    let mut few = 20;
    let found = raise(&b, (&low, 0.0), &all, WANT, (&raises, 5.0), &mut few, &stop).unwrap();
    assert!((10..20).contains(&few), "{few}: {found:?}");
}

#[test]
fn a_ball_round_a_box_is_raised_to_its_offset_and_not_past_it() {
    let looks = &mut { MAX_LOOKS };
    let b = cuboid(Vec3::new(-10.0, -10.0, -10.0), [20.0; 3]);
    let ball = cage(Primitive::Quadball, 30.0, 4);
    let all: Vec<usize> = (0..ball.faces.len()).collect();
    let before = proof(&b, &ball, &all, looks);
    assert_eq!(before.answer, Answer::Broken, "the box's corners stick out");
    let raises = each(&ball, |p| *p.normalized().unwrap());
    let found = raise(
        &b,
        (&ball, 0.0),
        &all,
        WANT,
        (&raises, 12.0),
        looks,
        &Stop::new(),
    );
    let found = found.unwrap();
    assert!(found.enough, "{found:?}");
    let raised = made(&ball, &raises, &found.raises);
    let kept = proof(&b, &raised, &all, looks);
    assert_eq!(kept.answer, Answer::Kept, "{kept:?}");
    assert!(kept.least.unwrap().0 < 1.02, "{kept:?}");
}

/// Each row's lifts and need, the cap, and the raises by hand.
#[test]
fn least_raises_are_the_smallest_that_meet_every_need() {
    type Case = (&'static [(&'static [(usize, f64)], f64)], f64, [f64; 2]);
    let cases: [Case; 9] = [
        // two equal raises share
        (&[(&[(0, 1.0), (1, 1.0)], 2.0)], 100.0, [1.0, 1.0]),
        // the nearest point of the line r0 + r1 = 3
        (
            &[(&[(0, 1.0)], 1.0), (&[(0, 1.0), (1, 1.0)], 3.0)],
            100.0,
            [1.5, 1.5],
        ),
        // r0 >= 2 already meets r0 + r1 >= 1
        (
            &[(&[(0, 1.0)], 2.0), (&[(0, 1.0), (1, 1.0)], 1.0)],
            100.0,
            [2.0, 0.0],
        ),
        // half a lift needs twice the raise; a met need and a row nothing lifts raise nothing
        (
            &[(&[(0, 0.5)], 1.0), (&[(1, 1.0)], -1.0), (&[], 5.0)],
            100.0,
            [2.0, 0.0],
        ),
        // r1 lowers the first place by half of itself, and has to be 1
        (
            &[(&[(0, 1.0), (1, -0.5)], 1.0), (&[(1, 1.0)], 1.0)],
            100.0,
            [1.5, 1.0],
        ),
        // alone (0.5, -0.5), and no raise is negative
        (&[(&[(0, 1.0), (1, -1.0)], 1.0)], 100.0, [1.0, 0.0]),
        // alone (2.4, 1.2); what the cap takes from r0 is r1's
        (&[(&[(0, 1.0), (1, 0.5)], 3.0)], 2.0, [2.0, 2.0]),
        // a cap too low for it holds
        (&[(&[(0, 1.0), (1, 0.5)], 3.0)], 1.0, [1.0, 1.0]),
        (&[], 1.0, [0.0, 0.0]),
    ];
    for (rows, cap, by_hand) in cases {
        let made = |&(weights, need): &(&[(usize, f64)], f64)| Row {
            weights: weights.to_vec(),
            need,
        };
        let made: Vec<Row> = rows.iter().map(made).collect();
        let found = least_raises(&Stop::new(), &made, 2, cap).unwrap();
        for (x, y) in found.iter().zip(by_hand) {
            assert!((x - y).abs() < 1e-6, "{rows:?}: {found:?}");
        }
    }
}

#[test]
fn raises_of_what_is_not_there_are_refused() {
    let b = cuboid(Vec3::ZERO, [1.0; 3]);
    let panel = cage(Primitive::Plane, 40.0, 2);
    for (id, by, cap) in [
        (99, Vec3::Z, 1.0),
        (0, Vec3::Z * f64::NAN, 1.0),
        (0, Vec3::Z, f64::NAN),
    ] {
        let raises = [vec![(id, by)]];
        let looks = &mut { MAX_LOOKS };
        let found = raise(
            &b,
            (&panel, 0.0),
            &[0],
            WANT,
            (&raises, cap),
            looks,
            &Stop::new(),
        );
        assert!(
            matches!(found, Err(ClearanceError::Invalid { .. })),
            "{found:?}"
        );
    }
}
