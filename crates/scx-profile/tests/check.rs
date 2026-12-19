// Written for solidcorex. Apache-2.0.
//! The app's checks on loose pieces and the chord for a stray cubic (PF5068, research 107
//! slice S1). SolidCraft 22d4cd3e4c has no unit tests of these; each case here states its
//! answer from the rule.

use core::f64::consts::TAU;

use scx_num::vector2d::Point2;
use scx_profile::{ProfileError, Seg2, check_coordinates, cubic_cleanup_chord};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

#[test]
fn bezier_makes_the_piece_of_its_degree() {
    let pts = [
        p(0.0, 0.0),
        p(1.0, 1.0),
        p(2.0, 0.0),
        p(3.0, 1.0),
        p(4.0, 0.0),
    ];
    assert!(matches!(Seg2::bezier(&pts[..2]), Ok(Seg2::Line { .. })));
    assert!(matches!(Seg2::bezier(&pts[..3]), Ok(Seg2::Conic { w, .. }) if w == 1.0));
    assert!(matches!(Seg2::bezier(&pts[..4]), Ok(Seg2::Cubic { .. })));
    assert!(matches!(Seg2::bezier(&pts), Ok(Seg2::Bezier(b)) if b.degree() == 4));
    assert_eq!(
        Seg2::bezier(&pts[..1]),
        Err(ProfileError::BezierDegree { degree: 0 })
    );
    assert_eq!(
        Seg2::bezier(&[p(0.0, 0.0); 11]),
        Err(ProfileError::BezierDegree { degree: 10 })
    );
}

#[test]
fn check_names_the_first_rule_broken() {
    let max = 1e7;
    assert_eq!(check_coordinates([1.0, -1e7], max), Ok(()));
    assert_eq!(
        check_coordinates([1.0, 2e7], max),
        Err(ProfileError::Coordinate)
    );
    assert_eq!(
        check_coordinates([f64::NAN], max),
        Err(ProfileError::Coordinate)
    );
    let line = |b: Point2| Seg2::Line { a: p(0.0, 0.0), b };
    assert_eq!(line(p(1.0, 0.0)).check(max), Ok(()));
    assert_eq!(line(p(0.0, 0.0)).check(max), Err(ProfileError::Collapsed));
    assert_eq!(
        line(p(f64::INFINITY, 0.0)).check(max),
        Err(ProfileError::Coordinate)
    );
    let arc = |radius, start, sweep| Seg2::Arc {
        centre: p(1.0, 2.0),
        radius,
        start,
        sweep,
    };
    assert_eq!(arc(2.0, 0.5, TAU).check(max), Ok(()));
    assert_eq!(
        arc(1e-13, 0.5, 1.0).check(max),
        Err(ProfileError::ArcRadius)
    );
    assert_eq!(arc(2e7, 0.5, 1.0).check(max), Err(ProfileError::ArcRadius));
    assert_eq!(arc(2.0, 2e6, 1.0).check(max), Err(ProfileError::ArcStart));
    assert_eq!(arc(2.0, 0.5, 0.0).check(max), Err(ProfileError::ArcSweep));
    assert_eq!(
        arc(2.0, 0.5, TAU + 1e-9).check(max),
        Err(ProfileError::ArcSweep)
    );
    let conic = |w| Seg2::Conic {
        a: p(0.0, 0.0),
        apex: p(1.0, 1.0),
        b: p(2.0, 0.0),
        w,
    };
    assert_eq!(conic(0.5).check(max), Ok(()));
    assert_eq!(conic(0.0).check(max), Err(ProfileError::ConicWeight));
    assert_eq!(conic(1e13).check(max), Err(ProfileError::ConicWeight));
    let low = Seg2::bezier(&[p(0.0, 0.0), p(1.0, 1.0), p(2.0, 0.0)]).map(|s| match s {
        Seg2::Conic { a, apex, b, .. } => scx_profile::Bezier::new(&[a, apex, b]).map(Seg2::Bezier),
        other => Ok(other),
    });
    assert!(
        matches!(low, Ok(Ok(ref s)) if s.check(max) == Err(ProfileError::BezierDegree { degree: 2 }))
    );
}

/// A cubic whose first handle points back along a 10 long chord by 0.001, and which strays
/// at most 0.001 from it, is replaced by the chord at tolerance 0.01: alone, and beside a
/// line 1 away; not beside a line 0.005 away (inside the grown box), not at tolerance 1e-4
/// (the hull strays more), and a plain cubic (handles forward, longer than the tolerance) is
/// not suspect.
#[test]
fn a_stray_cubic_gives_way_to_its_chord_only_when_proved_clear() {
    let stray = [p(0.0, 0.0), p(-0.001, 0.0005), p(9.0, 0.001), p(10.0, 0.0)];
    assert!(cubic_cleanup_chord(stray, 0.01, &[]));
    let line = |y| {
        vec![Seg2::Line {
            a: p(0.0, y),
            b: p(10.0, y),
        }]
    };
    assert!(cubic_cleanup_chord(stray, 0.01, &[line(1.0)]));
    assert!(!cubic_cleanup_chord(stray, 0.01, &[line(0.005)]));
    assert!(!cubic_cleanup_chord(stray, 1e-4, &[]));
    let plain = [p(0.0, 0.0), p(3.0, 0.001), p(7.0, 0.001), p(10.0, 0.0)];
    assert!(!cubic_cleanup_chord(plain, 0.01, &[]));
    let arc = vec![Seg2::Arc {
        centre: p(50.0, 50.0),
        radius: 1.0,
        start: 0.0,
        sweep: 1.0,
    }];
    assert!(!cubic_cleanup_chord(stray, 0.01, &[arc]));
}
