// Written for solidcorex. Apache-2.0.
//! The pin's sampled span test and the refit of a loose traced branch (BO40), on two planes
//! whose intersection is a line: every answer is worked by hand.

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Plane, Surface};

use scx_num::cert::Owed;
use scx_ssi::SsiError;
use scx_ssi::analytic::Contact;
use scx_ssi::general::{Taken, refit, sampled_deviation};

/// The bar the tests judge by: the boolean's half zone.
const TOL: f64 = 5e-6;

/// `z = 0` (uv the world's x and y) and `y = 0` (u along x, v along -z): they meet on the x
/// axis, where both pcurves are `(10 t, 0)`.
fn planes() -> [Surface; 2] {
    let side = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    [
        Surface::from(Plane::new(Frame::WORLD)),
        Surface::from(Plane::new(side)),
    ]
}

/// The polyline through `points` on `0..=1`, its knots evenly spaced.
fn polyline<const D: usize>(points: Vec<[f64; D]>) -> NurbsCurve<D> {
    let n = points.len() - 1;
    let mut knots = vec![0.0];
    knots.extend((0..=n).map(|i| i as f64 / n as f64));
    knots.push(1.0);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap()
}

/// The x axis from 0 to 10 in `spans` chords, lifted `lift` off both planes at its middle
/// knot (zero for the intersection itself), with its exact pcurves.
fn branch(spans: usize, lift: f64) -> (NurbsCurve<3>, [Curve2; 2]) {
    let at = |i: usize| 10.0 * i as f64 / spans as f64;
    let curve = polyline(
        (0..=spans)
            .map(|i| {
                let l = if i == spans / 2 { lift } else { 0.0 };
                [at(i), -l, l]
            })
            .collect(),
    );
    let pc = || {
        Curve2::Nurbs(Arc::new(polyline(
            (0..=spans).map(|i| [at(i), 0.0]).collect(),
        )))
    };
    (curve, [pc(), pc()])
}

#[test]
fn the_span_test_takes_the_intersection_and_refuses_a_curve_off_it() {
    let [a, b] = planes();
    let (on, pcurves) = branch(8, 0.0);
    let taken = sampled_deviation(&on, &pcurves, [&a, &b], TOL).unwrap();
    assert_eq!(taken.owed, Owed::TracedSpan);
    let dev = taken.dev;
    assert!(dev < 1e-12, "{dev}");
    // Lifted 1e-4 off both planes at the middle knot: the samples beside it are off by more
    // than the bar.
    let (off, pcurves) = branch(8, 1e-4);
    assert_eq!(sampled_deviation(&off, &pcurves, [&a, &b], TOL), None);
    // Within the bar: taken, its deviation the samples' largest (under the lift).
    let (near, pcurves) = branch(8, 1e-6);
    let dev = sampled_deviation(&near, &pcurves, [&a, &b], TOL)
        .unwrap()
        .dev;
    assert!(dev > 0.0 && dev < 2e-6, "{dev}");
}

#[test]
fn a_branch_of_many_chords_is_refitted_to_few_spans_on_the_same_ends() {
    let [a, b] = planes();
    let (on, pcurves) = branch(4096, 0.0);
    let (curve, fitted, Taken { dev, owed }) = refit(
        &on,
        &pcurves,
        Contact::Transversal,
        [&a, &b],
        TOL,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(dev < TOL, "{dev}");
    assert_eq!(owed, Owed::TracedSpan);
    assert!(curve.knots().len() < 64, "{} knots", curve.knots().len());
    assert_eq!(curve.domain(), on.domain());
    for (f, p) in fitted.iter().zip(&pcurves) {
        assert_eq!(f.domain(), p.domain());
    }
}

/// One behaviour per operation (row PF6291): the refit's answer does not depend on the
/// limit. Every limit that pays for it gives the unlimited refit, curve and work alike; a
/// limit that cannot is the call's exhaustion, never a branch left unrefitted (the refit
/// once took a quarter of what was left, so a limit of twice its work answered `None`).
#[test]
fn a_refit_is_the_same_at_every_limit_that_pays_for_it() {
    // The circle where `z = 0` meets a cylinder of radius 1 (the closed branch below): a
    // refit of many spans, each one budget unit.
    let cylinder = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
    let (guide, pcurves) = closed_branch(&cylinder, 1.0);
    let wall = Surface::from(cylinder);
    let plane = Surface::from(Plane::new(Frame::WORLD));
    let run = |budget: &mut Budget| {
        refit(
            &guide,
            &pcurves,
            Contact::Transversal,
            [&plane, &wall],
            TOL,
            budget,
            &Stop::new(),
        )
    };
    let mut free = Budget::unlimited();
    let (curve, fitted, taken) = run(&mut free).unwrap().unwrap();
    let work = free.used();
    assert!(work > 8, "{work}");
    for limit in [work, work + 1, 2 * work, 4 * work - 1, 100 * work] {
        let mut budget = Budget::new(limit);
        let (c, f, t) = run(&mut budget)
            .unwrap_or_else(|e| panic!("{limit}: {e:?}"))
            .unwrap_or_else(|| panic!("{limit}: not refitted"));
        assert_eq!(
            (c, f, t.dev, t.owed),
            (curve.clone(), fitted.clone(), taken.dev, taken.owed)
        );
        assert_eq!(budget.used(), work, "{limit}");
    }
    for limit in [0, 1, work / 2, work - 1] {
        let got = run(&mut Budget::new(limit));
        assert!(
            matches!(got, Err(SsiError::Budget(_))),
            "{limit}: {:?}",
            got.map(|r| r.is_some())
        );
    }
}

#[test]
fn a_refit_solves_its_spans_onto_the_intersection() {
    let [a, b] = planes();
    // A spike 1e-5 off both planes at the middle knot, twice the bar: the branch only guides
    // the refit, whose span ends are solved onto the x axis, so the spike is gone and the
    // refit is on the intersection.
    let (spike, pcurves) = branch(4096, 1e-5);
    assert_eq!(sampled_deviation(&spike, &pcurves, [&a, &b], TOL), None);
    let (curve, _, Taken { dev, .. }) = refit(
        &spike,
        &pcurves,
        Contact::Transversal,
        [&a, &b],
        TOL,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(dev < 1e-12, "{dev}");
    assert_eq!(curve.domain(), spike.domain());
}

/// `z = 0` twice, with the same uv: the surfaces touch everywhere, their normals parallel,
/// so the x axis is a tangent contact line of the pair (row `PT13f`).
fn touching() -> [Surface; 2] {
    [
        Surface::from(Plane::new(Frame::WORLD)),
        Surface::from(Plane::new(Frame::WORLD)),
    ]
}

#[test]
fn a_tangent_contact_line_is_taken_by_the_pins_measure_and_owes_its_proof() {
    let [a, b] = touching();
    // On both: no first-order solve places a sample (the normals are parallel), so each is
    // judged by the pin's measure, the surface points' distances from each other and the
    // curve: zero here.
    let (on, pcurves) = branch(8, 0.0);
    let taken = sampled_deviation(&on, &pcurves, [&a, &b], TOL).unwrap();
    assert_eq!(taken.owed, Owed::TangentContact);
    assert!(taken.dev < 1e-12, "{}", taken.dev);
    // Lifted 1e-4 off the plane at the middle knot (`z = 1e-4` there): the samples beside it
    // are off by more than the bar, as for a crossing pair.
    let (off, pcurves) = branch(8, 1e-4);
    assert_eq!(sampled_deviation(&off, &pcurves, [&a, &b], TOL), None);
    // Refitted: the span ends solve onto the plane, their tangents the branch's own in the
    // plane; taken, owing the tangent proof.
    let (spike, pcurves) = branch(4096, 1e-5);
    let (curve, _, Taken { dev, owed }) = refit(
        &spike,
        &pcurves,
        Contact::Transversal,
        [&a, &b],
        TOL,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert_eq!(owed, Owed::TangentContact);
    assert!(dev <= TOL, "{dev}");
    assert_eq!(curve.domain(), spike.domain());
}

/// A closed branch (PF2717): the circle where `z = 0` meets the cylinder `wall` about the z
/// axis (of radius `r`), in 4096 chords from `(r, 0, 0)` round to a point `1e-9` rad short of
/// it, so its two ends stand a rounding apart, the later one behind the first along the
/// branch, as a traced loop from a seam node round to it ends. The pcurves are the plane's
/// `(x, y)` and the cylinder's `uv` at each angle and height 0.
fn closed_branch(wall: &Cylinder, r: f64) -> (NurbsCurve<3>, [Curve2; 2]) {
    const SPANS: usize = 4096;
    let short = 1e-9;
    let angle = |i: usize| (core::f64::consts::TAU - short) * i as f64 / SPANS as f64;
    let curve = polyline(
        (0..=SPANS)
            .map(|i| [r * cos(angle(i)), r * sin(angle(i)), 0.0])
            .collect(),
    );
    let on_plane = polyline(
        (0..=SPANS)
            .map(|i| [r * cos(angle(i)), r * sin(angle(i))])
            .collect(),
    );
    let on_wall = polyline(
        (0..=SPANS)
            .map(|i| {
                let uv = wall.from_step(Point2::new(angle(i), 0.0));
                [uv.x, uv.y]
            })
            .collect(),
    );
    (
        curve,
        [on_plane, on_wall].map(|p| Curve2::Nurbs(Arc::new(p))),
    )
}

/// PF2717: the refit of a closed branch keeps its ends' derivatives along the branch. Its two
/// ends are within the bar of each other, but the span between them is the whole loop, not a
/// short one: the chord between them (here pointing back along the branch) is rounding, no
/// direction. Oriented by it, both end derivatives turned against the branch, the refit
/// hooked back at each end, and the imprint walked the loop round the needle's wall the
/// wrong way (the pcurve writer refused it: it wound twice).
#[test]
fn a_closed_branch_is_refitted_with_its_ends_running_along_it() {
    let cylinder = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
    let (guide, pcurves) = closed_branch(&cylinder, 1.0);
    let wall = Surface::from(cylinder);
    let plane = Surface::from(Plane::new(Frame::WORLD));
    let (curve, _, Taken { dev, .. }) = refit(
        &guide,
        &pcurves,
        Contact::Transversal,
        [&plane, &wall],
        TOL,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(dev < TOL, "{dev}");
    let d = curve.domain();
    let along = |t: f64, side: Approach| {
        let [p, d1] = curve.derivs::<2>(t, side).unwrap();
        // The branch runs counter-clockwise about z: its direction at `p` is `(-y, x)`.
        d1[0] * -p[1] + d1[1] * p[0]
    };
    assert!(along(d.min(), Approach::Above) > 0.0);
    assert!(along(d.max(), Approach::Below) > 0.0);
}

/// PF3111: every span of a refit keeps the pin's tangent turn (`test_span_accuracy`'s first
/// test, 20 degrees), not only a span where the surfaces touch. On a crossing of radius 0.01
/// the samples alone pass 16 spans of 22.5 degrees (a Hermite cubic over such an arc is far
/// within the bar); the pin's turn halves each of them, 32 spans round the loop.
#[test]
fn every_span_of_a_refit_turns_no_more_than_the_pins_bound() {
    const R: f64 = 0.01;
    let cylinder = Cylinder::new(Frame::WORLD, Length::from_mm(R), Sense::Forward).unwrap();
    let (guide, pcurves) = closed_branch(&cylinder, R);
    let wall = Surface::from(cylinder);
    let plane = Surface::from(Plane::new(Frame::WORLD));
    let (curve, _, Taken { dev, .. }) = refit(
        &guide,
        &pcurves,
        Contact::Transversal,
        [&plane, &wall],
        TOL,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(dev < TOL, "{dev}");
    // Each span's Bezier points: its tangent leaves along p1 - p0 and arrives along p3 - p2.
    let p = curve.points();
    let spans = (p.len() - 1) / 3;
    let v = |a: [f64; 3], b: [f64; 3]| Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
    let bound = cos(20.0 * core::f64::consts::PI / 180.0);
    for i in 0..spans {
        let (a, b) = (v(p[3 * i], p[3 * i + 1]), v(p[3 * i + 2], p[3 * i + 3]));
        let turn = a.dot(b) / (a.length() * b.length());
        assert!(
            turn >= bound,
            "span {i} of {spans} turns past 20 degrees ({turn})"
        );
    }
    assert_eq!(spans, 32);
}

/// Row PF3655: the chord the field trace wrote before the fix, where the plane `x = 2.5 +
/// 1e-9 (y - 4)` grazes the knot line `u = 0.25` of a bicubic hump all along it (three
/// vertices on the knot line, 0.18 off the hump between them, with a certificate that said
/// so). A loose branch never stands as traced: the refit's span ends are solved onto both
/// surfaces, so what it keeps lies on the hump and the plane within the bar (Sampled), and
/// anything else is refused (`Uncertified`); no body is built on the chord.
#[test]
fn a_chord_off_a_grazed_knot_line_is_refitted_onto_both_surfaces_or_refused() {
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    // The hump `z = 2 - 0.04 (x - 5)^2 - 0.02 (y - 5)^2`, `x = 10 u`, `y = 10 v`, in
    // Bernstein form, with the knot 0.25 in `u`.
    let sq = [0.25, 0.25 - 1.0 / 3.0, 0.25 - 2.0 / 3.0 + 1.0 / 3.0, 0.25];
    let clamped = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut points = Vec::new();
    for (i, a) in sq.iter().enumerate() {
        for (j, b) in sq.iter().enumerate() {
            let (x, y) = (10.0 * i as f64 / 3.0, 10.0 * j as f64 / 3.0);
            points.push([x, y, 2.0 - 4.0 * a - 2.0 * b]);
        }
    }
    let hump = NurbsSurface::new(clamped(), clamped(), Net::new(4, 4, points).unwrap(), None)
        .unwrap()
        .insert_knot(ParamAxis::U, 0.25, 1)
        .unwrap();
    let dome = |x: f64, y: f64| 2.0 - 0.04 * (x - 5.0) * (x - 5.0) - 0.02 * (y - 5.0) * (y - 5.0);
    let frame = Frame::new(
        Point3::new(2.5, 4.0, 0.0),
        Vec3::new(1.0, -1e-9, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let on_plane = |p: [f64; 3]| {
        let d = Point3::new(p[0], p[1], p[2]) - frame.origin();
        [d.dot(*frame.x()), d.dot(*frame.y())]
    };
    let surfaces = [
        Surface::from(Plane::new(frame)),
        Surface::Nurbs(Arc::new(hump)),
    ];
    // The chord's vertices: the rims at y = 0 and 10 and the crossing of the knot line at
    // y = 4, each on both surfaces to 6e-9.
    let ys = [0.0, 4.0, 10.0];
    let verts: Vec<[f64; 3]> = ys.iter().map(|&y| [2.5, y, dome(2.5, y)]).collect();
    let chord = polyline(verts.clone());
    let pcurves = [
        Curve2::Nurbs(Arc::new(polyline(
            verts.iter().map(|&p| on_plane(p)).collect(),
        ))),
        Curve2::Nurbs(Arc::new(polyline(
            ys.iter().map(|&y| [0.25, y / 10.0]).collect(),
        ))),
    ];
    let [a, b] = &surfaces;
    assert_eq!(sampled_deviation(&chord, &pcurves, [a, b], TOL), None);
    let got = refit(
        &chord,
        &pcurves,
        Contact::Transversal,
        [a, b],
        TOL,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    if let Some((curve, _, Taken { dev, .. })) = got {
        assert!(dev <= TOL, "{dev}");
        let d = curve.domain();
        for i in 0..=1000 {
            let at = d.min() + (d.max() - d.min()) * f64::from(i) / 1000.0;
            let side = if i == 1000 {
                Approach::Below
            } else {
                Approach::Above
            };
            let [x, y, z] = curve.point(at, side).unwrap();
            let off_plane = (x - 2.5) - 1e-9 * (y - 4.0);
            assert!(
                off_plane.abs() <= TOL && (z - dome(x, y)).abs() <= TOL,
                "({x}, {y}, {z})"
            );
        }
    }
}
