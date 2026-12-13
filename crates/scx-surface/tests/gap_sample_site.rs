// Written for solidcorex. Apache-2.0.
//! Row PF3744: the sample site `BoundSite::PcurveEdgeGap` ([`pcurve_gap_under`]), the pin's
//! trim with "Certify geometry" off (`sampled_trim_raise_distance`). A straight edge `h` above
//! the world plane over its projection: seen `h` away at every sample.

#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Plane, Surface, pcurve_gap_under};

/// The edge `h` above the plane from (0, 0) to (1, 0.5), its pcurve the projection.
fn case(h: f64) -> (Surface, Curve2, Curve) {
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pc = NurbsCurve::new(knots(), vec![[0.0, 0.0], [1.0, 0.5]], None).unwrap();
    let c = NurbsCurve::new(knots(), vec![[0.0, 0.0, h], [1.0, 0.5, h]], None).unwrap();
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    (
        plane,
        Curve2::Nurbs(Arc::new(pc)),
        Curve::Nurbs(Arc::new(c)),
    )
}

/// Which arm ran: the Prove arm's value is `None`, the sampled arm's the length it stated,
/// with the stamp's basis.
fn run(proofs: Proofs, h: f64, reach: f64) -> (Option<f64>, Option<Basis>) {
    let (s, pc, c) = case(h);
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let est = pcurve_gap_under(
        proofs,
        (&s, &pc, &c, &over),
        Length::from_mm(reach),
        || Ok::<_, core::convert::Infallible>(None),
        |twice| Some(twice.mm()),
    );
    let Ok(est) = est;
    let (v, stamp) = est.into_parts();
    (v, stamp.into_basis())
}

/// Under Sample a use seen within half the reach states twice the distance seen, stamped
/// `Deferred { PcurveEdgeGap }`.
#[test]
fn sample_states_twice_the_gap_seen() {
    let (v, basis) = run(Proofs::Sample, 1e-6, 1e-5);
    let v = v.unwrap();
    assert!((v - 2e-6).abs() < 1e-15, "{v}");
    assert_eq!(
        basis,
        Some(Basis::Deferred {
            owed: Owed::PcurveEdgeGap
        })
    );
}

/// A use seen with twice its gap past the reach is proved under Sample too, so a refusal for
/// a gap past the reach is always the proof's.
#[test]
fn sample_proves_a_gap_seen_past_half_the_reach() {
    assert_eq!(run(Proofs::Sample, 6e-6, 1e-5), (None, None));
}

/// Prove and Defer run the Prove arm, unmarked.
#[test]
fn prove_and_defer_prove() {
    for proofs in [Proofs::Prove, Proofs::Defer] {
        assert_eq!(run(proofs, 1e-6, 1e-5), (None, None), "{proofs:?}");
    }
}
