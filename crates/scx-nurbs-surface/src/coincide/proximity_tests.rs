// Written for solidcorex. Apache-2.0.
// Ported from solidcore: the whole-surface assertions of the tests of
// `solidcore/crates/solidcore-kernel/src/surface/bspline_coincide.rs` (pin bbb1e5b47b) that ask
// `certify_nurbs_within_tolerance(.., true)` or `bezier_distance_upper_bound`, each named after
// the pin's. Changes: the sliver test reads the sliver on the surface itself (no
// `restrict_to_domain_directed` here: scx nets are never clipped); the `whole_surface == false`
// assertions are not moved. Written here: `a_lifted_copy_is_within_its_lift_however_it_is_parametrised`,
// `a_refined_copy_is_split_at_its_knots_and_proved_near`.
//! Tests of the certified tolerance proximity.

use scx_num::fmath::{cos, powi, sin};

use super::super::tests::{
    Surf, make_nurb, make_rat_nurb, transform_nurb_dihedral, wavy_cubic_nurb,
};
use super::*;
use crate::ParamAxis;

/// The cell of `s`'s first piece over its whole rectangle.
fn first_cell(s: &Surf) -> Cell {
    let net = Net::of(s).unwrap();
    let p = &net.pieces.cells[0];
    net.cell(p, [p.u0, p.u1, p.v0, p.v1]).unwrap()
}

/// `s` with every control point moved by `dz` along `z`: the surface translated, every point
/// exactly `dz` from its twin.
fn lifted(s: &Surf, dz: f64) -> Surf {
    let rows: Vec<Vec<[f64; 3]>> = (0..s.points().nrows())
        .map(|i| {
            (0..s.points().ncols())
                .map(|j| {
                    let [x, y, z] = *s.points().get(i, j).unwrap();
                    [x, y, z + dz]
                })
                .collect()
        })
        .collect();
    make_nurb(
        s.degree(ParamAxis::U),
        s.degree(ParamAxis::V),
        s.knots(ParamAxis::U).to_vec(),
        s.knots(ParamAxis::V).to_vec(),
        &rows,
    )
    .unwrap()
}

/// The pin's `adversarial_interior_unsampled_bump_and_proximity_are_not_exact_identity`, its
/// proximity half. A bicubic net bumped 1e-3 at its middle pole (peak ~4.4e-4 > 1e-5) is not
/// within 1e-5. `eps (1 - u^2)(1 - v^2)` added to a biquadratic, `eps = 5e-6` (its peak):
/// proved within 1e-5 by a bound in [4.9e-6, 1e-5], and not within 4e-6.
#[test]
fn adversarial_interior_unsampled_bump_and_proximity_are_not_exact_identity() {
    let uk = vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
    let mut pts_a = Vec::new();
    for i in 0..7 {
        let u = f64::from(i) / 6.0;
        pts_a.push(
            (0..7)
                .map(|j| {
                    let v = f64::from(j) / 6.0;
                    [u, v, 0.1 * sin(3.0 * u) * cos(3.0 * v)]
                })
                .collect::<Vec<_>>(),
        );
    }
    let mut pts_b = pts_a.clone();
    pts_b[3][3][2] += 1e-3;
    let sa = make_nurb(3, 3, uk.clone(), uk.clone(), &pts_a).unwrap();
    let sb = make_nurb(3, 3, uk.clone(), uk, &pts_b).unwrap();
    assert!(within_tolerance(&sa, &sb, 1e-5).is_none());

    let qk = vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0];
    let eps = 0.5e-5;
    let bern = [0.0, 2.0, 0.0];
    let (mut q_a, mut q_b) = (Vec::new(), Vec::new());
    for (i, &bui) in bern.iter().enumerate() {
        let x = -1.0 + f64::from(u8::try_from(i).unwrap());
        let (mut ra, mut rb) = (Vec::new(), Vec::new());
        for (j, &bvj) in bern.iter().enumerate() {
            let y = -1.0 + f64::from(u8::try_from(j).unwrap());
            let z = 0.1 * x * y;
            ra.push([x, y, z]);
            rb.push([x, y, z + eps * bui * bvj]);
        }
        q_a.push(ra);
        q_b.push(rb);
    }
    let qa = make_nurb(2, 2, qk.clone(), qk.clone(), &q_a).unwrap();
    let qb = make_nurb(2, 2, qk.clone(), qk, &q_b).unwrap();
    let bound = within_tolerance(&qa, &qb, 1e-5).unwrap();
    assert!((0.49e-5..=1e-5).contains(&bound), "{bound:e}");
    assert!(within_tolerance(&qa, &qb, 4e-6).is_none());
}

/// The pin's `p0_narrow_sliver_2_pow_neg_48_is_never_omitted`, on the surface itself: a plane
/// whose `u` runs on past 1 by a sliver `2^-47` wide that rises to `z` = 1 is not within
/// 1e-5 of the unit square, nor of the square run back to `x` = -0.1.
#[test]
fn p0_narrow_sliver_2_pow_neg_48_is_never_omitted() {
    let delta = powi(2.0, -48);
    let end = 1.0 + 2.0 * delta;
    let vk = vec![0.0, 0.0, 1.0, 1.0];
    let a = make_nurb(
        1,
        1,
        vec![0.0, 0.0, 1.0, end, end],
        vk.clone(),
        &[
            vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
            vec![[end, 0.0, 1.0], [end, 1.0, 1.0]],
        ],
    )
    .unwrap();
    let unit = make_nurb(
        1,
        1,
        vk.clone(),
        vk.clone(),
        &[
            vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        ],
    )
    .unwrap();
    assert!(within_tolerance(&a, &unit, 1e-5).is_none());
    assert!(within_tolerance(&unit, &a, 1e-5).is_none());
    let longer = make_nurb(
        1,
        1,
        vec![-0.1, -0.1, 1.0, 1.0],
        vk,
        &[
            vec![[-0.1, 0.0, 0.0], [-0.1, 1.0, 0.0]],
            vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        ],
    )
    .unwrap();
    assert!(within_tolerance(&a, &longer, 1e-5).is_none());
}

/// The pin's `bezier_distance_upper_bound_no_underflow_at_two_to_minus_600`: at `s = 2^-600`
/// the bound on two planes `s` apart is at least `s` (no square underflows to 0), on the
/// constant-weight path and the rational path; two unit planes `s` apart are not within
/// `s / 2` and are within `2 s`, by a bound in `[s, 2 s]`.
#[test]
fn bezier_distance_upper_bound_no_underflow_at_two_to_minus_600() {
    let s = powi(2.0, -600);
    let tol = 0.5 * s;
    let k1 = vec![0.0, 0.0, 1.0, 1.0];
    let plane = |size: f64, z: f64| {
        make_nurb(
            1,
            1,
            k1.clone(),
            k1.clone(),
            &[
                vec![[0.0, 0.0, z], [0.0, size, z]],
                vec![[size, 0.0, z], [size, size, z]],
            ],
        )
        .unwrap()
    };
    let (a_tiny, b_tiny) = (plane(s, 0.0), plane(s, s));
    let bnd = distance_bound(&first_cell(&a_tiny), &first_cell(&b_tiny)).unwrap();
    assert!(bnd >= s, "{bnd:e}");
    assert!(within_tolerance(&a_tiny, &b_tiny, tol).is_none());

    let k2 = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let b_rat = make_rat_nurb(
        2,
        2,
        k2.clone(),
        k2,
        &[
            vec![[0.0, 0.0, s], [0.0, 0.5 * s, s], [0.0, s, s]],
            vec![[0.5 * s, 0.0, s], [0.5 * s, 0.5 * s, s], [0.5 * s, s, s]],
            vec![[s, 0.0, s], [s, 0.5 * s, s], [s, s, s]],
        ],
        &[
            vec![1.0, 1.5, 1.0],
            vec![1.5, 2.0, 1.5],
            vec![1.0, 1.5, 1.0],
        ],
    )
    .unwrap();
    let bnd_rat = distance_bound(&first_cell(&a_tiny), &first_cell(&b_rat)).unwrap();
    assert!(bnd_rat >= s, "{bnd_rat:e}");

    let (a_unit, b_unit) = (plane(1.0, 0.0), plane(1.0, s));
    assert!(within_tolerance(&a_unit, &b_unit, tol).is_none());
    let ok = within_tolerance(&a_unit, &b_unit, 2.0 * s).unwrap();
    assert!(ok >= s && ok <= 2.0 * s, "{ok:e}");
}

/// The pin's wavy bicubic and its copy lifted 1e-4 along `z`, the copy run in each of the
/// eight dihedral orientations on a moved and scaled domain. Every point lies 1e-4 from its
/// twin, so at most 1e-4 from the other; the net's slopes (pole differences) are under 0.64
/// in `x` and 0.56 in `y`, so its normal leans under 41 degrees from `z` and every point lies
/// at least `1e-4 cos 41 = 7.5e-5` from the other. Proved within 1e-3 by a bound of at
/// least 7e-5, both ways; never within 5e-5.
#[test]
fn a_lifted_copy_is_within_its_lift_however_it_is_parametrised() {
    let a = wavy_cubic_nurb().unwrap();
    let up = lifted(&a, 1e-4);
    for swap in [false, true] {
        for fu in [false, true] {
            for fv in [false, true] {
                let b = transform_nurb_dihedral(&up, swap, fu, fv, 2.5, -3.0, 0.5, 7.0).unwrap();
                for (x, y) in [(&a, &b), (&b, &a)] {
                    let bound = within_tolerance(x, y, 1e-3).unwrap();
                    assert!((7e-5..=1e-3).contains(&bound), "{swap} {fu} {fv} {bound:e}");
                    assert!(within_tolerance(x, y, 5e-5).is_none());
                }
            }
        }
    }
}

/// A copy refined by knot insertion (the same surface, its pieces cut at u = 0.1, 0.5 and
/// v = 1.3, lines inside the original's pieces) lifted 1e-6: each of the original's pieces is
/// split at the copy's lines (or the image snapped onto them), and the pair is proved within
/// 1e-5 by a bound of at least 7e-7 (as above), both ways.
#[test]
fn a_refined_copy_is_split_at_its_knots_and_proved_near() {
    let a = wavy_cubic_nurb().unwrap();
    let refined = a
        .insert_knot(ParamAxis::U, 0.1, 1)
        .and_then(|s| s.insert_knot(ParamAxis::U, 0.5, 2))
        .and_then(|s| s.insert_knot(ParamAxis::V, 1.3, 1))
        .unwrap();
    let b = lifted(&refined, 1e-6);
    for (x, y) in [(&a, &b), (&b, &a)] {
        let bound = within_tolerance(x, y, 1e-5).unwrap();
        assert!((7e-7..=1e-5).contains(&bound), "{bound:e}");
    }
}

/// Hostile tolerances prove nothing.
#[test]
fn a_tolerance_not_finite_and_positive_proves_nothing() {
    let a = wavy_cubic_nurb().unwrap();
    for tol in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(within_tolerance(&a, &a, tol).is_none());
    }
}

/// A surface read over a box is its own patch there, nothing restricted first (review
/// 1218zzDH). Two degree (1, 1) strips along `y`, at `z` = 0: `big` from `x` = -2^40 to
/// 2^40 + 67110913 read over `u` in `[s, t]`, `s` = 1/2 - 2^-16, `t` = s + 2^-41, whose patch
/// runs from `x` = 0.46875 - 2^-16 = 0.4687347412109375 (67110913 = 2^26 + 2^11 + 1, so
/// `-2^40 + (2^41 + 67110913) s` is exactly that; in doubles it rounds onto 0.46875) to that
/// plus 1 + 2^-15 + 2^-30 + 2^-41; and `small` from 0.46875 to that right end plus 2^-16. Their left
/// edges lie 2^-16 apart, so nothing within 1e-5 is proved (a copy of `big` restricted to the
/// box first rounds its left control onto 0.46875, ulp 2^-12 at 2^40). The wavy cubic read
/// over `[0.25, 0.75] x [1.25, 1.75]` is within 1e-12 of its own restriction there; a box past
/// the knots is refused.
#[test]
fn a_box_read_is_the_surfaces_own_patch_its_rounding_counted() {
    let big_x = powi(2.0, 40);
    let strip = |x0: f64, x1: f64| {
        make_nurb(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            &[
                vec![[x0, 0.0, 0.0], [x0, 1.0, 0.0]],
                vec![[x1, 0.0, 0.0], [x1, 1.0, 0.0]],
            ],
        )
        .unwrap()
    };
    let big = strip(-big_x, big_x + 67_110_913.0);
    let s = 0.5 - powi(2.0, -16);
    let t = s + powi(2.0, -41);
    let left = 0.46875 - powi(2.0, -16);
    assert_eq!(left, 0.468_734_741_210_937_5);
    let right = left + 1.0 + powi(2.0, -15) + powi(2.0, -30) + powi(2.0, -41);
    let small = strip(0.46875, right + powi(2.0, -16));
    let whole = [0.0, 1.0, 0.0, 1.0];
    assert_eq!(
        within_tolerance_over((&big, [s, t, 0.0, 1.0]), (&small, whole), 1e-5),
        None
    );
    let wavy = wavy_cubic_nurb().unwrap();
    let part = [0.25, 0.75, 1.25, 1.75];
    let cut = wavy
        .restrict(&scx_num::extent2d::Extent2d::from_bounds(0.25, 1.25, 0.75, 1.75).unwrap())
        .unwrap();
    let e = within_tolerance_over((&wavy, part), (&cut, part), 1e-6).unwrap();
    assert!(e <= 1e-12, "{e}");
    assert_eq!(
        within_tolerance_over((&wavy, [0.25, 1.5, 1.25, 1.75]), (&cut, part), 1e-6),
        None
    );
}
