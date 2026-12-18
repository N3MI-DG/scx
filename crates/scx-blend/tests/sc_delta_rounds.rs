// Written for solidcorex. Apache-2.0.
//! SolidCraft's blend tests added or changed from 3ca17ff6e4 to 22d4cd3e4c (row `PF5057`,
//! batch D1), restated on scx's blend as geometry checks. Each test names its SolidCraft test
//! and file. The truths are closed forms, sums of what each pick does alone, or the pin's
//! answers where SolidCraft asserts them (said at the test). SolidCraft's adapter route (its
//! carried-face fallback, `fillet_removing`, and SMLib's refusals of picks together) is not
//! part of scx: scx blends the picks in one call.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EdgeOverflow, Size, blend, blend_with};
use scx_brep::{Brep, EdgeId, FaceId, Origin};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{
    SEAM_ANGLE, block, chain, chamfer_chain, cut, cylinder, edge_at, edges_at, extrude_in,
    extrude_xy, frame, mm, polygon, rel, revolve_in, round, round_chain, sound, union, vol,
    with_cx,
};

/// The area of the union of two discs of radii `r1` and `r2` whose centres are `d` apart
/// (SolidCraft's `disc_union_area`).
fn disc_union_area(r1: f64, r2: f64, d: f64) -> f64 {
    let a1 = fmath::acos(((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1)).clamp(-1.0, 1.0));
    let a2 = fmath::acos(((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2)).clamp(-1.0, 1.0));
    let lens = r1 * r1 * a1 + r2 * r2 * a2
        - 0.5
            * ((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2))
                .max(0.0)
                .sqrt();
    PI * (r1 * r1 + r2 * r2) - lens
}

/// `crates/kernel-solidcore/src/blend.rs::issue_31631_overlapping_bosses_default_cylinder_seam`:
/// the foot of the larger of two overlapping bosses (radius 9, and 4.5 at 13 from it, both
/// with the primitives' seam) on a plate, rounded at 0.7 to 1 mm. The round adds, at the
/// height `h = r (1 - sin t)` over the plate, the union of the large disc grown by
/// `w = r (1 - cos t)` with the small one, less the two discs; integrated by Simpson's rule
/// in `t` (smooth there).
#[test]
fn issue_31631_overlapping_bosses_default_cylinder_seam() {
    let added = |r1: f64, r2: f64, d: f64, r: f64| {
        let base = disc_union_area(r1, r2, d);
        let n = 128_u32;
        let dt = FRAC_PI_2 / f64::from(n);
        let mut sum = 0.0;
        for i in 0..=n {
            let c = fmath::cos(f64::from(i) * dt);
            let extra = (disc_union_area(r1 + r * (1.0 - c), r2, d) - base) * r * c;
            let weight = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            sum += weight * extra;
        }
        sum * dt / 3.0
    };
    let z = [0.0, 0.0, 1.0];
    let plate = block([-40.0, -40.0, 0.0], [80.0, 80.0, 20.0]);
    let part = union(&plate, &cylinder([0.0, 0.0, 20.0], z, 9.0, 12.0));
    let part = union(&part, &cylinder([-13.0, 0.0, 20.0], z, 4.5, 12.0));
    let v0 = vol(&part);
    for r in [0.7, 0.8, 1.0] {
        let out =
            round_chain(&part, &[[9.0, 0.0, 20.0]], r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        sound(&format!("r {r}"), &out);
        let (got, want) = (vol(&out) - v0, added(9.0, 4.5, 13.0, r));
        assert!((got - want).abs() < 1e-3, "r {r}: added {got} vs {want}");
    }
}

/// `crates/kernel-solidcore/src/blend_corner.rs::stacked_rounds_compose_once_per_level`: a
/// prism over a regular 12-gon (circumradius 30, 10 high), its upright edges rounded one at a
/// time in SolidCraft's shuffled order with its radii from 0.5 to 1.5 (its seed). SolidCraft
/// counts its history walk's compositions; here each step is a sound solid and the prism less
/// what its rounds take: a round of radius `r` at a corner turning by `pi / 6` takes
/// `r^2 (tan(pi / 12) - pi / 12)` of the section, along the 10 mm height.
#[test]
fn stacked_rounds_compose_once_per_level() {
    let n = 12;
    let at = |k: usize| TAU * k as f64 / n as f64;
    let corner = |k: usize| [30.0 * fmath::cos(at(k)), 30.0 * fmath::sin(at(k))];
    let outline: Vec<[f64; 2]> = (0..n).map(corner).collect();
    let prism = extrude_xy(polygon(&outline), vec![], 0.0, 10.0);
    let mut seed = 28646_u64;
    let mut next = || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        usize::try_from(seed >> 33).unwrap()
    };
    let mut order: Vec<usize> = (0..n).collect();
    for i in (1..n).rev() {
        order.swap(i, next() % (i + 1));
    }
    // 12 sides of a regular 12-gon of circumradius 30: area 3 * 30^2
    let mut want = 3.0 * 900.0 * 10.0;
    assert!(rel(vol(&prism), want) < 1e-12, "{}", vol(&prism));
    let per_r2 = (fmath::tan(PI / 12.0) - PI / 12.0) * 10.0;
    let mut cur = prism;
    for (step, &k) in order.iter().enumerate() {
        let radius = 0.5 + (next() % 1001) as f64 / 1000.0;
        let [x, y] = corner(k);
        let e = edge_at(&cur, [x, y, 5.0]);
        cur = round(&cur, &[e], radius).unwrap_or_else(|e| panic!("step {step}: {e:?}"));
        sound(&format!("step {step}"), &cur);
        want -= radius * radius * per_r2;
        let got = vol(&cur);
        assert!(rel(got, want) < 1e-9, "step {step}: {got} vs {want}");
    }
}

/// `crates/kernel-solidcore/src/blend_smlib.rs::a_boss_foot_blend_wider_than_the_room_to_a_cones_rim_is_trimmed_by_the_cone`
/// (#31899): a boss of radius 17.5 on a truncated cone (top radius 25 at z = 15, base radius
/// 30, its wall leaning in over the top, or 22, out), its foot 1 mm from the rim. A chamfer
/// or round of the foot wider than that is trimmed by the cone continued past the rim. The
/// volumes are the pin's answers (SolidCraft asserts them at 1e-3 on the pin, from a
/// quadrature of the circle the blend reaches to over the continued cone). The pin still
/// refuses the rounds of 1.2 and 1.5 on the base radius 30 cone: those are not asked here.
#[test]
fn a_boss_foot_blend_wider_than_the_room_to_a_cones_rim_is_trimmed_by_the_cone() {
    let on_cone = |base: f64| {
        // the section in (radius along world x, height along world z); the frame's y is z
        let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let cone = revolve_in(
            &f,
            polygon(&[[0.0, 0.0], [base, 0.0], [25.0, 15.0], [0.0, 15.0]]),
        );
        union(
            &cone,
            &cylinder([0.0, -6.5, 15.0], [0.0, 0.0, 1.0], 17.5, 25.0),
        )
    };
    let foot = [[17.5, -6.5, 15.0]];
    let rows = [
        (30.0, 1.2, 59869.2416, None),
        (30.0, 1.5, 59913.9686, None),
        (30.0, 2.0, 60007.0212, Some(59884.1369)),
        (30.0, 3.0, 60255.7005, Some(59999.5833)),
        (22.0, 1.2, 50193.2122, Some(50146.8242)),
        (22.0, 1.5, 50238.6151, Some(50166.3340)),
        (22.0, 2.0, 50335.1806, Some(50208.2325)),
        (22.0, 3.0, 50603.8585, Some(50325.9537)),
    ];
    for (base, size, chamfered, rounded) in rows {
        let body = on_cone(base);
        let case = format!("size {size} on {base}");
        let c =
            chamfer_chain(&body, &foot, size).unwrap_or_else(|e| panic!("chamfer {case}: {e:?}"));
        sound(&format!("chamfer {case}"), &c);
        assert!(
            (vol(&c) - chamfered).abs() < 1e-3,
            "chamfer {case}: {} vs {chamfered}",
            vol(&c)
        );
        let Some(rounded) = rounded else { continue };
        let r = round_chain(&body, &foot, size).unwrap_or_else(|e| panic!("round {case}: {e:?}"));
        sound(&format!("round {case}"), &r);
        assert!(
            (vol(&r) - rounded).abs() < 1e-3,
            "round {case}: {} vs {rounded}",
            vol(&r)
        );
    }
}

/// A 200 x 20 x 120 plate with a window (x 40 to 170, z 25 to 100) through it, and a bore of
/// radius 3.4 up through its floor by the corner at (40, 25) (SolidCraft's
/// `plate_with_hole_by_a_corner`, `fillet_hole_corner_tests.rs`).
fn plate_with_hole_by_a_corner() -> Brep {
    let plate = block([0.0; 3], [200.0, 20.0, 120.0]);
    let framed = cut(&plate, &block([40.0, -1.0, 25.0], [130.0, 22.0, 75.0]));
    let bore = cylinder([45.54, 10.0, -1.0], [0.0, 0.0, 1.0], 3.4, 27.0);
    cut(&framed, &bore)
}

/// The same with the window's left side leaning in from (40, 25) to (60, 100), so the corner
/// over the bore is acute (`plate_with_hole_by_an_acute_corner`).
fn plate_with_hole_by_an_acute_corner() -> Brep {
    let plate = block([0.0; 3], [200.0, 20.0, 120.0]);
    // the outline in (x, z); the frame's normal is -y, so -21 to 1 along it is y 21 to -1
    let xz = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let outline = polygon(&[[40.0, 25.0], [170.0, 25.0], [170.0, 100.0], [60.0, 100.0]]);
    let framed = cut(&plate, &extrude_in(&xz, outline, vec![], -21.0, 1.0));
    let bore = cylinder([45.54, 10.0, -1.0], [0.0, 0.0, 1.0], 3.4, 27.0);
    cut(&framed, &bore)
}

/// What a round of radius `r` of the edges at `picks` adds to `body`, built sound.
fn added(body: &Brep, picks: &[[f64; 3]], r: f64, case: &str) -> f64 {
    let edges: Vec<_> = picks.iter().map(|&p| edge_at(body, p)).collect();
    let out = round(body, &edges, r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(case, &out);
    assert_eq!(out.lumps().count(), 1, "{case}");
    vol(&out) - vol(body)
}

/// The fill a round of radius `r` on the window's floor corner at x 40 holds over the bore of
/// radius 3.4 at x 45.54: the fill's height `r - sqrt(r^2 - (40 + r - x)^2)` integrated over
/// the disc, with x = 45.54 + 3.4 sin(t), the chord 2 (3.4 cos t), dx = 3.4 cos t dt;
/// Simpson's rule on the smooth integrand over -pi/2..pi/2.
fn fill_over_bore(r: f64) -> f64 {
    let (c, a) = (45.54, 3.4);
    let height = |x: f64| {
        let across = 40.0 + r - x;
        r - (r * r - across * across).sqrt()
    };
    let n = 2000;
    let step = PI / f64::from(n);
    (0..=n)
        .map(|i| {
            let t = -FRAC_PI_2 + step * f64::from(i);
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            let cos = fmath::cos(t);
            w * height(c + a * fmath::sin(t)) * 2.0 * a * a * cos * cos
        })
        .sum::<f64>()
        * step
        / 3.0
}

/// `crates/kernel-solidcore/src/fillet_hole_corner_tests.rs::rounds_picked_with_a_corner_over_a_hole_build_as_each_alone`:
/// the window's floor corner over the bore, rounded 16, carries the bore up through its fill:
/// it adds a whole round, `16^2 (1 - pi/4)` over the plate's 20, less the fill over the bore's
/// disc (the fill's height `16 - sqrt(16^2 - (56 - x)^2)` at `x`, integrated over the disc).
/// Picked with the window's other floor corner, with the ceiling corner above it (row PF5094:
/// the bore's walls ran on across the window and cut that round's fill too) and with its other
/// three corners, each adds what it adds alone: the others a whole round each.
#[test]
fn rounds_picked_with_a_corner_over_a_hole_build_as_each_alone() {
    let body = plate_with_hole_by_a_corner();
    let r = 16.0;
    let by_hole = [40.0, 5.0, 25.0];
    let whole = (1.0 - FRAC_PI_4) * r * r * 20.0;
    let over_bore = fill_over_bore(r);
    let alone = added(&body, &[by_hole], r, "alone");
    assert!(
        (alone - (whole - over_bore)).abs() < 1e-6 * vol(&body),
        "alone {alone}, expected {whole} - {over_bore}"
    );
    let others = [[170.0, 5.0, 25.0], [40.0, 5.0, 100.0], [170.0, 5.0, 100.0]];
    for (case, picked) in [
        ("floor corner", &others[..1]),
        ("ceiling corner above", &others[1..2]),
        ("three corners", &others[..]),
    ] {
        let mut picks = vec![by_hole];
        picks.extend_from_slice(picked);
        let got = added(&body, &picks, r, case);
        let want = alone + whole * picked.len() as f64;
        assert!(
            (got - want).abs() < 1e-6 * vol(&body),
            "{case}: added {got}, expected {want}"
        );
    }
}

/// `body` moved by `a` (a rigid motion).
fn moved_by(body: &Brep, a: &Affine) -> Brep {
    with_cx(|cx| {
        let mut draft = body.edit();
        draft.transform(a, cx.doc).unwrap();
        draft.finish(cx.doc).unwrap().0
    })
}

/// Row PF5094's control: a deeper plate (200 x 80 x 85, the window x 40 to 170, z 25 to 65
/// right through it) with the bore of radius 3.4 up through its floor by the corner at
/// (40, 25), as built and turned 45 degrees about x. The floor corner over the bore, rounded
/// 16, adds a whole round less the fill over the bore's disc; the ceiling corner above it a
/// whole round, `16^2 (1 - pi/4)` over the plate's 80; picked together, the sum. Turned, each
/// adds the same: the prism through the bore ends at the floor round's fill in the support's
/// own frame, not where a world box of the 80 long round, turned, reaches (40 further up,
/// into the ceiling round's fill).
#[test]
fn a_corner_over_a_hole_and_the_corner_above_it_add_each_alone_however_turned() {
    let plate = block([0.0; 3], [200.0, 80.0, 85.0]);
    let framed = cut(&plate, &block([40.0, -1.0, 25.0], [130.0, 82.0, 40.0]));
    let body = cut(
        &framed,
        &cylinder([45.54, 40.0, -1.0], [0.0, 0.0, 1.0], 3.4, 27.0),
    );
    let r = 16.0;
    let whole = (1.0 - FRAC_PI_4) * r * r * 80.0;
    let floor_alone = whole - fill_over_bore(r);
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::X, FRAC_PI_4).unwrap();
    for (case, a) in [("as built", None), ("turned", Some(&turn))] {
        let b = a.map_or_else(|| body.clone(), |a| moved_by(&body, a));
        let at = |p: [f64; 3]| {
            let q = Point3::new(p[0], p[1], p[2]);
            let q = a.map_or(q, |a| a.apply(q));
            [q.x, q.y, q.z]
        };
        let (floor, ceiling) = (at([40.0, 5.0, 25.0]), at([40.0, 5.0, 65.0]));
        let tol = 1e-6 * vol(&b);
        let f = added(&b, &[floor], r, &format!("{case}: floor"));
        let c = added(&b, &[ceiling], r, &format!("{case}: ceiling"));
        let both = added(&b, &[floor, ceiling], r, &format!("{case}: both"));
        assert!(
            (f - floor_alone).abs() < tol,
            "{case}: floor {f}, expected {floor_alone}"
        );
        assert!(
            (c - whole).abs() < tol,
            "{case}: ceiling {c}, expected {whole}"
        );
        assert!(
            (both - (f + c)).abs() < tol,
            "{case}: both {both}, expected {f} + {c}"
        );
    }
}

/// Row PF5094, t2's mixed control: the deeper plate of the test above with a step cut down
/// into the window's floor at its far end (x 130 to 160, down to z 4) before the bore. Rounds
/// asked each at its own radius: the floor corner over the bore 16 (adding material over it),
/// the ceiling corner above it 16 (adding), the step's top edge at x 130 on the same floor 18
/// (convex: removing material). Each alone adds its closed form: the floor a whole round
/// `16^2 (1 - pi/4) 80` less the fill over the bore, the ceiling a whole round, the step
/// takes `18^2 (1 - pi/4) 80`; picked together, the sum. The bore stays open through the floor
/// and the floor round's fill over it, and the ceiling round's fill is kept: the prism through
/// the bore ends past the adding round's fill on the floor's outside, whatever a removing
/// round on the same floor reaches into the stock.
#[test]
fn a_corner_over_a_hole_with_a_step_rounded_on_its_floor_adds_each_alone() {
    let plate = block([0.0; 3], [200.0, 80.0, 85.0]);
    let framed = cut(&plate, &block([40.0, -1.0, 25.0], [130.0, 82.0, 40.0]));
    let stepped = cut(&framed, &block([130.0, -1.0, 4.0], [30.0, 82.0, 35.0]));
    let body = cut(
        &stepped,
        &cylinder([45.54, 40.0, -1.0], [0.0, 0.0, 1.0], 3.4, 27.0),
    );
    let quarter = 1.0 - FRAC_PI_4;
    let (floor, ceiling, step) = ([40.0, 5.0, 25.0], [40.0, 5.0, 65.0], [130.0, 5.0, 25.0]);
    let singles = [
        (floor, 16.0, quarter * 256.0 * 80.0 - fill_over_bore(16.0)),
        (ceiling, 16.0, quarter * 256.0 * 80.0),
        (step, 18.0, -quarter * 324.0 * 80.0),
    ];
    let tol = 1e-6 * vol(&body);
    let rounded = |picks: &[([f64; 3], f64)], case: &str| -> Brep {
        let asks: Vec<BlendAsk> = picks
            .iter()
            .map(|&(p, r)| BlendAsk {
                edges: vec![edge_at(&body, p)],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            })
            .collect();
        let out = with_cx(|cx| blend(&body, &asks, cx))
            .unwrap_or_else(|e| panic!("{case}: {e:?}"))
            .done
            .body;
        sound(case, &out);
        assert_eq!(out.lumps().count(), 1, "{case}");
        out
    };
    for (i, &(p, r, want)) in singles.iter().enumerate() {
        let got = vol(&rounded(&[(p, r)], &format!("single {i}"))) - vol(&body);
        assert!(
            (got - want).abs() < tol,
            "single {i}: {got}, expected {want}"
        );
    }
    let solid = |b: &Brep, p: [f64; 3]| {
        let c = scx_bodyq::classify_point(
            b,
            Point3::new(p[0], p[1], p[2]),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        matches!(c, scx_bodyq::PointClass::In(r) if r != scx_brep::RegionId::OUTSIDE)
    };
    for (case, picked) in [
        ("floor and ceiling", &[0, 1][..]),
        ("floor and step", &[0, 2][..]),
        ("all three", &[0, 1, 2][..]),
    ] {
        let picks: Vec<_> = picked
            .iter()
            .map(|&i| (singles[i].0, singles[i].1))
            .collect();
        let out = rounded(&picks, case);
        let want: f64 = picked.iter().map(|&i| singles[i].2).sum();
        let got = vol(&out) - vol(&body);
        assert!((got - want).abs() < tol, "{case}: {got}, expected {want}");
        // the bore through the floor and through the floor round's fill is open
        for p in [[45.54, 40.0, 3.0], [45.54, 40.0, 20.0], [45.54, 40.0, 26.0]] {
            assert!(!solid(&out, p), "{case}: {p:?} plugged");
        }
        // the ceiling round's fill over the bore (its height there 3.89) is kept
        if picked.contains(&1) {
            assert!(solid(&out, [45.54, 40.0, 64.0]), "{case}: ceiling fill cut");
        }
    }
}

/// Row PF5607 (t2's two windows): the stepped plate of the test above made deeper (z -60 to
/// 85) with a second window (x 40 to 170, z -40 to 0) right through it under the first, the
/// bore of radius 3.4 through the shelf between them (z 0 to 25). The upper window's floor
/// corner over the bore, rounded 16, adds a whole round `16^2 (1 - pi/4) 80` less the fill
/// over the bore; the lower window's floor corner below it, 16, a whole round (the bore's exit
/// at z 0 is 24 above its fill, across the lower window's air); picked together, the sum. The
/// prism opening the bore through the upper round's fill runs from the round's fill down
/// through the bore's exit, not on through the body: it must not cut the lower round's fill,
/// which the bore never reaches.
#[test]
fn a_corner_over_a_hole_and_a_corner_below_its_exit_add_each_alone() {
    let plate = block([0.0, 0.0, -60.0], [200.0, 80.0, 145.0]);
    let upper = cut(&plate, &block([40.0, -1.0, 25.0], [130.0, 82.0, 40.0]));
    let lower = cut(&upper, &block([40.0, -1.0, -40.0], [130.0, 82.0, 40.0]));
    let stepped = cut(&lower, &block([130.0, -1.0, 4.0], [30.0, 82.0, 35.0]));
    let body = cut(
        &stepped,
        &cylinder([45.54, 40.0, -1.0], [0.0, 0.0, 1.0], 3.4, 27.0),
    );
    let whole = (1.0 - FRAC_PI_4) * 256.0 * 80.0;
    let (top, bottom) = ([40.0, 5.0, 25.0], [40.0, 5.0, -40.0]);
    let tol = 1e-6 * vol(&body);
    let rounded = |picks: &[[f64; 3]], case: &str| -> Brep {
        let edges: Vec<_> = picks.iter().map(|&p| edge_at(&body, p)).collect();
        let out = round(&body, &edges, 16.0).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        sound(case, &out);
        assert_eq!(out.lumps().count(), 1, "{case}");
        out
    };
    let solid = |b: &Brep, p: [f64; 3]| {
        let c = scx_bodyq::classify_point(
            b,
            Point3::new(p[0], p[1], p[2]),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        matches!(c, scx_bodyq::PointClass::In(r) if r != scx_brep::RegionId::OUTSIDE)
    };
    // in the lower round's fill, under the bore (its fill's height there 3.89)
    let below = [45.54, 40.0, -39.0];
    let up = vol(&rounded(&[top], "upper")) - vol(&body);
    let want_up = whole - fill_over_bore(16.0);
    assert!(
        (up - want_up).abs() < tol,
        "upper: {up}, expected {want_up}"
    );
    let low = rounded(&[bottom], "lower");
    let down = vol(&low) - vol(&body);
    assert!(
        (down - whole).abs() < tol,
        "lower: {down}, expected {whole}"
    );
    assert!(solid(&low, below), "lower: {below:?} not filled");
    let both = rounded(&[top, bottom], "both");
    let got = vol(&both) - vol(&body);
    assert!(
        (got - (up + down)).abs() < tol,
        "both: {got}, expected {up} + {down}"
    );
    assert!(
        solid(&both, below),
        "both: the lower round's fill cut at {below:?}"
    );
    // the bore through the shelf and the upper round's fill is open
    for p in [[45.54, 40.0, 1.0], [45.54, 40.0, 20.0], [45.54, 40.0, 26.0]] {
        assert!(!solid(&both, p), "both: {p:?} plugged");
    }
}

/// t2's spherical exit (1218zz78): as [`a_corner_over_a_hole_and_a_corner_below_its_exit_add_each_alone`]
/// on a shelf 12 deep, the lower window's ceiling the ball of radius 20 about (45.54, 40, 12),
/// 24.1 high: the bore's walls end on the ball at z `12 - sqrt(20^2 - 3.4^2) = -7.709`, but
/// deleting them heals the ball over the bore down to z -8 on its axis, and the lower round's
/// fill reaches up to z -8.1. Upper alone `16^2 (1 - pi/4) 12` less the fill over the bore,
/// lower alone the whole round, both the sum in one lump, and the healed plug's cap under
/// the walls' rim (0.573 mm^3) is not left behind as a second lump in the bore.
#[test]
fn a_bore_exiting_through_a_ball_leaves_no_plug_between_two_rounds() {
    bore_exiting_through_a_ball("as built", None);
}

/// Row PF5621 (t2, 1218zz92): the input of
/// [`a_bore_exiting_through_a_ball_leaves_no_plug_between_two_rounds`] turned rigidly, by
/// `pi/4` about world x and by 0.7 about the generic axis (1, 2, 3) through (10, -20, 30). A
/// rigid motion changes no volume: each pick adds what it adds as built (upper alone the whole
/// round less the fill over the bore, lower alone the whole round, both the sum, one lump),
/// and the bore under the walls' rim stays open.
#[test]
fn a_bore_exiting_through_a_ball_adds_the_same_however_turned() {
    let quarter = Affine::rotation(Point3::ORIGIN, Vec3::X, FRAC_PI_4).unwrap();
    let generic = Affine::rotation(
        Point3::new(10.0, -20.0, 30.0),
        Vec3::new(1.0, 2.0, 3.0),
        0.7,
    )
    .unwrap();
    bore_exiting_through_a_ball("pi/4 about x", Some(&quarter));
    bore_exiting_through_a_ball("0.7 about (1, 2, 3)", Some(&generic));
}

/// The ball exit case of the two tests above, moved by `turn` (a rigid motion) when given.
fn bore_exiting_through_a_ball(how: &str, turn: Option<&Affine>) {
    let h = 24.1;
    let stock = block([0.0, 34.0, -60.0], [200.0, 12.0, 145.0]);
    let upper = cut(&stock, &block([40.0, -1.0, 25.0], [130.0, 82.0, 40.0]));
    let stepped = cut(&upper, &block([130.0, -1.0, 4.0], [30.0, 82.0, 35.0]));
    let ceiling = with_cx(|cx| {
        scx_make::sphere(
            &frame([45.54, 40.0, 12.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
            mm(20.0),
            cx,
        )
        .unwrap()
        .body
    });
    let window = cut(&block([40.0, 33.0, -h], [20.0, 14.0, h]), &ceiling);
    let lower = cut(&stepped, &window);
    let built = cut(
        &lower,
        &cylinder([45.54, 40.0, 1.0 - h], [0.0, 0.0, 1.0], 3.4, 25.0 + h),
    );
    let body = turn.map_or_else(|| built.clone(), |a| moved_by(&built, a));
    let at = |p: [f64; 3]| {
        let q = Point3::new(p[0], p[1], p[2]);
        let q = turn.map_or(q, |a| a.apply(q));
        [q.x, q.y, q.z]
    };
    let whole = (1.0 - FRAC_PI_4) * 256.0 * 12.0;
    let (top, bottom) = (at([40.0, 35.0, 25.0]), at([40.0, 35.0, -h]));
    let tol = 1e-6 * vol(&body);
    let added = |picks: &[[f64; 3]], case: &str| -> (Brep, f64) {
        let edges: Vec<_> = picks.iter().map(|&p| edge_at(&body, p)).collect();
        let case = format!("{how}: {case}");
        let out = round(&body, &edges, 16.0).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        sound(&case, &out);
        assert_eq!(out.lumps().count(), 1, "{case}: lumps");
        let d = vol(&out) - vol(&body);
        (out, d)
    };
    let up = added(&[top], "upper").1;
    let want_up = whole - fill_over_bore(16.0);
    assert!(
        (up - want_up).abs() < tol,
        "{how}: upper: {up}, expected {want_up}"
    );
    let down = added(&[bottom], "lower").1;
    assert!(
        (down - whole).abs() < tol,
        "{how}: lower: {down}, expected {whole}"
    );
    for (picks, case) in [
        ([top, bottom], "both"),
        ([bottom, top], "both, lower first"),
    ] {
        let (both, got) = added(&picks, case);
        assert!(
            (got - (want_up + whole)).abs() < tol,
            "{how}: {case}: {got}, expected {want_up} + {whole}"
        );
        // in the bore, between the walls' rim on the ball and the healed ball's pole
        let witness = at([45.54, 40.0, -7.99]);
        let c = scx_bodyq::classify_point(
            &both,
            Point3::new(witness[0], witness[1], witness[2]),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(
            c,
            scx_bodyq::PointClass::In(scx_brep::RegionId::OUTSIDE),
            "{how}: {case}: {witness:?}"
        );
    }
}

/// `crates/kernel-solidcore/src/fillet_hole_corner_tests.rs::corner_over_hole_with_far_outer_edge_builds_as_each_alone`:
/// the corner over the bore picked with a far outer edge of the plate (a convex edge: the
/// whole round takes `16^2 (1 - pi/4) 20`) changes the volume by the sum of each alone.
#[test]
fn corner_over_hole_with_far_outer_edge_builds_as_each_alone() {
    let body = plate_with_hole_by_a_corner();
    let r = 16.0;
    let (by_hole, far_outer) = ([40.0, 5.0, 25.0], [200.0, 10.0, 120.0]);
    let alone = added(&body, &[by_hole], r, "corner alone");
    let outer = added(&body, &[far_outer], r, "outer alone");
    let whole = (1.0 - FRAC_PI_4) * r * r * 20.0;
    assert!(
        (outer + whole).abs() < 1e-6 * vol(&body),
        "outer {outer}, expected -{whole}"
    );
    let got = added(&body, &[by_hole, far_outer], r, "together");
    assert!(
        (got - (alone + outer)).abs() < 1e-6 * vol(&body),
        "added {got}, expected {}",
        alone + outer
    );
}

/// `crates/kernel-solidcore/src/fillet_hole_corner_tests.rs::acute_corner_over_hole_picked_with_another_corner_builds_as_each_alone`:
/// the acute (`atan2(75, 20)`) corner over the bore adds more than half the whole round of
/// that corner, `(cot(theta / 2) - (pi - theta) / 2) r^2` over 20, and less than all of it;
/// picked with the window's other floor corner, the two add what each adds alone.
#[test]
fn acute_corner_over_hole_picked_with_another_corner_builds_as_each_alone() {
    let body = plate_with_hole_by_an_acute_corner();
    let r = 16.0;
    let (by_hole, other) = ([40.0, 5.0, 25.0], [170.0, 5.0, 25.0]);
    let alone = added(&body, &[by_hole], r, "acute alone");
    let theta = fmath::atan2(75.0, 20.0);
    let whole = (1.0 / fmath::tan(theta / 2.0) - (PI - theta) / 2.0) * r * r * 20.0;
    assert!(
        alone > 0.5 * whole && alone < whole - 1.0,
        "acute: {alone} of {whole}"
    );
    let other_alone = added(&body, &[other], r, "other alone");
    let got = added(&body, &[by_hole, other], r, "together");
    assert!(
        (got - (alone + other_alone)).abs() < 1e-6 * vol(&body),
        "added {got}, expected {}",
        alone + other_alone
    );
}

/// `v` turned by `angle` about the unit `axis` (Rodrigues).
fn turned(v: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let (c, s) = (fmath::cos(angle), fmath::sin(angle));
    v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1.0 - c))
}

/// `crates/kernel-solidcore/src/tests.rs::round_past_a_thin_tilted_disc_side_builds` (#32370):
/// a round of 2 on the top rim of a disc of radius 23, 1.5 thick, rolls past its side onto
/// the bottom, taking the side whole, level and tilted off the world axes. Its centre lies
/// 2 below the top, 0.5 below the bottom (`u = z + 0.5`); past the radius `a` of the ball's
/// centre circle the body keeps `rho <= a + s(u)`, `s = sqrt(4 - u^2)`, u in [0.5, 2]:
/// `V = pi a^2 h + pi (2 a S1 + S2)`, `S1 = int s du`, `S2 = int s^2 du`.
///
/// The pin test's kernel call holds no overflow, which in the pin rolls past (#30466): the
/// ball is tangent to the side continued, `a = 21`, and the bottom face ends at
/// `21 + sqrt(3.75)`. Keeping the edge (scx's default, the pin's for a new Fillet, PF3892) the
/// ball passes through the bottom rim instead, `a = 23 - sqrt(4 - 0.5^2)`, and the bottom keeps
/// its radius 23 (PF5093: the 2386.18 the test read was this, exact, not a tilt error).
#[test]
fn round_past_a_thin_tilted_disc_side_builds() {
    let (r, h, rf) = (23.0, 1.5, 2.0);
    let (u0, u1) = (rf - h, rf);
    let s1 = |u: f64| 0.5 * u * (rf * rf - u * u).sqrt() + 0.5 * rf * rf * fmath::asin(u / rf);
    let s2 = |u: f64| rf * rf * u - u * u * u / 3.0;
    let kept = |a: f64| PI * a * a * h + PI * (2.0 * a * (s1(u1) - s1(u0)) + (s2(u1) - s2(u0)));
    let rolled_past = kept(r - rf);
    let keeping = kept(r - (rf * rf - u0 * u0).sqrt());
    // tilted about the line square to where the side's circles start, by 0.5 rad, about y by
    // 44 degrees (the issue's design), and level
    let square_to_seam = Vec3::new(-fmath::sin(SEAM_ANGLE), fmath::cos(SEAM_ANGLE), 0.0);
    let at = Vec3::new(80.0, 0.0, -40.0);
    for (axis, angle) in [
        (square_to_seam, 0.5),
        (Vec3::new(0.0, 1.0, 0.0), 44f64.to_radians()),
        (Vec3::new(0.0, 0.0, 1.0), 0.0),
    ] {
        let z = turned(Vec3::new(0.0, 0.0, 1.0), axis, angle);
        let seam = Vec3::new(fmath::cos(SEAM_ANGLE), fmath::sin(SEAM_ANGLE), 0.0);
        let f = Frame::new(Point3::new(at.x, at.y, at.z), z, turned(seam, axis, angle)).unwrap();
        let disc = with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body);
        let rim = at + turned(Vec3::new(r, 0.0, h), axis, angle);
        let edges = chain(&disc, &edges_at(&disc, &[[rim.x, rim.y, rim.z]]));
        for (overflow, want) in [
            (EdgeOverflow::RollPast, rolled_past),
            (EdgeOverflow::KeepEdges, keeping),
        ] {
            let case = format!("{axis:?} {angle} {overflow:?}");
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(mm(rf)),
                section: Section::Circle,
            };
            let opts = BlendOptions {
                edge_overflow: overflow,
                ..BlendOptions::default()
            };
            let out = with_cx(|cx| blend_with(&disc, &[ask], &opts, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .done
                .body;
            sound(&case, &out);
            assert_eq!(out.faces().count(), 3, "{case}: top, round and bottom");
            let got = vol(&out);
            assert!(rel(got, want) < 1e-9, "{case}: {got} vs {want}");
        }
    }
}

/// The concave chamfer of `edges` of `body` by `d`, with what it changed.
fn chamfered(body: &Brep, edges: &[EdgeId], d: f64) -> scx_brep::op::Done<scx_blend::NoItems> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    with_cx(|cx| blend(body, &[ask], cx)).unwrap().done
}

/// The plane face beside edge `e` of `body` with normal along `n`: the
/// floor the chamfer of `e` takes up. Found through the edge, since two
/// floors may share one plane.
fn floor_of(body: &Brep, e: EdgeId, n: [f64; 3]) -> FaceId {
    let n = Vec3::new(n[0], n[1], n[2]);
    body.edge(e)
        .expect("edge")
        .fins()
        .map(|fin| fin.face)
        .find(|&f| match body.face(f).expect("face").surface() {
            scx_surface::Surface::Plane(pl) => pl.frame().z().as_vec().cross(n).length() < 1e-9,
            _ => false,
        })
        .unwrap_or_else(|| panic!("no floor beside {e:?}"))
}

/// The faces the chamfer made, with their origins.
fn made_from(done: &scx_brep::op::Done<scx_blend::NoItems>) -> Vec<Vec<Origin>> {
    done.changes
        .faces
        .created
        .iter()
        .filter(|(_, o)| o.as_slice().iter().any(|o| matches!(o, Origin::Edge(_))))
        .map(|(_, o)| o.as_slice().to_vec())
        .collect()
}

/// `crates/smlib/src/history/tests.rs::a_chamfer_that_took_up_its_floor_comes_from_its_edge`:
/// a step whose floor (z = 10, y 5 to 7) is narrower than the concave chamfer of 3 of its edge
/// with the wall (y = 5): the chamfer fills the floor up to the side (y = 7) and the ends, and
/// no face of the result comes from the floor; the chamfer face comes from the picked edge
/// alone. SolidCraft checks its history mapping on SMLib's lists; here the step is built and
/// chamfered. The chamfer adds the triangle 3^2 / 2 less the part past the side, 1 / 2, along
/// 20.
#[test]
fn a_chamfer_that_took_up_its_floor_comes_from_its_edge() {
    let body = union(
        &block([0.0; 3], [20.0, 7.0, 10.0]),
        &block([0.0; 3], [20.0, 5.0, 20.0]),
    );
    let e = edge_at(&body, [10.0, 5.0, 10.0]);
    let floor = floor_of(&body, e, [0.0, 0.0, 1.0]);
    let done = chamfered(&body, &[e], 3.0);
    sound("chamfered", &done.body);
    let got = vol(&done.body) - vol(&body);
    assert!((got - 80.0).abs() < 1e-9 * 2480.0, "{got}");
    assert_eq!(made_from(&done), [vec![Origin::Edge(e)]]);
    assert!(
        done.changes.faces.removed.contains(&floor),
        "the floor is gone"
    );
    assert!(
        done.changes
            .faces
            .created
            .iter()
            .all(|(_, o)| !o.contains(Origin::Face(floor))),
        "no face comes from the floor"
    );
}

/// `crates/smlib/src/history/tests.rs::two_chamfers_that_took_up_floors_beside_the_same_faces_each_come_from_their_own_edge`:
/// a rib (y 5 to 7, 20 high) on a base (y 3 to 9, 10 high): the floors beside it (2 wide each)
/// both border the same end faces (x = 0 and x = 20). Concave chamfers of 3 of both feet each
/// fill their floor, and each chamfer face comes from its own edge alone; each adds 80.
#[test]
fn two_chamfers_that_took_up_floors_beside_the_same_faces_each_come_from_their_own_edge() {
    let body = union(
        &block([0.0, 3.0, 0.0], [20.0, 6.0, 10.0]),
        &block([0.0, 5.0, 0.0], [20.0, 2.0, 20.0]),
    );
    let edges = [
        edge_at(&body, [10.0, 5.0, 10.0]),
        edge_at(&body, [10.0, 7.0, 10.0]),
    ];
    let floors = [
        floor_of(&body, edges[0], [0.0, 0.0, 1.0]),
        floor_of(&body, edges[1], [0.0, 0.0, 1.0]),
    ];
    assert_ne!(floors[0], floors[1]);
    let done = chamfered(&body, &edges, 3.0);
    sound("chamfered", &done.body);
    let got = vol(&done.body) - vol(&body);
    assert!((got - 160.0).abs() < 1e-9 * 1760.0, "{got}");
    let mut made = made_from(&done);
    made.sort();
    let mut want = vec![vec![Origin::Edge(edges[0])], vec![Origin::Edge(edges[1])]];
    want.sort();
    assert_eq!(made, want);
    for floor in floors {
        assert!(done.changes.faces.removed.contains(&floor), "a floor stays");
    }
}
