// Written for solidcorex. Apache-2.0.
//! The pin's #33798 `a_rounded_inset_of_a_hole_near_a_corner_keeps_no_lump_past_the_corner`
//! (solidcraft#33641): the block 40 x 30 x 20 less a blind hole r 5 about (c, c) from z = 10 up
//! through the top, offset -2 with its edges rounded. The inset is the points at least 2 inside:
//! the block inset, [2, 38] x [2, 28] x [2, 18], less the hole grown by 2: the cylinder r 7 from
//! z = 10 up, and below it to z = 8 the disc swept by the floor's rim tube, radius 5 + 2 cos t
//! at z = 10 - 2 sin t. Each slice takes the part of its disc with x, y >= 2: the disc less its
//! two segments past x = 2 and y = 2 (each r^2 acos(h / r) - h sqrt(r^2 - h^2), h = c - 2), plus
//! their overlap past the corner where the corner (2, 2) lies inside the disc:
//! `F(w) - F(h_x) - h_y (w - h_x)`, `w = sqrt(r^2 - h_y^2)`, `F(u) = (u sqrt(r^2 - u^2) +
//! r^2 asin(u / r)) / 2`. With the hole at (6.5, 6.5) its offset reaches past the block's inset
//! corner (r 7 > 4.5 sqrt 2): the pin's merge closed the lens between the corner's two inset
//! walls and the hole's offset beyond it as a lump of its own (3.47 more, two solids). At
//! (6.5, 15) only x = 2 is reached and the overlap is empty. The issue's figure: the body less
//! the inset is 9391.829824066.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath::{acos, asin, cos};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Adaptive Simpson of `f` over `[a, b]` to `tol` (the integrand is smooth on each piece).
fn integral(a: f64, b: f64, f: &impl Fn(f64) -> f64) -> f64 {
    fn simpson(a: f64, b: f64, fa: f64, fm: f64, fb: f64) -> f64 {
        (b - a) / 6.0 * (fa + 4.0 * fm + fb)
    }
    #[allow(clippy::too_many_arguments)]
    fn step(
        f: &impl Fn(f64) -> f64,
        a: f64,
        b: f64,
        fa: f64,
        fm: f64,
        fb: f64,
        whole: f64,
        tol: f64,
        depth: u32,
    ) -> f64 {
        let m = 0.5 * (a + b);
        let (lm, rm) = (0.5 * (a + m), 0.5 * (m + b));
        let (flm, frm) = (f(lm), f(rm));
        let left = simpson(a, m, fa, flm, fm);
        let right = simpson(m, b, fm, frm, fb);
        if depth == 0 || (left + right - whole).abs() <= 15.0 * tol {
            left + right + (left + right - whole) / 15.0
        } else {
            step(f, a, m, fa, flm, fm, left, 0.5 * tol, depth - 1)
                + step(f, m, b, fm, frm, fb, right, 0.5 * tol, depth - 1)
        }
    }
    if b <= a {
        return 0.0;
    }
    let (fa, fm, fb) = (f(a), f(0.5 * (a + b)), f(b));
    step(f, a, b, fa, fm, fb, simpson(a, b, fa, fm, fb), 1e-12, 40)
}

/// The part of the disc of radius `r` about (cx, cy) with x, y >= 2 taken from the inset.
fn removed(cx: f64, cy: f64, r: f64) -> f64 {
    let seg = |h: f64| {
        if h >= r {
            0.0
        } else {
            r * r * acos(h / r) - h * (r * r - h * h).sqrt()
        }
    };
    let (hx, hy) = (cx - 2.0, cy - 2.0);
    let corner = if hx * hx + hy * hy < r * r {
        let w = (r * r - hy * hy).sqrt();
        let big_f = |u: f64| 0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * asin(u / r));
        big_f(w) - big_f(hx) - hy * (w - hx)
    } else {
        0.0
    };
    PI * r * r - seg(hx) - seg(hy) + corner
}

fn owes_scx_retry(b: &Brep) -> bool {
    b.noted().iter().any(|n| n.owed() == Some(Owed::ScxRetry))
}

#[test]
fn a_rounded_inset_of_a_hole_near_a_corner_keeps_no_lump_past_the_corner() {
    for (cx, cy) in [(6.5, 6.5), (6.5, 15.0)] {
        let what = format!("({cx}, {cy})");
        let blk = with_cx(|cx| scx_make::block(&Frame::WORLD, [40.0, 30.0, 20.0].map(mm), cx))
            .unwrap()
            .body;
        let hole = with_cx(|c| {
            scx_make::cylinder(
                &Frame::new(Point3::new(cx, cy, 10.0), Vec3::Z, Vec3::X).unwrap(),
                mm(5.0),
                mm(20.0),
                c,
            )
        })
        .unwrap()
        .body;
        let b: Brep = with_cx(|c| boolean(&blk, &hole, BooleanOp::Subtract, c))
            .unwrap()
            .body;
        // the tube's slices by its angle t (dz = 2 cos t dt), split where the overlap starts
        let tube = |t: f64| removed(cx, cy, 5.0 + 2.0 * cos(t)) * 2.0 * cos(t);
        let reach = ((cx - 2.0) * (cx - 2.0) + (cy - 2.0) * (cy - 2.0)).sqrt();
        let kink = if reach > 5.0 && reach < 7.0 {
            acos((reach - 5.0) / 2.0)
        } else {
            0.0
        };
        let below = integral(0.0, kink, &tube) + integral(kink, PI / 2.0, &tube);
        let want = 36.0 * 26.0 * 16.0 - 8.0 * removed(cx, cy, 7.0) - below;
        if cx == cy {
            let body = 24_000.0 - PI * 25.0 * 10.0;
            assert!(
                (body - want - 9_391.829_824_066).abs() < 1e-6,
                "{}",
                body - want
            );
        }
        let asks: Vec<_> = b.faces().map(|f| (f.id(), mm(-2.0))).collect();
        let done = with_cx(|c| offset_faces(&b, &asks, Join::Round, c))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        // PF5346: the split runs only on the join's refusal, scx's own fallback, so its result
        // owes ScxRetry; the join's own result at (6.5, 15) owes nothing of it.
        assert_eq!(owes_scx_retry(&done), cx == cy, "{what}: ScxRetry");
        let got = vol(&done);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{what}: V {got} vs {want}"
        );
        assert_eq!(done.lumps().count(), 1, "{what}");
        let found = with_cx(|c| scx_check::check(&done, c, Scope::Full)).unwrap();
        assert!(found.is_clean(), "{what}: {found:?}");
        assert_eq!(found.class, Class::Solid, "{what}");
    }
}

/// PF5346: walls asked at two distances are no solid inset, so the feature split does not
/// stand in for the join: whatever the join gives, nothing of it owes the split's `ScxRetry`.
#[test]
fn a_rounded_inset_at_unequal_walls_takes_no_split() {
    let blk = with_cx(|cx| scx_make::block(&Frame::WORLD, [40.0, 30.0, 20.0].map(mm), cx))
        .unwrap()
        .body;
    let hole = with_cx(|c| {
        scx_make::cylinder(
            &Frame::new(Point3::new(6.5, 6.5, 10.0), Vec3::Z, Vec3::X).unwrap(),
            mm(5.0),
            mm(20.0),
            c,
        )
    })
    .unwrap()
    .body;
    let b: Brep = with_cx(|c| boolean(&blk, &hole, BooleanOp::Subtract, c))
        .unwrap()
        .body;
    let mut asks: Vec<_> = b.faces().map(|f| (f.id(), mm(-2.0))).collect();
    asks[0].1 = mm(-2.5);
    if let Ok(done) = with_cx(|c| offset_faces(&b, &asks, Join::Round, c)) {
        assert!(!owes_scx_retry(&done.body));
    }
}
