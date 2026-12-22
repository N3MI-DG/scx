// Written for solidcorex. Apache-2.0.
//! A window's edge blended deeper than the wall is thick (row `PF6539`), against closed forms.
//! The window's sides are walls the edge runs into: the blend is cut on their planes carried on
//! up, whatever the size, never run on past them (`narrow_end.rs`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::InsertError;
use scx_brep::Brep;

use crate::sc::{
    block, chamfer, chamfer_cut_under, cut, edge_at, extrude_xy, polygon, refused, sound, vol,
};

/// The wall's thickness, the depth its filled corners start at, and the window's ceiling in
/// [`wall_with_window`].
const WALL: f64 = 3.0;
const CORNER_CUT_AT: f64 = 2.6;
const CEILING: f64 = 45.0;

/// A wall 3 thick (x from 0 to 3, 60 along y, 60 tall) with a window through it from z = 15 to
/// z = 45. In plan the window's sides are `|y| = 15 + m x` from the outer face in to x =
/// `cut_at`, and from there it narrows by 1.05 per unit of x: with `cut_at` under the wall's
/// thickness its inner corners stay filled. `cut_at` at the thickness is a window with whole
/// corners.
fn wall_with_window(m: f64, cut_at: f64) -> Brep {
    let side = |x: f64| 15.0 + m * x;
    let mut half = vec![[-1.0, side(-1.0)]];
    if cut_at < WALL {
        half.push([cut_at, side(cut_at)]);
        half.push([3.5, side(cut_at) - 1.05 * (3.5 - cut_at)]);
    } else {
        half.push([3.5, side(3.5)]);
    }
    let mut pts: Vec<[f64; 2]> = half.iter().map(|p| [p[0], -p[1]]).collect();
    pts.extend(half.iter().rev().copied());
    let window = extrude_xy(polygon(&pts), Vec::new(), 15.0, CEILING);
    cut(&block([0.0, -30.0, 0.0], [WALL, 60.0, 60.0]), &window)
}

/// The pin's `a_window_chamfer_of_the_wall_s_thickness_or_more_names_a_size_that_fits`, the
/// window with whole corners: the chamfer's rail leaves the ceiling across the wall's far face,
/// so it is refused, naming the thickness less the fit margin; before, it was run on past the
/// window's sides and capped square where they end (159.12 taken at 3.2, where the wedge
/// between the sides' planes holds 155.16). With filled corners it was run on alike (158.304 at
/// 3.2) and is refused too; the pin's 2.99 there is row `PF4948`. At the thickness, with whole
/// corners, it still builds: the wedge `x + (z - 45) < d` between `|y| < 15 + m x` is
/// `15 d^2 + m d^3 / 3`.
#[test]
fn a_window_chamfer_deeper_than_the_wall_is_not_run_on_past_the_sides() {
    let m = 0.2;
    for cut_at in [CORNER_CUT_AT, WALL] {
        let b = wall_with_window(m, cut_at);
        let e = [edge_at(&b, [0.0, 0.0, CEILING])];
        for d in [3.2, 5.0] {
            for blend in [chamfer, chamfer_cut_under] {
                match refused(blend(&b, &e, d)) {
                    InsertError::TooLarge { fits, .. } => assert!(
                        cut_at < WALL || (fits - (WALL - 0.01)).abs() < 1e-6,
                        "{d}: {fits}"
                    ),
                    e => panic!("{cut_at} {d}: {e:?}"),
                }
            }
        }
    }
    let b = wall_with_window(m, WALL);
    for d in [WALL - 0.01, WALL] {
        let done = chamfer(&b, &[edge_at(&b, [0.0, 0.0, CEILING])], d).unwrap();
        sound("whole corners", &done);
        let want = vol(&b) - 15.0 * d * d - m * d * d * d / 3.0;
        assert!(
            (vol(&done) - want).abs() < 1e-6,
            "{d}: {} against {want}",
            vol(&done)
        );
    }
}

/// Row `PF6539`'s control: deep enough to pass over the wall's top, 15 above the window, the
/// chamfer 16 builds with whole corners. What it takes is the wedge between the sides' planes
/// under the top, `2 (15 + m x) min(15, 16 - x)` over the thickness: `1290 + 377 m / 3`.
#[test]
fn a_window_chamfer_over_the_wall_s_top_takes_the_wedge_between_the_sides() {
    for m in [0.2, 0.5] {
        let b = wall_with_window(m, WALL);
        let e = [edge_at(&b, [0.0, 0.0, CEILING])];
        for blend in [chamfer, chamfer_cut_under] {
            let done = blend(&b, &e, 16.0).unwrap_or_else(|e| panic!("m {m}: {e:?}"));
            sound(&format!("m {m}"), &done);
            let (took, want) = (vol(&b) - vol(&done), 1290.0 + 377.0 * m / 3.0);
            assert!((took - want).abs() < 1e-6, "m {m}: {took} against {want}");
            assert_eq!(done.faces().len(), 10, "m {m}: faces");
        }
    }
}

#[test]
fn zz_probe() {
    for m in [0.2, 0.0, -0.2] {
        for cut_at in [CORNER_CUT_AT, WALL] {
            for d in [2.8_f64, 2.99, 3.0, 3.2, 4.0, 5.0, 8.0, 14.0] {
                let b = wall_with_window(m, cut_at);
                let e = [edge_at(&b, [0.0, 0.0, CEILING])];
                // the wedge x + (z - 45) < d between the sides' planes, within the wall
                let t = d.min(WALL);
                let want =
                    30.0 * (d * t - t * t / 2.0) + 2.0 * m * (d * t * t / 2.0 - t * t * t / 3.0);
                for (how, r) in [
                    ("under", chamfer_cut_under(&b, &e, d)),
                    ("stop", chamfer(&b, &e, d)),
                ] {
                    match r {
                        Ok(x) => eprintln!(
                            "TBL m {m} at {cut_at} d {d} want {want:.6} {how} took {:.6} faces {}",
                            vol(&b) - vol(&x),
                            x.faces().len()
                        ),
                        Err(x) => eprintln!(
                            "TBL m {m} at {cut_at} d {d} want {want:.6} {how} {}",
                            format!("{x:?}").chars().take(120).collect::<String>()
                        ),
                    }
                }
            }
        }
    }
    panic!("probe");
}
