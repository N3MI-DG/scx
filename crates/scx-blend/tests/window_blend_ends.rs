// Written for solidcorex. Apache-2.0.
//! Rows `PF6593`, `PF6587`, `PF6617`: a blend of the outer top edge of a window through a wall
//! ends the same way at both of its ends, and follows the one wall-foot setting there.
//!
//! The wall is 3 thick (`x` 0 to 3), 60 wide and 60 high, the window `z` 15 to 45. In plan its
//! sides are the lines `|y| = 15 + m x` up to `x = at`, and from there narrow by `k` per unit of
//! `x` (a filled inner corner; whole corners at `at = 3`). The edge is `x = 0, z = 45`. Each
//! side's foot on the ceiling meets the edge's end, so the blend ends on that side:
//!
//! - cut under ([`WallFoot::CutUnder`]) on the side's own plane carried on up, the corner's
//!   material above the ceiling cut with the rest (the pin's, where it builds);
//! - stopped ([`WallFoot::Stop`]) on the side and the corner both.
//!
//! What a blend takes is `int h(x) w(x) dx` over the wall for each side, `w` its half width (the
//! side's line all the way, or the corner's past `at`) and `h` the section's height over the
//! ceiling: `min(d - x, 15)` for a chamfer (15 of wall over the window); for a round `r <= 3`,
//! `r - sqrt(r^2 - (r - x)^2)`; for a larger one, which keeps the ceiling's far edge, the circle
//! through that edge, `c - sqrt(r^2 - (r - x)^2)`, `c = sqrt(r^2 - (r - 3)^2)`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, WallFoot, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_surface::blend::Section;

use crate::sc::{block, cut, edge_at, extrude_xy, mm, polygon, sound, vol};

const WALL: f64 = 3.0;
const CEILING: f64 = 45.0;
const OVER: f64 = 15.0;

#[derive(Debug, Clone, Copy)]
struct Window {
    /// The slopes of the sides at `y < 0` and `y > 0`.
    m: [f64; 2],
    at: f64,
    k: f64,
}

impl Window {
    fn half(self, m: f64, x: f64, stopped: bool) -> f64 {
        if stopped && x > self.at {
            15.0 + m * self.at - self.k * (x - self.at)
        } else {
            15.0 + m * x
        }
    }

    fn body(self) -> Brep {
        let xs: &[f64] = if self.at < WALL {
            &[-1.0, self.at, 3.5]
        } else {
            &[-1.0, 3.5]
        };
        let half = |m: f64, x: f64| self.half(m, x, self.at < WALL);
        let mut pts: Vec<[f64; 2]> = xs.iter().map(|&x| [x, -half(self.m[0], x)]).collect();
        pts.extend(xs.iter().rev().map(|&x| [x, half(self.m[1], x)]));
        let opening = extrude_xy(polygon(&pts), Vec::new(), 15.0, CEILING);
        cut(
            &block([0.0, -30.0, 0.0], [WALL, 60.0, CEILING + OVER]),
            &opening,
        )
    }

    /// `int_0^min(d, 3) h (w- + w+)`, the two sides' half widths: Simpson on each smooth piece, exact for the chamfer's cubics;
    /// the round in `x = t^2`, smooth at the edge.
    fn taken(self, d: f64, is_round: bool, stopped: bool) -> f64 {
        let end = d.min(WALL);
        let c = if d > WALL {
            (d * d - (d - WALL) * (d - WALL)).sqrt()
        } else {
            d
        };
        let h = |x: f64| {
            if is_round {
                c - (d * d - (d - x) * (d - x)).max(0.0).sqrt()
            } else {
                (d - x).min(OVER)
            }
        };
        let mut cuts = [0.0, self.at.min(end), (d - OVER).clamp(0.0, end), end];
        cuts.sort_by(f64::total_cmp);
        let f = |t: f64| {
            h(t * t)
                * self
                    .m
                    .map(|m| self.half(m, t * t, stopped))
                    .iter()
                    .sum::<f64>()
                * 2.0
                * t
        };
        let n = 2000_u32;
        cuts.windows(2)
            .map(|w| {
                let (a, b) = (w[0].sqrt(), w[1].sqrt());
                let s = (b - a) / f64::from(n);
                (0..n)
                    .map(|i| {
                        let t = a + f64::from(i) * s;
                        (f(t) + 4.0 * f(t + s / 2.0) + f(t + s)) * s / 6.0
                    })
                    .sum::<f64>()
            })
            .sum()
    }
}

/// The window's outer top edge blended by `d`.
fn blended(
    b: &Brep,
    d: f64,
    is_round: bool,
    foot: WallFoot,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let (size, section) = if is_round {
        (Size::Radius(mm(d)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    };
    let ask = BlendAsk {
        edges: vec![edge_at(b, [0.0, 0.0, CEILING])],
        size,
        section,
    };
    let opts = BlendOptions {
        wall_foot: foot,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &opts, &mut cx).map(|x| x.done.body)
}

/// Whether the blend must build: the rest is refused (a square or widening window's chamfer
/// wider than its wall names the size that fits, `chamfer_past_slivers.rs`; past a filled
/// corner within the wall's thickness, row `PF4948`), and where it builds it is held all the
/// same.
fn must_build(w: Window, d: f64, is_round: bool, foot: WallFoot) -> bool {
    let narrows = w.m.iter().any(|&m| m < 0.0);
    if is_round {
        return narrows && d <= 5.0;
    }
    if foot == WallFoot::Stop {
        narrows || (w.at < WALL && d > WALL)
    } else {
        narrows && d > WALL
    }
}

/// Every blend of the window at sizes either side of each change (the filled corner's depth,
/// the wall's thickness, its height over the window): both settings, both proofs, what it takes
/// against the closed form, and the body sound.
fn both_ends_follow_the_setting(w: Window) {
    let b = w.body();
    for d in [w.at - 0.05, w.at + 0.2, 3.2, 5.0, 16.0] {
        for (is_round, foot) in [
            (false, WallFoot::Stop),
            (false, WallFoot::CutUnder),
            (true, WallFoot::Stop),
            (true, WallFoot::CutUnder),
        ] {
            let want = w.taken(d, is_round, foot == WallFoot::Stop);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("{w:?} {d} round {is_round} {foot:?} {proofs:?}");
                match blended(&b, d, is_round, foot, proofs) {
                    Ok(done) => {
                        sound(&what, &done);
                        let took = vol(&b) - vol(&done);
                        assert!((took - want).abs() < 1e-5, "{what}: {took} against {want}");
                    }
                    Err(e) => assert!(!must_build(w, d, is_round, foot), "{what}: {e:?}"),
                }
            }
        }
    }
}

/// Rows `PF6593` and `PF6587`: sides that narrow inwards, by more and by less than the corner
/// does. Before, one end was cut on the side's plane and the other stopped on the corner
/// (198.0408 at slope -1.5, size 4, where stopped is 198.0816 and cut under 198), and cut under
/// one end ran on to the end of the wall (469.8 at slope -0.2, size 5, for 309.6).
#[test]
fn a_narrowing_window_s_blend_ends_alike_at_both_ends() {
    for m in [-1.5, -0.5, -0.2] {
        for (at, k) in [(1.0, 0.3), (2.6, 1.05), (WALL, 0.0)] {
            both_ends_follow_the_setting(Window { m: [m; 2], at, k });
        }
    }
}

/// Row `PF6617`: square and widening sides, the chamfer deeper than the wall stopped on the
/// filled corners, at 16 past the wall's top too (cut under them before: 1290 at slope 0 for
/// 1287.7936).
#[test]
fn a_square_or_widening_window_s_chamfer_stops_on_its_filled_corners() {
    for m in [0.0, 0.2, 0.5] {
        for k in [1.05, 3.0] {
            both_ends_follow_the_setting(Window {
                m: [m; 2],
                at: 2.6,
                k,
            });
        }
    }
}

/// A side that narrows and one that does not: the box that takes one end's wall away holds the
/// other's, so both ends' walls are planned together, whichever comes first.
#[test]
fn a_lopsided_window_s_blend_ends_on_each_side() {
    for m in [[-0.2, 0.2], [0.2, -0.2], [0.0, -0.5]] {
        for (at, k) in [(2.6, 1.05), (WALL, 0.0)] {
            both_ends_follow_the_setting(Window { m, at, k });
        }
    }
}
