// Written for solidcorex. Apache-2.0.
//! Row PF4329: the pin's `issue_32442_shell_chamfered_ball_pocket_across_positions`
//! (`solidcore-ops` `offset_surface.rs`, pin #32485, solidcraft#32442). A 40 x 40 x 20 plate
//! less a ball of radius `r` about `(cx, cy, 20)`, the pocket's rim chamfered `d` (equal
//! distances), shelled `t` thick inside, open at the bottom or closed. The chamfer is a band of
//! revolution between the top plane and the ball, both about the vertical axis through the
//! ball's centre; once the wall consumes it, the top's and the ball's insets meet in a sharp
//! circle and the cavity is the plate's inset less the ball grown by `t`, whose part below the
//! cavity's ceiling `z = 20 - t` is a cap of height `r` of the ball of radius `r + t`:
//! `π r² (2 r + 3 t) / 3`.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_num::fmath;

use crate::sc_b11::{block, chamfer, cut, shelled, sound, sphere, vol};

fn counts(b: &Brep) -> usize {
    b.faces().count()
}

/// The pin's `build_pocket`: the plate less the ball, its rim chamfered `d`, and its volume.
fn pocket(cx: f64, cy: f64, r: f64, d: f64) -> (Brep, f64) {
    let plate = block([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0]);
    let b = cut(&plate, &sphere([cx, cy, 20.0], r));
    let b = chamfer(&b, &[[cx, cy + r, 20.0]], d);
    let v = vol(&b);
    (b, v)
}

/// The pin's `cavity_vol`: the cavity once the chamfer has no inset.
fn cavity(r: f64, t: f64, closed: bool) -> f64 {
    let h = if closed { 20.0 - 2.0 * t } else { 20.0 - t };
    (40.0 - 2.0 * t) * (40.0 - 2.0 * t) * h - PI / 3.0 * r * r * (2.0 * r + 3.0 * t)
}

/// One case: shelled `t` (open at the bottom unless `closed`), `faces` faces and the closed
/// form's volume to the pin test's 1e-5, Full clean; the failure as text.
fn case(label: &str, (cx, cy, r, d): (f64, f64, f64, f64), t: f64, closed: bool) -> Option<String> {
    let (b, outer) = pocket(cx, cy, r, d);
    let open: &[[f64; 3]] = if closed { &[] } else { &[[-19.0, -19.0, 0.0]] };
    let s = match shelled(&b, open, t) {
        Ok(s) => s,
        Err(e) => return Some(format!("{label}: shell failed: {e:?}")),
    };
    let want = outer - cavity(r, t, closed);
    let got = vol(&s);
    let faces = counts(&s);
    let want_faces = if closed { 15 } else { 14 };
    if faces != want_faces {
        return Some(format!("{label}: faces={faces} vs want={want_faces}"));
    }
    if !got.is_finite() || (got - want).abs() > 1e-5 * want {
        return Some(format!("{label}: vol={got:.6} vs want={want:.6}"));
    }
    sound(label, &s);
    None
}

/// The pin's open-bottom grid: positions across the plate at a wall of 1, and walls 1.2 to 3
/// at two positions; then the other radii and chamfers of solidcraft#32442; then two closed
/// shells. Every one ends with the chamfer left out of the cavity.
#[test]
fn a_shell_past_a_ball_pockets_rim_chamfer_drops_it_across_positions() {
    let (r, d) = (6.0, 0.5);
    let mut failures = Vec::new();
    for (cx, cy, t) in [
        (0.0, 0.0, 1.0),
        (-6.0, 0.0, 1.0),
        (-6.0, 3.0, 1.0),
        (-3.0, 6.0, 1.0),
        (-3.0, 3.0, 1.0),
        (0.0, 6.0, 1.0),
        (3.0, 3.0, 1.0),
        (6.0, 3.0, 1.0),
        (-3.0, -3.0, 1.0),
        (3.0, -3.0, 1.0),
        (-3.0, -6.0, 1.0),
        (0.0, -6.0, 1.0),
        (6.0, -6.0, 1.0),
        (5.0, 0.0, 1.0),
        (0.0, 0.0, 1.2),
        (5.0, 0.0, 1.2),
        (0.0, 0.0, 1.5),
        (5.0, 0.0, 1.5),
        (0.0, 0.0, 2.0),
        (5.0, 0.0, 2.0),
        (0.0, 0.0, 3.0),
        (5.0, 0.0, 3.0),
    ] {
        let label = format!("pos ({cx},{cy}) t={t}");
        failures.extend(case(&label, (cx, cy, r, d), t, false));
    }
    for (rad, ch, t) in [(4.0, 0.5, 1.0), (5.0, 1.0, 2.5), (8.0, 1.0, 2.0)] {
        let label = format!("r={rad} d={ch} t={t}");
        failures.extend(case(&label, (0.0, 0.0, rad, ch), t, false));
    }
    for (cx, cy) in [(0.0, 0.0), (5.0, 0.0)] {
        let label = format!("closed ({cx},{cy}) t=1");
        failures.extend(case(&label, (cx, cy, r, d), 1.0, true));
    }
    assert!(
        failures.is_empty(),
        "{} failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

/// The pin's control: at a wall of 0.9 the chamfer still has an inset (15 faces).
#[test]
fn a_shell_short_of_a_ball_pockets_rim_chamfer_keeps_it() {
    let (b, _) = pocket(0.0, 0.0, 6.0, 0.5);
    let s = shelled(&b, &[[-19.0, -19.0, 0.0]], 0.9).unwrap_or_else(|e| panic!("{e:?}"));
    sound("t=0.9", &s);
    assert_eq!(counts(&s), 15);
}

/// A sector of the band (row `PF4329`): the ball about `(16, 0, 20)` or `(17, 0, 20)` breaks
/// through the side `x = 20`, so the rim is an arc ending on that side and its chamfer one
/// loop of four edges, its rails on the top and on the ball, its ends on the side. At a wall
/// of 1 the chamfer has no inset, as round the whole rim: the cavity is the plate's inset less
/// the ball grown by 1 (14 faces), its volume the Boolean's of those two to 1e-9. The pin's
/// recorded shells (4600.649515328 and 4584.115806264) are a little less: its chamfer's foot on
/// the ball is the chord 0.5 round it, scx's the arc (ruling D59, row `PF5783`; docs/12
/// `chamfer-section-chord-setback`), so its pocket takes more by at most the two sections'
/// difference turned round the whole rim, `2 pi (r + d)` times
/// `[d r sin t - r^2 (t - sin t)] / 2` at the chord's turn `t = 2 asin(d / 2r)` less at the
/// arc's `t = d / r` (0.0014). Short of it (0.4) the chamfer keeps its inset (15 faces).
#[test]
fn a_shell_past_a_rim_chamfer_sector_beside_a_ball_drops_it() {
    for (cx, pin) in [(16.0, 4_600.649_515_328), (17.0, 4_584.115_806_264)] {
        let label = format!("({cx}, 0)");
        let (b, outer) = pocket(cx, 0.0, 6.0, 0.5);
        let s =
            shelled(&b, &[[-19.0, -19.0, 0.0]], 1.0).unwrap_or_else(|e| panic!("{label}: {e:?}"));
        sound(&label, &s);
        assert_eq!(counts(&s), 14, "{label}");
        let inset = block([-19.0, -19.0, 0.0], [38.0, 38.0, 19.0]);
        let want = outer - vol(&cut(&inset, &sphere([cx, 0.0, 20.0], 7.0)));
        let got = vol(&s);
        assert!((got - want).abs() < 1e-9 * want, "{label}: {got} {want}");
        let (r, d) = (6.0_f64, 0.5_f64);
        let section = |t: f64| 0.5 * (d * r * fmath::sin(t) - r * r * (t - fmath::sin(t)));
        let most =
            2.0 * PI * (r + d) * (section(2.0 * fmath::asin(d / (2.0 * r))) - section(d / r));
        assert!(
            got > pin && got - pin < most,
            "{label}: {got} pin {pin}, {most}"
        );
    }
    let (b, _) = pocket(16.0, 0.0, 6.0, 0.5);
    let s = shelled(&b, &[[-19.0, -19.0, 0.0]], 0.4).unwrap_or_else(|e| panic!("{e:?}"));
    sound("t=0.4", &s);
    assert_eq!(counts(&s), 15);
}
