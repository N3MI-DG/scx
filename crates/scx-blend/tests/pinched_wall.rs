// Written for solidcorex. Apache-2.0.
//! A round along a wall's top edge, through the point where a ridge joined in front of the
//! wall just reaches the top face (the pin's #27832, `issue_27832_round_past_touching_ridge.rs`,
//! row `PF4911`). The wall is left in two plane faces that only touch at that point (it has no
//! height there), or one face whose outline touches itself there, and five edges meet at it,
//! two of them rounded: a vertex no corner kind builds, at any radius. The rounds either side
//! of the point are built in turns, each ending there on the ridge's face on its side, carried
//! on behind the wall (the pin's `pinched_wall_in_turns`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::FRAC_PI_4;

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};
use scx_brep::{Brep, EdgeId};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{
    block, edge_at, extrude_xy, mm, polygon, rel, sound, union, vertex_at, vol, with_cx,
};

/// The ridge's slopes either side of its top: it rises 2 per unit of x up to x = 25, and
/// falls 0.3 per unit past it.
const RISE: f64 = 2.0;
const FALL: f64 = 0.3;

/// A block 60 x 20 x 30 behind the plane z = 15 (its top y = 20, its front wall z = 15),
/// joined with a ridged prism in front of the wall (z 0 to 15): the ridge along z at x = 25,
/// its top at y = 20 + `dy`, its faces rising [`RISE`] per unit and falling [`FALL`] per unit
/// to x = 50, the prism's foot at y = `foot` + `dy` (the pin's `part_on`). With `dy` = 0 the
/// ridge lies in the plane of the block's top: the wall left and right of x = 25 only touches
/// at (25, 20, 15). With the foot 2 up the wall is one face, whose outline touches itself
/// there; with the foot on the block's bottom (0) the prism cuts the wall in two faces.
fn part_on(dy: f64, foot: f64) -> Brep {
    let blk = block([0.0, 0.0, 15.0], [60.0, 20.0, 30.0]);
    let ridge = extrude_xy(
        polygon(&[
            [25.0 - (20.0 - foot) / RISE, foot + dy],
            [50.0, foot + dy],
            [50.0, 12.5 + dy],
            [25.0, 20.0 + dy],
        ]),
        vec![],
        0.0,
        15.0,
    );
    union(&blk, &ridge)
}

/// [`part_on`] with the prism's foot 2 above the block's bottom: the wall is one face.
fn part(dy: f64) -> Brep {
    part_on(dy, 2.0)
}

/// Points on the wall's top edge left and right of the ridge's top.
const LEFT: [f64; 3] = [10.0, 20.0, 15.0];
const RIGHT: [f64; 3] = [40.0, 20.0, 15.0];

/// The ridge's top on the wall.
const TOP: [f64; 3] = [25.0, 20.0, 15.0];

/// Whether `s` is a plane square to z through z = 15.
fn on_wall_plane(s: &Surface) -> bool {
    match s {
        Surface::Plane(p) => {
            p.frame().z().as_vec().z.abs() > 1.0 - 1e-12
                && (p.frame().origin().z - 15.0).abs() < 1e-9
        }
        _ => false,
    }
}

/// The faces of `b` on the wall's plane z = 15 that hold the vertex at the ridge's top.
fn wall_faces_at_the_ridge(b: &Brep) -> usize {
    let v = b.vertex(vertex_at(b, TOP)).unwrap();
    let mut walls = Vec::new();
    for e in v.edges() {
        for f in e.fins().map(|f| f.face) {
            let face = b.face(f).unwrap();
            if on_wall_plane(face.surface()) && !walls.contains(&f) {
                walls.push(f);
            }
        }
    }
    walls.len()
}

/// What a round of `r` along the whole top edge (60 long, between the top and the wall, at
/// right angles) takes off with the ridge's top in the plane of the block's top: the round's
/// section (1 - pi/4) r^2 along the edge, less what the ridge's two faces, carried on behind
/// the wall, keep. In the section square to the edge, with h the depth below the top and d
/// the depth behind the wall, the round takes the square 0..r by 0..r less the quarter disc
/// about (r, r); a ridge face falling m per unit along the edge keeps, at depth h, the length
/// h / m of it. So it keeps (1 / m) times the section's first moment in h,
/// r^3 / 2 - (pi r^3 / 4 - r^3 / 3) = r^3 (5/6 - pi/4), for each of the two slopes.
fn removed(r: f64) -> f64 {
    (1.0 - FRAC_PI_4) * r * r * 60.0
        - r * r * r * (5.0 / 6.0 - FRAC_PI_4) * (1.0 / RISE + 1.0 / FALL)
}

/// The round of `edges` at `r`, with `opts`.
fn round_with(
    b: &Brep,
    edges: &[EdgeId],
    r: f64,
    opts: &BlendOptions,
) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend_with(b, &[ask], opts, cx))
}

fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Blended, InsertError> {
    round_with(b, edges, r, &BlendOptions::default())
}

/// The pin's `the_wall_has_no_height_where_the_ridge_reaches_the_top`: the part has the
/// vertex the issue names, five edges at the ridge's top, the wall's top edge in two pieces
/// there.
#[test]
fn the_wall_has_no_height_where_the_ridge_reaches_the_top() {
    let b = part(0.0);
    let v = b.vertex(vertex_at(&b, TOP)).unwrap();
    assert_eq!(v.edges().count(), 5);
    assert_ne!(edge_at(&b, LEFT), edge_at(&b, RIGHT));
    assert_eq!(b.faces().count(), 11);
    assert_eq!(wall_faces_at_the_ridge(&b), 1);
    assert_eq!(wall_faces_at_the_ridge(&part_on(0.0, 0.0)), 2);
}

/// The pin's `a_round_through_the_point_where_its_wall_has_no_height_builds`: the round
/// through that vertex builds, at a radius the wall has room for elsewhere (0.5) and at the
/// issue's (2), with the wall in one face or in two: one solid the full check accepts, two
/// faces more (the two rounds; the ridge's faces are carried on in place), less the closed
/// form's volume.
#[test]
fn a_round_through_the_point_where_its_wall_has_no_height_builds() {
    for foot in [2.0, 0.0] {
        for r in [0.5, 2.0] {
            let at = format!("foot {foot} r {r}");
            let b = part_on(0.0, foot);
            let before = vol(&b);
            let faces = b.faces().count();
            let edges = [edge_at(&b, LEFT), edge_at(&b, RIGHT)];
            let made = round(&b, &edges, r).unwrap_or_else(|e| panic!("{at}: {e:?}"));
            let after = &made.done.body;
            sound(&at, after);
            assert_eq!(after.faces().count(), faces + 2, "{at}");
            let rounds = made
                .made
                .iter()
                .filter(|m| !matches!(after.face(m.face()).unwrap().surface(), Surface::Plane(_)))
                .count();
            assert_eq!(rounds, 2, "{at}: {} made", made.made.len());
            let v = vol(after);
            assert!(
                rel(v, before - removed(r)) < 1e-9,
                "{at}: removed {} for {}",
                before - v,
                removed(r)
            );
        }
    }
}

/// The pin's `a_round_too_large_through_that_point_is_refused_as_too_large`: a round through
/// that vertex too large for the wall elsewhere (it is 7.5 high over the ridge's foot at
/// x = 50) is refused as too large, as that side's round alone is, not as a corner that
/// cannot be built: the size named is one the round through the vertex builds at. One too
/// large for the block's top (15 deep) on both sides is refused as each side is.
#[test]
#[ignore = "row to come: past the ridge's foot (r >= 7.49) the right side alone goes to the roll over the strip, \
            refused Unrolled (Crowded at the pinch's five edges) where the pin's kernel refuses TooLarge 7.49"]
fn a_round_too_large_through_that_point_is_refused_as_too_large() {
    let b = part(0.0);
    let edges = [edge_at(&b, LEFT), edge_at(&b, RIGHT)];
    let refused = round(&b, &edges, 10.0).map(|_| ()).unwrap_err();
    let InsertError::TooLarge { fits, .. } = refused else {
        panic!("{refused:?}")
    };
    assert!((fits - 7.49).abs() < 1e-9, "{fits}");
    let built = round(&b, &edges, fits).unwrap_or_else(|e| panic!("{fits}: {e:?}"));
    sound("fits", &built.done.body);
    let refused = round(&b, &edges, 25.0).map(|_| ()).unwrap_err();
    assert!(matches!(refused, InsertError::NoRoom { .. }), "{refused:?}");
}

/// The pin's `the_rounds_in_turns_are_the_rounds_of_each_side`: each side's round alone
/// already ends at the vertex on the ridge's face (the End of one edge): the two turns are
/// those, and together they take off what the sides take off apart.
#[test]
fn the_rounds_in_turns_are_the_rounds_of_each_side() {
    let r = 2.0;
    let mut apart = 0.0;
    for pick in [LEFT, RIGHT] {
        let b = part(0.0);
        let before = vol(&b);
        let e = edge_at(&b, pick);
        let made = round(&b, &[e], r).unwrap_or_else(|e| panic!("{pick:?}: {e:?}"));
        sound(&format!("{pick:?}"), &made.done.body);
        apart += before - vol(&made.done.body);
    }
    assert!(
        (apart - removed(r)).abs() < 1e-6,
        "{apart} for {}",
        removed(r)
    );
}

/// What a round of `r` along the whole top edge takes off with the ridge's top `h0` below the
/// block's top (the pin's `removed_below`): the round's section along the 60-long edge, less
/// what each ridge face falling m per unit, carried on behind the wall, keeps: at the depth h
/// below the top (h past h0) the length (h - h0) / m of the round's width
/// r - sqrt(r^2 - (r - h)^2) behind the wall, so (1 / m) times its integral over h in [h0, r]
/// (Simpson, 2000 intervals). At h0 = 0 that is [`removed`].
fn removed_below(r: f64, h0: f64) -> f64 {
    let n = 2000_u32;
    let step = (r - h0) / f64::from(n);
    let mut moment = 0.0;
    for i in 0..=n {
        let h = h0 + step * f64::from(i);
        let width = r - (r * r - (r - h) * (r - h)).max(0.0).sqrt();
        let w = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        moment += w * (h - h0) * width;
    }
    moment *= step / 3.0;
    (1.0 - FRAC_PI_4) * r * r * 60.0 - moment * (1.0 / RISE + 1.0 / FALL)
}

/// The pin's `a_ridge_below_or_above_the_top_is_rounded`: with the ridge's top 1 below the
/// block's top the wall is one face 1 high at its lowest and the edge is one edge. A round of
/// 2 runs into the ridge; since the pin's #3466 (row `PF5313`) it builds, cut off by the
/// ridge's faces carried on behind the wall ([`removed_below`]). With the top 1 above, the
/// ridge breaks the edge in two, and both pieces round as before.
#[test]
fn a_ridge_below_or_above_the_top_is_rounded() {
    let below = part(-1.0);
    let e = edge_at(&below, LEFT);
    assert_eq!(e, edge_at(&below, RIGHT));
    let before = vol(&below);
    let made = round(&below, &[e], 2.0).unwrap_or_else(|e| panic!("{e:?}"));
    sound("below", &made.done.body);
    let took = before - vol(&made.done.body);
    assert!(rel(took, removed_below(2.0, 1.0)) < 1e-7, "{took}");
    // at h0 = 0 the width's square root has an infinite slope at the top, which Simpson only
    // meets to about 1e-7 there
    assert!(rel(removed_below(2.0, 0.0), removed(2.0)) < 1e-6);
    let above = part(1.0);
    let edges = [edge_at(&above, LEFT), edge_at(&above, RIGHT)];
    let made = round(&above, &edges, 2.0).unwrap_or_else(|e| panic!("{e:?}"));
    sound("above", &made.done.body);
}

/// The pin's `a_round_past_a_ridge_just_below_the_top_is_cut_off_by_its_faces` (#27832's
/// second part): with the ridge's top 1.0043 below the block's top, a round of 2 was refused
/// naming a size; since the pin's #3466 (row `PF5313`) it builds, cut off by the ridge's
/// faces ([`removed_below`]), so there is no refusal to name a size. The size-naming check
/// moved to a refusal that stays (`too_large.rs`,
/// `a_refused_round_names_the_size_a_search_for_the_largest_builds`).
#[test]
fn a_round_past_a_ridge_just_below_the_top_is_cut_off_by_its_faces() {
    let low = 1.0043;
    let b = part(-low);
    let before = vol(&b);
    let e = edge_at(&b, LEFT);
    let made = round(&b, &[e], 2.0).unwrap_or_else(|e| panic!("{e:?}"));
    sound("low", &made.done.body);
    let took = before - vol(&made.done.body);
    assert!(rel(took, removed_below(2.0, low)) < 1e-7, "{took}");
}
