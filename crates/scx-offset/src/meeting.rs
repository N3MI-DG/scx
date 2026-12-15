// Written for solidcorex. Apache-2.0.
//! Planar walls whose insets meet on one plane (the pin's `meeting_planar_insets` and
//! `MeetingInsets::refuse`, `offset_executive/p2.rs`, #18239; its pair search
//! `meeting_index.rs`).
//!
//! Two planar faces of a closed solid face each other across material exactly twice the wall
//! apart, so that their insets meet on one plane (a square boss inset by half its width): the
//! material between them has no offset left. The pin refuses such an inset up front as
//! [`OffsetError::WallsMeetAcross`], naming the first face of the narrowest pair and half its
//! gap, the largest wall that fits.
//!
//! **Where scx reads it.** Only after an inward shell is refused otherwise
//! ([`crate::shell`]), to name that refusal, as `crate::thin::crossing_bosses` names one:
//! never to refuse a shell scx builds (where such insets enclose nothing scx leaves the
//! protrusion solid, row `PF855`).
//!
//! **The pair.** Two offset (not open) planar faces qualify, in face order, when their
//! inward normals are opposite to within the body's crossing resolution over their joint
//! box's largest coordinate, the second lies ahead of the first along its inward normal by a
//! gap `g` with `tol < g` and `|g - 2 wall| <= tol`, a planar face shares an edge with each
//! and has its inner point strictly between their planes (the cap of the protrusion), and
//! the inner point of one, moved `g` along its inward normal, lies strictly inside the other
//! (`Face::contains_uv`), so the faces overlap across the gap. The pairs are tested by the
//! pin's sweep over every later face (its normal-cell index is a speed-up of the same tests;
//! here the search runs once, after a refusal).
//!
//! **The cavity.** As the pin, a pair is named only where the body keeps a cavity elsewhere:
//! the room test's certified witness ([`crate::room::wall_room`], the pin's `shell_wall_room`
//! on the same faces and wall), asked only once a pair is found (row `PF4532`). Where the
//! search shows no room the shell's own refusal stands, as the pin leaves such an inset to
//! the offset.
//!
//! **Partial.** The pin also passes over a pair whose faces both lie in branches its
//! empty-cell certificate removed (#22783); scx has no such set here (it reads the search
//! only after a refusal, and keeps a met protrusion solid, row `PF855`).
use std::collections::BTreeSet;

use scx_brep::{Brep, EdgeId, Face, FaceId, FaceSide, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::OffsetError;
use crate::room::{WallRoom, wall_room};

/// A planar face of the body as the pair search reads it (the pin's `PlanarWall`).
struct Wall {
    face: FaceId,
    /// A point inside the face, away from its boundary.
    at: Point3,
    /// The unit normal into the material.
    inward: Vec3,
    /// The face's box.
    extent: Extent3d,
    /// The face's edges.
    edges: BTreeSet<EdgeId>,
    /// Whether the face is offset (not open).
    offset: bool,
}

/// The first face of the narrowest pair of `body`'s planar faces whose insets by `wall > 0`
/// meet on one plane, and half that pair's gap, the largest wall that fits, where the body
/// keeps a cavity elsewhere (module docs); `None` where there is no pair or no cavity shown.
///
/// # Errors
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`] from the room test.
pub(crate) fn meeting_insets(
    body: &Brep,
    open: &[FaceId],
    wall: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, Length)>, OffsetError> {
    let Some(pair) = narrowest_pair(body, open, wall) else {
        return Ok(None);
    };
    // perf: the room search runs only here, once a pair is found on a shell already refused
    // (counted in the PF4532 slice report).
    Ok(match wall_room(body, open, wall, budget, stop)? {
        Some(WallRoom::Room { .. }) => Some(pair),
        _ => None,
    })
}

/// The pair search of [`meeting_insets`], before its cavity test.
fn narrowest_pair(body: &Brep, open: &[FaceId], wall: f64) -> Option<(FaceId, Length)> {
    if !(wall.is_finite() && wall > 0.0) {
        return None;
    }
    let tol = body.resolution().xsect().mm();
    let walls: Vec<Wall> = body.faces().filter_map(|f| planar_wall(f, open)).collect();
    let mut narrowest: Option<(FaceId, f64)> = None;
    for (i, a) in walls.iter().enumerate() {
        if !a.offset {
            continue;
        }
        for b in walls.iter().skip(i + 1).filter(|b| b.offset) {
            // Opposite to within the tolerance over both faces' extent.
            let size = a.extent.union(b.extent).max_dimension();
            if (a.inward + b.inward).length() * size > tol {
                continue;
            }
            let gap = (b.at - a.at).dot(a.inward);
            // The two insets land on one plane: where they cross instead (a rib or floor
            // thinner than two walls) the offset leaves that material solid.
            if !(gap > tol && (gap - 2.0 * wall).abs() <= tol) {
                continue;
            }
            if !capped(&walls, a, b, gap, tol) || !overlap(body, a, b, gap) {
                continue;
            }
            match narrowest {
                Some((_, g)) if g <= gap => {}
                _ => narrowest = Some((a.face, gap)),
            }
        }
    }
    narrowest.map(|(f, gap)| (f, Length::from_mm(gap / 2.0)))
}

/// `face` as a [`Wall`] where it is planar with material on one side and an inner point.
fn planar_wall(face: Face<'_>, open: &[FaceId]) -> Option<Wall> {
    let Surface::Plane(pl) = face.surface() else {
        return None;
    };
    let solid = |side| face.shell(side).region().is_solid();
    let z = pl.frame().z().as_vec();
    let inward = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => -z,
        (true, false) => z,
        _ => return None,
    };
    Some(Wall {
        face: face.id(),
        at: face.inner_point()?,
        inward,
        extent: face.bounding_box()?,
        edges: face.uses().map(|u| u.edge().id()).collect(),
        offset: !open.contains(&face.id()),
    })
}

/// A planar face sharing an edge with both `a` and `b` whose inner point lies strictly
/// between their planes: the cap of the protrusion they bound (the pin's `capped`).
fn capped(walls: &[Wall], a: &Wall, b: &Wall, gap: f64, tol: f64) -> bool {
    walls.iter().any(|c| {
        let depth = (c.at - a.at).dot(a.inward);
        depth > tol
            && depth < gap - tol
            && c.edges.iter().any(|e| a.edges.contains(e))
            && c.edges.iter().any(|e| b.edges.contains(e))
    })
}

/// Whether an inner point of either face, moved `gap` along its inward normal, projects
/// strictly inside the other: the faces overlap across the gap.
fn overlap(body: &Brep, a: &Wall, b: &Wall, gap: f64) -> bool {
    [(a, b), (b, a)].into_iter().any(|(from, onto)| {
        let Some(face) = body.face(onto.face) else {
            return false;
        };
        let Surface::Plane(pl) = face.surface() else {
            return false;
        };
        let uv = pl.invert(from.at + from.inward * gap, None).foot().at;
        face.contains_uv(uv) == Some(UvSide::Inside)
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;

    use super::*;

    /// A block 30 x 20 x 10 with a rib 10 long, 1 wide and 4 high on its top and a hole of
    /// radius 3 through it, and its bottom face.
    fn ribbed() -> (Brep, FaceId) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let box_at = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X);
        let block = scx_make::block(
            &box_at(-15.0, -10.0, 0.0).unwrap(),
            [30.0, 20.0, 10.0].map(Length::from_mm),
            cx,
        )
        .unwrap()
        .body;
        let rib = scx_make::block(
            &box_at(-5.0, -0.5, 10.0).unwrap(),
            [10.0, 1.0, 4.0].map(Length::from_mm),
            cx,
        )
        .unwrap()
        .body;
        let hole = scx_make::cylinder(
            &box_at(10.0, 0.0, -1.0).unwrap(),
            Length::from_mm(3.0),
            Length::from_mm(12.0),
            cx,
        )
        .unwrap()
        .body;
        let b = boolean(&block, &rib, BooleanOp::Union, cx).unwrap().body;
        let b = boolean(&b, &hole, BooleanOp::Subtract, cx).unwrap().body;
        let bottom = b
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().z.abs() < 1e-9))
            .map(Face::id)
            .unwrap();
        (b, bottom)
    }

    /// The pair search's answer, read with its cavity as the shell reads it.
    fn named(b: &Brep, open: &[FaceId], wall: f64) -> Option<(FaceId, Length)> {
        meeting_insets(b, open, wall, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// The ribbed block keeps a cavity under the rib's met sides at the wall 0.5, so the pair
    /// is named, as the pin's `meeting_planar_insets` with its `shell_wall_room` witness.
    #[test]
    fn a_ribs_meeting_sides_are_named_where_the_block_keeps_a_cavity() {
        let (b, bottom) = ribbed();
        for open in [vec![], vec![bottom]] {
            let (_, largest) = named(&b, &open, 0.5).unwrap();
            assert!((largest.mm() - 0.5).abs() < 1e-12, "{largest:?}");
        }
    }

    /// A slab 1 thick, 10 x 10, inset by 0.5: its two big faces meet on its middle plane,
    /// capped by its sides, but no cavity is left anywhere, so the pair is not named (the pin
    /// leaves such an inset to the offset: `MeetingInsets::refuse` reads the cavity first).
    #[test]
    fn a_slab_twice_the_wall_thick_has_a_pair_and_no_cavity() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let slab = scx_make::block(
            &Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
            [1.0, 10.0, 10.0].map(Length::from_mm),
            cx,
        )
        .unwrap()
        .body;
        let (_, largest) = narrowest_pair(&slab, &[], 0.5).unwrap();
        assert!((largest.mm() - 0.5).abs() < 1e-12, "{largest:?}");
        assert!(named(&slab, &[], 0.5).is_none());
    }

    /// The pin's pair search on the same body (its `meeting_planar_insets`): the rib's sides,
    /// 1 apart under its top, meet at the wall 0.5 only, open or closed. (The pin builds
    /// this shell: the rib's branch is empty once inset, its #22783 exemption; scx builds it
    /// too, row PF855, so the search is read only after a refusal.)
    #[test]
    fn a_ribs_sides_meet_at_half_its_width_only() {
        let (b, bottom) = ribbed();
        for open in [vec![], vec![bottom]] {
            let (face, largest) = narrowest_pair(&b, &open, 0.5).unwrap();
            assert!((largest.mm() - 0.5).abs() < 1e-12, "{largest:?}");
            let side = b.face(face).unwrap();
            let Surface::Plane(pl) = side.surface() else {
                panic!("not a plane");
            };
            assert!(pl.frame().z().as_vec().y.abs() > 1.0 - 1e-12);
            assert!((pl.frame().origin().y.abs() - 0.5).abs() < 1e-9);
            for wall in [0.4, 0.6] {
                assert!(narrowest_pair(&b, &open, wall).is_none(), "{wall}");
            }
        }
    }
}
