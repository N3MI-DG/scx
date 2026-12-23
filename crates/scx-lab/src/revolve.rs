// Written for solidcorex. Apache-2.0.
//! Revolves in the case lab: a planar profile in a frame's `x, y` plane turned a whole turn
//! about the frame's y axis, as SolidCraft's Revolve feature turns a sketch's region about a
//! line of the sketch.
//!
//! A script writes `revolve(frame, profile)`; the profile is the tapered extrusion's
//! ([`crate::taper::Profile`]: `disc`, `polygon`, `arc_polygon`, ...) and lies on one side of the
//! axis, touching it at most (each kernel refuses one that crosses it). A side along the axis
//! sweeps no face, and a corner on the axis is a pole. The walls' seams lie in the frame's
//! `x, y` plane, on the profile's side.
//!
//! | lab | scx | pin |
//! |---|---|---|
//! | `revolve(frame, profile)` | `scx_make::revolve` of the [`Region`], [`Turn::Full`] | `solidcore_ops::sweep::revolve` of the curves about y, a whole turn, capped, then the frame |
//!
//! Both kernels get the profile from [`crate::taper::Profile::pieces`], the same points to the
//! bit.

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_make::Turn;
use scx_num::frame::Frame;
use scx_planar::Region;

use crate::case::Place;
use crate::run::NotMade;
use crate::taper::Profile;

/// A revolve of a profile, a primitive of the recipe ([module](self)).
#[derive(Debug, Clone, PartialEq)]
pub struct Revolved {
    /// The frame: the profile in its `x, y` plane, turned about its y axis.
    pub at: Place,
    /// The profile.
    pub profile: Profile,
}

/// `r` built on scx in `frame` (its [`Revolved::at`]). A failure is node `node`'s, by the
/// kernel's name: `lab_profile_degenerate` for a profile [`Profile::pieces`] refuses, the
/// region's [`scx_planar::PlanarError`] or the revolve's [`scx_make::MakeError`].
///
/// # Errors
///
/// As above.
pub fn build(r: &Revolved, node: usize, frame: &Frame, cx: &mut Cx<'_>) -> Result<Brep, NotMade> {
    let named = |kind: &str, name: &str| NotMade {
        node,
        kind: kind.to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    };
    let segments = r
        .profile
        .segments()
        .ok_or_else(|| named("refused", "lab_profile_degenerate"))?;
    let region = Region::new(segments, Vec::new(), cx.doc.resolution())
        .map_err(|e| named(e.kind().name(), e.name()))?;
    scx_make::revolve(&region, frame, Turn::Full, cx)
        .map(|m| m.body)
        .map_err(|e| named(e.kind().name(), e.name()))
}
