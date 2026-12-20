// Written for solidcorex. Apache-2.0.
//! The lab's loft (PF6126, [`scx_lab::loft`]) on the pin: each profile's pieces
//! ([`scx_lab::taper::Profile::pieces`], the same points scx gets) as `solidcore_ops::sweep::Curve`s
//! placed by their section's frame, lofted by `solidcore_ops::sweep::loft_leaving` (degree 1:
//! two sections, capped; SolidCraft's pin route) with each end's angle (radians) and strength,
//! or by `solidcore_ops::sweep::loft` where both ends are free, as SolidCraft's pin route
//! chooses. Built in world coordinates: the caller's placement is the identity.

use scx_lab::loft::Loft;
use scx_lab::taper::{Piece, Profile};
use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use solidcore_ops as ops;
use solidcore_ops::Body;
use solidcore_ops::sweep::{Curve, LoftLeave};

/// The pin's curves of `profile` in `frame`'s `x, y` plane, `None` where
/// [`Profile::pieces`] makes none.
fn curves(profile: &Profile, frame: &Frame) -> Option<Vec<Curve>> {
    let p3 = |p: [f64; 2]| frame.to_world(Point3::new(p[0], p[1], 0.0)).to_array();
    let (x, z) = (frame.x().as_vec().to_array(), frame.z().as_vec().to_array());
    let neg = |v: [f64; 3]| [-v[0], -v[1], -v[2]];
    let arc = |centre: [f64; 2], radius: f64, axis: [f64; 3], start: f64, end: f64| Curve::Arc {
        center: p3(centre),
        axis,
        reference: x,
        radius,
        start,
        end,
    };
    Some(
        profile
            .pieces()?
            .into_iter()
            .map(|piece| match piece {
                Piece::Line { start, end } => Curve::Line {
                    start: p3(start),
                    end: p3(end),
                },
                Piece::Arc {
                    centre,
                    radius,
                    from,
                    to,
                    clockwise: false,
                    ..
                } => arc(centre, radius, z, from, to),
                // clockwise: the same arc about -z, its angles negated
                Piece::Arc {
                    centre,
                    radius,
                    from,
                    to,
                    clockwise: true,
                    ..
                } => arc(centre, radius, neg(z), -from, -to),
                Piece::Circle { centre, radius } => {
                    arc(centre, radius, z, 0.0, 2.0 * core::f64::consts::PI)
                }
            })
            .collect(),
    )
}

/// `l` built on the pin in world coordinates.
///
/// # Errors
///
/// [`ops::Error::Argument`] for a degenerate frame or a profile that makes no region; the
/// pin's loft's error.
pub fn make(l: &Loft) -> ops::Result<Body> {
    let mut sections = Vec::with_capacity(2);
    for (at, profile) in l.at.iter().zip(&l.profiles) {
        let f = scx_lab::run::frame(at).ok_or(ops::Error::Argument)?;
        sections.push(curves(profile, &f).ok_or(ops::Error::Argument)?);
    }
    if l.is_free() {
        return ops::sweep::loft(&sections, 1, true);
    }
    let leaves = [0, 1].map(|k| LoftLeave {
        angle: l.leave.get(k).copied().unwrap_or(0.0).to_radians(),
        strength: l.strength.get(k).copied().unwrap_or(1.0),
    });
    ops::sweep::loft_leaving(&sections, 1, true, leaves)
}
