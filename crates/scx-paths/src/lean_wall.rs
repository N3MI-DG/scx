// Written for solidcorex. Apache-2.0.
//! A wall a cable leans on ([`LeanWall`]): how clear of it a point is, which way it pushes, and
//! the least turn of a direction off it ([`turn_share`], [`slid_off`]). The solve that lays a
//! cable along its walls is the caller's (SolidCraft's `cad_geom::lean_geom`).
//!
//! | pin | here |
//! |---|---|
//! | `LeanWall::{clearance, outward}` | the same names; a normal or an axis is a [`UnitVec3`] |
//! | `turn_share`, `slid_off` | the same names |
//! | `tangent_shares(u, v, n)` | `[u.dot(n), v.dot(n)]` ([`Vec3::dot`]) |

use scx_num::vector3d::{Point3, UnitVec3, Vec3};

/// A wall a cable leans on: a plane, or a rounded one (a cylinder). The cable stays where the
/// wall's [`clearance`](Self::clearance) is zero or above, and leans on it where it is zero.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum LeanWall {
    /// The plane through `point`.
    Plane {
        /// A point on the plane.
        point: Point3,
        /// The normal, to the cable's side of the wall.
        normal: UnitVec3,
    },
    /// The cylinder of `radius` about the axis through `origin` along `axis`, the cable outside
    /// it.
    Cylinder {
        /// A point on the axis.
        origin: Point3,
        /// The axis's direction.
        axis: UnitVec3,
        /// The cylinder's radius.
        radius: f64,
    },
}

impl LeanWall {
    /// How far `p` is clear of the wall: zero on its surface, above it on the cable's side,
    /// below it where the cable would cross the wall.
    #[must_use]
    pub fn clearance(&self, p: Point3) -> f64 {
        match *self {
            Self::Plane { point, normal } => p.distance_along(point, *normal),
            Self::Cylinder {
                origin,
                axis,
                radius,
            } => (p - origin).project_to_plane(*axis).length() - radius,
        }
    }

    /// The wall's normal at the point of its surface nearest `p`, to the cable's side: the way
    /// the wall pushes. `None` on a cylinder's axis, which has no side to name.
    #[must_use]
    pub fn outward(&self, p: Point3) -> Option<UnitVec3> {
        match *self {
            Self::Plane { normal, .. } => Some(normal),
            Self::Cylinder { origin, axis, .. } => {
                (p - origin).project_to_plane(*axis).normalized()
            }
        }
    }
}

/// How far the direction `t` can turn towards `normal` at once: its squared share square to the
/// normal, `1 - (t . n)^2`. The weight of a least-change correction off the wall.
#[must_use]
pub fn turn_share(t: UnitVec3, normal: UnitVec3) -> f64 {
    let along = t.dot(*normal);
    1.0 - along * along
}

/// The direction `t` turned the least that moves it `amount` along the part of `normal` square to
/// it: away from the normal for a positive amount, towards it for a negative one (a point under
/// the wall turns by a negative amount). `None` where nothing is left to direct.
#[must_use]
pub fn slid_off(t: UnitVec3, normal: UnitVec3, amount: f64) -> Option<UnitVec3> {
    let square: Vec3 = *normal - t * t.dot(*normal);
    (*t - square * amount).normalized()
}
