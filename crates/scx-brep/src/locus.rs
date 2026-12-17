// Written for solidcorex. Apache-2.0.
//! Where a refusal is, as data (row `PF5415`).
//!
//! An error's `Display` text is worded for a person; an app that marks the failure on the model
//! (SolidCraft's failure marker) takes the place only from the error's structure, never from its
//! text. Every error that names a point, vertex, edge or face implements [`Located`], and
//! `cargo xtask lint` (`located`) fails when one that carries such a field does not.
//!
//! An entity's id is in the body the variant's doc names (usually the body the operation was
//! asked on); a point is in model space.

use scx_num::vector3d::Point3;

use crate::Operand;
use crate::id::{EdgeId, Entity, FaceId, RegionId, ShellId, VertexId};

/// One place an error names.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Locus {
    /// A point in model space.
    Point(Point3),
    /// A vertex, edge, face, shell or region, by id.
    Entity(Entity),
}

/// An error (or a part of one) that names where it is.
pub trait Located {
    /// Every place this names, in field order with a cause's places after its own; empty when
    /// it names none.
    fn loci(&self) -> Vec<Locus>;
}

impl Located for Point3 {
    fn loci(&self) -> Vec<Locus> {
        vec![Locus::Point(*self)]
    }
}

impl Located for Entity {
    fn loci(&self) -> Vec<Locus> {
        vec![Locus::Entity(*self)]
    }
}

/// An operand says which body an entity is in, not where: it names no place, so a pair of an
/// operand and an entity names the entity.
impl Located for Operand {
    fn loci(&self) -> Vec<Locus> {
        Vec::new()
    }
}

macro_rules! located_id {
    ($($id:ty),*) => {$(
        impl Located for $id {
            fn loci(&self) -> Vec<Locus> {
                vec![Locus::Entity((*self).into())]
            }
        }
    )*};
}

located_id!(VertexId, EdgeId, FaceId, ShellId, RegionId);

impl<T: Located + ?Sized> Located for &T {
    fn loci(&self) -> Vec<Locus> {
        (**self).loci()
    }
}

impl<T: Located + ?Sized> Located for Box<T> {
    fn loci(&self) -> Vec<Locus> {
        (**self).loci()
    }
}

impl<T: Located> Located for Option<T> {
    fn loci(&self) -> Vec<Locus> {
        self.as_ref().map_or_else(Vec::new, Located::loci)
    }
}

impl<T: Located> Located for [T] {
    fn loci(&self) -> Vec<Locus> {
        self.iter().flat_map(Located::loci).collect()
    }
}

impl<T: Located, const N: usize> Located for [T; N] {
    fn loci(&self) -> Vec<Locus> {
        self.as_slice().loci()
    }
}

impl<T: Located> Located for Vec<T> {
    fn loci(&self) -> Vec<Locus> {
        self.as_slice().loci()
    }
}

impl<A: Located, B: Located> Located for (A, B) {
    fn loci(&self) -> Vec<Locus> {
        [self.0.loci(), self.1.loci()].concat()
    }
}

impl<A: Located, B: Located, C: Located> Located for (A, B, C) {
    fn loci(&self) -> Vec<Locus> {
        [self.0.loci(), self.1.loci(), self.2.loci()].concat()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nested_places_come_in_field_order() {
        let at = Point3::new(1.0, 2.0, 3.0);
        let edges = (EdgeId::from_raw(4), Some(FaceId::from_raw(5)));
        let mut got = edges.loci();
        got.extend(Some(Box::new(at)).loci());
        assert_eq!(
            got,
            vec![
                Locus::Entity(Entity::Edge(EdgeId::from_raw(4))),
                Locus::Entity(Entity::Face(FaceId::from_raw(5))),
                Locus::Point(at),
            ]
        );
        assert!(None::<EdgeId>.loci().is_empty());
    }
}
