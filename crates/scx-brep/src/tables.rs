// Written for solidcorex. Apache-2.0.
//! The tables a body is made of, shared by a [`Brep`](crate::Brep) and its
//! [`Draft`](crate::Draft)s: cloning bumps six reference counts (01 §2.3)
//! and copies the short lists of features left out ([`crate::Brep::removed`]) and of sampled
//! decisions and retries taken ([`crate::Brep::noted`]).

use std::sync::Arc;

use scx_num::cert::Basis;

use crate::id::{EdgeId, FaceId, RegionId, ShellId, VertexId};
use crate::op::Removed;
use crate::record::{EdgeAdj, EdgeGeom, FaceRecord, RegionRecord, ShellRecord, VertexRecord};
use crate::table::Table;

/// Every table of one body.
///
/// Faces are one `Arc` each, so that a write copies one face, not every face (research 51).
/// An edge's two parts are two tables in step, slot for slot, so that a write to the radial
/// order copies no geometry (01 §3.2).
#[derive(Debug, Clone)]
pub(crate) struct Tables {
    pub(crate) regions: Table<RegionId, RegionRecord>,
    pub(crate) shells: Table<ShellId, ShellRecord>,
    pub(crate) faces: Table<FaceId, Arc<FaceRecord>>,
    pub(crate) edges: Table<EdgeId, EdgeGeom>,
    pub(crate) adjacency: Table<EdgeId, EdgeAdj>,
    pub(crate) vertices: Table<VertexId, VertexRecord>,
    /// The features thinner than the resolution the operations that made the body left out
    /// ([`crate::Brep::removed`]), in the order they were left out.
    pub(crate) removed: Vec<Removed>,
    /// The sampled decisions and retries the operations that made the body took
    /// ([`crate::Brep::noted`]): each [`Basis::Sampled`] or [`Basis::Decided`] once, in the order
    /// first noted. Boxed, and absent while empty, so a body that notes nothing (most bodies)
    /// pays one word for it.
    pub(crate) noted: Option<Box<Noted>>,
}

/// The list [`Tables::noted`] holds.
#[derive(Debug, Clone, Default)]
pub(crate) struct Noted(Vec<Basis>);

impl Tables {
    /// The tables of an empty body: the outside region alone.
    pub(crate) fn empty() -> Self {
        Self {
            regions: Table::with_first(RegionRecord::new(false)),
            shells: Table::default(),
            faces: Table::default(),
            edges: Table::default(),
            adjacency: Table::default(),
            vertices: Table::default(),
            removed: Vec::new(),
            noted: None,
        }
    }

    /// Adds `note` to [`Tables::noted`] where it is a [`Basis::Sampled`] or [`Basis::Decided`]
    /// the list does not hold yet; any other basis is no body-level note.
    pub(crate) fn note(&mut self, note: Basis) {
        if matches!(note, Basis::Sampled { .. } | Basis::Decided { .. })
            && !self.noted().contains(&note)
        {
            self.noted.get_or_insert_default().0.push(note);
        }
    }

    /// [`Tables::noted`] as a list, empty where nothing was noted.
    pub(crate) fn noted(&self) -> &[Basis] {
        self.noted.as_deref().map_or(&[], |n| n.0.as_slice())
    }
}
