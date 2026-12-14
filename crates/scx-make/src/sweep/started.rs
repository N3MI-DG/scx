// Written for solidcorex. Apache-2.0.
//! A closed path started inside one of its pieces (PF4039). Where a closed path is given
//! starting part way along a line or an arc, its last and first pieces are the two halves of
//! that one piece. A cornered sweep (module `cornered`) plans its runs, leads and cuts from
//! the pieces as given, so such a path was planned as a different path from the same path
//! started at a corner: round the sector past 295 degrees, started in the middle of its arc,
//! it came out 33 to 45 short with no warning, and started at a third of it, refused
//! `CornerWallLost`, where every start at a corner builds the swept set.
//!
//! The swept set does not depend on where a closed path starts. So before the cornered route
//! plans anything, such a path is restated from its first corner, the two halves joined into
//! the piece they are ([`restarted`]), the profile carried to that corner by the path's own
//! frame, and the faces of that sweep named back by the pieces and corners as given
//! ([`Restart::named`]): both halves name the joined piece's wall, as the lines of a straight
//! run name its one wall.

use core::cmp::Ordering;

use scx_brep::op::{Warning, WarningKind};
use scx_num::frame::Frame;
use scx_num::units::Resolution;

use super::walls::SweepFaces;
use crate::error::{Defect, MakeError};
use crate::frames::{G1_TANGENTS, Path, Piece, Stop, frames};

/// A closed path restated from its first corner ([`restarted`]).
pub(super) struct Restart {
    /// The path from its first corner, the two halves of the piece it was started in joined.
    pub path: Path,
    /// The profile's plane carried to that corner.
    pub plane: Frame,
    /// The given path's piece count.
    given: usize,
    /// The given index of the piece the restated path starts with.
    first: usize,
    /// The given path's corner count.
    corners: usize,
}

/// Whether pieces `a` and `b`, `b` going on from `a`, are the two halves of one piece: two
/// lines, or two arcs of one circle turning the same way, `b`'s start tangent `a`'s end
/// tangent within the frames' G1 rule. The joined piece; `None` otherwise.
fn joined(a: &Piece, b: &Piece, zone: f64) -> Option<Piece> {
    let (_, ta) = a.tangents()?;
    let (tb, _) = b.tangents()?;
    if (ta.as_vec() - tb.as_vec()).length() > G1_TANGENTS {
        return None;
    }
    match (*a, *b) {
        (Piece::Line { from, .. }, Piece::Line { to, .. }) => Some(Piece::Line { from, to }),
        (
            Piece::Arc {
                centre: ca,
                axis: xa,
                start,
                angle: aa,
            },
            Piece::Arc {
                centre: cb,
                axis: xb,
                angle: ab,
                ..
            },
        ) if (ca - cb).length() <= zone
            && (xa.as_vec() - xb.as_vec()).length() <= G1_TANGENTS
            && aa + ab < std::f64::consts::TAU =>
        {
            Some(Piece::Arc {
                centre: ca,
                axis: xa,
                start,
                angle: aa + ab,
            })
        }
        _ => None,
    }
}

/// `path`, closed, with a corner, and started inside one of its pieces (its last and first
/// pieces the two halves of one, [`joined`]), with the profile in `plane` at its start:
/// restated from the first corner along it, with that piece joined and `plane` carried there
/// by the path's frame (as the sweep carries the profile). `None` for any other path.
///
/// # Errors
///
/// A [`Defect`] where the corner's station or frame does not place, or the restated path
/// does not build.
pub(super) fn restarted(
    path: &Path,
    plane: &Frame,
    res: Resolution,
) -> Result<Option<Restart>, MakeError> {
    let joints: Vec<(Piece, f64, bool)> = path
        .joints()
        .map(|(p, f, c)| (*p, f, c.is_some()))
        .collect();
    let n = joints.len();
    let corners = joints.iter().filter(|j| j.2).count();
    if n < 3 || corners == 0 || !path.is_closed(res) {
        return Ok(None);
    }
    let (Some(&(last, ..)), Some(&(head, ..))) = (joints.last(), joints.first()) else {
        return Ok(None);
    };
    let Some(whole) = joined(&last, &head, res.zone().mm()) else {
        return Ok(None);
    };
    // the first corner: the start of a piece other than the first
    let Some(first) = joints.iter().position(|j| j.2) else {
        return Ok(None);
    };
    let fraction = joints.get(first).map_or(0.0, |j| j.1);
    let mut pieces: Vec<Piece> = Vec::with_capacity(n - 1);
    pieces.extend(joints.iter().skip(first).take(n - 1 - first).map(|j| j.0));
    pieces.push(whole);
    pieces.extend(joints.iter().skip(1).take(first - 1).map(|j| j.0));
    let restated = path
        .alike(&pieces, res)
        .map_err(|e| MakeError::Defect(Defect::Station(e)))?;
    let st =
        frames(path, &[Stop::At(fraction)]).map_err(|e| MakeError::Defect(Defect::Station(e)))?;
    let st = st.first().ok_or(MakeError::Defect(Defect::Interval))?;
    let carried = Frame::new(
        st.at,
        st.turn.apply(plane.z().as_vec()),
        st.turn.apply(plane.x().as_vec()),
    )
    .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    Ok(Some(Restart {
        path: restated,
        plane: carried,
        given: n,
        first,
        corners,
    }))
}

impl Restart {
    /// The given index of the restated path's piece `q`: the joined piece is the given
    /// path's last (its first is the other half).
    fn piece(&self, q: usize) -> usize {
        let tail = self.given - 1 - self.first;
        match q.cmp(&tail) {
            Ordering::Less => self.first + q,
            Ordering::Equal => self.given - 1,
            Ordering::Greater => q - tail,
        }
    }

    /// The restated path's index of given piece `i`.
    fn of(&self, i: usize) -> usize {
        let tail = self.given - 1 - self.first;
        if i == 0 || i == self.given - 1 {
            tail
        } else if i >= self.first {
            i - self.first
        } else {
            tail + i
        }
    }

    /// The given path's number of the restated path's corner `k`: the restated path's
    /// closing corner is the given first, so every other is one on.
    fn corner(&self, k: usize) -> usize {
        (k + 1) % self.corners.max(1)
    }

    /// `faces`, made along the restated path, named by the given path's pieces and corners:
    /// both halves of the joined piece name its walls.
    pub(super) fn named(&self, mut faces: SweepFaces) -> SweepFaces {
        if faces.walls.len() == self.given - 1 {
            let walls = std::mem::take(&mut faces.walls);
            faces.walls = (0..self.given)
                .filter_map(|i| walls.get(self.of(i)).cloned())
                .collect();
        }
        for c in &mut faces.corners {
            c.piece = self.piece(c.piece);
        }
        faces.warnings = faces
            .warnings
            .into_iter()
            .map(|w| match w.kind {
                WarningKind::CornerNotMitred { corner } => Warning {
                    kind: WarningKind::CornerNotMitred {
                        corner: self.corner(corner),
                    },
                    ..w
                },
                _ => w,
            })
            .collect();
        faces
    }
}
