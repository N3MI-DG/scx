// Written for solidcorex. Apache-2.0.
//! A sphere face whose bounds are a slit and rims, the slit saying which side of the rims the
//! face is (the pin's `complete_sphere_round_slit`, #34295; row PF5714).
//!
//! A slit (a loop out along edges and straight back) that is not the sphere's seam encloses
//! nothing, but it lies on the face. Where no other loop winds round the sphere's axis, the
//! face could be either side of each rim; the slit says which. The sphere is turned (any frame
//! about its centre is the same surface) to put its upper pole at a point of the slit, and the
//! other loops are lifted about that axis:
//!
//! - none winds: both poles are on the slit's side of every rim, so the face is the sphere
//!   less what the rims enclose, and gets the sphere's seam, a meridian from pole to pole clear
//!   of the rims, ending on the slit's vertex at the upper pole;
//! - one winds once: the face is the cap round the upper pole that rim bounds, and gets its
//!   seam from the rim to that pole;
//! - any other mix is left as read, as in the pin.
//!
//! The slit is then left out ([`Assembler::drop_slit`], [`Note::SlitDropped`]), as the pin
//! leaves it out: a slit inside a face is no valid bound (scx-check's `Finding::Slit`), and
//! the edges that remain bound the same face. A slit that is the sphere's seam, pole to pole,
//! is not one of these: the seam pass keeps it as the seam (docs/12
//! `sphere-seam-loop-read-as-slit`).
//!
//! The pin tries points along the slit's edges; here the slit's two turns are tried, so that
//! the upper pole is a vertex of the slit and the seam ends on it: no pole falls inside an
//! edge. The pin also asks every rim to run clockwise; here the lift about the slit's axis
//! decides alone, as the slit lies on the face whatever way the rims run.

use scx_brep::{EdgeId, VertexId};
use scx_num::frame::{Frame, Sense};
use scx_surface::{Sphere, Surface};

use super::slit::slit_path;
use super::{Assembler, Result, Work, poles};
use crate::import::Note;

impl Assembler<'_> {
    /// Seam face `fi` (on `surface`, its loops `nat` about the natural normal, none winding
    /// round the surface's axis) from a slit among its bounds (module docs). Returns whether
    /// the face got its seam; `false` leaves it as read.
    pub(super) fn sphere_round_slit(
        &mut self,
        fi: usize,
        entity: u64,
        surface: &Surface,
        nat: &[Vec<(EdgeId, Sense)>],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let Surface::Sphere(sphere) = surface else {
            return Ok(false);
        };
        if nat.len() < 2 {
            return Ok(false);
        }
        let centre = sphere.frame().origin();
        // The slits whose edges this face alone uses, and the other loops (by index in `nat`).
        let mut turns: Vec<VertexId> = Vec::new();
        let mut slit: Vec<EdgeId> = Vec::new();
        let mut others: Vec<usize> = Vec::new();
        for (li, l) in nat.iter().enumerate() {
            match slit_path(l) {
                Some(path) if l.iter().all(|&(e, _)| self.only_on(fi, e)) => {
                    let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
                        return Ok(false);
                    };
                    let ends = [
                        self.start_of(first),
                        self.start_of((last.0, last.1.reversed())),
                    ];
                    // A slit from pole to pole (its turns antipodal) is the sphere's seam, as
                    // the seam pass reads it: no side to settle (the pin's `mark_seam_outer`).
                    if let [Some(a), Some(b)] = ends.map(|v| v.and_then(|v| self.point_of(v)))
                        && ((a - centre) + (b - centre)).length() <= 2.0 * self.allowance()
                    {
                        return Ok(false);
                    }
                    turns.extend(ends.into_iter().flatten());
                    slit.extend(path.iter().map(|&(e, _)| e));
                }
                _ => others.push(li),
            }
        }
        if turns.is_empty() || others.is_empty() {
            return Ok(false);
        }
        let rims: Vec<Vec<(EdgeId, Sense)>> = others
            .iter()
            .filter_map(|&li| nat.get(li).cloned())
            .collect();
        let frame = sphere.frame();
        for v in turns {
            let Some(at) = self.point_of(v) else { continue };
            // Its upper pole at the turn; any x axis square to it, the file's own where it is
            // farthest from it.
            let Some(up) = (at - centre)
                .normalized()
                .map(scx_num::math::UnitVec3::as_vec)
            else {
                continue;
            };
            let hint = [frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec()]
                .into_iter()
                .min_by(|a, b| a.dot(up).abs().total_cmp(&b.dot(up).abs()));
            let Some(seated) = hint
                .and_then(|x| Frame::new(centre, up, x))
                .and_then(|f| Sphere::new(f, sphere.radius(), sphere.sense()).ok())
                .map(Surface::Sphere)
            else {
                continue;
            };
            let ps = poles(&seated);
            let Some(lifted) = rims
                .iter()
                .map(|l| self.lift(l, &seated, &ps, work))
                .collect::<Option<Vec<_>>>()
            else {
                continue;
            };
            let winding: Vec<usize> = (0..lifted.len())
                .filter(|&i| lifted.get(i).is_some_and(|l| l.turns != [0, 0]))
                .collect();
            let d = seated.domain();
            let pers = [d.u.period(), d.v.period()];
            let mut points = vec![v];
            let seam = match *winding.as_slice() {
                [] => match self.clear_meridian(&seated, &rims, &[]) {
                    Some(u) => self.whole_sphere(&seated, &mut points, u)?,
                    None => None,
                },
                [a] => {
                    let hull = self.hull(&seated, &rims, &[], [a, a]);
                    self.seam_to_pole(&seated, &lifted, a, pers, hull.as_ref(), &mut points, work)?
                }
                _ => None,
            };
            // The seam must end on the slit's turn, taken from `points`.
            let Some(seam) = seam.filter(|_| points.is_empty()) else {
                continue;
            };
            let to_face = |i: Option<usize>| i.and_then(|i| others.get(i).copied());
            let seam = super::Seam {
                a: to_face(seam.a),
                b: to_face(seam.b),
                ..seam
            };
            if let Some(f) = self.faces.get_mut(fi) {
                f.surface = seated;
                f.given.clear();
            }
            self.add_seam(fi, entity, seam)?;
            self.drop_slit(fi, &slit);
            return Ok(true);
        }
        Ok(false)
    }

    /// Make the outer bound of sphere face `fi` its slit that runs along a meridian from pole
    /// to pole, its edges this face's alone (the pin's `mark_seam_outer`): that slit is the
    /// sphere's seam, which bounds the face from outside whichever bound the source marks
    /// outer or writes first. The other loops are then holes in it.
    pub(super) fn seam_slit_outer(&mut self, fi: usize) {
        let Some(f) = self.faces.get(fi) else { return };
        let Surface::Sphere(_) = f.surface else {
            return;
        };
        if f.loops.len() < 2 {
            return;
        }
        let tol = self.allowance();
        let ps: Vec<_> = poles(&f.surface).iter().map(|p| p.point).collect();
        let at_pole = |v: Option<VertexId>| {
            v.and_then(|v| self.point_of(v))
                .and_then(|p| ps.iter().position(|q| (p - *q).length() <= tol))
        };
        let found = f.loops.iter().position(|l| {
            let Some(path) = slit_path(l) else {
                return false;
            };
            let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
                return false;
            };
            let ends = [
                at_pole(self.start_of(first)),
                at_pole(self.start_of((last.0, last.1.reversed()))),
            ];
            l.iter().all(|&(e, _)| self.only_on(fi, e))
                && matches!(ends, [Some(a), Some(b)] if a != b)
        });
        let Some(k) = found.filter(|&k| k > 0) else {
            return;
        };
        if let Some(f) = self.faces.get_mut(fi) {
            let l = f.loops.remove(k);
            f.loops.insert(0, l);
            f.marked = true;
        }
    }

    /// Whether face `fi` alone uses edge `e`.
    fn only_on(&self, fi: usize, e: EdgeId) -> bool {
        self.faces
            .iter()
            .enumerate()
            .filter(|&(gi, _)| gi != fi)
            .all(|(_, g)| g.loops.iter().flatten().all(|&(x, _)| x != e))
    }

    /// Leave the slit edges `slit` out of face `fi` and of the body, with the vertices only
    /// they used (the pin's `drop_inner_slits`): a slit inside a face is no valid bound (the
    /// check's `Finding::Slit`), and it has said which side the face is.
    fn drop_slit(&mut self, fi: usize, slit: &[EdgeId]) {
        for &id in slit {
            let Some(k) = self.edges.iter().position(|e| e.id == id) else {
                continue;
            };
            let ends = self.edges.remove(k).ends;
            self.draft.remove_edge(id);
            for list in self.by_ends.values_mut() {
                list.retain(|&i| i != k);
                for i in list.iter_mut().filter(|i| **i > k) {
                    *i -= 1;
                }
            }
            self.by_ends.retain(|_, l| !l.is_empty());
            self.edge_at.retain(|_, (e, _)| *e != id);
            for f in &mut self.faces {
                for l in &mut f.loops {
                    l.retain(|&(u, _)| u != id);
                }
                f.loops.retain(|l| !l.is_empty());
                f.given.retain(|g| g.0 != id);
            }
            for v in ends {
                let used = self.edges.iter().any(|e| e.ends.contains(&v))
                    || self.faces.iter().any(|f| f.points.contains(&v));
                if !used && self.draft.remove_vertex(v).is_some() {
                    self.vertices.retain(|x| x.1 != v);
                    self.vertex_at.retain(|_, s| s.0 != v);
                    self.local.retain(|s| s.0 != v);
                }
            }
        }
        if let Some(f) = self.faces.get(fi) {
            self.notes.push(Note::SlitDropped {
                face: f.entity,
                edges: slit.len(),
            });
        }
    }
}
