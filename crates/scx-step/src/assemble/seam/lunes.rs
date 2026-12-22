// Written for solidcorex. Apache-2.0.
//! Which side of its loop a face between both poles of its surface is on (row PF6038; the
//! pin's `Assembly::settle_lunes` and `lune_confirmed`, #34147).
//!
//! A lune runs up one meridian and down another. STEP has no edge at a pole, so the loop's way
//! round alone says which of the two lunes between its meridians the face is: a narrow one
//! whose bound, or whose `same_sense`, is written the wrong way round reads as the rest of the
//! turn, a good face by itself that no check of its own can fault. The faces beside it tell
//! them apart.
//!
//! **What a flat says.** A flat through the axis that lies between a meridian and the axis has
//! the solid on the side its normal points away from, and the lune leaves the meridian on that
//! side. Where the lune as read does, it stays. Where it does not, and it runs the shared edge
//! the same way as the flat, its own bound is wrong and it is the other lune. Where it does not
//! and yet the two run the edge against each other, as faces of one shell do, two readings are
//! left, each one mistake: a lune whose `same_sense` is wrong is, entity for entity, the other
//! lune's solid with every face written inside out. No face tells those apart, and the
//! narrower lune is taken, as the pin takes it.
//!
//! Each side of the lune is proved to lie in one half-plane through the axis, by its control
//! points. A loop that wanders between the poles bounds no lune this can read, and stays.
//!
//! The pin reads every lune it cannot confirm the narrow way. Here one that nothing beside it
//! speaks about stays as its loop says, and a wide one whose bound alone is wrong is read wide.

use core::f64::consts::{PI, TAU};
use std::collections::BTreeMap;

use scx_brep::EdgeId;
use scx_num::domain::Clamp;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::poles;
use crate::ShellRole;
use crate::assemble::Assembler;
use crate::import::Note;

/// Two widths this close to half a turn (radians) are half a turn: neither lune is narrower.
/// Rounding of the angles, not a shape.
const HALF_TURN: f64 = 1e-9;

/// What a face beside a lune says of it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Says {
    /// The lune is the one its loop bounds as read.
    AsRead,
    /// It is the other one.
    Other,
    /// Its loop or its sense is wrong, or the whole shell is inside out: the narrower one.
    Narrower,
}

/// One side of a lune: its edges from pole to pole, in the loop's senses about the face's
/// normal.
struct Leg {
    uses: Vec<(EdgeId, Sense)>,
    /// Whether the loop runs it from the low pole to the high one.
    up: bool,
    /// The unit direction from the axis to it: the whole leg lies in the half-plane through the
    /// axis that way, within the build's allowance.
    out: Vec3,
    /// Points it lies in the convex hull of: the control points of its edges.
    hull: Vec<Point3>,
}

/// A face's loop past both poles of its surface.
struct Lune {
    low: Point3,
    /// The unit axis, from the low pole (the lower `v`) to the high one.
    axis: Vec3,
    /// How far apart the poles are.
    length: f64,
    legs: [Leg; 2],
    /// Whether the face as read leaves the leg that runs up the way angles about `axis` grow.
    up_grows: bool,
}

impl Lune {
    /// The direction the face as read leaves `leg` in, square to the axis.
    fn leaves(&self, leg: &Leg) -> Vec3 {
        let grows = self.axis.cross(leg.out);
        if leg.up == self.up_grows {
            grows
        } else {
            -grows
        }
    }

    /// The angle the face as read turns through, in `[0, 2 pi)`.
    fn width(&self) -> f64 {
        let [a, b] = &self.legs;
        let turn = fmath::atan2(b.out.dot(self.leaves(a)), b.out.dot(a.out));
        if turn < 0.0 { turn + TAU } else { turn }
    }
}

/// The unit direction from the axis (through `low` along `axis`) of the half-plane that holds
/// everything `hull` spans, within `reach`; `None` where none is proved to, or where nothing
/// stands well clear of the axis. A half-plane is convex, so what holds of the control points
/// holds of the curves.
fn half_plane(hull: &[Point3], low: Point3, axis: Vec3, reach: f64) -> Option<Vec3> {
    let from_axis = |p: &Point3| {
        let d = *p - low;
        d - axis * d.dot(axis)
    };
    let far = hull.iter().map(from_axis).fold(Vec3::default(), |a, b| {
        if b.length() > a.length() { b } else { a }
    });
    // a point only just off the axis gives no direction: at four times the allowance a plane
    // that holds it within the allowance is turned by less than 15 degrees
    if far.length().is_nan() || far.length() <= 4.0 * reach {
        return None;
    }
    let out = far / far.length();
    let across = axis.cross(out);
    hull.iter()
        .map(from_axis)
        .all(|q| q.dot(across).abs() <= reach && q.dot(out) >= -reach)
        .then_some(out)
}

impl Assembler<'_> {
    /// Turns each face between both poles of its surface that the faces beside it say is the
    /// other lune of its loop (module docs): its normal is taken from its loop, as a turned
    /// face's is ([`Note::TurnedFace`]), and the shell's parity then faces it. Before the seams
    /// and the gaps, which read the face's side.
    ///
    /// perf: the poles of every face are read once more; the rest is spent on a lune only.
    pub(in crate::assemble) fn settle_lunes(&mut self) {
        let mut users: Option<BTreeMap<EdgeId, Vec<(usize, Sense)>>> = None;
        let mut turn = Vec::new();
        for fi in 0..self.faces.len() {
            let Some(lune) = self.lune(fi) else { continue };
            let users = users.get_or_insert_with(|| self.edge_users());
            if self.is_other(fi, &lune, users) {
                turn.push(fi);
            }
        }
        for fi in turn {
            if let Some(f) = self.faces.get_mut(fi) {
                f.natural = !f.natural;
                self.notes.push(Note::TurnedFace { face: f.entity });
            }
        }
    }

    /// Each edge's uses, by face.
    fn edge_users(&self) -> BTreeMap<EdgeId, Vec<(usize, Sense)>> {
        let mut users: BTreeMap<EdgeId, Vec<(usize, Sense)>> = BTreeMap::new();
        for (fi, f) in self.faces.iter().enumerate() {
            for &(e, s) in f.loops.iter().flatten() {
                users.entry(e).or_default().push((fi, s));
            }
        }
        users
    }

    /// The loop of face `fi` that passes both poles of its surface once each, runs no edge
    /// twice (one that does has a seam) and is proved to run each way in one half-plane through
    /// the axis ([`half_plane`]); `None` where it has none.
    fn lune(&self, fi: usize) -> Option<Lune> {
        let f = self.faces.get(fi)?;
        let [low, high] = poles(&f.surface)[..] else {
            return None;
        };
        let (low, high) = if low.v < high.v {
            (low, high)
        } else {
            (high, low)
        };
        let reach = self.allowance();
        let length = (high.point - low.point).length();
        if length.is_nan() || length <= 2.0 * reach {
            return None;
        }
        let axis = (high.point - low.point) / length;
        // whether angles about the axis grow with `u`, read on the middle parallel
        let d = f.surface.domain();
        let (u, v) = (d.u.working(Clamp::Sample).min(), 0.5 * (low.v + high.v));
        let at = |u: f64| {
            let q = f.surface.point(scx_num::vector2d::Point2::new(u, v)) - low.point;
            q - axis * q.dot(axis)
        };
        let grows = axis.dot(at(u).cross(at(u + 0.125 * d.u.period()?)));
        if grows.is_nan() || grows == 0.0 {
            return None;
        }
        let on = |use_: (EdgeId, Sense), p: Point3| {
            self.start_of(use_)
                .and_then(|x| self.point_of(x))
                .is_some_and(|x| (x - p).length() <= reach)
        };
        f.loops.iter().find_map(|l| {
            let starts = |p: Point3| -> Option<usize> {
                let mut at = (0..l.len()).filter(|&i| l.get(i).is_some_and(|&x| on(x, p)));
                let first = at.next()?;
                at.next().is_none().then_some(first)
            };
            let (i, j) = (starts(low.point)?, starts(high.point)?);
            let twice = l
                .iter()
                .enumerate()
                .any(|(k, &(e, _))| l.iter().skip(k + 1).any(|&(g, _)| g == e));
            if twice || i == j {
                return None;
            }
            let round: Vec<_> = l.iter().cycle().skip(i).take(l.len()).copied().collect();
            let (up, down) = round.split_at((j + l.len() - i) % l.len());
            let leg = |uses: &[(EdgeId, Sense)], up| {
                let hull = self.leg_hull(uses)?;
                Some(Leg {
                    uses: uses.to_vec(),
                    up,
                    out: half_plane(&hull, low.point, axis, reach)?,
                    hull,
                })
            };
            Some(Lune {
                low: low.point,
                axis,
                length,
                legs: [leg(up, true)?, leg(down, false)?],
                // About the natural normal a face lies to the left of its loop: beside a leg
                // that runs with `v`, on the side `u` falls.
                up_grows: (grows > 0.0) != f.natural,
            })
        })
    }

    /// Points whose convex hull holds every edge of `uses` over its interval: the control
    /// points of its NURBS form there. `None` for one with no such form, or a weight that is
    /// not positive.
    fn leg_hull(&self, uses: &[(EdgeId, Sense)]) -> Option<Vec<Point3>> {
        let mut hull = Vec::new();
        for &(e, _) in uses {
            let edge = self.edge_in(e)?;
            let n = edge.curve.nurbs_over(edge.interval).ok()?;
            if !n.weights().unwrap_or_default().iter().all(|&w| w > 0.0) {
                return None;
            }
            hull.extend(n.points().iter().map(|&p| Point3::from_array(p)));
        }
        Some(hull)
    }

    /// Whether face `fi` is the other lune of its loop: one face beside it that says it is as
    /// read keeps it so; else one that says it is the other turns it; else, where a face says
    /// one of the two is wrong, the narrower is taken. With nothing said it stays.
    fn is_other(
        &self,
        fi: usize,
        lune: &Lune,
        users: &BTreeMap<EdgeId, Vec<(usize, Sense)>>,
    ) -> bool {
        // one flat can lie beside both legs, along many edges: its loops are read once
        let mut settled: BTreeMap<usize, Option<bool>> = BTreeMap::new();
        let mut said = Vec::new();
        for leg in &lune.legs {
            for &(e, s) in &leg.uses {
                for &(gi, gs) in users.get(&e).into_iter().flatten() {
                    if gi == fi {
                        continue;
                    }
                    said.extend(self.says(fi, lune, leg, s, (gi, gs), &mut settled));
                }
            }
        }
        if said.contains(&Says::AsRead) {
            false
        } else if said.contains(&Says::Other) {
            true
        } else {
            said.contains(&Says::Narrower) && lune.width() > PI + HALF_TURN
        }
    }

    /// What face `gi`, which runs an edge of `leg` in the sense `gs` where the lune, face
    /// `fi`, runs it in `s`, says of the lune; `None` for a face whose way round is not certain
    /// (on another surface, or a plane whose loops are not read).
    fn says(
        &self,
        fi: usize,
        lune: &Lune,
        leg: &Leg,
        s: Sense,
        (gi, gs): (usize, Sense),
        settled: &mut BTreeMap<usize, Option<bool>>,
    ) -> Option<Says> {
        let (f, g) = (self.faces.get(fi)?, self.faces.get(gi)?);
        if f.shell != g.shell {
            return None;
        }
        // two faces of a closed shell run an edge they share against each other
        let against = s != gs;
        let kept = |yes: bool| Some(if yes { Says::AsRead } else { Says::Narrower });
        let Surface::Plane(plane) = &g.surface else {
            // another part of the lune's surface
            return (g.surface == f.surface)
                .then(|| kept(against && g.natural == f.natural))
                .flatten();
        };
        let right = (*settled.entry(gi).or_insert_with(|| self.plane_way(gi)))?;
        let n = *plane.frame().z();
        let normal = if g.natural { n } else { -n };
        let reach = self.allowance();
        let through = (normal.dot(lune.axis) * lune.length).abs() <= reach
            && leg
                .hull
                .iter()
                .all(|&p| (p - lune.low).dot(normal).abs() <= reach);
        if !through {
            return if against { None } else { kept(false) };
        }
        // the flat lies to the left of its loop about its normal, where its loop is right
        let runs = if leg.up == against {
            -lune.axis
        } else {
            lune.axis
        };
        let inner = (normal.cross(runs).dot(leg.out) < 0.0) == right;
        let shell = self.shells.get(f.shell)?;
        if !inner || matches!(shell.role, ShellRole::Void | ShellRole::Sheet) {
            // On the lune's far side a flat allows either (a boss or a notch against a wall),
            // and a void's shell or a sheet's may face either way: only the shared edge speaks.
            return kept(against && right);
        }
        let outward = if shell.reversed { -normal } else { normal };
        Some(if lune.leaves(leg).dot(outward) < 0.0 {
            Says::AsRead
        } else if against {
            Says::Narrower
        } else {
            Says::Other
        })
    }
}
