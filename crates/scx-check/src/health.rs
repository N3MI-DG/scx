// Written for solidcorex. Apache-2.0.
//! The health of each NURBS face's surface (row `PT35`): the pin runs
//! `SmBSplineSurface::AssertValid` on the surface of every face it checks (its face test,
//! "Check Face->Surface"); [`run`] runs [`nurbs_health`] on each face whose surface is
//! [`Surface::Nurbs`] and lists each flaw as [`Finding::SurfaceFlaw`].
//!
//! Analytic surfaces are exact by construction and take no test (their domain tests are
//! the B-rep's geometry check, `OutsideDomain` and `FaceWraps`). A procedural surface takes
//! [`procedural_health`]: the generator tests of the pin's revolution and extrusion checks
//! (row `PT44b`), an offset's base tests and self-crossing, a surface in a volume's base
//! surface's tests, and a blend's B-spline tests on its net, as the pin checks its blend
//! surfaces; the rest of those checks are the constructors' refusals.
//!
//! The work charged is each net's size (its control points): the tests are linear in the
//! net, and a refinement and an offset's crossing search are capped by `scx_surface`.
//!
//! **The memo (row `PF4571`).** A surface's health reads the surface and nothing else (no
//! tolerance, resolution, proofs mode or scope), so its answer is kept in the caller's
//! [`Scratch`], keyed by the surface's record bits: a later check that meets the same surface
//! (a face an operation kept, renumbered or copied, in this body or a later one) reads the
//! answer back. This is the pin's incremental check (solidcore `geom/check_memo.rs`, its
//! `face_clean` gate on the face's `surface_assert_valid`) in scx's memo: the pin keeps a
//! clean bit per 128-bit content digest; here the answer itself is kept, flaws and basis, and
//! a hit needs the full bits equal ([`Scratch::memo`]), so a flawed surface hits too and a
//! sampled verdict replays its `Owed::SurfaceHealth`. A hit charges the recorded work, the
//! same count a recompute charges, so a warm check spends and stops as a cold one.
//!
//! Only a test that runs on a net is kept ([`Tested::kept`]): the rest cost less than their
//! key. The bits are the surface's record ([`scx_record::Record::put`]); a procedural surface adds
//! its net and bound, and the net its definition holds where the test reads that one (a
//! blend's, an offset's), so every value the tests read is in the key. A surface with no
//! record (a kind the format does not write, a value not finite) is tested without the memo.

use scx_brep::Brep;
use scx_brep::op::{Memo, Proofs, Scratch, Weigh, bits_key};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_nurbs_surface::NurbsSurface;
use scx_record::{Record, Sink, WriteError, Writer};
use scx_surface::{Definition, Flaw, Health, Procedural, Surface, nurbs_health, procedural_health};

use crate::error::CheckError;
use crate::findings::Finding;

/// A kept verdict.
#[derive(Clone)]
struct Kept(Health);

impl Weigh for Kept {
    fn heap_bytes(&self) -> usize {
        self.0.flaws.len() * size_of::<Flaw>()
    }
}

/// The flaws of the body's NURBS and procedural faces' surfaces, by face id, each surface's
/// verdict read from `scratch` when its bits were tested before, else tested and kept there.
pub(crate) fn run(
    body: &Brep,
    scratch: &mut Scratch,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Finding>, CheckError> {
    let mut out = Vec::new();
    for face in body.faces() {
        let surface = face.surface();
        let (tested, work) = match surface {
            Surface::Nurbs(n) => (Tested::Nurbs(n), n.points().points().len()),
            // the generator's tests are within its surface's net
            Surface::Procedural(p) => (Tested::Procedural(p), p.net().points().points().len()),
            _ => continue,
        };
        let work = work as u64;
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let exhausted = |e: Exhausted| CheckError::Exhausted { limit: e.limit };
        let health = match tested.kept().then(|| bits(surface)).flatten() {
            None => {
                budget.charge(work).map_err(exhausted)?;
                tested.health()
            }
            Some(bits) => {
                let key = bits_key(&bits);
                match scratch.memo_under::<Vec<u8>, Kept>(key, bits, proofs) {
                    Memo::Hit(hit) => hit.charge(|w| budget.charge(w).map_err(exhausted))?.0,
                    Memo::Miss(miss) => {
                        budget.charge(work).map_err(exhausted)?;
                        let health = tested.health();
                        miss.keep(scratch, Kept(health.clone()), work);
                        health
                    }
                }
            }
        };
        out.extend(health.flaws.into_iter().map(|flaw| Finding::SurfaceFlaw {
            face: face.id(),
            flaw,
            basis: health.basis,
        }));
    }
    Ok(out)
}

/// A surface that takes a health test.
#[derive(Clone, Copy)]
enum Tested<'a> {
    Nurbs(&'a NurbsSurface<3>),
    Procedural(&'a Procedural),
}

impl Tested<'_> {
    /// Whether its verdict is kept: a NURBS surface, and a procedural one whose test runs on
    /// a net (a blend's, an offset's with its crossing search, a surface in a volume's). A
    /// revolution's and an extrusion's tests read a few generator points and a sweep's and a
    /// drafted wall's read nothing, each cheaper than writing the record that keys it
    /// (check_edit-000e52442b89: 48 sweeps, 37M instructions of keys for a test of ~0).
    fn kept(self) -> bool {
        match self {
            Self::Nurbs(_) => true,
            Self::Procedural(p) => matches!(
                p.definition(),
                Definition::Blend(_) | Definition::Offset(_) | Definition::InVolume(_)
            ),
        }
    }

    /// The surface's verdict.
    fn health(self) -> Health {
        match self {
            Self::Nurbs(n) => nurbs_health(n),
            Self::Procedural(p) => procedural_health(p),
        }
    }
}

/// The bits a surface's health reads, `None` when they cannot be written: every value of the
/// surface, so the trims' memo keys a face's surface by them too ([`crate::trims`]).
pub(crate) fn bits(surface: &Surface) -> Option<Vec<u8>> {
    let mut w = Writer::new();
    write(&mut w, surface).ok()?;
    Some(w.finish())
}

fn write(w: &mut Writer, surface: &Surface) -> Result<(), WriteError> {
    surface.put(w)?;
    if let Surface::Procedural(p) = surface {
        procedural(w, p)?;
    }
    Ok(())
}

/// A procedural surface's net and bound, and the net its definition's test reads.
fn procedural(w: &mut Writer, p: &Procedural) -> Result<(), WriteError> {
    p.net().put(w)?;
    w.f64(p.bound())?;
    match p.definition() {
        Definition::Blend(b) => b.net().put(w),
        Definition::Offset(o) => o.net().put(w),
        Definition::InVolume(v) => {
            v.net().put(w)?;
            v.base().put(w)
        }
        _ => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Extrusion, Procedural, Surface};

    use super::bits;

    /// A wall raised along `along` on the cubic through `pts` (in z = 0).
    fn wall(pts: [[f64; 2]; 4], along: Vec3) -> Surface {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = pts.iter().map(|q| [q[0], q[1], 0.0]).collect();
        let g = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()));
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let x = Extrusion::new(&g, unit, along, unit).unwrap();
        Surface::Procedural(Arc::new(Procedural::new(x).unwrap()))
    }

    /// A procedural surface's key holds its definition: the same wall built twice has the
    /// same bits, and a moved generator point or another direction has others.
    #[test]
    fn a_procedural_key_follows_its_definition() {
        let pts = [[0.0, 0.0], [1.0, 0.5], [2.0, 0.5], [3.0, 0.0]];
        let up = Vec3::new(0.0, 0.0, 2.0);
        let own = bits(&wall(pts, up)).unwrap();
        assert_eq!(own, bits(&wall(pts, up)).unwrap());
        let mut moved = pts;
        moved[1][1] += 1e-12;
        assert_ne!(own, bits(&wall(moved, up)).unwrap());
        assert_ne!(own, bits(&wall(pts, Vec3::new(0.0, 0.1, 2.0))).unwrap());
    }
}
