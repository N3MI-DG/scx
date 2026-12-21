// Written for solidcorex. Apache-2.0.
//! The analytic surface a NURBS or procedural surface stands for, with the scope it was proved
//! over ([`StandIn`]): what the exact round's class ([`crate::blend::Blend::exact`]) reads in
//! place of a blend support's own surface (the pin's `BlendQuadric::from_surface`,
//! `fillet_exact/class.rs`).
//!
//! A stand-in is only made with its proof, two ways that prove the same claim:
//!
//! - [`StandIn::of`] finds the surface (a blend plan's reading of a face, within the body's
//!   approximation tolerance over the face's uv box);
//! - [`StandIn::proved`] is given one and proves it again (a record's reader: a stored claim is
//!   never taken as written, row `PF6347`).
//!
//! # What is proved
//!
//! The scope is a uv box of the support ([`StandIn::over`]) and an accuracy
//! ([`StandIn::within`]). Per support kind:
//!
//! - **NURBS.** Every point of the surface over the box lies within the accuracy of the
//!   analytic surface ([`crate::certificate::on_analytic`]'s certificate, the one
//!   [`recognize`] accepts its own candidates by), and its normals take the analytic
//!   surface's side over the whole box ([`crate::normals_oppose`]). A surface tangent to the
//!   support at one station, or at every station of a rail, does not pass.
//! - **Offset** of an analytic or NURBS base, not placed by a map and no direction flipped (the
//!   offset keeps its base's uv). An offset of a quadric by `d` is exactly a quadric, so the
//!   claim is the base's: a NURBS base is proved within the accuracy of the analytic surface
//!   `d` back from the claimed one, as above; an analytic base's closed-form offset is the
//!   claimed surface itself. The accuracy is the base's. How far the offset's own points lie
//!   from the claimed surface also depends on `|d|` times the angle between the base's normals
//!   and the quadric's, which neither way bounds, nor does the pin.
//! - **Revolution** of a straight generator ([`recognize_revolution`], row `PF1766`): the cone or
//!   cylinder is a closed form of the definition, so the claimed one has to be it, to the bit.
//!   Its bound is of the whole generator turned the whole way round, whatever the box, so it
//!   holds everywhere on the surface; only the normals' side is proved over the box alone.
//!
//! Any other support (an analytic one, which is its own quadric, or another procedural kind)
//! has no stand-in.

use std::fmt;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_nurbs_surface::ParamAxis;

use crate::error::SurfaceError;
use crate::procedural::{Definition, Offset};
use crate::recognize::{on_quadric, recognize, recognize_revolution};
use crate::surface::Surface;

/// An analytic surface another surface stands for, and the scope the claim was proved over
/// (module docs). Made only with its proof ([`StandIn::of`], [`StandIn::proved`]).
#[derive(Debug, Clone, PartialEq)]
pub struct StandIn {
    surface: Arc<Surface>,
    over: Extent2d,
    within: Accuracy,
}

/// Why a claimed stand-in is not one ([`StandIn::proved`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StandInError {
    /// The claimed surface is no plane, cylinder, cone, sphere or torus.
    NotAnalytic,
    /// The support is of a kind no surface stands in for (module docs).
    NoStandIn,
    /// The scope is not in the support's domain.
    OutsideDomain,
    /// The support is not proved within the accuracy of the claimed surface over the scope.
    NotWithin {
        /// The accuracy asked: the smaller of the claim's own and the one allowed.
        accuracy: Length,
    },
    /// The support's normals are not proved to take the claimed surface's side.
    Side,
    /// The support is used where the scope does not reach
    /// ([`crate::blend::Blend::stand_ins_hold`]).
    OffScope,
    /// The proof stopped on a surface operation's refusal: its cause.
    Surface(Box<SurfaceError>),
}

impl StandInError {
    /// What the caller does next.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::NotAnalytic
            | Self::NoStandIn
            | Self::OutsideDomain
            | Self::NotWithin { .. }
            | Self::Side
            | Self::OffScope => ErrorKind::Refused,
            Self::Surface(e) => e.kind(),
        }
    }
}

impl fmt::Display for StandInError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotAnalytic => f.write_str("the claimed surface is not analytic"),
            Self::NoStandIn => f.write_str("no surface stands in for a support of this kind"),
            Self::OutsideDomain => f.write_str("the claim's scope leaves the support's domain"),
            Self::NotWithin { accuracy } => write!(
                f,
                "the support is not proved within {} of the claimed surface",
                accuracy.mm()
            ),
            Self::Side => {
                f.write_str("the support's normals are not proved on the claimed surface's side")
            }
            Self::OffScope => f.write_str("the support is used outside the claim's scope"),
            Self::Surface(_) => f.write_str("the claim's proof stopped"),
        }
    }
}

impl std::error::Error for StandInError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Surface(e) => Some(&**e),
            _ => None,
        }
    }
}

impl From<SurfaceError> for StandInError {
    fn from(e: SurfaceError) -> Self {
        Self::Surface(Box::new(e))
    }
}

impl StandIn {
    /// The analytic surface `support` stands for over the uv box `over`, proved within
    /// `within` (module docs); `None` where none is proved.
    ///
    /// # Errors
    ///
    /// [`recognize`]'s: an `over` the domain does not hold, a Bernstein form that does not
    /// build, the budget's and the stop's.
    pub fn of(
        support: &Surface,
        over: &Extent2d,
        within: Accuracy,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, SurfaceError> {
        let mut recognised = |s: &Surface| -> Result<Option<Surface>, SurfaceError> {
            Ok(recognize(s, over, within, budget, stop)?
                .filter(|r| r.deviation <= within.length() && is_analytic(&r.surface))
                .map(|r| r.surface))
        };
        let found = match support {
            Surface::Nurbs(_) => recognised(support)?,
            Surface::Procedural(p) => match p.definition() {
                Definition::Revolution(_) => revolved(support, over, within, within),
                Definition::Offset(o) if keeps_uv(o) => match o.base() {
                    b @ Surface::Nurbs(_) => recognised(b)?,
                    Surface::Procedural(_) => None,
                    analytic => Some(analytic.clone()),
                }
                .and_then(|b| offset(&b, o.distance())),
                _ => None,
            },
            _ => None,
        };
        Ok(found.map(|surface| Self {
            surface: Arc::new(surface),
            over: *over,
            within,
        }))
    }

    /// The claim that `support` stands for `claimed` over the uv box `over` within `within`,
    /// proved again (module docs), to no more than `allowed`, the accuracy of the model the
    /// answer is used in: a claim made in a coarser model holds here only where the support is
    /// that close. The stand-in keeps the claim's own scope.
    ///
    /// # Errors
    ///
    /// [`StandInError`]: the claim is not proved, or its proof stopped.
    pub fn proved(
        support: &Surface,
        claimed: Surface,
        over: Extent2d,
        within: Accuracy,
        allowed: Accuracy,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, StandInError> {
        if !is_analytic(&claimed) {
            return Err(StandInError::NotAnalytic);
        }
        let accuracy = if allowed.length() < within.length() {
            allowed
        } else {
            within
        };
        let off = StandInError::NotWithin {
            accuracy: accuracy.length(),
        };
        if !in_domain(support, &over) {
            return Err(StandInError::OutsideDomain);
        }
        match support {
            Surface::Nurbs(_) => on_quadric(support, &claimed, &over, accuracy, budget, stop)?,
            Surface::Procedural(p) => match p.definition() {
                Definition::Revolution(_) => {
                    // found as the plan found it, at the claim's accuracy
                    if revolved(support, &over, within, accuracy).as_ref() != Some(&claimed) {
                        return Err(off);
                    }
                }
                Definition::Offset(o) if keeps_uv(o) => match o.base() {
                    b @ Surface::Nurbs(_) => {
                        let back = Length::from_mm(-o.distance().mm());
                        let under = offset(&claimed, back).ok_or(off)?;
                        on_quadric(b, &under, &over, accuracy, budget, stop)?;
                    }
                    Surface::Procedural(_) => return Err(StandInError::NoStandIn),
                    analytic => {
                        if offset(analytic, o.distance()).as_ref() != Some(&claimed) {
                            return Err(off);
                        }
                    }
                },
                _ => return Err(StandInError::NoStandIn),
            },
            _ => return Err(StandInError::NoStandIn),
        }
        Ok(Self {
            surface: Arc::new(claimed),
            over,
            within,
        })
    }

    /// The same claim of `support` over its scope joined with the boxes `more`, proved
    /// ([`StandIn::proved`]) within the same accuracy. A box past the end of a bounded
    /// direction is read to that end; in a closed direction it is taken on the turn nearest
    /// the scope.
    ///
    /// # Errors
    ///
    /// [`StandInError`]: the claim is not proved over the joined box, or its proof stopped.
    pub(crate) fn over_too(
        &self,
        support: &Surface,
        more: &[Extent2d],
    ) -> Result<Self, StandInError> {
        let d = support.domain();
        let join = |d: ParamDomain, [a, b]: [f64; 2], [lo, hi]: [f64; 2]| {
            let turns = d
                .period()
                .map_or(0.0, |q| (((a + b) - (lo + hi)) / (2.0 * q)).round() * q);
            let (a, b) = (a.min(lo + turns), b.max(hi + turns));
            match d {
                ParamDomain::Bounded(e) => [a.max(e.min()), b.min(e.max())],
                _ => [a, b],
            }
        };
        let mut u = [self.over.min().x, self.over.max().x];
        let mut v = [self.over.min().y, self.over.max().y];
        for m in more {
            u = join(d.u, u, [m.min().x, m.max().x]);
            v = join(d.v, v, [m.min().y, m.max().y]);
        }
        let over =
            Extent2d::from_bounds(u[0], v[0], u[1], v[1]).ok_or(StandInError::OutsideDomain)?;
        // no budget: the proof is bounded by its own pieces, as a reader's is
        Self::proved(
            support,
            self.surface().clone(),
            over,
            self.within,
            self.within,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    /// The same claim on the support unrolled across its own seam along `axis`: a copy of it,
    /// `[lo, hi]` along `axis`, laid either side of itself, each its exact image a period on. A
    /// scope that holds the whole of `[lo, hi]` holds the copies too; any other stays as it is.
    #[must_use]
    pub fn unrolled(&self, axis: ParamAxis, [lo, hi]: [f64; 2]) -> Self {
        let (a, b) = (self.over.min(), self.over.max());
        let own = match axis {
            ParamAxis::U => [a.x, b.x],
            ParamAxis::V => [a.y, b.y],
        };
        let [first, last] = own;
        if !(first <= lo && hi <= last) {
            return self.clone();
        }
        let l = hi - lo;
        let over = match axis {
            ParamAxis::U => Extent2d::from_bounds(lo - l, a.y, hi + l, b.y),
            ParamAxis::V => Extent2d::from_bounds(a.x, lo - l, b.x, hi + l),
        };
        Self {
            over: over.unwrap_or(self.over),
            ..self.clone()
        }
    }

    /// The analytic surface.
    #[must_use]
    pub fn surface(&self) -> &Surface {
        &self.surface
    }

    /// The uv box of the support the claim was proved over.
    #[must_use]
    pub const fn over(&self) -> Extent2d {
        self.over
    }

    /// The accuracy the claim was proved within.
    #[must_use]
    pub const fn within(&self) -> Accuracy {
        self.within
    }
}

const fn is_analytic(s: &Surface) -> bool {
    !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_))
}

/// Whether the offset `o` keeps its base's uv: not placed by a map, no direction flipped.
fn keeps_uv(o: &Offset) -> bool {
    *o.place() == Affine::IDENTITY && o.flip() == [false, false]
}

/// Whether `over` lies in the bounded directions of `s`'s domain.
fn in_domain(s: &Surface, over: &Extent2d) -> bool {
    let d = s.domain();
    let holds = |d: ParamDomain, lo: f64, hi: f64| match d {
        ParamDomain::Bounded(e) => e.min() <= lo && hi <= e.max(),
        _ => true,
    };
    let (a, b) = (over.min(), over.max());
    holds(d.u, a.x, b.x) && holds(d.v, a.y, b.y)
}

/// The cone or cylinder the procedural revolution `s` stands for over `over`, read from its
/// definition at `within` where its generator is a straight line ([`recognize_revolution`], row
/// `PF1766`): its axis is the revolution's own, so a round beside it is coaxial with it as
/// with the analytic cone. The pin reads the revolution's B-spline image with its cone
/// recogniser (`quadric_of_surface`'s `bspline_part`, `Cone::is_nurb_surface_cone_on`); the
/// definition gives the same cone with no fit. `None` for any other generator or where the
/// bound is beyond `accuracy`.
fn revolved(s: &Surface, over: &Extent2d, within: Accuracy, accuracy: Accuracy) -> Option<Surface> {
    recognize_revolution(s, over, within)
        .filter(|r| r.deviation <= accuracy.length())
        .map(|r| r.surface)
        .filter(|k| matches!(k, Surface::Cylinder(_) | Surface::Cone(_)))
}

/// The analytic offset of the analytic `s` by `d`, in closed form; `None` where it is no
/// surface of the kind (collapsed, past its apex, a spindle torus).
fn offset(s: &Surface, d: Length) -> Option<Surface> {
    Some(match s {
        Surface::Plane(k) => Surface::Plane(k.offset(d).ok()?.0),
        Surface::Cylinder(k) => Surface::Cylinder(k.offset(d).ok()?.0),
        Surface::Cone(k) => Surface::Cone(k.offset(d).ok()?.0),
        Surface::Sphere(k) => Surface::Sphere(k.offset(d).ok()?.0),
        Surface::Torus(k) => Surface::Torus(k.offset(d).ok()?.0),
        _ => return None,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    /// The plane `z = 0` over `[0, 10] x [0, 5]` whose last 1 of `x` rises to `h` along a
    /// parabola.
    fn lifted(h: f64) -> Surface {
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 9.0, 10.0, 10.0, 10.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 5.0, 5.0]).unwrap();
        let pts = [(0.0, 0.0), (4.5, 0.0), (9.5, 0.0), (10.0, h)]
            .iter()
            .flat_map(|&(x, z)| [[x, 0.0, z], [x, 5.0, z]])
            .collect();
        let n = NurbsSurface::new(u, v, Net::new(4, 2, pts).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// Row `PF6347`: a claim proved over a face's box is proved again over it joined with a
    /// rail's that runs on past it, to the surface's own end; where the surface leaves the
    /// plane past the face the wider claim is refused, not taken.
    #[test]
    fn a_claim_is_widened_only_where_it_is_proved() {
        let acc = Accuracy::new(Length::from_mm(5e-6)).unwrap();
        let face = Extent2d::from_bounds(0.0, 1.0, 8.0, 4.0).unwrap();
        let rail = Extent2d::from_bounds(2.0, 2.0, 10.0 + 1e-9, 2.5).unwrap();
        let of = |s: &Surface| {
            StandIn::of(s, &face, acc, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .unwrap()
        };
        let near = lifted(1e-6);
        let wider = of(&near).over_too(&near, &[rail]).unwrap();
        assert_eq!(
            wider.over(),
            Extent2d::from_bounds(0.0, 1.0, 10.0, 4.0).unwrap()
        );
        let far = lifted(1e-3);
        assert!(matches!(
            of(&far).over_too(&far, &[rail]),
            Err(StandInError::NotWithin { .. })
        ));
    }
}
