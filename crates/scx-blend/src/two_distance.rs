// Written for solidcorex. Apache-2.0.
//! The two-distance fillet (row `PF1391`, the pin's `solidcore-ops` `fillet_two_distances`):
//! each edge rounded by the conic tangent to both its faces between two setbacks, the first
//! along the face that faces up most.
//!
//! **The section.** At a station the conic runs from foot to foot, tangent to each face there,
//! its apex where the faces' tangents meet. Its middle weight is the ball's arc's,
//! `w = sqrt((1 + n_1 . n_2) / 2)` by the unit normals at the feet: the pin's `tangent_conic`
//! (`fillet_solver/p2.rs`) takes the circle of equal setbacks and scales each setback along
//! its ray, an affine map, which keeps the rational weights. So at a square edge it is a
//! quarter ellipse whose semi-axes are the setbacks, and with equal setbacks it is the ball's
//! arc itself. As a [`Section::Conic`] that is `rho = w / (1 + w)`, the setbacks' offsets the
//! chamfer's ([`crate::Size::at_wedge`]).
//!
//! **Where it is built.** Where one section holds all along the edge (the pin's
//! `fillet_exact.rs`; it refuses the rest, "the selected edge does not admit an exact conic
//! blend"): two planes (a line spine), or two faces about the axis of the circle they meet in:
//! a plane with a cylinder or a cone, both straight in the section, or a sphere, which bends in
//! it, with a plane, a cylinder, a cone or another sphere (row `PF6515`, the pin's #33476: a
//! bored ball's rim). The rest is [`SizeError::ConicNotStraight`]. There the wedge, and so the
//! weight, is the same all along the edge, read once at its middle.
//!
//! Beside a sphere each setback runs along the face's own curve from the edge to its foot
//! (ruling D59, as a chamfer's, [`crate::chamfer_section`]; the pin's is the straight distance,
//! docs/12 `chamfer-section-chord-setback`), and the weight is by the normals at those feet, not
//! at the edge. Setbacks that fold there are refused [`SizeError::ConicFolds`].
//!
//! **The sides.** Each edge's first distance runs along the face whose outward normal leans
//! most up (`+z`), kept on one side along each tangent chain
//! ([`crate::sides_kept_along_chains`]); `flip` swaps the distances, as the pin's does.
//!
//! Equal setbacks `d` between faces straight in the section are the round of radius
//! `d tan(a/2)` across the wedge `a` (the conic is then the ball's arc): asked as that round,
//! whose closed form (a cylinder or torus) the round's own classes build. Beside a sphere they
//! are the conic (no ball touches both faces at equal setbacks in general).
//!
//! **Room.** Each edge's rails must stay on the faces they are asked on: where the largest
//! size whose rails do (the offsets scaled together, or the ball's radius for equal setbacks)
//! is less than the size asked, the edge is refused [`SizeError::ConicNoRoom`] at the face,
//! before the blend can overflow or roll over (the pin's `check_conic_room`,
//! `session/two_offsets.rs`, #15243, which sizes the rails at its setup, before any
//! roll-over is decided). It is read before the faces' class, as the pin's setup precedes its
//! exact conic's.

use core::f64::consts::PI;

use scx_brep::{Brep, EdgeId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;
use scx_surface::blend::{Rho, Section};

use crate::chain::curve_of;
use crate::query::outward;
use crate::{BlendAsk, Chamfer, Size, SizeError, TraceError, sides_kept_along_chains};

/// The asks of the two-distance fillet of `edges` with `distances` (module docs): one per
/// edge, the first distance along the face that faces up most, swapped with `flip`. Run them
/// with the mitre turn, as the pin does.
///
/// # Errors
///
/// [`TraceError::Size`] with [`SizeError::NotPositive`] for a distance not finite and above
/// zero, [`SizeError::ConicNoRoom`] for setbacks that put a rail off its face,
/// [`SizeError::ConicNotStraight`] for an edge whose faces hold no one section along it (module
/// docs), [`SizeError::ConicFolds`] for setbacks that fold along a sphere, and
/// [`SizeError::NoWedge`] for faces tangent or folded flat there; those of [`crate::edge_faces_along`] and [`sides_kept_along_chains`];
/// [`TraceError::Exhausted`] and [`TraceError::Stopped`].
pub fn two_distance_conic(
    body: &Brep,
    edges: &[EdgeId],
    distances: [Length; 2],
    flip: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<BlendAsk>, TraceError> {
    let [a, b] = if flip {
        [distances[1], distances[0]]
    } else {
        distances
    };
    let mut leans = Vec::with_capacity(edges.len());
    let mut normals = Vec::with_capacity(edges.len());
    let up = Vec3::new(0.0, 0.0, 1.0);
    for &e in edges {
        let [(f0, n0), (f1, n1)] = outward(body, e, budget, stop)?;
        leans.push((e, [(f0, n0.dot(up)), (f1, n1.dot(up))]));
        normals.push((n0, n1));
    }
    let along = sides_kept_along_chains(body, &leans)?;
    let mut asks = Vec::with_capacity(edges.len());
    for ((&(e, [(f0, _), (f1, _)]), (n0, n1)), first) in leans.iter().zip(normals).zip(along) {
        let size_err = |cause| TraceError::Size { edge: e, cause };
        for l in [a, b] {
            if !(l.mm().is_finite() && l.mm() > 0.0) {
                return Err(size_err(SizeError::NotPositive { size: l }));
            }
        }
        // the wedge between the faces: their outward normals turn by `pi - wedge`
        let cos = n0.dot(n1).clamp(-1.0, 1.0);
        let wedge = PI - fmath::acos(cos);
        let held = section_held(body, e, [f0, f1])?;
        // beside a sphere the normals are read at the feet; setbacks that fold there are told
        // after the room, as the faces' class is
        // perf: one reading of the edge more, beside a sphere only (PF6515)
        let at_feet = if held == Some(Held::Bends) {
            let (_, [lo, hi]) = curve_of(body, e)?;
            let r = crate::chain::read(body, e, 0.5 * (lo + hi), budget, stop)?;
            let d = [a.mm(), b.mm()];
            let along = if r.faces[0] == first { d } else { [d[1], d[0]] };
            Some(crate::chamfer_section::normals_at_feet(body, e, &r, along)?)
        } else {
            None
        };
        let cos = at_feet.flatten().unwrap_or(cos);
        // the arc's middle weight, the same whichever side of the faces the ball is on
        let w = (0.5 * (1.0 + cos)).sqrt();
        // the pin's `tangent_conic` refuses a weight not inside (0, 1): faces tangent or
        // folded flat, with no apex
        let no_wedge = || size_err(SizeError::NoWedge { edge: e, wedge });
        if !(w > 0.0 && w < 1.0) {
            return Err(no_wedge());
        }
        let rho = Rho::new(w / (1.0 + w)).map_err(|_| no_wedge())?;
        let (size, section) = if a == b && at_feet.is_none() {
            let half_tan = fmath::tan(0.5 * wedge);
            (
                Size::Radius(Length::from_mm(a.mm() * half_tan)),
                Section::Circle,
            )
        } else {
            let chamfer = Chamfer::Distances {
                first: a,
                second: b,
                along: first,
            };
            // about a cylinder's rim the conic is the revolution net on closed-form rails
            // (row SD32, the pin's exact class): 8.35M instructions vs the pin's 246M
            (Size::Chamfer(chamfer), Section::Conic(rho))
        };
        let ask = BlendAsk {
            edges: vec![e],
            size,
            section,
        };
        // the rails stay on their faces (module docs, the pin's `check_conic_room`): refused
        // only below the size asked, with no margin, as the pin does
        // perf: one fit search per edge (32 stations per boundary edge of both faces), about
        // 1.1M instructions:u an edge on a block side or a cylinder rim (asks 3.21M -> 5.41M for
        // the two; the whole fillet 11980.6M -> 11982.8M, +0.02%); the pin runs the same search
        let own = ask.size.scale();
        if let Some((fits, site)) = crate::insert::room_on_asked_faces(body, e, &ask, budget, stop)?
            && fits < own.mm()
        {
            return Err(size_err(SizeError::ConicNoRoom {
                edge: e,
                face: site.face,
                fits: Length::from_mm(fits),
            }));
        }
        if held.is_none() {
            return Err(size_err(SizeError::ConicNotStraight { edge: e }));
        }
        if at_feet == Some(None) {
            return Err(size_err(SizeError::ConicFolds { edge: e }));
        }
        asks.push(ask);
    }
    Ok(asks)
}

/// How the faces of an edge hold one section all along it ([`section_held`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Held {
    /// Both faces are straight in the section square to the edge.
    Straight,
    /// A face bends in it, one circle all along the edge.
    Bends,
}

/// Whether the faces `faces` of `edge` hold one section all along it, and how (module docs): two
/// planes, or two faces about the axis of the circle they meet in. A circle on a sphere, a
/// cylinder or a cone is a parallel of it, and lies in a plane square to its axis, so the
/// faces' kinds and the edge's say it.
fn section_held(
    body: &Brep,
    edge: EdgeId,
    faces: [scx_brep::FaceId; 2],
) -> Result<Option<Held>, TraceError> {
    let mut planes = 0;
    let mut ruled = 0;
    let mut spheres = 0;
    for f in faces {
        let face = body.face(f).ok_or(TraceError::NotTwoFaces { edge })?;
        match face.surface() {
            Surface::Plane(_) => planes += 1,
            Surface::Cylinder(_) | Surface::Cone(_) => ruled += 1,
            Surface::Sphere(_) => spheres += 1,
            _ => {}
        }
    }
    let (curve, _) = curve_of(body, edge)?;
    let circle = matches!(curve, Curve::Circle(_));
    Ok(if planes == 2 || (circle && planes == 1 && ruled == 1) {
        Some(Held::Straight)
    } else if circle && spheres > 0 && planes + ruled + spheres == 2 {
        Some(Held::Bends)
    } else {
        None
    })
}
