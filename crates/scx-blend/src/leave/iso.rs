// Written for solidcorex. Apache-2.0.
//! A smooth seam on a NURBS support read as an iso line of the support (row `PF1230`).
//!
//! Where a rail on an earlier round's net (or any NURBS support) reaches the round's G1 seam
//! onto a NURBS face, the face across is tangent to the support along the edge: the square
//! system of [`super::patch`] has a double root there and is undecided, and a NURBS support
//! has no implicit fence ([`super::fence`]). The seam is often the net's own rim, or another
//! line of constant `u` or `v`: the edge's pcurve on the support's face is that iso line.
//! Then the rail's foot crosses the edge where its own parameter crosses the line's value, a
//! one-dimensional root along the rail: `g = u - u0` (or `v - v0`), read from each
//! station's proved box and, for its slope, from the rail's sweep. The proved box holds the
//! exact foot's parameters and the sweep its rate, so the sign change and the strict slope
//! are proofs; the crossing's point is then checked to lie on the edge's own span to its
//! accuracy, as every crossing is ([`super::Leaver::offer`]).
//!
//! Only where the support's parameters are the face's: the face's own NURBS surface, or the
//! exact net of a procedural blend face ([`crate::geom::exact_net`]), whose points are the
//! net's at the same `uv`. An iso line is exact on the support whatever the use's recorded
//! bound (row `PF2075`): that bound is `|S(p(t)) - C(t)|`, the edge's own curve against the
//! pcurve's image, inside the body's resolution, and the crossing read on the line is still
//! held to the edge's span within that bound and the edge's accuracy
//! ([`super::Leaver::offer`]).

use scx_brep::{Brep, EdgeId, FaceId, UseGeom};
use scx_curve::{AngleAxis, Curve2};
use scx_surface::Surface;

use super::Candidate;

/// The iso line `(axis, value)` that candidate `c`'s edge's pcurve on `face` is, where the
/// support `support` is the face's surface in the face's own parameters (module docs);
/// `None` otherwise.
pub(super) fn iso(
    body: &Brep,
    face: FaceId,
    support: &Surface,
    c: &Candidate<'_>,
) -> Option<(usize, f64)> {
    iso_read(body, face, support, c, iso_of)
}

/// [`iso`], where the pcurve may also be a still angle line ([`iso_or_still_of`]): asked by
/// the NURBS-across undecided pass and the analytic seam pass of [`super::leaves_read`] (row
/// PF4523, the T-4956 round's rail on the ball's net; pt-341ca86fce90dddb needs both). The
/// seam reader keeps the exact lines alone. At the analytic seam pass a still line's crossing
/// at the run's own end is the rail's end, not a leave (pt-302f65e06b019e6a's joint).
pub(super) fn iso_or_still(
    body: &Brep,
    face: FaceId,
    support: &Surface,
    c: &Candidate<'_>,
) -> Option<(usize, f64)> {
    iso_read(body, face, support, c, iso_or_still_of)
}

/// [`iso`] with the pcurve read by `read`.
fn iso_read(
    body: &Brep,
    face: FaceId,
    support: &Surface,
    c: &Candidate<'_>,
    read: fn(&Curve2) -> Option<(usize, f64)>,
) -> Option<(usize, f64)> {
    edge_iso_read(body, face, support, c.edge, read)
}

/// The iso line `(axis, value)` that `edge`'s pcurve on `face` is, where the support
/// `support` is the face's surface in the face's own parameters ([`iso`] for an edge, not a
/// candidate): a rail's leave across `edge` then crosses that line of its support (row
/// PF5616, a tangent end's station). `None` otherwise.
pub(crate) fn edge_iso(
    body: &Brep,
    face: FaceId,
    support: &Surface,
    edge: EdgeId,
) -> Option<(usize, f64)> {
    edge_iso_read(body, face, support, edge, iso_of)
}

fn edge_iso_read(
    body: &Brep,
    face: FaceId,
    support: &Surface,
    edge: EdgeId,
    read: fn(&Curve2) -> Option<(usize, f64)>,
) -> Option<(usize, f64)> {
    let f = body.face(face)?;
    let same = match (support, f.surface()) {
        (Surface::Nurbs(net), Surface::Nurbs(own)) => own == net,
        (Surface::Nurbs(net), Surface::Procedural(p)) => p.exact_net().is_some_and(|n| n == &**net),
        // row PF5601: a procedural support read on its own definition (a draft wall with no
        // exact net), the face's own surface: its feet's parameters are the face's
        (Surface::Procedural(s), Surface::Procedural(own)) => s == own,
        _ => false,
    };
    if !same {
        return None;
    }
    edge_pcurve_iso(body, face, edge, read)
}

/// The iso line `(axis, value)` that candidate `c`'s edge's pcurve on `face` is, in the
/// face's own parameters, the pcurve read by `read`; `None` where it is none, or where the
/// edge has two uses on the face (a seam).
pub(super) fn pcurve_iso(
    body: &Brep,
    face: FaceId,
    c: &Candidate<'_>,
    read: fn(&Curve2) -> Option<(usize, f64)>,
) -> Option<(usize, f64)> {
    edge_pcurve_iso(body, face, c.edge, read)
}

fn edge_pcurve_iso(
    body: &Brep,
    face: FaceId,
    edge: EdgeId,
    read: fn(&Curve2) -> Option<(usize, f64)>,
) -> Option<(usize, f64)> {
    let f = body.face(face)?;
    let mut found = None;
    for lp in f.loops() {
        for u in lp.uses() {
            if u.edge().id() != edge {
                continue;
            }
            // a seam's two uses on one face are not a crossing: listed as such already
            if found.is_some() {
                return None;
            }
            let UseGeom::Pcurve { curve, .. } = u.geom() else {
                return None;
            };
            found = Some(read(curve)?);
        }
    }
    found
}

/// The parameter and value that `curve` holds constant, where it is a line of constant `u`
/// or `v` exactly.
pub(crate) fn iso_of(curve: &Curve2) -> Option<(usize, f64)> {
    match curve {
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            if d.x == 0.0 && d.y != 0.0 {
                Some((0, o.x))
            } else if d.y == 0.0 && d.x != 0.0 {
                Some((1, o.y))
            } else {
                None
            }
        }
        Curve2::Nurbs(n) => {
            let pts = n.points();
            let first = pts.first()?;
            (0..2).find_map(|axis| {
                let at = first.get(axis).copied()?;
                pts.iter()
                    .all(|q| q.get(axis).copied() == Some(at))
                    .then_some((axis, at))
            })
        }
        _ => None,
    }
}

/// [`iso_of`], or a line in angle and height whose height does not move: the other
/// coordinate is `other` exactly over the whole line.
fn iso_or_still_of(curve: &Curve2) -> Option<(usize, f64)> {
    match curve {
        Curve2::AngleLine(l) if l.rate() == 0.0 => match l.axis() {
            AngleAxis::U => Some((1, l.other())),
            AngleAxis::V => Some((0, l.other())),
        },
        _ => iso_of(curve),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Line2;
    use scx_num::vector2d::{Point2, Vec2};

    #[test]
    fn a_line_of_constant_u_or_v_is_an_iso_line_and_a_slanted_one_is_not() {
        let line = |o: (f64, f64), d: (f64, f64)| {
            Curve2::Line(Line2::new(Point2::new(o.0, o.1), Vec2::new(d.0, d.1)).unwrap())
        };
        assert_eq!(iso_of(&line((0.25, 3.0), (0.0, -2.0))), Some((0, 0.25)));
        assert_eq!(iso_of(&line((0.5, 1.0), (1.0, 0.0))), Some((1, 1.0)));
        assert_eq!(iso_of(&line((0.5, 1.0), (1.0, 1e-300))), None);
    }

    /// A circle's pcurve on a surface of revolution, the angle running and the height still,
    /// is the iso line of the height; one whose height moves with the angle is not.
    #[test]
    fn an_angle_line_whose_height_is_still_is_an_iso_line() {
        let arcs = scx_curve::arcs::Arcs::turn(1.0);
        let angle = |axis, rate| {
            Curve2::AngleLine(
                scx_curve::AngleLine2::new(
                    arcs,
                    axis,
                    0.0,
                    scx_num::frame::Sense::Forward,
                    0.75,
                    rate,
                )
                .unwrap(),
            )
        };
        assert_eq!(iso_or_still_of(&angle(AngleAxis::U, 0.0)), Some((1, 0.75)));
        assert_eq!(iso_or_still_of(&angle(AngleAxis::V, 0.0)), Some((0, 0.75)));
        assert_eq!(iso_or_still_of(&angle(AngleAxis::U, 0.5)), None);
        // the exact reading alone keeps it out
        assert_eq!(iso_of(&angle(AngleAxis::U, 0.0)), None);
    }
}
