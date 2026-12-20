// Written for solidcorex. Apache-2.0.
//! Tapered extrusions in the case lab (PF5979): a planar profile in a frame's `x, y` plane
//! extruded along its z axis with every wall leaning by one draft angle, as SolidCraft's
//! extrude with a taper builds it.
//!
//! A script makes a profile with `disc(centre, r)` / `disc(centre, r, [a, b])` (the circle in
//! two arcs broken at `a` and `b` degrees, `a < b < a + 360`, PF6036), `stadium(a, b, r)` /
//! `stadium(a, b, r, offset)`, `waist(a, b, r[, offset])` (the stadium without its discs,
//! PF5990) (centres `[x, y]` in the frame's plane) or `polygon([[x, y],
//! ...])` (a rectangle or any simple polygon, either sense) and extrudes it with
//! `tapered(frame, profile, height, draft)`: `draft` degrees, positive narrowing the section
//! upward (both kernels sign it so; SolidCraft's taper field writes the same narrowing as a
//! negative angle). A disc's draft makes a frustum, a cone's wall about the frame's z axis
//! through the centre with its seam on the frame's x axis.
//!
//! A stadium is two circles of radius `r` about `a` and `b` joined by their two outer tangent
//! lines, the region SolidCraft makes when the sketch's middle region and both discs are
//! extruded as one (its regions merged). Its outline, counter-clockwise: the right-hand line
//! from circle `a` to `b`'s tangent point, the half circle about `b`, the left-hand line back
//! to `a`'s tangent point, the arc about `a`. `offset` moves the right-hand line's start along
//! circle `a` by that much measured along the line (the point `a + offset u - sqrt(r^2 -
//! offset^2) n`, `u` from `a` to `b`, `n` to the left): a line drawn to a point snapped on the
//! circle a little off the tangent point, as in the design PF5979 comes from. The outline then
//! has a corner there of about `offset / r` radians.
//!
//! | lab | scx | pin |
//! |---|---|---|
//! | `tapered(frame, disc / stadium, h, draft)` | `scx_taper::extrude` of the [`scx_planar::Region`], [`Corner::Extend`], span `0..h` | `solidcore_ops::sweep::extrude` of the curves along z, `h`, the draft in radians, `DraftCorner::Curvature`, capped, then the frame |
//!
//! Both kernels get the profile from [`Profile::pieces`], the same points to the bit.

use rhai::{Array, Dynamic, Engine, EvalAltResult};
use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Corner, Region, Segment};
use scx_taper::{Span, Taper};

use crate::case::Place;
use crate::run::NotMade;

/// A profile a tapered extrusion takes, in its frame's `x, y` plane.
#[derive(Debug, Clone, PartialEq)]
pub enum Profile {
    /// The disc of `radius` about `centre`.
    Disc {
        /// The centre.
        centre: [f64; 2],
        /// The radius.
        radius: f64,
        /// `None`: one whole circle, its seam at angle 0. `Some([a, b])`: the circle in two
        /// arcs, broken at angles `a` and `b` (radians from the x axis, `a < b < a + 2 pi`), as
        /// SolidCraft sweeps a disc whose circle the sketch's other curves break (PF6036).
        breaks: Option<[f64; 2]>,
    },
    /// Two circles of `radius` about `ends` joined by their outer tangent lines, the
    /// right-hand line's start moved `offset` along circle `ends[0]` (module docs).
    Stadium {
        /// The two centres.
        ends: [[f64; 2]; 2],
        /// The circles' radius.
        radius: f64,
        /// How far the right-hand line's start lies off the tangent point, along the line.
        offset: f64,
    },
    /// The region between the circles of a [`Profile::Stadium`] and its two lines, without
    /// the discs: bounded by the lines and by each circle's arc from outside, the middle
    /// region of SolidCraft's stadium sketch taken as a profile of its own (PF5990). Its arcs
    /// are concave, so a positive draft leans their walls away from the circles' centres.
    Waist {
        /// The two centres.
        ends: [[f64; 2]; 2],
        /// The circles' radius.
        radius: f64,
        /// How far the right-hand line's start lies off the tangent point, along the line.
        offset: f64,
    },
    /// The polygon through `corners` in order (either sense), closed back to the first: a
    /// rectangle's four corners, any simple polygon's.
    Polygon(Vec<[f64; 2]>),
}

/// One piece of a profile's outline, counter-clockwise.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Piece {
    /// A straight piece.
    Line {
        /// Its start.
        start: [f64; 2],
        /// Its end.
        end: [f64; 2],
    },
    /// An arc of a circle from `start` to `end`, at angles `from` and `to` (radians from the
    /// x axis): counter-clockwise with `from < to <= from + 2 pi`, or clockwise (an arc
    /// bounding the region from outside) with `from - 2 pi <= to < from`.
    Arc {
        /// The circle's centre.
        centre: [f64; 2],
        /// Its radius.
        radius: f64,
        /// The start point.
        start: [f64; 2],
        /// The end point.
        end: [f64; 2],
        /// The start angle.
        from: f64,
        /// The end angle.
        to: f64,
        /// Whether the arc runs clockwise.
        clockwise: bool,
    },
    /// A whole counter-clockwise circle, its seam at angle 0.
    Circle {
        /// The centre.
        centre: [f64; 2],
        /// The radius.
        radius: f64,
    },
}

/// A tapered extrusion of a profile, a primitive of the recipe.
#[derive(Debug, Clone, PartialEq)]
pub struct Tapered {
    /// The frame: the profile in its `x, y` plane, extruded along its z axis.
    pub at: Place,
    /// The profile.
    pub profile: Profile,
    /// The height.
    pub height: f64,
    /// The walls' draft, degrees, positive narrowing upward.
    pub draft: f64,
}

/// The angle of `p - c`, radians in `(-pi, pi]`.
fn angle(c: [f64; 2], p: [f64; 2]) -> f64 {
    fmath::atan2(p[1] - c[1], p[0] - c[0])
}

impl Profile {
    /// The outline's pieces, counter-clockwise; `None` for a profile that makes no region
    /// (a radius not above 0, a stadium's centres closer than its radius' 1e-9 or an offset
    /// outside `[0, radius)`).
    #[must_use]
    pub fn pieces(&self) -> Option<Vec<Piece>> {
        match self {
            Self::Polygon(corners) => {
                let n = corners.len();
                let twice_area: f64 = (0..n)
                    .map(|i| {
                        let (a, b) = (corners.get(i)?, corners.get((i + 1) % n)?);
                        Some(a[0] * b[1] - b[0] * a[1])
                    })
                    .sum::<Option<f64>>()?;
                if n < 3 || twice_area == 0.0 || !twice_area.is_finite() {
                    return None;
                }
                // counter-clockwise, as every profile's outline runs
                let mut ccw = corners.clone();
                if twice_area < 0.0 {
                    ccw.reverse();
                }
                let pieces: Vec<Piece> = ccw
                    .iter()
                    .zip(ccw.iter().cycle().skip(1))
                    .map(|(&start, &end)| Piece::Line { start, end })
                    .collect();
                pieces
                    .iter()
                    .all(|p| matches!(p, Piece::Line { start, end } if start != end))
                    .then_some(pieces)
            }
            &Self::Disc {
                centre,
                radius,
                breaks,
            } => {
                if radius.is_nan() || radius <= 0.0 {
                    return None;
                }
                let Some([a, b]) = breaks else {
                    return Some(vec![Piece::Circle { centre, radius }]);
                };
                let turn = 2.0 * core::f64::consts::PI;
                if !(a.is_finite() && b.is_finite() && a < b && b < a + turn) {
                    return None;
                }
                let on = |t: f64| {
                    [
                        centre[0] + radius * fmath::cos(t),
                        centre[1] + radius * fmath::sin(t),
                    ]
                };
                // the break points computed once each, so the two arcs meet to the bit
                let (p, q) = (on(a), on(b));
                let arc = |from: f64, to: f64, start: [f64; 2], end: [f64; 2]| Piece::Arc {
                    centre,
                    radius,
                    start,
                    end,
                    from,
                    to,
                    clockwise: false,
                };
                Some(vec![arc(a, b, p, q), arc(b, a + turn, q, p)])
            }
            &(Self::Stadium {
                ends: [a, b],
                radius: r,
                offset,
            }
            | Self::Waist {
                ends: [a, b],
                radius: r,
                offset,
            }) => {
                let waist = matches!(self, Self::Waist { .. });
                let len = fmath::hypot(b[0] - a[0], b[1] - a[1]);
                if !(r > 0.0 && len > 1e-9 * r && (0.0..r).contains(&offset)) {
                    return None;
                }
                // the waist needs the circles apart, else it has no inside
                if waist && len <= 2.0 * r {
                    return None;
                }
                let u = [(b[0] - a[0]) / len, (b[1] - a[1]) / len];
                let n = [-u[1], u[0]];
                let at = |c: [f64; 2], along: f64, across: f64| {
                    [
                        c[0] + along * u[0] + across * n[0],
                        c[1] + along * u[1] + across * n[1],
                    ]
                };
                // the right-hand line's start: on circle a, `offset` along the line
                let across = if offset == 0.0 {
                    -r
                } else {
                    -(r * r - offset * offset).sqrt()
                };
                let p0 = at(a, offset, across);
                let (b_right, b_left, a_left) = (at(b, 0.0, -r), at(b, 0.0, r), at(a, 0.0, r));
                // the stadium's arcs run counter-clockwise round the far sides; the waist's
                // clockwise round the near sides, the same end points
                let arc = |c: [f64; 2], start: [f64; 2], end: [f64; 2]| {
                    let from = angle(c, start);
                    let mut to = angle(c, end);
                    let turn = 2.0 * core::f64::consts::PI;
                    if waist && to >= from {
                        to -= turn;
                    } else if !waist && to <= from {
                        to += turn;
                    }
                    Piece::Arc {
                        centre: c,
                        radius: r,
                        start,
                        end,
                        from,
                        to,
                        clockwise: waist,
                    }
                };
                Some(vec![
                    Piece::Line {
                        start: p0,
                        end: b_right,
                    },
                    arc(b, b_right, b_left),
                    Piece::Line {
                        start: b_left,
                        end: a_left,
                    },
                    arc(a, a_left, p0),
                ])
            }
        }
    }

    /// The scx segments of [`Profile::pieces`].
    fn segments(&self) -> Option<Vec<Segment>> {
        let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
        let pieces = self.pieces()?;
        Some(
            pieces
                .into_iter()
                .map(|piece| match piece {
                    Piece::Line { start, end } => Segment::line(p(start), p(end)),
                    Piece::Arc {
                        centre,
                        start,
                        end,
                        clockwise,
                        ..
                    } => Segment::arc(
                        p(centre),
                        p(start),
                        p(end),
                        if clockwise {
                            Sense::Reversed
                        } else {
                            Sense::Forward
                        },
                    ),
                    Piece::Circle { centre, radius } => {
                        Segment::circle(p(centre), radius, Sense::Forward)
                    }
                })
                .collect(),
        )
    }
}

/// `t` built on scx in `frame` (its [`Tapered::at`]): the profile's region extruded from 0 to
/// the height with [`Corner::Extend`]. A failure is node `node`'s, by the kernel's name:
/// `lab_profile_degenerate` for a profile [`Profile::pieces`] refuses, the region's
/// [`scx_planar::PlanarError`] or the taper's [`scx_taper::TaperError`].
///
/// # Errors
///
/// As above.
pub fn build(t: &Tapered, node: usize, frame: &Frame, cx: &mut Cx<'_>) -> Result<Brep, NotMade> {
    let named = |kind: &str, name: &str| NotMade {
        node,
        kind: kind.to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    };
    let segments = t
        .profile
        .segments()
        .ok_or_else(|| named("refused", "lab_profile_degenerate"))?;
    let region = Region::new(segments, Vec::new(), cx.doc.resolution())
        .map_err(|e| named(e.kind().name(), e.name()))?;
    let span = Span::new(Length::ZERO, Length::from_mm(t.height));
    let taper = Taper::new(t.draft.to_radians(), Corner::Extend);
    scx_taper::extrude(&region, frame, span, taper, cx)
        .map(|m| m.body)
        .map_err(|e| named(e.kind().name(), e.name()))
}

type Fallible<T> = Result<T, Box<EvalAltResult>>;

/// A finite number from a script value: a float, or an integer taken as one.
fn number(d: &Dynamic, what: &str) -> Fallible<f64> {
    #[allow(clippy::cast_precision_loss)]
    let x = match (d.as_float(), d.as_int()) {
        (Ok(x), _) => x,
        (_, Ok(i)) => i as f64,
        _ => return Err(format!("{what}: not a number ({})", d.type_name()).into()),
    };
    if x.is_finite() {
        Ok(x)
    } else {
        Err(format!("{what}: not finite").into())
    }
}

/// A point `[x, y]` of the profile's plane.
fn point(a: &Array, what: &str) -> Fallible<[f64; 2]> {
    match a.as_slice() {
        [x, y] => Ok([number(x, what)?, number(y, what)?]),
        _ => Err(format!("{what}: not two numbers").into()),
    }
}

/// A profile, checked as [`Profile::pieces`] checks it.
fn checked(p: Profile, what: &str) -> Fallible<Profile> {
    if p.pieces().is_some() {
        Ok(p)
    } else {
        Err(format!(
            "{what}: makes no region (radius above 0, centres apart, offset in [0, radius); a polygon of 3 or more distinct corners enclosing area)"
        )
        .into())
    }
}

/// Registers the profiles' script functions, `disc`, `stadium`, `waist` and `polygon` (module docs), and the
/// `Profile` type. `tapered` itself is registered with the other shapes (`script`).
pub(crate) fn register(e: &mut Engine) {
    e.register_type_with_name::<Profile>("Profile");
    e.register_fn("disc", |c: Array, r: Dynamic| -> Fallible<Profile> {
        let p = Profile::Disc {
            centre: point(&c, "disc centre")?,
            radius: number(&r, "disc radius")?,
            breaks: None,
        };
        checked(p, "disc")
    });
    e.register_fn(
        "disc",
        |c: Array, r: Dynamic, at: Array| -> Fallible<Profile> {
            let [a, b] = point(&at, "disc break angles")?;
            let p = Profile::Disc {
                centre: point(&c, "disc centre")?,
                radius: number(&r, "disc radius")?,
                breaks: Some([a.to_radians(), b.to_radians()]),
            };
            checked(p, "disc")
        },
    );
    e.register_fn("polygon", |corners: Array| -> Fallible<Profile> {
        let corners = corners
            .iter()
            .map(|c| {
                c.read_lock::<Array>()
                    .ok_or_else(|| -> Box<EvalAltResult> { "polygon corner: not [x, y]".into() })
                    .and_then(|a| point(&a, "polygon corner"))
            })
            .collect::<Fallible<Vec<_>>>()?;
        checked(Profile::Polygon(corners), "polygon")
    });
    for name in ["stadium", "waist"] {
        let make = move |a: &Array, b: &Array, r: &Dynamic, offset: f64| -> Fallible<Profile> {
            let ends = [point(a, "stadium end")?, point(b, "stadium end")?];
            let radius = number(r, "stadium radius")?;
            let p = if name == "waist" {
                Profile::Waist {
                    ends,
                    radius,
                    offset,
                }
            } else {
                Profile::Stadium {
                    ends,
                    radius,
                    offset,
                }
            };
            checked(p, name)
        };
        e.register_fn(name, move |a: Array, b: Array, r: Dynamic| {
            make(&a, &b, &r, 0.0)
        });
        e.register_fn(
            name,
            move |a: Array, b: Array, r: Dynamic, offset: Dynamic| {
                make(&a, &b, &r, number(&offset, "stadium offset")?)
            },
        );
    }
}
