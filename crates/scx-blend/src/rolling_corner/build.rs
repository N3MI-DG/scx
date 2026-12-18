// Written for solidcorex. Apache-2.0.
//! The rolling-ball corner's faces (row `PF5190` slice 2, [`crate::CornerChoice::RollingBall`]):
//! the pass's hole at a setback corner filled with the closing's own faces.
//!
//! **The hole.** The setback rule's hole ([`setback_hole`]) is kept for its sections: each
//! round cut at its setback, the arc of its ball. Its springs are not: the rolling ball
//! leaves every plane face whole up to the rails' ends on the sharp edges (`X_m = at + r e_m`),
//! so each spring runs along the two rails, from one round's section to `X` and on to the next
//! one's ([`SpringForm::Crease`] with its inner points and middle all at `X`). The sharp edge
//! ends at `X` and the fill takes the hole's loop.
//!
//! **The fill** is ten faces, one piece: per round the rest of its cylinder, from the section
//! up to its cut ([`RollingCorner::trim`]); the six pipe sheets; and the corner sphere. The
//! edges are the three sections and six rails (the hole's sides), the pipe creases with the
//! cylinders (leaving the rails' ends as `theta^(3/2)`, so fitted on `sqrt theta`) and the sphere's creases with them (curves through `trim`'s points, fitted until
//! the fit's middles are within the face tolerance's [`NEAR`] of the points), the sheets' ends
//! on the sphere (arcs of the great circles normal to the ellipses at `V`), and the sharp
//! edges' last pieces, from `X` to the sphere's touch, between the two sheets there.
//!
//! **The sheets' surface.** Each sheet's pipe, `(phi, psi) -> R(r sin phi) + r n(psi)`
//! ([`RollingCorner::pipe_point`]), is approximated over `phi` in `[0, pi/4]` and `psi` from
//! below its crease to `pi/4` by [`approximate`]: certified within [`NEAR`] of the face
//! tolerance at every point, so nothing on the sheets is sampled. The creases' curves are fitted
//! through points and checked at their middles only (`sampled:` in the row's hand-back); the
//! body's pcurve fits certify how far each edge lies from its faces.

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::fmt;
use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_curve::{Circle, Curve, Curve2, Line};
use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace, SplinePcurve, spline_body};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::trig::Trig;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Cylinder, Ended, NEAR, Sphere, Surface, SurfaceAim, SurfaceFn, approximate};

use super::{QUARTER, RollingCorner};
use crate::corner::BlendOptions;
use crate::fill::{CornerFill, FillError};
use crate::setback::{SectionForm, SetbackHole, Spring, SpringForm, setback_hole};
use crate::{BlendAsk, Corner, Plan};

/// Why the rolling ball's corner is not built at a vertex ([`FillError::RollingBall`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RollingBallWhy {
    /// The corner is not three concave circular rounds of one radius meeting at a square
    /// saddle vertex with the three convex edges between them sharp: the only corner this
    /// slice builds (non-square saddles are row `PF5190` slice 3). `Unsupported`.
    Shape,
    /// A sheet's surface was not certified within its aim. `Refused`.
    Sheet,
    /// A crease's curve did not come within its aim at the most points tried. `Refused`.
    Crease,
    /// The faces did not make a sheet ([`spline_body`]). `Refused`.
    Faces,
    /// A sharp edge of the rounds' convexity enters the corner (a turn about it, or rounds
    /// meeting beside it, the concave saddle among them): the ball cannot round it and would
    /// carry it on into the corner as a crease (row `PF5508`, Brett D65 12-18). The setback
    /// corner ([`crate::CornerChoice::Setback`]) ends it smoothly. `Unsupported`.
    SharpEdge,
    /// The rounds' radii differ where no single ball meets them all (not a suitcase,
    /// `R >= 2 r` square to an equal pair): row `PF5508`, Brett D66 12-18; a variable ball
    /// is row `PF5525`. The setback corner fills it. `Unsupported`.
    UnequalRadii,
}

impl RollingBallWhy {
    /// The kind.
    #[must_use]
    pub const fn kind(self) -> ErrorKind {
        match self {
            Self::Shape | Self::SharpEdge | Self::UnequalRadii => ErrorKind::Unsupported,
            Self::Sheet | Self::Crease | Self::Faces => ErrorKind::Refused,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Shape => "rolling_ball_shape",
            Self::Sheet => "rolling_ball_sheet",
            Self::Crease => "rolling_ball_crease",
            Self::Faces => "rolling_ball_faces",
            Self::SharpEdge => "rolling_ball_sharp_edge",
            Self::UnequalRadii => "rolling_ball_unequal_radii",
        }
    }
}

impl fmt::Display for RollingBallWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Shape => {
                "built only where three concave rounds of one radius meet at a square saddle \
                 with the convex edges between them sharp"
            }
            Self::Sheet => "a pipe sheet's surface is not certified within the tolerance",
            Self::Crease => "a crease's curve does not come within the tolerance",
            Self::Faces => "the corner's faces do not make a sheet",
            Self::SharpEdge => {
                "a sharp edge enters the corner, which the ball would carry on as a crease; \
                 choose the setback corner"
            }
            Self::UnequalRadii => {
                "the rounds' radii differ and no single ball meets them all; choose the setback \
                 corner"
            }
        })
    }
}

/// Most spans of a crease's fitted curve: past this many, the fit is refused.
const MOST_SPANS: usize = 1024;

/// The cubic through `f` over `[lo, hi]` (its ends `pin` where given), its spans doubled until
/// its middles between its points are within `aim` of `f`'s: a crease's curve, or a pcurve.
fn fit<const N: usize>(
    f: impl Fn(f64) -> [f64; N],
    [lo, hi]: [f64; 2],
    pin: Option<[[f64; N]; 2]>,
    aim: f64,
) -> Result<NurbsCurve<N>, RollingBallWhy> {
    let gap = |a: [f64; N], b: [f64; N]| {
        a.iter()
            .zip(&b)
            .map(|(x, y)| (x - y) * (x - y))
            .sum::<f64>()
            .sqrt()
    };
    let mut n = 8_u32;
    while n as usize <= MOST_SPANS {
        let t: Vec<f64> = (0..=n)
            .map(|i| lo + (hi - lo) * f64::from(i) / f64::from(n))
            .collect();
        let mut data: Vec<[f64; N]> = t.iter().map(|&s| f(s)).collect();
        if let (Some([a, b]), Some(first)) = (pin, data.first_mut()) {
            *first = a;
            if let Some(last) = data.last_mut() {
                *last = b;
            }
        }
        let curve = interpolate(&data, &t, 3, &End::Point, &End::Point)
            .ok()
            .and_then(|s| s.into_curve().ok())
            .ok_or(RollingBallWhy::Crease)?;
        let within = t.windows(2).all(|w| {
            let [a, b] = w else { return false };
            let m = 0.5 * (a + b);
            curve
                .point(m, scx_nurbs::Approach::Above)
                .is_ok_and(|p| gap(p, f(m)) <= aim)
        });
        if within {
            return Ok(curve);
        }
        n *= 2;
    }
    Err(RollingBallWhy::Crease)
}

/// The sheet's `(phi, psi)` (`psi` unsigned, on side `side`) at `p`, by Gauss-Newton from
/// `start`.
fn foot(rc: &RollingCorner, k: usize, side: f64, p: Point3, start: [f64; 2]) -> [f64; 2] {
    let r = rc.r;
    let at = |[phi, psi]: [f64; 2]| rc.pipe_point(k, r * fmath::sin_cos(phi).0, side * psi);
    let mut x = start;
    for _ in 0..30 {
        let q = at(x);
        let h = 1e-7;
        let du = (at([x[0] + h, x[1]]) - at([x[0] - h, x[1]])) / (2.0 * h);
        let dv = (at([x[0], x[1] + h]) - at([x[0], x[1] - h])) / (2.0 * h);
        let e = p - q;
        let (a, b, c) = (du.dot(du), du.dot(dv), dv.dot(dv));
        let (g0, g1) = (du.dot(e), dv.dot(e));
        let det = a * c - b * b;
        if det.abs() < 1e-300 {
            break;
        }
        let step = [(c * g0 - b * g1) / det, (a * g1 - b * g0) / det];
        x = [x[0] + step[0], x[1] + step[1]];
        if step[0].abs() + step[1].abs() < 1e-15 {
            break;
        }
    }
    x
}

/// The rolling ball's fill at `corner` ([`crate::fill::corner_fill`] when it is asked).
///
/// # Errors
///
/// [`FillError::Hole`] as the setback's hole; [`FillError::RollingBall`].
pub(crate) fn rolling_fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerFill, FillError> {
    let hole = setback_hole(body, plan, asks, corner, opts)?;
    let vertex = hole.vertex;
    let refuse = |why| FillError::RollingBall { vertex, why };
    let tol = body.resolution().approx().mm();
    let (rc, d) =
        corner_of(body, corner, &hole, tol).ok_or_else(|| refuse(RollingBallWhy::Shape))?;
    let doc = Document::with_resolution(body.resolution());
    let lay = lay_out(&rc, &d, tol, budget, stop).map_err(refuse)?;
    let made = PlainCx::metered(budget, &doc, stop, |cx| spline_body(&lay.body, cx))
        .map_err(|_| refuse(RollingBallWhy::Faces))?;
    let sheet = made.body;
    // each laid-out edge's id in the sheet, by its ends and its middle
    let id_of = |k: usize| -> Option<EdgeId> {
        let e = lay.body.edges.get(k)?;
        let mid = e.curve.point(e.interval.mid());
        sheet
            .edges()
            .find(|x| {
                let EdgeShape::Curve { curve, interval } = x.shape() else {
                    return false;
                };
                (curve.point(interval.mid()) - mid).length() <= tol
            })
            .map(scx_brep::Edge::id)
    };
    let mut rims = Vec::with_capacity(6);
    for (&sec, &[a, b]) in lay.sections.iter().zip(&lay.springs) {
        rims.push(vec![
            id_of(sec).ok_or_else(|| refuse(RollingBallWhy::Faces))?,
        ]);
        rims.push(vec![
            id_of(a).ok_or_else(|| refuse(RollingBallWhy::Faces))?,
            id_of(b).ok_or_else(|| refuse(RollingBallWhy::Faces))?,
        ]);
    }
    let springs = hole
        .springs
        .iter()
        .enumerate()
        .map(|(k, s)| rail_spring(s, rc.rail_end(k + 2)))
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| refuse(RollingBallWhy::Shape))?;
    Ok(CornerFill {
        hole: SetbackHole { springs, ..hole },
        sheet,
        faces: made.faces.faces,
        rims,
        sides: Vec::new(),
    })
}

impl RollingCorner {
    /// `X_m = at + r e_m`: where the rails beside convex edge `m` end on it.
    fn rail_end(&self, m: usize) -> Point3 {
        let (_, _, em) = self.frame(m);
        self.at + em * self.r
    }
}

/// The hole's spring as the two rails meeting at `x` on the sharp edge (module docs).
fn rail_spring(s: &Spring, x: Point3) -> Option<Spring> {
    let SpringForm::Crease { normal, .. } = s.form else {
        return None;
    };
    let [p, q] = s.ends;
    let line = interpolate(
        &[p.to_array(), x.to_array(), q.to_array()],
        &[0.0, 0.5, 1.0],
        1,
        &End::Point,
        &End::Point,
    )
    .ok()?
    .into_curve()
    .ok()?;
    Some(Spring {
        curve: Curve::Nurbs(Arc::new(line)),
        over: Extent1d::new(0.0, 1.0)?,
        form: SpringForm::Crease {
            inner: [x, x],
            at: x,
            normal,
        },
        base: x,
        base_at: 0.5,
        ..s.clone()
    })
}

/// The corner's geometry, with each round's setback (its section's distance from the vertex),
/// where the hole is the square saddle's (round `k` is the hole's section `k`; its edge runs
/// from the vertex along `-e_k`), else `None`.
fn corner_of(
    body: &Brep,
    corner: &Corner,
    hole: &SetbackHole,
    tol: f64,
) -> Option<(RollingCorner, [f64; 3])> {
    let at = body.vertex(hole.vertex)?.point();
    let [s0, s1, s2] = hole.sections.as_slice() else {
        return None;
    };
    let mut axes = [Vec3::new(0.0, 0.0, 0.0); 3];
    let mut r = None;
    for (k, s) in [s0, s1, s2].into_iter().enumerate() {
        let SectionForm::Arc { radius, .. } = s.form else {
            return None;
        };
        let rk = radius.mm();
        if r.is_some_and(|r: f64| !((r - rk).abs() <= tol)) {
            return None;
        }
        r = Some(rk);
        let e = body.edge(s.edge)?;
        let [a, b] = [e.start().point(), e.end().point()];
        let far = if (a - at).length() <= tol { b } else { a };
        if !matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        ) {
            return None;
        }
        let dir = far - at;
        let len = dir.length();
        if !(len > 0.0) {
            return None;
        }
        *axes.get_mut(k)? = dir * (-1.0 / len);
    }
    let r = r?;
    let rc = RollingCorner::new(at, axes, Length::from_mm(r)).ok()?;
    // the convex edges along each e_k, sharp
    for e in axes {
        let sharp = corner.others().iter().any(|&x| {
            body.edge(x).is_some_and(|x| {
                let [a, b] = [x.start().point(), x.end().point()];
                let far = if (a - at).length() <= tol { b } else { a };
                let dir = far - at;
                dir.length() > r && (dir.dot(e) - dir.length()).abs() <= tol
            })
        });
        if !sharp {
            return None;
        }
    }
    // each section where the square saddle puts it: its ends the rails' points
    let mut d = [0.0; 3];
    for (k, s) in hole.sections.iter().enumerate() {
        let (_, _, ek) = rc.frame(k);
        let dk = -(s.ends[0] - at).dot(ek);
        let want = [rc.point(k, [0.0, r, -dk]), rc.point(k, [r, 0.0, -dk])];
        let near = |p: Point3, q: Point3| (p - q).length() <= tol;
        let fits = (near(s.ends[0], want[0]) && near(s.ends[1], want[1]))
            || (near(s.ends[0], want[1]) && near(s.ends[1], want[0]));
        if !fits || !(dk > r) {
            return None;
        }
        *d.get_mut(k)? = dk;
    }
    // each spring from round k's rail to round k+1's at the sharp edge they share
    for (k, s) in hole.springs.iter().enumerate() {
        let at_d = |m: usize| d.get(m % 3).copied().unwrap_or_default();
        let want = [
            rc.point(k, [0.0, r, -at_d(k)]),
            rc.point(k + 1, [r, 0.0, -at_d(k + 1)]),
        ];
        if !((s.ends[0] - want[0]).length() <= tol && (s.ends[1] - want[1]).length() <= tol) {
            return None;
        }
    }
    Some((rc, d))
}

/// The fill laid out: the body, and the indices of each round's section edge and of each
/// spring's two rails.
struct Laid {
    body: SplineBody,
    sections: [usize; 3],
    springs: [[usize; 2]; 3],
}

/// Points and edges as they are laid out.
#[derive(Default)]
struct Lay {
    points: Vec<Point3>,
    edges: Vec<SplineEdge>,
}

impl Lay {
    fn point(&mut self, p: Point3) -> usize {
        self.points.push(p);
        self.points.len() - 1
    }

    fn at(&self, i: usize) -> Point3 {
        self.points.get(i).copied().unwrap_or_default()
    }

    fn edge(&mut self, curve: Curve, interval: Extent1d, ends: [usize; 2]) -> usize {
        self.edges.push(SplineEdge {
            curve,
            interval,
            ends,
            accuracy: None,
        });
        self.edges.len() - 1
    }

    fn line(&mut self, a: usize, b: usize) -> Result<usize, RollingBallWhy> {
        let (p, q) = (self.at(a), self.at(b));
        let len = (q - p).length();
        let line = Line::new(p, (q - p) * (1.0 / len)).map_err(|_| RollingBallWhy::Shape)?;
        let over = Extent1d::new(0.0, len).ok_or(RollingBallWhy::Shape)?;
        Ok(self.edge(Curve::Line(line), over, [a, b]))
    }

    /// The short arc of the circle about `centre` in the plane normal to `axis` from point
    /// `a` to point `b`.
    fn arc(
        &mut self,
        centre: Point3,
        axis: Vec3,
        a: usize,
        b: usize,
    ) -> Result<usize, RollingBallWhy> {
        let (p, q) = (self.at(a), self.at(b));
        let bad = RollingBallWhy::Shape;
        let frame = Frame::new(centre, axis, p - centre).ok_or(bad)?;
        let (x, y) = (
            frame.x().as_vec(),
            frame.z().as_vec().cross(frame.x().as_vec()),
        );
        let t = fmath::atan2((q - centre).dot(y), (q - centre).dot(x));
        let sense = if t >= 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let circle =
            Circle::new(frame, Length::from_mm((p - centre).length()), sense).map_err(|_| bad)?;
        let over = Extent1d::new(0.0, t.abs()).ok_or(bad)?;
        Ok(self.edge(Curve::Circle(circle), over, [a, b]))
    }

    /// The cubic through `f` from point `a` (at `lo`) to point `b` (at `hi`), its spans
    /// doubled until the curve's middles between its points are within `aim` of `f`'s.
    fn fitted(
        &mut self,
        f: impl Fn(f64) -> Point3,
        over: [f64; 2],
        ends: [usize; 2],
        aim: f64,
    ) -> Result<usize, RollingBallWhy> {
        let pin = [self.at(ends[0]).to_array(), self.at(ends[1]).to_array()];
        let curve = fit(|t| f(t).to_array(), over, Some(pin), aim)?;
        let over = Extent1d::new(over[0], over[1]).ok_or(RollingBallWhy::Crease)?;
        Ok(self.edge(Curve::Nurbs(Arc::new(curve)), over, ends))
    }

    /// Points along edge `k` in sense `fwd`, its start first, its end left out.
    fn trace(&self, k: usize, fwd: bool, out: &mut Vec<Point3>) {
        let Some(e) = self.edges.get(k) else { return };
        for i in 0..8 {
            let s = f64::from(i) / 8.0;
            let s = if fwd { s } else { 1.0 - s };
            out.push(e.curve.point(e.interval.min() + s * e.interval.length()));
        }
    }

    /// The loop of `ring` (edges, each forward from its own start), run counter-clockwise
    /// about `normal` (which the caller says the surface's natural normal is near the loop).
    fn ring(&self, ring: &[(usize, bool)], normal: Vec3) -> Vec<(usize, Sense)> {
        let mut pts = Vec::new();
        for &(k, fwd) in ring {
            self.trace(k, fwd, &mut pts);
        }
        let c = pts
            .iter()
            .fold(Vec3::new(0.0, 0.0, 0.0), |s, p| s + p.to_vec())
            * (1.0 / pts.len() as f64);
        let mut area = Vec3::new(0.0, 0.0, 0.0);
        for (i, p) in pts.iter().enumerate() {
            let q = pts.get((i + 1) % pts.len()).copied().unwrap_or(*p);
            area += (p.to_vec() - c).cross(q.to_vec() - c);
        }
        let ccw = area.dot(normal) > 0.0;
        let sense = |f: bool| if f { Sense::Forward } else { Sense::Reversed };
        if ccw {
            ring.iter().map(|&(k, f)| (k, sense(f))).collect()
        } else {
            ring.iter().rev().map(|&(k, f)| (k, sense(!f))).collect()
        }
    }
}

/// A pipe sheet of round `k` as a function of `(phi, psi)` (module docs): the sheet at the
/// convex edge along `e_j` (`side` 1) or its mirror at `e_i` (`side` -1), `psi` over
/// `[lo, pi/4]`, run backwards where `back` so that the natural normal points into the
/// material (away from the balls).
struct Pipe {
    at: Point3,
    frame: (Vec3, Vec3, Vec3),
    r: f64,
    side: f64,
    lo: f64,
    back: bool,
    domain: Extent2d,
    none: Vec<f64>,
}

impl Pipe {
    fn at_f64(&self, u: f64, v: f64) -> Point3 {
        let [x, y, z] = SurfaceFn::eval(self, u, v);
        Point3::new(x, y, z)
    }
}

impl SurfaceFn<3> for Pipe {
    fn domain(&self) -> Extent2d {
        self.domain
    }

    fn breaks(&self, _axis: ParamAxis) -> &[f64] {
        &self.none
    }

    fn eval<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        let k = T::lift;
        let psi = if self.back {
            k(self.lo + QUARTER) - v
        } else {
            v
        };
        let (s, c) = u.sin_cos();
        let (sp, cp) = (psi * k(self.side)).sin_cos();
        let m = (k(2.0) * c * c + k(4.0) * s * s).sqrt();
        let w = k(core::f64::consts::FRAC_1_SQRT_2);
        let along = cp / m;
        let n = [
            -(along * c) - sp * w,
            -(along * c) + sp * w,
            -(along * k(2.0) * s),
        ];
        let r = k(self.r);
        let [n0, n1, n2] = n;
        let local = [r * c + r * n0, r * c + r * n1, r * s + r * n2];
        let (ei, ej, ek) = self.frame;
        let g = |a: usize| -> T {
            let [l0, l1, l2] = local;
            let comp = |v: Vec3| match a {
                0 => v.x,
                1 => v.y,
                _ => v.z,
            };
            let o = match a {
                0 => self.at.x,
                1 => self.at.y,
                _ => self.at.z,
            };
            k(o) + l0 * k(comp(ei)) + l1 * k(comp(ej)) + l2 * k(comp(ek))
        };
        [g(0), g(1), g(2)]
    }
}

/// The fill's faces and edges (module docs).
#[allow(clippy::too_many_lines)] // one corner's ten faces, laid out in turn
fn lay_out(
    rc: &RollingCorner,
    d: &[f64; 3],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Laid, RollingBallWhy> {
    let r = rc.r;
    let aim = NEAR * tol;
    let star = rc.triple();
    let v = rc.centre();
    let mut lay = Lay::default();
    let x: Vec<usize> = (0..3).map(|m| lay.point(rc.rail_end(m))).collect();
    let touch: Vec<usize> = (0..3).map(|m| lay.point(rc.touch(m))).collect();
    let idx = |v: &[usize], m: usize| v.get(m % 3).copied().unwrap_or_default();
    // the sharp edges' last pieces, X_m to the touch
    // on `phi`, the sheets' own parameter there (each touches the edge at `r cos phi` from the
    // vertex): a line in space, the same curve in either sheet's plane, and smooth where the
    // sheets close to their point at `X` (on its length the pcurve would go as its root)
    let sharp: Vec<usize> = (0..3)
        .map(|m| {
            let (_, _, em) = rc.frame(m);
            lay.fitted(
                |phi| rc.at + em * (r * fmath::sin_cos(phi).1),
                [0.0, QUARTER],
                [idx(&x, m), idx(&touch, m)],
                aim,
            )
        })
        .collect::<Result<_, _>>()?;
    let mut faces = Vec::with_capacity(10);
    let mut sheets = Vec::with_capacity(6);
    let mut sphere_ring = Vec::with_capacity(9);
    let mut sections = [0; 3];
    let mut springs = [[0; 2]; 3];
    let mut rails = [[0; 2]; 3];
    for k in 0..3 {
        let (ei, ej, ek) = rc.frame(k);
        let dk = d.get(k).copied().unwrap_or_default();
        // round k's two ends of its section: toward X_j (on the plane s_i = 0), toward X_i
        let p0 = lay.point(rc.point(k, [0.0, r, -dk]));
        let p1 = lay.point(rc.point(k, [r, 0.0, -dk]));
        let lo_end = lay.point(rc.trim(k, star).point);
        let hi_end = lay.point(rc.trim(k, core::f64::consts::FRAC_PI_2 - star).point);
        let (xj, xi) = (idx(&x, k + 2), idx(&x, k + 1));
        let sec = lay.arc(rc.point(k, [r, r, -dk]), ek, p0, p1)?;
        let rail0 = lay.line(p0, xj)?;
        let rail1 = lay.line(p1, xi)?;
        let trim_at = |th: f64| rc.trim(k, th).point;
        // the pipe's creases leave the rails' ends as `theta^(3/2)`: fitted on `s`,
        // `theta = s^2` from the end, along which they are smooth
        let root_star = star.sqrt();
        let crease_p = lay.fitted(|s: f64| trim_at(s * s), [0.0, root_star], [xj, lo_end], aim)?;
        let on_sphere = lay.fitted(
            trim_at,
            [star, core::f64::consts::FRAC_PI_2 - star],
            [lo_end, hi_end],
            aim,
        )?;
        let crease_m = lay.fitted(
            |s: f64| trim_at(core::f64::consts::FRAC_PI_2 - s * s),
            [-root_star, 0.0],
            [hi_end, xi],
            aim,
        )?;
        // the sheets' ends on the sphere: the great circle normal to the ellipse at V
        let normal = ek - ei - ej;
        let end_p = lay.arc(v, normal, lo_end, idx(&touch, k + 2))?;
        let end_m = lay.arc(v, normal, hi_end, idx(&touch, k + 1))?;
        if let (Some(s), Some(rl)) = (sections.get_mut(k), rails.get_mut(k)) {
            *s = sec;
            *rl = [rail0, rail1];
        }
        // the cylinder's piece, its natural normal out from its axis
        let axis_at = rc.point(k, [r, r, 0.0]);
        let out = -(ei + ej) * core::f64::consts::FRAC_1_SQRT_2;
        let frame = Frame::new(axis_at, ek, -out).ok_or(RollingBallWhy::Shape)?;
        let cyl = Cylinder::new(frame, Length::from_mm(r), Sense::Forward)
            .map_err(|_| RollingBallWhy::Shape)?;
        let ring = lay.ring(
            &[
                (sec, true),
                (rail1, true),
                (crease_m, false),
                (on_sphere, false),
                (crease_p, false),
                (rail0, false),
            ],
            out,
        );
        faces.push(SplineFace {
            surface: Surface::Cylinder(cyl),
            front: Sense::Forward,
            loops: vec![ring],
            pcurves: Vec::new(),
        });
        // the sheets: at e_j (from the crease's low end) and at e_i (from its high end)
        let ridge = |tau: f64| rc.ridge(k, tau);
        for (side, crease, end, m) in [
            (1.0, crease_p, end_p, k + 2),
            (-1.0, crease_m, end_m, k + 1),
        ] {
            let samples = 64;
            let mut least = QUARTER;
            for i in 0..=samples {
                let th = star * f64::from(i) / f64::from(samples);
                let th = if side > 0.0 {
                    th
                } else {
                    core::f64::consts::FRAC_PI_2 - th
                };
                let t = rc.trim(k, th);
                if let super::TrimBy::Pipe { tau } = t.by {
                    least = least.min(side * rc.pipe_angle(k, tau, t.point));
                }
            }
            let lo = least - (QUARTER - least) / 8.0;
            let mut pipe = Pipe {
                at: rc.at,
                frame: (ei, ej, ek),
                r,
                side,
                lo,
                back: false,
                domain: Extent2d::from_bounds(0.0, lo, QUARTER, QUARTER)
                    .ok_or(RollingBallWhy::Sheet)?,
                none: Vec::new(),
            };
            // into the material at the sheet's edge, halfway along it
            let (u, vv) = (
                QUARTER / 2.0,
                rc.edge_angle(r * fmath::sin_cos(QUARTER / 2.0).0),
            );
            let h = 1e-6;
            let su = pipe.at_f64(u + h, vv) - pipe.at_f64(u - h, vv);
            let sv = pipe.at_f64(u, vv + h) - pipe.at_f64(u, vv - h);
            let into = pipe.at_f64(u, vv) - ridge(r * fmath::sin_cos(u).0);
            pipe.back = su.cross(sv).dot(into) < 0.0;
            let net = approximate(
                &pipe,
                &SurfaceAim {
                    within: aim,
                    degrees: (3, 3),
                },
                budget,
                stop,
            )
            .map_err(|_| RollingBallWhy::Sheet)?;
            if !(net.ended == Ended::Within && net.bound.is_certified() && net.bound.value() <= aim)
            {
                return Err(RollingBallWhy::Sheet);
            }
            let edge = idx(&sharp, m);
            let ring = if side > 0.0 {
                lay.ring(&[(crease, true), (end, true), (edge, false)], into)
            } else {
                lay.ring(&[(crease, true), (edge, true), (end, false)], into)
            };
            // the pcurves of the edges that meet at X, where the sheet closes to its point
            // and no fit by the point's foot holds: in the sheet's own parameters
            let to_v = |psi: f64| if pipe.back { lo + QUARTER - psi } else { psi };
            let theta_of = |s: f64| {
                if side > 0.0 {
                    s * s
                } else {
                    core::f64::consts::FRAC_PI_2 - s * s
                }
            };
            let c_over = if side > 0.0 {
                [0.0, root_star]
            } else {
                [-root_star, 0.0]
            };
            let crease_uv = fit(
                |s| {
                    if s == 0.0 {
                        return [0.0, to_v(QUARTER)];
                    }
                    let t = rc.trim(k, theta_of(s));
                    let tau = match t.by {
                        super::TrimBy::Pipe { tau } => tau,
                        super::TrimBy::Sphere => r * core::f64::consts::FRAC_1_SQRT_2,
                    };
                    // the trim's `tau` is a flat minimum's: its point is sharp, its `tau`
                    // not; the sheet's parameters by Newton from it onto the point
                    let start = [fmath::asin(tau / r), side * rc.pipe_angle(k, tau, t.point)];
                    let [phi, psi] = foot(rc, k, side, t.point, start);
                    [phi, to_v(psi)]
                },
                c_over,
                None,
                aim,
            )?;
            let edge_uv = fit(
                |phi| [phi, to_v(rc.edge_angle(r * fmath::sin_cos(phi).0))],
                [0.0, QUARTER],
                None,
                aim,
            )?;
            let sense_of = |e: usize| {
                ring.iter()
                    .find(|u| u.0 == e)
                    .map_or(Sense::Forward, |u| u.1)
            };
            let pcurves = vec![
                SplinePcurve {
                    edge: crease,
                    sense: sense_of(crease),
                    pcurve: Curve2::Nurbs(Arc::new(crease_uv)),
                    interval: Extent1d::new(c_over[0], c_over[1]).ok_or(RollingBallWhy::Crease)?,
                },
                SplinePcurve {
                    edge,
                    sense: sense_of(edge),
                    pcurve: Curve2::Nurbs(Arc::new(edge_uv)),
                    interval: Extent1d::new(0.0, QUARTER).ok_or(RollingBallWhy::Crease)?,
                },
            ];
            sheets.push(SplineFace {
                surface: Surface::Nurbs(Arc::new(net.surface)),
                front: Sense::Forward,
                loops: vec![ring],
                pcurves,
            });
        }
        sphere_ring.push((end_m, true));
        sphere_ring.push((on_sphere, false));
        sphere_ring.push((end_p, false));
    }
    for (k, s) in springs.iter_mut().enumerate() {
        // spring k: round k's rail to X_{k+2}, then round k+1's from there
        let [a, _] = rails.get(k).copied().unwrap_or_default();
        let [_, b] = rails.get((k + 1) % 3).copied().unwrap_or_default();
        *s = [a, b];
    }
    // the sphere about V, its seam and poles away from the patch
    let c = (rc.at - v) * (1.0 / (rc.at - v).length());
    let [e0, e1, _] = rc.axes;
    let frame = Frame::new(v, e0 - e1, -c).ok_or(RollingBallWhy::Shape)?;
    let sphere = Sphere::new(frame, Length::from_mm(r), Sense::Forward)
        .map_err(|_| RollingBallWhy::Shape)?;
    let ring = sphere_loop(&lay, &sphere_ring, c);
    faces.extend(sheets);
    faces.push(SplineFace {
        surface: Surface::Sphere(sphere),
        front: Sense::Forward,
        loops: vec![ring],
        pcurves: Vec::new(),
    });
    Ok(Laid {
        body: SplineBody {
            points: lay.points,
            edges: lay.edges,
            collapsed: Vec::new(),
            faces,
            kind: BodyKind::Sheet,
        },
        sections,
        springs,
    })
}

/// The sphere's loop: the pieces chained end to start (each piece's sense found from its
/// neighbour), run counter-clockwise about `c`, the way from `V` to the patch: the sphere's
/// natural normal there, into the material.
fn sphere_loop(lay: &Lay, pieces: &[(usize, bool)], c: Vec3) -> Vec<(usize, Sense)> {
    let ends = |k: usize| lay.edges.get(k).map_or([0, 0], |e| e.ends);
    let mut ring: Vec<(usize, bool)> = Vec::with_capacity(pieces.len());
    let mut at = None;
    for &(k, _) in pieces {
        let [a, b] = ends(k);
        let fwd = match at {
            None => {
                let next = pieces.get(1).map_or(0, |p| p.0);
                let [na, nb] = ends(next);
                b == na || b == nb
            }
            Some(p) => a == p,
        };
        at = Some(if fwd { b } else { a });
        ring.push((k, fwd));
    }
    lay.ring(&ring, c)
}
