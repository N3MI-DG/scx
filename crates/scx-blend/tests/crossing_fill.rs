// Written for solidcorex. Apache-2.0.
//! The n-sided fills of the crossings of convex ridges, read off the finished body (row
//! `PF5994`, t2 1221zzTZ): that each touches nothing but its rounds and faces along its rim
//! ([`clear`]), which the Full check leaves undecided (row `PF6440`), and how smoothly each
//! bends ([`shape`]).
//!
//! **Clearance.** `c` the crossing's vertex, `d` the sum of the outward normals of its eight
//! faces, `R` the farthest control point of the fill's sixteen nets from `c` (all weights
//! positive, so the fill lies in the ball `B(c, R)`):
//!
//! 1. *Itself.* Every net's normal is proved within a quarter turn of `d` (or of `-d`), and
//!    the fill's rim, the body's edges, runs once round `c` seen along `d`, turning one way:
//!    the fill maps one to one onto the inside of its rim's shadow `J`, a region every ray
//!    from `c` leaves once.
//! 2. *Its rounds.* A round lies past the plane square to its axis `a` where it ends,
//!    `a (p - c) >= s`, inside the wedge about its axis its arc spans, and past its arc's chord
//!    plane. Each of the fill's nets is halved until every piece's control points are all
//!    short of one of these four planes, by more than a coincidence, or (on the two faces the
//!    arc bounds) at `s` or short of it: there they meet on the arc alone. The first plane
//!    alone does not do: far to the side of the round the fill runs past it, 0.0031 mm at the
//!    hub and 0.51 mm on the nets beside, r 1.
//! 3. *Its faces.* A plane through `c` with its spring, from `P` to `Q`. In `B(c, R)` the face
//!    has no boundary but the spring and its two rails: there it lies past both rails' lines,
//!    and on a ray from `c` between `P` and `Q` past the spring, so out of `J`. Each net is
//!    halved until every piece is off the face's plane, or short of one rail's line, or (seen
//!    along `d`) between the rays to `P` and `Q`, where the fill is inside `J`; or is within
//!    a hair of `P` or `Q`, corners they share: a point outside the ray to `P` and `x` from `P`
//!    is short of the rail by `x sin t`, `t` the ray's angle to the rail, so the rail's margin
//!    parts it once `x` is past margin over `sin t`; twice that is the hair. They meet on the
//!    spring alone.
//! 4. *All else* is farther than `R` from `c`.
//!
//! 1 to 3 are read on nets (hulls) and lines, but for the rim's turning (its edges at 65
//! points each) and distances to curved faces in 4 (a grid of points, less its spacing).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeSet;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_check::Undecided;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

/// Two points taken for one: the body's coincidence at this size.
const SAME: f64 = 1e-7;

/// The undecided pairs of a Full check by what they are, each kind shown clear by the step of
/// the module docs named.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Pairs {
    /// Two faces of one fill (step 1).
    pub one_fill: usize,
    /// A fill's face and a round it ends on (step 2).
    pub round: usize,
    /// A fill's face and a plane face it ends on (step 3).
    pub face: usize,
    /// A fill's face and a face farther than its reach, another fill's included (step 4).
    pub apart: usize,
}

/// One crossing's fill.
pub struct Fill {
    /// The crossing's vertex.
    pub at: Point3,
    /// The sum of the outward normals of its eight faces, unit.
    pub up: Vec3,
    /// Its sixteen faces.
    pub faces: Vec<FaceId>,
}

fn surface(x: &Brep, f: FaceId) -> &Surface {
    x.face(f).unwrap().surface()
}

/// A Bezier piece: its degrees and homogeneous control points, `u` outer.
struct Piece {
    degrees: (usize, usize),
    net: Vec<[f64; 4]>,
}

impl Piece {
    fn hull(&self) -> Vec<Point3> {
        self.net
            .iter()
            .map(|h| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]))
            .collect()
    }

    /// Its two halves in `u` or `v` (de Casteljau at the middle).
    fn halves(&self, in_u: bool) -> [Self; 2] {
        let (p, q) = self.degrees;
        let (n, m) = if in_u { (p, q) } else { (q, p) };
        let id = |i: usize, j: usize| {
            if in_u {
                i * (q + 1) + j
            } else {
                j * (q + 1) + i
            }
        };
        let (mut lo, mut hi) = (self.net.clone(), self.net.clone());
        for j in 0..=m {
            let mut row: Vec<[f64; 4]> = (0..=n).map(|i| self.net[id(i, j)]).collect();
            for k in 0..=n {
                lo[id(k, j)] = row[0];
                hi[id(n - k, j)] = row[n - k];
                for i in 0..n - k {
                    let (a, b) = (row[i], row[i + 1]);
                    row[i] = std::array::from_fn(|d| 0.5 * (a[d] + b[d]));
                }
            }
        }
        [lo, hi].map(|net| Self {
            degrees: self.degrees,
            net,
        })
    }
}

/// Face `f`'s Bezier pieces, all weights positive: each piece lies in its points' hull.
fn pieces(x: &Brep, f: FaceId) -> Vec<Piece> {
    let Surface::Nurbs(n) = surface(x, f) else {
        panic!("a fill's face is no net");
    };
    scx_nurbs_surface::bezier::patches(n)
        .into_iter()
        .map(|b| {
            let net: Vec<[f64; 4]> = b.net.iter().map(|h| h.0).collect();
            assert!(net.iter().all(|h| h[3] > 0.0), "a weight not positive");
            Piece {
                degrees: b.degrees,
                net,
            }
        })
        .collect()
}

/// Whether every point of face `f` is `clear`, a test that holds for a piece where it holds
/// for its control points, or within its distance of one of `corners`: its pieces halved
/// until each is, to the size of a coincidence.
fn all_clear(
    x: &Brep,
    f: FaceId,
    corners: &[(Point3, f64)],
    clear: &dyn Fn(&[Point3]) -> bool,
) -> Result<(), Point3> {
    let mut stack = pieces(x, f);
    while let Some(piece) = stack.pop() {
        let hull = piece.hull();
        let within = |(c, near): &(Point3, f64)| hull.iter().all(|p| (*p - *c).length() <= *near);
        if clear(&hull) || corners.iter().any(within) {
            continue;
        }
        if hull.iter().all(|p| (*p - hull[0]).length() <= SAME) {
            return Err(hull[0]);
        }
        for half in piece.halves(true) {
            stack.extend(half.halves(false));
        }
    }
    Ok(())
}

/// The control points of face `f`'s net, all weights positive.
fn net(x: &Brep, f: FaceId) -> Vec<Point3> {
    let Surface::Nurbs(n) = surface(x, f) else {
        panic!("a fill's face is no net");
    };
    if let Some(w) = n.weights() {
        assert!(w.points().iter().all(|w| *w > 0.0), "a weight not positive");
    }
    n.points()
        .points()
        .iter()
        .map(|&p| Point3::from_array(p))
        .collect()
}

/// `n + 1` points along edge `e`.
fn along(x: &Brep, e: EdgeId, n: usize) -> Vec<Point3> {
    let EdgeShape::Curve { curve, interval } = x.edge(e).unwrap().shape() else {
        panic!("a collapsed edge");
    };
    let (lo, hi) = (interval.min(), interval.max());
    (0..=n)
        .map(|k| curve.point(lo + (hi - lo) * k as f64 / n as f64))
        .collect()
}

/// The fills of `x` at the crossings `at` (each with the outward normals of its faces).
pub fn fills(x: &Brep, at: &[(Point3, Vec<Vec3>)]) -> Vec<Fill> {
    let mut out: Vec<Fill> = at
        .iter()
        .map(|(c, ns)| {
            let up = ns.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, n| s + *n);
            Fill {
                at: *c,
                up: up * (1.0 / up.length()),
                faces: Vec::new(),
            }
        })
        .collect();
    for f in x.faces() {
        if !matches!(f.surface(), Surface::Nurbs(_)) {
            continue;
        }
        let p = x.vertex(f.uses().next().unwrap().start().id()).unwrap();
        let near = |k: &usize| (at[*k].0 - p.point()).length();
        let k = (0..at.len())
            .min_by(|j, k| near(j).total_cmp(&near(k)))
            .unwrap();
        out[k].faces.push(f.id());
    }
    out
}

/// The least distance from `c` to edge `e`: a line's exactly, another's from 65 points less
/// the widest step between two.
fn edge_gap(x: &Brep, e: EdgeId, c: Point3) -> f64 {
    let pts = along(x, e, 64);
    let to = |a: Point3, b: Point3| {
        let e = b - a;
        let t = ((c - a).dot(e) / e.dot(e)).clamp(0.0, 1.0);
        (c - (a + e * t)).length()
    };
    let (a, b) = (pts[0], pts[64]);
    let line = matches!(
        x.edge(e).unwrap().shape(),
        EdgeShape::Curve {
            curve: scx_curve::Curve::Line(_),
            ..
        }
    );
    if line {
        return to(a, b);
    }
    let step = pts
        .windows(2)
        .map(|w| (w[1] - w[0]).length())
        .fold(0.0, f64::max);
    pts.iter()
        .map(|p| (*p - c).length())
        .fold(f64::INFINITY, f64::min)
        - step
}

/// A lower bound of the distance from `c` to face `f`.
fn face_gap(x: &Brep, f: FaceId, c: Point3) -> f64 {
    let face = x.face(f).unwrap();
    if let Surface::Plane(p) = face.surface() {
        let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
        let h = (p.point(Point2::new(0.0, 0.0)) - c).dot(n);
        let foot = c + n * h;
        let rim = face
            .uses()
            .map(|u| edge_gap(x, u.edge().id(), c))
            .fold(f64::INFINITY, f64::min);
        // the foot inside the face: its boundary winds about it
        let mut turn = 0.0;
        for u in face.uses() {
            let mut pts = along(x, u.edge().id(), 64);
            let from = x.vertex(u.start().id()).unwrap().point();
            if (pts[0] - from).length() > (pts[64] - from).length() {
                pts.reverse();
            }
            for w in pts.windows(2) {
                let (a, b) = (w[0] - foot, w[1] - foot);
                turn += fmath::atan2(a.cross(b).dot(n), a.dot(b));
            }
        }
        return if turn.abs() > 1.0 {
            h.abs().min(rim)
        } else {
            rim
        };
    }
    let uv = face.uv_box().unwrap();
    let (lo, hi) = (uv.min(), uv.max());
    let grid: Vec<Vec<Point3>> = (0..=48)
        .map(|i| {
            (0..=48)
                .map(|j| {
                    face.surface().point(Point2::new(
                        lo.x + (hi.x - lo.x) * f64::from(i) / 48.0,
                        lo.y + (hi.y - lo.y) * f64::from(j) / 48.0,
                    ))
                })
                .collect()
        })
        .collect();
    let mut step = 0.0f64;
    let mut least = f64::INFINITY;
    for i in 0..=48 {
        for j in 0..=48 {
            let p = grid[i][j];
            least = least.min((p - c).length());
            if i < 48 && j < 48 {
                step = step
                    .max((grid[i + 1][j + 1] - p).length())
                    .max((grid[i + 1][j] - grid[i][j + 1]).length());
            }
        }
    }
    least - step
}

/// Every fill of `x` clear of itself, its neighbours and the rest of the body (module docs),
/// and each pair of `undecided`, what Full checks left open, one of the kinds shown clear:
/// for each check its pairs by kind.
pub fn clear(x: &Brep, fills: &[Fill], undecided: &[Vec<Undecided>]) -> Vec<Pairs> {
    let mut beside: Vec<BTreeSet<FaceId>> = Vec::new();
    for fill in fills {
        let c = fill.at;
        let own: BTreeSet<FaceId> = fill.faces.iter().copied().collect();
        assert_eq!(own.len(), 16, "the faces of a fill");
        let nets: Vec<(FaceId, Vec<Point3>)> = fill.faces.iter().map(|&f| (f, net(x, f))).collect();
        let reach = nets
            .iter()
            .flat_map(|(_, n)| n)
            .map(|p| (*p - c).length())
            .fold(0.0, f64::max);
        // the rim: each edge with its fill's face and the face beside it
        let rim: Vec<(EdgeId, FaceId, FaceId)> = x
            .edges()
            .filter_map(|e| {
                let f: Vec<FaceId> = e.fins().map(|f| f.face).collect();
                match (own.contains(&f[0]), own.contains(&f[1])) {
                    (true, false) => Some((e.id(), f[0], f[1])),
                    (false, true) => Some((e.id(), f[1], f[0])),
                    _ => None,
                }
            })
            .collect();
        assert_eq!(rim.len(), 32, "two edges a side");
        let near: BTreeSet<FaceId> = rim.iter().map(|r| r.2).collect();

        // 1: itself
        let mut ways = BTreeSet::new();
        for &f in &fill.faces {
            let uv = x.face(f).unwrap().uv_box().unwrap();
            let [lo, hi] = surface(x, f)
                .normal_angle_over(
                    uv,
                    fill.up,
                    &mut |_| false,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .unwrap();
            let quarter = core::f64::consts::FRAC_PI_2;
            assert!(hi < quarter || lo > quarter, "normals from {lo} to {hi}");
            ways.insert(hi < quarter);
        }
        assert_eq!(ways.len(), 1, "every face one way");
        let angle = |a: Point3, b: Point3| {
            let flat = |p: Point3| (p - c) - fill.up * (p - c).dot(fill.up);
            let (a, b) = (flat(a), flat(b));
            fmath::atan2(a.cross(b).dot(fill.up), a.dot(b))
        };
        let mut whole = 0.0;
        for r in &rim {
            let pts = along(x, r.0, 64);
            let steps: Vec<f64> = pts.windows(2).map(|w| angle(w[0], w[1])).collect();
            assert!(
                steps.iter().all(|s| *s > 0.0) || steps.iter().all(|s| *s < 0.0),
                "a side turns back about its vertex"
            );
            whole += steps.iter().sum::<f64>().abs();
        }
        assert!(
            (whole - core::f64::consts::TAU).abs() <= 1e-6,
            "the rim turns {whole}"
        );

        // 2: its rounds
        let (mut rounds, mut planes) = (0, 0);
        for &g in &near {
            let ends: Vec<_> = rim.iter().filter(|r| r.2 == g).collect();
            assert_eq!(ends.len(), 2, "a side's two edges on one face");
            let Surface::Cylinder(cyl) = surface(x, g) else {
                continue;
            };
            rounds += 1;
            let z = cyl.frame().z().as_vec();
            let arc: Vec<Point3> = ends.iter().flat_map(|r| along(x, r.0, 64)).collect();
            let a = if (arc[0] - c).dot(z) > 0.0 {
                z
            } else {
                z * -1.0
            };
            let s = (arc[0] - c).dot(a);
            let at = |p: Point3| (p - c).dot(a) - s;
            assert!(arc.iter().all(|p| at(*p).abs() <= SAME), "the arc's plane");
            // the wedge the arc spans about the axis, its middle and its two sides
            let o = cyl.frame().origin();
            let r = cyl.radius().mm();
            let out = |p: Point3| (p - o) - z * (p - o).dot(z);
            let sum = arc
                .iter()
                .fold(Vec3::new(0.0, 0.0, 0.0), |m, p| m + out(*p));
            let mid = sum * (1.0 / sum.length());
            let side = z.cross(mid);
            let half = arc
                .iter()
                .map(|p| fmath::atan2(out(*p).dot(side).abs(), out(*p).dot(mid)))
                .fold(0.0, f64::max);
            assert!(half < core::f64::consts::FRAC_PI_2, "a round past a half");
            let (sin, cos) = (fmath::sin(half), fmath::cos(half));
            // past each of these planes (positive) lies the round
            let planes: [&dyn Fn(Point3) -> f64; 4] = [
                &at,
                &|p| out(p).dot(mid) - r * cos,
                &|p| out(p).dot(mid) * sin - out(p).dot(side) * cos,
                &|p| out(p).dot(mid) * sin + out(p).dot(side) * cos,
            ];
            for u in x.face(g).unwrap().uses() {
                for p in along(x, u.edge().id(), 64) {
                    assert!(
                        planes.iter().all(|h| h(p) >= -SAME),
                        "a round out of its wedge"
                    );
                }
            }
            for &f in &fill.faces {
                let owns = ends.iter().any(|r| r.1 == f);
                let clear = |hull: &[Point3]| {
                    planes
                        .iter()
                        .any(|h| hull.iter().all(|p| h(*p) < -2.0 * SAME))
                        || owns && hull.iter().all(|p| at(*p) <= SAME)
                };
                if let Err(p) = all_clear(x, f, &[], &clear) {
                    panic!("a fill's face {f:?} not clear of its round {g:?} at {p:?}");
                }
            }
        }

        // 3: its faces
        for &g in &near {
            let Surface::Plane(p) = surface(x, g) else {
                continue;
            };
            planes += 1;
            let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
            // the vertex of a join closed within tolerance stands a hair off its planes
            let lift = (p.point(Point2::new(0.0, 0.0)) - c).dot(n);
            assert!(lift.abs() <= 1e-4, "a face beside the fill off its vertex");
            let mut rails = Vec::new();
            for u in x.face(g).unwrap().uses() {
                let e = u.edge();
                let on_rounds = e.fins().any(|f| {
                    near.contains(&f.face) && matches!(surface(x, f.face), Surface::Cylinder(_))
                });
                if on_rounds {
                    rails.push(along(x, e.id(), 1));
                    continue;
                }
                if rim.iter().any(|r| r.0 == e.id()) {
                    continue;
                }
                let gap = edge_gap(x, e.id(), c);
                assert!(
                    gap > reach,
                    "a face's far edge {gap} from the vertex, within {reach}"
                );
            }
            // each rail's line, away from the vertex along the face
            assert_eq!(rails.len(), 2, "the rails on a face");
            let lines: Vec<(Vec3, f64)> = rails
                .iter()
                .map(|l| {
                    let t = l[1] - l[0];
                    let m = n.cross(t) * (1.0 / t.length());
                    let d = (l[0] - c).dot(m);
                    if d > 0.0 { (m, d) } else { (m * -1.0, -d) }
                })
                .collect();
            // the spring's ends, and the planes through them, the vertex and the axis
            let ends: Vec<Point3> = rim
                .iter()
                .filter(|r| r.2 == g)
                .flat_map(|r| along(x, r.0, 1))
                .collect();
            assert_eq!(ends.len(), 4, "a spring's two halves");
            let shared = |p: &Point3| ends.iter().filter(|q| (**q - *p).length() <= SAME).count();
            let ends: Vec<Point3> = ends.iter().copied().filter(|p| shared(p) == 1).collect();
            assert_eq!(ends.len(), 2, "a spring's ends");
            let rays: Vec<Vec3> = [(0, 1), (1, 0)]
                .iter()
                .map(|&(i, j)| {
                    let m = fill.up.cross(ends[i] - c);
                    let m = m * (1.0 / m.length());
                    if m.dot(ends[j] - c) > 0.0 {
                        m
                    } else {
                        m * -1.0
                    }
                })
                .collect();
            // the hair about each end: twice the rail's margin over the sine of the ray's angle
            // to the rail that ends there (module docs)
            let corners: Vec<(Point3, f64)> = ends
                .iter()
                .map(|&p| {
                    let past = |&(m, d): &(Vec3, f64)| ((p - c).dot(m) - d).abs();
                    let (m, d) = *lines
                        .iter()
                        .min_by(|a, b| past(a).total_cmp(&past(b)))
                        .unwrap();
                    let sin = d / (p - c).length();
                    assert!(
                        past(&(m, d)) <= SAME && sin > 0.1,
                        "a spring's end off its rail"
                    );
                    (p, 2.0 * (2.0 * SAME) / sin)
                })
                .collect();
            let off = |p: Point3| (p - c).dot(n);
            for &f in &fill.faces {
                let clear = |hull: &[Point3]| {
                    let all = |h: &dyn Fn(Point3) -> bool| hull.iter().all(|p| h(*p));
                    all(&|p| off(p) - lift > 2.0 * SAME)
                        || all(&|p| off(p) - lift < -2.0 * SAME)
                        || lines
                            .iter()
                            .any(|(m, d)| all(&|p| (p - c).dot(*m) - d < -2.0 * SAME))
                        || all(&|p| rays.iter().all(|m| (p - c).dot(*m) >= 0.0))
                };
                if let Err(p) = all_clear(x, f, &corners, &clear) {
                    panic!("a fill's face {f:?} not clear of the face {g:?} at {p:?}");
                }
            }
        }
        assert_eq!((rounds, planes), (8, 8), "the faces beside a fill");

        // 4: all else
        for f in x.faces().map(scx_brep::Face::id) {
            if own.contains(&f) || near.contains(&f) {
                continue;
            }
            let gap = face_gap(x, f, c);
            assert!(gap > reach, "a face {gap} from the vertex, within {reach}");
        }
        beside.push(near);
    }
    undecided
        .iter()
        .map(|u| sorted(x, fills, &beside, u))
        .collect()
}

/// `undecided` by kind, `beside` the faces beside each fill; fails on any of no kind.
fn sorted(x: &Brep, fills: &[Fill], beside: &[BTreeSet<FaceId>], undecided: &[Undecided]) -> Pairs {
    let mut pairs = Pairs::default();
    for u in undecided {
        let Undecided::SsiRefused { a, b, .. } = u else {
            panic!("undecided {u:?}");
        };
        let of = |f: &FaceId| fills.iter().position(|x| x.faces.contains(f));
        let (k, other) = match (of(a), of(b)) {
            (Some(j), Some(k)) if j == k => {
                pairs.one_fill += 1;
                continue;
            }
            (Some(k), _) => (k, *b),
            (None, Some(k)) => (k, *a),
            (None, None) => panic!("undecided off the fills: {u:?}"),
        };
        if !beside[k].contains(&other) {
            pairs.apart += 1;
        } else if matches!(surface(x, other), Surface::Plane(_)) {
            pairs.face += 1;
        } else {
            pairs.round += 1;
        }
    }
    pairs
}

/// How a crossing's fill bends: over its sixteen spokes (the inner sides, from the middle of
/// each side of the rim to the hub), at 64 stations from the rim to 1/64 short of the hub.
#[derive(Debug, Clone, Copy, Default)]
pub struct Bend {
    /// The most the fill's normal turns to and fro past what it need, rad: along the section
    /// square to a spoke, from one neighbouring spoke to the next, the turning in all less the
    /// net turn. A spoke from a round's arc is crossed by one bend, taken whole; one from a
    /// spring lies between a round over and a round under, each half taken alone.
    pub excess: f64,
    /// The most times the normal turns back in one such stretch, by more than [`ANGLE`].
    pub back: usize,
    /// The greatest jump in normal curvature across a spoke, times the radius.
    pub spoke_jump: f64,
    /// The same across the rim, against the round's or the face's zero curvature there.
    pub rim_jump: f64,
}

/// An angle under which a turn is not told from rounding, rad.
const ANGLE: f64 = 1e-6;

/// The partials of net `s` at `(u, v)`, from inside the unit square: `S, Su, Sv, Suu, Suv, Svv`.
fn jet(s: &Surface, u: f64, v: f64) -> (Point3, [Vec3; 5]) {
    let side = |t: f64| {
        if t >= 1.0 {
            Approach::Below
        } else {
            Approach::Above
        }
    };
    let uv = Point2::new(u, v);
    let j = s.jet::<2>(uv, [side(u), side(v)]);
    let g = |a, b| j.get(a, b).unwrap();
    (s.point(uv), [g(1, 0), g(0, 1), g(2, 0), g(1, 1), g(0, 2)])
}

/// The normal curvature of the net at a jet along the unit tangent `x`, about `n`.
fn across([su, sv, suu, suv, svv]: [Vec3; 5], x: Vec3, n: Vec3) -> f64 {
    let m = su.cross(sv);
    let l = m.dot(m);
    let a = x.cross(sv).dot(m) / l;
    let b = su.cross(x).dot(m) / l;
    (suu * (a * a) + suv * (2.0 * a * b) + svv * (b * b)).dot(n)
}

/// The section of net `s` from `(u, v)` by the plane through its point there square to `t`,
/// towards `x`, `n` its normal: the angle of its tangent from `x` towards `n` at every step
/// of `h`, to where it leaves the net.
fn section(s: &Surface, (mut u, mut v): (f64, f64), [t, x, n]: [Vec3; 3], h: f64) -> Vec<f64> {
    let (p, _) = jet(s, u, v);
    let mut out = Vec::new();
    for k in 0.. {
        let goal = f64::from(k) * h;
        for _ in 0..30 {
            let (q, [su, sv, ..]) = jet(s, u, v);
            let (e, f) = ((q - p).dot(x) - goal, (q - p).dot(t));
            let det = su.dot(x) * sv.dot(t) - sv.dot(x) * su.dot(t);
            let du = (e * sv.dot(t) - f * sv.dot(x)) / det;
            let dv = (f * su.dot(x) - e * su.dot(t)) / det;
            (u, v) = ((u - du).clamp(-0.1, 1.1), (v - dv).clamp(-0.1, 1.1));
            if !(0.0..=1.0).contains(&u) || !(0.0..=1.0).contains(&v) {
                // rounding at the start's own side is held to it; past a side by more, left
                if u.min(v) < -1e-9 || u.max(v) > 1.0 + 1e-9 {
                    return out;
                }
                (u, v) = (u.clamp(0.0, 1.0), v.clamp(0.0, 1.0));
            }
            if e.abs().max(f.abs()) <= 1e-12 {
                break;
            }
        }
        let (_, [su, sv, ..]) = jet(s, u, v);
        let dir = su * sv.dot(t) - sv * su.dot(t);
        let dir = if dir.dot(x) > 0.0 { dir } else { dir * -1.0 };
        out.push(fmath::atan2(dir.dot(n), dir.dot(x)));
    }
    out
}

/// The turning of `angles` in all less their net turn, and how often it turns back by more
/// than [`ANGLE`].
fn to_and_fro(angles: &[f64]) -> (f64, usize) {
    let all: f64 = angles.windows(2).map(|w| (w[1] - w[0]).abs()).sum();
    let net = (angles[angles.len() - 1] - angles[0]).abs();
    let (mut far, mut way, mut back) = (angles[0], 0.0, 0);
    for &a in angles {
        let d = a - far;
        if way == 0.0 {
            if d.abs() > ANGLE {
                (far, way) = (a, d.signum());
            }
        } else if d * way > 0.0 {
            far = a;
        } else if d.abs() > ANGLE {
            (far, way) = (a, -way);
            back += 1;
        }
    }
    (all - net, back)
}

/// How `fill` of `x`, its rounds of radius `r`, bends.
pub fn shape(x: &Brep, fill: &Fill, r: f64) -> Bend {
    let nets: Vec<&Surface> = fill.faces.iter().map(|&f| surface(x, f)).collect();
    let mut out = Bend::default();
    for this in &nets {
        // its side u = 0 is the spoke, from the rim (v 0) to the hub; the net before has it
        // at v = 1, run back
        let (m, _) = jet(this, 0.0, 0.0);
        let before = nets
            .iter()
            .find(|b| (jet(b, 1.0, 1.0).0 - m).length() <= 1e-6)
            .unwrap();
        // by what the body has beside the rim there, not by distances: a vertex of a join closed
        // within tolerance stands off its faces
        let sprung = x.edges().any(|e| {
            let f: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            let own = f.iter().filter(|f| fill.faces.contains(f)).count();
            let plane = |f: &FaceId| matches!(surface(x, *f), Surface::Plane(_));
            let at_m = |v: &VertexId| (x.vertex(*v).unwrap().point() - m).length() <= 1e-6;
            own == 1 && f.iter().any(plane) && e.ends().iter().any(at_m)
        });
        let up = |su: Vec3, sv: Vec3| {
            let n = su.cross(sv);
            let n = n * (1.0 / n.length());
            if n.dot(fill.up) > 0.0 { n } else { n * -1.0 }
        };
        for k in 0..64 {
            let t = f64::from(k) / 64.0;
            let (p, here) = jet(this, 0.0, t);
            let (q, there) = jet(before, 1.0 - t, 1.0);
            assert!((p - q).length() <= 1e-9, "a spoke of two curves");
            let n = up(here[0], here[1]);
            let along = here[1] * (1.0 / here[1].length());
            let across_it = along.cross(n);
            let into = if here[0].dot(across_it) > 0.0 {
                across_it
            } else {
                across_it * -1.0
            };
            let jump = across(here, into, n) - across(there, into, up(there[0], there[1]));
            out.spoke_jump = out.spoke_jump.max(r * jump.abs());
            let h = 0.0025 * r;
            let ahead = section(this, (0.0, t), [along, into, n], h);
            // seen the other way the tangent's angle changes sign
            let back: Vec<f64> = section(before, (1.0 - t, 1.0), [along, into * -1.0, n], h)
                .into_iter()
                .map(|a| -a)
                .collect();
            let stretches = if sprung {
                vec![back, ahead]
            } else {
                vec![back.into_iter().rev().chain(ahead).collect()]
            };
            for s in stretches.iter().filter(|s| s.len() > 1) {
                let (excess, turns) = to_and_fro(s);
                out.excess = out.excess.max(excess);
                out.back = out.back.max(turns);
            }
            // the rim: this net's rows at v = 0 and u = 1
            for (u, v, along_v) in [(t, 0.0, false), (1.0, t, true)] {
                let (_, j) = jet(this, u, v);
                let n = up(j[0], j[1]);
                let run = if along_v { j[1] } else { j[0] };
                let square = run.cross(n);
                let k = across(j, square * (1.0 / square.length()), n);
                out.rim_jump = out.rim_jump.max(r * k.abs());
            }
        }
    }
    out
}

/// The measure of a bend against closed forms: the sheet `(u, 4 v + k u, z(u))` with
/// `z = a (u^3 - 3/2 u^2 + u/2)`, whose section square to `y` turns from `atan(a/2)` down to
/// `-atan(a/4)` at the middle and back: `2 (atan(a/2) + atan(a/4))` to and fro, once, its net
/// turn none, whether its parameter lines run square to `y` or not (`k`). A section that runs
/// out of the net at the middle has only turned one way.
#[test]
fn a_bend_s_excess_is_its_closed_form() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let sheet = |a: f64, k: f64| {
        let z = [0.0, a / 6.0, -a / 6.0, 0.0];
        let points = (0..4)
            .flat_map(|i| {
                let u = i as f64 / 3.0;
                [[u, k * u, z[i]], [u, 4.0 + k * u, z[i]]]
            })
            .collect();
        let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), None).unwrap();
        Surface::Nurbs(std::sync::Arc::new(net))
    };
    let axes = [
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    for a in [0.1, 1.0, 4.0] {
        let turn = fmath::atan(a / 2.0) + fmath::atan(a / 4.0);
        for k in [0.0, 1.0, -1.0] {
            let (excess, back) = to_and_fro(&section(&sheet(a, k), (0.0, 0.5), axes, 0.001));
            assert!(
                (excess - 2.0 * turn).abs() <= 1e-2 * turn && back == 1,
                "a {a} k {k}: {excess} against {}, back {back}",
                2.0 * turn
            );
        }
        // out at v 1 where 0.875 + u / 4 = 1, the middle
        let cut = section(&sheet(a, -1.0), (0.0, 0.875), axes, 0.001);
        let (excess, back) = to_and_fro(&cut);
        assert!(excess <= 1e-9 && back == 0, "a {a}: {excess}, back {back}");
        let net = cut[0] - cut[cut.len() - 1];
        assert!((net - turn).abs() <= 1e-2 * turn, "{net} against {turn}");
    }
}
