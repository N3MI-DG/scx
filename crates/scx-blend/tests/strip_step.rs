// Written for solidcorex. Apache-2.0.
//! The pin's `strip_step` tests (#31876, `solidcore-ops` `tests/tangent_rollover.rs`): a stepped block whose side is a wall plane, a cylindrical strip tangent to it and
//! a slanted plane tangent to the strip. Names: E the end face, S the step face (the edge S/E
//! stays sharp); the side from the top down is W (the wall), the strip (split at one height
//! into U and L, or one face on the unsplit parts) and P (the slanted plane). W|U and L|P are
//! tangent lines. Chain B is the edges S/W and S/U (its end face is E), chain A the edges E/L
//! and E/P (its end face is S). The body is the union of a lower and an upper block, each a YZ
//! profile's prism cut by an XZ outline's prism; the side opposite the convex one is the same
//! profile moved 24 along -y, where the strip is a cove.
//!
//! Every expected volume and vertex is the definition's, `Body ∩ Open_r(K)` (no ball of the
//! round crosses a face of the body), worked out outside the kernel by the pin's tests:
//! closed-form vertices, and volumes by an exact section integral with an error bound of 5e-8.
//! Past chain B's event the round's side rail crosses the smooth edge L|P onto the slanted
//! plane before its end on E; the pin builds it there since #31876 (`support_plan`,
//! `p5/planned`), as the faces its balls touch.
//!
//! Not portable: the pin's `a_planned_end_s_pieces_are_built_by_the_single_solver_entry_as_
//! by_the_executive` compares two entries of the pin's fillet session (`FilletSession`), which
//! scx does not have (one blend entry).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, TurnChoice, blend_with};
use scx_bodyq::{PointClass, classify_point, face_surface};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, RegionId, UvSide};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p3(q: [f64; 3]) -> Point3 {
    Point3::new(q[0], q[1], q[2])
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

#[derive(Clone, Copy)]
struct Part {
    unsplit: bool,
    /// The wall W is y = `y_w`.
    y_w: f64,
    /// The strip's axis runs along x through (`y_w - rs`, `z_c`); `rs` its radius.
    z_c: f64,
    rs: f64,
    /// P's outward normal is (0, `cos_t`, -`sin_t`).
    sin_t: f64,
    cos_t: f64,
    z_bot: f64,
    z_split: f64,
    z_top: f64,
    z_hi: f64,
    lower_xz: &'static [[f64; 2]],
    upper_xz: &'static [[f64; 2]],
    whole_xz: &'static [[f64; 2]],
    /// E is `e[0] x + e[1] z = e[2]`, S is `s[0] x + s[1] z = s[2]`; the body is below both.
    e: [f64; 3],
    s: [f64; 3],
    v0: f64,
}

/// The cove side is the convex one moved this far along -y.
const SHIFT: f64 = 24.0;

const OWN1: Part = Part {
    unsplit: false,
    y_w: 20.5,
    z_c: 32.5,
    rs: 6.5,
    sin_t: 5.0 / 13.0,
    cos_t: 12.0 / 13.0,
    z_bot: 6.0,
    z_split: 31.0,
    z_top: 36.0,
    z_hi: 56.0,
    lower_xz: &[[-15.0, 6.0], [15.0, 6.0], [15.0, 31.0], [-15.0, 31.0]],
    upper_xz: &[
        [-10.0, 31.0],
        [15.0, 31.0],
        [10.0, 36.0],
        [10.0, 56.0],
        [-10.0, 56.0],
    ],
    whole_xz: &[
        [-15.0, 6.0],
        [15.0, 6.0],
        [15.0, 31.0],
        [10.0, 36.0],
        [10.0, 56.0],
        [-10.0, 56.0],
        [-10.0, 31.0],
        [-15.0, 31.0],
    ],
    e: [1.0, 0.0, 15.0],
    s: [1.0, 1.0, 46.0],
    v0: 30300.0,
};

const OWN2: Part = Part {
    unsplit: false,
    y_w: 21.0,
    z_c: 30.0,
    rs: 5.0,
    sin_t: 0.6,
    cos_t: 0.8,
    z_bot: 11.0,
    z_split: 29.0,
    z_top: 35.0,
    z_hi: 50.0,
    lower_xz: &[[-16.0, 11.0], [23.5, 11.0], [16.0, 29.0], [-16.0, 29.0]],
    upper_xz: &[
        [-8.0, 29.0],
        [16.0, 29.0],
        [8.0, 35.0],
        [8.0, 50.0],
        [-8.0, 50.0],
    ],
    whole_xz: &[
        [-16.0, 11.0],
        [23.5, 11.0],
        [16.0, 29.0],
        [8.0, 35.0],
        [8.0, 50.0],
        [-8.0, 50.0],
        [-8.0, 29.0],
        [-16.0, 29.0],
    ],
    e: [12.0, 5.0, 337.0],
    s: [3.0, 4.0, 164.0],
    v0: 24084.0,
};

/// [`OWN1`] and [`OWN2`] with the strip as one face.
const OWN1U: Part = Part {
    unsplit: true,
    ..OWN1
};
const OWN2U: Part = Part {
    unsplit: true,
    ..OWN2
};

impl Part {
    fn yc(&self) -> f64 {
        self.y_w - self.rs
    }
    /// The strip's angle at its tangent line with P (the wall's is 0).
    fn a_t(&self) -> f64 {
        fmath::atan2(-self.sin_t, self.cos_t)
    }
    fn a_split(&self) -> f64 {
        fmath::asin((self.z_split - self.z_c) / self.rs)
    }
    fn on_arc(&self, a: f64) -> [f64; 2] {
        [
            self.yc() + self.rs * fmath::cos(a),
            self.z_c + self.rs * fmath::sin(a),
        ]
    }
    /// The tangent line L|P in (y, z).
    fn t(&self) -> [f64; 2] {
        self.on_arc(self.a_t())
    }
    fn p_y(&self, z: f64) -> f64 {
        let t = self.t();
        t[0] - (t[1] - z) * self.sin_t / self.cos_t
    }
    fn strip_y(&self, z: f64) -> f64 {
        self.yc() + (self.rs * self.rs - (z - self.z_c) * (z - self.z_c)).sqrt()
    }
    fn x_on(plane: [f64; 3], z: f64) -> f64 {
        (plane[2] - plane[1] * z) / plane[0]
    }
    /// A point of each edge on the convex side: S/W, S/U, E/L, E/P.
    fn picks(&self) -> [[f64; 3]; 4] {
        let z_sw = 0.5 * (self.z_c + self.z_top);
        let z_su = 0.5 * (self.z_split + self.z_c);
        let z_el = 0.5 * (self.t()[1] + self.z_split);
        let z_ep = 0.5 * (self.z_bot + self.t()[1]);
        [
            [Self::x_on(self.s, z_sw), self.y_w, z_sw],
            [Self::x_on(self.s, z_su), self.strip_y(z_su), z_su],
            [Self::x_on(self.e, z_el), self.strip_y(z_el), z_el],
            [Self::x_on(self.e, z_ep), self.p_y(z_ep), z_ep],
        ]
    }

    /// The arc of the strip's circle about `centre` from angle `from` by `sweep`.
    fn arc(&self, centre: [f64; 2], from: f64, sweep: f64) -> Segment {
        let at = |a: f64| {
            let (s, c) = fmath::sin_cos(a);
            Point2::new(centre[0] + self.rs * c, centre[1] + self.rs * s)
        };
        Segment::Arc {
            centre: Point2::new(centre[0], centre[1]),
            start: at(from),
            end: at(from + sweep),
            sense: if sweep > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            },
        }
    }

    /// The YZ profile between the heights of angles `from` and `to` on the strip (the bottom
    /// when `from` is `None`, the top when `to` is `None`), and its copy on the cove side, as
    /// the outline in (y, z).
    fn section(&self, from: Option<f64>, to: Option<f64>) -> Vec<Segment> {
        let v = Point2::new;
        let line = |a: Point2, b: Point2| Segment::line(a, b);
        let (yc, zc) = (self.yc(), self.z_c);
        let t = self.t();
        let mut right = vec![];
        let start = match from {
            None => {
                let yb = self.p_y(self.z_bot);
                right.push(line(v(yb - SHIFT, self.z_bot), v(yb, self.z_bot)));
                right.push(line(v(yb, self.z_bot), v(t[0], t[1])));
                self.a_t()
            }
            Some(a) => {
                let s = self.on_arc(a);
                right.push(line(v(s[0] - SHIFT, s[1]), v(s[0], s[1])));
                a
            }
        };
        let end = to.unwrap_or(0.0);
        right.push(self.arc([yc, zc], start, end - start));
        match to {
            None => {
                right.push(line(v(self.y_w, zc), v(self.y_w, self.z_hi)));
                right.push(line(v(self.y_w, self.z_hi), v(self.y_w - SHIFT, self.z_hi)));
                right.push(line(
                    v(self.y_w - SHIFT, self.z_hi),
                    v(self.y_w - SHIFT, zc),
                ));
            }
            Some(a) => {
                let s = self.on_arc(a);
                right.push(line(v(s[0], s[1]), v(s[0] - SHIFT, s[1])));
            }
        }
        right.push(self.arc([yc - SHIFT, zc], end, start - end));
        if from.is_none() {
            let yb = self.p_y(self.z_bot);
            right.push(line(v(t[0] - SHIFT, t[1]), v(yb - SHIFT, self.z_bot)));
        }
        right
    }

    /// The body, 16 faces (14 unsplit), 38 edges (36), 24 vertices, volume `v0`.
    fn build(&self) -> Brep {
        let doc = Document::default();
        // (u, v) = (y, z), along +x from x = -60 to 60
        let yz = Frame::new(
            Point3::new(-60.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let prism = |segs: Vec<Segment>| {
            let region = Region::new(segs, vec![], doc.resolution()).unwrap();
            made::extrude(&region, &yz, Span::new(mm(0.0), mm(120.0)), &doc)
                .unwrap()
                .body
        };
        let cut = |profile: Brep, outline: &[[f64; 2]]| {
            op(&profile, &xz_prism(outline), BooleanOp::Intersect)
        };
        if self.unsplit {
            return cut(prism(self.section(None, None)), self.whole_xz);
        }
        let split = self.a_split();
        let lower = cut(prism(self.section(None, Some(split))), self.lower_xz);
        let upper = cut(prism(self.section(Some(split), None)), self.upper_xz);
        let joined = op(&lower, &upper, BooleanOp::Union);
        // scx's union merges the two strip pieces on one cylinder into one face (the pin's
        // keeps them): cut each strip again at the split height.
        let strips: Vec<FaceId> = joined
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect();
        let at = Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, self.z_split),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        with_cx(|cx| split_faces(&joined, &strips, &[Tool::Surface(&at)], cx))
            .unwrap()
            .body
    }
}

/// The outline in (x, z) as a prism along y from y = -60 to 60.
fn xz_prism(outline: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    // (u, v) = (x, z), along -y from y = 60
    let xz = Frame::new(
        Point3::new(0.0, 60.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mut points: Vec<Point2> = outline.iter().map(|q| Point2::new(q[0], q[1])).collect();
    let n = points.len();
    let area: f64 = (0..n)
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % n]);
            a.x * b.y - b.x * a.y
        })
        .sum();
    if area < 0.0 {
        points.reverse();
    }
    let segs = (0..n)
        .map(|i| Segment::line(points[i], points[(i + 1) % n]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &xz, Span::new(mm(0.0), mm(120.0)), &doc)
        .unwrap()
        .body
}

/// Which side of the part the picked edges are on.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Side {
    /// The +y side, the strip convex.
    Convex,
    /// The -y side, the strip a cove.
    Cove,
    /// The convex side of the part reflected in y = 0.
    Mirror,
}

/// Chain B: the picks S/W and S/U.
const B: u8 = 0b0011;
/// Chain A: the picks E/L and E/P.
const A: u8 = 0b1100;
/// Both chains.
const ALL: u8 = 0b1111;
/// The picks in their own order.
const ORDER: [usize; 4] = [0, 1, 2, 3];

/// A point of the part's convex side as it lies on `side`.
fn on_side(side: Side, q: [f64; 3]) -> [f64; 3] {
    match side {
        Side::Convex => q,
        Side::Cove => [q[0], q[1] - SHIFT, q[2]],
        Side::Mirror => [q[0], -q[1], q[2]],
    }
}

/// The part with `side` in place (reflected for [`Side::Mirror`]).
fn body(part: &Part, side: Side) -> Brep {
    let b = part.build();
    if side != Side::Mirror {
        return b;
    }
    let doc = Document::default();
    let m = Affine::reflection(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let mut d = b.edit();
    d.transform(&m, &doc).unwrap();
    d.finish(&doc).map(|(b, _)| b).unwrap()
}

/// The edge of `body` through `q` (to 1e-7): each edge sampled, its nearest sample refined by
/// ternary search on the distance.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = p3(q);
    body.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let n = 256;
            let h = interval.length() / f64::from(n);
            let d = |t: f64| (curve.point(t) - q).length();
            let best = (0..=n)
                .map(|i| interval.min() + h * f64::from(i))
                .min_by(|a, b| d(*a).total_cmp(&d(*b)))
                .unwrap();
            let (mut lo, mut hi) = (
                (best - h).max(interval.min()),
                (best + h).min(interval.max()),
            );
            for _ in 0..100 {
                let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if d(m1) < d(m2) {
                    hi = m2;
                } else {
                    lo = m1;
                }
            }
            d(0.5 * (lo + hi)) < 1e-7
        })
        .unwrap_or_else(|| panic!("no edge at {q:?}"))
        .id()
}

/// The blend of `edges` on `b` at the sizes, with `turn` (the default when `None`).
fn rounds(
    b: &Brep,
    edges: &[EdgeId],
    sizes: &[f64],
    turn: Option<TurnChoice>,
) -> Result<Brep, InsertError> {
    // one ask per size, in the order the sizes first come, its edges in their order
    let mut asks: Vec<BlendAsk> = vec![];
    for (&e, &r) in edges.iter().zip(sizes) {
        match asks
            .iter_mut()
            .find(|a| matches!(a.size, Size::Radius(s) if s.mm().to_bits() == r.to_bits()))
        {
            Some(a) => a.edges.push(e),
            None => asks.push(BlendAsk {
                edges: vec![e],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            }),
        }
    }
    let opts = BlendOptions {
        turn: turn.unwrap_or_default(),
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, &asks, &opts, cx)).map(|d| d.done.body)
}

/// The part's picks of `mask` on `side`, in `order`, rounded `r`.
fn round(
    part: &Part,
    side: Side,
    mask: u8,
    order: [usize; 4],
    turn: Option<TurnChoice>,
    r: f64,
) -> Result<Brep, InsertError> {
    let b = body(part, side);
    let picks = part.picks();
    let edges: Vec<EdgeId> = order
        .iter()
        .filter(|&&i| mask & (1 << i) != 0)
        .map(|&i| edge_at(&b, on_side(side, picks[i])))
        .collect();
    let sizes = vec![r; edges.len()];
    rounds(&b, &edges, &sizes, turn)
}

/// The vertex of `b` nearest `q`: its distance.
fn nearest_vertex(b: &Brep, q: [f64; 3]) -> f64 {
    let q = p3(q);
    b.vertices()
        .map(|v| (v.point() - q).length())
        .fold(f64::INFINITY, f64::min)
}

/// `made` passes the full check as a solid, has the definition's `volume` within `tolerance`
/// and a vertex within 1e-9 of each of `vertices` (given on the convex side or, for the cove,
/// as they are).
fn assert_definition(
    what: &str,
    made: &Brep,
    side: Side,
    volume: f64,
    tolerance: f64,
    vertices: &[[f64; 3]],
) {
    with_cx(|cx| {
        let report = scx_check::check(made, cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    });
    let got = vol(made);
    assert!(
        (got - volume).abs() <= tolerance,
        "{what}: volume {got}, the definition's {volume} (off by {:e})",
        got - volume
    );
    for &v in vertices {
        let want = if side == Side::Mirror {
            on_side(side, v)
        } else {
            v
        };
        let d = nearest_vertex(made, want);
        assert!(d <= 2e-9, "{what}: no vertex at {want:?} (nearest {d:e})");
    }
}

/// The parts of the side, as [`no_gouge`] names the one a ball touches.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Support {
    Wall,
    Strip,
    Slant,
}

/// The distance from (y, z) on the convex side to each part of the side **as a set**: W the
/// half-plane above its tangent line with the strip, the strip its cylinder inside its sector,
/// P the half-plane below its tangent line; a point past a part's extent measures to that
/// part's boundary line.
fn side_distances(part: &Part, y: f64, z: f64) -> [(Support, f64); 3] {
    let (yc, zc) = (part.yc(), part.z_c);
    let wall = fmath::hypot(y - part.y_w, z - z.max(zc));
    let angle = fmath::atan2(z - zc, y - yc).clamp(part.a_t(), 0.0);
    let on = part.on_arc(angle);
    let strip = fmath::hypot(y - on[0], z - on[1]);
    let t = part.t();
    // down P from the tangent line
    let along = [-part.sin_t, -part.cos_t];
    let s = ((y - t[0]) * along[0] + (z - t[1]) * along[1]).max(0.0);
    let slant = fmath::hypot(y - t[0] - s * along[0], z - t[1] - s * along[1]);
    [
        (Support::Wall, wall),
        (Support::Strip, strip),
        (Support::Slant, slant),
    ]
}

/// The pin's no-gouge test of the round of `chain` ([`B`] or [`A`]) of radius `r` on `made`,
/// without a mesh. A face of `made` is a face of the round when a point inside it is off the
/// unblended body's boundary. At each sampled point `p` of such a face, with the surface's
/// unit normal `n`, the ball's centre is `c = p ± r n` (the sign that puts it on the chain
/// plane's offset), and:
/// 1. `c` is `r` under the chain's plane (S for chain B, E for chain A), within 1e-9;
/// 2. `c` is at least `r - 1e-9` from the side as a set ([`side_distances`]);
/// 3. it is at `r` from one part of the side inside the face, the same part all over the face
///    (the face's support), and from at most two anywhere;
/// 4. `p` is not outside the unblended body.
///
/// The samples: 9 points along every edge of the face, put on the surface, and a 9 x 9 grid
/// of the face's uv box (grid points not inside the face skipped). Necessary, not sufficient:
/// always beside the vertices and the volume. Returns the supports of the round's faces,
/// sorted.
fn no_gouge(what: &str, part: &Part, side: Side, chain: u8, r: f64, made: &Brep) -> Vec<Support> {
    const TOL: f64 = 1e-9;
    let input = body(part, side);
    let plane = if chain == B { part.s } else { part.e };
    let norm = fmath::hypot(plane[0], plane[1]);
    let convex = |p: Point3| match side {
        Side::Convex => (p.y, p.z),
        Side::Cove => (p.y + SHIFT, p.z),
        Side::Mirror => (-p.y, p.z),
    };
    let class =
        |p: Point3| classify_point(&input, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let mut supports = vec![];
    for f in made.faces() {
        let fs = face_surface(made, f.id()).unwrap();
        let domain = fs.domain();
        let mut inside = vec![];
        for i in 1..=9 {
            for j in 1..=9 {
                let (lo, hi) = (domain.min(), domain.max());
                let uv = Point2::new(
                    lo.x + (hi.x - lo.x) * f64::from(i) / 10.0,
                    lo.y + (hi.y - lo.y) * f64::from(j) / 10.0,
                );
                if f.contains_uv(uv) == Some(UvSide::Inside) {
                    inside.push(uv);
                }
            }
        }
        let Some(&first) = inside.first() else {
            continue;
        };
        if matches!(class(fs.point(first).unwrap()), PointClass::On(_)) {
            continue;
        }
        // a face of the round: its rim, put on the surface
        let mut rim = vec![];
        for u in f.loops().flat_map(scx_brep::Loop::uses) {
            let e = made.edge(u.record().edge).unwrap();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            for i in 0..9 {
                let q = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                let foot = fs
                    .closest_point(q, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
                // an edge's curve is the surface's only within its accuracy
                let within = e.accuracy().map_or(1e-7, |a| a.acc.length().mm().max(1e-7));
                assert!(
                    foot.distance.mm() <= within,
                    "{what}: {q:?} is {:e} off its face",
                    foot.distance.mm()
                );
                rim.push(foot.uv);
            }
        }
        let mut support = None;
        let interior = inside.len();
        for (at, &uv) in inside.iter().chain(&rim).enumerate() {
            let p = fs.point(uv).unwrap();
            assert!(
                !matches!(class(p), PointClass::In(RegionId::OUTSIDE)),
                "{what}: {p:?} of the round is outside the unblended body"
            );
            let Some(n) = fs.normal(uv).unwrap() else {
                continue;
            };
            let under = |c: Point3| ((plane[0] * c.x + plane[1] * c.z - plane[2]) / norm + r).abs();
            let (c0, c1) = (p - n * r, p + n * r);
            let c = if under(c0) <= under(c1) { c0 } else { c1 };
            assert!(
                under(c) <= TOL,
                "{what}: the ball at {p:?} is {:e} off the chain plane's offset",
                under(c)
            );
            let (y, z) = convex(c);
            let distances = side_distances(part, y, z);
            let touched: Vec<Support> = distances
                .iter()
                .filter(|(_, d)| (d - r).abs() <= TOL)
                .map(|(s, _)| *s)
                .collect();
            for (s, d) in distances {
                assert!(
                    d >= r - TOL,
                    "{what}: the ball at {p:?} crosses {s:?} by {:e}",
                    r - d
                );
            }
            assert!(
                !touched.is_empty() && touched.len() <= 2,
                "{what}: the ball at {p:?} touches {touched:?} of {distances:?}"
            );
            if at < interior {
                assert!(
                    touched.len() == 1,
                    "{what}: the ball at {p:?} inside a face touches {touched:?}"
                );
                assert!(
                    support.is_none() || support == Some(touched[0]),
                    "{what}: one face of the round on {support:?} and {touched:?}"
                );
                support = Some(touched[0]);
            }
        }
        supports.extend(support);
    }
    supports.sort();
    supports
}

/// A second value of the definition's volume for own1 with chain A alone below its event
/// (r < 1.5), worked out another way than the other expected values: the body less the set of
/// its points no ball reaches, `(x - (15 - r))^2 + (r - t)^2 >= r^2` with `t` the depth under
/// the side, integrated in closed form across the strip and the slant and by Gauss's rule
/// along the ball's angle.
fn own1_chain_a_alone(r: f64) -> f64 {
    const NODES: [(f64, f64); 5] = [
        (0.0, 0.568_888_888_888_888_9),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
        (0.906_179_845_938_664, 0.236_926_885_056_189_08),
    ];
    let (rs, a_t) = (OWN1.rs, OWN1.a_t());
    let strip = |th: f64| {
        let (t, c) = (r * (1.0 - fmath::cos(th)), r - r * fmath::sin(th));
        let rho = rs - t;
        let split = fmath::asin((OWN1.z_split - OWN1.z_c) / rho);
        let k = (r - 1.5) - r * fmath::sin(th);
        let top = fmath::asin(k / rho);
        let v = c * rho * (split - a_t)
            + rho * (k * (top - split) + rho * (fmath::cos(top) - fmath::cos(split)));
        v * r * fmath::sin(th)
    };
    let slant = |th: f64| {
        let (t, c) = (r * (1.0 - fmath::cos(th)), r - r * fmath::sin(th));
        c * (13.0 / 12.0) * (24.0 + 5.0 * t / 13.0) * r * fmath::sin(th)
    };
    let pieces = 64_u32;
    let width = core::f64::consts::FRAC_PI_2 / f64::from(pieces);
    let mut removed = 0.0;
    for i in 0..pieces {
        let mid = (f64::from(i) + 0.5) * width;
        for (x, w) in NODES {
            let th = mid + 0.5 * width * x;
            removed += w * (strip(th) + slant(th)) * 0.5 * width;
        }
    }
    OWN1.v0 - removed
}

/// One control: a radius below the chain's event, which the pin builds as the definition.
fn control(what: &str, part: &Part, side: Side, mask: u8, r: f64, volume: f64) -> Brep {
    let made = round(part, side, mask, ORDER, None, r).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    assert_definition(what, &made, side, volume, 1e-5, &[]);
    made
}

/// The parts are what the expected values were worked out on: their volumes and counts.
#[test]
fn the_strip_step_parts_have_their_volumes_and_counts() {
    for (what, part, want) in [
        ("own1", &OWN1, [16, 38, 24]),
        ("own2", &OWN2, [16, 38, 24]),
        ("own1u", &OWN1U, [14, 36, 24]),
        ("own2u", &OWN2U, [14, 36, 24]),
    ] {
        let b = part.build();
        with_cx(|cx| {
            let report = scx_check::check(&b, cx, Scope::Full).unwrap();
            assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
        });
        let v = vol(&b);
        assert!((v - part.v0).abs() <= 1e-8, "{what}: {v}");
        assert_eq!(counts(&b), want, "{what}");
    }
}

/// Below its event (the radius at which the side rail's end on the end face reaches the smooth
/// edge) a single chain's round ends before the smooth edge, and the build is the definition's
/// body: volume within 1e-5, the end vertices where the closed forms put them, no ball across
/// the side. On the one-face strip.
#[test]
fn a_round_ending_before_the_smooth_edge_is_the_definition_s() {
    controls(&OWN1U, &OWN2U);
}

/// The same with the strip in two faces: chain A's rail on L crosses the split onto U.
#[test]
#[ignore = "PF4360: chain A's rail crossing the strip's split is refused RollOn"]
fn a_round_ending_before_the_smooth_edge_of_a_split_strip_is_the_definition_s() {
    controls(&OWN1, &OWN2);
}

/// The controls of [`OWN1`]-shaped and [`OWN2`]-shaped parts (module docs).
fn controls(own1: &Part, own2: &Part) {
    let made = control("own1 B 0.4", own1, Side::Convex, B, 0.4, 30299.732815758973);
    assert_definition(
        "own1 B 0.4",
        &made,
        Side::Convex,
        30299.732815758973,
        1e-5,
        &[
            [15.0, 19.83364996058, 31.0],
            [15.0, 20.115961231851, 30.298859793087],
        ],
    );
    let made = control("own1 B 0.5", own1, Side::Convex, B, 0.5, 30299.578513034678);
    assert_definition(
        "own1 B 0.5",
        &made,
        Side::Convex,
        30299.578513034678,
        1e-5,
        &[
            [15.0, 19.706517311655, 31.0],
            [15.0, 20.044250517559, 30.108967653715],
        ],
    );
    assert_eq!(
        no_gouge("own1 B 0.5", own1, Side::Convex, B, 0.5, &made),
        [Support::Wall, Support::Strip]
    );
    control("own1 A 1.0", own1, Side::Convex, A, 1.0, 30294.14465686143);
    for (r, volume) in [(1.0, 30294.14465686143), (1.4, 30288.484719383185)] {
        let closed = own1_chain_a_alone(r);
        assert!((closed - volume).abs() <= 1e-9, "own1 A {r}: {closed}");
    }
    let made = control("own1 A 1.4", own1, Side::Convex, A, 1.4, 30288.484719383185);
    assert_definition(
        "own1 A 1.4",
        &made,
        Side::Convex,
        30288.484719383185,
        1e-5,
        &[[13.6, 20.499230723709, 32.4]],
    );
    assert_eq!(
        no_gouge("own1 A 1.4", own1, Side::Convex, A, 1.4, &made),
        [Support::Strip, Support::Slant]
    );
    control("own2 B 0.5", own2, Side::Convex, B, 0.5, 24083.410558250784);
    control("own2 A 0.8", own2, Side::Convex, A, 0.8, 24078.57391983099);
    control(
        "own1 cove B 0.9",
        own1,
        Side::Cove,
        B,
        0.9,
        30298.88399340066,
    );
    control(
        "own1 cove A 1.0",
        own1,
        Side::Cove,
        A,
        1.0,
        30294.146431210425,
    );
}

/// Both chains together below every event: the corner at the vertex where they meet, and the
/// volumes are the definition's within 1e-6. On the one-face strip.
#[test]
fn both_chains_rounded_below_their_events_are_the_definition_s() {
    both_chains(&OWN1U, &OWN2U);
}

/// The same with the strip in two faces.
#[test]
#[ignore = "PF4360: the corner of the two chains on a split strip is refused CornerSolve NotNet"]
fn both_chains_rounded_below_their_events_on_a_split_strip_are_the_definition_s() {
    both_chains(&OWN1, &OWN2);
}

/// Both chains of the two parts below every event.
fn both_chains(own1: &Part, own2: &Part) {
    let made = round(own1, Side::Convex, ALL, ORDER, None, 0.8).unwrap();
    assert_definition(
        "own1 four edges 0.8",
        &made,
        Side::Convex,
        30295.24997736387,
        1e-6,
        &[],
    );
    let made = round(own2, Side::Convex, ALL, ORDER, None, 1.0).unwrap();
    assert_definition(
        "own2 four edges 1.0",
        &made,
        Side::Convex,
        24073.308147859436,
        1e-6,
        &[],
    );
}

/// One radius of chain B past its event with the end face clear of every ball section at a
/// smooth edge: the definition's volume and vertices (the rail ends Q on S/E and R on the end
/// face's edge with P, then the feet of the ball section at L|P).
struct PastTheEdge {
    what: &'static str,
    r: f64,
    volume: f64,
    vertices: &'static [[f64; 3]],
}

const OWN1_B: [PastTheEdge; 2] = [
    PastTheEdge {
        what: "own1 B 1.0",
        r: 1.0,
        volume: 30298.21569809753,
        vertices: &[
            [15.0, 19.038705507839, 31.0],
            [15.0, 19.667154605421, 29.201171053012],
            [14.201171053012, 20.0, 30.0],
            [14.908277834198, 19.076923076923, 31.091722165802],
        ],
    },
    PastTheEdge {
        what: "own1 B 2.0",
        r: 2.0,
        volume: 30291.951511616862,
        // Q, R, the feet at W|U, the feet at L|P, the far end
        vertices: &[
            [15.0, 17.66074434901121, 31.0],
            [15.0, 18.917642544176267, 27.402342106023042],
            [10.67157287525381, 20.5, 32.5],
            [12.085786437626904, 18.5, 33.91421356237309],
            [12.40234210602304, 20.0, 30.0],
            [13.816555668396136, 18.153846153846153, 32.183444331603866],
            [10.0, 18.5, 36.0],
            [10.0, 20.5, 33.17157287525381],
        ],
    },
];

const OWN2_B: [PastTheEdge; 2] = [
    PastTheEdge {
        what: "own2 B 1.5",
        r: 1.5,
        volume: 24077.251231077676,
        vertices: &[
            [16.0, 18.725, 29.0],
            [17.681818181818, 18.472727272727, 24.963636363636],
        ],
    },
    PastTheEdge {
        what: "own2 B 2.5",
        r: 2.5,
        volume: 24059.447367335586,
        vertices: &[
            [16.0, 16.875, 29.0],
            [18.80303030303, 16.454545454545, 22.272727272727],
        ],
    },
];

/// `case` on `part` and `side`: the definition's body, the round one face a part of the side
/// its balls touch (`supports`).
fn assert_past_the_edge(
    part: &Part,
    side: Side,
    order: [usize; 4],
    turn: Option<TurnChoice>,
    case: &PastTheEdge,
    supports: &[Support],
) {
    let what = format!("{} {side:?} {order:?} {turn:?}", case.what);
    let made =
        round(part, side, B, order, turn, case.r).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    assert_definition(&what, &made, side, case.volume, 1e-5, case.vertices);
    assert_eq!(
        no_gouge(&what, part, side, B, case.r, &made),
        supports,
        "{what}"
    );
}

const SPLIT: [Support; 4] = [
    Support::Wall,
    Support::Strip,
    Support::Strip,
    Support::Slant,
];
const UNSPLIT: [Support; 3] = [Support::Wall, Support::Strip, Support::Slant];

/// Past the chain's event the side rail of the round of S/U crosses the smooth
/// edge L|P onto the slanted plane before the round's end on E. The round is built on the faces
/// its balls touch: a cylinder on S and W, the canal on S and the strip (one face over U, one
/// over L), and a cylinder on S and P that E cuts from Q to R.
#[test]
#[ignore = "PF4360: on the split strip the side rail crosses the split and then the smooth edge onto P; the second roll-on is not built (Crossing)"]
fn a_round_whose_rail_crosses_a_smooth_edge_onto_a_plane_before_its_end_is_built_on_the_plane() {
    for case in &OWN1_B {
        assert_past_the_edge(&OWN1, Side::Convex, ORDER, None, case, &SPLIT);
    }
    for case in &OWN2_B {
        assert_past_the_edge(&OWN2, Side::Convex, ORDER, None, case, &SPLIT);
    }
}

/// The same with the strip held as one face: the same bodies, mirrored too, in any pick
/// order and turn.
#[test]
fn a_round_past_a_smooth_edge_of_a_one_face_strip_is_the_same_body() {
    for case in OWN1_B.iter().chain(&OWN2_B[..1]) {
        let part = if case.what.starts_with("own1") {
            &OWN1U
        } else {
            &OWN2U
        };
        assert_past_the_edge(part, Side::Convex, ORDER, None, case, &UNSPLIT);
        assert_past_the_edge(part, Side::Mirror, ORDER, None, case, &UNSPLIT);
        assert_past_the_edge(part, Side::Convex, [1, 0, 3, 2], None, case, &UNSPLIT);
        for turn in [TurnChoice::Mitre, TurnChoice::MitreFirst] {
            assert_past_the_edge(part, Side::Convex, ORDER, Some(turn), case, &UNSPLIT);
        }
    }
}

/// own2's larger round on the one-face strip: its strip rail leaves the strip near the chain's
/// turn (an overflow off the strip at the turn's vertex), before its crossing onto P.
#[test]
#[ignore = "PF4360: own2u B 2.5 is refused Unrolled Off at the chain's turn (Crowded)"]
fn a_larger_round_past_a_smooth_edge_of_a_one_face_strip_is_the_same_body() {
    assert_past_the_edge(&OWN2U, Side::Convex, ORDER, None, &OWN2_B[1], &UNSPLIT);
}

/// The mirrored part, the picks in another order and each way of turning give the same body
/// (mirrored).
#[test]
#[ignore = "PF4360: on the split strip the side rail crosses the split and then the smooth edge onto P; the second roll-on is not built (Crossing)"]
fn a_round_past_a_smooth_edge_is_the_same_mirrored_in_any_pick_order_and_turn() {
    for case in &OWN1_B {
        assert_past_the_edge(&OWN1, Side::Mirror, ORDER, None, case, &SPLIT);
        assert_past_the_edge(&OWN1, Side::Convex, [1, 0, 3, 2], None, case, &SPLIT);
        for turn in [TurnChoice::Mitre, TurnChoice::MitreFirst] {
            assert_past_the_edge(&OWN1, Side::Convex, ORDER, Some(turn), case, &SPLIT);
        }
    }
}

/// The pin's known limits: where the end face crosses the ball section at a smooth edge (once:
/// own1 B at 0.7, chain A at 1.6; twice: own1 B at 0.93), and just past the radius at which
/// the end face last touches that section (own1 0.9398280979230066, own2 1.459160173662,
/// where the arc between the section's feet is within the pass's tolerance of the end face),
/// the pin does not plan the end and refuses (`TrimLeaks`, own1u `CornerEdgesNotComputed`).
/// No truth is worked out there; scx refuses by a typed cause or builds a sound solid under
/// the part's volume (refusing is the pin's parity).
#[test]
fn an_end_face_crossing_or_within_tolerance_of_a_ball_section_is_refused_or_sound() {
    for (what, part, mask, r) in [
        ("own1 B", &OWN1, B, 0.7),
        ("own1 B", &OWN1, B, 0.93),
        ("own1 A", &OWN1, A, 1.6),
        ("own1 B", &OWN1, B, 0.939_828_097_923_006_6),
        ("own1u B", &OWN1U, B, 0.939_828_097_923_006_6),
        ("own2 B", &OWN2, B, 1.459_160_173_662),
    ] {
        match round(part, Side::Convex, mask, ORDER, None, r) {
            Err(_) => {}
            Ok(made) => {
                with_cx(|cx| {
                    let report = scx_check::check(&made, cx, Scope::Full).unwrap();
                    assert_eq!(report.class, Class::Solid, "{what} {r}: {report:?}");
                });
                assert!(vol(&made) < part.v0, "{what} {r}");
            }
        }
    }
}

/// 1e-4 past the radius at which the end face last touches the ball section at the smooth
/// edge, the pin plans the end and builds the definition's body.
#[test]
#[ignore = "PF4360: on the split strip the side rail crosses the split and then the smooth edge onto P; the second roll-on is not built (Crossing)"]
fn just_past_the_end_face_s_last_touch_the_round_is_the_definition_s() {
    let made = round(&OWN1, Side::Convex, B, ORDER, None, 0.939_927_097_923_006_5).unwrap();
    assert_definition(
        "own1 B 0.9399270979230065",
        &made,
        Side::Convex,
        30298.4351240449,
        1e-5,
        &[],
    );
}

/// A chain past its event and an ordinary round far from it in one call are the two rounds
/// made apart: the volume is the two volumes less the part's, whichever is picked first.
#[test]
#[ignore = "PF4360: the split strip's second roll-on and own2u B 2.5 are not built (Crossing, Unrolled Off)"]
fn a_round_past_a_smooth_edge_and_a_far_round_in_one_call_are_the_two_apart() {
    two_apart(&[
        ("own1", &OWN1, &OWN1_B[1], [-15.0, 0.0, 6.0]),
        ("own2", &OWN2, &OWN2_B[1], [-16.0, 0.0, 11.0]),
        ("own2u", &OWN2U, &OWN2_B[1], [-16.0, 0.0, 11.0]),
    ]);
}

/// The same on the one-face strip, at the radii built there.
#[test]
fn a_round_past_a_smooth_edge_of_a_one_face_strip_and_a_far_round_are_the_two_apart() {
    two_apart(&[
        ("own1u", &OWN1U, &OWN1_B[1], [-15.0, 0.0, 6.0]),
        ("own2u", &OWN2U, &OWN2_B[0], [-16.0, 0.0, 11.0]),
    ]);
}

/// Each case's chain past its event with the far edge at `far` rounded 1 in one call.
fn two_apart(cases: &[(&str, &Part, &PastTheEdge, [f64; 3])]) {
    for &(what, part, case, far) in cases {
        let b = body(part, Side::Convex);
        let edge = edge_at(&b, far);
        let alone = rounds(&b, &[edge], &[1.0], None).unwrap();
        let expected = case.volume + vol(&alone) - part.v0;
        let picks = part.picks();
        let (b0, b1) = (edge_at(&b, picks[0]), edge_at(&b, picks[1]));
        for far_first in [false, true] {
            let what = format!("{what} {} far first: {far_first}", case.r);
            let (edges, sizes) = if far_first {
                ([edge, b0, b1], [1.0, case.r, case.r])
            } else {
                ([b0, b1, edge], [case.r, case.r, 1.0])
            };
            let made = rounds(&b, &edges, &sizes, None).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_definition(&what, &made, Side::Convex, expected, 1e-5, case.vertices);
        }
    }
}

/// A radius that is no radius is refused on a chain past its event too.
#[test]
fn a_radius_that_is_no_size_is_refused_on_a_chain_past_a_smooth_edge() {
    let b = body(&OWN1, Side::Convex);
    let picks = OWN1.picks();
    let edges = [edge_at(&b, picks[0]), edge_at(&b, picks[1])];
    for r in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e9] {
        assert!(
            rounds(&b, &edges, &[r, r], None).is_err(),
            "radius {r}: built"
        );
    }
}
