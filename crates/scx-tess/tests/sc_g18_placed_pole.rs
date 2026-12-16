// Written for solidcorex. Apache-2.0.
//! SolidCraft G18 [189] (PF4705): a sphere's pole normals follow rigid placements on the GPU.
//! SolidCraft meshes a sphere (centre (0, 1, 2), r 3) at a thousandth of its size and 20°,
//! moves the plan by two rigid placements (37 mm and 6.5 mm out) and asks its GPU for each
//! node's normal in f32, within 2e-3 of the moved CPU normal. A sphere drawn on its net, moved
//! by moving its control points, gave 2.3e-3 at the south pole 37 mm out (f32 differences of
//! control points 37 mm out). The pin draws a sphere as a revolution whose placement stays
//! apart (its `eval_surface` and `transformed_parts`), as scx now does: the profile is
//! evaluated where the sphere was made and only the turned point and partials are placed.
//!
//! The shader is emulated here in f32 as SolidCraft's `tess.wgsl` writes it: `revolved`,
//! `stable_normal`, `revolved_end`, `available_step` and the step loop of `main`, on the f32
//! data a packer gives it (the profile's knots and homogeneous points, the origin, the axis
//! and the placement's rows).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_tess::{PlanSurface, TessPlan, TessSpec, display_plan};
use scx_testkit::bodies::made::sphere;

/// SolidCraft's bound between the GPU's normal and the moved CPU normal.
const GPU_BOUND: f64 = 2e-3;

type V = [f32; 3];

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn mul(a: V, s: f32) -> V {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn dot(a: V, b: V) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn f32s(v: Vec3) -> V {
    [v.x as f32, v.y as f32, v.z as f32]
}

/// A revolved form as the shader holds it: all in f32.
struct Packed {
    p: usize,
    knots: Vec<f32>,
    ctrl: Vec<[f32; 4]>,
    origin: V,
    axis: V,
    rows: [[f32; 4]; 3],
    swap: bool,
}

fn pack(s: &PlanSurface) -> Packed {
    let PlanSurface::Revolved {
        profile,
        origin,
        axis,
        angle,
        placement,
        ..
    } = s
    else {
        panic!("not a revolution: {s:?}");
    };
    let w = profile.weights();
    let ctrl = profile
        .points()
        .iter()
        .enumerate()
        .map(|(i, q)| {
            let w = w.map_or(1.0, |w| w[i]);
            [q[0] * w, q[1] * w, q[2] * w, w].map(|x| x as f32)
        })
        .collect();
    let (x, y, z, t) = (
        placement.x_axis(),
        placement.y_axis(),
        placement.z_axis(),
        placement.translation_part(),
    );
    let row = |r: usize| {
        let c = |v: Vec3| [v.x, v.y, v.z][r];
        [c(x), c(y), c(z), c(t)].map(|v| v as f32)
    };
    Packed {
        p: profile.degree(),
        knots: profile.knots().iter().map(|k| *k as f32).collect(),
        ctrl,
        origin: f32s(*origin - Point3::ORIGIN),
        axis: f32s(axis.as_vec()),
        rows: [row(0), row(1), row(2)],
        swap: *angle == ParamAxis::U,
    }
}

impl Packed {
    fn n(&self) -> usize {
        self.ctrl.len()
    }

    fn span(&self, t: f32) -> usize {
        let (k, p, n) = (&self.knots, self.p, self.n());
        if t >= k[n] {
            let mut s = n - 1;
            while s > p && k[s] >= k[s + 1] {
                s -= 1;
            }
            return s;
        }
        if t < k[p] {
            return p;
        }
        let (mut lo, mut hi) = (p, n);
        while hi - lo > 1 {
            let mid = usize::midpoint(lo, hi);
            if k[mid] <= t {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        lo
    }

    fn basis(&self, span: usize, p: usize, t: f32) -> Vec<f32> {
        let k = &self.knots;
        let mut n = vec![0.0f32; p + 1];
        n[0] = 1.0;
        for j in 1..=p {
            let mut saved = 0.0;
            for r in 0..j {
                let right = k[span + r + 1] - t;
                let left = t - k[span + 1 + r - j];
                let den = right + left;
                let temp = if den == 0.0 { 0.0 } else { n[r] / den };
                n[r] = saved + right * temp;
                saved = left * temp;
            }
            n[j] = saved;
        }
        n
    }

    fn ders(&self, span: usize, t: f32) -> Vec<f32> {
        let (k, p) = (&self.knots, self.p);
        let mut d = vec![0.0f32; p + 1];
        if p == 0 {
            return d;
        }
        let lower = self.basis(span, p - 1, t);
        for (r, slot) in d.iter_mut().enumerate() {
            let mut x = 0.0;
            if r >= 1 {
                let den = k[span + r] - k[span + r - p];
                if den != 0.0 {
                    x += lower[r - 1] / den;
                }
            }
            if r < p {
                let den = k[span + r + 1] - k[span + r + 1 - p];
                if den != 0.0 {
                    x -= lower[r] / den;
                }
            }
            *slot = x * p as f32;
        }
        d
    }

    /// The shader's `revolved`: the placed point's partials.
    fn derivs(&self, u: f32, v: f32) -> Option<(V, V)> {
        let (t, angle) = if self.swap { (v, u) } else { (u, v) };
        let span = self.span(t);
        let (b0, b1) = (self.basis(span, self.p, t), self.ders(span, t));
        let (mut c, mut dc) = ([0.0f32; 4], [0.0f32; 4]);
        for i in 0..=self.p {
            let h = self.ctrl[span + i - self.p];
            for k in 0..4 {
                c[k] += b0[i] * h[k];
                dc[k] += b1[i] * h[k];
            }
        }
        if c[3] == 0.0 {
            return None;
        }
        let point = mul([c[0], c[1], c[2]], 1.0 / c[3]);
        let der = mul(sub([dc[0], dc[1], dc[2]], mul(point, dc[3])), 1.0 / c[3]);
        // The GPU's f32 sine; computed here in f64 and rounded, as clippy.toml asks.
        let (sn, cs) = scx_num::fmath::sin_cos(f64::from(angle));
        let (sn, cs) = (sn as f32, cs as f32);
        let k = self.axis;
        let rotate = |x: V| {
            add(
                add(mul(x, cs), mul(cross(k, x), sn)),
                mul(k, dot(k, x) * (1.0 - cs)),
            )
        };
        let radius = rotate(sub(point, self.origin));
        let dt = rotate(der);
        let da = cross(k, radius);
        let lin = |x: V| self.rows.map(|r| dot([r[0], r[1], r[2]], x));
        let (ldt, lda) = (lin(dt), lin(da));
        Some(if self.swap { (lda, ldt) } else { (ldt, lda) })
    }

    /// The shader's `revolved_end`.
    fn end(&self, u: f32, v: f32) -> bool {
        let t = if self.swap { v } else { u };
        t <= self.knots[self.p] || t >= self.knots[self.n()]
    }

    /// The shader's `available_step` on a revolution.
    fn room(&self, u: f32, v: f32, positive: [bool; 2]) -> f32 {
        let (t, forward) = if self.swap {
            (v, positive[1])
        } else {
            (u, positive[0])
        };
        if forward {
            self.knots[self.n()] - t
        } else {
            t - self.knots[self.p]
        }
    }

    /// The shader's `main`, up to the face's flip: the node's normal.
    fn normal(&self, u: f32, v: f32) -> Option<V> {
        let here = self.derivs(u, v).and_then(|(a, b)| stable_normal(a, b));
        if let Some((n, _)) = here.filter(|_| !self.end(u, v)) {
            return Some(n);
        }
        let h = 1e-4 * (1.0 + u.abs().max(v.abs()));
        for k in 0..4u32 {
            let positive = [k & 1 == 0, k & 2 == 0];
            let room = self.room(u, v, positive);
            if room.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                continue;
            }
            let mut step = h.min(room / 64.0);
            let mut previous: Option<V> = None;
            for _ in 0..6 {
                let d = |pos: bool| if pos { step } else { -step };
                if let Some((m, sine)) = self
                    .derivs(u + d(positive[0]), v + d(positive[1]))
                    .and_then(|(a, b)| stable_normal(a, b))
                {
                    if sine > 1e-2 || previous.is_some_and(|q| dot(sub(q, m), sub(q, m)) < 1e-6) {
                        return Some(m);
                    }
                    previous = Some(m);
                }
                step *= 2.0;
            }
        }
        None
    }
}

/// The shader's `stable_normal`.
fn stable_normal(a: V, b: V) -> Option<(V, f32)> {
    let max = |v: V| v[0].abs().max(v[1].abs()).max(v[2].abs());
    let (sa, sb) = (max(a), max(b));
    if !(sa > 0.0 && sb > 0.0) {
        return None;
    }
    let (ua, ub) = (mul(a, 1.0 / sa), mul(b, 1.0 / sb));
    let n = cross(ua, ub);
    let sn = max(n);
    if sn.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let scaled = mul(n, 1.0 / sn);
    let size = dot(scaled, scaled).sqrt();
    let len = |v: V| dot(v, v).sqrt();
    Some((mul(scaled, 1.0 / size), sn * size / (len(ua) * len(ub))))
}

/// A sphere at `centre`, radius `r`, planned as SolidCraft plans it at `chord`.
fn plan(centre: Point3, r: f64, chord: f64) -> TessPlan {
    let frame = Frame::new(centre, Vec3::Z, Vec3::X).unwrap();
    let body = sphere(&frame, Length::from_mm(r), &Document::default())
        .unwrap()
        .body;
    let spec = TessSpec::new(Length::from_mm(chord), Resolution::DEFAULT).unwrap();
    display_plan(
        &body,
        &spec,
        Proofs::Sample,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .0
}

/// The emulated GPU's normal at every node of `local` moved by `motion`, checked against
/// the moved surface normal (the CPU's: radial from `centre`) within SolidCraft's bound and
/// against the moved CPU twin of the shader within f32 rounding. The number of nodes on a
/// pole.
fn gpu_normals_hold(local: &TessPlan, centre: Point3, motion: &Affine) -> usize {
    let placed = local.transformed(motion).unwrap();
    let mesh = local.mesh();
    let (mut poles, mut worst) = (0, 0.0f64);
    for (face, moved) in local.faces.iter().zip(&placed.faces) {
        let s = &local.surfaces[face.surface.unwrap() as usize];
        let gpu = pack(&placed.surfaces[moved.surface.unwrap() as usize]);
        for (k, uv) in face.uv.iter().enumerate() {
            let Some(n) = s.shader_normal(*uv) else {
                continue;
            };
            let at = moved.uv[k];
            let got = gpu.normal(at.x as f32, at.y as f32).unwrap();
            let got = Vec3::new(f64::from(got[0]), f64::from(got[1]), f64::from(got[2]));
            let radial = (mesh.positions[face.index[k] as usize] - centre)
                .normalized()
                .unwrap()
                .as_vec();
            let cpu = motion.apply_vec(if face.flip { -radial } else { radial });
            let off = (got - cpu).length();
            assert!(off < GPU_BOUND, "node {k} at {uv:?}: {got:?} vs {cpu:?}");
            worst = worst.max((got - motion.apply_vec(n)).length());
            if s.point_normal(*uv).is_none() || gpu.end(at.x as f32, at.y as f32) {
                poles += 1;
            }
        }
    }
    // The f32 placement costs only rounding: far under the bound.
    assert!(worst < 1e-4, "{worst:e}");
    poles
}

/// [189]: every node's normal on the emulated GPU, after each of SolidCraft's two
/// placements, is the moved CPU normal within SolidCraft's 2e-3 (it was 2.3e-3 at a pole on
/// a moved net).
#[test]
fn a_placed_spheres_pole_normals_hold_in_f32() {
    let centre = Point3::new(0.0, 1.0, 2.0);
    // SolidCraft's chord: a thousandth of the sphere's size (its box diagonal).
    let local = plan(centre, 3.0, (6.0 * 3.0f64.sqrt() * 1e-3).max(1e-3));
    let rigid = |t: Vec3, pivot: Point3, axis: Vec3, angle: f64| {
        Affine::translation(t) * Affine::rotation(pivot, axis, angle).unwrap()
    };
    let mut poles = 0;
    for motion in [
        rigid(Vec3::new(10.0, 20.0, 30.0), Point3::ORIGIN, Vec3::Z, 0.7),
        rigid(
            Vec3::new(-4.0, 5.0, 1.0),
            Point3::new(1.0, 1.0, 0.0),
            Vec3::X,
            1.1,
        ),
    ] {
        poles += gpu_normals_hold(&local, centre, &motion);
    }
    assert!(poles > 0);
    // The plan's forms are revolutions placed by the identity.
    let PlanSurface::Revolved { placement, .. } = &local.surfaces[0] else {
        panic!("{:?}", local.surfaces[0]);
    };
    assert_eq!(*placement, Affine::IDENTITY);
}

/// SolidCraft's `a_spheres_pole_normal_is_the_surfaces_normal_on_the_gpu`: a sphere r 12 at
/// the origin, chord 0.01, unmoved: its pole normals on the emulated GPU are radial within
/// 2e-3. The pin's own route (angle from `u = 0`, profile on its own parameter) is 2.05e-3
/// off there on the twin; measured from the face's middle it is well within.
#[test]
fn a_spheres_pole_normal_is_radial_on_the_gpu() {
    let local = plan(Point3::ORIGIN, 12.0, 0.01);
    assert!(gpu_normals_hold(&local, Point3::ORIGIN, &Affine::IDENTITY) > 0);
}
