// Written for solidcorex. Apache-2.0.
//! A box's frame read in axes turned onto it (row `PF3141`): the sheet mapped by a
//! similarity `M = λ R` (`R` a rotation, `λ > 0`) that takes the box's middle tangent to the
//! first axis and its middle normal to the third.
//!
//! A box's jet is the hull of its Bernstein coefficients axis by axis. Near the corner of a
//! fitted patch whose parameters bunch (an open box's corners, spans of 1/160 beside 1/16) the
//! second partials change by a third across a box, mostly along the sheet, but the
//! axis-aligned box of a partial that runs across the axes takes that change in every
//! direction, normal included; the normal over the box came back a hundred times as wide as
//! the normals there spread, and its turns from `S_uu x S_v + S_u x S_uv`, a near cancellation,
//! wider still. In the turned axes the sheet's own directions are the axes: the change along
//! the sheet stays in the first two components, and the normal's first two components are
//! small and tight.
//!
//! **Exact.** `M` comes from a quaternion `q` with integer components below `2^25`: its
//! entries (`w^2 + x^2 - y^2 - z^2`, `2 (x y - w z)`, ...) and `λ = |q|^2` are below `2^52`
//! and so exact in a double, and `M = λ R` with `R` exactly a rotation. A similarity keeps the
//! frame's shape: the mapped sheet's tangents are `M S_u`, its unit normal `R N` and its turns
//! `R N_u` (`R` keeps orientation), so the frame read from the mapped sheet's jet
//! ([`scx_surface::Surface::jet_over_mapped`], the map's sums with their rounding) maps back
//! by `M^T / λ^2` and `M^T / λ` (`R^{-1} = R^T`), in intervals. The rotation only has to be
//! near the box's frame for the enclosure to be narrow; where it is not, the enclosure is
//! still one, only wider, and the meet with the box's own frame keeps the narrower.

use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

/// The quaternion's components are integers of at most this many bits, so each of `M`'s
/// entries, a sum of four squares or twice a difference of two products, is below
/// `2^(2 BITS + 2) = 2^52` and exact in a double's 53 bits (the largest such `BITS`).
const BITS: i32 = 25;

/// The similarity `M = λ R` (module docs).
pub(super) struct Aligned {
    /// `M`'s rows: row `i` of the mapped point is `m[i] . p`.
    pub(super) m: [[f64; 3]; 3],
    /// `λ = |q|^2`.
    scale: f64,
}

impl Aligned {
    /// The similarity whose rotation is near the one taking `x` to the first axis and the
    /// unit `z`, square to `x`, to the third. `None` where they are not finite or `x` lies
    /// along `z`.
    pub(super) fn onto(x: Vec3, z: Vec3) -> Option<Self> {
        let z = z.normalized()?.as_vec();
        let y = z.cross(x).normalized()?.as_vec();
        let x = y.cross(z);
        // The rotation's rows are x, y and z; its quaternion by Shepperd's method (the largest
        // of the four squares first, so no division by a small number).
        let r = [[x.x, x.y, x.z], [y.x, y.y, y.z], [z.x, z.y, z.z]];
        let at = |i: usize, k: usize| r.get(i).and_then(|row| row.get(k)).copied().unwrap_or(0.0);
        let trace = at(0, 0) + at(1, 1) + at(2, 2);
        let q = if trace >= at(0, 0).max(at(1, 1)).max(at(2, 2)) {
            let w = (1.0 + trace).sqrt();
            [
                w,
                (at(2, 1) - at(1, 2)) / w,
                (at(0, 2) - at(2, 0)) / w,
                (at(1, 0) - at(0, 1)) / w,
            ]
        } else if at(0, 0) >= at(1, 1) && at(0, 0) >= at(2, 2) {
            let s = (1.0 + at(0, 0) - at(1, 1) - at(2, 2)).sqrt();
            [
                (at(2, 1) - at(1, 2)) / s,
                s,
                (at(0, 1) + at(1, 0)) / s,
                (at(0, 2) + at(2, 0)) / s,
            ]
        } else if at(1, 1) >= at(2, 2) {
            let s = (1.0 + at(1, 1) - at(0, 0) - at(2, 2)).sqrt();
            [
                (at(0, 2) - at(2, 0)) / s,
                (at(0, 1) + at(1, 0)) / s,
                s,
                (at(1, 2) + at(2, 1)) / s,
            ]
        } else {
            let s = (1.0 + at(2, 2) - at(0, 0) - at(1, 1)).sqrt();
            [
                (at(1, 0) - at(0, 1)) / s,
                (at(0, 2) + at(2, 0)) / s,
                (at(1, 2) + at(2, 1)) / s,
                s,
            ]
        };
        let big = q.iter().fold(0.0_f64, |a, c| a.max(c.abs()));
        if !(big.is_finite() && big > 0.0) {
            return None;
        }
        // The largest component to `2^BITS` (a power of two, exact), each rounded to an integer.
        let unit = scx_num::fmath::powi(2.0, BITS) / big;
        let [w, a, b, c] = q.map(|x| (x * unit).round());
        let m = [
            [
                w * w + a * a - b * b - c * c,
                2.0 * (a * b - w * c),
                2.0 * (a * c + w * b),
            ],
            [
                2.0 * (a * b + w * c),
                w * w - a * a + b * b - c * c,
                2.0 * (b * c - w * a),
            ],
            [
                2.0 * (a * c - w * b),
                2.0 * (b * c + w * a),
                w * w - a * a - b * b + c * c,
            ],
        ];
        let scale = w * w + a * a + b * b + c * c;
        (scale > 0.0).then_some(Self { m, scale })
    }

    /// `M^T x / λ^k`: a vector of the mapped sheet's back in the sheet's axes, `k = 2` for a
    /// tangent (`M^{-1} = M^T / λ^2`), 1 for the normal and its turns (`R^{-1} = M^T / λ`).
    pub(super) fn back(&self, x: Vec3<Ivl>, k: u32) -> Vec3<Ivl> {
        let [r0, r1, r2] = self.m;
        let col = |j: usize| {
            let e = |row: [f64; 3]| Ivl::from(row.get(j).copied().unwrap_or(0.0));
            e(r0) * x.x + e(r1) * x.y + e(r2) * x.z
        };
        let mut out = Vec3::new(col(0), col(1), col(2));
        for _ in 0..k {
            out = out.map(|c| c / Ivl::from(self.scale));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;

    /// The bits of the quaternion's components keep `M`'s entries below the double's 53.
    #[test]
    fn the_entries_fit_a_double() {
        assert_eq!(
            2 * BITS + 2,
            i32::try_from(f64::MANTISSA_DIGITS).unwrap() - 1
        );
    }

    /// `M M^T = λ^2 I`, for frames in every octant and the axes themselves, and the
    /// rotation takes `x` near the first axis and `z` near the third.
    #[test]
    fn the_similarity_is_exact_and_turns_the_frame_onto_the_axes() {
        let frames = [
            (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)),
            (Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
            (Vec3::new(-0.3, 0.8, 0.1), Vec3::new(0.2, 0.1, 0.97)),
            (Vec3::new(0.7, -0.7, 0.1), Vec3::new(-0.5, -0.5, -0.7)),
            (Vec3::new(-1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, -1.0)),
            (Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, -1.0, 0.0)),
        ];
        for (x, z) in frames {
            let a = Aligned::onto(x, z).unwrap();
            for i in 0..3 {
                for k in 0..3 {
                    let dot: f64 = (0..3).map(|j| a.m[i][j] * a.m[k][j]).sum();
                    let want = if i == k { a.scale * a.scale } else { 0.0 };
                    // The entries are exact; the test's own sum of products, near `λ^2 ~ 2^104`,
                    // rounds to a few units of `λ^2 ε`.
                    assert!(
                        (dot - want).abs() <= a.scale * a.scale * f64::EPSILON * 4.0,
                        "{x:?} {z:?}: {dot} vs {want}"
                    );
                }
            }
            let apply = |v: Vec3| {
                let r = |row: [f64; 3]| (row[0] * v.x + row[1] * v.y + row[2] * v.z) / a.scale;
                Vec3::new(r(a.m[0]), r(a.m[1]), r(a.m[2]))
            };
            let (xu, zu) = (
                x.normalized().unwrap().as_vec(),
                z.normalized().unwrap().as_vec(),
            );
            let on_z = apply(zu);
            assert!(
                (on_z - Vec3::new(0.0, 0.0, 1.0)).length() < 1e-6,
                "{on_z:?}"
            );
            let on_x = apply(xu - zu * xu.dot(zu));
            assert!(
                on_x.y.abs() < 1e-6 && on_x.z.abs() < 1e-6 && on_x.x > 0.0,
                "{on_x:?}"
            );
        }
    }

    /// `back` undoes the map: a vector mapped by `M / λ` and taken back lands in an interval
    /// round itself.
    #[test]
    fn back_encloses_the_vector_it_was_mapped_from() {
        let a = Aligned::onto(Vec3::new(0.3, -0.2, 0.9), Vec3::new(0.6, 0.7, -0.1)).unwrap();
        let v = Vec3::new(1.5, -2.25, 0.125);
        let mapped = |k: i32| {
            let r = |row: [f64; 3]| {
                (Ivl::from(row[0]) * Ivl::from(v.x)
                    + Ivl::from(row[1]) * Ivl::from(v.y)
                    + Ivl::from(row[2]) * Ivl::from(v.z))
                    / Ivl::from(scx_num::fmath::powi(a.scale, 1 - k))
            };
            Vec3::new(r(a.m[0]), r(a.m[1]), r(a.m[2]))
        };
        // a normal: R v = M v / λ, back by M^T / λ
        let n = a.back(mapped(0), 1);
        // a tangent: M v, back by M^T / λ^2
        let t = a.back(mapped(1), 2);
        for w in [n, t] {
            for (c, x) in [(w.x, v.x), (w.y, v.y), (w.z, v.z)] {
                assert!(c.lo <= x && x <= c.hi && c.hi - c.lo < 1e-12, "{c:?} {x}");
            }
        }
    }
}
