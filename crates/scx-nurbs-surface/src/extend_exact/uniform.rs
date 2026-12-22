// Written for solidcorex. Apache-2.0.
//! Whether one parameter step past a side is one distance all along it (the pin's
//! `surface/extend/uniform.rs`): [`SideRows::is_square_translates`].
//!
//! The rows across a side are one row moved exactly where the surface is `R(r) + T(s)`. Its
//! metric is then `|R'|^2 dr^2 + 2 R' . T' dr ds + |T'|^2 ds^2`, and where every leg of `R` is
//! square to every leg of `T` the cross term is zero: the rows are the surface's shortest paths
//! from the side, so one length on each is one distance from the side. Every continuation
//! ([`SideRows::grown`]) keeps a row's extension in the affine span of the row and commutes
//! with moving the row, so what is proved on the source's net holds past the side.
//!
//! Both are proved exactly, in expansions: a net that is that but for a rounding is said not
//! to be, and its caller measures the distance all along instead, the same answer by a longer
//! way.

use scx_num::expansion::Expansion;

use super::{H, SideRows};

impl SideRows {
    /// Whether the rows across the side are translates of one another, square to the direction
    /// they are moved in: a step past the side is then the same distance across the surface at
    /// every point of it, in every continuity (module docs; the pin's
    /// `rows_are_square_translates`).
    #[must_use]
    pub fn is_square_translates(&self) -> bool {
        let rows = &self.local.rows;
        translates(rows) && square_to_their_translation(rows)
    }
}

/// Whether every leg of the row `points` with `weights` (from its first point to each other)
/// is square to `along`, proved exactly: the curve lies in a plane square to `along`, so its
/// extrusion along it has square rows both ways (the pin's `legs_square_to` on a generator's
/// own net).
#[must_use]
pub fn square_to(points: &[[f64; 3]], along: [f64; 3]) -> bool {
    let finite = |p: &[f64; 3]| p.iter().all(|x| x.is_finite());
    let Some((first, rest)) = points.split_first() else {
        return false;
    };
    finite(first)
        && finite(&along)
        && rest.iter().all(|p| {
            finite(p)
                && first
                    .iter()
                    .zip(p)
                    .zip(along)
                    .fold(Expansion::default(), |sum, ((&a, &b), t)| {
                        sum.add(&Expansion::difference(b, a).mul(&Expansion::of(t)))
                    })
                    .sign()
                    == 0
        })
}

/// `a b c d`, exactly.
fn product4(a: f64, b: f64, c: f64, d: f64) -> Expansion {
    let of = Expansion::of;
    of(a).mul(&of(b)).mul(&of(c)).mul(&of(d))
}

/// `a b - c d`, exactly.
fn cross_diff(a: f64, b: f64, c: f64, d: f64) -> Expansion {
    let of = Expansion::of;
    of(a).mul(&of(b)).sub(&of(c).mul(&of(d)))
}

/// Whether every coordinate of `h` is finite and its weight positive.
fn proper(h: &H) -> bool {
    h.iter().all(|x| x.is_finite()) && h[3] > 0.0
}

/// Whether `rows` (homogeneous, each along the extended direction) are one row moved in 3D and
/// weighted as one (the pin's `translates`): every row as long as the first, every weight
/// positive, each row's weights the first's times one factor (`w_ij w_00 = w_i0 w_0j`), and
/// each point the first row's moved by the vector its first point is (`P_ij - P_0j = P_i0 -
/// P_00`, decided times the four weights).
fn translates(rows: &[Vec<H>]) -> bool {
    let Some((first, rest)) = rows.split_first() else {
        return false;
    };
    let Some(&h00) = first.first() else {
        return false;
    };
    if !first.iter().all(proper) {
        return false;
    }
    let w00 = h00[3];
    rest.iter().all(|row| {
        let Some(&hi0) = row.first() else {
            return false;
        };
        let wi0 = hi0[3];
        row.len() == first.len()
            && row.iter().all(proper)
            && row.iter().zip(first).all(|(&hij, &h0j)| {
                let (wij, w0j) = (hij[3], h0j[3]);
                cross_diff(wij, w00, wi0, w0j).sign() == 0
                    && hij
                        .into_iter()
                        .zip(h0j)
                        .zip(hi0.into_iter().zip(h00))
                        .take(3)
                        .all(|((pij, p0j), (pi0, p00))| {
                            let moved =
                                product4(pij, w0j, wi0, w00).sub(&product4(p0j, wij, wi0, w00));
                            let by =
                                product4(pi0, wij, w0j, w00).sub(&product4(p00, wij, w0j, wi0));
                            moved.sub(&by).sign() == 0
                        })
            })
    })
}

/// Whether every leg of the first of `rows` is square to the vector each other row is moved by
/// (the pin's `square_to_their_translation`): `(P_0k - P_00) . (P_i0 - P_00) = 0` for every
/// point `k` of the first row and every row `i`, decided times the positive weights.
fn square_to_their_translation(rows: &[Vec<H>]) -> bool {
    let Some((first, rest)) = rows.split_first() else {
        return false;
    };
    let Some(&h00) = first.first() else {
        return false;
    };
    let legs: Vec<[Expansion; 3]> = first.iter().skip(1).map(|&h| from(h00, h)).collect();
    rest.iter().all(|row| {
        row.first().is_some_and(|&h| {
            let t = from(h00, h);
            legs.iter().all(|leg| {
                leg.iter()
                    .zip(&t)
                    .fold(Expansion::default(), |sum, (a, b)| sum.add(&a.mul(b)))
                    .sign()
                    == 0
            })
        })
    })
}

/// The point of `h` less that of `h0`, times both weights, exactly (the pin's `from_first`).
fn from(h0: H, h: H) -> [Expansion; 3] {
    let ([x0, y0, z0, w0], [x, y, z, w]) = (h0, h);
    [(x, x0), (y, y0), (z, z0)].map(|(a, a0)| cross_diff(w0, a, w, a0))
}

#[cfg(test)]
mod tests {
    //! The pin's own tests (`surface/extend/uniform.rs`, solidcore#33017).
    use super::{H, square_to, square_to_their_translation, translates};

    fn row(points: &[[f64; 3]], w: &[f64]) -> Vec<H> {
        points
            .iter()
            .zip(w)
            .map(|(p, &w)| [p[0] * w, p[1] * w, p[2] * w, w])
            .collect()
    }

    const BENT: [[f64; 3]; 3] = [[0.0, 0.0, 0.0], [1.0, 0.5, 0.0], [2.0, 2.0, 0.25]];
    const QUARTER: [[f64; 3]; 3] = [[2.0, 0.0, 0.0], [2.0, 2.0, 0.0], [0.0, 2.0, 0.0]];

    fn moved(p: [[f64; 3]; 3], by: [f64; 3]) -> [[f64; 3]; 3] {
        p.map(|q| [q[0] + by[0], q[1] + by[1], q[2] + by[2]])
    }

    #[test]
    fn rows_moved_by_one_vector_are_translates() {
        let w = [1.0; 3];
        let rows = [
            row(&BENT, &w),
            row(&moved(BENT, [0.0, 0.0, 3.0]), &w),
            row(&moved(BENT, [0.5, -1.0, 6.0]), &w),
        ];
        assert!(translates(&rows));
    }

    /// Two lines up z, at (0.1, 0.7) and (0.3, 0.2): the differences round, but each point of
    /// the second is the first's moved by the same vector.
    #[test]
    fn rows_whose_differences_round_are_still_translates() {
        let a = row(&[[0.1, 0.7, 0.0], [0.1, 0.7, 30.0]], &[1.0; 2]);
        let b = row(&[[0.3, 0.2, 0.0], [0.3, 0.2, 30.0]], &[1.0; 2]);
        assert!(translates(&[a, b]));
    }

    #[test]
    fn rational_rows_with_one_weight_row_moved_are_translates() {
        let w = [1.0, 0.5, 1.0];
        let up = moved(QUARTER, [0.0, 0.0, 4.0]);
        assert!(translates(&[row(&QUARTER, &w), row(&up, &w)]));
    }

    /// The second row's homogeneous points are the moved first's times 2.
    #[test]
    fn rows_weighted_as_one_are_translates() {
        let up = moved(QUARTER, [0.0, 0.0, 4.0]);
        let (a, b) = (row(&QUARTER, &[1.0, 0.5, 1.0]), row(&up, &[2.0, 1.0, 2.0]));
        assert!(translates(&[a, b]));
    }

    /// A quarter circle in z = 0 moved up z is square; moved up z and along x, at a slant.
    #[test]
    fn rows_moved_square_to_their_legs_are_square() {
        let w = [1.0, 0.5, 1.0];
        let a = row(&QUARTER, &w);
        let up = row(&moved(QUARTER, [0.0, 0.0, 4.0]), &w);
        assert!(square_to_their_translation(&[a.clone(), up]));
        let slant = row(&moved(QUARTER, [1.0, 0.0, 4.0]), &w);
        assert!(translates(&[a.clone(), slant.clone()]));
        assert!(!square_to_their_translation(&[a, slant]));
        assert!(square_to(&QUARTER, [0.0, 0.0, 20.0]));
        assert!(!square_to(&QUARTER, [1.0, 0.0, 2.0]));
    }

    #[test]
    fn rows_with_other_weights_are_not_translates() {
        let up = moved(QUARTER, [0.0, 0.0, 4.0]);
        let (a, b) = (row(&QUARTER, &[1.0, 0.5, 1.0]), row(&up, &[1.0, 0.75, 1.0]));
        assert!(!translates(&[a, b]));
    }

    #[test]
    fn a_point_one_ulp_off_is_not_a_translate() {
        let a = row(&BENT, &[1.0; 3]);
        let mut b = row(&moved(BENT, [0.0, 0.0, 3.0]), &[1.0; 3]);
        b[1][1] = b[1][1].next_up();
        assert!(!translates(&[a, b]));
    }

    #[test]
    fn rows_that_turn_are_not_translates() {
        let a = row(&[[1.0, 0.0, 0.0], [1.0, 0.0, 1.0]], &[1.0; 2]);
        let b = row(&[[0.0, 1.0, 0.0], [0.0, 1.0, 2.0]], &[1.0; 2]);
        assert!(!translates(&[a, b]));
    }

    #[test]
    fn rows_of_other_lengths_are_not_translates() {
        let a = row(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], &[1.0; 2]);
        let b = row(
            &[[0.0, 1.0, 0.0], [1.0, 1.0, 0.0], [2.0, 1.0, 0.0]],
            &[1.0; 3],
        );
        assert!(!translates(&[a, b]));
    }
}
