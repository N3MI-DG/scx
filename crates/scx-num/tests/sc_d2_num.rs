// Written for solidcorex. Apache-2.0.
//! Solidcore's numeric blend tests (`solidcore-kernel/src/blend/blend_setback.rs` and
//! `blend/fillet_section/certificate.rs`, SolidCraft 22d4cd3e4c, row PF5057 batch D2) as scx
//! tests of the same helpers: the setback's least squares (`scx_num::dense::least_squares`)
//! and a Taylor model past its coefficients (`scx_num::taylor_model::TmN`). Each test names
//! the solidcore test it restates.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::panic,
    clippy::arithmetic_side_effects
)]

use scx_num::dense::least_squares;
use scx_num::interval::Ivl;
use scx_num::matrix::Matrix;
use scx_num::taylor_model::TmN;

/// A small deterministic generator (splitmix64) of numbers in `[-1, 1)`.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }

    fn many(&mut self, n: usize) -> Vec<f64> {
        (0..n).map(|_| self.next()).collect()
    }
}

/// `A x` for the row-major `a` of `rows x cols`.
fn times(a: &[f64], rows: usize, cols: usize, x: &[f64]) -> Vec<f64> {
    (0..rows)
        .map(|i| (0..cols).map(|j| a[i * cols + j] * x[j]).sum())
        .collect()
}

/// `blend_setback.rs::least_squares_has_the_bits_of_its_column_by_column_reflections`: the
/// pin's test holds its row-form speed-up to the bits of its column-by-column reflections;
/// scx's `least_squares` is the column-by-column form, so here it is held to the systems'
/// truths over the pin's sizes (1 x 1 up to 432 x 30): a consistent system built from a chosen
/// `x` gives that `x` back, and an inconsistent one leaves a residual square to every column
/// (the normal equations). Fewer rows than columns, and a right-hand side of the wrong length,
/// have no solution.
#[test]
fn least_squares_has_the_bits_of_its_column_by_column_reflections() {
    let mut values = Rng(0x2545_f491_4f6c_dd1d);
    let mut solved = 0;
    for (rows, cols) in [(1, 1), (3, 2), (6, 6), (25, 7), (120, 18), (432, 30)] {
        for _ in 0..4 {
            let a = values.many(rows * cols);
            let m = Matrix::from_row_major(rows, cols, a.clone()).unwrap();
            let want = values.many(cols);
            let b = times(&a, rows, cols, &want);
            let x = least_squares(&m, &b, 1e-12).unwrap();
            let scale = want.iter().fold(1.0_f64, |s, w| s.max(w.abs()));
            for (g, w) in x.iter().zip(&want) {
                assert!(
                    (g - w).abs() <= 1e-9 * scale,
                    "{rows} x {cols}: {g} for {w}"
                );
            }
            // the same system off its range: the residual is square to every column
            let c = values.many(rows);
            let y = least_squares(&m, &c, 1e-12).unwrap();
            let r: Vec<f64> = times(&a, rows, cols, &y)
                .iter()
                .zip(&c)
                .map(|(l, r)| l - r)
                .collect();
            let size = r.iter().map(|v| v * v).sum::<f64>().sqrt() * (rows as f64).sqrt();
            for j in 0..cols {
                let dot: f64 = (0..rows).map(|i| a[i * cols + j] * r[i]).sum();
                assert!(
                    dot.abs() <= 1e-10 * (1.0 + size),
                    "{rows} x {cols}, column {j}: {dot}"
                );
            }
            solved += 1;
        }
    }
    assert_eq!(solved, 24);
    let wide = Matrix::from_row_major(2, 3, vec![1.0; 6]).unwrap();
    assert_eq!(least_squares(&wide, &[1.0, 1.0], 1e-12), None);
    let tall = Matrix::from_row_major(3, 2, vec![1.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    assert_eq!(least_squares(&tall, &[1.0, 1.0], 1e-12), None);
}

/// `certificate.rs::a_centred_model_past_its_scratch_keeps_its_top_term`: a Taylor model
/// whose order passes its coefficients keeps its top term. `t^9` held in three coefficients
/// (its term in the remainder), and `t^5 t^4` multiplied in six (the product's top term past
/// them), each enclose `t^9` at `t = -1` and `t = 1`: -1 and 1.
#[test]
fn a_centred_model_past_its_scratch_keeps_its_top_term() {
    let mut nine = [0.0; 10];
    nine[9] = 1.0;
    let held = TmN::<3>::from_points(&nine);
    let mut five = [0.0; 6];
    five[5] = 1.0;
    let mut four = [0.0; 5];
    four[4] = 1.0;
    let product = TmN::<6>::from_points(&five) * TmN::<6>::from_points(&four);
    for t in [-1.0, 1.0] {
        let want = if t > 0.0 { 1.0 } else { -1.0 };
        for (name, e) in [("held", held.at(t)), ("product", product.at(t))] {
            let e: Ivl = e;
            assert!(
                e.lo <= want && want <= e.hi,
                "{name} at t {t}: {e:?} misses {want}"
            );
        }
    }
}
