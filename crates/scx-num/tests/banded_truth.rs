// Written for solidcorex. Apache-2.0.
//! `solve_banded` against a known solution (TG30, LP3-E; the pin's `solve_banded` has one
//! tridiagonal test): a seeded sweep of banded systems of every half-width, symmetric positive
//! definite and not symmetric, each built from a chosen `x` so the answer is known, and the
//! least-pivot share met from both sides.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::panic,
    clippy::arithmetic_side_effects
)]

use scx_num::banded::{BandedError, solve_banded, solve_banded_many};
use scx_num::matrix::Matrix;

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
}

/// A random banded matrix, dense row-major, strictly diagonally dominant (so positive
/// definite when `symmetric`, and with pivots well away from zero when not).
fn banded(n: usize, band: usize, symmetric: bool, rng: &mut Rng) -> Vec<f64> {
    let mut a = vec![0.0; n * n];
    for i in 0..n {
        for j in i.saturating_sub(band)..(i + band + 1).min(n) {
            if i != j {
                a[i * n + j] = rng.next();
            }
        }
    }
    if symmetric {
        for i in 0..n {
            for j in 0..i {
                a[i * n + j] = a[j * n + i];
            }
        }
    }
    for i in 0..n {
        let off: f64 = (0..n).filter(|&j| j != i).map(|j| a[i * n + j].abs()).sum();
        a[i * n + i] = off + 0.5 + 2.0 * rng.next().abs();
    }
    a
}

fn rows_of(a: &[f64], n: usize, band: usize) -> Vec<f64> {
    let width = 2 * band + 1;
    let mut rows = vec![0.0; n * width];
    for i in 0..n {
        for c in 0..width {
            if let Some(j) = (i + c).checked_sub(band)
                && j < n
            {
                rows[i * width + c] = a[i * n + j];
            }
        }
    }
    rows
}

#[test]
fn a_seeded_sweep_of_banded_systems_recovers_its_known_solution_and_the_dense_solve() {
    let mut rng = Rng(0x7A11);
    // Keep the original matrix and first-column sequence unchanged.
    let mut loads = Rng(0x3B17);
    let mut solved = 0;
    for symmetric in [true, false] {
        for band in [0, 1, 2, 3, 5, 8] {
            for n in [1, 2, band + 1, 2 * band + 3, 17, 40] {
                for _ in 0..6 {
                    let a = banded(n, band, symmetric, &mut rng);
                    let x: Vec<f64> = (0..n).map(|_| 4.0 * rng.next()).collect();
                    let b: Vec<f64> = (0..n)
                        .map(|i| (0..n).map(|j| a[i * n + j] * x[j]).sum())
                        .collect();
                    let what = format!("sym {symmetric} n {n} band {band}");
                    let rows = rows_of(&a, n, band);
                    let got = solve_banded(n, band, &rows, &b, 1e-14)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let known: Vec<_> = x
                        .iter()
                        .map(|&v| [v, 4.0 * loads.next(), 4.0 * loads.next()])
                        .collect();
                    let rhs: Vec<[f64; 3]> = (0..n)
                        .map(|i| {
                            std::array::from_fn(|c| {
                                (0..n).map(|j| a[i * n + j] * known[j][c]).sum()
                            })
                        })
                        .collect();
                    let batch = solve_banded_many(n, band, &rows, &rhs, 1e-14)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    // Each column alone gives the same numbers, bit for bit.
                    for c in 0..3 {
                        let alone: Vec<f64> = rhs.iter().map(|r| r[c]).collect();
                        let alone = solve_banded(n, band, &rows, &alone, 1e-14)
                            .unwrap_or_else(|e| panic!("{what} column {c}: {e:?}"));
                        for i in 0..n {
                            assert_eq!(
                                batch[i][c].to_bits(),
                                alone[i].to_bits(),
                                "{what} row {i} column {c}"
                            );
                        }
                    }
                    let dense = Matrix::from_row_major(n, n, a.clone())
                        .unwrap()
                        .solve_linear_system(&b)
                        .unwrap()
                        .x;
                    for i in 0..n {
                        // Diagonal dominance keeps the condition number small.
                        assert_eq!(batch[i][0].to_bits(), got[i].to_bits(), "{what} row {i}");
                        for c in 0..3 {
                            assert!(
                                (batch[i][c] - known[i][c]).abs() <= 1e-11,
                                "{what} row {i} column {c}: {} expected {}",
                                batch[i][c],
                                known[i][c]
                            );
                        }
                        assert!(
                            (got[i] - x[i]).abs() <= 1e-11,
                            "{what}: {} {}",
                            got[i],
                            x[i]
                        );
                        assert!(
                            (got[i] - dense[i]).abs() <= 1e-11,
                            "{what}: {} dense {}",
                            got[i],
                            dense[i]
                        );
                    }
                    solved += 1;
                }
            }
        }
    }
    assert_eq!(solved, 2 * 6 * 6 * 6);
}

#[test]
fn an_overflowed_pivot_cannot_give_a_finite_answer() {
    // A = [[1, t], [-t, 1]]. Its second pivot is 1 + t². Dividing by
    // infinity would give two zeros for (0, t), whose first solution
    // component is -t² / (1 + t²), close to -1.
    let t = 1e200;
    let rows = [0., 1., t, -t, 1., 0.];
    assert_eq!(
        solve_banded(2, 1, &rows, &[0., t], 1e-14),
        Err(BandedError::NotFinite)
    );
    assert_eq!(
        solve_banded_many(2, 1, &rows, &[[0., 0., 0.], [t, -t, 1.]], 1e-14),
        Err(BandedError::NotFinite)
    );
}

/// A pivot that overflowed downwards, or lost its number, is refused as not finite. The second
/// matrix has every pivot 1, so "not positive definite" would be false of it.
#[test]
fn a_pivot_overflowed_downwards_or_lost_is_not_finite() {
    let t = 1e200;
    // [[1, t], [t, 1]]: the second pivot is 1 - t^2, below every finite number.
    assert_eq!(
        solve_banded(2, 1, &[0., 1., t, t, 1., 0.], &[1., 1.], 1e-14),
        Err(BandedError::NotFinite)
    );
    // [[1, 0, -t], [0, 1, t], [t, t, 1]]: the last pivot is 1 + t^2 - t^2 = 1, computed as
    // infinity less infinity.
    let rows = [
        [0., 0., 1., 0., -t],
        [0., 0., 1., t, 0.],
        [t, t, 1., 0., 0.],
    ]
    .concat();
    assert_eq!(
        solve_banded(3, 2, &rows, &[1.; 3], 1e-14),
        Err(BandedError::NotFinite)
    );
}

/// `[[1, 1], [1, 1 + e]]` loses all but `e` of its second pivot (`(1 + e) - 1 * 1`), and its
/// largest diagonal number is `1 + e`: with the share `s`, a pivot `e = s / 2` is below the
/// floor `s (1 + e)` and a pivot `e = 2 s` is above it. The same with the pair as the
/// last rows of a wider band, the first rows being a well-conditioned block.
#[test]
fn a_pivot_at_half_and_twice_the_least_pivot_share_is_refused_and_solved() {
    let s = 1e-6;
    for band in [1, 2, 4] {
        let n = band + 3;
        for (e, ok) in [(0.5 * s, false), (2.0 * s, true)] {
            // Rows 0.. are 1 on the diagonal; the last two are the pair, coupled to each other
            // only (the band is wider than they need).
            let mut a = vec![0.0; n * n];
            for i in 0..n - 2 {
                a[i * n + i] = 1.0;
            }
            a[(n - 2) * n + n - 2] = 1.0;
            a[(n - 2) * n + n - 1] = 1.0;
            a[(n - 1) * n + n - 2] = 1.0;
            a[(n - 1) * n + n - 1] = 1.0 + e;
            let b = vec![1.0; n];
            let got = solve_banded(n, band, &rows_of(&a, n, band), &b, s);
            let what = format!("band {band} e {e}");
            if ok {
                let x = got.unwrap_or_else(|er| panic!("{what}: {er:?}"));
                // [[1, 1], [1, 1 + e]] (u, v) = (1, 1): v = 0, u = 1.
                for v in &x[..n - 1] {
                    assert!((v - 1.0).abs() <= 1e-9, "{what}: {x:?}");
                }
                assert!(x[n - 1].abs() <= 1e-9, "{what}: {x:?}");
            } else {
                match got {
                    Err(BandedError::NotDefinite { row, pivot }) => {
                        assert_eq!(row, n - 1, "{what}");
                        assert!((pivot - e).abs() <= 1e-12, "{what}: {pivot}");
                    }
                    other => panic!("{what}: {other:?}"),
                }
            }
        }
    }
}
