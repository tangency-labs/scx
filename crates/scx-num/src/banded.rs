// Written for solidcorex. Apache-2.0.
//! The solve of a banded system whose pivots must stay positive: the normal equations of a
//! least-squares fit, or any system the caller knows is positive definite (row `LP3-E`; the
//! pin's `spline::solve_banded`).
//!
//! The matrix is `size` by `size` with half-width `band`, held as `size` rows of
//! `2 * band + 1` numbers, row `i` holding `A[i][j]` at column `j - i + band`; the cells that
//! fall outside the matrix are ignored. It is decomposed by Doolittle's LU in place over that
//! band, with no pivoting, in `size * band^2` operations and `size * (2 * band + 1)` storage:
//! a dense LU of the same system is `size^3` and `size^2`. Without pivoting the decomposition
//! is sound only for a matrix whose pivots stay away from zero, so every pivot is checked to
//! be at least `least_pivot` of the largest diagonal number, and positive; a matrix that is
//! not positive definite to within that share is refused ([`BandedError::NotDefinite`]).
//! The test bounds no error: an ill-conditioned matrix can pass it.
//!
//! The pin scales the equations first so that the largest diagonal number is
//! `LU_TOL / least_pivot`, which makes its absolute pivot test `LU_TOL` the relative one. Here
//! the test is relative from the start, and the equations are not scaled: the same refusals,
//! the same solution to within rounding.

use core::fmt;

use crate::error::ErrorKind;

/// The solution `x` of `A x = right` for the banded `size` by `size` matrix `rows` of half-width
/// `band` (module docs). Every pivot of the decomposition must be a number at least
/// `least_pivot` times the largest diagonal number (the share the matrix may lose to
/// cancellation, `1e-14` for the normal equations of a fit).
///
/// # Errors
///
/// [`BandedError::Shape`] for no unknowns, `rows` or `right` not of the sizes the matrix
/// takes, or a `least_pivot` not above zero; [`BandedError::NotFinite`] for a number (a cell
/// outside the matrix included), a pivot or a result that is not finite;
/// [`BandedError::NoDiagonal`] where no diagonal number is above zero;
/// [`BandedError::NotDefinite`] for a pivot below the share, or not positive.
pub fn solve_banded(
    size: usize,
    band: usize,
    rows: &[f64],
    right: &[f64],
    least_pivot: f64,
) -> Result<Vec<f64>, BandedError> {
    solve_banded_many(size, band, rows, right.as_chunks::<1>().0, least_pivot)
        .map(Vec::into_flattened)
}

/// Solve `A X = B` for N right sides with one band decomposition.
/// The matrix, pivot test and per-column arithmetic follow [`solve_banded`].
/// Each array holds one row of B or X. The input matrix is copied once.
/// Substitution costs O(size × (band + 1) × N) in addition to the factorization.
///
/// # Errors
///
/// As for [`solve_banded`]. Zero columns give [`BandedError::Shape`].
/// A failure in any column rejects the entire batch.
pub fn solve_banded_many<const N: usize>(
    size: usize,
    band: usize,
    rows: &[f64],
    right: &[[f64; N]],
    least_pivot: f64,
) -> Result<Vec<[f64; N]>, BandedError> {
    let shape = BandedError::Shape { size, band };
    let width = band
        .checked_mul(2)
        .and_then(|w| w.checked_add(1))
        .ok_or(shape)?;
    if size == 0
        || N == 0
        || size.checked_mul(width) != Some(rows.len())
        || right.len() != size
        || least_pivot.is_nan()
        || least_pivot <= 0.0
    {
        return Err(shape);
    }
    if rows
        .iter()
        .chain(right.as_flattened())
        .any(|v| !v.is_finite())
    {
        return Err(BandedError::NotFinite);
    }
    let largest = (0..size)
        .filter_map(|i| rows.get(i * width + band))
        .fold(0.0, |m: f64, d| m.max(d.abs()));
    let floor = largest * least_pivot;
    if !(largest > 0.0 && floor > 0.0 && floor.is_finite()) {
        return Err(BandedError::NoDiagonal);
    }
    let mut a = rows.to_vec();
    let mut x = right.to_vec();
    let cell = |i: usize, j: usize| i * width + band + j - i;
    // Doolittle by columns: the multipliers `L[i][k]` replace `A[i][k]`, and each row below
    // the pivot loses its multiple of the pivot row (`j` within the band of both).
    for k in 0..size {
        let pivot = a.get(cell(k, k)).copied().unwrap_or(f64::NAN);
        // Elimination can overflow even with finite inputs. Dividing by
        // an infinite pivot can leave a finite zero in every column.
        if !pivot.is_finite() {
            return Err(BandedError::NotFinite);
        }
        if pivot < floor {
            return Err(BandedError::NotDefinite { row: k, pivot });
        }
        let end = (k + band + 1).min(size);
        for i in k + 1..end {
            let m = a.get(cell(i, k)).copied().unwrap_or(0.0) / pivot;
            if let Some(c) = a.get_mut(cell(i, k)) {
                *c = m;
            }
            if m != 0.0 {
                // Both slices cover columns k+1..end. Split at the start of
                // the lower row so the update has no aliasing or inner bounds checks.
                // Since k < i < end <= min(size, k + band + 1), these columns
                // fit both bands. After the shape checks above, a failed lookup
                // here or in substitution would be an indexing bug.
                let (above, below) = a.split_at_mut_checked(i * width).ok_or(shape)?;
                let top = above.get(cell(k, k + 1)..cell(k, end)).ok_or(shape)?;
                let start = band + k + 1 - i;
                let row = below.get_mut(start..start + top.len()).ok_or(shape)?;
                for (c, up) in row.iter_mut().zip(top) {
                    *c -= m * up;
                }
                // A row of X may be wider than the stack: update it in place.
                let (above, below) = x.split_at_mut_checked(i).ok_or(shape)?;
                let top = above.get(k).ok_or(shape)?;
                for (v, y) in below.first_mut().ok_or(shape)?.iter_mut().zip(top) {
                    *v -= m * y;
                }
            }
        }
    }
    // `U x = y` from the bottom: the forward substitution above rode along with the rows.
    for i in (0..size).rev() {
        let (rest, solved) = x.split_at_mut_checked(i + 1).ok_or(shape)?;
        let row = rest.last_mut().ok_or(shape)?;
        for (j, below) in (i + 1..(i + band + 1).min(size)).zip(solved.iter()) {
            let u = *a.get(cell(i, j)).ok_or(shape)?;
            for (value, y) in row.iter_mut().zip(below) {
                *value -= u * y;
            }
        }
        let d = a.get(cell(i, i)).copied().unwrap_or(f64::NAN);
        for value in row {
            *value /= d;
        }
    }
    if x.as_flattened().iter().any(|v| !v.is_finite()) {
        return Err(BandedError::NotFinite);
    }
    Ok(x)
}

/// Why a banded system is not solved.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BandedError {
    /// No unknowns, a matrix or right side that is not the size the band gives, or a least
    /// pivot not above zero.
    Shape {
        /// The unknowns asked.
        size: usize,
        /// The half-width asked.
        band: usize,
    },
    /// A matrix entry, right side, pivot or solution entry is not finite.
    NotFinite,
    /// No diagonal number is above zero, so the pivots have no scale.
    NoDiagonal,
    /// A pivot is below the share of the largest diagonal number asked, or is not positive:
    /// the matrix is not positive definite to within the rounding of its numbers.
    NotDefinite {
        /// The row whose pivot failed.
        row: usize,
        /// The finite pivot below the required floor.
        pivot: f64,
    },
}

impl BandedError {
    /// The cause's kind (research 62 §10): a refused request.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Shape { .. } => "banded_shape",
            Self::NotFinite => "banded_not_finite",
            Self::NoDiagonal => "banded_no_diagonal",
            Self::NotDefinite { .. } => "banded_not_definite",
        }
    }
}

impl fmt::Display for BandedError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Shape { size, band } => write!(
                f,
                "a banded system of {size} unknowns and half-width {band} is not the size given"
            ),
            Self::NotFinite => f.write_str("the banded system holds a number that is not finite"),
            Self::NoDiagonal => {
                f.write_str("no diagonal number of the banded system is above zero")
            }
            Self::NotDefinite { row, pivot } => write!(
                f,
                "the banded system is not positive definite: row {row}'s pivot is {pivot}"
            ),
        }
    }
}

impl std::error::Error for BandedError {}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::matrix::Matrix;

    #[test]
    fn one_factorization_for_several_right_sides() {
        let a = [0., 2., -1., -1., 2., -1., -1., 2., 0.];
        let b = [[1., 0., -2.], [0., 2., 0.], [1., 0., 2.]];
        let x = solve_banded_many(3, 1, &a, &b, 1e-14).unwrap();
        let want = [[1., 1., -1.], [1., 2., 0.], [1., 1., 1.]];
        for j in 0..3 {
            let y = solve_banded(3, 1, &a, &b.map(|r| r[j]), 1e-14).unwrap();
            for i in 0..3 {
                assert_eq!(x[i][j].to_bits(), y[i].to_bits());
                assert!((x[i][j] - want[i][j]).abs() < 1e-14);
            }
        }
    }

    /// One row of X is 1 MiB here and the stack half of that: no row may be copied to it.
    #[test]
    #[cfg_attr(target_os = "wasi", ignore = "wasi has no threads")]
    fn a_row_wider_than_the_stack_is_solved_in_place() {
        const N: usize = 1 << 17;
        let wide = || {
            let one = vec![2.0; N];
            let x = solve_banded_many::<N>(1, 0, &[2.0], one.as_chunks().0, 1e-14).unwrap();
            assert!(x.as_flattened().iter().all(|v| *v == 1.0));
            // [[2, -1], [-1, 2]] X = 1 runs both substitutions
            let two = vec![1.0; 2 * N];
            let a = [0., 2., -1., -1., 2., 0.];
            let x = solve_banded_many::<N>(2, 1, &a, two.as_chunks().0, 1e-14).unwrap();
            assert_eq!(x.as_flattened().len(), 2 * N);
            assert!(x.as_flattened().iter().all(|v| *v == 1.0));
        };
        let thread = std::thread::Builder::new().stack_size(1 << 19);
        thread.spawn(wide).unwrap().join().unwrap();
    }

    #[test]
    fn refuse_the_whole_batch_on_an_empty_or_bad_column() {
        let a = [2., 4.];
        let solve = |b: &[[f64; 2]]| solve_banded_many(2, 0, &a, b, 1e-14);
        assert_eq!(
            solve(&[[2., -2.], [4., 0.]]).unwrap(),
            [[1., -1.], [1., 0.]]
        );
        assert!(matches!(
            solve_banded_many(2, 0, &a, &[[]; 2], 1e-14),
            Err(BandedError::Shape { .. })
        ));
        assert_eq!(
            solve(&[[1., 2.], [3., f64::NAN]]),
            Err(BandedError::NotFinite)
        );
        assert_eq!(
            solve_banded_many(1, 0, &[0.5], &[[1., f64::MAX]], 1e-14),
            Err(BandedError::NotFinite)
        );
    }

    /// The banded rows of the dense row-major `a`.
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

    /// A symmetric diagonally dominant matrix of half-width `band`, from a fixed pattern.
    fn spd(n: usize, band: usize) -> Vec<f64> {
        let mut a = vec![0.0; n * n];
        for i in 0..n {
            for j in i.saturating_sub(band)..(i + band + 1).min(n) {
                let v = if i == j {
                    2.0 * band as f64 + 1.0 + (i % 3) as f64
                } else {
                    -1.0 + 0.125 * ((i + j) % 4) as f64
                };
                a[i * n + j] = v;
            }
        }
        for i in 0..n {
            for j in 0..i {
                a[i * n + j] = a[j * n + i];
            }
        }
        a
    }

    #[test]
    fn it_agrees_with_the_dense_solve() {
        for (n, band) in [(1, 0), (2, 1), (7, 1), (12, 3), (40, 3), (9, 8)] {
            let a = spd(n, band);
            let b: Vec<f64> = (0..n).map(|i| 1.0 + 0.5 * i as f64).collect();
            let got = solve_banded(n, band, &rows_of(&a, n, band), &b, 1e-14).unwrap();
            let want = Matrix::from_row_major(n, n, a.clone())
                .unwrap()
                .solve_linear_system(&b)
                .unwrap()
                .x;
            for (g, w) in got.iter().zip(&want) {
                assert!(
                    (g - w).abs() <= 1e-12 * (1.0 + w.abs()),
                    "{n} {band}: {g} {w}"
                );
            }
            // and the residual is at rounding
            for i in 0..n {
                let r: f64 = (0..n).map(|j| a[i * n + j] * got[j]).sum::<f64>() - b[i];
                assert!(
                    r.abs() <= 1e-12 * (1.0 + b[i].abs()),
                    "{n} {band} row {i}: {r}"
                );
            }
        }
    }

    /// The pin's test: `[[2,-1,0],[-1,2,-1],[0,-1,2]] x = [1,0,1]` has `x = [1,1,1]`; a singular
    /// matrix and rows of the wrong length are refused.
    #[test]
    fn a_banded_solve_with_a_known_solution() {
        let rows = [0.0, 2.0, -1.0, -1.0, 2.0, -1.0, -1.0, 2.0, 0.0];
        let x = solve_banded(3, 1, &rows, &[1.0, 0.0, 1.0], 1e-14).unwrap();
        for v in &x {
            assert!((v - 1.0).abs() < 1e-12, "{x:?}");
        }
        let flat = [0.0, 1.0, 1.0, 1.0, 1.0, 0.0];
        assert_eq!(
            solve_banded(2, 1, &flat, &[1.0, 1.0], 1e-14)
                .unwrap_err()
                .name(),
            "banded_not_definite"
        );
        assert_eq!(
            solve_banded(3, 1, &rows[..8], &[1.0, 0.0, 1.0], 1e-14)
                .unwrap_err()
                .name(),
            "banded_shape"
        );
    }

    #[test]
    fn a_matrix_that_is_not_positive_definite_is_refused_by_name() {
        let name = |r: Result<Vec<f64>, BandedError>| r.unwrap_err().name();
        // [[1, 2], [2, 1]]: the second pivot is -3
        let rows = [0.0, 1.0, 2.0, 2.0, 1.0, 0.0];
        assert_eq!(
            name(solve_banded(2, 1, &rows, &[1.0, 1.0], 1e-14)),
            "banded_not_definite"
        );
        // a pivot below the share of the largest diagonal number
        let flat = [0.0, 1.0, 0.0, 0.0, 1e-16, 0.0];
        assert_eq!(
            name(solve_banded(2, 1, &flat, &[1.0, 1.0], 1e-14)),
            "banded_not_definite"
        );
        assert_eq!(
            name(solve_banded(2, 1, &[0.0; 6], &[1.0, 1.0], 1e-14)),
            "banded_no_diagonal"
        );
        let ok = [0.0, 2.0, 0.5, 0.5, 2.0, 0.0];
        assert_eq!(
            name(solve_banded(2, 1, &ok[..5], &[1.0, 1.0], 1e-14)),
            "banded_shape"
        );
        assert_eq!(name(solve_banded(0, 1, &[], &[], 1e-14)), "banded_shape");
        assert_eq!(
            name(solve_banded(2, 1, &ok, &[1.0, f64::NAN], 1e-14)),
            "banded_not_finite"
        );
        assert!(solve_banded(2, 1, &ok, &[1.0, 1.0], 1e-14).is_ok());
    }

    /// Cells outside the matrix are ignored but must still be numbers.
    #[test]
    fn cells_outside_the_matrix_do_not_count() {
        let a = [9.0, 2.0, 0.5, 0.5, 2.0, 9.0];
        let x = solve_banded(2, 1, &a, &[1.0, 1.0], 1e-14).unwrap();
        assert!((2.0 * x[0] + 0.5 * x[1] - 1.0).abs() < 1e-15);
    }
}
