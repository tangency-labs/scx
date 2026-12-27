// Written for solidcorex. Apache-2.0.
//! Two dense solvers for small systems that are not square: every solution of `A x = b`
//! ([`affine_solutions`], elimination with complete pivoting) and the least squares solution
//! of an overdetermined one ([`least_squares`], Householder QR; [`triangular_factor`] its
//! triangle, for several over one matrix). The two solves follow solidcore's
//! (`blend_setback.rs`, `affine_solutions` and `least_squares`). The square solves are
//! [`crate::matrix`]'s.

use crate::limits::fits;
use crate::matrix::Matrix;

/// A pivot at most this, in rows scaled to a largest entry of 1, is none: the rows left are
/// combinations of those before them (solidcore's).
const PIVOT_FLOOR: f64 = 1.0e-10;

/// The solutions of `A x = b`: `origin + Σ y_k directions[k]` for every `y`.
#[derive(Debug, Clone, PartialEq)]
pub struct AffineSolutions {
    /// One solution, with every free unknown zero.
    pub origin: Vec<f64>,
    /// A basis of the solutions of `A x = 0`: one per free unknown, as many as the unknowns
    /// less the rank.
    pub directions: Vec<Vec<f64>>,
}

/// Every solution of `A x = b`, by elimination with complete pivoting on the rows scaled to
/// a largest entry of 1: `None` where the equations left without a pivot miss by more than
/// `tolerance` (in those rows' scale), where `A` has no columns, where `b` is not as long as
/// `A` has rows, where a value of `A`, `b` or the solutions is not finite, or where the
/// directions together are too large to store ([`crate::limits::MAX_ALLOC_BYTES`]).
#[must_use]
#[allow(clippy::neg_cmp_op_on_partial_ord)] // a NaN is refused
pub fn affine_solutions(a: &Matrix, b: &[f64], tolerance: f64) -> Option<AffineSolutions> {
    let n = a.num_columns();
    if n == 0 || b.len() != a.num_rows() || !finite(a.as_slice()) || !finite(b) {
        return None;
    }
    // at least `n` less the rows are free; the rank tells the rest
    let free = n.saturating_sub(a.num_rows());
    if !n.checked_mul(free.max(1)).is_some_and(fits::<f64>) {
        return None;
    }
    // each row with its right-hand side last
    let mut rows: Vec<Vec<f64>> = a
        .as_slice()
        .chunks(n)
        .zip(b)
        .map(|(row, &rhs)| {
            let size = row.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            let by = if size > 0.0 { size } else { 1.0 };
            row.iter().chain([&rhs]).map(|x| x / by).collect()
        })
        .collect();
    let mut unknowns: Vec<usize> = (0..n).collect();
    let mut rank = 0;
    while rank < rows.len() && rank < n {
        let mut best = PIVOT_FLOOR;
        let mut at = None;
        for (i, row) in rows.iter().enumerate().skip(rank) {
            for (j, x) in row.iter().enumerate().take(n).skip(rank) {
                if x.abs() > best {
                    best = x.abs();
                    at = Some((i, j));
                }
            }
        }
        let Some((i, j)) = at else {
            break;
        };
        rows.swap(i, rank);
        if j != rank {
            for row in &mut rows {
                row.swap(j, rank);
            }
            unknowns.swap(j, rank);
        }
        let pivot = rows.get(rank)?.clone();
        let lead = *pivot.get(rank)?;
        for (i, row) in rows.iter_mut().enumerate() {
            let f = *row.get(rank)? / lead;
            if i == rank || f == 0.0 {
                continue;
            }
            for (x, p) in row.iter_mut().zip(&pivot).skip(rank) {
                *x -= f * p;
            }
        }
        rank += 1;
    }
    for row in rows.iter().skip(rank) {
        if !(row.last()?.abs() <= tolerance) {
            return None;
        }
    }
    // row i, i below the rank: `a_ii x_i + Σ a_if x_f = b_i` over the free unknowns f
    let solved = |from: &dyn Fn(&[f64]) -> Option<f64>| -> Option<Vec<f64>> {
        let mut x = vec![0.0; n];
        for (i, row) in rows.iter().enumerate().take(rank) {
            *x.get_mut(*unknowns.get(i)?)? = from(row)? / row.get(i)?;
        }
        Some(x)
    };
    let origin = solved(&|row| row.last().copied())?;
    if !n.checked_mul(n - rank).is_some_and(fits::<f64>) {
        return None;
    }
    let mut directions = Vec::with_capacity(n - rank);
    for f in rank..n {
        let mut z = solved(&|row| row.get(f).map(|x| -x))?;
        *z.get_mut(*unknowns.get(f)?)? = 1.0;
        directions.push(z);
    }
    (finite(&origin) && directions.iter().all(|z| finite(z)))
        .then_some(AffineSolutions { origin, directions })
}

/// The `x` at which `|A x - b|` is least, by Householder QR: `None` for fewer rows than
/// columns, for a `b` not as long as `A` has rows, where a value of `A`, `b` or `x` is not
/// finite, and where `A`'s columns are dependent (a diagonal entry of the triangle at most
/// `tolerance` of the largest). The squares of the entries, and their products with `b`, must
/// stay in the range: past it the answer is `None` or wrong.
#[must_use]
pub fn least_squares(a: &Matrix, b: &[f64], tolerance: f64) -> Option<Vec<f64>> {
    let (m, n) = (a.num_rows(), a.num_columns());
    if m < n || b.len() != m || !finite(a.as_slice()) || !finite(b) {
        return None;
    }
    // the columns, the right-hand side last
    let mut columns = columns_of(a);
    columns.push(b.to_vec());
    let diagonal = reflect(&mut columns, n)?;
    let largest = diagonal.iter().fold(0.0_f64, |m, d| m.max(d.abs()));
    if !diagonal.iter().all(|d| d.abs() > tolerance * largest) {
        return None;
    }
    let mut x = columns.pop()?;
    x.truncate(n);
    for k in (0..n).rev() {
        let (before, here) = x.split_at_mut(k);
        let value = here.first_mut()?;
        *value /= diagonal.get(k)?;
        for (b, r) in before.iter_mut().zip(columns.get(k)?) {
            *b -= r * *value;
        }
    }
    finite(&x).then_some(x)
}

/// The upper triangle `R` of `A`'s QR factors, square: `|R x| = |A x|` for every `x`, so a
/// least squares over the rows of `A` is one over the rows of `R`. `None` for fewer rows than
/// columns, for no columns, and where a value of `A` or `R` is not finite. The products of the
/// entries must stay in the range: a column whose squares underflow counts as zero.
#[must_use]
pub fn triangular_factor(a: &Matrix) -> Option<Matrix> {
    let (m, n) = (a.num_rows(), a.num_columns());
    if m < n || n == 0 || !finite(a.as_slice()) {
        return None;
    }
    let mut columns = columns_of(a);
    let diagonal = reflect(&mut columns, n)?;
    let mut out = vec![0.0; n * n];
    for (i, (row, d)) in out.chunks_mut(n).zip(diagonal).enumerate() {
        *row.get_mut(i)? = d;
        for (x, column) in row.iter_mut().zip(&columns).skip(i + 1) {
            *x = *column.get(i)?;
        }
    }
    if !finite(&out) {
        return None;
    }
    Matrix::from_row_major(n, n, out).ok()
}

fn columns_of(a: &Matrix) -> Vec<Vec<f64>> {
    let n = a.num_columns();
    (0..n)
        .map(|j| a.as_slice().iter().skip(j).step_by(n).copied().collect())
        .collect()
}

/// Householder's reflections that clear the first `count` columns below their diagonal,
/// applied to every column after each: the triangle's diagonal, its rows above the diagonal
/// left in the columns. A zero column is left as it is, its diagonal zero; so is one whose
/// squares are all under the range. One whose squares overflow leaves values not finite.
fn reflect(columns: &mut [Vec<f64>], count: usize) -> Option<Vec<f64>> {
    let mut diagonal = Vec::with_capacity(count);
    for k in 0..count {
        let (done, rest) = columns.split_at_mut_checked(k + 1)?;
        let column = done.last_mut()?.get_mut(k..)?;
        let size = column.iter().map(|x| x * x).sum::<f64>().sqrt();
        if size == 0.0 {
            diagonal.push(0.0);
            continue;
        }
        // reflected onto the first axis, away from the column so that nothing cancels
        let first = column.first_mut()?;
        let to = if *first > 0.0 { -size } else { size };
        *first -= to;
        let square = column.iter().map(|x| x * x).sum::<f64>();
        for other in rest {
            let other = other.get_mut(k..)?;
            let s = 2.0 * column.iter().zip(&*other).map(|(v, x)| v * x).sum::<f64>() / square;
            for (x, v) in other.iter_mut().zip(&*column) {
                *x -= s * v;
            }
        }
        diagonal.push(to);
    }
    Some(diagonal)
}

/// Whether a sum of squares is in `[2^-128, 2^128]`, far from where a square leaves the range:
/// its terms are finite, and those that underflow are too small to count. Not for 0 or a NaN.
pub(crate) fn in_plain_range(squares: f64) -> bool {
    const LEAST: f64 = f64::from_bits((1023 - 128) << 52);
    const MOST: f64 = f64::from_bits((1023 + 128) << 52);
    (LEAST..=MOST).contains(&squares)
}

/// A power of two that takes a finite `largest` above 0 into `[2^-51, 4)`, and into `[1, 2)`
/// where it is normal and below `2^1023`: the squares of values up to `largest` then have a
/// sum in the range. It is finite and above 0 for each `largest`.
pub(crate) fn unit_scale(largest: f64) -> f64 {
    let exponent = (largest.to_bits() >> 52) & 0x7ff;
    f64::from_bits(2046_u64.saturating_sub(exponent).max(1) << 52)
}

/// Whether every value is finite.
fn finite(x: &[f64]) -> bool {
    // perf: no branch a value; a step past the largest finite value's bits sets the top bit
    const STEP: u64 = 1 << 52;
    let seen = x.iter().fold(0, |m, x| m | (x.abs().to_bits() + STEP));
    seen >> 63 == 0
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;

    fn matrix(rows: usize, cols: usize, data: &[f64]) -> Matrix {
        Matrix::from_row_major(rows, cols, data.to_vec()).unwrap()
    }

    fn times(a: &Matrix, x: &[f64]) -> Vec<f64> {
        a.as_slice()
            .chunks(a.num_columns())
            .map(|r| r.iter().zip(x).map(|(a, b)| a * b).sum())
            .collect()
    }

    /// Two independent equations and their sum in four unknowns: a rank of 2, so two
    /// directions, every solution meeting all three.
    #[test]
    fn dependent_equations_leave_the_free_unknowns_free() {
        let a = matrix(
            3,
            4,
            &[1.0, 2.0, -1.0, 3.0, 0.5, -1.0, 4.0, 1.0, 1.5, 1.0, 3.0, 4.0],
        );
        let b = [2.0, -1.0, 1.0];
        let s = affine_solutions(&a, &b, 1e-12).unwrap();
        assert_eq!(s.directions.len(), 2);
        for (p, q) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (-2.5, 7.0)] {
            let x: Vec<f64> = (0..4)
                .map(|i| s.origin[i] + p * s.directions[0][i] + q * s.directions[1][i])
                .collect();
            for (l, r) in times(&a, &x).iter().zip(&b) {
                assert!((l - r).abs() < 1e-13, "{l} {r}");
            }
        }
        // the third equation off by 1e-3 has no solution
        assert_eq!(affine_solutions(&a, &[2.0, -1.0, 1.001], 1e-9), None);
        assert_eq!(affine_solutions(&a, &[2.0, -1.0], 1e-9), None);
        assert_eq!(affine_solutions(&a, &[2.0, f64::NAN, 1.0], 1e-9), None);
    }

    /// A square system of full rank has its one solution, pivoting off a zero corner.
    #[test]
    fn a_full_rank_system_has_one_solution() {
        let a = matrix(2, 2, &[0.0, 2.0, 4.0, 1.0]);
        let s = affine_solutions(&a, &[6.0, 11.0], 1e-12).unwrap();
        assert!(s.directions.is_empty());
        assert!((s.origin[0] - 2.0).abs() < 1e-15 && (s.origin[1] - 3.0).abs() < 1e-15);
    }

    /// A line through four points by least squares: the closed form of the normal equations,
    /// the residual square to both columns.
    #[test]
    fn least_squares_fits_a_line() {
        let a = matrix(4, 2, &[1.0, 0.0, 1.0, 1.0, 1.0, 2.0, 1.0, 4.0]);
        let b = [1.0, 3.0, 2.0, 7.0];
        let x = least_squares(&a, &b, 1e-12).unwrap();
        // Σt = 7, Σt² = 21, Σb = 13, Σtb = 35: slope (4·35 - 7·13)/(4·21 - 49) = 49/35
        assert!((x[1] - 1.4).abs() < 1e-14 && (x[0] - 0.8).abs() < 1e-14);
        let r: Vec<f64> = times(&a, &x).iter().zip(&b).map(|(l, r)| l - r).collect();
        assert!(r.iter().sum::<f64>().abs() < 1e-14);
        // the second column twice the first; fewer rows than columns
        let dependent = matrix(3, 2, &[1.0, 2.0, 3.0, 6.0, -1.0, -2.0]);
        assert_eq!(least_squares(&dependent, &[1.0, 2.0, 3.0], 1e-12), None);
        assert_eq!(
            least_squares(&matrix(1, 2, &[1.0, 1.0]), &[1.0], 1e-12),
            None
        );
    }

    /// The triangle of a 5 x 3 matrix keeps the length of every combination of its columns,
    /// a zero column's too, and is zero below its diagonal.
    #[test]
    fn the_triangle_keeps_every_length() {
        let a = matrix(
            5,
            3,
            &[
                1.0, 2.0, 0.5, -1.0, 0.25, 3.0, 4.0, 1.0, 1.0, 0.0, -2.0, 1.5, 2.0, 2.0, -7.0,
            ],
        );
        let mut zero = a.as_slice().to_vec();
        for row in zero.chunks_mut(3) {
            row[1] = 0.0;
        }
        let length = |v: Vec<f64>| v.iter().map(|x| x * x).sum::<f64>().sqrt();
        for a in [a, matrix(5, 3, &zero)] {
            let r = triangular_factor(&a).unwrap();
            assert_eq!((r.num_rows(), r.num_columns()), (3, 3));
            for (i, row) in r.as_slice().chunks(3).enumerate() {
                assert!(row[..i].iter().all(|x| *x == 0.0));
            }
            for x in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.3, -2.0, 1.1]] {
                let (l, r) = (length(times(&a, &x)), length(times(&r, &x)));
                assert!((l - r).abs() <= 1e-14 * l.max(1.0), "{l} {r}");
            }
        }
        assert_eq!(triangular_factor(&matrix(1, 2, &[1.0, 1.0])), None);
    }

    /// Solutions past the range are refused, and a solution in the range is given.
    #[test]
    fn affine_solutions_past_the_range_are_refused() {
        for (a, b) in [(1e-10, 1e300), (5e-324, 1.0)] {
            assert_eq!(affine_solutions(&matrix(1, 1, &[a]), &[b], 1e-9), None);
        }
        // the elimination of this one gives a NaN
        let a = matrix(2, 2, &[1e-10, 1e-10, 1.0, -1.0]);
        assert_eq!(affine_solutions(&a, &[1e300, 1.0], 1e-9), None);
        let s = affine_solutions(&matrix(1, 1, &[5e-324]), &[5e-324], 1e-9).unwrap();
        assert_eq!(s.origin, [1.0]);
    }

    /// No equations leave every unknown free, and a basis too large to store is refused.
    #[test]
    fn a_basis_too_large_to_store_is_refused() {
        let s = affine_solutions(&matrix(0, 2, &[]), &[], 1e-9).unwrap();
        assert_eq!(s.directions, [[1.0, 0.0], [0.0, 1.0]]);
        for n in [1 << 20, usize::MAX] {
            assert_eq!(affine_solutions(&matrix(0, n, &[]), &[], 1e-9), None);
        }
        // two rows of rank 0: `n (n - 2)` values fit the limit, and the `n n` directions do not
        let n = 11_586;
        let zeros = matrix(2, n, &vec![0.0; 2 * n]);
        assert_eq!(affine_solutions(&zeros, &[0.0; 2], 1e-9), None);
    }

    /// A solution or a triangle past the range is refused.
    #[test]
    fn a_reduction_past_the_range_is_refused() {
        let small = matrix(1, 1, &[1e-150]);
        assert_eq!(least_squares(&small, &[1e200], 1e-12), None);
        for a in [&[1e200][..], &[1.0, f64::MAX, 1.0, f64::MAX]] {
            let n = a.len().isqrt();
            assert_eq!(triangular_factor(&matrix(n, n, a)), None, "{a:?}");
        }
    }
}
