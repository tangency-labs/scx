// Moved from solidcore `solidcore/crates/solidcore/src/geom/matrix.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: `source/SMLib/inc/SmMatrix.h`,
// `source/SMLib/src/SmMatrix.cpp`.
// Changes: errors are `NumError`/`NumFailure`; the tests `solve_errors` and `jacobi_symmetric`
// check the error variant in place of the status number; paths.
//! Dense row-major matrices of `f64` used to solve small equation systems: LU
//! decomposition with partial pivoting, linear solves, and the Jacobi eigen solver
//! for real symmetric matrices.
//!
//! Upstream: `source/SMLib/inc/SmMatrix.h`, `source/SMLib/src/SmMatrix.cpp`.
//!
//! | Rust                                   | Upstream                                   |
//! |----------------------------------------|--------------------------------------------|
//! | [`Matrix`]                             | `SmMatrix`                                 |
//! | [`Matrix::new`], [`Matrix::try_new`]   | `SmMatrix(ULONG, ULONG)`                   |
//! | [`Clone`] / [`Drop`] (derived)         | `SmMatrix(const SmMatrix&)`, `~SmMatrix`   |
//! | [`Matrix::from_row_major`]             | (none: constructor from values, for callers and tests) |
//! | [`Matrix::num_rows`], [`Matrix::num_columns`] | `GetNumRows`, `GetNumColumns`       |
//! | [`Matrix::at`]                         | `GetAt`                                    |
//! | [`Matrix::set_at`]                     | `SetAt`                                    |
//! | [`Matrix::add_to`]                     | `AddTo`                                    |
//! | [`Matrix::row`], [`Matrix::row_mut`]   | `operator[]` (const / non-const)           |
//! | [`Matrix::as_slice`]                   | (none: the row-major element array `m_pdM`) |
//! | [`Matrix::set_size`]                   | `SetSize`                                  |
//! | [`Matrix::is_symmetric`]               | `IsSymmetric`                              |
//! | [`Matrix::clear`]                      | `Clear`                                    |
//! | [`Matrix::make_identity`]              | `MakeIdentity`                             |
//! | [`Matrix::lu_decompose`]               | `LUDecompose`                              |
//! | [`Matrix::solve_with_lu`]              | `SolveWithLUMatrix`                        |
//! | [`Matrix::solve_linear_system`]        | `SolveLinearSystem`                        |
//! | [`Matrix::eigen_system_jacobi`]        | `EigenSystemJacobiSolver`                  |
//! | [`Matrix::compute_3x3_eigen_vectors`]  | `Compute3x3EigenVectors`                   |
//! | [`Matrix::transpose`]                  | `Transpose`                                |
//! | [`Matrix::sv_decompose`], [`SVD_MAX_ITERATIONS`] | `SVDecompose`, its `lMaxIters`   |
//! | `pythag` (private)                     | `smos_Pythag` (`SmMath.h`)                 |
//! | `sort_eigen_system` (private)          | `sm_SortEigenSystem`                       |
//!
//! The other `SmMatrix` members (`Add`, `Multiply`, `Invert`, `SolveWithSVDMatrices`,
//! `Rank`, `MakeRowEchelon`, `SwapRows`, 3x3 determinant / eigenvalues, ...) are not
//! reached by any upstream test entry point and are not ported (see
//! `harness/callgraph/units.json`).
//!
//! Deviations:
//! - Storage is one `Vec<f64>` (row-major, as upstream `m_pdM`); there are no row
//!   pointers and no 6x6 inline buffer. [`Matrix::new`] and [`Matrix::set_size`]
//!   zero the elements where upstream leaves small matrices uninitialized (large
//!   ones are `calloc`ed); `set_size` to the current size keeps the values, as
//!   upstream.
//! - [`Matrix::try_new`] (caller-chosen sizes) and [`Matrix::set_size`] return
//!   `InvalidInput` when `rows * cols` overflows and `Exhausted` when storage exceeds
//!   [`crate::limits::MAX_ALLOC_BYTES`] or cannot be allocated, leaving the
//!   matrix unchanged (upstream's `smos_Calloc` returns `NULL` and the row-pointer
//!   loop writes through it). [`Matrix::new`] is for small sizes fixed at the call
//!   site.
//! - Element access outside the matrix returns `InvalidInput` (upstream asserts).
//! - Status out-params become return values: `LUDecompose`'s `SM_ERR_WARNING` (a
//!   pivot below `SM_EFF_ZERO` was replaced by `±SM_EFF_ZERO`) is
//!   [`LuDecomposition::near_singular`] / [`LinearSolution::near_singular`]; the
//!   row-swap index array and the solution vector are returned. Other statuses are
//!   [`NumError::InvalidInput`] (`SM_ERR_INVALID_INPUT`) or
//!   [`NumFailure`](crate::error::NumFailure) with status `1001` (`SM_ERR`), which
//!   `local_solve_nd` reads by that status.
//! - `LUDecompose` uses a fixed `MAX_MATRIX_SIZE` (1000) scale buffer on the stack
//!   (larger matrices overflow it); here it is a `Vec`. `SolveLinearSystem` keeps
//!   its explicit size check.
//! - [`Matrix::solve_with_lu`] checks the index array and right-hand side lengths
//!   (upstream reads past them) and requires every index to be a row of the matrix.
//! - `EigenSystemJacobiSolver` stops at an absolute limit, so the vectors of a small matrix can
//!   be wrong upstream. [`Matrix::eigen_system_jacobi`] enlarges a small matrix first.
//! - `Compute3x3EigenVectors` is `const` upstream but casts `this` to non-const and
//!   runs the Jacobi solver on it, so [`Matrix::compute_3x3_eigen_vectors`] takes
//!   `&mut self`. Upstream ignores the solver's status: when the matrix is not
//!   symmetric it returns `SM_SUCCESS` with the caller's eigenvalue array untouched
//!   and eigenvectors read from an uninitialized matrix; the port returns `SM_ERR`
//!   there, and `InvalidInput` for a matrix that is not 3x3 (upstream reads out of
//!   bounds). When the solver does not converge, the unconverged values are
//!   returned with success, as upstream.
//! - `SVDecompose` returns `W` and `V` instead of filling out-parameters, and omits
//!   its `SM_DEBUG_CODE` self-check. Where a NaN norm makes its splitting test read
//!   `rW[-1]` (undefined upstream) it returns `InvalidInput`. Its QR loop is bounded
//!   by `lMaxIters` (30) per singular value, as upstream; no recursion.

use crate::error::NumFailure;
use crate::error::{Invalid, Limit, NumError, Result};
use crate::math::EFF_ZERO;
use crate::tol::is_zero;
use crate::vector3d::{Vec3, sqrt};

/// `MAX_MATRIX_SIZE`: the largest system [`Matrix::solve_linear_system`] accepts.
pub const MAX_MATRIX_SIZE: usize = 1000;

/// Sweeps of the Jacobi eigen solver before it gives up.
const JACOBI_MAX_SWEEPS: usize = 50;

/// The Jacobi eigen solver enlarges a matrix whose entries are all smaller than this.
///
/// The trace of a 3x3 scatter matrix is at most three times its largest entry, so one with a
/// trace of 1 or more is solved as it is.
const JACOBI_SMALL: f64 = 0.25;

/// The power of two that enlarges a matrix for the Jacobi sweeps. `largest` is the size of its
/// largest entry, below [`JACOBI_SMALL`].
///
/// The sweeps have absolute limits: they stop when the sum above the diagonal is below
/// `SM_EFF_ZERO`, and they drop entries near 1e-14. The enlarged matrix has its largest entry in
/// [2^14, 2^15), where these limits are smaller than a rounding of that entry. The factor is
/// 2^1023 at most, so the entry stays smaller where it was below 2^-1009.
fn jacobi_factor(largest: f64) -> f64 {
    // 2^(14 - e) for an entry in [2^e, 2^(e + 1))
    f64::from_bits((2060 - (largest.to_bits() >> 52)).min(2046) << 52)
}

fn out_of_range(operation: &'static str) -> NumError {
    NumError::InvalidInput {
        operation,
        reason: Invalid::IndexOutside,
    }
}

/// `lMaxIters` of `SVDecompose`: QR sweeps per singular value.
pub const SVD_MAX_ITERATIONS: usize = 30;

/// `smos_Pythag(a, b)`: `sqrt(a*a + b*b)` without destructive overflow or underflow,
/// signed like its larger operand (the macro of `SmMath.h`).
fn pythag(a: f64, b: f64) -> f64 {
    if a.abs() > b.abs() {
        a * sqrt(1.0 + (b / a) * (b / a))
    } else if b != 0.0 {
        b * sqrt(1.0 + (a / b) * (a / b))
    } else {
        0.0
    }
}

fn vget(v: &[f64], i: usize, op: &'static str) -> Result<f64> {
    v.get(i).copied().ok_or_else(|| out_of_range(op))
}

fn vset(v: &mut [f64], i: usize, x: f64, op: &'static str) -> Result<()> {
    *v.get_mut(i).ok_or_else(|| out_of_range(op))? = x;
    Ok(())
}

/// A dense `rows x cols` matrix stored row-major (`SmMatrix`).
#[derive(Debug, Clone, PartialEq)]
pub struct Matrix {
    rows: usize,
    cols: usize,
    data: Vec<f64>,
}

/// Result of [`Matrix::lu_decompose`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LuDecomposition {
    /// Row interchanged with each column's pivot row (`plIndx`), one per column.
    pub index: Vec<usize>,
    /// A pivot was below `SM_EFF_ZERO` and replaced by `±SM_EFF_ZERO`
    /// (upstream status `SM_ERR_WARNING`).
    pub near_singular: bool,
}

/// Result of [`Matrix::solve_linear_system`].
#[derive(Debug, Clone, PartialEq)]
pub struct LinearSolution {
    /// The solution `x` of `Ax = b`.
    pub x: Vec<f64>,
    /// The decomposition hit a near-zero pivot (upstream status `SM_ERR_WARNING`);
    /// `x` is still computed.
    pub near_singular: bool,
}

/// Result of [`Matrix::eigen_system_jacobi`].
#[derive(Debug, Clone, PartialEq)]
pub struct EigenSystem {
    /// Eigenvalues in ascending order.
    pub values: Vec<f64>,
    /// Eigenvectors: column `i` belongs to `values[i]`.
    pub vectors: Matrix,
    /// Number of Jacobi rotations performed.
    pub rotations: u64,
}

/// Raw Jacobi solver state (converged or not).
struct JacobiState {
    values: Vec<f64>,
    vectors: Matrix,
    rotations: u64,
    converged: bool,
    /// The off-diagonal sum measured at the start of the last sweep.
    off_diagonal: f64,
}

impl Matrix {
    /// A `rows x cols` matrix of zeros (`SmMatrix(ULONG, ULONG)`; upstream leaves
    /// small matrices uninitialized).
    ///
    /// For small sizes known at the call site. Like any `Vec`, it aborts when the
    /// elements cannot be allocated; use [`Matrix::try_new`] for sizes that come
    /// from caller input.
    #[must_use]
    pub fn new(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            data: vec![0.0; rows.saturating_mul(cols)],
        }
    }

    /// A `rows x cols` matrix of zeros (`SmMatrix(ULONG, ULONG)`) for sizes that
    /// come from caller input.
    ///
    /// # Errors
    ///
    /// [`NumError::InvalidInput`] when `rows * cols` overflows;
    /// [`NumError::Exhausted`] ([`Limit::Allocation`]) when storage exceeds
    /// [`crate::limits::MAX_ALLOC_BYTES`] or the elements cannot be allocated
    /// (upstream's `smos_Calloc` then returns `NULL` and the constructor writes
    /// through it).
    pub fn try_new(rows: usize, cols: usize) -> Result<Self> {
        const OP: &str = "geom::matrix::Matrix::try_new";
        let len = rows.checked_mul(cols).ok_or(NumError::InvalidInput {
            operation: OP,
            reason: Invalid::Overflows,
        })?;
        let data = crate::limits::try_filled(len, 0.0).ok_or(NumError::Exhausted {
            operation: OP,
            limit: Limit::Allocation { count: len },
        })?;
        Ok(Self { rows, cols, data })
    }

    /// A `rows x cols` matrix holding `data` in row-major order, or `InvalidInput`
    /// when `data.len() != rows * cols`.
    pub fn from_row_major(rows: usize, cols: usize, data: Vec<f64>) -> Result<Self> {
        if rows.checked_mul(cols) != Some(data.len()) {
            return Err(NumError::InvalidInput {
                operation: "geom::matrix::Matrix::from_row_major",
                reason: Invalid::ElementCount {
                    rows,
                    cols,
                    len: data.len(),
                },
            });
        }
        Ok(Self { rows, cols, data })
    }

    /// Row count (`GetNumRows`).
    #[must_use]
    pub const fn num_rows(&self) -> usize {
        self.rows
    }

    /// Column count (`GetNumColumns`).
    #[must_use]
    pub const fn num_columns(&self) -> usize {
        self.cols
    }

    /// The elements in row-major order (upstream `m_pdM`).
    #[must_use]
    pub fn as_slice(&self) -> &[f64] {
        &self.data
    }

    fn offset(&self, row: usize, col: usize) -> Option<usize> {
        if row < self.rows && col < self.cols {
            Some(row * self.cols + col)
        } else {
            None
        }
    }

    fn slot(&mut self, row: usize, col: usize, op: &'static str) -> Result<&mut f64> {
        let k = self.offset(row, col).ok_or_else(|| out_of_range(op))?;
        self.data.get_mut(k).ok_or_else(|| out_of_range(op))
    }

    fn get(&self, row: usize, col: usize, op: &'static str) -> Result<f64> {
        self.offset(row, col)
            .and_then(|k| self.data.get(k).copied())
            .ok_or_else(|| out_of_range(op))
    }

    fn put(&mut self, row: usize, col: usize, v: f64, op: &'static str) -> Result<()> {
        *self.slot(row, col, op)? = v;
        Ok(())
    }

    /// Element `[row][col]` (`GetAt`).
    pub fn at(&self, row: usize, col: usize) -> Result<f64> {
        self.get(row, col, "geom::matrix::Matrix::at")
    }

    /// Sets element `[row][col]` (`SetAt`).
    pub fn set_at(&mut self, row: usize, col: usize, value: f64) -> Result<()> {
        self.put(row, col, value, "geom::matrix::Matrix::set_at")
    }

    /// Adds `value` to element `[row][col]` (`AddTo`).
    pub fn add_to(&mut self, row: usize, col: usize, value: f64) -> Result<()> {
        *self.slot(row, col, "geom::matrix::Matrix::add_to")? += value;
        Ok(())
    }

    /// Row `row` (`operator[]` const), `None` out of range.
    #[must_use]
    pub fn row(&self, row: usize) -> Option<&[f64]> {
        if row >= self.rows {
            return None;
        }
        let start = row * self.cols;
        self.data.get(start..start + self.cols)
    }

    /// Row `row`, mutable (`operator[]`), `None` out of range.
    pub fn row_mut(&mut self, row: usize) -> Option<&mut [f64]> {
        if row >= self.rows {
            return None;
        }
        let start = row * self.cols;
        let cols = self.cols;
        self.data.get_mut(start..start + cols)
    }

    /// Resizes to `rows x cols` (`SetSize`). The same size keeps the values;
    /// otherwise every element is zero (upstream: uninitialized).
    ///
    /// # Errors
    ///
    /// As [`Matrix::try_new`]; the matrix is then unchanged.
    pub fn set_size(&mut self, rows: usize, cols: usize) -> Result<()> {
        if rows == self.rows && cols == self.cols {
            return Ok(());
        }
        *self = Self::try_new(rows, cols)?;
        Ok(())
    }

    /// True when the matrix is square, non-empty and every off-diagonal pair agrees
    /// within `SM_EFF_ZERO` (`IsSymmetric`).
    #[must_use]
    pub fn is_symmetric(&self) -> bool {
        const OP: &str = "geom::matrix::Matrix::is_symmetric";
        // row by row, stopping at the first pair that differs (NaN differs)
        self.rows == self.cols
            && self.rows > 0
            && (0..self.rows).all(|ii| {
                (ii + 1..self.cols).all(|jj| {
                    matches!(
                        (self.get(ii, jj, OP), self.get(jj, ii, OP)),
                        (Ok(a), Ok(b)) if is_zero(a - b)
                    )
                })
            })
    }

    /// Sets every element to zero (`Clear`).
    pub fn clear(&mut self) {
        self.data.fill(0.0);
    }

    /// Makes the matrix the identity (`MakeIdentity`); `SM_ERR` when not square.
    pub fn make_identity(&mut self) -> Result<()> {
        if self.rows != self.cols {
            return Err(NumError::failed(
                "geom::matrix::Matrix::make_identity",
                NumFailure::NotSquare {
                    rows: self.rows,
                    cols: self.cols,
                },
            ));
        }
        self.clear();
        let step = self.rows + 1;
        for v in self.data.iter_mut().step_by(step) {
            *v = 1.0;
        }
        Ok(())
    }

    /// Crout LU decomposition with scaled partial pivoting, in place
    /// (`LUDecompose`, Numerical Recipes `ludcmp`).
    ///
    /// Errors: `InvalidInput` when not square; `SM_ERR` when a row's largest
    /// magnitude is below `SM_EFF_ZERO` (the matrix is then unchanged). A pivot below
    /// `SM_EFF_ZERO` is replaced by `±SM_EFF_ZERO` (sign kept, `-` for exactly zero)
    /// and reported through [`LuDecomposition::near_singular`].
    pub fn lu_decompose(&mut self) -> Result<LuDecomposition> {
        const OP: &str = "geom::matrix::Matrix::lu_decompose";
        if self.rows != self.cols {
            return Err(NumError::InvalidInput {
                operation: OP,
                reason: Invalid::MatrixNotSquare {
                    rows: self.rows,
                    cols: self.cols,
                },
            });
        }
        let n = self.rows;
        let zero_tol = EFF_ZERO;
        let mut near_singular = false;
        let mut scale = vec![0.0; n];
        let mut index = vec![0usize; n];

        // for every row - get 1.0/MaxTerm value (SM_ERR for any zero row)
        for (row, sc) in scale.iter_mut().enumerate() {
            let mut big = 0.0;
            for col in 0..n {
                let tmp = self.get(row, col, OP)?.abs();
                if tmp > big {
                    big = tmp;
                }
            }
            if big < zero_tol {
                return Err(NumError::failed(OP, NumFailure::Singular { measure: big }));
            }
            *sc = 1.0 / big;
        }

        for col in 0..n {
            for row in 0..col {
                let mut sum = self.get(row, col, OP)?;
                for kk in 0..row {
                    sum -= self.get(row, kk, OP)? * self.get(kk, col, OP)?;
                }
                self.put(row, col, sum, OP)?;
            }

            // search for largest pivot element
            let mut big = 0.0;
            let mut l_max = 0usize;
            for row in col..n {
                let mut sum = self.get(row, col, OP)?;
                for kk in 0..col {
                    sum -= self.get(row, kk, OP)? * self.get(kk, col, OP)?;
                }
                self.put(row, col, sum, OP)?;

                let dum = scale.get(row).copied().ok_or_else(|| out_of_range(OP))? * sum.abs();
                if dum >= big {
                    big = dum;
                    l_max = row;
                }
            }

            // interchange rows
            if col != l_max {
                for kk in 0..n {
                    let tmp = self.get(l_max, kk, OP)?;
                    let other = self.get(col, kk, OP)?;
                    self.put(l_max, kk, other, OP)?;
                    self.put(col, kk, tmp, OP)?;
                }
                let sc = scale.get(col).copied().ok_or_else(|| out_of_range(OP))?;
                *scale.get_mut(l_max).ok_or_else(|| out_of_range(OP))? = sc;
            }

            *index.get_mut(col).ok_or_else(|| out_of_range(OP))? = l_max;

            // Replace a tiny pivot by +-SM_EFF_ZERO, preserving its sign.
            let pivot = self.get(col, col, OP)?;
            if pivot.abs() < zero_tol {
                let v = if pivot > 0.0 { EFF_ZERO } else { -EFF_ZERO };
                self.put(col, col, v, OP)?;
                near_singular = true;
            }

            // scale rows
            if col != n - 1 {
                let tmp = 1.0 / self.get(col, col, OP)?;
                for kk in col + 1..n {
                    *self.slot(kk, col, OP)? *= tmp;
                }
            }
        }

        Ok(LuDecomposition {
            index,
            near_singular,
        })
    }

    /// Solves `Ax = b` with this matrix holding the LU decomposition from
    /// [`Matrix::lu_decompose`] and its row-swap `index` (`SolveWithLUMatrix`).
    ///
    /// The solution has `rhs.len()` entries; entries past the matrix size are copied
    /// from `rhs`. Errors: `InvalidInput` when `index` or `rhs` is shorter than the
    /// matrix or an index is not a row; `SM_ERR` when a diagonal element is below
    /// `SM_EFF_ZERO`.
    pub fn solve_with_lu(&self, index: &[usize], rhs: &[f64]) -> Result<Vec<f64>> {
        const OP: &str = "geom::matrix::Matrix::solve_with_lu";
        let n = self.rows;
        if index.len() < n || rhs.len() < n || index.iter().take(n).any(|&i| i >= n) {
            return Err(NumError::InvalidInput {
                operation: OP,
                reason: Invalid::SizeMismatch,
            });
        }
        let zero_tol = EFF_ZERO;
        let mut x = rhs.to_vec();
        let xi = |x: &[f64], i: usize| x.get(i).copied().ok_or_else(|| out_of_range(OP));

        // forward substitution
        let mut mm: Option<usize> = None;
        for (row, &row_per) in index.iter().enumerate().take(n) {
            let mut sum = xi(&x, row_per)?;
            let at_row = xi(&x, row)?;
            *x.get_mut(row_per).ok_or_else(|| out_of_range(OP))? = at_row;
            if let Some(m) = mm {
                for jj in m..row {
                    sum -= self.get(row, jj, OP)? * xi(&x, jj)?;
                }
            } else if sum != 0.0 {
                mm = Some(row);
            }
            *x.get_mut(row).ok_or_else(|| out_of_range(OP))? = sum;
        }

        // backward elimination
        for row in (0..n).rev() {
            let mut sum = xi(&x, row)?;
            for col in row + 1..self.cols {
                sum -= self.get(row, col, OP)? * xi(&x, col)?;
            }
            let denom = self.get(row, row, OP)?;
            if denom.abs() < zero_tol {
                return Err(NumError::failed(
                    OP,
                    NumFailure::Singular { measure: denom },
                ));
            }
            *x.get_mut(row).ok_or_else(|| out_of_range(OP))? = sum / denom;
        }
        Ok(x)
    }

    /// Solves `Ax = b` by LU decomposition of a copy of the matrix
    /// (`SolveLinearSystem`).
    ///
    /// Errors: `InvalidInput` when the matrix is not square or `rhs` does not match it;
    /// `Exhausted` ([`Limit::MatrixSize`]) when it has more than [`MAX_MATRIX_SIZE`] rows; `SM_ERR` when the decomposition
    /// or the back substitution fails. A near-zero pivot is not an error (see
    /// [`LinearSolution::near_singular`]).
    pub fn solve_linear_system(&self, rhs: &[f64]) -> Result<LinearSolution> {
        const OP: &str = "geom::matrix::Matrix::solve_linear_system";
        if self.rows != self.cols {
            return Err(NumError::InvalidInput {
                operation: OP,
                reason: Invalid::MatrixNotSquare {
                    rows: self.rows,
                    cols: self.cols,
                },
            });
        }
        if rhs.len() != self.rows {
            return Err(NumError::InvalidInput {
                operation: OP,
                reason: Invalid::RhsSize {
                    rows: self.rows,
                    len: rhs.len(),
                },
            });
        }
        if self.rows > MAX_MATRIX_SIZE {
            return Err(NumError::Exhausted {
                operation: OP,
                limit: Limit::MatrixSize {
                    rows: self.rows,
                    limit: MAX_MATRIX_SIZE,
                },
            });
        }
        let mut tmp = self.clone();
        let lu = tmp.lu_decompose().map_err(NumError::call(OP))?;
        let x = tmp.solve_with_lu(&lu.index, rhs)?;
        Ok(LinearSolution {
            x,
            near_singular: lu.near_singular,
        })
    }

    /// Eigenvalues (ascending) and eigenvectors of a real symmetric matrix by
    /// cyclic Jacobi rotations (`EigenSystemJacobiSolver`, Numerical Recipes
    /// `jacobi`).
    ///
    /// The accuracy is relative to the largest entry, for one from 1e-300 to 1e306: the solver
    /// enlarges a matrix whose entries are all smaller than 1/4 in size by a power of two
    /// (upstream stops at an absolute limit, so the vectors of a small matrix can be wrong
    /// there). A matrix with a largest entry from 1/4 to 2^14 is swept as it is, to the absolute
    /// limit `SM_EFF_ZERO`: the vectors of two eigenvalues about that near can be wrong.
    ///
    /// The sweeps use the diagonal and the entries above it. The symmetry test is absolute:
    /// entries below `SM_EFF_ZERO` / 2 always pass it.
    ///
    /// On success the upper triangle of the matrix is a copy of its lower triangle. When the
    /// solver fails to converge, a matrix that was enlarged is unchanged, and the upper triangle
    /// of another one holds no useful numbers.
    /// Errors: [`NumFailure::NotSymmetric`] when the matrix is not symmetric
    /// ([`Matrix::is_symmetric`]); [`NumError::InvalidInput`] when an entry is not finite
    /// (the pin sweeps it); [`NumFailure::JacobiDidNotConverge`] when the off-diagonal sum
    /// of the swept matrix is not below `SM_EFF_ZERO` after 50 sweeps (the error has the sum for
    /// the matrix as it was given).
    pub fn eigen_system_jacobi(&mut self) -> Result<EigenSystem> {
        const OP: &str = "geom::matrix::Matrix::eigen_system_jacobi";
        let st = self
            .jacobi()?
            .ok_or_else(|| NumError::failed(OP, NumFailure::NotSymmetric))?;
        if !st.converged {
            return Err(NumError::failed(
                OP,
                NumFailure::JacobiDidNotConverge {
                    sweeps: JACOBI_MAX_SWEEPS,
                    off_diagonal: st.off_diagonal,
                },
            ));
        }
        Ok(EigenSystem {
            values: st.values,
            vectors: st.vectors,
            rotations: st.rotations,
        })
    }

    /// The Jacobi solver; `None` when the matrix is not symmetric, else its final
    /// state (sorted and with `self` restored only when converged).
    fn jacobi(&mut self) -> Result<Option<JacobiState>> {
        const OP: &str = "geom::matrix::Matrix::eigen_system_jacobi";
        if !self.is_symmetric() {
            return Ok(None);
        }
        // Non-finite input is refused, so that a solve that runs out of sweeps is the
        // method's fault (research 62 M3). The pin sweeps it (eigenvalues of `inf` or NaN).
        if !self.data.iter().all(|x| x.is_finite()) {
            return Err(NumError::InvalidInput {
                operation: OP,
                reason: Invalid::NotFinite,
            });
        }
        let largest = self.largest_entry();
        let st = if largest < JACOBI_SMALL {
            self.jacobi_enlarged(jacobi_factor(largest))?
        } else {
            self.jacobi_sweeps()?
        };
        if st.converged {
            self.restore_upper()?;
        }
        Ok(Some(st))
    }

    /// The size of the largest entry, 0 without entries.
    fn largest_entry(&self) -> f64 {
        let mut largest = 0.0;
        for x in &self.data {
            let size = x.abs();
            if largest < size {
                largest = size;
            }
        }
        largest
    }

    /// The sweeps on the matrix times `factor`, a power of two: the same vectors, and the values
    /// divided by `factor`.
    fn jacobi_enlarged(&self, factor: f64) -> Result<JacobiState> {
        let mut large = self.clone();
        for x in &mut large.data {
            *x *= factor;
        }
        let mut st = large.jacobi_sweeps()?;
        for d in &mut st.values {
            *d /= factor;
        }
        st.off_diagonal /= factor;
        Ok(st)
    }

    /// Sets each entry above the diagonal to the one below it: the sweeps change only the former.
    fn restore_upper(&mut self) -> Result<()> {
        const OP: &str = "geom::matrix::Matrix::eigen_system_jacobi";
        let n = self.rows;
        for ip in 0..n.saturating_sub(1) {
            for iq in ip + 1..n {
                let lower = self.get(iq, ip, OP)?;
                self.put(ip, iq, lower, OP)?;
            }
        }
        Ok(())
    }

    /// The sweeps of the Jacobi solver. They read the matrix on and above the diagonal, and change
    /// only the entries above it. The state is sorted when it converged.
    fn jacobi_sweeps(&mut self) -> Result<JacobiState> {
        const OP: &str = "geom::matrix::Matrix::eigen_system_jacobi";
        let n = self.rows;
        let mut d = vec![0.0; n];
        let mut v = Self::new(n, n);
        v.make_identity()?;
        let mut rotations: u64 = 0;
        let mut b = vec![0.0; n];
        let mut z = vec![0.0; n];

        for ip in 0..n {
            let a_pp = self.get(ip, ip, OP)?;
            *b.get_mut(ip).ok_or_else(|| out_of_range(OP))? = a_pp;
            *d.get_mut(ip).ok_or_else(|| out_of_range(OP))? = a_pp;
        }

        let dv = |d: &[f64], i: usize| d.get(i).copied().ok_or_else(|| out_of_range(OP));

        let mut off_diagonal = 0.0;
        for i in 0..JACOBI_MAX_SWEEPS {
            // sum of the upper off-diagonal magnitudes
            let mut sm = 0.0;
            for ip in 0..n.saturating_sub(1) {
                for iq in ip + 1..n {
                    sm += self.get(ip, iq, OP)?.abs();
                }
            }

            off_diagonal = sm;

            // normal exit relying on quadratic convergence
            if sm < EFF_ZERO {
                sort_eigen_system(&mut d, &mut v);
                return Ok(JacobiState {
                    values: d,
                    vectors: v,
                    rotations,
                    converged: true,
                    off_diagonal,
                });
            }

            let tresh = if i < 3 {
                0.2 * sm / ((n * n) as f64)
            } else {
                0.0
            };

            for ip in 0..n {
                for iq in ip + 1..n {
                    let a_pq = self.get(ip, iq, OP)?;
                    let g = 100.0 * a_pq.abs();
                    let d_p = dv(&d, ip)?;
                    let d_q = dv(&d, iq)?;

                    // after four sweeps, skip the rotation if the off-diagonal element is small
                    if i >= 3
                        && is_zero((d_p.abs() + g) - d_p.abs())
                        && is_zero((d_q.abs() + g) - d_q.abs())
                    {
                        self.put(ip, iq, 0.0, OP)?;
                    } else if a_pq.abs() > tresh {
                        let mut h = d_q - d_p;
                        let mut t;
                        // Small beside `h`, not only small: `a_pq / h` is the tangent only where
                        // `theta²` swamps the 1 below.
                        if h.abs() + g == h.abs() {
                            t = a_pq / h;
                        } else {
                            let theta = h / 2.0 / a_pq;
                            t = 1.0 / (theta.abs() + sqrt(1.0 + theta * theta));
                            if theta < 0.0 {
                                t = -t;
                            }
                        }
                        let c = 1.0 / sqrt(1.0 + t * t);
                        let s = t * c;
                        let tau = s / (1.0 + c);
                        h = t * a_pq;
                        *z.get_mut(ip).ok_or_else(|| out_of_range(OP))? -= h;
                        *z.get_mut(iq).ok_or_else(|| out_of_range(OP))? += h;
                        *d.get_mut(ip).ok_or_else(|| out_of_range(OP))? -= h;
                        *d.get_mut(iq).ok_or_else(|| out_of_range(OP))? += h;
                        self.put(ip, iq, 0.0, OP)?;

                        for j in 0..ip {
                            self.rotate(s, tau, (j, ip), (j, iq))?;
                        }
                        for j in ip + 1..iq {
                            self.rotate(s, tau, (ip, j), (j, iq))?;
                        }
                        for j in iq + 1..n {
                            self.rotate(s, tau, (ip, j), (iq, j))?;
                        }
                        for j in 0..n {
                            v.rotate(s, tau, (j, ip), (j, iq))?;
                        }
                        rotations += 1;
                    }
                }
            }

            // update d with the sum of t*a[p][q] and reinit z
            for ((bi, di), zi) in b.iter_mut().zip(d.iter_mut()).zip(z.iter_mut()) {
                *bi += *zi;
                *di = *bi;
                *zi = 0.0;
            }
        }

        Ok(JacobiState {
            values: d,
            vectors: v,
            rotations,
            converged: false,
            off_diagonal,
        })
    }

    /// The `ROTATE(a,i,j,k,l)` macro of `EigenSystemJacobiSolver`.
    fn rotate(&mut self, s: f64, tau: f64, ij: (usize, usize), kl: (usize, usize)) -> Result<()> {
        const OP: &str = "geom::matrix::Matrix::eigen_system_jacobi";
        let g = self.get(ij.0, ij.1, OP)?;
        let h = self.get(kl.0, kl.1, OP)?;
        self.put(ij.0, ij.1, g - s * (h + g * tau), OP)?;
        self.put(kl.0, kl.1, h + s * (g - h * tau), OP)
    }

    /// Eigenvalues (ascending) and eigenvectors of a symmetric 3x3 matrix through
    /// the Jacobi solver (`Compute3x3EigenVectors`). Like upstream it modifies the
    /// matrix as [`Matrix::eigen_system_jacobi`] does and returns the unconverged
    /// state when the solver runs out of sweeps.
    ///
    /// Errors: `InvalidInput` when not 3x3 or an entry is not finite (the pin sweeps it);
    /// `SM_ERR` when not symmetric (upstream returns uninitialized vectors there).
    pub fn compute_3x3_eigen_vectors(&mut self) -> Result<([f64; 3], [Vec3; 3])> {
        const OP: &str = "geom::matrix::Matrix::compute_3x3_eigen_vectors";
        if self.rows != 3 || self.cols != 3 {
            return Err(NumError::InvalidInput {
                operation: OP,
                reason: Invalid::MatrixNot3x3 {
                    rows: self.rows,
                    cols: self.cols,
                },
            });
        }
        let st = self
            .jacobi()?
            .ok_or_else(|| NumError::failed(OP, NumFailure::NotSymmetric))?;
        let vv = &st.vectors;
        let value = |i: usize| st.values.get(i).copied().ok_or_else(|| out_of_range(OP));
        let values = [value(0)?, value(1)?, value(2)?];
        let col = |c: usize| -> Result<Vec3> {
            Ok(Vec3::new(
                vv.get(0, c, OP)?,
                vv.get(1, c, OP)?,
                vv.get(2, c, OP)?,
            ))
        };
        Ok((values, [col(0)?, col(1)?, col(2)?]))
    }

    /// Transposes the matrix in place (`Transpose`): a square matrix swaps its
    /// off-diagonal pairs, any other becomes the `cols x rows` transpose.
    pub fn transpose(&mut self) -> Result<()> {
        const OP: &str = "geom::matrix::Matrix::transpose";
        let (m, n) = (self.rows, self.cols);
        if m == n {
            for ii in 0..m {
                for jj in ii + 1..m {
                    let temp = self.get(ii, jj, OP)?;
                    let other = self.get(jj, ii, OP)?;
                    self.put(ii, jj, other, OP)?;
                    self.put(jj, ii, temp, OP)?;
                }
            }
        } else {
            let mut t = Self::try_new(n, m)?;
            for ii in 0..m {
                for jj in 0..n {
                    t.put(jj, ii, self.get(ii, jj, OP)?, OP)?;
                }
            }
            *self = t;
        }
        Ok(())
    }

    /// Singular value decomposition `A = U W Vᵀ` of this `m x n` matrix (`m >= n`;
    /// `SVDecompose`, after "Numerical Recipes in C"): the matrix is overwritten by
    /// `U` (`m x n`); returns the diagonal of `W` (`n` values) and `V` (`n x n`, not
    /// `Vᵀ`).
    ///
    /// The QR sweep runs at most [`SVD_MAX_ITERATIONS`] times per singular value; when a
    /// value has not converged by then the decomposition carries on with the next one
    /// and returns success, as upstream (its `its == lMaxIters` error test is never
    /// reached by the zero-based loop).
    ///
    /// # Errors
    ///
    /// `SM_ERR` when `m < n` or the matrix is empty. `InvalidInput` where upstream
    /// reads outside its arrays (a NaN norm makes the splitting test fall through to
    /// `rv1[-1]`).
    pub fn sv_decompose(&mut self) -> Result<(Vec<f64>, Self)> {
        const OP: &str = "geom::matrix::Matrix::sv_decompose";
        let m = self.rows;
        let n = self.cols;

        // check input: m >= n
        if m < n || m == 0 || n == 0 {
            return Err(NumError::failed(
                OP,
                NumFailure::TooFewRows { rows: m, cols: n },
            ));
        }
        let mut w = vec![0.0; n];
        let mut v = Self::try_new(n, n)?;
        let mut rv1 = vec![0.0; n];
        let a = self;

        let mut anorm: f64 = 0.0;
        let mut g: f64 = 0.0;
        let mut scale: f64 = 0.0;
        let (mut c, mut f, mut h, mut s);
        let (mut x, mut y, mut z);

        // Householder reduction to bidiagonal form
        let mut ll;
        for i1 in 0..n {
            ll = i1 + 1;
            vset(&mut rv1, i1, scale * g, OP)?;
            g = 0.0;
            s = 0.0;
            scale = 0.0;

            if i1 < m {
                for kk in i1..m {
                    scale += a.get(kk, i1, OP)?.abs();
                }

                if scale != 0.0 {
                    for kk in i1..m {
                        let q = a.get(kk, i1, OP)? / scale;
                        a.put(kk, i1, q, OP)?;
                        s += q * q;
                    }

                    f = a.get(i1, i1, OP)?;
                    g = -(if f >= 0.0 { sqrt(s) } else { -sqrt(s) });
                    h = f * g - s;
                    a.put(i1, i1, f - g, OP)?;

                    if i1 != n - 1 {
                        for j1 in ll..n {
                            s = 0.0;

                            for kk in i1..m {
                                s += a.get(kk, i1, OP)? * a.get(kk, j1, OP)?;
                            }
                            f = s / h;

                            for kk in i1..m {
                                let q = a.get(kk, j1, OP)? + f * a.get(kk, i1, OP)?;
                                a.put(kk, j1, q, OP)?;
                            }
                        }
                    }

                    for kk in i1..m {
                        let q = a.get(kk, i1, OP)? * scale;
                        a.put(kk, i1, q, OP)?;
                    }
                }
            }

            vset(&mut w, i1, scale * g, OP)?;
            g = 0.0;
            s = 0.0;
            scale = 0.0;

            if i1 < m && i1 != n - 1 {
                for kk in ll..n {
                    scale += a.get(i1, kk, OP)?.abs();
                }

                if scale != 0.0 {
                    for kk in ll..n {
                        let q = a.get(i1, kk, OP)? / scale;
                        a.put(i1, kk, q, OP)?;
                        s += q * q;
                    }

                    f = a.get(i1, ll, OP)?;
                    g = -(if f >= 0.0 { sqrt(s) } else { -sqrt(s) });
                    h = f * g - s;
                    a.put(i1, ll, f - g, OP)?;

                    for kk in ll..n {
                        vset(&mut rv1, kk, a.get(i1, kk, OP)? / h, OP)?;
                    }

                    if i1 != m - 1 {
                        for j1 in ll..m {
                            s = 0.0;

                            for kk in ll..n {
                                s += a.get(j1, kk, OP)? * a.get(i1, kk, OP)?;
                            }

                            for kk in ll..n {
                                let q = a.get(j1, kk, OP)? + s * vget(&rv1, kk, OP)?;
                                a.put(j1, kk, q, OP)?;
                            }
                        }
                    }

                    for kk in ll..n {
                        let q = a.get(i1, kk, OP)? * scale;
                        a.put(i1, kk, q, OP)?;
                    }
                }
            }

            let norm = vget(&w, i1, OP)?.abs() + vget(&rv1, i1, OP)?.abs();
            anorm = if anorm > norm { anorm } else { norm };
        }

        // Accumulation of right hand transformations
        ll = 0;
        for i1 in (0..n).rev() {
            if i1 < n - 1 {
                if g != 0.0 {
                    for j1 in ll..n {
                        let q = (a.get(i1, j1, OP)? / a.get(i1, ll, OP)?) / g;
                        v.put(j1, i1, q, OP)?;
                    }

                    for j1 in ll..n {
                        s = 0.0;

                        for kk in ll..n {
                            s += a.get(i1, kk, OP)? * v.get(kk, j1, OP)?;
                        }

                        for kk in ll..n {
                            let q = v.get(kk, j1, OP)? + s * v.get(kk, i1, OP)?;
                            v.put(kk, j1, q, OP)?;
                        }
                    }
                }

                for j1 in ll..n {
                    v.put(j1, i1, 0.0, OP)?;
                    v.put(i1, j1, 0.0, OP)?;
                }
            }

            v.put(i1, i1, 1.0, OP)?;
            g = vget(&rv1, i1, OP)?;
            ll = i1;
        }

        // Accumulation of left hand transformations
        for i1 in (0..n).rev() {
            ll = i1 + 1;
            g = vget(&w, i1, OP)?;

            if i1 < n - 1 {
                for j1 in ll..n {
                    a.put(i1, j1, 0.0, OP)?;
                }
            }

            if g == 0.0 {
                for j1 in i1..m {
                    a.put(j1, i1, 0.0, OP)?;
                }
            } else {
                g = 1.0 / g;

                if i1 != n - 1 {
                    for j1 in ll..n {
                        s = 0.0;

                        for kk in ll..m {
                            s += a.get(kk, i1, OP)? * a.get(kk, j1, OP)?;
                        }
                        f = (s / a.get(i1, i1, OP)?) * g;

                        for kk in i1..m {
                            let q = a.get(kk, j1, OP)? + f * a.get(kk, i1, OP)?;
                            a.put(kk, j1, q, OP)?;
                        }
                    }
                }

                for j1 in i1..m {
                    let q = a.get(j1, i1, OP)? * g;
                    a.put(j1, i1, q, OP)?;
                }
            }

            let q = a.get(i1, i1, OP)? + 1.0;
            a.put(i1, i1, q, OP)?;
        }

        // Diagonalization of the bidiagonal form
        let mut nm: usize;
        for kk in (0..n).rev() {
            // loop over allowed iterations
            for _its in 0..SVD_MAX_ITERATIONS {
                let mut flag = true;

                // test for splitting; rv1[0] is always 0
                let mut l_int = kk;
                loop {
                    ll = l_int;
                    nm = ll.wrapping_sub(1);

                    if vget(&rv1, ll, OP)?.abs() + anorm == anorm {
                        flag = false;
                        break;
                    }

                    if vget(&w, nm, OP)?.abs() + anorm == anorm {
                        break;
                    }
                    if l_int == 0 {
                        break;
                    }
                    l_int -= 1;
                }

                if flag {
                    // cancellation of rv1[ll] if ll > 1: each rotation of the columns nm and
                    // i1 moves what is left of it one row on, and scales the entry it passes
                    c = 0.0;
                    s = 1.0;

                    for i1 in ll..=kk {
                        let passed = vget(&rv1, i1, OP)?;
                        f = s * passed;
                        vset(&mut rv1, i1, c * passed, OP)?;
                        if f.abs() + anorm == anorm {
                            break;
                        }

                        g = vget(&w, i1, OP)?;
                        h = pythag(f, g);
                        vset(&mut w, i1, h, OP)?;
                        h = 1.0 / h;
                        c = g * h;
                        s = -f * h;

                        for j1 in 0..m {
                            y = a.get(j1, nm, OP)?;
                            z = a.get(j1, i1, OP)?;
                            a.put(j1, nm, y * c + z * s, OP)?;
                            a.put(j1, i1, z * c - y * s, OP)?;
                        }
                    }
                }

                z = vget(&w, kk, OP)?;

                if ll == kk {
                    // Convergence.
                    if z < 0.0 {
                        // Singular value is made nonnegative
                        vset(&mut w, kk, -z, OP)?;

                        for j1 in 0..n {
                            let q = -v.get(j1, kk, OP)?;
                            v.put(j1, kk, q, OP)?;
                        }
                    }
                    break;
                }

                // upstream's `its == lMaxIters` error exit is unreachable in the
                // zero-based loop (`its < SVD_MAX_ITERATIONS`), so it is not ported

                // shift from bottom 2-by-2 minor
                x = vget(&w, ll, OP)?;
                nm = kk.wrapping_sub(1);
                y = vget(&w, nm, OP)?;
                g = vget(&rv1, nm, OP)?;
                h = vget(&rv1, kk, OP)?;
                f = ((y - z) * (y + z) + (g - h) * (g + h)) / (2.0 * h * y);
                g = (f * f + 1.0).sqrt();
                f = ((x - z) * (x + z)
                    + h * ((y / (f + if f >= 0.0 { g.abs() } else { -g.abs() })) - h))
                    / x;

                // next QR transformation
                c = 1.0;
                s = 1.0;

                for j1 in ll..=nm {
                    let i1 = j1 + 1;
                    g = vget(&rv1, i1, OP)?;
                    y = vget(&w, i1, OP)?;
                    h = s * g;
                    g *= c;
                    z = pythag(f, h);
                    vset(&mut rv1, j1, z, OP)?;
                    c = f / z;
                    s = h / z;
                    f = x * c + g * s;
                    g = g * c - x * s;
                    h = y * s;
                    y *= c;

                    for jj in 0..n {
                        x = v.get(jj, j1, OP)?;
                        z = v.get(jj, i1, OP)?;
                        v.put(jj, j1, x * c + z * s, OP)?;
                        v.put(jj, i1, z * c - x * s, OP)?;
                    }

                    z = pythag(f, h);
                    // rotation can be arbitrary if z = 0
                    vset(&mut w, j1, z, OP)?;

                    if z != 0.0 {
                        z = 1.0 / z;
                        c = f * z;
                        s = h * z;
                    }

                    f = (c * g) + (s * y);
                    x = (c * y) - (s * g);

                    for jj in 0..m {
                        y = a.get(jj, j1, OP)?;
                        z = a.get(jj, i1, OP)?;
                        a.put(jj, j1, y * c + z * s, OP)?;
                        a.put(jj, i1, z * c - y * s, OP)?;
                    }
                }

                vset(&mut rv1, ll, 0.0, OP)?;
                vset(&mut rv1, kk, f, OP)?;
                vset(&mut w, kk, x, OP)?;
            }
        }

        Ok((w, v))
    }
}

/// Sorts eigenvalues ascending, swapping the matching eigenvector columns
/// (`sm_SortEigenSystem`, a selection sort). Does nothing when the sizes disagree
/// (upstream returns `SM_ERR`, which its only caller ignores).
fn sort_eigen_system(d: &mut [f64], v: &mut Matrix) {
    let n = d.len();
    if n != v.rows || n != v.cols {
        return;
    }
    for i in 0..n.saturating_sub(1) {
        let Some(&d_i) = d.get(i) else { return };
        let mut d_min = d_i;
        let mut j_min = i;
        for (j, &d_j) in d.iter().enumerate().skip(i + 1) {
            if d_j < d_min {
                d_min = d_j;
                j_min = j;
            }
        }
        if d_min != d_i {
            d.swap(i, j_min);
            for j in 0..n {
                let (Some(a), Some(b)) = (v.offset(j, i), v.offset(j, j_min)) else {
                    return;
                };
                v.data.swap(a, b);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error::ErrorKind;
    use scx_fmath::powi;

    fn m(rows: usize, cols: usize, v: &[f64]) -> Matrix {
        Matrix::from_row_major(rows, cols, v.to_vec()).unwrap()
    }

    #[test]
    fn upstream_my_test_matrix() {
        // tests/prog_test/src/smCurveTest.cpp my_test_matrix
        let a = m(2, 2, &[1.0, 1.0, 2.0, 2.0]);
        let s = a.solve_linear_system(&[4.0, 6.0]).unwrap();
        assert!(s.near_singular);
        let a = m(2, 2, &[1.0, 2.0, 2.0, 2.0]);
        let s = a.solve_linear_system(&[4.0, 6.0]).unwrap();
        assert!(!s.near_singular);
        assert!((s.x[0] - 2.0).abs() < 1e-12 && (s.x[1] - 1.0).abs() < 1e-12);
        let a = m(3, 3, &[1.0, 1.0, 2.0, 2.0, 4.0, -3.0, 3.0, 6.0, -5.0]);
        let s = a.solve_linear_system(&[9.0, 1.0, 0.0]).unwrap();
        for (x, e) in s.x.iter().zip([1.0, 2.0, 3.0]) {
            assert!((x - e).abs() < 1e-12);
        }
    }

    #[test]
    fn solve_errors() {
        let a = m(2, 3, &[1.0; 6]);
        assert!(matches!(
            a.solve_linear_system(&[1.0, 2.0]),
            Err(NumError::InvalidInput { .. })
        ));
        let a = m(2, 2, &[1.0, 0.0, 0.0, 1.0]);
        assert!(matches!(
            a.solve_linear_system(&[1.0]),
            Err(NumError::InvalidInput { .. })
        ));
        let z = m(2, 2, &[1.0, 2.0, 0.0, 0.0]);
        let singular = z.solve_linear_system(&[1.0, 2.0]).unwrap_err();
        // a call frame over the decomposition's singular system (upstream `SM_ERR`)
        assert!(matches!(singular, NumError::Call { .. }));
        assert!(matches!(
            singular.cause().and_then(NumError::failure),
            Some(&NumFailure::Singular { .. })
        ));
        assert_eq!(singular.kind(), ErrorKind::Refused);
        assert_eq!(
            singular.cause().map(NumError::operation),
            Some("geom::matrix::Matrix::lu_decompose")
        );
        let big = Matrix::new(MAX_MATRIX_SIZE + 1, MAX_MATRIX_SIZE + 1);
        assert!(matches!(
            big.solve_linear_system(&vec![0.0; MAX_MATRIX_SIZE + 1]),
            Err(NumError::Exhausted {
                limit: Limit::MatrixSize {
                    rows: 1001,
                    limit: 1000
                },
                ..
            })
        ));
        let empty = Matrix::new(0, 0);
        assert_eq!(empty.solve_linear_system(&[]).unwrap().x, Vec::<f64>::new());
    }

    #[test]
    fn lu_zero_row_leaves_matrix() {
        let mut a = m(2, 2, &[3.0, 1.0, 0.0, 1e-13]);
        let before = a.clone();
        assert!(a.lu_decompose().is_err());
        assert_eq!(a, before);
        let mut r = m(2, 3, &[0.0; 6]);
        assert!(matches!(
            r.lu_decompose(),
            Err(NumError::InvalidInput { .. })
        ));
    }

    #[test]
    fn lu_round_trip() {
        let a = m(3, 3, &[0.0, 2.0, 1.0, 4.0, 1.0, 0.0, 1.0, 1.0, 5.0]);
        let mut lu = a.clone();
        let d = lu.lu_decompose().unwrap();
        let x = lu.solve_with_lu(&d.index, &[3.0, 5.0, 7.0]).unwrap();
        for r in 0..3 {
            let row = a.row(r).unwrap();
            let ax: f64 = row.iter().zip(&x).map(|(p, q)| p * q).sum();
            assert!((ax - [3.0, 5.0, 7.0][r]).abs() < 1e-12);
        }
        assert!(lu.solve_with_lu(&[5, 0, 0], &[1.0, 2.0, 3.0]).is_err());
        assert!(lu.solve_with_lu(&d.index, &[1.0]).is_err());
    }

    #[test]
    fn identity_access_resize() {
        let mut a = Matrix::new(3, 3);
        a.make_identity().unwrap();
        assert_eq!(a.as_slice(), &[1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]);
        assert!(a.is_symmetric());
        a.add_to(0, 2, 2.5).unwrap();
        assert_eq!(a.at(0, 2).unwrap(), 2.5);
        assert!(!a.is_symmetric());
        a.set_at(2, 0, 2.5).unwrap();
        assert!(a.is_symmetric());
        assert!(a.at(3, 0).is_err());
        assert!(a.set_at(0, 3, 1.0).is_err());
        assert_eq!(a.row(1).unwrap(), &[0.0, 1.0, 0.0]);
        assert!(a.row(3).is_none());
        a.row_mut(1).unwrap()[0] = 7.0;
        assert_eq!(a.at(1, 0).unwrap(), 7.0);
        let keep = a.clone();
        a.set_size(3, 3).unwrap();
        assert_eq!(a, keep);
        a.set_size(2, 4).unwrap();
        assert_eq!((a.num_rows(), a.num_columns()), (2, 4));
        assert!(a.make_identity().is_err());
        a.clear();
        assert!(a.as_slice().iter().all(|&x| x == 0.0));
        assert!(!Matrix::new(0, 0).is_symmetric());
        assert!(Matrix::from_row_major(2, 2, vec![1.0]).is_err());
    }

    /// Fuzz regression: caller-chosen sizes whose element count overflows or cannot
    /// be allocated return `InvalidInput` or `Exhausted` instead of aborting.
    #[test]
    fn huge_sizes_fail_softly() {
        // Sized by the pointer width so the test runs on 32-bit targets too: `half` squared
        // overflows `usize`, and `big` is `2^40` on 64 bits, `2^8` on 32 (either way
        // `big << 20` elements is far above the allocation ceiling).
        let half = 1usize << (usize::BITS / 2);
        let big = 1usize << (usize::BITS - 24);
        assert!(matches!(
            Matrix::try_new(half, half),
            Err(NumError::InvalidInput { .. })
        ));
        assert!(matches!(
            Matrix::try_new(usize::MAX / 8, 2),
            Err(NumError::Exhausted { .. })
        ));
        let mut a = m(2, 2, &[1.0, 2.0, 3.0, 4.0]);
        let keep = a.clone();
        assert!(a.set_size(usize::MAX, 3).is_err());
        assert!(a.set_size(big, 1 << 20).is_err());
        assert_eq!(a, keep);
        assert_eq!(Matrix::try_new(2, 3).unwrap(), Matrix::new(2, 3));
    }

    #[test]
    fn allocation_ceiling_rejected() {
        let rows = crate::limits::MAX_ALLOC_BYTES / size_of::<f64>() + 1;
        assert!(matches!(
            Matrix::try_new(rows, 1),
            Err(NumError::Exhausted {
                operation: "geom::matrix::Matrix::try_new",
                limit: Limit::Allocation { count },
            }) if count == rows
        ));
    }

    #[test]
    fn element_count_overflow_rejected() {
        assert!(matches!(
            Matrix::try_new(usize::MAX, 2),
            Err(NumError::InvalidInput {
                operation: "geom::matrix::Matrix::try_new",
                reason: Invalid::Overflows,
            })
        ));
    }

    #[test]
    fn failed_resize_preserves_matrix() {
        let mut a = m(2, 3, &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        let keep = a.clone();
        let rows = crate::limits::MAX_ALLOC_BYTES / size_of::<f64>() + 1;
        for (rows, cols, kind) in [
            (rows, 1, ErrorKind::Exhausted),
            (usize::MAX, 2, ErrorKind::Refused),
        ] {
            assert_eq!(a.set_size(rows, cols).map_err(|e| e.kind()), Err(kind));
            assert_eq!(a, keep);
        }
    }

    #[test]
    fn jacobi_symmetric() {
        let mut a = m(3, 3, &[2.0, -1.0, 0.0, -1.0, 2.0, -1.0, 0.0, -1.0, 2.0]);
        let orig = a.clone();
        let e = a.eigen_system_jacobi().unwrap();
        assert_eq!(a, orig);
        let s2 = 2f64.sqrt();
        for (x, ex) in e.values.iter().zip([2.0 - s2, 2.0, 2.0 + s2]) {
            assert!((x - ex).abs() < 1e-12);
        }
        assert!(e.rotations > 0);
        let mut b = orig.clone();
        let (vals, vecs) = b.compute_3x3_eigen_vectors().unwrap();
        assert_eq!(vals.to_vec(), e.values);
        assert_eq!(vecs[1].x, e.vectors.at(0, 1).unwrap());
        let mut ns = m(2, 2, &[1.0, 2.0, 3.0, 4.0]);
        assert!(ns.eigen_system_jacobi().is_err());
        assert!(ns.compute_3x3_eigen_vectors().is_err());
        let mut ns3 = m(3, 3, &[1.0, 2.0, 0.0, 3.0, 4.0, 0.0, 0.0, 0.0, 1.0]);
        assert!(matches!(
            ns3.compute_3x3_eigen_vectors(),
            Err(NumError::Failed { .. })
        ));
    }

    /// An off-diagonal entry near 1e-14 between two equal, or nearly equal, diagonal entries
    /// turns by an eighth of a turn, whatever the other rows hold.
    #[test]
    fn jacobi_small_entry_between_equal_diagonals() {
        let (p, q) = (5.515729545823031e-9, 7.354306061097375e-9);
        #[rustfmt::skip]
        let nearly = [
            2e-12, 1e-14, 0.0, 0.0, 0.0,
            1e-14, 2.0000000000000004e-12, 0.0, 0.0, 0.0,
            0.0, 0.0, -1.6547188637469094e-8, -p, -p,
            0.0, 0.0, -p, -q, -q,
            0.0, 0.0, -p, -q, 0.0,
        ];
        let (r, s) = (2.3751907029066442e-7, 3.166920937208859e-7);
        #[rustfmt::skip]
        let equal = [
            1.0, 9.9999e-15, 0.0, 0.0, 0.0,
            9.9999e-15, 1.0, 0.0, 0.0, 0.0,
            0.0, 0.0, -1.979325585755537e-7, 0.0, r,
            0.0, 0.0, 0.0, -1.5834604686044295e-7, -s,
            0.0, 0.0, r, -s, -2.7710558200577516e-7,
        ];
        for a in [nearly, equal] {
            let e = m(5, 5, &a).eigen_system_jacobi().unwrap();
            let v = e.vectors.as_slice();
            for i in 0..5 {
                for j in 0..5 {
                    let av: f64 = (0..5).map(|k| a[i * 5 + k] * v[k * 5 + j]).sum();
                    let miss = av - v[i * 5 + j] * e.values[j];
                    assert!(miss.abs() < 1e-13, "{i} {j}: {miss}");
                }
            }
        }
    }

    /// A matrix that the solver got in the tests of `scx-make`. Its entries are below 6e-6, so
    /// the solver stopped 0.026 rad from the smallest direction.
    #[test]
    fn jacobi_small_covariance() {
        #[rustfmt::skip]
        let mut a = m(3, 3, &[
            4.062809442195366e-10, 4.7978313830466556e-8, -3.246995140204438e-12,
            4.7978313830466556e-8, 5.909835356445164e-6, -4.3774093272023797e-10,
            -3.246995140204438e-12, -4.3774093272023797e-10, 2.8721780592690553e-11,
        ]);
        let (_, [least, _, _]) = a.compute_3x3_eigen_vectors().unwrap();
        // from 70 digits
        let exact = Vec3::new(
            0.999_636_288_308_612_2,
            -0.008_117_359_357_928_875,
            -0.025_717_689_896_949_406,
        );
        let sine = least.cross(exact).length();
        assert!(sine < 1e-9, "{sine}");
    }

    /// A power of two changes the size of the eigenvalues only.
    #[test]
    fn jacobi_follows_the_size_of_the_matrix() {
        let three = [3.0, 1.0, -2.0, 1.0, 5.0, 0.25, -2.0, 0.25, 4.0];
        #[rustfmt::skip]
        let four = [
            1.0, 2.0, 0.0, -1.0,
            2.0, 1.0, 3.0, 0.5,
            0.0, 3.0, -7.0, 1e-5,
            -1.0, 0.5, 1e-5, 2.0,
        ];
        for (n, a) in [(3, &three[..]), (4, &four[..])] {
            let of_size = |s: f64| {
                let orig = m(n, n, &a.iter().map(|x| x * s).collect::<Vec<_>>());
                let mut used = orig.clone();
                let e = used.eigen_system_jacobi().unwrap();
                assert_eq!(used, orig, "{s}");
                e
            };
            let first = of_size(powi(0.5, 6));
            let largest = a.iter().fold(0.0, |big: f64, x| big.max(x.abs()));
            for i in 0..n {
                for j in 0..n {
                    let v = |k: usize| first.vectors.at(k, j).unwrap();
                    let av: f64 = (0..n).map(|k| a[i * n + k] * v(k)).sum();
                    let miss = av - v(i) * first.values[j] * 64.0;
                    assert!(miss.abs() < 1e-14 * largest, "{n} {i} {j}: {miss}");
                }
            }
            for k in [20, 30, 40, 100, 500, 1000] {
                let e = of_size(powi(0.5, k));
                assert_eq!(e.vectors, first.vectors, "{n} 2^-{k}");
                for (x, y) in e.values.iter().zip(&first.values) {
                    assert_eq!(*x, y * powi(0.5, k - 6), "{n} 2^-{k}");
                }
            }
        }
    }

    #[test]
    fn jacobi_of_zeros() {
        let e = m(3, 3, &[0.0; 9]).eigen_system_jacobi().unwrap();
        assert_eq!(e.values, [0.0; 3]);
        let identity = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
        assert_eq!(e.vectors, m(3, 3, &identity));
    }

    #[test]
    fn jacobi_non_finite() {
        // The eigenvalues of a matrix with an infinite or NaN entry are not defined (the
        // pin returned `[0, inf]` and NaN here): refused.
        let mut a = m(2, 2, &[f64::INFINITY, 1.0, 1.0, 0.0]);
        assert!(matches!(
            a.eigen_system_jacobi(),
            Err(NumError::InvalidInput { .. })
        ));
        let mut b = m(
            3,
            3,
            &[f64::INFINITY, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0],
        );
        assert!(matches!(
            b.compute_3x3_eigen_vectors(),
            Err(NumError::InvalidInput { .. })
        ));
        let mut nan = m(1, 1, &[f64::NAN]);
        assert!(matches!(
            nan.eigen_system_jacobi(),
            Err(NumError::InvalidInput { .. })
        ));
    }
}
