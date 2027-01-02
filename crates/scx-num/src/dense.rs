// Written for solidcorex. Apache-2.0.
//! Two dense solvers for small systems that are not square: every solution of `A x = b`
//! ([`affine_solutions`], elimination with complete pivoting) and the least squares solution
//! of an overdetermined one ([`least_squares`], Householder QR; [`triangular_factor`] its
//! triangle, for several over one matrix; [`shortest_solution`] the shortest solution of an
//! underdetermined one by the same factors). The first two solves follow solidcore's
//! (`blend_setback.rs`, `affine_solutions` and `least_squares`). The square solves are
//! [`crate::matrix`]'s, and [`cholesky_factor`] is the factor of a symmetric positive definite
//! matrix.

use core::fmt;

use scx_base::error::ErrorKind;

use crate::limits::fits;
use crate::matrix::Matrix;
use crate::wide::{Number, Wide};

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
/// directions are too large to store ([`crate::limits::MAX_ALLOC_BYTES`]).
#[must_use]
#[allow(clippy::neg_cmp_op_on_partial_ord)] // a NaN is refused
pub fn affine_solutions(a: &Matrix, b: &[f64], tolerance: f64) -> Option<AffineSolutions> {
    let n = a.num_columns();
    if n == 0 || b.len() != a.num_rows() || !finite(a.as_slice()) || !finite(b) {
        return None;
    }
    // the directions of `free` unknowns, or `origin` alone
    let too_large = |free: usize| !n.checked_mul(free.max(1)).is_some_and(fits::<f64>);
    // at least `n` less the rows are free
    if too_large(n.saturating_sub(a.num_rows())) {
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
    // dependent rows leave more unknowns free
    if too_large(n - rank) {
        return None;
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
    let mut directions = Vec::with_capacity(n - rank);
    for f in rank..n {
        let mut z = solved(&|row| row.get(f).map(|x| -x))?;
        *z.get_mut(*unknowns.get(f)?)? = 1.0;
        directions.push(z);
    }
    (finite(&origin) && directions.iter().all(|z| finite(z)))
        .then_some(AffineSolutions { origin, directions })
}

/// Puts the lower triangle `L` of `A = L Lᵀ` in the place of the lower triangle of `a`, the
/// symmetric `A` of `n` rows, row after row; what is above the diagonal is not read and stays.
/// Each entry loses its products in the order of the columns. No pivoting, which a positive
/// definite matrix does not need.
///
/// # Errors
///
/// [`CholeskyError::Shape`] where `a` is not `n` by `n`, and [`CholeskyError::NotDefinite`]
/// where a pivot is not positive and finite, so `A` is not positive definite (or too near to
/// it for the rounding). `a` has no meaning after an error.
pub fn cholesky_factor(a: &mut [f64], n: usize) -> Result<(), CholeskyError> {
    let shape = CholeskyError::Shape {
        size: n,
        entries: a.len(),
    };
    if n.checked_mul(n) != Some(a.len()) {
        return Err(shape);
    }
    (0..n).try_for_each(|i| cholesky_row(a, n, i))
}

/// Row `i` of [`cholesky_factor`], the rows before it done: a caller that pays for its work asks
/// between two of them.
///
/// # Errors
///
/// As for [`cholesky_factor`].
pub(crate) fn cholesky_row(a: &mut [f64], n: usize, i: usize) -> Result<(), CholeskyError> {
    // none of the splits below fails in a slice of `n` by `n`, so the shape is the error there too
    let shape = CholeskyError::Shape {
        size: n,
        entries: a.len(),
    };
    let Some((done, rest)) = a.split_at_mut_checked(i * n) else {
        return Err(shape);
    };
    for (j, row) in done.chunks_exact(n).enumerate() {
        let (Some((left, [x, ..])), Some((above, [d, ..]))) =
            (rest.split_at_mut_checked(j), row.split_at_checked(j))
        else {
            return Err(shape);
        };
        *x = left.iter().zip(above).fold(*x, |v, (l, m)| v - l * m) / d;
    }
    let Some((left, [x, ..])) = rest.split_at_mut_checked(i) else {
        return Err(shape);
    };
    let pivot = left.iter().fold(*x, |v, l| v - l * l);
    if !(pivot > 0.0 && pivot.is_finite()) {
        return Err(CholeskyError::NotDefinite { row: i });
    }
    *x = pivot.sqrt();
    Ok(())
}

/// Why a matrix has no Cholesky factor ([`cholesky_factor`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CholeskyError {
    /// The slice does not hold `size` by `size` entries: a mistake in the call, whatever the
    /// entries are.
    Shape {
        /// The rows asked.
        size: usize,
        /// The entries given.
        entries: usize,
    },
    /// A pivot is not positive and finite: the matrix is not positive definite, or too near to
    /// it for the rounding.
    NotDefinite {
        /// The row whose pivot failed.
        row: usize,
    },
}

impl CholeskyError {
    /// The cause's kind (research 62 §10): a refused request.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Shape { .. } => "cholesky_shape",
            Self::NotDefinite { .. } => "cholesky_not_definite",
        }
    }
}

impl fmt::Display for CholeskyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Shape { size, entries } => {
                write!(f, "{entries} entries are not a matrix of {size} by {size}")
            }
            Self::NotDefinite { row } => write!(
                f,
                "the matrix is not positive definite: row {row}'s pivot is not positive and finite"
            ),
        }
    }
}

impl std::error::Error for CholeskyError {}

/// The `x` at which `|A x - b|` is least, by Householder QR: `None` for fewer rows than
/// columns, for a `b` not as long as `A` has rows, where a value of `A`, `b` or `x` is not
/// finite, and where `A`'s columns are dependent (a diagonal entry of the triangle at most
/// `tolerance` of the largest). The entries may have any size: where a product would leave the
/// range, the reduction goes on in [`Wide`]. The result has the errors of a Householder QR,
/// small against the columns and `b`, and not against each value of `x`: with columns near to
/// dependent it can be without a right digit, and a `tolerance` of 0 does not refuse them.
#[must_use]
pub fn least_squares(a: &Matrix, b: &[f64], tolerance: f64) -> Option<Vec<f64>> {
    let (m, n) = (a.num_rows(), a.num_columns());
    if m < n || b.len() != m {
        return None;
    }
    let plain = in_products_range(a.as_slice()) && in_products_range(b);
    let usable = plain || (finite(a.as_slice()) && finite(b));
    if !usable {
        return None;
    }
    // the columns, the right-hand side last
    let mut system = Reduction::new(columns_of(a, b), m, n);
    if plain && system.solve(tolerance)? {
        return Some(system.solution());
    }
    let mut system = system.widened();
    system.solve(tolerance)?;
    let x: Vec<f64> = system.solution().into_iter().map(Wide::double).collect();
    finite(&x).then_some(x)
}

/// The upper triangle `R` of `A`'s QR factors, square: `|R x| = |A x|` for every `x`, so a
/// least squares over the rows of `A` is one over the rows of `R`. `None` for fewer rows than
/// columns, for no columns, and where a value of `A` or `R` is not finite. The entries may have
/// any size, as in [`least_squares`]; a value of `R` below the range of the doubles is rounded
/// to one of them, or to 0.
#[must_use]
pub fn triangular_factor(a: &Matrix) -> Option<Matrix> {
    let (m, n) = (a.num_rows(), a.num_columns());
    if m < n || n == 0 {
        return None;
    }
    let plain = in_products_range(a.as_slice());
    if !plain && !finite(a.as_slice()) {
        return None;
    }
    let mut system = Reduction::new(columns_of(a, &[]), m, n);
    let out = if plain && system.reflect()? {
        system.triangle(|x| x)?
    } else {
        let mut system = system.widened();
        system.reflect()?;
        let out = system.triangle(Wide::double)?;
        if !finite(&out) {
            return None;
        }
        out
    };
    Matrix::from_row_major(n, n, out).ok()
}

/// The shortest solution of `Aᵀ x = b`, with the triangle it was found by ([`shortest_solution`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Shortest {
    /// The triangle `R` of `A`, as [`triangular_factor`] gives it.
    pub triangle: Matrix,
    /// The shortest `x`. `None` where a diagonal entry of `R` is 0 or a value of `x` is not finite.
    pub solution: Option<Vec<f64>>,
}

/// The `x` of least length with `Aᵀ x = b`, by the Householder factors `A = Q R`: `Rᵀ z = b`, and
/// `x = Q z`. `Q` is applied as the reflections it was found as, so `x` is, but for the rounding of
/// the factors, the shortest solution of equations within rounding of those given, also where they
/// almost repeat each other. `None` where [`triangular_factor`] gives none, for a `b` not as long as
/// `A` has columns, and where a value of `b` is not finite. The entries may have any size, as in
/// [`least_squares`].
#[must_use]
pub fn shortest_solution(a: &Matrix, b: &[f64]) -> Option<Shortest> {
    let (m, n) = (a.num_rows(), a.num_columns());
    if m < n || n == 0 || b.len() != n || !finite(b) {
        return None;
    }
    let plain = in_products_range(a.as_slice());
    if !plain && !finite(a.as_slice()) {
        return None;
    }
    let mut system = Reduction::new(columns_of(a, &[]), m, n);
    if plain
        && system.reflect()?
        && let Some(x) = system.shortest(b)
    {
        let triangle = Matrix::from_row_major(n, n, system.triangle(|x| x)?).ok()?;
        let solution = finite(&x).then_some(x);
        return Some(Shortest { triangle, solution });
    }
    let mut system = system.widened();
    system.reflect()?;
    let out = system.triangle(Wide::double)?;
    if !finite(&out) {
        return None;
    }
    let triangle = Matrix::from_row_major(n, n, out).ok()?;
    let x = system.shortest(b);
    let solution = x
        .map(|x| x.into_iter().map(Wide::double).collect::<Vec<_>>())
        .filter(|x| finite(x));
    Some(Shortest { triangle, solution })
}

/// The columns of `a` one after the other, and `last` after them.
fn columns_of(a: &Matrix, last: &[f64]) -> Vec<f64> {
    let n = a.num_columns();
    let mut columns = Vec::with_capacity(a.as_slice().len() + last.len());
    for j in 0..n {
        // perf: `skip(j)` in place of the slice costs a small system 3%
        let from = a.as_slice().get(j..).unwrap_or_default();
        columns.extend(from.iter().step_by(n));
    }
    columns.extend(last);
    columns
}

/// The numbers a [`Reduction`] is made in.
trait Reduced: Number + From<f64> {
    /// Whether `self`, the sum of the squares of a column, is large enough to reflect with.
    fn squares_hold(self) -> bool;
    /// Whether `self`, a sum of products, is so large that those below the range do not count.
    fn sum_holds(self) -> bool;
    /// Whether `self`, the result of a product or a quotient of numbers other than 0, is not
    /// below the range.
    fn holds(self) -> bool;
    /// A factor above this takes its reflection through without a look at the values: with a
    /// vector whose squares sum to `square`, its sum of products holds ([`Self::sum_holds`]), and
    /// so do its products with values from `least` on.
    fn enough(square: Self, least: Self) -> Self;
    /// Whether `self`, a [`Reduction::least`], is too low to tell much.
    fn is_low(self) -> bool;
    /// Whether the products of `self`, a value of the solution, with the triangle stay below
    /// the top of the range.
    fn products_hold(self) -> bool;
    /// Whether every value is one that a reduction can start with ([`PRODUCTS_RANGE`]).
    fn can_start(x: &[Self]) -> bool;
}

/// Whether a sum of squares is in `[2^-128, 2^128]`, far from where a square leaves the range:
/// its terms are finite, and those that underflow are too small to count. Not for 0 or a NaN.
pub(crate) fn in_plain_range(squares: f64) -> bool {
    const LEAST: f64 = f64::from_bits((1023 - 128) << 52);
    const MOST: f64 = f64::from_bits((1023 + 128) << 52);
    (LEAST..=MOST).contains(&squares)
}

/// `2^-R` and `2^R`, `R` = 350: a reduction starts in doubles where every entry of its columns
/// is 0 or of a size between them.
///
/// It goes on in doubles while no product or quotient leaves the range, asked before a column
/// is changed. So the doubles give what [`Wide`] would, but for what a sum loses to terms
/// below the range, which is far less than its rounding:
/// - **Above.** A matrix has at most `2^27` values ([`crate::limits::MAX_ALLOC_BYTES`]), so at
///   most `2^14` columns, and a reflection keeps lengths but for rounding. A column stays below
///   `2^(R + 15)`, and one that is reflected with is at least `2^-R` long
///   ([`Reduced::squares_hold`]). A sum of products is then below `2^(2 R + 33)`, and the factor
///   of a reflection below `2^(2 R + 17)`.
/// - **Sums.** `2^27` products below the range are off by `2^-1048` together: `2^-148` of a sum
///   from `2^-900` on. For a smaller one each product is asked. So a product can still round to
///   zero in a sum: the loss to the range is bounded, and no identity to the bit with [`Wide`] is
///   claimed where a sum cancels.
/// - **Updates.** [`Reduction::least`] is a size that no value other than 0 is below. Where the
///   factor times it may leave the range ([`Reduced::enough`]), each product is asked. The difference of two doubles from `l` on is 0 or at
///   least `2^-53 l`, which gives the next `least` with no look at the values. Where that has
///   become low, the values are looked at again.
/// - **Back substitution.** Each quotient and each product is asked.
const PRODUCTS_RANGE: [u64; 2] = [(1023 - 350) << 52, (1023 + 350) << 52];

/// The least size in [`PRODUCTS_RANGE`].
const LEAST_AT_START: f64 = f64::from_bits(PRODUCTS_RANGE[0]);

/// Whether every value is 0 or of a size in [`PRODUCTS_RANGE`].
fn in_products_range(x: &[f64]) -> bool {
    let [least, most] = PRODUCTS_RANGE;
    // perf: no branch and no comparison a value. The top bit is set in the first term for a
    // size above `most`, and in the second for one below `least` that is not 0.
    let outside = x.iter().fold(0, |all, x| {
        let size = x.abs().to_bits();
        all | (size + (i64::MAX as u64 - most)) | (size.wrapping_sub(least) & !size.wrapping_sub(1))
    });
    outside >> 63 == 0
}

impl Reduced for f64 {
    #[inline]
    fn squares_hold(self) -> bool {
        // 2^-700
        const LEAST: f64 = f64::from_bits((1023 - 700) << 52);
        self >= LEAST
    }
    #[inline]
    fn sum_holds(self) -> bool {
        // 2^-900
        const LEAST: f64 = f64::from_bits((1023 - 900) << 52);
        self.abs() >= LEAST
    }
    #[inline]
    fn holds(self) -> bool {
        self.abs() >= f64::MIN_POSITIVE
    }
    #[inline]
    fn enough(square: Self, least: Self) -> Self {
        // the factor is twice the sum over `square`; each with a power of two to spare for the
        // roundings, and infinite for a `least` of 0
        const SUM: f64 = f64::from_bits((1023 - 898) << 52);
        (SUM / square).max(2.0 * f64::MIN_POSITIVE / least)
    }
    #[inline]
    fn is_low(self) -> bool {
        // 2^-950: a factor down to 2^-72 still tells
        const LOW: f64 = f64::from_bits((1023 - 950) << 52);
        self < LOW
    }
    #[inline]
    fn products_hold(self) -> bool {
        // 2^600: a product with the triangle is below 2^965, and so is a sum of 2^14 of them
        const MOST: f64 = f64::from_bits((1023 + 600) << 52);
        self.abs() <= MOST
    }
    fn can_start(x: &[Self]) -> bool {
        in_products_range(x)
    }
}

impl Reduced for Wide {
    fn squares_hold(self) -> bool {
        // one not finite is carried on, and the result refused
        !self.is_zero()
    }
    fn sum_holds(self) -> bool {
        true
    }
    fn holds(self) -> bool {
        true
    }
    fn enough(_: Self, _: Self) -> Self {
        Self::ZERO
    }
    fn is_low(self) -> bool {
        false
    }
    fn products_hold(self) -> bool {
        true
    }
    fn can_start(_: &[Self]) -> bool {
        true
    }
}

/// A Householder QR under way, by columns. In doubles it stops before a step in which a value
/// would leave their range, and [`Self::widened`] goes on from there: no step is done twice.
struct Reduction<T> {
    /// The columns to reduce one after the other and, for a solve, the right-hand side last.
    /// The rows of the triangle above its diagonal are left in them.
    // perf: in one allocation; one for each column makes a small system a third dearer
    columns: Vec<T>,
    /// The length of a column.
    height: usize,
    /// The triangle's diagonal, for the columns done.
    diagonal: Vec<T>,
    /// How many of the columns are to be reduced.
    count: usize,
    /// How many values of the solution are still to be found, from the last; it takes the
    /// place of the right-hand side.
    left: usize,
    /// A size that no value still to be reduced, other than 0, is below.
    least: T,
    /// The lowest that `least` was: no value of the triangle above its diagonal, other than 0,
    /// is below it.
    lowest: T,
    /// The reflection to go on with.
    begun: Option<Mirror<T>>,
}

/// A reflection under way.
struct Mirror<T> {
    /// The diagonal entry that its column gives.
    to: T,
    /// The sum of the squares of its vector, which is in the place of its column.
    square: T,
    /// The least size of a factor other than 0 so far, at most 1.
    smallest: T,
    /// How many of the columns after its own it has been applied to.
    others: usize,
}

impl<T: Reduced> Mirror<T> {
    /// The reflection of `column` onto the first axis, its vector put in the place of `column`.
    /// `squares` is the sum of the squares of `column`.
    fn new(column: &mut [T], squares: T) -> Option<Self> {
        let size = squares.root();
        // away from the column, so that nothing cancels
        let first = column.first_mut()?;
        let to = if first.above(T::ZERO) { -size } else { size };
        *first = *first - to;
        Some(Self {
            to,
            square: column.iter().map(|&x| x * x).sum(),
            smallest: T::ONE,
            others: 0,
        })
    }
}

/// Goes on with `mirror`, whose vector is `v`, over the columns `others` from row `k` on, each
/// asked before it is changed. `Some(false)` before one that the numbers do not hold. No value of
/// `v` or `others` other than 0 is below `least`.
// perf: a call of its own keeps the loops' values in registers
#[inline(never)]
fn reflect_others<T: Reduced>(
    mirror: &mut Mirror<T>,
    v: &[T],
    others: &mut [T],
    k: usize,
    least: T,
) -> Option<bool> {
    let square = mirror.square;
    let mut smallest = mirror.smallest;
    // perf: one comparison a column; its values are looked at only where that does not tell
    let enough = T::enough(square, least);
    let height = v.len() + k;
    for x in others.chunks_exact_mut(height).skip(mirror.others) {
        let x = x.get_mut(k..)?;
        let along = v.iter().zip(&*x).map(|(&v, &x)| v * x).sum::<T>();
        let s = T::TWO * along / square;
        let size = s.size();
        if size.above(enough) {
            smallest = if smallest.above(size) { size } else { smallest };
        } else if !values_hold(v, x, along, size) {
            mirror.smallest = smallest;
            return Some(false);
        } else if smallest.above(size) && !along.is_zero() {
            smallest = size;
        }
        for (x, &v) in x.iter_mut().zip(v) {
            *x = *x - s * v;
        }
        mirror.others += 1;
    }
    mirror.smallest = smallest;
    Some(true)
}

/// The question of [`reflect_others`] asked of the values: whether the products that `along` sums,
/// the factor of the size `s` and its products with `v` are in the range.
#[cold]
#[inline(never)]
fn values_hold<T: Reduced>(v: &[T], x: &[T], along: T, s: T) -> bool {
    let summed = along.sum_holds()
        || v.iter()
            .zip(x)
            .all(|(&v, &x)| v.is_zero() || x.is_zero() || (v * x).holds());
    let taken = s.holds() && v.iter().all(|&v| v.is_zero() || (s * v).holds());
    summed && (along.is_zero() || taken)
}

impl<T: Reduced> Reduction<T> {
    fn new(columns: Vec<T>, height: usize, count: usize) -> Self {
        Self {
            columns,
            height,
            diagonal: Vec::with_capacity(count),
            count,
            left: count,
            least: T::from(LEAST_AT_START),
            lowest: T::from(LEAST_AT_START),
            begun: None,
        }
    }

    /// The reflections that clear the columns below their diagonal, each applied to every
    /// column after its own. A zero column is left as it is, its diagonal zero. `Some(false)`
    /// before the reflection of a column that the numbers do not hold.
    fn reflect(&mut self) -> Option<bool> {
        for k in self.diagonal.len()..self.count {
            let (done, rest) = self.columns.split_at_mut_checked((k + 1) * self.height)?;
            let column = done.get_mut(k * self.height + k..)?;
            let begun = self.begun.take();
            let mut mirror = if let Some(begun) = begun {
                begun
            } else {
                let squares = column.iter().map(|&x| x * x).sum::<T>();
                if !squares.squares_hold() {
                    if column.iter().any(|x| !x.is_zero()) {
                        return Some(false);
                    }
                    self.diagonal.push(T::ZERO);
                    continue;
                }
                if self.least.is_low()
                    && T::can_start(column)
                    && rest
                        .chunks_exact(self.height)
                        .all(|x| x.get(k..).is_some_and(T::can_start))
                {
                    self.least = T::from(LEAST_AT_START);
                }
                Mirror::new(column, squares)?
            };
            if !reflect_others(&mut mirror, column, rest, k, self.least)? {
                self.begun = Some(mirror);
                return Some(false);
            }
            self.least = mirror.smallest * self.least * T::from(f64::EPSILON / 2.0);
            if self.lowest.above(self.least) {
                self.lowest = self.least;
            }
            self.diagonal.push(mirror.to);
        }
        Some(true)
    }

    /// The least squares solution in place of the last column: `None` where the columns are
    /// dependent by `tolerance`, `Some(false)` where a value leaves the numbers' range.
    fn solve(&mut self, tolerance: f64) -> Option<bool> {
        if self.diagonal.len() < self.count && !self.reflect()? {
            return Some(false);
        }
        let largest = self.diagonal.iter().fold(T::ZERO, |m, &d| {
            let d = d.size();
            if d.above(m) { d } else { m }
        });
        let least = T::from(tolerance) * largest;
        if !self.diagonal.iter().all(|&d| d.size().above(least)) {
            return None;
        }
        let (columns, x) = self
            .columns
            .split_at_mut_checked(self.count * self.height)?;
        let x = x.get_mut(..self.count)?;
        while let Some(k) = self.left.checked_sub(1) {
            let (before, here) = x.split_at_mut_checked(k)?;
            let here = here.first_mut()?;
            let value = *here / *self.diagonal.get(k)?;
            let column = columns.get(k * self.height..)?.get(..k)?;
            let product_lost = |r: &[T]| {
                !(value * self.lowest).holds()
                    && r.iter().any(|&r| !r.is_zero() && !(r * value).holds())
            };
            let lost = !here.is_zero() && (!value.holds() || product_lost(column));
            if lost || !value.products_hold() {
                return Some(false);
            }
            *here = value;
            for (b, &r) in before.iter_mut().zip(column) {
                *b = *b - r * value;
            }
            self.left = k;
        }
        Some(true)
    }

    /// The solution that [`Self::solve`] left.
    fn solution(mut self) -> Vec<T> {
        let mut x = self.columns.split_off(self.count * self.height);
        x.truncate(self.count);
        x
    }

    /// The shortest `x` whose products with the columns as they were are `b`, after
    /// [`Self::reflect`]: `None` where a diagonal entry is 0 or a value leaves the numbers' range.
    fn shortest(&self, b: &[f64]) -> Option<Vec<T>> {
        let mut x: Vec<T> = b.iter().map(|&b| T::from(b)).collect();
        x.resize(self.height, T::ZERO);
        let columns = || self.columns.chunks_exact(self.height).take(self.count);
        // `Rᵀ z = b`, from the first
        for (i, (column, &d)) in columns().zip(&self.diagonal).enumerate() {
            let (before, here) = x.split_at_mut_checked(i)?;
            let here = here.first_mut()?;
            let mut value = *here;
            for (&r, &z) in column.iter().zip(&*before) {
                let product = r * z;
                if !(r.is_zero() || z.is_zero() || product.holds()) {
                    return None;
                }
                value = value - product;
            }
            let z = value / d;
            if d.is_zero() || !(value.is_zero() || z.holds()) || !z.products_hold() {
                return None;
            }
            *here = z;
        }
        // `x = Q z`: the reflections from the last to the first
        for (k, column) in columns().enumerate().rev() {
            let v = column.get(k..)?;
            let mut mirror = Mirror {
                to: T::ZERO,
                square: v.iter().map(|&v| v * v).sum(),
                smallest: T::ONE,
                others: 0,
            };
            // (of `x` no least size is known, so its values are looked at)
            if !reflect_others(&mut mirror, v, &mut x, k, T::ZERO)? {
                return None;
            }
        }
        Some(x)
    }

    /// The triangle that [`Self::reflect`] left, square, by rows, zero below its diagonal.
    fn triangle(&self, double: impl Fn(T) -> f64) -> Option<Vec<f64>> {
        let n = self.count;
        let mut out = vec![0.0; n * n];
        for (i, (row, &d)) in out.chunks_mut(n).zip(&self.diagonal).enumerate() {
            *row.get_mut(i)? = double(d);
            for (x, column) in row
                .iter_mut()
                .zip(self.columns.chunks_exact(self.height))
                .skip(i + 1)
            {
                *x = double(*column.get(i)?);
            }
        }
        Some(out)
    }
}

impl Reduction<f64> {
    /// The same reduction at the same step, its numbers without a limit to their exponent.
    #[cold]
    fn widened(self) -> Reduction<Wide> {
        let wide = |x: Vec<f64>| x.into_iter().map(Wide::from).collect::<Vec<_>>();
        Reduction {
            columns: wide(self.columns),
            diagonal: wide(self.diagonal),
            height: self.height,
            count: self.count,
            left: self.left,
            least: self.least.into(),
            lowest: self.lowest.into(),
            begun: self.begun.map(|m| Mirror {
                to: m.to.into(),
                square: m.square.into(),
                smallest: m.smallest.into(),
                others: m.others,
            }),
        }
    }
}

/// Whether `sum`, a rounded sum of squares, lost nothing to the range: it is in
/// `[2^-960, 2^1020]`, so far above the least number that a square rounded to a subnormal one
/// does not count.
pub(crate) fn squares_hold(sum: f64) -> bool {
    const LEAST: f64 = f64::from_bits((1023 - 960) << 52);
    const MOST: f64 = f64::from_bits((1023 + 1020) << 52);
    (LEAST..=MOST).contains(&sum)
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
    use crate::fmath;
    use crate::rational::scale_by_pow2;

    fn matrix(rows: usize, cols: usize, data: &[f64]) -> Matrix {
        Matrix::from_row_major(rows, cols, data.to_vec()).unwrap()
    }

    fn times(a: &Matrix, x: &[f64]) -> Vec<f64> {
        a.as_slice()
            .chunks(a.num_columns())
            .map(|r| r.iter().zip(x).map(|(a, b)| a * b).sum())
            .collect()
    }

    /// `L Lᵀ` of a lower triangle of whole numbers gives the triangle back with no rounding, and
    /// what was above the diagonal is still there.
    #[test]
    fn a_cholesky_factor_is_the_triangle_the_matrix_was_made_of() {
        for n in 0..7usize {
            let triangle = |i: usize, j: usize| match i.cmp(&j) {
                core::cmp::Ordering::Less => 0.0,
                core::cmp::Ordering::Equal => (i + 1) as f64,
                core::cmp::Ordering::Greater => (i * 5 + j * 3) as f64 % 7.0 - 3.0,
            };
            let above = |i: usize, j: usize| (100 * i + j) as f64;
            let mut a = vec![0.0; n * n];
            for i in 0..n {
                for j in 0..n {
                    a[i * n + j] = if j > i {
                        above(i, j)
                    } else {
                        (0..n).map(|k| triangle(i, k) * triangle(j, k)).sum()
                    };
                }
            }
            assert_eq!(cholesky_factor(&mut a, n), Ok(()), "{n}");
            for i in 0..n {
                for j in 0..n {
                    let want = if j > i { above(i, j) } else { triangle(i, j) };
                    assert_eq!(a[i * n + j], want, "{n}: {i} {j}");
                }
            }
        }
    }

    /// A pivot that is zero, negative, NaN or infinite, in the first row or after it.
    #[test]
    fn a_matrix_with_no_cholesky_factor_is_refused() {
        let refused = |row| Err(CholeskyError::NotDefinite { row });
        for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert_eq!(cholesky_factor(&mut [bad], 1), refused(0), "{bad}");
            let mut last = [1.0, 0.0, 0.0, bad];
            assert_eq!(cholesky_factor(&mut last, 2), refused(1), "{bad}");
        }
        // singular, and indefinite with a positive diagonal
        assert_eq!(cholesky_factor(&mut [1.0, 1.0, 1.0, 1.0], 2), refused(1));
        assert_eq!(cholesky_factor(&mut [1.0, 2.0, 2.0, 1.0], 2), refused(1));
        // an entry beside the diagonal that is no number, or whose square overflows
        for bad in [f64::NAN, f64::INFINITY, 1.0e200] {
            let mut beside = [1.0, bad, bad, 1.0];
            assert_eq!(cholesky_factor(&mut beside, 2), refused(1), "{bad}");
        }
    }

    /// A slice of another size is an error of its own, also where its entries have no factor,
    /// and where `n * n` is past `usize` and would wrap to the slice's length.
    #[test]
    fn a_slice_that_is_not_n_by_n_has_the_wrong_shape() {
        let half = 1 << (usize::BITS / 2);
        for (entries, n) in [
            (1, 0),
            (0, 1),
            (3, 2),
            (5, 2),
            (0, half),
            (0, usize::MAX),
            (1, usize::MAX),
        ] {
            for value in [1.0, -1.0, f64::NAN] {
                let found = cholesky_factor(&mut vec![value; entries], n);
                let want = CholeskyError::Shape { size: n, entries };
                assert_eq!(found, Err(want), "{entries} {n} {value}");
            }
        }
        // no rows and no entries agree
        assert_eq!(cholesky_factor(&mut [], 0), Ok(()));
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
        // `n (n - 2)` values fit and `n (n - 1)` do not: the two equations are dependent
        let n = 11_586;
        let zero = matrix(2, n, &vec![0.0; 2 * n]);
        assert_eq!(affine_solutions(&zero, &[0.0; 2], 1e-9), None);
    }

    /// Columns whose squares leave the range are solved; a solution past it is refused.
    #[test]
    fn least_squares_holds_at_any_size() {
        for size in [
            5e-324,
            1e-320,
            1e-200,
            1e-150,
            1e150,
            1e200,
            1e307,
            f64::MAX,
        ] {
            let x = least_squares(&matrix(1, 1, &[size]), &[size], 1e-12).unwrap();
            assert_eq!(x, [1.0], "{size:e}");
        }
        // subnormal on both sides, in one row and in two
        let u = f64::from_bits(1);
        for rows in [1, 2] {
            let a = matrix(rows, 1, &vec![28.0 * u; rows]);
            let x = least_squares(&a, &vec![u; rows], 1e-12).unwrap();
            assert!((x[0] * 28.0 - 1.0).abs() < 1e-15, "{x:?}");
        }
        // a right side whose products with the column leave the range, on each side of it
        let p = |e: i64| scale_by_pow2(1.0, e);
        for (a, b, want) in [
            (vec![p(-64)], vec![p(-1013)], p(-949)),
            (vec![p(200), p(-875)], vec![0.0, p(1000)], p(-275)),
            (vec![1.5 * p(-600)], vec![p(-1074)], p(-474) / 1.5),
            // the square of the column fits, and that of its reflection does not
            (vec![1.25 * p(511)], vec![p(34)], p(-477) / 1.25),
        ] {
            let x = least_squares(&matrix(a.len(), 1, &a), &b, 1e-12).unwrap();
            assert!((x[0] / want - 1.0).abs() < 1e-15, "{a:?}: {x:?}");
        }
        // no scale holds both entries of this column
        let wide = matrix(2, 1, &[p(600), p(-475)]);
        let x = least_squares(&wide, &[0.0, p(1000)], 1e-12).unwrap();
        assert_eq!(x, [p(-675)]);
        assert_eq!(triangular_factor(&wide).unwrap().as_slice(), [-p(600)]);
        // columns of two sizes: one is dependent by `tolerance`, and none is without it
        let two = matrix(2, 2, &[1e-200, 0.0, 0.0, 1e-170]);
        assert_eq!(least_squares(&two, &[1e-200, 1e-170], 1e-12), None);
        let x = least_squares(&two, &[1e-200, 1e-170], 0.0).unwrap();
        assert_eq!(x, [1.0, 1.0]);
        for size in [1e-200, 1e200] {
            let a = [1.0, 0.0, 1.0, 1.0, 1.0, 2.0, 1.0, 4.0].map(|x| x * size);
            let b = [1.0, 3.0, 2.0, 7.0].map(|x| x * size);
            let x = least_squares(&matrix(4, 2, &a), &b, 1e-12).unwrap();
            assert!((x[1] - 1.4).abs() < 1e-14 && (x[0] - 0.8).abs() < 1e-14);
        }
        assert_eq!(
            least_squares(&matrix(1, 1, &[1e-150]), &[1e200], 1e-12),
            None
        );
    }

    /// Systems whose entries, or whose values on the way, are too far apart for a power of two
    /// a column: a scale would erase one of them.
    #[test]
    fn entries_far_apart_are_all_kept() {
        let p = |e: i64| scale_by_pow2(1.0, e);
        for (a, b, want) in [
            // the second column asks for a scale, and the first has no exact one
            (
                [p(286), 0.0, p(-740) / 3.0, p(-500)],
                [p(286), p(-500)],
                [1.0, 1.0],
            ),
            // a right-hand side of two sizes
            (
                [p(-600), 0.0, 0.0, 1.75 * p(-600)],
                [1.0, p(-1074)],
                [p(600), p(-474) / 1.75],
            ),
            ([p(-537), 0.0, 0.0, p(538)], [p(-537), 0.0], [1.0, 0.0]),
            // every entry within `2^350`, and the second column `2^-900` long once reduced
            ([p(300), p(-300), p(-300), 0.0], [p(-300), 0.0], [0.0, 1.0]),
            // the same, and a product of the back substitution past the range
            (
                [p(345), p(345), 0.0, p(-345)],
                [0.0, p(345)],
                [-p(690), p(690)],
            ),
        ] {
            let x = least_squares(&matrix(2, 2, &a), &b, 0.0).unwrap();
            for (x, want) in x.iter().zip(want) {
                assert!((x - want).abs() <= 1e-15 * want.abs(), "{a:?}: {x:e}");
            }
        }
        // the small entry of the right-hand side is the whole solution
        let a = matrix(2, 1, &[1.5 * p(510), 0.0]);
        let x = least_squares(&a, &[p(-400), p(700)], 1e-12).unwrap();
        assert!((x[0] / (p(-910) / 1.5) - 1.0).abs() < 1e-15, "{x:?}");
        for (a, want) in [
            ([p(100), 0.0, p(-1000), p(-500)], [p(100), 0.0, p(-500)]),
            ([p(300), p(-300), p(-300), 0.0], [p(300), p(-300), p(-900)]),
        ] {
            let r = triangular_factor(&matrix(2, 2, &a)).unwrap();
            let r = r.as_slice();
            assert_eq!([r[0].abs(), r[3].abs()], [want[0], want[2]]);
            assert!(
                (r[1].abs() - want[1]).abs() <= 1e-300 && r[2] == 0.0,
                "{r:?}"
            );
        }
    }

    /// A small right-hand side square to the long part of the columns: its solution comes from
    /// factors, updates and quotients that a double gives as 0, each of them seen before it is
    /// used. The same at another power of two.
    #[test]
    fn a_small_projection_is_not_lost() {
        let p = |e: i64| scale_by_pow2(1.0, e);
        for scale in [-100, 0, 100] {
            let solve = |n: usize, a: &[f64], b: &[f64; 3], tolerance| {
                let at = |x: &[f64]| x.iter().map(|x| x * p(scale)).collect::<Vec<_>>();
                least_squares(&matrix(3, n, &at(a)), &at(b), tolerance).unwrap()
            };
            let near = |x: f64, want: f64| (x / want - 1.0).abs() <= 1e-15;
            // rows (g, h), (0, h), (0, s): the second value is s²/(h² + s²), the first -h/g of it
            for (e, g, tolerance) in [
                (268, 0, 1e-100),
                (269, 0, 1e-100),
                (269, 249, 1e-10),
                (260, 240, 1e-10),
            ] {
                let (h, s) = (p(e), p(-268));
                let x = solve(2, &[p(g), h, 0.0, h, 0.0, s], &[0.0, 0.0, s], tolerance);
                let y = -536 - 2 * e;
                assert!(near(x[0], -p(y + e - g)), "{e} {scale}: {x:?}");
                assert_eq!(x[1], p(y), "{e} {scale}");
            }
            // rows (1, h, 0), (0, h, s), (0, 0, h) with s = 1/h: (s³, -s⁴, s²)
            for e in [200, 268, 269, 280, 300] {
                let (h, s) = (p(e), p(-e));
                let a = [1.0, h, 0.0, 0.0, h, s, 0.0, 0.0, h];
                let x = solve(3, &a, &[0.0, 0.0, s], 1e-100);
                assert!(near(x[0], p(-3 * e)), "{e} {scale}: {x:?}");
                assert_eq!(x[1], -p(-4 * e), "{e} {scale}");
                assert!(near(x[2], p(-2 * e)), "{e} {scale}: {x:?}");
            }
        }
    }

    /// A system at another power of two has the same solution, and the same triangle at that
    /// power, bit for bit: in doubles, in [`Wide`], and where it goes from one to the other.
    #[test]
    fn a_power_of_two_changes_no_bit() {
        let a = [
            0.3, -1.7, 0.9, 2.1, 0.7, -0.4, -1.1, 0.2, 5.3, 0.6, -2.9, 1.3,
        ];
        let b = [1.9, -0.8, 0.1, 2.7];
        let at = |x: &[f64], e| -> Vec<f64> { x.iter().map(|x| scale_by_pow2(*x, e)).collect() };
        let x = least_squares(&matrix(4, 3, &a), &b, 1e-12).unwrap();
        let r = triangular_factor(&matrix(4, 3, &a)).unwrap();
        for e in (-1000..=1000).step_by(10).chain(340..=360) {
            let m = matrix(4, 3, &at(&a, e));
            assert_eq!(least_squares(&m, &at(&b, e), 1e-12).unwrap(), x, "2^{e}");
            let scaled = triangular_factor(&m).unwrap();
            assert_eq!(scaled.as_slice(), at(r.as_slice(), e), "2^{e}");
        }
    }

    /// The triangle of columns whose squares leave the range; one past it is refused.
    #[test]
    fn the_triangle_holds_at_any_size() {
        for size in [5e-324, 1e-200, 1e200, f64::MAX] {
            let r = triangular_factor(&matrix(1, 1, &[size])).unwrap();
            assert_eq!(r.as_slice(), [-size]);
        }
        let r = triangular_factor(&matrix(2, 1, &[3e200, 4e200])).unwrap();
        assert!((r.as_slice()[0] / -5e200 - 1.0).abs() < 1e-15);
        for a in [&[f64::MAX; 2][..], &[1.0, f64::MAX, 1.0, f64::MAX]] {
            assert_eq!(triangular_factor(&matrix(2, a.len() / 2, a)), None);
        }
    }

    #[test]
    fn the_shortest_solution_is_the_same_at_any_size() {
        // `x + 2 y + 2 z = 9` and `2 x + y - 2 z = 0`: the shortest is (1, 2, 2)
        let a = matrix(3, 2, &[1.0, 2.0, 2.0, 1.0, 2.0, -2.0]);
        let b = [9.0, 0.0];
        let want = [1.0, 2.0, 2.0];
        let found = shortest_solution(&a, &b).expect("factors");
        assert_eq!(Some(found.triangle), triangular_factor(&a));
        let x = found.solution.expect("a solution");
        for (x, want) in x.iter().zip(want) {
            assert!((x - want).abs() < 1e-14, "{x} {want}");
        }
        // the coefficients and the sums by powers of two, in doubles and past their products
        for (by, of) in [
            (300, 0),
            (-340, 0),
            (-600, 0),
            (700, 0),
            (0, 800),
            (-500, -900),
        ] {
            let (by, of) = (fmath::powi(2.0, by), fmath::powi(2.0, of));
            let scaled: Vec<f64> = a.as_slice().iter().map(|a| a * by).collect();
            let found = shortest_solution(&matrix(3, 2, &scaled), &b.map(|b| b * of));
            let scaled = found.expect("factors").solution.expect("a solution");
            for (got, x) in scaled.iter().zip(&x) {
                // (a value below the doubles' range may be lost to 0)
                let want = x * (of / by);
                assert!(
                    (got - want).abs() <= want.abs() * 1e-15,
                    "{by} {of}: {got} {want}"
                );
            }
        }
    }

    #[test]
    fn no_shortest_solution_without_full_rank() {
        let found = shortest_solution(&matrix(3, 2, &[1.0, 0.0, 2.0, 0.0, 3.0, 0.0]), &[1.0, 1.0]);
        assert_eq!(found.expect("factors").solution, None);
        assert_eq!(
            shortest_solution(&matrix(1, 2, &[1.0, 2.0]), &[1.0, 1.0]),
            None
        );
        assert_eq!(
            shortest_solution(&matrix(2, 1, &[1.0, 2.0]), &[1.0, 1.0]),
            None
        );
        assert_eq!(
            shortest_solution(&matrix(2, 1, &[1.0, 2.0]), &[f64::NAN]),
            None
        );
    }
}
