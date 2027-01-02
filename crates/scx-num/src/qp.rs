// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/blend/blend_setback/qp.rs` (pin
// 08ddd4cd09; the fork's `sm_SbDualQP` and `sm_SbDualQPRows`, smlib#104).
// Changes: one solve path, the pin's curved one (`native`): each round continues the dual
// method from the last round's state, and a row counts as violated only past its own rounding
// bound. The pin's planar path (each round solved afresh, the raw slack) reaches the same
// solution of a strictly convex programme by more work. The work counters come back with the
// outcome ([`Solve`]); a dimension that does not match, or a table read past its end, is a
// [`QpError`]. An infinite pivot of `G` is refused (the pin gives its unknown 0). A solution is
// given only where each row meets a limit with no `y` in it (`shown`), and an infeasibility is
// `proven` only where it excludes each `y` up to a size of 1000 (`SIZE`). Each step takes the
// worst of a shortlist of the held rows, as the pin does beside a curved face alone, by its slack
// over the row's length in the programme's metric (the pin: by the slack); a row joins by one
// reflection (the pin: a rotation an unknown); `J` is kept by columns; a sum runs in eight lanes; a
// solve may start from named rows. So the steps, and the last digits of a solution, are not the pin's.
//! Strictly convex quadratic programmes, `min 1/2 y' G y + g' y` subject to `C y >= b`, by the
//! dual active-set method of Goldfarb and Idnani: from the unconstrained minimum, the most
//! violated row joins each step and rows whose multipliers would turn negative leave. The method
//! ends at the one solution, or shows that there is none, whichever violated row joins; which one
//! decides the number of steps and the last digits.
//!
//! [`dual_qp`] solves over a source of many rows of which few bind ([`QpRows`]): on a working
//! set, the rows violated at its solution added (the most violated first, up to [`BLOCK`] at a
//! time) until none is. Its answer is the full programme's: a solution meets every row, and a
//! working set with no solution is one the full set has none of either. [`dual_qp_until`] is the
//! same solve within a [`Budget`], which a [`Stop`] ends, and [`dual_qp_from`] that solve started
//! from rows named by the caller.
//!
//! A solve charges one unit for its start, each step and each scan of the source (the
//! [`QpWork::steps`] and the scans), and one for each
//! [`PRODUCTS_A_UNIT`](crate::budget::PRODUCTS_A_UNIT) products of them all.
//! A charge comes before the work it pays for, so what a solve out of budget did past its charges is
//! less than a unit. A step counts the rows that leave in it by their products only: there are no
//! more of them than unknowns.
//!
//! | Rust | solidcore (`blend::blend_setback::qp`) |
//! |---|---|
//! | [`QpOutcome`] | `QpOutcome` |
//! | [`QpWork`] | `QpStats` |
//! | [`QpRows`], [`DenseRows`] | `QpRows`, `DenseRows` |
//! | [`dual_qp`] | `dual_qp_source` (and `dual_qp_source_inner`, `dual_qp_rows_with_stats`) |
//! | `start`, `run`, `violation`, `Held` (private) | `dual_start`, `dual_run`, `violation`, `scan_rows` |

use core::fmt;

use crate::budget::{Budget, Exhausted, Halted, Meter, Stop};
use crate::dense::{CholeskyError, cholesky_factor};
use crate::error::ErrorKind;
use crate::fmath;
use crate::matrix::Matrix;
use crate::vector3d::sqrt;

/// The most rows taken into the working set in one round (the pin's).
pub const BLOCK: usize = 2000;
/// The most rounds of adding violated rows (the pin's).
const ROUNDS: usize = 200;
/// A step in `y` or a pivot at most this is none (the pin's).
const NONE: f64 = 1.0e-14;
/// The relative slack of an infeasibility shown from the rows themselves (the pin's).
const PROOF: f64 = 1.0e-9;
/// An infeasibility shown from the rows excludes each `y` whose `|y_k|` add up to 1000: the excess
/// is more than this times what is left of the combination. The rest of 1024 pays for rounding.
const SIZE: f64 = 1024.0;
/// The most a row misses by after [`QpOutcome::Solved`], past `tol`, as a part of its own largest
/// numbers. No `y` is in it, so a far `y` cannot hide that rows contradict. The price is a far
/// answer whose error moves a row by more than this, and is refused: at 1e10 the last bit of a
/// number is 2e-6.
const LIMIT: f64 = 1.0e-6;

/// What a programme came to.
#[derive(Debug, Clone, PartialEq)]
pub enum QpOutcome {
    /// Every row holds at `y`, but for the tolerance and for a part of the row: the exact
    /// `C_i y - b_i` is at least `-(tol + 1e-6 (c_i + |b_i|))`, `c_i` the largest `|C_ik|`, but for
    /// underflow and the rounding of that limit (`y >= 1e16 + 8` passes at `y = 1e16`). The limit
    /// does not depend on `y`: rows that contradict by more have no `Solved`. Each number of `y`
    /// is finite.
    Solved(Vec<f64>),
    /// No `y` meets the rows, or no progress within the step limit, or a number of the
    /// programme, of `y` or of a row's slack that is not finite, or a far `y` whose error moves a
    /// row past the limit of [`QpOutcome::Solved`]; `proven`: shown infeasible
    /// from the rows themselves (a row a nonnegative combination of rows already held exceeds).
    Infeasible {
        /// Shown from the rows themselves: no `y` whose `|y_k|` add up to 1000 or less meets them
        /// exactly. The check allows for its own rounding, so rows whose terms cancel can be
        /// infeasible and not `proven`. It does not exclude a larger `y` (`1e-15 y >= 1` is
        /// `proven`, and `y = 1e15` meets it), or one that meets them only within the tolerance.
        proven: bool,
    },
    /// `G` is not positive definite. One with an infinite pivot counts as that.
    NotDefinite,
}

/// The deterministic work a solve did.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct QpWork {
    /// Rows built, by the scans, by the working set and by the last look at a far `y`
    /// ([`QpRows::rows_built`]).
    pub rows_built: usize,
    /// The most rows the working set held.
    pub peak_rows_held: usize,
    /// Dual active-set steps, each feasibility scan one.
    pub steps: usize,
}

/// A programme's outcome and the work it took.
#[derive(Debug, Clone, PartialEq)]
pub struct Solve {
    /// What the programme came to.
    pub outcome: QpOutcome,
    /// The work it took.
    pub work: QpWork,
    /// The slots of the rows that held it at the end: those a solution lies on, or those that show
    /// there is none. A like programme solved from them takes fewer steps ([`dual_qp_from`]).
    pub held_by: Vec<usize>,
}

/// A programme that could not be run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QpError {
    /// `G` is not square, `g` not as long as its side, or a row not as long as `g`.
    Dimensions,
    /// A table read past its end: the solver's own fault.
    Defect,
    /// The caller's [`Stop`] was set ([`dual_qp_until`]): it says nothing of the programme.
    Stopped,
    /// The caller's [`Budget`] ran out ([`dual_qp_until`]): it says nothing of the programme.
    Exhausted(Exhausted),
}

impl QpError {
    /// What the caller can do about it.
    #[must_use]
    pub const fn kind(self) -> ErrorKind {
        match self {
            Self::Dimensions => ErrorKind::Refused,
            Self::Defect => ErrorKind::Defect,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Exhausted(x) => x.kind(),
        }
    }
}

impl fmt::Display for QpError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Dimensions => "a quadratic programme's dimensions do not match",
            Self::Defect => "a quadratic programme read past a table's end",
            Self::Stopped => "the caller stopped a quadratic programme",
            Self::Exhausted(x) => return write!(f, "{x} in a quadratic programme"),
        })
    }
}

impl std::error::Error for QpError {}

type Result<T> = core::result::Result<T, QpError>;

/// `a * b` as a count of products: at the end of the count where it is past it.
const fn products(a: usize, b: usize) -> u64 {
    (a as u64).saturating_mul(b as u64)
}

impl From<Halted> for QpError {
    fn from(e: Halted) -> Self {
        match e {
            Halted::Exhausted(x) => Self::Exhausted(x),
            Halted::Stopped => Self::Stopped,
        }
    }
}

/// The element `i` of a table.
fn at(m: &[f64], i: usize) -> Result<f64> {
    m.get(i).copied().ok_or(QpError::Defect)
}

/// The element `i` of a table, to write.
fn at_mut(m: &mut [f64], i: usize) -> Result<&mut f64> {
    m.get_mut(i).ok_or(QpError::Defect)
}

/// Row `i` of the row-major `C` with `n` columns.
fn row_of(cm: &[f64], i: usize, n: usize) -> Result<&[f64]> {
    let start = i.checked_mul(n).ok_or(QpError::Defect)?;
    let end = start.checked_add(n).ok_or(QpError::Defect)?;
    cm.get(start..end).ok_or(QpError::Defect)
}

/// Row `C_i`'s slack `C_i y - b_i` past its own rounding bound: the slack plus
/// `(n + 1) eps (sum_k |C_ik y_k| + |b_i|)`, the bound of its dot product's rounding. Negative
/// only where the row is violated by more than its rounding can account for. Not finite where a
/// term or a sum of them is past the doubles, which says nothing of the row.
fn violation(row: &[f64], b: f64, y: &[f64]) -> f64 {
    let mut s = -b;
    let mut size = b.abs();
    for (&c, &yk) in row.iter().zip(y) {
        let t = c * yk;
        s += t;
        size += t.abs();
    }
    s + (y.len() + 1) as f64 * f64::EPSILON * size
}

/// The sums a [`dot`] runs side by side.
const LANES: usize = 8;

/// The sum of the products of `a` and `b`, in 8 sums side by side. Its rounding is within
/// [`violation`]'s bound, `(n + 1) EPSILON` times the sum of the products' sizes, which holds in any order.
/// The end of the longer one, past the other's, is left out.
#[must_use]
pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len().min(b.len());
    let (a, b) = (a.split_at(n).0, b.split_at(n).0);
    let (a8, a_rest) = a.as_chunks::<LANES>();
    let (b8, b_rest) = b.as_chunks::<LANES>();
    let mut sums = [0.0; LANES];
    for (x, y) in a8.iter().zip(b8) {
        for ((s, x), y) in sums.iter_mut().zip(x).zip(y) {
            *s += x * y;
        }
    }
    let rest: f64 = a_rest.iter().zip(b_rest).map(|(x, y)| x * y).sum();
    sums.iter().sum::<f64>() + rest
}

/// `a += t b`.
pub fn add(a: &mut [f64], t: f64, b: &[f64]) {
    for (x, y) in a.iter_mut().zip(b) {
        *x += t * y;
    }
}

/// The rows of a programme, addressed by stable slots, some of which hold no row. A slot's
/// coefficients and right-hand side do not change during a solve: a row is built for a scan, again
/// when it joins the working set, and again for the last look at a far `y`.
pub trait QpRows {
    /// The number of slots, those with no row included.
    fn slot_count(&self) -> usize;

    /// Rows built so far, for the work count; a source that does not count leaves it 0.
    fn rows_built(&self) -> usize {
        0
    }

    /// Slot `slot`'s coefficients, written into `scratch`, and its right-hand side; `None` for
    /// a slot with no row (`scratch` then unspecified). A row has as many coefficients as the
    /// programme has unknowns.
    fn row(&self, slot: usize, scratch: &mut Vec<f64>) -> Option<f64>;

    /// [`row`](QpRows::row), where building one makes more than a few products an unknown: `pay`
    /// takes the count of those about to be made, and its error ends it. The solver pays for the
    /// rest. Here none.
    ///
    /// # Errors
    /// Those of `pay`; [`QpError::Defect`] for a source's own table read past its end.
    fn row_paid(
        &self,
        slot: usize,
        scratch: &mut Vec<f64>,
        pay: &mut dyn FnMut(u64) -> Result<()>,
    ) -> Result<Option<f64>> {
        let _ = pay;
        Ok(self.row(slot, scratch))
    }

    /// Rows not `taken` violated at `y` by more than `tol` past their rounding bound, each as how
    /// far it is from met and its slot; none only where every row is met. How far is the slack, or
    /// another negative number of the source's own measure: the least joins first. A source of many
    /// rows much alike may give the worst of each kind alone, as the others are seen once it is
    /// held. It may skip building a row only where a bound proves it met. A row whose slack is not
    /// finite is not shown met, so it is among them.
    ///
    /// # Errors
    /// [`QpError::Dimensions`] for a row not as long as `y`.
    fn violated(&self, y: &[f64], tol: f64, taken: &[bool]) -> Result<Vec<(f64, usize)>> {
        let mut out = Vec::new();
        let mut row = Vec::new();
        for slot in 0..self.slot_count() {
            if taken.get(slot).copied().ok_or(QpError::Defect)? {
                continue;
            }
            let Some(b) = self.row(slot, &mut row) else {
                continue;
            };
            if row.len() != y.len() {
                return Err(QpError::Dimensions);
            }
            let slack = violation(&row, b, y);
            // the rounding bound of a row whose terms overflow is infinite, and shows nothing
            if slack < -tol || !slack.is_finite() {
                out.push((slack, slot));
            }
        }
        Ok(out)
    }

    /// [`violated`](QpRows::violated), its work paid for: `pay` takes the count of products about to
    /// be made, and its error ends the scan. Here one a slot and unknown, all before the scan; a
    /// source whose scan makes more, or skips most, says so as it goes.
    ///
    /// # Errors
    /// As for [`violated`](QpRows::violated), and those of `pay`.
    fn violated_paid(
        &self,
        y: &[f64],
        tol: f64,
        taken: &[bool],
        pay: &mut dyn FnMut(u64) -> Result<()>,
    ) -> Result<Vec<(f64, usize)>> {
        pay(products(self.slot_count(), y.len()))?;
        self.violated(y, tol, taken)
    }
}

/// The rows `C y >= b` of a dense `C`.
#[derive(Debug, Clone, Copy)]
pub struct DenseRows<'a> {
    c: &'a Matrix,
    b: &'a [f64],
}

impl<'a> DenseRows<'a> {
    /// The rows of `c` against `b`; `None` where `b` is not as long as `c` has rows.
    #[must_use]
    pub fn new(c: &'a Matrix, b: &'a [f64]) -> Option<Self> {
        (c.num_rows() == b.len()).then_some(Self { c, b })
    }
}

impl QpRows for DenseRows<'_> {
    fn slot_count(&self) -> usize {
        self.b.len()
    }

    fn row(&self, slot: usize, scratch: &mut Vec<f64>) -> Option<f64> {
        let row = self.c.row(slot)?;
        scratch.clear();
        scratch.extend_from_slice(row);
        self.b.get(slot).copied()
    }

    /// Rows not as long as `y` are refused before one is copied: they are all as wide as `C`, which
    /// the count of products, one a slot and unknown, doesn't know.
    fn violated_paid(
        &self,
        y: &[f64],
        tol: f64,
        taken: &[bool],
        pay: &mut dyn FnMut(u64) -> Result<()>,
    ) -> Result<Vec<(f64, usize)>> {
        if !self.b.is_empty() && self.c.num_columns() != y.len() {
            return Err(QpError::Dimensions);
        }
        pay(products(self.slot_count(), y.len()))?;
        self.violated(y, tol, taken)
    }
}

/// How many of the most violated rows a scan of all of them leaves for the next steps to pick from
/// (the pin's 1024, beside a curved face alone).
///
/// A fill beside a curved wall holds thousands of rows, and a step moves `y` by one of them: a scan
/// of them all before every step was nearly all of the time. Any violated row is a right one to
/// take (the method ends at the programme's one solution, or shows there is none, whichever it
/// takes), and a round ends only after a scan of all rows finds none violated. The order in which
/// the rows join changes the last digits of a solution.
const SHORTLIST: usize = 256;
/// The share of the last full scan's worst that the shortlist's worst must pass to be taken, else
/// all rows are scanned again: a step for a row hardly violated is nearly wasted (the pin's).
const FAR_LESS: f64 = 0.1;

/// The rows of the working set, in the order they joined.
///
/// How far a row is from met is its slack times `weight`, about the way `y` has to go in the
/// programme's own length `sqrt(y' G y)`: the slack alone says more of how the row is written.
struct Held {
    n: usize,
    /// The rows, row-major, and their right-hand sides.
    c: Vec<f64>,
    b: Vec<f64>,
    /// `1 / sqrt(sum_k c_k^2 (G^-1)_kk)`.
    weight: Vec<f64>,
    /// The shortlist, and the last full scan's worst.
    near: Vec<usize>,
    last: f64,
    /// The largest `|c|` and `|b|`.
    size: [f64; 2],
}

/// What a scan of the held rows found.
enum Pick {
    /// The row furthest from met.
    Worst(usize),
    /// No row is violated.
    Met,
    /// A number is not finite, which says nothing of a row.
    Unknown,
}

impl Held {
    const fn new(n: usize) -> Self {
        Self {
            n,
            c: Vec::new(),
            b: Vec::new(),
            weight: Vec::new(),
            near: Vec::new(),
            last: 0.0,
            size: [0.0; 2],
        }
    }

    fn row(&self, i: usize) -> Result<&[f64]> {
        row_of(&self.c, i, self.n)
    }

    /// Takes `row . y >= b` in, its [`State::length`] `length`.
    fn push(&mut self, row: &[f64], b: f64, length: f64) {
        self.c.extend_from_slice(row);
        self.b.push(b);
        self.near.clear();
        // a row without a coefficient is met everywhere or nowhere; any weight is a right one, so a
        // length past the numbers is none
        let weighed = length > 0.0 && length.is_finite();
        self.weight.push(if weighed { 1.0 / length } else { 1.0 });
        let [c, r] = &mut self.size;
        *c = c.max(largest(row));
        *r = r.max(b.abs());
    }

    /// How far row `i` is from met where it is violated by more than `tol` past its rounding,
    /// negative, else 0; `None` where its slack is not finite. A slack below `sure` is past any
    /// held row's rounding; without a `sure` each row's own is asked for, which may be too large
    /// for a number as well.
    fn read(&self, i: usize, y: &[f64], tol: f64, sure: Option<f64>) -> Result<Option<f64>> {
        let row = self.row(i)?;
        let b = at(&self.b, i)?;
        let slack = match sure {
            Some(_) => dot(row, y) - b,
            None => violation(row, b, y),
        };
        if !slack.is_finite() {
            return Ok(None);
        }
        let past =
            slack < -tol && (sure.is_none_or(|sure| slack < sure) || violation(row, b, y) < -tol);
        // (a product too small for a number is a violated row's still)
        Ok(Some(if past {
            (slack * at(&self.weight, i)?).min(-f64::MIN_POSITIVE)
        } else {
            0.0
        }))
    }

    /// The row furthest from met at `y`, of those violated by more than `tol` past their rounding.
    fn worst(&mut self, y: &[f64], tol: f64, meter: &mut Meter<'_>) -> Result<Pick> {
        meter.step(products(self.near.len() + 1, self.n))?;
        // where no sum of sizes overflows, a finite slack has a finite bound
        let reach = self.size[0] * y.iter().map(|v| v.abs()).sum::<f64>() + self.size[1];
        let sure = -tol - 2.0 * (y.len() + 1) as f64 * f64::EPSILON * reach;
        let sure = sure.is_finite().then_some(sure);
        let mut worst = (0.0, usize::MAX);
        for &i in &self.near {
            let Some(s) = self.read(i, y, tol, sure)? else {
                return Ok(Pick::Unknown);
            };
            if s < worst.0 {
                worst = (s, i);
            }
        }
        if worst.0 < FAR_LESS * self.last {
            return Ok(Pick::Worst(worst.1));
        }
        meter.charge(products(self.b.len(), self.n))?;
        // the order of slack, then of joining, is total on distinct rows
        let mut violated = Vec::new();
        for i in 0..self.b.len() {
            let Some(s) = self.read(i, y, tol, sure)? else {
                return Ok(Pick::Unknown);
            };
            if s < 0.0 {
                violated.push((s, i));
            }
        }
        let order = |a: &(f64, usize), b: &(f64, usize)| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1));
        let Some(&worst) = violated.iter().min_by(|a, b| order(a, b)) else {
            return Ok(Pick::Met);
        };
        if SHORTLIST < violated.len() {
            violated.select_nth_unstable_by(SHORTLIST, order);
            violated.truncate(SHORTLIST);
        }
        self.near = violated.iter().map(|v| v.1).collect();
        self.last = worst.0;
        Ok(Pick::Worst(worst.1))
    }
}

/// The dual method's state: `J` (`J' G J = I`, turned as rows join), the solution, the active
/// rows and their multipliers, and the triangle `R`; kept between rounds, it continues the
/// method on the rows added.
struct State {
    n: usize,
    /// `J'`, row-major: its rows are `J`'s columns, which the method reads and turns.
    jt: Vec<f64>,
    /// The diagonal of `G^-1`.
    inverse: Vec<f64>,
    y: Vec<f64>,
    active: Vec<usize>,
    u: Vec<f64>,
    rm: Vec<f64>,
}

/// The start: `G = L L'`, `J = L^-T` and the unconstrained minimum `y = -J J' g`; `None` where
/// `G` is not positive definite.
fn start(gm: &[f64], g: &[f64], n: usize, meter: &mut Meter<'_>) -> Result<Option<State>> {
    let square = n.saturating_mul(n);
    let mut l = gm.to_vec();
    match cholesky_factor(&mut l, n) {
        Ok(()) => {}
        Err(CholeskyError::NotDefinite { .. }) => return Ok(None),
        // [`dual_qp`] has refused a `G` of another size
        Err(CholeskyError::Shape { .. }) => return Err(QpError::Defect),
    }
    // J' = L^-1, a row at a time
    let mut jt = vec![0.0; square];
    for i in 0..n {
        meter.charge(products(i + 1, i + 2) / 2)?;
        let (above, rest) = jt.split_at_mut(i * n);
        let row = rest.get_mut(..=i).ok_or(QpError::Defect)?;
        for (k, done) in above.chunks_exact(n.max(1)).enumerate() {
            let done = done.get(..=k).ok_or(QpError::Defect)?;
            add(row, -at(&l, i * n + k)?, done);
        }
        *at_mut(row, i)? = 1.0;
        let pivot = at(&l, i * n + i)?;
        for x in row {
            *x /= pivot;
        }
    }
    meter.charge(products(square, 3))?;
    let mut y = vec![0.0; n];
    for column in jt.chunks_exact(n.max(1)) {
        add(&mut y, -dot(column, g), column);
    }
    let mut inverse = vec![0.0; n];
    for column in jt.chunks_exact(n.max(1)) {
        for (sum, x) in inverse.iter_mut().zip(column) {
            *sum += x * x;
        }
    }
    Ok(Some(State {
        n,
        inverse,
        jt,
        y,
        active: Vec::new(),
        u: Vec::new(),
        rm: vec![0.0; square],
    }))
}

/// The power of two that takes `x` to a size in `[1, 2)`; `x` not below the normal numbers, nor as
/// large as `2^1023`.
const fn to_unit(x: f64) -> f64 {
    let exponent = (x.to_bits() >> 52) & 0x7ff;
    f64::from_bits(0x7fe_u64.saturating_sub(exponent) << 52)
}

/// The rotation taking `(a, b)` to `(hypot, 0)`, its cosine and sine.
fn givens(a: &mut f64, b: &mut f64) -> (f64, f64) {
    let h = fmath::hypot(*a, *b);
    if h == 0.0 {
        return (1.0, 0.0);
    }
    let (cs, sn) = (*a / h, *b / h);
    *a = h;
    *b = 0.0;
    (cs, sn)
}

/// The rotation of two rows: `(a, b)` to `(cs a + sn b, cs b - sn a)`.
fn turn(a: &mut [f64], b: &mut [f64], (cs, sn): (f64, f64)) {
    for (x, y) in a.iter_mut().zip(b) {
        (*x, *y) = (cs * *x + sn * *y, -sn * *x + cs * *y);
    }
}

/// Rows `i` and `i + 1` of the row-major `m` with `n` columns, to write.
fn pair(m: &mut [f64], i: usize, n: usize) -> Result<(&mut [f64], &mut [f64])> {
    let rows = m.get_mut(i * n..(i + 2) * n).ok_or(QpError::Defect)?;
    Ok(rows.split_at_mut(n))
}

/// The largest size of a number of `v`; 0 for none.
fn largest(v: &[f64]) -> f64 {
    let mut out = 0.0_f64;
    for &x in v {
        out = out.max(x.abs());
    }
    out
}

impl State {
    /// About `sqrt(c' G^-1 c)`, by the diagonal of `G^-1` alone.
    fn length(&self, row: &[f64]) -> f64 {
        let squares = row.iter().zip(&self.inverse).map(|(c, d)| c * c * d);
        sqrt(squares.sum())
    }

    /// The method's steps over the held rows, a row taken as violated only past its own rounding
    /// bound ([`violation`]). `meter` is asked before each scan of them, each direction and each
    /// turn of `J`.
    #[allow(clippy::many_single_char_names)]
    fn run(
        &mut self,
        held: &mut Held,
        tol: f64,
        steps: &mut usize,
        meter: &mut Meter<'_>,
    ) -> Result<QpOutcome> {
        let n = self.n;
        let Self {
            jt,
            y,
            active,
            u,
            rm,
            ..
        } = self;
        let mut d = vec![0.0; n];
        let mut z = vec![0.0; n];
        let mut r = vec![0.0; n];
        let max_steps = 50 * (held.b.len() + n) + 1000;
        for _ in 0..max_steps {
            *steps = steps.saturating_add(1);
            let p = match held.worst(y, tol, meter)? {
                Pick::Worst(p) => p,
                Pick::Met => return Ok(QpOutcome::Solved(y.clone())),
                Pick::Unknown => return Ok(QpOutcome::Infeasible { proven: false }),
            };
            // `J' c`, and the step in y, z = J2 d2: `J` once, and its columns past `q` again
            meter.charge(products(n, 2 * n - active.len()))?;
            let cp = held.row(p)?;
            for (dc, column) in d.iter_mut().zip(jt.chunks_exact(n.max(1))) {
                *dc = dot(column, cp);
            }
            z.fill(0.0);
            for (&dc, column) in d.iter().zip(jt.chunks_exact(n.max(1))).skip(active.len()) {
                add(&mut z, dc, column);
            }
            let mut up = 0.0;
            loop {
                let (cm, b) = (&held.c, &held.b);
                let q = active.len();
                let dz = z.iter().fold(0.0_f64, |m, zk| m.max(zk.abs()));
                // the step in the multipliers, r = R^-1 d1; no count of a step is past a `usize`:
                // each is at most six times the length of `J`, a table of eight bytes an element
                meter.charge((q * q / 2 + 4 * n) as u64)?;
                for i in (0..q).rev() {
                    let row = row_of(rm, i, n)?;
                    let done = (row.get(i + 1..q), r.get(i + 1..q));
                    let (Some(row_rest), Some(r_rest)) = done else {
                        return Err(QpError::Defect);
                    };
                    let s = at(&d, i)? - dot(row_rest, r_rest);
                    *at_mut(&mut r, i)? = s / at(row, i)?;
                }
                let mut t1 = f64::INFINITY;
                let mut drop = q;
                for k in 0..q {
                    let (rk, uk) = (at(&r, k)?, at(u, k)?);
                    if rk > 0.0 && uk / rk < t1 {
                        t1 = uk / rk;
                        drop = k;
                    }
                }
                let zn = dot(&z, cp);
                // the square of the length of d[q ..]: past the numbers, it gives no step
                if !zn.is_finite() {
                    return Ok(QpOutcome::Infeasible { proven: false });
                }
                let t2 = if dz > NONE && zn > 0.0 {
                    (at(b, p)? - dot(cp, y)) / zn
                } else {
                    f64::INFINITY
                };
                let t = t1.min(t2);
                if t == f64::INFINITY {
                    // no step: n_p = N_A r (z = 0) with every r_k <= 0. For any feasible y,
                    // n_p . y = sum r_k n_k . y <= sum r_k b_k: proven infeasible where b_p
                    // exceeds that, checked on the rows themselves, not on the factors
                    if dz > NONE {
                        return Ok(QpOutcome::Infeasible { proven: false });
                    }
                    meter.charge(products(n + 2, q))?;
                    // (a positive r_k comes here where u_k / r_k overflows: it proves nothing)
                    let mut sound = true;
                    let (mut resid, mut scale, mut bound) = (0.0_f64, 1.0_f64, 0.0);
                    // the largest sum of sizes of the terms of an `s`, and that of `bound`
                    let (mut size, mut reach) = (0.0_f64, 0.0);
                    for k in 0..n {
                        let mut s = at(cm, p * n + k)?;
                        let mut terms = s.abs();
                        for (a, &act) in active.iter().enumerate() {
                            let term = at(&r, a)? * at(cm, act * n + k)?;
                            s -= term;
                            terms += term.abs();
                        }
                        sound &= s.is_finite();
                        resid = resid.max(s.abs());
                        size = size.max(terms);
                    }
                    for (a, &act) in active.iter().enumerate() {
                        let term = at(&r, a)? * at(b, act)?;
                        bound += term;
                        reach += term.abs();
                        scale = scale.max(at(&r, a)?.abs());
                        sound &= at(&r, a)? <= 0.0;
                    }
                    let bp = at(b, p)?;
                    let excess = bp - bound;
                    sound &= excess.is_finite();
                    // where the terms cancel, their rounding can be more than the relative slack
                    let unit = (q + 1) as f64 * f64::EPSILON;
                    let rounding = unit * (size + reach + bp.abs());
                    let most = (PROOF * (scale + bp.abs())).max(SIZE * (resid + unit * size));
                    let proven = sound && resid <= PROOF * scale && excess > most + rounding;
                    active.push(p);
                    return Ok(QpOutcome::Infeasible { proven });
                }
                if t2 != f64::INFINITY {
                    add(y, t, &z);
                }
                for (uk, &rk) in u.iter_mut().zip(&r) {
                    *uk -= t * rk;
                }
                up += t;
                // a multiplier that is no number, this row's or a held one's, could keep its row
                // held past the least point
                if !up.is_finite() || !u.iter().all(|uk| uk.is_finite()) {
                    return Ok(QpOutcome::Infeasible { proven: false });
                }
                if t2 != f64::INFINITY && t == t2 {
                    // p joins: a reflection takes d[q ..] to its length at q, J's columns alike
                    meter.charge(products(n, n - q + 3))?;
                    let free = d.get_mut(q..).ok_or(QpError::Defect)?;
                    let head = at(free, 0)?;
                    let end = -sqrt(dot(free, free)).copysign(head);
                    if end.abs() <= NONE || !end.is_finite() {
                        return Ok(QpOutcome::Infeasible { proven: false });
                    }
                    // scaled by a power of two, which changes no bit: `unit` is in [1, 2) and
                    // `head` in [1, 4), so `by` is in (1/8, 1] and no product here overflows
                    // that `J`'s own numbers leave room for; unscaled, `by` can be 0
                    let scale = to_unit(end);
                    *at_mut(free, 0)? = head - end;
                    for v in free.iter_mut() {
                        *v *= scale;
                    }
                    let unit = end * scale;
                    let by = -1.0 / (unit * at(free, 0)?);
                    for (zk, x) in z.iter_mut().zip(row_of(jt, q, n)?) {
                        *zk = *zk * scale - unit * x;
                    }
                    for (&v, column) in free.iter().zip(jt.chunks_exact_mut(n.max(1)).skip(q)) {
                        add(column, -by * v, &z);
                    }
                    *at_mut(&mut d, q)? = end;
                    for i in 0..=q {
                        *at_mut(rm, i * n + q)? = at(&d, i)?;
                    }
                    active.push(p);
                    u.push(up);
                    break;
                }
                // drop leaves: its column out of R, R made triangular again by rotations of
                // its rows (J's columns alike)
                if drop >= active.len() {
                    return Err(QpError::Defect);
                }
                // two columns of `J` and two rows of the triangle for each row after it
                meter.charge((4 * n * (q - drop) + q * q) as u64)?;
                active.remove(drop);
                u.remove(drop);
                for row in rm.chunks_exact_mut(n.max(1)).take(q) {
                    let row = row.get_mut(drop..q).ok_or(QpError::Defect)?;
                    row.rotate_left(1);
                    if let Some(last) = row.last_mut() {
                        *last = 0.0;
                    }
                }
                for j in drop..q.saturating_sub(1) {
                    let (upper, lower) = pair(rm, j, n)?;
                    let (mut a, mut bb) = (at(upper, j)?, at(lower, j)?);
                    let by = givens(&mut a, &mut bb);
                    *at_mut(upper, j)? = a;
                    *at_mut(lower, j)? = 0.0;
                    let rest = (upper.get_mut(j + 1..q), lower.get_mut(j + 1..q));
                    let (Some(upper), Some(lower)) = rest else {
                        return Err(QpError::Defect);
                    };
                    turn(upper, lower, by);
                    let (left, right) = pair(jt, j, n)?;
                    turn(left, right, by);
                    let (dj, dj1) = (at(&d, j)?, at(&d, j + 1)?);
                    *at_mut(&mut d, j)? = by.0 * dj + by.1 * dj1;
                    *at_mut(&mut d, j + 1)? = by.0 * dj1 - by.1 * dj;
                }
                // one column more is free
                let free = q.checked_sub(1).ok_or(QpError::Defect)?;
                add(&mut z, at(&d, free)?, row_of(jt, free, n)?);
            }
        }
        Ok(QpOutcome::Infeasible { proven: false })
    }
}

/// The programme `min 1/2 y' G y + g' y` subject to the rows of `rows` within `tol` (module
/// docs), and the work it took.
///
/// # Errors
/// [`QpError::Dimensions`] where `G` is not square, `g` not as long as its side, or a row not
/// as long as `g`; [`QpError::Defect`] for the solver's own fault.
pub fn dual_qp(gm: &Matrix, g: &[f64], rows: &impl QpRows, tol: f64) -> Result<Solve> {
    dual_qp_until(gm, g, rows, tol, &mut Budget::unlimited(), &Stop::new())
}

/// [`dual_qp`] within `budget`, charged in proportion to the work (module docs). `stop` is asked with
/// each charge, so before the setup, each scan of `rows`, each step of the dual method and each row
/// of the last look at a far `y`, and again after each scan and before any outcome but
/// [`QpOutcome::Solved`]: the same bits where the budget holds and the stop is clear.
///
/// # Errors
/// As for [`dual_qp`], [`QpError::Exhausted`] where `budget` runs out, and [`QpError::Stopped`]
/// where `stop` is found set.
pub fn dual_qp_until(
    gm: &Matrix,
    g: &[f64],
    rows: &impl QpRows,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solve> {
    dual_qp_from(gm, g, rows, tol, &[], budget, stop)
}

/// [`dual_qp_until`] with the rows of the slots `first` taken before any scan, such as those that
/// held a like programme ([`Solve::held_by`]). They change the steps, and through them the last
/// digits of a solution, not what is solved: the other rows are scanned as ever. A slot with no row,
/// or named before, is passed over.
///
/// # Errors
/// As for [`dual_qp_until`].
pub fn dual_qp_from(
    gm: &Matrix,
    g: &[f64],
    rows: &impl QpRows,
    tol: f64,
    first: &[usize],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solve> {
    let n = g.len();
    if gm.num_rows() != n || gm.num_columns() != n {
        return Err(QpError::Dimensions);
    }
    let before = rows.rows_built();
    let mut work = QpWork::default();
    let mut meter = Meter::new(budget, stop);
    let (outcome, held_by) = solve(gm.as_slice(), g, rows, tol, first, &mut work, &mut meter)?;
    // the one way out for a programme without a solution, whatever ended it: a stop set by now is
    // told, and not taken for what the programme came to
    if !matches!(outcome, QpOutcome::Solved(_)) {
        meter.poll()?;
    }
    work.rows_built = rows.rows_built().saturating_sub(before);
    Ok(Solve {
        outcome,
        work,
        held_by,
    })
}

/// Whether a row is met at `y` but for `tol` and [`LIMIT`], with all of its rounding against it.
///
/// Without underflow, the sum `C_i y - b_i` is exactly `s` and the errors `e` and `f` of all its
/// terms. `low` adds these, and its roundings come to at most `y.len()` halves of an `EPSILON` of
/// `size`: `2 (y.len() + 1)` is more than four times that, and the rest pays for the rounding of
/// `size` and of this test. One `EPSILON` of `sum` is for the roundings of `sum` and of `least`,
/// half each. So a far `y` is refused for a miss, not for the size of the terms that cancel.
fn kept(row: &[f64], b: f64, y: &[f64], tol: f64) -> bool {
    let (mut s, mut low, mut size) = (-b, 0.0, 0.0);
    for (&c, &yk) in row.iter().zip(y) {
        let (t, e) = crate::eft::two_prod(c, yk);
        let (next, f) = crate::eft::two_sum(s, t);
        s = next;
        low += e + f;
        size += e.abs() + f.abs();
    }
    let sum = s + low;
    let least = sum - f64::EPSILON * (sum.abs() + 2.0 * (y.len() + 1) as f64 * size);
    let limit = tol + LIMIT * (largest(row) + b.abs());
    least.is_finite() && -limit <= least
}

/// Whether the rounding of each row at `y` is at most a part [`LIMIT`] of the row's own largest
/// numbers, from the size of `y` alone: no term is more than `max_k |C_ik|` times its `|y_k|`. The
/// rounding counts twice, in the test of [`QpRows::violated`] and in its slack. The other factor
/// of 2 pays for the rounding of this test.
fn near(y: &[f64]) -> bool {
    let mut size = 1.0;
    for &yk in y {
        size += yk.abs();
    }
    4.0 * ((y.len() + 1) as f64 * f64::EPSILON) * size <= LIMIT
}

/// The products that [`shown`] pays for each unknown of a slot: the row built, and [`kept`], whose
/// exact sums took the time of some 6 to 12 products an unknown where they were timed.
const SHOWN: usize = 12;

/// Whether each row of `rows` is met at `y` but for `tol` and [`LIMIT`], where
/// [`QpRows::violated`] names none. At a `y` that is not [`near`], each row is built for it, those
/// that `violated` skips too. Each slot is paid for before it is asked for its row, at [`SHOWN`]
/// products an unknown, with a row or without.
fn shown(rows: &impl QpRows, y: &[f64], tol: f64, meter: &mut Meter<'_>) -> Result<bool> {
    if near(y) {
        return Ok(true);
    }
    let mut row = Vec::new();
    for slot in 0..rows.slot_count() {
        meter.charge(products(SHOWN, y.len()))?;
        let Some(b) = rows.row_paid(slot, &mut row, &mut |p| Ok(meter.charge(p)?))? else {
            continue;
        };
        if !kept(&row, b, y, tol) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// [`dual_qp`]'s rounds, and the slots of the rows that held the last.
fn solve(
    gm: &[f64],
    g: &[f64],
    rows: &impl QpRows,
    tol: f64,
    first: &[usize],
    work: &mut QpWork,
    meter: &mut Meter<'_>,
) -> Result<(QpOutcome, Vec<usize>)> {
    let n = g.len();
    // `L`; the rest of the start pays as it goes
    meter.step(products(n, n).saturating_mul(n as u64) / 6)?;
    let slots = rows.slot_count();
    meter.charge(slots as u64)?;
    let mut taken = vec![false; slots];
    let Some(mut state) = start(gm, g, n, meter)? else {
        return Ok((QpOutcome::NotDefinite, Vec::new()));
    };
    // the unconstrained minimum: one feasibility scan with no rows
    work.steps = work.steps.saturating_add(1);
    let mut y = state.y.clone();
    let mut held = Held::new(n);
    // the slots of the held rows
    let mut held_slots: Vec<usize> = Vec::new();
    let by = |state: &State, held_slots: &[usize]| -> Vec<usize> {
        let of = state.active.iter();
        of.filter_map(|&a| held_slots.get(a).copied()).collect()
    };
    let mut row = Vec::new();
    meter.charge(first.len() as u64)?;
    let mut next = first.to_vec();
    for _ in 0..ROUNDS {
        if next.is_empty() {
            meter.step(0)?;
            let mut violated =
                rows.violated_paid(&y, tol, &taken, &mut |p| Ok(meter.charge(p)?))?;
            meter.poll()?;
            if violated.is_empty() {
                // an infinite `y` can meet a row, a NaN `tol` compares with no slack, and the
                // rounding of a far `y` can hide a miss of any size
                let finite = y.iter().all(|v| v.is_finite()) && !tol.is_nan();
                let outcome = if finite && shown(rows, &y, tol, meter)? {
                    QpOutcome::Solved(y)
                } else {
                    QpOutcome::Infeasible { proven: false }
                };
                return Ok((outcome, by(&state, &held_slots)));
            }
            // a sort looks at each pair about `log2` of their count times
            let turns = violated.len().ilog2() as usize + 1;
            meter.charge(products(violated.len(), turns))?;
            // the pairs' order (slack, then slot) is total on distinct slots
            violated.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            next.extend(violated.iter().take(BLOCK).map(|v| v.1));
        }
        for slot in next.drain(..) {
            // (a slot past the last is none)
            let Some(new) = taken.get_mut(slot).filter(|taken| !**taken) else {
                continue;
            };
            *new = true;
            // its length, its largest number and its two copies
            meter.charge(products(6, n))?;
            let Some(b) = rows.row_paid(slot, &mut row, &mut |p| Ok(meter.charge(p)?))? else {
                continue;
            };
            if row.len() != n {
                return Err(QpError::Dimensions);
            }
            held.push(&row, b, state.length(&row));
            held_slots.push(slot);
        }
        work.peak_rows_held = work.peak_rows_held.max(held_slots.len());
        match state.run(&mut held, tol, &mut work.steps, meter)? {
            QpOutcome::Solved(next) => y = next,
            other => return Ok((other, by(&state, &held_slots))),
        }
    }
    Ok((QpOutcome::Infeasible { proven: false }, Vec::new()))
}

#[cfg(test)]
mod tests;
