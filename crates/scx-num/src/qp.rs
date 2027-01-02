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
// `proven` only where it excludes each `y` up to a size of 1000 (`SIZE`). The arithmetic of the
// steps, and the order of every sum, are the pin's.
//! Strictly convex quadratic programmes, `min 1/2 y' G y + g' y` subject to `C y >= b`, by the
//! dual active-set method of Goldfarb and Idnani: from the unconstrained minimum, the most
//! violated row joins each step and rows whose multipliers would turn negative leave.
//!
//! [`dual_qp`] solves over a source of many rows of which few bind ([`QpRows`]): on a working
//! set, the rows violated at its solution added (the most violated first, up to [`BLOCK`] at a
//! time) until none is. Its answer is the full programme's: a solution meets every row, and a
//! working set with no solution is one the full set has none of either. [`dual_qp_until`] is the
//! same solve within a [`Budget`], which a [`Stop`] ends.
//!
//! A solve charges one unit for its start, each step and each scan of the source (the
//! [`QpWork::steps`] and the scans), and one for each [`PRODUCTS_A_UNIT`] products of them all.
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
//! | `start`, `run`, `violation` (private) | `dual_start`, `dual_run`, `violation` |

use core::fmt;

use crate::budget::{Budget, Exhausted, PRODUCTS_A_UNIT, Stop};
use crate::dense::{CholeskyError, cholesky_factor};
use crate::error::ErrorKind;
use crate::fmath;
use crate::matrix::Matrix;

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

/// The limits a solve works within, and what it has charged (module docs).
struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The products since the last unit they filled.
    rest: u64,
}

impl Meter<'_> {
    /// Asks the stop alone.
    fn poll(&self) -> Result<()> {
        self.stop.check().map_err(|_| QpError::Stopped)
    }

    /// Asks for `products` about to be made, and for a unit of their own where they are a `step`.
    fn charge(&mut self, step: bool, products: u64) -> Result<()> {
        self.poll()?;
        let sum = self.rest.saturating_add(products);
        self.rest = sum % PRODUCTS_A_UNIT;
        let units = sum / PRODUCTS_A_UNIT + u64::from(step);
        self.budget.charge(units).map_err(QpError::Exhausted)
    }

    fn step(&mut self, products: u64) -> Result<()> {
        self.charge(true, products)
    }

    fn part(&mut self, products: u64) -> Result<()> {
        self.charge(false, products)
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

/// The rows a scan sums side by side ([`scan`]).
const LANES: usize = 4;

/// [`violation`] of rows `i .. i + lanes` of the row-major `C` with `n` columns
/// (`lanes <= LANES`), each row summed in the same order with the same operations as
/// [`violation`] sums it, so the values are the same bits. Only the rows' sums are
/// interleaved, so the processor overlaps four dependent chains of additions instead of
/// waiting on one (the pin's `scan_rows`).
fn scan(
    cm: &[f64],
    b: &[f64],
    y: &[f64],
    i: usize,
    lanes: usize,
    n: usize,
) -> Result<[f64; LANES]> {
    let mut out = [0.0; LANES];
    if lanes != LANES {
        for (j, o) in out.iter_mut().enumerate().take(lanes) {
            *o = violation(row_of(cm, i + j, n)?, at(b, i + j)?, y);
        }
        return Ok(out);
    }
    let (r0, r1, r2, r3) = (
        row_of(cm, i, n)?,
        row_of(cm, i + 1, n)?,
        row_of(cm, i + 2, n)?,
        row_of(cm, i + 3, n)?,
    );
    let bs = [at(b, i)?, at(b, i + 1)?, at(b, i + 2)?, at(b, i + 3)?];
    let mut s = bs.map(|v| -v);
    let mut size = bs.map(f64::abs);
    for ((((&c0, &c1), &c2), &c3), &yk) in r0.iter().zip(r1).zip(r2).zip(r3).zip(y) {
        let t = [c0 * yk, c1 * yk, c2 * yk, c3 * yk];
        for ((sj, zj), tj) in s.iter_mut().zip(size.iter_mut()).zip(t) {
            *sj += tj;
            *zj += tj.abs();
        }
    }
    for ((o, sj), zj) in out.iter_mut().zip(s).zip(size) {
        *o = sj + (y.len() + 1) as f64 * f64::EPSILON * zj;
    }
    Ok(out)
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

    /// The rows not `taken` violated at `y` by more than `tol` past their rounding bound, as
    /// `(slack, slot)`. A source may skip building a row only where a bound proves it met. A row
    /// whose slack is not finite is not shown met, so it is among them.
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

/// The dual method's state: `J` (`J' G J = I`, turned as rows join), the solution, the active
/// rows and their multipliers, and the triangle `R`; kept between rounds, it continues the
/// method on the rows added.
struct State {
    n: usize,
    jm: Vec<f64>,
    y: Vec<f64>,
    active: Vec<usize>,
    u: Vec<f64>,
    rm: Vec<f64>,
}

/// The start: `G = L L'`, `J = L^-T` and the unconstrained minimum `y = -J J' g`; `None` where
/// `G` is not positive definite.
fn start(gm: &[f64], g: &[f64], n: usize) -> Result<Option<State>> {
    let mut l = gm.to_vec();
    match cholesky_factor(&mut l, n) {
        Ok(()) => {}
        Err(CholeskyError::NotDefinite { .. }) => return Ok(None),
        // [`dual_qp`] has refused a `G` of another size
        Err(CholeskyError::Shape { .. }) => return Err(QpError::Defect),
    }
    let mut jm = vec![0.0; n * n];
    for c in 0..n {
        for i in (0..n).rev() {
            let mut s = if i == c { 1.0 } else { 0.0 };
            for k in i + 1..n {
                s -= at(&l, k * n + i)? * at(&jm, k * n + c)?;
            }
            *at_mut(&mut jm, i * n + c)? = s / at(&l, i * n + i)?;
        }
    }
    let mut t = vec![0.0; n];
    for (c, tc) in t.iter_mut().enumerate() {
        for r in 0..n {
            *tc += at(&jm, r * n + c)? * at(g, r)?;
        }
    }
    let mut y = vec![0.0; n];
    for (r, yr) in y.iter_mut().enumerate() {
        for (c, &tc) in t.iter().enumerate() {
            *yr -= at(&jm, r * n + c)? * tc;
        }
    }
    Ok(Some(State {
        n,
        jm,
        y,
        active: Vec::new(),
        u: Vec::new(),
        rm: vec![0.0; n * n],
    }))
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

/// The largest size of a number of `v`; 0 for none.
fn largest(v: &[f64]) -> f64 {
    let mut out = 0.0_f64;
    for &x in v {
        out = out.max(x.abs());
    }
    out
}

impl State {
    /// The method's steps over the held rows `C y >= b` (`C` `m x n`, row-major), a row taken as
    /// violated only past its own rounding bound ([`violation`]). `meter` is asked before and after
    /// each scan of them, and before each direction and each run of rotations.
    #[allow(clippy::too_many_lines, clippy::many_single_char_names)] // the pin's one function
    fn run(
        &mut self,
        cm: &[f64],
        b: &[f64],
        tol: f64,
        steps: &mut usize,
        meter: &mut Meter<'_>,
    ) -> Result<QpOutcome> {
        let n = self.n;
        let m = b.len();
        let Self {
            jm,
            y,
            active,
            u,
            rm,
            ..
        } = self;
        let mut d = vec![0.0; n];
        let mut z = vec![0.0; n];
        let mut r = vec![0.0; n];
        let slack = |y: &[f64], i: usize| -> Result<f64> {
            let ci = row_of(cm, i, n)?;
            let mut s = -at(b, i)?;
            for (&c, &yk) in ci.iter().zip(y) {
                s += c * yk;
            }
            Ok(s)
        };
        let max_steps = 50 * (m + n) + 1000;
        for _ in 0..max_steps {
            meter.step(products(m, n))?;
            *steps = steps.saturating_add(1);
            // perf: SD89, every held row is read again at each step (thousands of steps over
            // thousands of rows on large degenerate programmes); the rows are summed four
            // side by side ([`scan`]), as the pin's `scan_rows`
            let mut p = m;
            let mut worst = -tol;
            let mut i = 0;
            while i < m {
                let lanes = LANES.min(m - i);
                let values = scan(cm, b, y, i, lanes, n)?;
                for (j, &s) in values.iter().take(lanes).enumerate() {
                    if !s.is_finite() {
                        return Ok(QpOutcome::Infeasible { proven: false });
                    }
                    if s < worst {
                        worst = s;
                        p = i + j;
                    }
                }
                i += lanes;
            }
            if p == m {
                return Ok(QpOutcome::Solved(y.clone()));
            }
            let mut up = 0.0;
            loop {
                let q = active.len();
                // `d`, `z`, `r`, and `y` with its slack. No count of a step is past a `usize`: each
                // is at most six times the length of `J`, a table of eight bytes an element
                meter.part((n * (2 * n - q + 3) + q * q / 2) as u64)?;
                for (c, dc) in d.iter_mut().enumerate() {
                    let mut s = 0.0;
                    for k in 0..n {
                        s += at(jm, k * n + c)? * at(cm, p * n + k)?;
                    }
                    *dc = s;
                }
                // the step in y, z = J2 d2, and in the multipliers, r = R^-1 d1
                let mut dz = 0.0_f64;
                for (k, zk) in z.iter_mut().enumerate() {
                    let mut s = 0.0;
                    for c in q..n {
                        s += at(jm, k * n + c)? * at(&d, c)?;
                    }
                    *zk = s;
                    dz = dz.max(s.abs());
                }
                for i in (0..q).rev() {
                    let mut s = at(&d, i)?;
                    for j in i + 1..q {
                        s -= at(rm, i * n + j)? * at(&r, j)?;
                    }
                    *at_mut(&mut r, i)? = s / at(rm, i * n + i)?;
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
                let mut zn = 0.0;
                for (k, &zk) in z.iter().enumerate() {
                    zn += zk * at(cm, p * n + k)?;
                }
                let t2 = if dz > NONE && zn > 0.0 {
                    -slack(y, p)? / zn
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
                    // (a positive r_k comes here where u_k / r_k overflows: it proves nothing)
                    meter.part(products(n + 2, q))?;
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
                    return Ok(QpOutcome::Infeasible { proven });
                }
                if t2 != f64::INFINITY {
                    for (yk, &zk) in y.iter_mut().zip(&z) {
                        *yk += t * zk;
                    }
                }
                for (uk, &rk) in u.iter_mut().zip(&r) {
                    *uk -= t * rk;
                }
                up += t;
                if t2 != f64::INFINITY && t == t2 {
                    // p joins: d[q + 1 ..] rotated into d[q], J's columns alike
                    let mut j = n.checked_sub(1).ok_or(QpError::Defect)?;
                    meter.part((4 * n * j.saturating_sub(q)) as u64)?;
                    while j > q {
                        let (mut dj1, mut dj) = (at(&d, j - 1)?, at(&d, j)?);
                        let (cs, sn) = givens(&mut dj1, &mut dj);
                        *at_mut(&mut d, j - 1)? = dj1;
                        *at_mut(&mut d, j)? = dj;
                        for k in 0..n {
                            let (a, bb) = (at(jm, k * n + j - 1)?, at(jm, k * n + j)?);
                            *at_mut(jm, k * n + j - 1)? = cs * a + sn * bb;
                            *at_mut(jm, k * n + j)? = -sn * a + cs * bb;
                        }
                        j -= 1;
                    }
                    if at(&d, q)?.abs() <= NONE || at(&d, q)?.is_nan() {
                        return Ok(QpOutcome::Infeasible { proven: false });
                    }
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
                let turns = q - 1 - drop;
                meter.part((4 * n * turns + 2 * turns * turns) as u64)?;
                active.remove(drop);
                u.remove(drop);
                for i in 0..q {
                    for j in drop..q.saturating_sub(1) {
                        *at_mut(rm, i * n + j)? = at(rm, i * n + j + 1)?;
                    }
                    *at_mut(rm, i * n + q - 1)? = 0.0;
                }
                for j in drop..q.saturating_sub(1) {
                    let (mut a, mut bb) = (at(rm, j * n + j)?, at(rm, (j + 1) * n + j)?);
                    let (cs, sn) = givens(&mut a, &mut bb);
                    *at_mut(rm, j * n + j)? = a;
                    *at_mut(rm, (j + 1) * n + j)? = 0.0;
                    for k in j + 1..q.saturating_sub(1) {
                        let (x1, x2) = (at(rm, j * n + k)?, at(rm, (j + 1) * n + k)?);
                        *at_mut(rm, j * n + k)? = cs * x1 + sn * x2;
                        *at_mut(rm, (j + 1) * n + k)? = -sn * x1 + cs * x2;
                    }
                    for k in 0..n {
                        let (x1, x2) = (at(jm, k * n + j)?, at(jm, k * n + j + 1)?);
                        *at_mut(jm, k * n + j)? = cs * x1 + sn * x2;
                        *at_mut(jm, k * n + j + 1)? = -sn * x1 + cs * x2;
                    }
                }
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
    let n = g.len();
    if gm.num_rows() != n || gm.num_columns() != n {
        return Err(QpError::Dimensions);
    }
    let before = rows.rows_built();
    let mut work = QpWork::default();
    let mut meter = Meter {
        budget,
        stop,
        rest: 0,
    };
    let outcome = solve(gm.as_slice(), g, rows, tol, &mut work, &mut meter)?;
    // the one way out for a programme without a solution, whatever ended it: a stop set by now is
    // told, and not taken for what the programme came to
    if !matches!(outcome, QpOutcome::Solved(_)) {
        meter.poll()?;
    }
    work.rows_built = rows.rows_built().saturating_sub(before);
    Ok(Solve { outcome, work })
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
        meter.part(products(SHOWN, y.len()))?;
        let Some(b) = rows.row(slot, &mut row) else {
            continue;
        };
        if !kept(&row, b, y, tol) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// [`dual_qp`]'s rounds.
fn solve(
    gm: &[f64],
    g: &[f64],
    rows: &impl QpRows,
    tol: f64,
    work: &mut QpWork,
    meter: &mut Meter<'_>,
) -> Result<QpOutcome> {
    let n = g.len();
    // `L` a sixth of `n^3`, `J` a half, and the minimum
    let square = products(n, n);
    meter.step(square.saturating_mul(n as u64) / 3 * 2 + 2 * square)?;
    let slots = rows.slot_count();
    meter.part(slots as u64)?;
    let mut taken = vec![false; slots];
    let mut held = 0;
    let Some(mut state) = start(gm, g, n)? else {
        return Ok(QpOutcome::NotDefinite);
    };
    // the unconstrained minimum: one feasibility scan with no rows
    work.steps = work.steps.saturating_add(1);
    let mut y = state.y.clone();
    let mut sc: Vec<f64> = Vec::new();
    let mut sb: Vec<f64> = Vec::new();
    let mut row = Vec::new();
    for _ in 0..ROUNDS {
        meter.step(0)?;
        let mut violated = rows.violated_paid(&y, tol, &taken, &mut |p| meter.part(p))?;
        meter.poll()?;
        if violated.is_empty() {
            // an infinite `y` can meet a row, a NaN `tol` compares with no slack, and the rounding
            // of a far `y` can hide a miss of any size
            let finite = y.iter().all(|v| v.is_finite()) && !tol.is_nan();
            return Ok(if finite && shown(rows, &y, tol, meter)? {
                QpOutcome::Solved(y)
            } else {
                QpOutcome::Infeasible { proven: false }
            });
        }
        // a sort looks at each pair about `log2` of their count times
        let turns = violated.len().ilog2() as usize + 1;
        meter.part(products(violated.len(), turns))?;
        // the pairs' order (slack, then slot) is total on distinct slots
        violated.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        meter.part(products(violated.len().min(BLOCK), n))?;
        for &(_, i) in violated.iter().take(BLOCK) {
            *taken.get_mut(i).ok_or(QpError::Defect)? = true;
            held += 1;
            let b = rows.row(i, &mut row).ok_or(QpError::Defect)?;
            if row.len() != n {
                return Err(QpError::Dimensions);
            }
            sc.extend_from_slice(&row);
            sb.push(b);
        }
        work.peak_rows_held = work.peak_rows_held.max(held);
        match state.run(&sc, &sb, tol, &mut work.steps, meter)? {
            QpOutcome::Solved(next) => y = next,
            other => return Ok(other),
        }
    }
    Ok(QpOutcome::Infeasible { proven: false })
}

#[cfg(test)]
mod tests;
