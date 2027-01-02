// Written for solidcorex. Apache-2.0.
//! The convexity rows of the graph fill's programme (the pin's `blend_setback/convexity.rs`,
//! the fork's `sm_SbGraphG1` sector conditions).
//!
//! A patch of the fill moves along the axis `e` only ([`super::affine`]), so its `l`, `m`, `n`
//! are affine in the unknowns and the side its normal faces, `o`, is fixed: certified of one
//! sign `s` ([`curvatures`]) or the fill folds. The body stays convex where
//! `s [[l, m], [m, n]]` is positive semidefinite on every patch. Linear sufficient conditions
//! for that on the Bernstein coefficient matrices of each patch's pieces (halved once each way)
//! are the sector conditions: for consecutive directions `d0`, `d1` of a fan over a half turn
//! ([`DIRECTIONS`] of them, a patch's own singular direction added where it has one),
//! `s d0' Q d1 >= 0` and `s d0' Q d0 >= 0` on every coefficient, held `1e-12` of the patch's
//! scale inside. Each is a row `C t >= b` in the free unknowns `t`; a row with no free unknown
//! in it is left to the certificate ([`super::certify::certified_convex`]).
//!
//! The rows are many and few bind: [`SectorRows`] builds a row only when a scan cannot prove it
//! met from a cheap bound ([`SectorRows::violated`]), as the pin's.

use core::sync::atomic::{AtomicUsize, Ordering};

use scx_algo::bernstein::{Bernstein2, Nonneg};
use scx_num::fmath;
use scx_num::qp::{QpError, QpRows};
use scx_num::vector3d::Vec3;

use super::affine::{AffineFundamentals, AffinePatch};
use super::{Work, algebra, count_of};
use crate::fill::{FillError, defect};

/// The sector conditions' directions over a half turn (the pin's `GRAPH_DIRECTIONS`).
pub(crate) const DIRECTIONS: usize = 16;
/// A row whose free part is at most this, relative to its patch's scale, has no free height
/// (the pin's).
const NO_FREE: f64 = 1.0e-11;
/// How far inside a row is held, relative to its patch's scale (the pin's).
const INSIDE: f64 = 1.0e-12;

/// A patch's curvature determinants affine in the unknowns, and the side its normal faces.
pub(crate) struct Curvatures {
    pub fundamentals: AffineFundamentals,
    /// The sign of `o` over the whole patch, certified.
    pub side: f64,
}

/// Each patch's curvatures (the pin's `patch_curvatures`): `o` certified of one sign to `1e-12`
/// of its scale, halving up to `depth` times; `Err(p)` where patch `p`'s is not (the fill
/// folds).
pub(crate) fn curvatures(
    patches: &[AffinePatch],
    e: Vec3,
    depth: usize,
    work: &mut Work<'_>,
) -> Result<Result<Vec<Curvatures>, usize>, FillError> {
    let mut out = Vec::with_capacity(patches.len());
    for (p, patch) in patches.iter().enumerate() {
        let fundamentals = patch.fundamentals(e, work)?;
        let o = &fundamentals.o;
        let eps = 1.0e-12 * o.max_abs_coefficient();
        let side = if o.nonneg(eps, depth) == Nonneg::Proved {
            1.0
        } else if o.scale(-1.0).nonneg(eps, depth) == Nonneg::Proved {
            -1.0
        } else {
            return Ok(Err(p));
        };
        out.push(Curvatures { fundamentals, side });
    }
    Ok(Ok(out))
}

/// One patch's pieces, before they are rows.
struct SectorPatch {
    start: usize,
    end: usize,
    /// Coefficients per piece.
    coefficients: usize,
    /// The direction pairs' weights on `l`, `m`, `n`.
    weights: Vec<[f64; 3]>,
    side: f64,
    scale: f64,
    inside: f64,
    /// `l`, `m`, `n` at the particular solution, each piece's coefficients.
    at_particular: [Vec<Vec<f64>>; 3],
    /// Their change per free unknown: piece, coefficient, `l`, `m`, `n`, then unknown, the
    /// last side by side as the scan reads them ([`Self::shares`]).
    per_free: Vec<f64>,
}

impl SectorPatch {
    /// The change of component `k` (`l`, `m`, `n`) of a piece's coefficient `i` per each of
    /// the `free` unknowns.
    fn shares(&self, free: usize, k: usize, piece: usize, i: usize) -> Option<&[f64]> {
        let start = ((piece * self.coefficients + i) * 3 + k) * free;
        self.per_free.get(start..start + free)
    }
}

/// The sector rows of a fill (module docs), over `free` unknowns, built when a scan asks.
///
/// Slots run patch, piece, coefficient, direction pair, those with no free height included,
/// so an equal-slack tie takes the same row as the pin's.
pub(crate) struct SectorRows {
    free: usize,
    slots: usize,
    patches: Vec<SectorPatch>,
    /// One more row after them, `C t >= b` ([`Self::hold`]).
    held: Option<(Vec<f64>, f64)>,
    built: AtomicUsize,
}

impl SectorRows {
    /// The rows of `patches`, their curvatures `curvatures` and singular directions `kernel`
    /// (in `[0, pi)`, `None` where none is forced), over the unknowns
    /// `y = particular + sum_f t_f directions[f]` (the pin's `sector_rows`), each held
    /// `factor` times `1e-12` of its patch's scale inside (the curved fill's `Strict` factor;
    /// 1 between planes).
    pub(crate) fn new(
        patches: &[AffinePatch],
        curvatures: &[Curvatures],
        kernel: &[Option<f64>],
        particular: &[f64],
        directions: &[Vec<f64>],
        factor: f64,
        work: &mut Work<'_>,
    ) -> Result<Self, FillError> {
        let free = directions.len();
        let mut rows = Self {
            free,
            slots: 0,
            patches: Vec::with_capacity(patches.len()),
            held: None,
            built: AtomicUsize::new(0),
        };
        for ((patch, curv), &kernel) in patches.iter().zip(curvatures).zip(kernel) {
            let f = &curv.fundamentals;
            let pieces = pieces(patch, f, kernel, particular, directions, work)?;
            rows.add(pieces, curv.side, factor)?;
        }
        Ok(rows)
    }

    fn add(&mut self, pieces: Pieces, side: f64, factor: f64) -> Result<(), FillError> {
        let Pieces {
            theta,
            scale,
            at_particular,
            per_free,
        } = pieces;
        let mut weights = Vec::new();
        for pair in theta.windows(2) {
            let [ta, tb] = pair else {
                return Err(defect("a sector's directions"));
            };
            let (s0, c0) = fmath::sin_cos(*ta);
            for second in [false, true] {
                let (s1, c1) = if second {
                    fmath::sin_cos(*tb)
                } else {
                    (s0, c0)
                };
                weights.push([c0 * c1, c0 * s1 + s0 * c1, s0 * s1]);
            }
        }
        let [first, ..] = &at_particular;
        let coefficients = first.first().map_or(0, Vec::len);
        let count = first.len() * coefficients * weights.len();
        let mut side_by_side = Vec::with_capacity(first.len() * coefficients * per_free.len());
        for piece in 0..first.len() {
            for i in 0..coefficients {
                for unknown in &per_free {
                    let c = unknown.get(piece).and_then(|c| c.get(i));
                    side_by_side.push(*c.ok_or(defect("a sector's coefficients"))?);
                }
            }
        }
        let start = self.slots;
        self.slots += count;
        self.patches.push(SectorPatch {
            start,
            end: self.slots,
            coefficients,
            weights,
            side,
            scale,
            inside: INSIDE * factor * scale,
            at_particular,
            per_free: side_by_side,
        });
        Ok(())
    }

    /// Asks `row . t >= b` too, a condition apart from the patches' bend; nothing where `row`
    /// has no free height.
    pub(crate) fn hold(&mut self, mut row: Vec<f64>, b: f64) {
        let most = row.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let free = row.len() == self.free && most > 0.0;
        if !free || self.held.is_some() {
            return;
        }
        for x in &mut row {
            *x /= most;
        }
        self.held = Some((row, b / most));
        self.slots += 1;
    }

    /// The patch holding `slot`, and the piece, coefficient and weights it names.
    fn locate(&self, slot: usize) -> Option<(&SectorPatch, usize, usize, [f64; 3])> {
        let patch = self
            .patches
            .iter()
            .find(|p| slot >= p.start && slot < p.end)?;
        let local = slot - patch.start;
        let directions = patch.weights.len();
        let coefficient = local / directions;
        let w = *patch.weights.get(local % directions)?;
        Some((
            patch,
            coefficient / patch.coefficients,
            coefficient % patch.coefficients,
            w,
        ))
    }
}

/// A coefficient of a piece.
fn coefficient(pieces: &[Vec<Vec<f64>>], component: usize, piece: usize, i: usize) -> f64 {
    pieces
        .get(component)
        .and_then(|c| c.get(piece))
        .and_then(|p| p.get(i))
        .copied()
        .unwrap_or(f64::NAN)
}

/// The slack `row . y - b` past its own rounding, as `qp` has it: not finite where a term or the sum
/// of their sizes is past the doubles, whatever the terms themselves add up to.
fn violation(row: &[f64], b: f64, y: &[f64]) -> f64 {
    let mut slack = -b;
    let mut size = b.abs();
    for (&c, &yf) in row.iter().zip(y) {
        let term = c * yf;
        slack += term;
        size += term.abs();
    }
    #[allow(clippy::cast_precision_loss)] // the count of unknowns
    let rounding = (y.len() + 1) as f64 * f64::EPSILON * size;
    slack + rounding
}

impl QpRows for SectorRows {
    fn slot_count(&self) -> usize {
        self.slots
    }

    fn rows_built(&self) -> usize {
        self.built.load(Ordering::Relaxed)
    }

    fn row(&self, slot: usize, scratch: &mut Vec<f64>) -> Option<f64> {
        if let Some((row, b)) = self.held.as_ref().filter(|_| slot + 1 == self.slots) {
            scratch.clear();
            scratch.extend_from_slice(row);
            return Some(*b);
        }
        let (patch, piece, i, w) = self.locate(slot)?;
        self.built.fetch_add(1, Ordering::Relaxed);
        let mut cst = 0.0;
        for (k, &wk) in w.iter().enumerate() {
            let c = patch.at_particular.get(k)?.get(piece)?.get(i)?;
            cst += patch.side * wk * c;
        }
        scratch.clear();
        scratch.resize(self.free, 0.0);
        let mut dmax = 0.0_f64;
        for (k, &wk) in w.iter().enumerate() {
            for (rf, c) in scratch
                .iter_mut()
                .zip(patch.shares(self.free, k, piece, i)?)
            {
                *rf += patch.side * wk * c;
            }
        }
        for s in scratch.iter() {
            dmax = dmax.max(s.abs());
        }
        // no free height in it: the certificate decides it (a NaN is no row either)
        let free = dmax > NO_FREE * patch.scale;
        if !free {
            return None;
        }
        for rf in scratch.iter_mut() {
            *rf /= dmax;
        }
        Some((-cst + patch.inside) / dmax)
    }

    fn violated(&self, y: &[f64], tol: f64, taken: &[bool]) -> Result<Vec<(f64, usize)>, QpError> {
        self.violated_paid(y, tol, taken, &mut |_| Ok(()))
    }

    /// The pin's scan: a row is built only where a bound of both evaluation orders cannot
    /// show it met; the rest as [`QpRows::violated`]'s (module docs). How many are built shows only
    /// as it goes, so each is paid for by itself, and a patch's bounds before its first.
    fn violated_paid(
        &self,
        y: &[f64],
        tol: f64,
        taken: &[bool],
        pay: &mut dyn FnMut(u64) -> Result<(), QpError>,
    ) -> Result<Vec<(f64, usize)>, QpError> {
        if y.len() != self.free || taken.len() != self.slots {
            return Err(QpError::Dimensions);
        }
        // the size of `y`, and the row held beside the patches'
        pay(3 * self.free as u64)?;
        // Each affine component takes n products and sums, each exact row three weighted
        // terms an unknown, its normalisation and n products and sums for its slack:
        // 16 n + 64 bounds either path; four gamma factors cover both evaluations and the
        // rounding of the absolute sum. The cheap bound is taken only where it is within
        // the pin's 1e-10 relative bound, and the sizes keep its sums from overflow.
        #[allow(clippy::cast_precision_loss)] // the count of unknowns
        let operations = 16.0 * self.free as f64 + 64.0;
        let roundoff = operations * f64::EPSILON;
        let y_size = y.iter().fold(0.0, |s, v| s + v.abs());
        let cheap = tol >= 0.0
            && roundoff < 0.5
            && 4.0 * roundoff / (1.0 - roundoff) <= 1.0e-10
            && y_size.is_finite()
            && y_size < f64::MAX / 16.0;
        let big = f64::MAX / 16.0;
        let mut out = Vec::new();
        let mut scratch = Vec::new();
        for patch in &self.patches {
            let mut slot = patch.start;
            let pieces = patch.at_particular.first().map_or(0, Vec::len);
            // `l`, `m`, `n` at `y` for each coefficient, and their weights for each slot
            let coefficients = (pieces * patch.coefficients) as u64;
            let bounds = (3 * (self.free + patch.weights.len())) as u64;
            pay(coefficients.saturating_mul(bounds))?;
            let turned: Vec<[f64; 3]> = patch
                .weights
                .iter()
                .map(|w| w.map(|wk| patch.side * wk))
                .collect();
            let tame = patch
                .weights
                .iter()
                .flatten()
                .all(|x| x.is_finite() && x.abs() <= 2.0);
            for piece in 0..pieces {
                for i in 0..patch.coefficients {
                    let mut value = [0.0; 3];
                    let mut magnitude = [0.0; 3];
                    let mut raw_scale = 0.0_f64;
                    let mut regular = cheap && patch.side.abs() == 1.0;
                    if cheap {
                        for (k, (v, a)) in value.iter_mut().zip(&mut magnitude).enumerate() {
                            let c = coefficient(&patch.at_particular, k, piece, i);
                            regular &= c.is_finite() && c.abs() <= big;
                            *v = c;
                            *a = c.abs();
                            let Some(shares) = patch.shares(self.free, k, piece, i) else {
                                regular = false;
                                continue;
                            };
                            for (&c, &yf) in shares.iter().zip(y) {
                                regular &= c.is_finite() && c.abs() <= big;
                                raw_scale = raw_scale.max(c.abs());
                                let term = yf * c;
                                *v += term;
                                *a += term.abs();
                            }
                        }
                    }
                    // the division by the row's size may underflow too: its absolute
                    // error scales with that size, at most six times the largest
                    // affine coefficient
                    let underflow =
                        operations * f64::MIN_POSITIVE * (1.0 + raw_scale) * (1.0 + y_size) * 8.0;
                    regular &= tame;
                    for w in &turned {
                        let current = slot;
                        slot += 1;
                        if taken.get(current).copied().ok_or(QpError::Defect)? {
                            continue;
                        }
                        let mut v = 0.0;
                        let mut a = patch.inside.abs();
                        if cheap {
                            for ((weight, value), size) in w.iter().zip(&value).zip(&magnitude) {
                                v += weight * value;
                                a += weight.abs() * size;
                            }
                            v -= patch.inside;
                        }
                        let bound = 1.0e-10 * a + underflow;
                        if regular && v.is_finite() && a.is_finite() && v > bound {
                            continue;
                        }
                        // three weighted terms an unknown, its size and its slack
                        pay(5 * self.free as u64)?;
                        let Some(b) = self.row(current, &mut scratch) else {
                            continue;
                        };
                        let slack = violation(&scratch, b, y);
                        if slack < -tol || !slack.is_finite() {
                            out.push((slack, current));
                        }
                    }
                }
            }
        }
        if let Some((row, b)) = &self.held {
            let current = self.slots - 1;
            let slack = violation(row, *b, y);
            if !taken.get(current).copied().ok_or(QpError::Defect)?
                && (slack < -tol || !slack.is_finite())
            {
                out.push((slack, current));
            }
        }
        Ok(out)
    }
}

/// A patch's curvature pieces (the pin's `SectorPieces`).
struct Pieces {
    /// The fan over a half turn, its closing direction included.
    theta: Vec<f64>,
    /// The largest coefficient before the substitution.
    scale: f64,
    at_particular: [Vec<Vec<f64>>; 3],
    per_free: Vec<Vec<Vec<f64>>>,
}

/// `l`, `m`, `n` of a patch raised to one degree, the unknowns substituted and split into
/// pieces (the pin's `sector_pieces`).
fn pieces(
    patch: &AffinePatch,
    f: &AffineFundamentals,
    kernel: Option<f64>,
    particular: &[f64],
    directions: &[Vec<f64>],
    work: &mut Work<'_>,
) -> Result<Pieces, FillError> {
    let pi = core::f64::consts::PI;
    #[allow(clippy::cast_precision_loss)] // at most 16
    let mut theta: Vec<f64> = (0..DIRECTIONS)
        .map(|k| pi * k as f64 / DIRECTIONS as f64)
        .collect();
    if let Some(k) = kernel {
        theta.push(k);
    }
    theta.sort_by(f64::total_cmp);
    let first = *theta.first().ok_or(defect("a sector's directions"))?;
    theta.push(first + pi);
    let (mut dp, mut dq) = (0, 0);
    for t in f.at_zero.iter().chain(f.per_unknown.iter().flatten()) {
        let (p, q) = t.degrees();
        dp = dp.max(p);
        dq = dq.max(q);
    }
    let free = directions.len();
    let mut scale = 0.0_f64;
    let mut at_particular: [Vec<Vec<f64>>; 3] = Default::default();
    let mut per_free = vec![Vec::new(); 3 * free];
    let size = (dp + 1) * (dq + 1);
    for (k, (zero, shares)) in f.at_zero.iter().zip(&f.per_unknown).enumerate() {
        // for the patch's own part and each share: raised along `u` and `v`, and put over the free
        // unknowns; then each of those halved along `u` and its halves along `v`, and the quarters
        // copied twice
        work.products(
            count_of(&[shares.len() + 1, size, dp + dq + 2 + free + 1])
                .saturating_add(count_of(&[free + 1, size, dp + dq + 8])),
        )?;
        let mut s0 = zero
            .elevate(dp, dq)
            .map_err(algebra)?
            .coefficients()
            .to_vec();
        let mut sf = vec![vec![0.0; s0.len()]; free];
        for ((unknown, _), share) in patch.shares.iter().zip(shares) {
            let sj = share.elevate(dp, dq).map_err(algebra)?;
            scale = scale.max(sj.max_abs_coefficient());
            let yu = *particular
                .get(*unknown)
                .ok_or(defect("a particular height"))?;
            for (a, &b) in s0.iter_mut().zip(sj.coefficients()) {
                *a += yu * b;
            }
            for (sff, dir) in sf.iter_mut().zip(directions) {
                let z = *dir.get(*unknown).ok_or(defect("a free direction"))?;
                if z == 0.0 {
                    continue;
                }
                for (a, &b) in sff.iter_mut().zip(sj.coefficients()) {
                    *a += z * b;
                }
            }
        }
        scale = scale.max(zero.max_abs_coefficient());
        let split = |c: Vec<f64>| -> Result<Vec<Vec<f64>>, FillError> {
            let t = Bernstein2::new(dp, dq, c).map_err(algebra)?;
            Ok(quarters(&t))
        };
        if let Some(slot) = at_particular.get_mut(k) {
            *slot = split(s0)?;
        }
        for (fi, sff) in sf.into_iter().enumerate() {
            if let Some(slot) = per_free.get_mut(k * free + fi) {
                *slot = split(sff)?;
            }
        }
    }
    Ok(Pieces {
        theta,
        scale,
        at_particular,
        per_free,
    })
}

/// A polynomial's four quarters, halved along `u` then each along `v` (the pin's `t_pieces`
/// at one level): `(low, low)`, `(low, high)`, `(high, low)`, `(high, high)`.
fn quarters(t: &Bernstein2) -> Vec<Vec<f64>> {
    let (lo, hi) = t.split_u(0.5);
    let mut out = Vec::with_capacity(4);
    for half in [lo, hi] {
        let (a, b) = half.split_v(0.5);
        out.push(a.coefficients().to_vec());
        out.push(b.coefficients().to_vec());
    }
    out
}

#[cfg(test)]
mod tests;
