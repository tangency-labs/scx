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
//! met from a cheap bound ([`SectorRows::violated`]), as the pin's, and of a coefficient's violated
//! rows gives the worst.

use core::sync::atomic::{AtomicUsize, Ordering};
use std::sync::OnceLock;

use scx_algo::bernstein::{Bernstein2, Nonneg};
use scx_num::fmath;
use scx_num::qp::{QpError, QpRows, add, dot};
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
///
/// A patch beside a curved wall moves with its own unknown heights, fewer than the whole fill has
/// free, so the coefficients are kept over those; one is put over the free unknowns where a row of
/// it is asked for ([`Self::free`]), which most never are. Where the free unknowns are the fewer,
/// as between planes, they stand for the heights.
struct SectorPatch {
    start: usize,
    end: usize,
    /// The direction pairs' weights on `l`, `m`, `n`.
    weights: Vec<[f64; 3]>,
    side: f64,
    scale: f64,
    inside: f64,
    /// Of `l`, `m` and `n`, every coefficient at the particular solution, piece by piece.
    at_particular: [Vec<f64>; 3],
    /// Of `l`, `m` and `n`, the change of every coefficient per height of the patch.
    shares: [Vec<Vec<f64>>; 3],
    /// The largest change of each coefficient's `l`, `m`, `n`.
    largest: Vec<[f64; 3]>,
    /// The patch's heights' change per free unknown, a row for each height.
    ways: Vec<Vec<f64>>,
    /// The coefficients over the free unknowns, of those asked for.
    free: Vec<OnceLock<Free>>,
}

/// A coefficient's change per free unknown.
struct Free {
    /// Of `l`, then `m`, then `n`.
    per_free: [Vec<f64>; 3],
    /// The largest of each.
    largest: [f64; 3],
}

/// The largest size in `x`, infinite where one is not a number.
fn largest(x: &[f64]) -> f64 {
    x.iter().fold(0.0_f64, |m, c| {
        if c.is_nan() {
            f64::INFINITY
        } else {
            m.max(c.abs())
        }
    })
}

impl SectorPatch {
    /// Coefficient `i` over the `free` unknowns, worked out the first time it is asked for.
    fn free(
        &self,
        i: usize,
        free: usize,
        pay: &mut dyn FnMut(u64) -> Result<(), QpError>,
    ) -> Result<&Free, QpError> {
        let slot = self.free.get(i).ok_or(QpError::Defect)?;
        if let Some(made) = slot.get() {
            return Ok(made);
        }
        pay(count_of(&[3, self.ways.len(), free]))?;
        let per_free = self.shares.each_ref().map(|shares| {
            let mut out = vec![0.0; free];
            for (share, way) in shares.iter().zip(&self.ways) {
                // (no number is no row)
                add(&mut out, share.get(i).copied().unwrap_or(f64::NAN), way);
            }
            out
        });
        let largest = per_free.each_ref().map(|x| largest(x));
        Ok(slot.get_or_init(|| Free { per_free, largest }))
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
            shares,
            ways,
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
        let count = first.len() * weights.len();
        let mut largest = vec![[0.0_f64; 3]; first.len()];
        for (k, shares) in shares.iter().enumerate() {
            for share in shares {
                for (most, c) in largest.iter_mut().zip(share) {
                    if let Some(m) = most.get_mut(k) {
                        // (a NaN is no less than infinite)
                        *m = if c.is_nan() {
                            f64::INFINITY
                        } else {
                            m.max(c.abs())
                        };
                    }
                }
            }
        }
        let start = self.slots;
        self.slots += count;
        self.patches.push(SectorPatch {
            start,
            end: self.slots,
            weights,
            side,
            scale,
            inside: INSIDE * factor * scale,
            free: first.iter().map(|_| OnceLock::new()).collect(),
            at_particular,
            shares,
            largest,
            ways,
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

    /// The patch holding `slot`, and the coefficient and weights it names.
    fn locate(&self, slot: usize) -> Option<(&SectorPatch, usize, [f64; 3])> {
        let patch = self
            .patches
            .iter()
            .find(|p| slot >= p.start && slot < p.end)?;
        let local = slot - patch.start;
        let directions = patch.weights.len();
        let w = *patch.weights.get(local % directions)?;
        Some((patch, local / directions, w))
    }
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
        // (nothing is charged, and a table read past its end is no row)
        self.row_paid(slot, scratch, &mut |_| Ok(())).ok().flatten()
    }

    fn row_paid(
        &self,
        slot: usize,
        scratch: &mut Vec<f64>,
        pay: &mut dyn FnMut(u64) -> Result<(), QpError>,
    ) -> Result<Option<f64>, QpError> {
        scratch.clear();
        if let Some((row, b)) = self.held.as_ref().filter(|_| slot + 1 == self.slots) {
            scratch.extend_from_slice(row);
            return Ok(Some(*b));
        }
        let Some((patch, i, w)) = self.locate(slot) else {
            return Ok(None);
        };
        // three weighted terms an unknown, and its size
        pay(count_of(&[4, self.free]))?;
        self.built.fetch_add(1, Ordering::Relaxed);
        let mut cst = 0.0;
        for (wk, at) in w.iter().zip(&patch.at_particular) {
            cst += patch.side * wk * at.get(i).ok_or(QpError::Defect)?;
        }
        scratch.resize(self.free, 0.0);
        let free = patch.free(i, self.free, pay)?;
        for (&wk, per_free) in w.iter().zip(&free.per_free) {
            add(scratch, patch.side * wk, per_free);
        }
        let dmax = scratch.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
        // no free height in it: the certificate decides it (a NaN is no row either)
        let free = dmax > NO_FREE * patch.scale;
        if !free {
            return Ok(None);
        }
        for rf in scratch.iter_mut() {
            *rf /= dmax;
        }
        Ok(Some((-cst + patch.inside) / dmax))
    }

    /// A row is built only where a bound of both evaluation orders (the pin's) shows it neither met
    /// nor violated; else it is measured by what its coefficient's `l`, `m`, `n` come to, over the
    /// most its own could be. Of a coefficient's violated rows, one for each pair of directions,
    /// the worst alone is given ([`QpRows::violated`]): the others lie close to it, and a fill has
    /// hundreds of thousands. A coefficient whose numbers are too large for the bound gives all.
    fn violated(&self, y: &[f64], tol: f64, taken: &[bool]) -> Result<Vec<(f64, usize)>, QpError> {
        self.violated_paid(y, tol, taken, &mut |_| Ok(()))
    }

    /// How many rows are built shows only as it goes, so each is paid for by itself, and a patch's
    /// bounds before its first.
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
        // Each affine component takes a product and a sum for each of the patch's h heights, and
        // those n of them; each exact row as many, three weighted terms an unknown, its
        // normalisation and n products and sums for its slack: 16 (n + h) + 64 bounds either
        // path; four gamma factors cover both evaluations and the rounding of the sizes' sums.
        // The cheap bound is taken only where it is within the pin's 1e-10 relative bound, and
        // the sizes keep its sums from overflow.
        let heights = self.patches.iter().map(|p| p.ways.len()).max();
        #[allow(clippy::cast_precision_loss)] // the count of unknowns
        let operations = 16.0 * (self.free + heights.unwrap_or(0)) as f64 + 64.0;
        let roundoff = operations * f64::EPSILON;
        let big = f64::MAX / 16.0;
        let cheap = tol >= 0.0 && roundoff < 0.5 && 4.0 * roundoff / (1.0 - roundoff) <= 1.0e-10;
        let mut out = Vec::new();
        let mut scratch = Vec::new();
        for patch in &self.patches {
            let turned: Vec<[f64; 3]> = patch
                .weights
                .iter()
                .map(|w| w.map(|wk| patch.side * wk))
                .collect();
            // the patch's heights, and the sum of their terms' sizes
            pay(count_of(&[2, patch.ways.len(), self.free]))?;
            let heights: Vec<f64> = patch.ways.iter().map(|way| dot(way, y)).collect();
            let sizes = patch.ways.iter().flat_map(|way| way.iter().zip(y));
            let reach: f64 = sizes.map(|(d, t)| (d * t).abs()).sum();
            let tame = cheap
                && reach < big
                && patch.side.abs() == 1.0
                && turned
                    .iter()
                    .flatten()
                    .all(|x| x.is_finite() && x.abs() <= 2.0);
            // `l`, then `m`, then `n` of every coefficient
            let mut values = patch.at_particular.clone();
            for (values, shares) in values.iter_mut().zip(&patch.shares) {
                for (&h, share) in heights.iter().zip(shares) {
                    pay(share.len() as u64)?;
                    add(values, h, share);
                }
            }
            let together = |[l, m, n]: &[Vec<f64>; 3]| -> Vec<[f64; 3]> {
                let all = l.iter().zip(m).zip(n);
                all.map(|((l, m), n)| [*l, *m, *n]).collect()
            };
            let (values, ats) = (together(&values), together(&patch.at_particular));
            let slots = (patch.start..patch.end).step_by(turned.len().max(1));
            let of = ats.iter().zip(&patch.largest);
            for (i, (((at, most), value), first)) in of.zip(values).zip(slots).enumerate() {
                // its rows' weights on its three components
                pay(count_of(&[3, turned.len()]))?;
                let mut magnitude = at.map(f64::abs);
                for (a, m) in magnitude.iter_mut().zip(most) {
                    *a += m * reach;
                }
                let regular =
                    tame && magnitude.iter().all(|a| *a <= big) && most.iter().all(|m| *m <= big);
                // the division by the row's size may underflow too: its absolute error scales
                // with that size, at most six times the largest affine coefficient, itself no
                // more than the sum of its terms
                let raw_scale = most.iter().fold(0.0_f64, |m, x| m.max(*x));
                let underflow =
                    operations * f64::MIN_POSITIVE * (1.0 + raw_scale) * (1.0 + reach) * 8.0;
                let mut worst: Option<(f64, usize)> = None;
                for (slot, w) in (first..).zip(&turned) {
                    if taken.get(slot).copied().ok_or(QpError::Defect)? {
                        continue;
                    }
                    let mut v = -patch.inside;
                    let mut a = patch.inside.abs();
                    for ((wk, v_k), a_k) in w.iter().zip(&value).zip(&magnitude) {
                        v += wk * v_k;
                        a += wk.abs() * a_k;
                    }
                    let bound = 1.0e-10 * a + underflow;
                    let known = regular && v.is_finite() && a.is_finite();
                    if known && v > bound {
                        continue;
                    }
                    let free = patch.free(i, self.free, pay)?;
                    // the most its largest coefficient can be
                    let size: f64 = w.iter().zip(&free.largest).map(|(w, m)| w.abs() * m).sum();
                    // no row ([`QpRows::row`])
                    if known && size <= NO_FREE * patch.scale {
                        continue;
                    }
                    let measure = if known && v < -bound - 2.0 * tol * size {
                        v / size
                    } else {
                        let Some(b) = self.row_paid(slot, &mut scratch, pay)? else {
                            continue;
                        };
                        pay(self.free as u64)?;
                        let slack = violation(&scratch, b, y);
                        if slack >= -tol && slack.is_finite() {
                            continue;
                        }
                        slack
                    };
                    if !known {
                        out.push((measure, slot));
                    } else if worst.is_none_or(|(least, _)| measure < least) {
                        worst = Some((measure, slot));
                    }
                }
                out.extend(worst);
            }
        }
        if let Some((row, b)) = &self.held {
            let current = self.slots - 1;
            pay(self.free as u64)?;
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
    at_particular: [Vec<f64>; 3],
    shares: [Vec<Vec<f64>>; 3],
    ways: Vec<Vec<f64>>,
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
    let (heights, free) = (patch.shares.len(), directions.len());
    let count = (dp + 1) * (dq + 1);
    let mut scale = 0.0_f64;
    let mut at_particular: [Vec<f64>; 3] = Default::default();
    let mut per_height: [Vec<Vec<f64>>; 3] = Default::default();
    let (mut ways, mut at) = (Vec::with_capacity(heights), Vec::with_capacity(heights));
    work.products(count_of(&[heights, free]))?;
    for (unknown, _) in &patch.shares {
        let way = directions.iter().map(|d| d.get(*unknown).copied());
        ways.push(
            way.collect::<Option<Vec<f64>>>()
                .ok_or(defect("a free direction"))?,
        );
        at.push(
            *particular
                .get(*unknown)
                .ok_or(defect("a particular height"))?,
        );
    }
    // raised along `u` and `v`, then halved along `u` and its halves along `v`, and the quarters
    // copied twice and added up
    let mut split = |t: &Bernstein2| -> Result<Vec<f64>, FillError> {
        work.products(count_of(&[count, 2 * (dp + dq) + 14]))?;
        let raised = t.elevate(dp, dq).map_err(algebra)?;
        scale = scale.max(raised.max_abs_coefficient());
        Ok(quarters(&raised).concat())
    };
    let of = f.at_zero.iter().zip(&f.per_unknown);
    let to = at_particular.iter_mut().zip(&mut per_height);
    for ((zero, shares), (sum, out)) in of.zip(to) {
        *sum = split(zero)?;
        for (share, &yu) in shares.iter().zip(&at) {
            let share = split(share)?;
            add(sum, yu, &share);
            out.push(share);
        }
    }
    // perf: the scan reads the shares of each height, so the fewer are kept: here the free unknowns'
    if free < heights {
        for shares in &mut per_height {
            let mut over = vec![vec![0.0; 4 * count]; free];
            for (share, way) in shares.iter().zip(&ways) {
                work.products(count_of(&[4, count, free]))?;
                for (out, &z) in over.iter_mut().zip(way) {
                    add(out, z, share);
                }
            }
            *shares = over;
        }
        let one = |a: usize| (0..free).map(move |b| f64::from(u8::from(a == b)));
        ways = (0..free).map(|a| one(a).collect()).collect();
    }
    Ok(Pieces {
        theta,
        scale,
        at_particular,
        shares: per_height,
        ways,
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
