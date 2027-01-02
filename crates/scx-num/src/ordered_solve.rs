// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/ordered_solve.rs` (pin
// 08ddd4cd09, #8877), which has no upstream.
// Changes: refusals are [`SolveError`] (the pin's `LinearSolveFailure`, its kinds unchanged;
// an allocation that fails is `Exhausted`). A value added outside the band or the matrix, and
// an infinite pivot of a band, are errors (the pin loses the value, and gives 0 for the pivot).
// The arithmetic, and the order of every sum, are the pin's.
//! The normal equations of the Forms fill and their solve, in a fixed order: a symmetric
//! band by Cholesky ([`Band`]), a dense matrix by Cholesky, or the patches of a fill about a
//! centre by blocks ([`Normal::blocks`]): each patch's interior eliminated onto the shared
//! unknowns by its Schur complement. Every sum runs in an order that does not change from one
//! run to the next, so a design reads back the same surface each time.
//!
//! | Rust | solidcore (`geom::ordered_solve`) |
//! |---|---|
//! | [`Band`] (`new`, `add`, `solve`, `factor_rows`, `substitute`, `substitute_in_place`) | `Band` (and `index`, `get`) |
//! | [`Normal`] (`new`, `blocks`, `add`, `solve`) | `Normal` |
//! | `BlockNormal` (private) | `BlockNormal` |
//! | `cholesky` (private) | `cholesky` |
//! | [`SolveError`] | `LinearSolveFailure` (and `error`, `refuse`) |
//! | `dimension`, `filled` (private) | the same |

use core::fmt;
use std::collections::BTreeMap;

use crate::budget::Halted;
use crate::dense::{CholeskyError, cholesky_row};
use crate::error::ErrorKind;

/// The most scalar unknowns: three coordinates of 6000 free control points (the pin's).
pub const MAX_COORDINATES: usize = 18_000;
/// The most shared scalar unknowns, which the dense Schur complement holds (the pin's).
pub const MAX_SHARED_UNKNOWNS: usize = 4000;

type Result<T> = core::result::Result<T, SolveError>;

fn dimension(n: usize) -> Result<()> {
    if n > MAX_COORDINATES {
        return Err(SolveError::TooLarge);
    }
    Ok(())
}

fn filled<T: Clone>(n: usize, value: T) -> Result<Vec<T>> {
    if n > MAX_COORDINATES * (MAX_COORDINATES + 1) {
        return Err(SolveError::TooLarge);
    }
    let mut out = Vec::new();
    out.try_reserve_exact(n)
        .map_err(|_| SolveError::Allocation)?;
    out.resize(n, value);
    Ok(out)
}

/// A symmetric banded matrix, its upper band: row `r` holds columns `r..=r + bw`.
#[derive(Clone, Debug)]
pub struct Band {
    n: usize,
    bw: usize,
    a: Vec<f64>,
    /// Whether [`Band::add`] got a value it has no place for.
    outside: bool,
}

impl Band {
    /// A zero matrix of `n` unknowns and upper half-bandwidth `bw`.
    ///
    /// # Errors
    ///
    /// [`SolveError::TooLarge`] past [`MAX_COORDINATES`], [`SolveError::InvalidShape`] for a
    /// band wider than that, [`SolveError::Allocation`] where the storage is not had.
    pub fn new(n: usize, bw: usize) -> Result<Band> {
        dimension(n)?;
        if bw > MAX_COORDINATES {
            return Err(SolveError::InvalidShape);
        }
        let width = bw.checked_add(1).ok_or(SolveError::InvalidShape)?;
        let count = n.checked_mul(width).ok_or(SolveError::TooLarge)?;
        Ok(Band {
            n,
            bw,
            a: filled(count, 0.0)?,
            outside: false,
        })
    }

    fn index(&self, r: usize, s: usize) -> Option<usize> {
        let (r, s) = if r <= s { (r, s) } else { (s, r) };
        if s >= self.n || s - r > self.bw {
            return None;
        }
        r.checked_mul(self.bw + 1)?.checked_add(s - r)
    }

    /// Row `r` from its diagonal to the matrix's last column or the band's.
    fn row(&self, r: usize) -> Option<&[f64]> {
        let w = self.bw + 1;
        let from = r.checked_mul(w)?;
        self.a.get(from..from + w.min(self.n.checked_sub(r)?))
    }

    /// Adds `v` at `(r, s)` for `r <= s`; the lower half is the same by symmetry, so callers
    /// adding a whole outer product reach each stored entry once through `r <= s`. The band
    /// cannot hold a `v` other than 0 outside the band or the matrix: the factorisation then
    /// refuses the matrix.
    pub fn add(&mut self, r: usize, s: usize, v: f64) {
        // perf: the test for a value outside costs some 8 instructions an entry
        if r > s {
            self.outside |= (r >= self.n || r - s > self.bw) && v != 0.0;
        } else if let Some(x) = self.index(r, s).and_then(|i| self.a.get_mut(i)) {
            *x += v;
        } else {
            self.outside |= v != 0.0;
        }
    }

    /// The `x` of `A x = b`, by the banded Cholesky factorisation `A = Uᵀ U`.
    ///
    /// # Errors
    ///
    /// As [`Band::factor_rows`] and [`Band::substitute`].
    pub fn solve(self, b: Vec<f64>) -> Result<Vec<f64>> {
        self.factor_rows()?.substitute(b)
    }

    /// [`Band::solve`], its work paid for: `pay` takes the count of products about to be made, by
    /// the sizes alone: before each row of the factor, and before the substitutions. Its error ends
    /// the solve; with none the answer is [`Band::solve`]'s to the bit.
    ///
    /// # Errors
    ///
    /// As [`Band::solve`], and [`SolveError::Halted`] with the error of `pay`.
    pub fn solve_paid(
        self,
        b: Vec<f64>,
        pay: &mut dyn FnMut(u64) -> core::result::Result<(), Halted>,
    ) -> Result<Vec<f64>> {
        let factor = self.factor_rows_paid(pay)?;
        pay(factor.substitution())?;
        factor.substitute(b)
    }

    /// The products of [`Band::substitute`]: twice the entries of the band.
    const fn substitution(&self) -> u64 {
        2 * self.a.len() as u64
    }

    /// The factor `U` of `A = Uᵀ U`, in place, by rows: each update runs over contiguous
    /// entries and subtracts the rows before it in their order.
    ///
    /// # Errors
    ///
    /// [`SolveError::InvalidShape`] where [`Band::add`] got a value outside the band,
    /// [`SolveError::FitSingular`] for a pivot not positive and finite.
    pub fn factor_rows(self) -> Result<Band> {
        self.factor_rows_paid(&mut |_| Ok(()))
    }

    /// [`Band::factor_rows`], asking `go` before each row whether to go on: for a caller with a
    /// stop, as a wide band's factor takes seconds.
    ///
    /// # Errors
    ///
    /// As [`Band::factor_rows`]; [`SolveError::FitSingular`] too where `go` says no, which the
    /// caller tells apart by asking its stop.
    pub fn factor_rows_while(self, mut go: impl FnMut() -> bool) -> Result<Band> {
        let made = self.factor_rows_paid(&mut |_| if go() { Ok(()) } else { Err(Halted::Stopped) });
        made.map_err(|e| match e {
            SolveError::Halted(_) => SolveError::FitSingular,
            e => e,
        })
    }

    /// [`Band::factor_rows`], asking `pay` for the products of each row before it.
    fn factor_rows_paid(
        mut self,
        pay: &mut dyn FnMut(u64) -> core::result::Result<(), Halted>,
    ) -> Result<Band> {
        if self.outside {
            return Err(SolveError::InvalidShape);
        }
        let (n, bw) = (self.n, self.bw);
        let w = bw + 1;
        let mut row = filled(w, 0.0)?;
        for r in 0..n {
            let beside = bw.min(n - 1 - r);
            pay(triangle(beside))?;
            let Some(here) = self.a.get_mut(r * w..r * w + w) else {
                return Err(SolveError::InvalidShape);
            };
            let d = here.first().copied().unwrap_or(0.0);
            if d.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) || !d.is_finite() {
                return Err(SolveError::FitSingular);
            }
            let d = d.sqrt();
            for (k, x) in here.iter_mut().enumerate() {
                *x = if k == 0 { d } else { *x / d };
            }
            row.copy_from_slice(here);
            let end = (r + bw + 1).min(n);
            for s in r + 1..end {
                let us = row.get(s - r).copied().unwrap_or(0.0);
                if us == 0.0 {
                    continue;
                }
                let len = end - s;
                let (Some(dst), Some(src)) = (
                    self.a.get_mut(s * w..s * w + len),
                    row.get(s - r..s - r + len),
                ) else {
                    return Err(SolveError::InvalidShape);
                };
                for (x, y) in dst.iter_mut().zip(src) {
                    *x -= us * y;
                }
            }
        }
        Ok(self)
    }

    /// The `x` of `Uᵀ U x = b`, `self` a factor from [`Band::factor_rows`].
    ///
    /// # Errors
    ///
    /// [`SolveError::InvalidShape`] for a `b` not `n` long, [`SolveError::FitNonFinite`]
    /// for a solution not finite.
    pub fn substitute(&self, mut b: Vec<f64>) -> Result<Vec<f64>> {
        self.substitute_in_place(&mut b)?;
        Ok(b)
    }

    /// [`Band::substitute`] with the solution in the place of `b`, for a caller with one factor
    /// and many right-hand sides. An error leaves `b` with no meaning.
    ///
    /// # Errors
    ///
    /// As [`Band::substitute`].
    pub fn substitute_in_place(&self, b: &mut [f64]) -> Result<()> {
        if b.len() != self.n {
            return Err(SolveError::InvalidShape);
        }
        // Uᵀ y = b: each y is taken off the unknowns below it, so these lose the products in
        // the order of the rows.
        for r in 0..self.n {
            let (Some((d, u)), Some((x, below))) = (
                self.row(r).and_then(<[f64]>::split_first),
                b.get_mut(r..).and_then(<[f64]>::split_first_mut),
            ) else {
                return Err(SolveError::InvalidShape);
            };
            *x /= d;
            for (y, u) in below.iter_mut().zip(u) {
                *y -= u * *x;
            }
        }
        // Then U x = y.
        for r in (0..self.n).rev() {
            let (Some((d, u)), Some((x, below))) = (
                self.row(r).and_then(<[f64]>::split_first),
                b.get_mut(r..).and_then(<[f64]>::split_first_mut),
            ) else {
                return Err(SolveError::InvalidShape);
            };
            *x = below.iter().zip(u).fold(*x, |v, (y, u)| v - u * y) / d;
        }
        if b.iter().any(|x| !x.is_finite()) {
            return Err(SolveError::FitNonFinite);
        }
        Ok(())
    }
}

/// The normal equations' matrix: banded where the band is narrow against the size, dense
/// otherwise, or by patches ([`Normal::blocks`]).
#[derive(Debug)]
pub struct Normal(Storage);

#[derive(Debug)]
enum Storage {
    Band(Band),
    Dense(Dense),
    Blocks(BlockNormal),
}

/// The matrix of a band too wide for [`Band`], every entry stored. It takes the entries that
/// [`Band`] takes, so the storage does not change which matrices have a solution.
#[derive(Debug)]
struct Dense {
    n: usize,
    bw: usize,
    a: Vec<f64>,
    /// Whether [`Normal::add`] got a value outside the band.
    outside: bool,
}

impl Normal {
    /// A zero matrix of `n` unknowns and half-bandwidth `bw`: banded where `4 bw < n` (the
    /// pin's threshold), dense otherwise.
    ///
    /// # Errors
    ///
    /// As [`Band::new`].
    pub fn new(n: usize, bw: usize) -> Result<Normal> {
        dimension(n)?;
        if bw > MAX_COORDINATES {
            return Err(SolveError::InvalidShape);
        }
        Ok(Normal(if 4 * bw < n {
            Storage::Band(Band::new(n, bw)?)
        } else {
            Storage::Dense(Dense {
                n,
                bw,
                a: filled(n * n, 0.0)?,
                outside: false,
            })
        }))
    }

    /// A zero matrix solved by patches: `owner[x]` is the patch that alone holds coordinate
    /// `x`, `None` for a coordinate patches share.
    ///
    /// # Errors
    ///
    /// [`SolveError::TooLarge`] past [`MAX_COORDINATES`], [`SolveError::InvalidShape`] for a
    /// patch number that large.
    pub fn blocks(owner: Vec<Option<usize>>) -> Result<Normal> {
        BlockNormal::new(owner).map(|m| Normal(Storage::Blocks(m)))
    }

    /// Adds `v` at `(r, s)`; callers add both halves of the symmetric matrix. After a `v`
    /// other than 0 outside the matrix or the band of [`Normal::new`], the solve is refused.
    pub fn add(&mut self, r: usize, s: usize, v: f64) {
        match &mut self.0 {
            Storage::Band(b) => b.add(r, s, v),
            Storage::Dense(m) => {
                if r >= m.n || s >= m.n || r.abs_diff(s) > m.bw {
                    m.outside |= v != 0.0;
                } else if let Some(x) = m.a.get_mut(r * m.n + s) {
                    *x += v;
                }
            }
            Storage::Blocks(m) => m.add(r, s, v),
        }
    }

    /// The `x` of `A x = b`.
    ///
    /// # Errors
    ///
    /// [`SolveError`]: a shape that does not agree, a value added outside the band, a matrix
    /// not positive definite, a pivot or a solution not finite, or too many shared unknowns.
    pub fn solve(self, b: Vec<f64>) -> Result<Vec<f64>> {
        self.solve_paid(b, &mut |_| Ok(()))
    }

    /// [`Normal::solve`], its work paid for as by [`Band::solve_paid`]: a dense matrix by its rows
    /// too, and patches by each one's band, each right-hand side of theirs, each row of what they
    /// take off the shared unknowns, and each row of the shared matrix.
    ///
    /// # Errors
    ///
    /// As [`Normal::solve`], and [`SolveError::Halted`] with the error of `pay`.
    pub fn solve_paid(
        self,
        b: Vec<f64>,
        pay: &mut dyn FnMut(u64) -> core::result::Result<(), Halted>,
    ) -> Result<Vec<f64>> {
        match self.0 {
            Storage::Band(m) => m.solve_paid(b, pay),
            Storage::Dense(m) if m.outside => Err(SolveError::InvalidShape),
            Storage::Dense(m) => cholesky(m.a, b, m.n, pay),
            Storage::Blocks(m) => m.solve(&b, pay),
        }
    }
}

/// The normal equations of patches about a centre, solved by blocks: each patch's interior
/// unknowns (coordinates of control points that patch alone holds, coupled to no other
/// patch's) form a banded block, eliminated exactly onto the shared unknowns (the spokes',
/// the centre's, and any a row couples across patches) by their Schur complement, which is
/// solved dense; the interiors then follow by back substitution. Entries are kept sparse
/// until the blocks are known, in ordered maps: the eliminations sum them in that order, so
/// the fill is the same to the last bit on every run.
#[derive(Debug)]
struct BlockNormal {
    /// Each coordinate's patch when only one patch holds its point, else `None`.
    owner: Vec<Option<usize>>,
    entries: BTreeMap<(usize, usize), f64>,
    invalid_shape: bool,
}

/// One patch's factored interior block `A_kk`, with `g = A_kk⁻¹ b_k` and, for each shared
/// column `j` coupled to the patch, `z_j = A_kk⁻¹ A_k,j`.
type SolvedPart = (Band, Vec<f64>, Vec<(usize, Vec<f64>)>);

impl BlockNormal {
    fn new(owner: Vec<Option<usize>>) -> Result<BlockNormal> {
        dimension(owner.len())?;
        if owner.iter().flatten().any(|p| *p >= MAX_COORDINATES) {
            return Err(SolveError::InvalidShape);
        }
        Ok(BlockNormal {
            owner,
            entries: BTreeMap::new(),
            invalid_shape: false,
        })
    }

    fn add(&mut self, r: usize, s: usize, v: f64) {
        if r >= self.owner.len() || s >= self.owner.len() {
            self.invalid_shape |= v != 0.0;
        } else if v != 0.0 {
            *self.entries.entry((r, s)).or_insert(0.0) += v;
        }
    }

    fn solve(
        mut self,
        b: &[f64],
        pay: &mut dyn FnMut(u64) -> core::result::Result<(), Halted>,
    ) -> Result<Vec<f64>> {
        let n = self.owner.len();
        if self.invalid_shape
            || b.len() != n
            || self.entries.keys().any(|(r, c)| *r >= n || *c >= n)
        {
            return Err(SolveError::InvalidShape);
        }
        // A coordinate coupled to another patch's interior is shared too.
        let mut coupled = filled(n, false)?;
        for (r, c) in self.entries.keys() {
            let owners = (
                self.owner.get(*r).copied().flatten(),
                self.owner.get(*c).copied().flatten(),
            );
            if matches!(owners, (Some(a), Some(b)) if a != b) {
                if let Some(mark) = coupled.get_mut(*r) {
                    *mark = true;
                }
                if let Some(mark) = coupled.get_mut(*c) {
                    *mark = true;
                }
            }
        }
        for (owner, coupled) in self.owner.iter_mut().zip(coupled) {
            if coupled {
                *owner = None;
            }
        }
        let shared: Vec<usize> = (0..n)
            .filter(|x| self.owner.get(*x).copied().flatten().is_none())
            .collect();
        if shared.len() > MAX_SHARED_UNKNOWNS {
            return Err(SolveError::SharedLimit {
                given: shared.len(),
            });
        }
        let mut place = filled(n, usize::MAX)?;
        for (i, x) in shared.iter().enumerate() {
            if let Some(slot) = place.get_mut(*x) {
                *slot = i;
            }
        }
        let patches = self
            .owner
            .iter()
            .flatten()
            .copied()
            .max()
            .map_or(0, |m| m + 1);
        let mut interior: Vec<Vec<usize>> = filled(patches, Vec::new())?;
        for (x, o) in self.owner.iter().enumerate() {
            if let Some(list) = o.and_then(|p| interior.get_mut(p)) {
                if let Some(slot) = place.get_mut(x) {
                    *slot = list.len();
                }
                list.push(x);
            }
        }
        let m = shared.len();
        // The shared block, and per patch its block and its coupling to the shared unknowns.
        let mut s_mat = filled(m * m, 0.0)?;
        let mut blocks: Vec<BTreeMap<(usize, usize), f64>> = filled(patches, BTreeMap::new())?;
        let mut couple: Vec<BTreeMap<(usize, usize), f64>> = filled(patches, BTreeMap::new())?;
        for ((r, c), v) in core::mem::take(&mut self.entries) {
            let (or, oc) = (
                self.owner.get(r).copied().flatten(),
                self.owner.get(c).copied().flatten(),
            );
            let (pr, pc) = (
                place.get(r).copied().unwrap_or(0),
                place.get(c).copied().unwrap_or(0),
            );
            match (or, oc) {
                (None, None) => {
                    if let Some(x) = s_mat.get_mut(pr * m + pc) {
                        *x += v;
                    }
                }
                (Some(p), Some(_)) => {
                    if let Some(blk) = blocks.get_mut(p) {
                        *blk.entry((pr, pc)).or_insert(0.0) += v;
                    }
                }
                // An interior row, a shared column (the transposed entry is its mirror).
                (Some(p), None) => {
                    if let Some(cp) = couple.get_mut(p) {
                        *cp.entry((pr, pc)).or_insert(0.0) += v;
                    }
                }
                (None, Some(_)) => {}
            }
        }
        let mut rhs: Vec<f64> = shared
            .iter()
            .map(|x| b.get(*x).copied().unwrap_or(0.0))
            .collect();
        let mut solved_parts: Vec<SolvedPart> = Vec::new();
        for p in 0..patches {
            let ids = interior.get(p).map_or(&[][..], Vec::as_slice);
            let k = ids.len();
            let blk = blocks.get(p).cloned().unwrap_or_default();
            let bw = blk.keys().map(|(r, c)| r.abs_diff(*c)).max().unwrap_or(0);
            let mut band = Band::new(k.max(1), bw)?;
            for (&(r, c), &v) in &blk {
                band.add(r, c, v);
            }
            if k == 0 {
                solved_parts.push((band, Vec::new(), Vec::new()));
                continue;
            }
            let band = band.factor_rows_paid(pay)?;
            // g = A_kk⁻¹ b_k; per shared column j coupled to this patch, z_j = A_kk⁻¹ A_k,j.
            let bk: Vec<f64> = ids
                .iter()
                .map(|x| b.get(*x).copied().unwrap_or(0.0))
                .collect();
            pay(band.substitution())?;
            let g = band.substitute(bk)?;
            let mut columns: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
            for (&(r, j), &v) in couple.get(p).into_iter().flatten() {
                if let std::collections::btree_map::Entry::Vacant(entry) = columns.entry(j) {
                    entry.insert(filled(k, 0.0)?);
                }
                if let Some(cell) = columns.get_mut(&j).and_then(|col| col.get_mut(r)) {
                    *cell += v;
                }
            }
            let mut z: Vec<(usize, Vec<f64>)> = Vec::new();
            for (j, col) in columns {
                pay(band.substitution())?;
                z.push((j, band.substitute(col)?));
            }
            // S -= A_Bk Z, rhs -= A_Bk g, A_Bk the transpose of the coupling.
            let coupling = couple.get(p).cloned().unwrap_or_default();
            let mut by_column: BTreeMap<usize, Vec<(usize, f64)>> = BTreeMap::new();
            for (&(r, j), &v) in &coupling {
                by_column.entry(j).or_default().push((r, v));
            }
            for (i, entries) in &by_column {
                pay((entries.len() * (z.len() + 1)) as u64)?;
                let dot = |w: &[f64]| {
                    entries
                        .iter()
                        .map(|(r, v)| v * w.get(*r).copied().unwrap_or(0.0))
                        .sum::<f64>()
                };
                if let Some(x) = rhs.get_mut(*i) {
                    *x -= dot(&g);
                }
                for (j, zj) in &z {
                    if let Some(x) = s_mat.get_mut(i * m + j) {
                        *x -= dot(zj);
                    }
                }
            }
            solved_parts.push((band, g, z));
        }
        let xs = if m > 0 {
            cholesky(s_mat, rhs, m, pay)?
        } else {
            Vec::new()
        };
        let mut x = filled(n, 0.0)?;
        for (i, id) in shared.iter().enumerate() {
            if let Some(slot) = x.get_mut(*id) {
                *slot = xs.get(i).copied().unwrap_or(0.0);
            }
        }
        for (p, (_, g, z)) in solved_parts.iter().enumerate() {
            let ids = interior.get(p).map_or(&[][..], Vec::as_slice);
            for (r, id) in ids.iter().enumerate() {
                pay(z.len() as u64)?;
                let mut v = g.get(r).copied().unwrap_or(0.0);
                for (j, zj) in z {
                    v -= zj.get(r).copied().unwrap_or(0.0) * xs.get(*j).copied().unwrap_or(0.0);
                }
                if let Some(slot) = x.get_mut(*id) {
                    *slot = v;
                }
            }
        }
        if x.iter().any(|v| !v.is_finite()) {
            return Err(SolveError::BlocksNonFinite);
        }
        Ok(x)
    }
}

/// The products of a row of a Cholesky factor with `k` entries beside its diagonal: the sum of 2 to
/// `k + 1`. No `k` is past [`MAX_COORDINATES`], so this is no count past a `usize`, nor is any other
/// here.
const fn triangle(k: usize) -> u64 {
    (k * (k + 3) / 2) as u64
}

/// The `x` of the symmetric positive definite `a x = b`, dense, `n` by `n`, each row of its factor
/// and the substitutions paid for before they are made.
fn cholesky(
    mut a: Vec<f64>,
    mut b: Vec<f64>,
    n: usize,
    pay: &mut dyn FnMut(u64) -> core::result::Result<(), Halted>,
) -> Result<Vec<f64>> {
    dimension(n)?;
    if a.len() != n * n || b.len() != n {
        return Err(SolveError::InvalidShape);
    }
    for i in 0..n {
        pay(triangle(i))?;
        cholesky_row(&mut a, n, i).map_err(|e| match e {
            CholeskyError::Shape { .. } => SolveError::InvalidShape,
            CholeskyError::NotDefinite { .. } => SolveError::PatchSingular,
        })?;
    }
    pay((n * (n + 1)) as u64)?;
    let at = |a: &[f64], r: usize, c: usize| a.get(r * n + c).copied().unwrap_or(0.0);
    for r in 0..n {
        let mut v = b.get(r).copied().unwrap_or(0.0);
        for k in 0..r {
            v -= at(&a, r, k) * b.get(k).copied().unwrap_or(0.0);
        }
        if let Some(x) = b.get_mut(r) {
            *x = v / at(&a, r, r);
        }
    }
    for r in (0..n).rev() {
        let mut v = b.get(r).copied().unwrap_or(0.0);
        for k in r + 1..n {
            v -= at(&a, k, r) * b.get(k).copied().unwrap_or(0.0);
        }
        if let Some(x) = b.get_mut(r) {
            *x = v / at(&a, r, r);
        }
    }
    if b.iter().any(|x| !x.is_finite()) {
        return Err(SolveError::PatchNonFinite);
    }
    Ok(b)
}

/// Why the ordered solve refused (the pin's `LinearSolveFailure`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SolveError {
    /// The storage could not be allocated.
    Allocation,
    /// The patches' back substitution is not finite.
    BlocksNonFinite,
    /// The banded solve is not finite.
    FitNonFinite,
    /// The banded matrix has a pivot that is not positive and finite.
    FitSingular,
    /// What pays for the solve ended it ([`Band::solve_paid`]): it says nothing of the system.
    Halted(Halted),
    /// The sizes or owners given do not agree, or an entry lies outside the matrix or its band.
    InvalidShape,
    /// The dense solve is not finite.
    PatchNonFinite,
    /// The dense matrix has a pivot that is not positive and finite.
    PatchSingular,
    /// More coordinates are shared than [`MAX_SHARED_UNKNOWNS`].
    SharedLimit {
        /// The shared coordinates.
        given: usize,
    },
    /// A size past [`MAX_COORDINATES`].
    TooLarge,
}

impl SolveError {
    /// The cause's kind (research 62 §10): an allocation not had is `Exhausted`, a solve that was
    /// ended has its payer's, the rest a refused request.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Allocation => ErrorKind::Exhausted,
            Self::Halted(x) => x.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Allocation => "ordered_solve_allocation",
            Self::BlocksNonFinite => "ordered_solve_blocks_not_finite",
            Self::FitNonFinite => "ordered_solve_fit_not_finite",
            Self::FitSingular => "ordered_solve_fit_singular",
            Self::Halted(x) => x.name(),
            Self::InvalidShape => "ordered_solve_shape",
            Self::PatchNonFinite => "ordered_solve_patch_not_finite",
            Self::PatchSingular => "ordered_solve_patch_singular",
            Self::SharedLimit { .. } => "ordered_solve_shared_limit",
            Self::TooLarge => "ordered_solve_too_large",
        }
    }
}

impl fmt::Display for SolveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Allocation => f.write_str("the ordered solve storage cannot be allocated"),
            Self::BlocksNonFinite => f.write_str("the patches' equations have no finite solution"),
            Self::FitNonFinite => f.write_str("the fit is not finite"),
            Self::FitSingular => f.write_str("the fit's equations are singular"),
            Self::Halted(x) => write!(f, "{x} in an ordered solve"),
            Self::InvalidShape => f.write_str("the solve's sizes do not agree"),
            Self::PatchNonFinite => f.write_str("the dense patch is not finite"),
            Self::PatchSingular => f.write_str("the dense patch's equations are singular"),
            Self::SharedLimit { given } => write!(
                f,
                "{given} shared coordinates, more than the {MAX_SHARED_UNKNOWNS} the solve holds"
            ),
            Self::TooLarge => write!(f, "more than {MAX_COORDINATES} unknowns"),
        }
    }
}

impl std::error::Error for SolveError {}

impl From<Halted> for SolveError {
    fn from(e: Halted) -> Self {
        Self::Halted(e)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A positive definite `n` by `n` system in each form, and the products of its solve, counted
    /// here loop by loop: a band of half-width 5, the whole matrix, and two patches that share the
    /// last coordinates.
    fn systems(n: usize) -> Vec<(Normal, u64)> {
        let bw = 5;
        // a row of a factor with `k` entries beside its diagonal
        let row = |k: usize| k + (1..=k).sum::<usize>();
        let band = |n: usize, bw: usize| (0..n).map(|r| row(bw.min(n - 1 - r))).sum::<usize>();
        let shared = 4;
        let inside = (n - shared) / 2;
        let owner = (0..n).map(|x| (x < 2 * inside).then_some(x / inside));
        // a patch: its factor, the two substitutions of 1 + 4 right-hand sides, its four rows
        // (2 entries each) against them, and the back substitution
        let patch =
            band(inside, 1) + 5 * 2 * 2 * inside + shared * 2 * (1 + shared) + inside * shared;
        let whole = |m: usize| (0..m).map(row).sum::<usize>() + m * (m + 1);
        let forms = [
            (Normal::new(n, bw), band(n, bw) + 2 * n * (bw + 1)),
            (Normal::new(n, n - 1), whole(n)),
            (Normal::blocks(owner.collect()), 2 * patch + whole(shared)),
        ];
        forms
            .into_iter()
            .enumerate()
            .map(|(form, (normal, count))| {
                let mut normal = normal.expect("a matrix");
                for r in 0..n {
                    normal.add(r, r, 20.0 + r as f64);
                    for s in 0..r {
                        let holds = if form == 2 && r >= 2 * inside {
                            // a shared one holds two of each patch, and the other shared ones
                            s >= 2 * inside || s % inside < 2
                        } else if form == 2 {
                            r - s == 1 && r % inside != 0
                        } else {
                            r - s <= bw
                        };
                        if holds {
                            let v = 1.0 / (1 + r + s) as f64;
                            normal.add(r, s, v);
                            normal.add(s, r, v);
                        }
                    }
                }
                (normal, count as u64)
            })
            .collect()
    }

    /// Each form asks for the products of its solve, no more and no fewer, and comes to the same
    /// bits. An error of the payer ends the solve at that charge, whichever it is.
    #[test]
    fn a_solve_asks_for_its_products_before_it_makes_them() {
        use crate::budget::{Exhausted, Halted};
        let n = 24;
        let rhs: Vec<f64> = (0..n).map(|i| 1.0 - i as f64 / 7.0).collect();
        let free: Vec<_> = systems(n)
            .into_iter()
            .map(|(m, _)| m.solve(rhs.clone()).expect("solved"))
            .collect();
        for (form, want) in free.iter().enumerate() {
            let run = |at: usize, why: Halted| {
                let (normal, count) = systems(n).swap_remove(form);
                let (mut asked, mut calls) = (0, 0);
                let out = normal.solve_paid(rhs.clone(), &mut |products| {
                    calls += 1;
                    asked += products;
                    if calls == at { Err(why) } else { Ok(()) }
                });
                (out, asked, calls, count)
            };
            let (out, asked, calls, count) = run(0, Halted::Stopped);
            assert_eq!(out.as_ref(), Ok(want), "{form}");
            assert_eq!(asked, count, "{form}");
            assert!(calls > n, "{form}: {calls}");
            for why in [Halted::Stopped, Halted::Exhausted(Exhausted { limit: 3 })] {
                for at in 1..=calls {
                    let (out, _, made, _) = run(at, why);
                    assert_eq!((out, made), (Err(SolveError::Halted(why)), at), "{form}");
                }
            }
        }
        let out = SolveError::Halted(Halted::Exhausted(Exhausted { limit: 3 }));
        assert_eq!(
            (out.kind(), out.name()),
            (ErrorKind::Exhausted, "budget_exhausted")
        );
        assert_eq!(
            SolveError::from(Halted::Stopped).kind(),
            ErrorKind::Cancelled
        );
    }

    /// The pin's `ordered_fill_band_and_dense_solve_the_analytic_tridiagonal_system`.
    #[test]
    fn band_and_dense_solve_the_analytic_tridiagonal_system() {
        // A has diagonal 4 and adjacent entries -1. x_i = i + 1 gives
        // b = (2, 4, ..., 14, 25) for eight scalar coordinates.
        let rhs = vec![2., 4., 6., 8., 10., 12., 14., 25.];
        let mut left = Band::new(8, 1).expect("a band");
        let mut right = Normal::new(8, 1).expect("a band");
        let mut dense = Normal::new(8, 7).expect("dense");
        for r in 0usize..8 {
            for s in 0usize..8 {
                let value = if r == s {
                    4.
                } else if r.abs_diff(s) == 1 {
                    -1.
                } else {
                    0.
                };
                left.add(r, s, value);
                right.add(r, s, value);
                dense.add(r, s, value);
            }
        }
        for actual in [
            left.solve(rhs.clone()).expect("solved"),
            right.solve(rhs.clone()).expect("solved"),
            dense.solve(rhs).expect("solved"),
        ] {
            for (i, value) in actual.into_iter().enumerate() {
                assert!((value - (i + 1) as f64).abs() < 1e-12);
            }
        }
    }

    /// One factor solves for each right-hand side in its place, as [`Band::substitute`] does to
    /// the bit, in bands from the diagonal alone to the whole matrix.
    #[test]
    fn one_factor_solves_many_right_sides_in_place() {
        let mut rng = scx_base::Rng::new(0x5ca1_ab1e);
        let mut next = || rng.next_signed_unit();
        for (n, bw) in [(1usize, 0usize), (1, 3), (9, 0), (9, 2), (9, 8), (40, 5)] {
            // Diagonally dominant, so positive definite.
            let mut full = vec![vec![0.0; n]; n];
            let mut band = Band::new(n, bw).expect("a band");
            for r in 0..n {
                for s in r..n.min(r + bw + 1) {
                    let v = if r == s {
                        2.0 * (bw + 1) as f64
                    } else {
                        next()
                    };
                    full[r][s] = v;
                    full[s][r] = v;
                    band.add(r, s, v);
                }
            }
            let factor = band.factor_rows().expect("positive definite");
            for _ in 0..3 {
                let want: Vec<f64> = (0..n).map(|_| next()).collect();
                let right: Vec<f64> = full
                    .iter()
                    .map(|row| row.iter().zip(&want).map(|(a, x)| a * x).sum())
                    .collect();
                let mut x = right.clone();
                assert_eq!(factor.substitute_in_place(&mut x), Ok(()));
                for (x, want) in x.iter().zip(&want) {
                    assert!((x - want).abs() < 1e-14 * n as f64, "{n} {bw}: {x} {want}");
                }
                assert_eq!(factor.substitute(right), Ok(x));
            }
            for wrong in [n - 1, n + 1] {
                assert_eq!(
                    factor.substitute_in_place(&mut vec![1.0; wrong]),
                    Err(SolveError::InvalidShape)
                );
            }
            let mut lost = vec![1.0; n];
            lost[0] = f64::INFINITY;
            assert_eq!(
                factor.substitute_in_place(&mut lost),
                Err(SolveError::FitNonFinite)
            );
        }
    }

    /// The pin's
    /// `ordered_fill_schur_elimination_and_cross_patch_promotion_preserve_known_solution`.
    #[test]
    fn schur_elimination_and_cross_patch_promotion_preserve_known_solution() {
        // The two interiors meet at shared coordinate 2. Coupling coordinates 1 and 3
        // promotes both into the dense Schur block.
        for cross in [false, true] {
            let mut matrix =
                Normal::blocks(vec![Some(0), Some(0), None, Some(1), Some(1)]).expect("blocks");
            for r in 0usize..5 {
                for s in 0usize..5 {
                    let value = if r == s {
                        4.
                    } else if r.abs_diff(s) == 1 {
                        -1.
                    } else if cross && matches!((r, s), (1, 3) | (3, 1)) {
                        0.25
                    } else {
                        0.
                    };
                    matrix.add(r, s, value);
                }
            }
            let rhs = if cross {
                vec![6., -8.75, 1., 12., -7.]
            } else {
                vec![6., -9.5, 1., 12.5, -7.]
            };
            let actual = matrix.solve(rhs).expect("solved");
            for (value, want) in actual.into_iter().zip([1., -2., 0.5, 3., -1.]) {
                assert!((value - want).abs() < 1e-12);
            }
        }
        let mut no_shared = Normal::blocks(vec![Some(0), Some(0)]).expect("blocks");
        no_shared.add(0, 0, 2.);
        no_shared.add(1, 1, 4.);
        for (value, want) in no_shared
            .solve(vec![6., -8.])
            .expect("solved")
            .into_iter()
            .zip([3., -2.])
        {
            assert!((value - want).abs() < 1e-12);
        }
    }

    /// The pin's
    /// `ordered_fill_refuses_hostile_dimensions_shapes_and_singular_systems_with_standard_errors`.
    #[test]
    fn refuses_hostile_dimensions_shapes_and_singular_systems() {
        use SolveError as F;
        assert_eq!(Band::new(usize::MAX, 0).err(), Some(F::TooLarge));
        assert_eq!(Band::new(1, usize::MAX).err(), Some(F::InvalidShape));
        assert_eq!(
            Normal::blocks(vec![Some(usize::MAX)])
                .err()
                .map(|e| e.kind()),
            Some(ErrorKind::Refused)
        );
        assert!(matches!(
            Normal::blocks(vec![Some(usize::MAX)]),
            Err(F::InvalidShape)
        ));
        assert_eq!(
            Band::new(1, 0).expect("a band").solve(vec![0.]),
            Err(F::FitSingular)
        );
        assert_eq!(
            Normal::new(2, 1).expect("dense").solve(vec![0., 0.]),
            Err(F::PatchSingular)
        );
        let mut band = Band::new(1, 0).expect("a band");
        band.add(0, 0, 1.);
        assert_eq!(band.clone().solve(vec![]), Err(F::InvalidShape));
        assert_eq!(band.solve(vec![f64::NAN]), Err(F::FitNonFinite));
        let mut dense = Normal::new(1, 1).expect("dense");
        dense.add(0, 0, 1.);
        assert_eq!(dense.solve(vec![f64::NAN]), Err(F::PatchNonFinite));
        let mut blocks = Normal::blocks(vec![None]).expect("blocks");
        blocks.add(usize::MAX, 0, 1.);
        assert_eq!(blocks.solve(vec![0.]), Err(F::InvalidShape));
        let count = MAX_SHARED_UNKNOWNS + 1;
        assert_eq!(
            Normal::blocks(vec![None; count])
                .expect("blocks")
                .solve(vec![0.; count]),
            Err(F::SharedLimit { given: count })
        );
        let mut band = Band::new(1, 0).expect("a band");
        band.add(0, 0, 4.);
        assert_eq!(band.clone().solve(vec![4.]), Ok(vec![1.]));
        // Not the pin's: it lost an entry outside the matrix and gave 1.
        band.add(usize::MAX, usize::MAX, 1.);
        assert_eq!(band.solve(vec![4.]), Err(F::InvalidShape));
    }

    /// An entry outside the band is an error in the band form (`n = 5`) and in the dense form
    /// (`n = 4`), on either side of the diagonal. A zero there changes nothing.
    #[test]
    fn an_entry_outside_the_band_is_an_error_in_the_two_forms() {
        for n in [4usize, 5] {
            let solve = |entries: &[(usize, usize, f64)]| {
                let mut normal = Normal::new(n, 1).expect("a matrix");
                for i in 0..n {
                    normal.add(i, i, 4.);
                }
                for &(r, s, v) in entries {
                    normal.add(r, s, v);
                }
                normal.solve(vec![1.; n])
            };
            assert_eq!(solve(&[]), Ok(vec![0.25; n]));
            assert_eq!(solve(&[(0, 2, 0.), (2, 0, 0.)]), Ok(vec![0.25; n]));
            for lost in [(0, 2, 1.), (2, 0, 1.), (0, n, 1.), (n, n, 1.)] {
                assert_eq!(
                    solve(&[lost]),
                    Err(SolveError::InvalidShape),
                    "{n} {lost:?}"
                );
            }
        }
    }

    /// The same in the form by patches: an entry outside the matrix is an error, and a zero there
    /// changes nothing.
    #[test]
    fn an_entry_outside_the_matrix_is_an_error_in_the_form_by_patches() {
        for owner in [vec![Some(0)], vec![None]] {
            let solve = |r: usize, s: usize, v: f64| {
                let mut normal = Normal::blocks(owner.clone()).expect("blocks");
                normal.add(0, 0, 4.);
                normal.add(r, s, v);
                normal.solve(vec![1.])
            };
            for (r, s) in [(0, 1), (1, 0), (1, 1), (usize::MAX, usize::MAX)] {
                assert_eq!(solve(r, s, 0.), Ok(vec![0.25]), "{r} {s}");
                assert_eq!(solve(r, s, -0.), Ok(vec![0.25]), "{r} {s}");
                for lost in [1., f64::NAN] {
                    assert_eq!(solve(r, s, lost), Err(SolveError::InvalidShape), "{r} {s}");
                }
            }
        }
    }

    /// A pivot that is not finite is an error in each form.
    #[test]
    fn an_infinite_pivot_is_an_error_in_each_form() {
        use SolveError as F;
        let solve = |normal: Result<Normal>| {
            let mut normal = normal.expect("a matrix");
            normal.add(0, 0, f64::INFINITY);
            normal.solve(vec![1.])
        };
        assert_eq!(solve(Normal::new(1, 0)), Err(F::FitSingular));
        assert_eq!(solve(Normal::new(1, 1)), Err(F::PatchSingular));
        assert_eq!(solve(Normal::blocks(vec![Some(0)])), Err(F::FitSingular));
        assert_eq!(solve(Normal::blocks(vec![None])), Err(F::PatchSingular));
    }
}
