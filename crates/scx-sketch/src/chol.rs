// Written for solidcorex. Apache-2.0.
//! Cholesky factorisation of the solve's damped normal matrix `JᵀJ + μI`, dense and sparse.
//!
//! The matrix is symmetric and, for `μ > 0`, positive definite, so no pivoting is needed. A
//! pivot that is not a positive finite number (rounding lost the definiteness) fails the
//! factorisation, and the solve treats it as a rejected step (it raises `μ`).
//!
//! - [`Dense`]: the lower triangle row by row ([`cholesky_factor`]), `n²` storage, `n³/6`
//!   multiply-adds.
//! - [`Pattern`]: the factor's structure in a minimum-degree order, worked out once per solve
//!   from the variables each constraint reads; every factorisation runs on that structure
//!   only. Ties in the degree go to the lower index, so the order (and every bit after it)
//!   is a function of the system alone.
//!
//! Both sum each entry in the same order on every run; neither depends on time, threads or
//! hashing.

use std::collections::BTreeSet;

use scx_num::dense::{CholeskyError, cholesky_factor};

/// A dense symmetric matrix's lower triangle, row-major `n × n` (the upper part unused).
#[derive(Debug, Clone)]
pub(crate) struct Dense {
    n: usize,
    a: Vec<f64>,
    l: Vec<f64>,
}

impl Dense {
    pub(crate) fn new(n: usize) -> Self {
        Self {
            n,
            a: vec![0.0; n * n],
            l: vec![0.0; n * n],
        }
    }

    pub(crate) fn clear(&mut self) {
        self.a.fill(0.0);
    }

    /// Adds `v` to entry `(i, j)`, `i >= j`.
    pub(crate) fn add(&mut self, i: usize, j: usize, v: f64) {
        debug_assert!(i >= j);
        if let Some(e) = self.a.get_mut(i * self.n + j) {
            *e += v;
        }
    }

    /// The trace of the matrix.
    pub(crate) fn trace(&self) -> f64 {
        self.a.iter().step_by(self.n + 1).sum()
    }

    /// Factors `A + μI` and solves `(A + μI) x = b`. `None` when a pivot is not positive and
    /// finite.
    pub(crate) fn solve(&mut self, mu: f64, b: &[f64]) -> Option<Vec<f64>> {
        let n = self.n;
        self.l.copy_from_slice(&self.a);
        for d in self.l.iter_mut().step_by(n + 1) {
            *d += mu;
        }
        if let Err(e) = cholesky_factor(&mut self.l, n) {
            // `l` is `n` by `n` from [`Self::new`] on, so the error is a pivot's
            debug_assert!(matches!(e, CholeskyError::NotDefinite { .. }), "{e}");
            return None;
        }
        let mut y = b.to_vec();
        // L y = b.
        for i in 0..n {
            let row = self.l.get(i * n..i * n + i + 1)?;
            let (head, d) = row.split_at(i);
            let s = head.iter().zip(&y).fold(*y.get(i)?, |s, (a, b)| s - a * b);
            *y.get_mut(i)? = s / d.first()?;
        }
        // Lᵀ x = y, by columns of Lᵀ: the rows of L lie together.
        for i in (0..n).rev() {
            let d = *self.l.get(i * n + i)?;
            let xi = *y.get(i)? / d;
            *y.get_mut(i)? = xi;
            let row = self.l.get(i * n..i * n + i)?;
            for (yk, a) in y.iter_mut().zip(row) {
                *yk -= a * xi;
            }
        }
        Some(y)
    }
}

/// The structure of a sparse symmetric matrix's Cholesky factor in a fill-reducing order,
/// with the values of the matrix and its factor on that structure.
#[derive(Debug, Clone)]
pub(crate) struct Pattern {
    /// `perm[k]`: the column eliminated `k`-th. `inv[c]`: where column `c` is eliminated.
    perm: Vec<usize>,
    inv: Vec<usize>,
    /// Column `k` (elimination order) occupies `start[k]..start[k + 1]` of `rows` and the
    /// values: the diagonal first, then the rows below it, ascending.
    start: Vec<usize>,
    rows: Vec<usize>,
    /// Per column `k`: the earlier columns `j` with an entry in row `k`, ascending, and the
    /// entry's place.
    left: Vec<Vec<(usize, usize)>>,
    a: Vec<f64>,
    l: Vec<f64>,
    work: Vec<f64>,
}

impl Pattern {
    /// The factor's structure for an `n × n` matrix whose off-diagonal entries are at most
    /// where two columns share a group (the columns one constraint reads). Greedy minimum
    /// degree on the exact elimination graph, ties to the lower index.
    pub(crate) fn new(n: usize, groups: &[Vec<usize>]) -> Self {
        let mut adj: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); n];
        for g in groups {
            for (k, &a) in g.iter().enumerate() {
                for &b in g.iter().skip(k + 1) {
                    if a != b {
                        if let Some(s) = adj.get_mut(a) {
                            s.insert(b);
                        }
                        if let Some(s) = adj.get_mut(b) {
                            s.insert(a);
                        }
                    }
                }
            }
        }
        let mut done = vec![false; n];
        let mut perm = Vec::with_capacity(n);
        let mut cols: Vec<Vec<usize>> = Vec::with_capacity(n);
        let mut by_degree: BTreeSet<(usize, usize)> =
            adj.iter().enumerate().map(|(v, s)| (s.len(), v)).collect();
        while let Some((d, v)) = by_degree.pop_first() {
            if done.get(v).copied().unwrap_or(true) || adj.get(v).map(BTreeSet::len) != Some(d) {
                continue;
            }
            if let Some(f) = done.get_mut(v) {
                *f = true;
            }
            let nb: Vec<usize> = adj
                .get_mut(v)
                .map_or_default(core::mem::take)
                .into_iter()
                .collect();
            for &a in &nb {
                let Some(s) = adj.get_mut(a) else { continue };
                let before = s.len();
                s.remove(&v);
                for &b in &nb {
                    if b != a {
                        s.insert(b);
                    }
                }
                if s.len() != before {
                    by_degree.insert((s.len(), a));
                }
            }
            perm.push(v);
            cols.push(nb);
        }
        let mut inv = vec![0; n];
        for (k, &c) in perm.iter().enumerate() {
            if let Some(e) = inv.get_mut(c) {
                *e = k;
            }
        }
        let mut start = Vec::with_capacity(n + 1);
        let mut rows = Vec::new();
        let mut left: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
        for (k, nb) in cols.iter().enumerate() {
            start.push(rows.len());
            rows.push(k);
            let mut below: Vec<usize> = nb.iter().filter_map(|&c| inv.get(c).copied()).collect();
            below.sort_unstable();
            for r in below {
                if let Some(lr) = left.get_mut(r) {
                    lr.push((k, rows.len()));
                }
                rows.push(r);
            }
        }
        start.push(rows.len());
        let size = rows.len();
        Self {
            perm,
            inv,
            start,
            rows,
            left,
            a: vec![0.0; size],
            l: vec![0.0; size],
            work: vec![0.0; n],
        }
    }

    /// The entries stored in the factor (its fill), the diagonal included.
    pub(crate) fn fill(&self) -> usize {
        self.rows.len()
    }

    /// The multiply-adds of one factorisation: the sum over columns of the squared count
    /// below the diagonal.
    pub(crate) fn flops(&self) -> usize {
        self.start
            .windows(2)
            .map(|w| match w {
                [a, b] => {
                    let c = b - a - 1;
                    c * c
                }
                _ => 0,
            })
            .sum()
    }

    /// The place of entry `(i, j)` (original columns) in the values, when the structure
    /// holds it.
    pub(crate) fn slot(&self, i: usize, j: usize) -> Option<usize> {
        let (pi, pj) = (*self.inv.get(i)?, *self.inv.get(j)?);
        let (r, c) = if pi >= pj { (pi, pj) } else { (pj, pi) };
        let (s, e) = (*self.start.get(c)?, *self.start.get(c + 1)?);
        let col = self.rows.get(s..e)?;
        col.binary_search(&r).ok().map(|k| s + k)
    }

    pub(crate) fn clear(&mut self) {
        self.a.fill(0.0);
    }

    pub(crate) fn add(&mut self, slot: usize, v: f64) {
        if let Some(e) = self.a.get_mut(slot) {
            *e += v;
        }
    }

    /// The trace of the matrix.
    pub(crate) fn trace(&self) -> f64 {
        self.start
            .iter()
            .take(self.perm.len())
            .filter_map(|&s| self.a.get(s))
            .sum()
    }

    /// Factors `A + μI` on the structure (left-looking) and solves `(A + μI) x = b`. `None`
    /// when a pivot is not positive and finite.
    pub(crate) fn solve(&mut self, mu: f64, b: &[f64]) -> Option<Vec<f64>> {
        let n = self.perm.len();
        for k in 0..n {
            let (s, e) = (*self.start.get(k)?, *self.start.get(k + 1)?);
            for p in s..e {
                *self.work.get_mut(*self.rows.get(p)?)? = *self.a.get(p)?;
            }
            for &(j, at) in self.left.get(k)? {
                let ljk = *self.l.get(at)?;
                let end = *self.start.get(j + 1)?;
                for p in at..end {
                    let r = *self.rows.get(p)?;
                    *self.work.get_mut(r)? -= self.l.get(p)? * ljk;
                }
            }
            let d = *self.work.get(k)? + mu;
            if !(d > 0.0 && d.is_finite()) {
                for p in s..e {
                    *self.work.get_mut(*self.rows.get(p)?)? = 0.0;
                }
                return None;
            }
            let d = d.sqrt();
            *self.l.get_mut(s)? = d;
            *self.work.get_mut(k)? = 0.0;
            for p in s + 1..e {
                let r = *self.rows.get(p)?;
                let w = self.work.get_mut(r)?;
                *self.l.get_mut(p)? = *w / d;
                *w = 0.0;
            }
        }
        // y = P b; L y' = y; Lᵀ z = y'; x = Pᵀ z.
        let mut y: Vec<f64> = self
            .perm
            .iter()
            .map(|&c| b.get(c).copied())
            .collect::<Option<_>>()?;
        for k in 0..n {
            let (s, e) = (*self.start.get(k)?, *self.start.get(k + 1)?);
            let yk = *y.get(k)? / self.l.get(s)?;
            *y.get_mut(k)? = yk;
            for p in s + 1..e {
                *y.get_mut(*self.rows.get(p)?)? -= self.l.get(p)? * yk;
            }
        }
        for k in (0..n).rev() {
            let (s, e) = (*self.start.get(k)?, *self.start.get(k + 1)?);
            let mut t = *y.get(k)?;
            for p in s + 1..e {
                t -= self.l.get(p)? * y.get(*self.rows.get(p)?)?;
            }
            *y.get_mut(k)? = t / self.l.get(s)?;
        }
        let mut x = vec![0.0; n];
        for (k, &c) in self.perm.iter().enumerate() {
            *x.get_mut(c)? = *y.get(k)?;
        }
        Some(x)
    }
}

#[cfg(test)]
#[allow(clippy::indexing_slicing, clippy::unwrap_used)]
mod tests {
    use super::*;

    /// A random SPD system on a chain-and-cross structure, solved both ways.
    #[test]
    fn sparse_and_dense_agree() {
        let n = 30;
        let groups: Vec<Vec<usize>> = (0..n - 1)
            .map(|i| vec![i, i + 1])
            .chain([vec![0, 15, 29], vec![3, 20]])
            .collect();
        let mut dense = Dense::new(n);
        let mut sparse = Pattern::new(n, &groups);
        let mut seed = 7u64;
        let mut rnd = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 11) as f64) / ((1u64 << 53) as f64) - 0.5
        };
        for g in &groups {
            let w: Vec<f64> = g.iter().map(|_| rnd()).collect();
            for (a, &i) in g.iter().enumerate() {
                for (b, &j) in g.iter().enumerate() {
                    if i >= j {
                        dense.add(i, j, w[a] * w[b]);
                        sparse.add(sparse.slot(i, j).unwrap(), w[a] * w[b]);
                    }
                }
            }
        }
        assert!((dense.trace() - sparse.trace()).abs() <= 1e-12 * dense.trace());
        let b: Vec<f64> = (0..n).map(|_| rnd()).collect();
        let xd = dense.solve(0.25, &b).unwrap();
        let xs = sparse.solve(0.25, &b).unwrap();
        for (p, q) in xd.iter().zip(&xs) {
            assert!((p - q).abs() <= 1e-12 * (1.0 + p.abs()), "{p} {q}");
        }
        // The chain eliminates with no fill beyond its own entries and the two extra groups'.
        assert!(sparse.fill() < 3 * n + 10, "fill {}", sparse.fill());
    }

    #[test]
    fn an_indefinite_matrix_is_refused() {
        let mut d = Dense::new(2);
        d.add(0, 0, 1.0);
        d.add(1, 0, 2.0);
        d.add(1, 1, 1.0);
        assert!(d.solve(0.0, &[1.0, 1.0]).is_none());
        let mut s = Pattern::new(2, &[vec![0, 1]]);
        for (i, j, v) in [(0, 0, 1.0), (1, 0, 2.0), (1, 1, 1.0)] {
            s.add(s.slot(i, j).unwrap(), v);
        }
        assert!(s.solve(0.0, &[1.0, 1.0]).is_none());
        // And the refusal leaves the scratch clean: a definite shift then solves.
        let x = s.solve(4.0, &[1.0, 1.0]).unwrap();
        assert!((x[0] - 1.0 / 7.0).abs() < 1e-15 && (x[1] - 1.0 / 7.0).abs() < 1e-15);
    }
}
