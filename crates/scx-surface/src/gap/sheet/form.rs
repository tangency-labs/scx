// Written for solidcorex. Apache-2.0.
//! Polynomials of two parameters as the blocks of a gap multiply them (row `PF9336`).
//!
//! A form over `[0, 1]^2` is held by its Bernstein coefficients each times its binomials,
//! `c_ij C(m, i) C(n, j)`: a product is then the plain convolution, and where two forms of one degree
//! are divided coefficient by coefficient the binomials cancel, so none is divided out on the way
//! ([`super::super::compose`] holds a curve's the same way). Both bounds a form carries are of its
//! Bernstein coefficients. By Vandermonde's identity the binomials of the terms of one coefficient
//! of a product add to that coefficient's own, so there the bounds multiply as numbers do.

use scx_algo::bernstein::{Bounded, binomial};
use scx_num::certified::gamma;

/// `x`, of at most eight sums and products of nonnegative numbers, raised past their rounding.
pub(super) fn raised(x: f64) -> f64 {
    x * (1.0 + gamma(16)) + f64::MIN_POSITIVE
}

/// A form of degrees `(du, dv)`, its coefficients row by row along `u`.
#[derive(Clone, Debug)]
pub(super) struct Form {
    du: usize,
    dv: usize,
    c: Vec<f64>,
    /// The largest a Bernstein coefficient is, computed or exact.
    most: f64,
    /// The farthest a computed one is from the exact one.
    err: f64,
}

/// `C(du, i) C(dv, j)` for each coefficient, row by row.
pub(super) fn binomials(du: usize, dv: usize) -> impl Iterator<Item = f64> {
    (0..=du).flat_map(move |i| (0..=dv).map(move |j| binomial(du, i) * binomial(dv, j)))
}

impl Form {
    pub(super) fn one() -> Self {
        Self {
            du: 0,
            dv: 0,
            c: vec![1.0],
            most: 1.0,
            err: 0.0,
        }
    }

    pub(super) fn of(f: &Bounded) -> Self {
        let (du, dv) = f.f.degrees();
        let most = f.f.max_abs_coefficient();
        let c = f.f.coefficients().iter().zip(binomials(du, dv));
        Self {
            du,
            dv,
            c: c.map(|(x, b)| x * b).collect(),
            most: raised(most + f.err),
            err: raised(f.err + gamma(4) * most),
        }
    }

    pub(super) const fn degrees(&self) -> (usize, usize) {
        (self.du, self.dv)
    }

    pub(super) fn coefficients(&self) -> &[f64] {
        &self.c
    }

    pub(super) const fn most(&self) -> f64 {
        self.most
    }

    pub(super) const fn err(&self) -> f64 {
        self.err
    }

    /// [`Self::most`] read off the coefficients: a product's own may be far below its factors'.
    fn tight(mut self) -> Self {
        let c = self.c.iter().zip(binomials(self.du, self.dv));
        let most = c.fold(0.0_f64, |m, (x, b)| m.max((x / b).abs()));
        self.most = self.most.min(raised(most + self.err));
        self
    }

    pub(super) fn times(&self, o: &Self) -> Self {
        let (du, dv) = (self.du + o.du, self.dv + o.dv);
        let (a, b) = if self.c.len() <= o.c.len() {
            (self, o)
        } else {
            (o, self)
        };
        // perf: `b`'s rows are laid out at the product's own length, so each coefficient of `a` adds
        // one run of numbers and not a few short ones
        let long = (b.du + 1) * (dv + 1) - a.dv;
        let mut laid = vec![0.0; (b.du + 1) * (dv + 1)];
        for (out, row) in laid.chunks_mut(dv + 1).zip(b.c.chunks(b.dv + 1)) {
            for (slot, &x) in out.iter_mut().zip(row) {
                *slot = x;
            }
        }
        let laid = laid.get(..long).unwrap_or_default();
        let mut c = vec![0.0; (du + 1) * (dv + 1)];
        for (i, a) in a.c.chunks(a.dv + 1).enumerate() {
            for (j, &x) in a.iter().enumerate() {
                let at = i * (dv + 1) + j;
                let run = c.get_mut(at..at + long).unwrap_or_default();
                for (slot, &y) in run.iter_mut().zip(laid) {
                    *slot += x * y;
                }
            }
        }
        let round = gamma(self.c.len().min(o.c.len()) + 1) * (self.most * o.most);
        let err = self.most * o.err + self.err * o.most + self.err * o.err + round;
        Self {
            du,
            dv,
            c,
            most: raised(self.most * o.most + err),
            err: raised(err),
        }
    }

    /// Adds `x` times `o`, a form of the same degrees.
    pub(super) fn add(&mut self, o: &Self, x: f64) {
        for (slot, &y) in self.c.iter_mut().zip(&o.c) {
            *slot += x * y;
        }
        let most = self.most + x.abs() * o.most;
        self.err = raised(self.err + x.abs() * o.err + gamma(2) * most);
        self.most = raised(most + self.err);
    }

    /// Widens it by what each Bernstein coefficient may be off by besides.
    pub(super) fn widen(&mut self, by: f64) {
        self.err = raised(self.err + by);
        self.most = raised(self.most + by);
    }

    /// `x` times it.
    pub(super) fn scaled(&self, x: f64) -> Self {
        let size = x.abs() * self.most;
        let err = raised(x.abs() * self.err + gamma(1) * size);
        Self {
            c: self.c.iter().map(|c| c * x).collect(),
            most: raised(size + err),
            err,
            ..*self
        }
    }

    /// The same polynomial written with the degrees `(du, dv)`, at least its own: its product with
    /// `((1 - s) + s)^r ((1 - t) + t)^q`, one direction at a time.
    pub(super) fn raised_to(&self, (du, dv): (usize, usize)) -> Self {
        let (r, q) = (du.saturating_sub(self.du), dv.saturating_sub(self.dv));
        let mut half = vec![0.0; (self.du + 1) * (dv + 1)];
        for (out, row) in half.chunks_mut(dv + 1).zip(self.c.chunks(self.dv + 1)) {
            for k in 0..=q {
                let b = binomial(q, k);
                for (slot, &x) in out.iter_mut().skip(k).zip(row) {
                    *slot += b * x;
                }
            }
        }
        let mut c = vec![0.0; (du + 1) * (dv + 1)];
        for (i, row) in half.chunks(dv + 1).enumerate() {
            for (k, out) in c.chunks_mut(dv + 1).skip(i).take(r + 1).enumerate() {
                let b = binomial(r, k);
                for (slot, &x) in out.iter_mut().zip(row) {
                    *slot += b * x;
                }
            }
        }
        let err = raised(self.err + gamma(self.du + self.dv + 6) * self.most);
        Self {
            du: self.du + r,
            dv: self.dv + q,
            c,
            most: raised(self.most + err),
            err,
        }
    }

    /// Whether no bound was lost to a number that is not finite.
    pub(super) const fn is_finite(&self) -> bool {
        self.most.is_finite() && self.err.is_finite()
    }
}

/// `B_i^m(s) = C(m, i) s^i (1 - s)^(m - i)` for each `i`, from `s` and `1 - s`.
pub(super) fn basis([s, r]: &[Form; 2], m: usize) -> Vec<Form> {
    let powers = |x: &Form| {
        let mut out = vec![Form::one()];
        for _ in 0..m {
            let next = out.last().map_or_else(Form::one, |y| y.times(x));
            out.push(next);
        }
        out
    };
    let (s, r) = (powers(s), powers(r));
    s.iter()
        .zip(r.iter().rev())
        .enumerate()
        .map(|(i, (a, b))| a.times(b).scaled(binomial(m, i)).tight())
        .collect()
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_algo::bernstein::Bernstein2;

    fn form(du: usize, dv: usize, seed: f64) -> (Bounded, Form) {
        let c = (0..(du + 1) * (dv + 1))
            .map(|k| scx_num::fmath::sin(seed + 1.7 * f64::from(u32::try_from(k).unwrap())))
            .collect();
        let f = Bounded::exact(Bernstein2::new_wide(du, dv, c).unwrap());
        let g = Form::of(&f);
        (f, g)
    }

    /// Products, sums and raised degrees are [`Bounded`]'s, to what either is known to.
    #[test]
    fn a_form_is_the_polynomial_it_was_made_of() {
        let same = |a: &Bounded, b: &Form| {
            assert_eq!(a.f.degrees(), b.degrees());
            let (du, dv) = b.degrees();
            let off = a.err + b.err();
            assert!(off < 1e-13, "{off}");
            for ((x, y), k) in
                a.f.coefficients()
                    .iter()
                    .zip(b.coefficients())
                    .zip(binomials(du, dv))
            {
                assert!((x - y / k).abs() <= off, "{x} {y} {k}");
                assert!(x.abs() <= b.most);
            }
        };
        for (du, dv, mu, mv) in [(1, 1, 3, 2), (3, 7, 4, 1), (0, 5, 2, 0), (6, 2, 2, 6)] {
            let ((a, fa), (b, fb)) = (form(du, dv, 0.3), form(mu, mv, 1.1));
            let (ab, fab) = (a.mul_wide(&b).unwrap(), fa.times(&fb));
            same(&ab, &fab);
            let mut sum = fab.clone();
            sum.add(&fa.raised_to(fab.degrees()), -0.7);
            let ones = Bernstein2::new_wide(mu, mv, vec![1.0; (mu + 1) * (mv + 1)]).unwrap();
            let raised = a.mul_wide(&Bounded::exact(ones)).unwrap();
            same(&ab.add_scaled(&raised, -0.7).unwrap(), &sum);
        }
    }
}
