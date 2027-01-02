// Written for solidcorex. Apache-2.0.
//! A patch whose control points move only along the corner's axis `e`, linearly in the fill's
//! unknowns (the pin's `blend_setback/certify.rs`, `sm_SbAffinePatch`, `sm_SbAffineNet` and
//! `sm_SbAffineFundamentals`): its net is `base + sum_k y_k Z_k (e, 0)`. Its projection along
//! `e` and its weights never move, so its curvature determinants `l`, `m`, `n` are affine in
//! the unknowns and `o` is fixed ([`AffinePatch::fundamentals`]): the graph fill's convexity
//! conditions are linear rows of its programme.
//!
//! With `H = H0 + Z E` and `E = (e, 0)`, `det(H, Hu, Hv, X)` is `det(H0, H0u, H0v, X0)`
//! plus `Z det(E, H0u, H0v, X0) + Zu det(H0, E, H0v, X0) + Zv det(H0, H0u, E, X0)` plus
//! `Zx det(H0, H0u, H0v, E)`: two rows along `E` give 0.
//!
//! The algebra is the pin's, product for product, in scx-algo's Bernstein forms; the pin's
//! shared binomial scaling (`t_scaled`) is [`Bernstein2::mul`]'s own.

use scx_algo::bernstein::Bernstein2;
use scx_num::vector3d::Vec3;

use super::{HomNet, Work, algebra, count_of};
use crate::fill::{FillError, defect};

/// A patch of the graph fill (module docs): its net at the unknowns 0, and each unknown that
/// moves it with its share `Z_k` (of the net's degrees).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct AffinePatch {
    pub base: HomNet,
    pub shares: Vec<(usize, Bernstein2)>,
}

/// The products of multiplying `a` by `b`: each coefficient of one by each of the other.
pub(crate) fn multiplying(a: &Bernstein2, b: &Bernstein2) -> u64 {
    count_of(&[a.coefficients().len(), b.coefficients().len()])
}

/// An affine patch's curvature determinants (module docs).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct AffineFundamentals {
    /// `l`, `m`, `n` at the unknowns 0.
    pub at_zero: [Bernstein2; 3],
    /// Each share's part in `l`, `m`, `n`, in [`AffinePatch::shares`]' order.
    pub per_unknown: [Vec<Bernstein2>; 3],
    /// `o`, fixed.
    pub o: Bernstein2,
}

impl AffinePatch {
    /// The net at the unknowns `y` (the pin's `sm_SbAffineNet`).
    pub(crate) fn net(&self, y: &[f64], e: Vec3) -> Result<HomNet, FillError> {
        let mut net = self.base.clone();
        for (unknown, z) in &self.shares {
            let yk = *y.get(*unknown).ok_or(defect("an affine patch's unknown"))?;
            if yk == 0.0 {
                continue;
            }
            if z.coefficients().len() != net.pts.len() {
                return Err(defect("an affine patch's share"));
            }
            for (pt, &zc) in net.pts.iter_mut().zip(z.coefficients()) {
                let s = yk * zc;
                pt[0] += s * e.x;
                pt[1] += s * e.y;
                pt[2] += s * e.z;
            }
        }
        Ok(net)
    }

    /// `l`, `m`, `n` affine in the unknowns and `o` (module docs; the pin's
    /// `sm_SbAffineFundamentals`).
    /// The products of the polynomials are paid from `work`.
    pub(crate) fn fundamentals(
        &self,
        e: Vec3,
        work: &mut Work<'_>,
    ) -> Result<AffineFundamentals, FillError> {
        // the coefficients of the net, of a product of two of its size and of three
        let of = |times: usize| (times * self.base.p + 1) * (times * self.base.q + 1);
        let [one, two, three] = [of(1), of(2), of(3)];
        // the minors of ten triples of rows, nine of them with a constant one; then the rows along
        // them: nine cofactors, three at the unknowns 0 and `o`
        work.products(
            count_of(&[240, one, one])
                .saturating_add(count_of(&[48, one, two]))
                .saturating_add(count_of(&[12, one + 1, three])),
        )?;
        let (x, w) = self.base.polynomials()?;
        let h = [x.x, x.y, x.z, w];
        let du = |r: &[Bernstein2; 4]| r.each_ref().map(Bernstein2::deriv_u);
        let dv = |r: &[Bernstein2; 4]| r.each_ref().map(Bernstein2::deriv_v);
        let (hu, hv) = (du(&h), dv(&h));
        let hx = [du(&hu), dv(&hu), dv(&hv)];
        let one = [e.x, e.y, e.z, 0.0].map(Bernstein2::constant);
        let along = |last: &[Bernstein2; 4], minors: &[Bernstein2; 4]| {
            let [a, b, c, d] = last;
            Bernstein2::det4_along([a, b, c, d], minors).map_err(algebra)
        };
        let minors_of =
            |rows: [&[Bernstein2; 4]; 3]| Bernstein2::det4_minors(rows).map_err(algebra);
        let base = minors_of([&h, &hu, &hv])?;
        let o = along(&one, &base)?;
        let shares: Vec<_> = self
            .shares
            .iter()
            .map(|(_, z)| (z.clone(), z.deriv_u(), z.deriv_v()))
            .collect();
        let mut at_zero: [Bernstein2; 3] = core::array::from_fn(|_| Bernstein2::constant(0.0));
        let mut per_unknown: [Vec<Bernstein2>; 3] = Default::default();
        for (k, ((x, zero), out)) in hx
            .iter()
            .zip(&mut at_zero)
            .zip(&mut per_unknown)
            .enumerate()
        {
            *zero = along(x, &base)?;
            // the cofactors: row r replaced by E; row 3's is o
            let cof = [
                along(x, &minors_of([&one, &hu, &hv])?)?,
                along(x, &minors_of([&h, &one, &hv])?)?,
                along(x, &minors_of([&h, &hu, &one])?)?,
            ];
            for (z, zu, zv) in &shares {
                let zx = match k {
                    0 => zu.deriv_u(),
                    1 => zu.deriv_v(),
                    _ => zv.deriv_v(),
                };
                let factors = [(z, &cof[0]), (zu, &cof[1]), (zv, &cof[2]), (&zx, &o)];
                work.products(factors.iter().map(|(a, b)| multiplying(a, b)).sum())?;
                let s = z
                    .mul(&cof[0])
                    .and_then(|s| s.add(&zu.mul(&cof[1])?))
                    .and_then(|s| s.add(&zv.mul(&cof[2])?))
                    .and_then(|s| s.add(&zx.mul(&o)?))
                    .map_err(algebra)?;
                out.push(s);
            }
        }
        Ok(AffineFundamentals {
            at_zero,
            per_unknown,
            o,
        })
    }
}

#[cfg(test)]
mod tests;
