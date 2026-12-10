// Written for solidcorex. Apache-2.0.
//! Confluent (Hermite) interpolation: the spline whose values and derivatives at chosen
//! parameters are given, in any order and any number at one parameter (The NURBS Book §9.2.1
//! eq. 9.8 for the knots; de Boor, A Practical Guide to Splines, XIII, for osculatory data).
//!
//! | solidcore at the pin (`cad_nurbs::spline_space`) | here |
//! |---|---|
//! | `Cond` | [`Cond`] |
//! | `Interpolant::new` (a dense LU of the collocation matrix, factored once) | [`Confluent::new`] (the banded rotation solver; the conditions are checked to determine a spline up front) |
//! | `Interpolant::lowest` | [`Confluent::lowest`] |
//! | `Interpolant::fit`, `Lu::solve` | [`Confluent::fit`] |
//! | `Space::basis` clamping a parameter outside the domain onto it | refused ([`FitError::Condition`]): a condition is met where it is asked or not at all |
//! | `MAX_SPACE_DIMENSION` (2048, the dense solve's bound) | none: the banded solve is `O(n p^2)` time and `O(n p)` storage |

use super::FitError;
use super::band::Band;
use super::ends::Spline;
use super::knots::averaged_interior;
use super::param::check_finite;
use crate::{Approach, KnotVector, MAX_ORDER};

/// A condition on a spline: its value (`der` 0) or its `der`-th derivative at `t`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cond {
    /// The parameter.
    pub t: f64,
    /// The derivative order.
    pub der: usize,
}

/// Interpolation by confluent conditions in a clamped spline space: as many conditions as the
/// space has basis functions, which together determine one spline (checked when it is made).
/// One interpolant serves any number of fits ([`Confluent::fit`]), the operator being linear.
#[derive(Debug, Clone, PartialEq)]
pub struct Confluent {
    knots: KnotVector,
    conds: Vec<Cond>,
}

impl Confluent {
    /// The interpolant of `conds` on the clamped `knots`.
    ///
    /// Errors with [`FitError::Unclamped`] for knots that are not clamped,
    /// [`FitError::KnotCount`] where the knots do not give one control point per condition,
    /// [`FitError::Condition`] for a parameter that is not finite or lies outside the domain,
    /// and [`FitError::Singular`] where the conditions do not determine a spline (repeated
    /// conditions, a span the conditions leave free, a derivative above the degree).
    pub fn new(knots: KnotVector, conds: Vec<Cond>) -> Result<Self, FitError> {
        if !knots.is_clamped() {
            return Err(FitError::Unclamped);
        }
        if knots.point_count() != conds.len() {
            return Err(FitError::KnotCount {
                points: knots.point_count(),
                expected: conds.len(),
            });
        }
        let (lo, hi) = knots.ends();
        if let Some(index) = conds
            .iter()
            .position(|c| !(c.t.is_finite() && lo <= c.t && c.t <= hi))
        {
            return Err(FitError::Condition { index });
        }
        let made = Self { knots, conds };
        // The rows alone, with no data, decide whether the conditions determine a spline.
        made.solve::<0>(&vec![[]; made.conds.len()])?;
        Ok(made)
    }

    /// The interpolant of `conds` in the lowest space that meets them on `[a, b]` (the pin's
    /// `Interpolant::lowest`): for up to four conditions, one polynomial piece of degree one
    /// less than their number; for more, a cubic spline whose interior knots average the
    /// conditions' parameters taken as one sorted sequence with an entry per condition (eq. 9.8
    /// on that confluent sequence, which keeps each basis function's support over the condition
    /// it is matched with).
    ///
    /// A lone condition is held constant: it is a value, and the interpolant is the line with
    /// that value and a zero slope at its parameter ([`Confluent::conds`] then lists the slope
    /// condition after it, and [`Confluent::fit`] takes a zero datum for it).
    ///
    /// Errors with [`FitError::TooFewPoints`] for no condition, [`FitError::Condition`] for a
    /// parameter that is not finite or outside `[a, b]`, [`FitError::Nurbs`] for an `[a, b]`
    /// that is not a finite interval, [`FitError::Crowded`] where two averaged knots coincide
    /// (four or more conditions at one parameter), and as [`Confluent::new`] otherwise.
    pub fn lowest(conds: &[Cond], a: f64, b: f64) -> Result<Self, FitError> {
        if let Some(index) = conds
            .iter()
            .position(|c| !(c.t.is_finite() && a <= c.t && c.t <= b))
        {
            return Err(FitError::Condition { index });
        }
        let mut conds = conds.to_vec();
        match conds.as_slice() {
            [] => {
                return Err(FitError::TooFewPoints {
                    count: 0,
                    needed: 1,
                });
            }
            &[c] => conds.push(Cond { t: c.t, der: 1 }),
            _ => {}
        }
        let k = conds.len();
        let degree = if k <= 4 { k - 1 } else { 3 };
        let mut knots = vec![a; degree + 1];
        if k > 4 {
            let mut tau: Vec<f64> = conds.iter().map(|c| c.t).collect();
            tau.sort_by(f64::total_cmp);
            let mut last = a;
            for at in averaged_interior(&tau, degree) {
                if at <= last {
                    return Err(FitError::Crowded { at });
                }
                knots.push(at);
                last = at;
            }
            if b <= last {
                return Err(FitError::Crowded { at: last });
            }
        }
        knots.extend(core::iter::repeat_n(b, degree + 1));
        Self::new(KnotVector::new(degree, knots)?, conds)
    }

    /// The knot vector of the space.
    #[must_use]
    pub const fn knot_vector(&self) -> &KnotVector {
        &self.knots
    }

    /// The conditions, in the order [`Confluent::fit`] takes its data.
    #[must_use]
    pub fn conds(&self) -> &[Cond] {
        &self.conds
    }

    /// The spline meeting the conditions with `data`, one datum per condition in order.
    ///
    /// Errors with [`FitError::ParameterCount`] for a count of data other than the conditions',
    /// [`FitError::NotFinite`] for a datum that is not finite, and [`FitError::Overflow`] for
    /// a solve that overflows.
    pub fn fit<const N: usize>(&self, data: &[[f64; N]]) -> Result<Spline<N>, FitError> {
        if data.len() != self.conds.len() {
            return Err(FitError::ParameterCount {
                count: self.conds.len(),
                points: data.len(),
            });
        }
        check_finite(data)?;
        Spline::solved(self.knots.clone(), self.solve(data)?)
    }

    /// The control points of the conditions' rows with `data` as their right-hand sides, by
    /// the banded rotation solver; `O(n p^2)`.
    fn solve<const N: usize>(&self, data: &[[f64; N]]) -> Result<Vec<[f64; N]>, FitError> {
        let p = self.knots.degree();
        let mut band = Band::<N>::new(self.conds.len(), p + 1)?;
        for (c, &q) in self.conds.iter().zip(data) {
            // A derivative above the degree is zero in the space: its row is empty, so the
            // system is short of a row and the solve finds the column without a pivot.
            if c.der > p {
                continue;
            }
            if c.der == 0 {
                let basis = self.knots.basis(c.t, Approach::Above)?;
                band.push(basis.first(), basis.values(), q)?;
            } else if c.der <= 3 {
                push_derivative::<4, N>(&mut band, &self.knots, *c, q)?;
            } else {
                push_derivative::<{ MAX_ORDER + 1 }, N>(&mut band, &self.knots, *c, q)?;
            }
        }
        band.solve()
    }
}

/// Pushes the row of the `cond.der`-th derivatives (below `K`) of the basis at `cond.t`.
fn push_derivative<const K: usize, const N: usize>(
    band: &mut Band<N>,
    knots: &KnotVector,
    cond: Cond,
    q: [f64; N],
) -> Result<(), FitError> {
    let rows = knots.basis_derivs::<K>(cond.t, Approach::Above)?;
    let row = rows.row(cond.der).ok_or(FitError::Defect {
        why: "a basis derivative row is missing",
    })?;
    band.push(rows.first(), row, q)
}
