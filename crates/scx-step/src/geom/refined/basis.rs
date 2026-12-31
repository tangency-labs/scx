// Written for solidcorex. Apache-2.0.
//! One axis of the common grid, and the coefficients of a local function on it.
//!
//! The grid has the knots that the file lists inside the domain, each as often as the function has it
//! that has it most often, and is clamped at both ends of the domain. So every local function is a
//! combination of the grid's own there. The coefficient of the grid's function with the knots
//! t0 <= ... <= t(p+1) is the polar form of the local function at t1 ... tp, taken of its piece on any
//! span between t0 and t(p+1) (Ramshaw). That is the same for every degree, in exact arithmetic.

use scx_num::rational::Rational as Q;
use scx_nurbs::MAX_DEGREE;
use scx_p21::exchange::Record;
use scx_p21::{Instance, Param};

use super::{Fault, MAX_NODES, Result, list, number};

pub(super) const LOCAL_FUNCTION: &str = "LOCAL_B_SPLINE";

/// The attributes a `LOCAL_B_SPLINE` has of its own: degree, knots and multiplicities.
fn attributes(e: &Instance) -> Result<(usize, &[Param], &[Param])> {
    let known = |r: &Record| ["REPRESENTATION_ITEM", LOCAL_FUNCTION].contains(&r.name.as_str());
    // The same component twice could say two things about the function.
    let whole = match e.records() {
        [one] => !e.is_complex() || known(one),
        [a, b] => known(a) && known(b) && a.name != b.name,
        _ => false,
    };
    if !whole {
        return Err(Fault::Unsupported);
    }
    let own = match (e.is_complex(), e.record(LOCAL_FUNCTION)) {
        (true, own) => own,
        (false, own) => own.and_then(|p| p.get(1..)),
    };
    let Some([degree, knots, mult]) = own else {
        return Err(Fault::Support);
    };
    let degree = degree.as_i64().and_then(|d| usize::try_from(d).ok());
    let degree = degree.filter(|d| *d >= 1).ok_or(Fault::Support)?;
    let (knots, mult) = (list(knots)?, list(mult)?);
    if knots.len() != mult.len() || !(2..=degree.saturating_add(2)).contains(&knots.len()) {
        return Err(Fault::Support);
    }
    Ok((degree, knots, mult))
}

/// What the file has along one axis: its knots, the domain, and how often each knot is needed.
pub(super) struct Axis {
    degree: usize,
    knots: Vec<f64>,
    domain: [f64; 2],
    copies: Vec<usize>,
    /// How many functions the grid has along the axis.
    pub(super) count: usize,
}

impl Axis {
    /// The axis with the degree of the function `e`. The number of `knots` is bounded by the caller.
    pub(super) fn new(knots: &[Param], domain: &Param, e: &Instance) -> Result<Self> {
        let (degree, ..) = attributes(e)?;
        if degree > MAX_DEGREE {
            return Err(Fault::Unsupported);
        }
        let [a, b] = list(domain)? else {
            return Err(Fault::Support);
        };
        let domain @ [a, b] = [number(a)?, number(b)?];
        let knots: Vec<_> = knots.iter().map(number).collect::<Result<_>>()?;
        let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
            return Err(Fault::Support);
        };
        if !(knots.is_sorted_by(|a, b| a < b) && first <= a && a < b && b <= last) {
            return Err(Fault::Support);
        }
        let copies: Vec<_> = knots.iter().map(|&x| usize::from(a < x && x < b)).collect();
        Ok(Self {
            degree,
            count: degree + 1 + copies.iter().sum::<usize>(),
            knots,
            domain,
            copies,
        })
    }

    /// Calls `visit` with each knot of `e` by its place in the list, and how often `e` has it. One
    /// inside the domain is repeated no more often than the degree: past that the patch is torn.
    fn support(
        &self,
        e: &Instance,
        mut visit: impl FnMut(usize, f64, usize) -> Result<()>,
    ) -> Result<()> {
        let (degree, ids, mult) = attributes(e)?;
        if degree != self.degree {
            return Err(Fault::Unsupported);
        }
        let place = |p: &Param| p.as_i64().and_then(|i| usize::try_from(i).ok());
        let mut left = degree + 2;
        let mut previous = 0;
        for (id, m) in ids.iter().zip(mult) {
            // The file counts from one.
            let i = place(id).filter(|&i| i > previous).ok_or(Fault::Support)?;
            let &x = self.knots.get(i - 1).ok_or(Fault::Support)?;
            let [a, b] = self.domain;
            let most = degree + usize::from(x <= a || x >= b);
            let m = place(m).filter(|m| (1..=most).contains(m));
            let m = m.ok_or(Fault::Support)?;
            left = left.checked_sub(m).ok_or(Fault::Support)?;
            visit(i - 1, x, m)?;
            previous = i;
        }
        if left == 0 {
            Ok(())
        } else {
            Err(Fault::Support)
        }
    }

    /// Makes room for the knots of `e`.
    pub(super) fn include(&mut self, e: &Instance) -> Result<()> {
        // `support` borrows the rest of the axis.
        let (mut copies, mut count) = (std::mem::take(&mut self.copies), self.count);
        let done = self.support(e, |i, _, m| {
            // Zero outside the domain, where no knot is needed.
            if let Some(c) = copies.get_mut(i).filter(|c| (1..m).contains(&**c)) {
                count += m - *c;
                *c = m;
            }
            Ok(())
        });
        (self.copies, self.count) = (copies, count);
        done
    }

    /// The `degree + 2` knots of `e`, each as often as it has it.
    fn local(&self, e: &Instance) -> Result<Vec<f64>> {
        let mut knots = Vec::with_capacity(self.degree + 2);
        self.support(e, |_, x, m| {
            knots.extend(core::iter::repeat_n(x, m));
            Ok(())
        })?;
        Ok(knots)
    }

    /// The knots of the grid, once [`Self::count`] is found small enough.
    pub(super) fn grid(self) -> Result<Grid> {
        if self.count > MAX_NODES {
            return Err(Fault::Size);
        }
        let [a, b] = self.domain;
        let end = self.degree + 1;
        let inside = self.knots.iter().copied().zip(self.copies.iter().copied());
        let inside = inside.filter(|&(_, m)| m > 0);
        let all = core::iter::once((a, end)).chain(inside);
        let (knots, mult): (Vec<_>, Vec<_>) = all.chain([(b, end)]).unzip();
        let runs = knots.iter().zip(&mult);
        let flat = runs
            .flat_map(|(&x, &m)| core::iter::repeat_n(x, m))
            .collect();
        Ok(Grid {
            axis: self,
            knots,
            mult,
            flat,
        })
    }
}

/// The common grid along one axis.
pub(super) struct Grid {
    axis: Axis,
    pub(super) knots: Vec<f64>,
    pub(super) mult: Vec<usize>,
    /// The knots, each as often as it is repeated.
    flat: Vec<f64>,
}

impl Grid {
    pub(super) fn degree(&self) -> usize {
        self.axis.degree
    }

    /// The coefficients of the local function `e` in the grid's functions. Each number on the way is
    /// told to `made` before the next is worked out: knots far apart in size make them long, and slow.
    pub(super) fn coefficients<E: From<Fault>>(
        &self,
        e: &Instance,
        mut made: impl FnMut(&Q) -> core::result::Result<(), E>,
    ) -> core::result::Result<Vec<Q>, E> {
        let local = self.axis.local(e)?;
        let functions = self.flat.windows(self.axis.degree + 1);
        functions
            .take(self.axis.count)
            .map(|t| match t {
                [from, inner @ ..] => polar(&local, *from, inner, &mut made),
                [] => Err(Fault::Support.into()),
            })
            .collect()
    }
}

/// The polar form at `at` of the piece of the function with the knots `knots` on the span that starts at
/// `from`, by de Boor's scheme with another parameter in each step.
fn polar<E: From<Fault>>(
    knots: &[f64],
    from: f64,
    at: &[f64],
    made: &mut impl FnMut(&Q) -> core::result::Result<(), E>,
) -> core::result::Result<Q, E> {
    let degree = at.len();
    let span = knots
        .array_windows()
        .position(|&[a, b]| a <= from && from < b);
    let Some(span) = span else {
        return Ok(Q::zero());
    };
    // The local function's pieces of lower degree, by their first knot: at first the one of degree
    // zero on the span. Those of degree k that are not zero there start at most k before it.
    let mut pieces = vec![Q::zero(); degree + 2];
    *pieces.get_mut(span).ok_or(Fault::Support)? = Q::one();
    for (k, &x) in (1..).zip(at) {
        for i in span.saturating_sub(k)..=span.min(degree - k) {
            let [a, b, c, d] = [i, i + k, i + 1, i + 1 + k].map(|i| knots.get(i));
            let (Some(&a), Some(&b), Some(&c), Some(&d)) = (a, b, c, d) else {
                return Err(Fault::Support.into());
            };
            let Some([rising, falling]) = pieces.get(i..i + 2).and_then(|p| p.as_array()) else {
                return Err(Fault::Support.into());
            };
            let mut sum = Q::zero();
            for (piece, zero, one) in [(rising, a, b), (falling, d, c)] {
                if !piece.is_zero() && x != zero {
                    let part = piece
                        .try_mul(&fraction(x, zero, one)?)
                        .map_err(Fault::from)?;
                    sum = sum.try_add(&part).map_err(Fault::from)?;
                }
            }
            made(&sum)?;
            *pieces.get_mut(i).ok_or(Fault::Support)? = sum;
        }
    }
    Ok(pieces.swap_remove(0))
}

/// (x - zero) / (one - zero)
fn fraction(x: f64, zero: f64, one: f64) -> Result<Q> {
    let start = Q::from_f64(zero)?;
    let span = Q::from_f64(one)?.try_sub(&start)?;
    Ok(Q::from_f64(x)?.try_sub(&start)?.try_div(&span)?)
}

#[cfg(test)]
mod tests;
