// Written for solidcorex. Apache-2.0.
//! A curve written in a space that contains its own (the pin's `geom::spline_space::embed`,
//! which has no upstream).
//!
//! **Construction.** The target space must have the curve's domain, a degree at least the
//! curve's, and every knot of the curve once its degree is raised (each distinct inner knot
//! gains the rise in multiplicity, as [`NurbsCurve::elevate`] keeps the continuity there).
//! The degree is raised ([`NurbsCurve::elevate`], A5.9) and each knot the target adds is
//! inserted, all in one pass ([`NurbsCurve::insert_knot`], Boehm's A5.1, with the pin's `guide_factors`: each
//! factor from its own knot difference, so a split a few ulps from a heavy end keeps its
//! share of the weight, PF1828): exact operators, so the curve is the same up to their
//! rounding. A rational curve is written in the target with its weights.
//!
//! **Against the pin.** The pin raised the degree of one Bezier span only (a curve of more
//! spans was refused as `Degree`); [`NurbsCurve::elevate`] raises any clamped curve, so the
//! target then needs the raised curve's inner knots at their new multiplicity.

use crate::curve::Factors;
use crate::{KnotVector, NurbsCurve, NurbsError};

impl<const D: usize> NurbsCurve<D> {
    /// The same curve on the knot vector `to`, which contains the curve's space (module docs of
    /// `embed`): the same domain, a degree at least the curve's, and every knot of the curve
    /// with its degree raised to `to`'s.
    ///
    /// # Errors
    ///
    /// [`NurbsError::NotContained`] where `to` does not contain the curve's space;
    /// [`NurbsError::Unclamped`] for a degree to raise on a curve whose end knots are not of
    /// multiplicity `degree + 1`; those of [`NurbsCurve::elevate`] and
    /// [`NurbsCurve::insert_knot`].
    pub fn embed(&self, to: &KnotVector) -> Result<Self, NurbsError> {
        let free = &mut |_| Ok::<_, core::convert::Infallible>(());
        let Ok(made) = self.embed_paid(to, free);
        made
    }

    /// [`NurbsCurve::embed`], paid as it goes: `pay` is asked for the knots and points of the curve
    /// and the knots of `to` before any is read, and for `degree + 1` before each distinct knot is
    /// inserted. What it answers ends the work and is returned.
    ///
    /// # Errors
    ///
    /// What `pay` answers; inside, the errors of [`NurbsCurve::embed`].
    pub fn embed_paid<E>(
        &self,
        to: &KnotVector,
        pay: &mut dyn FnMut(usize) -> Result<(), E>,
    ) -> Result<Result<Self, NurbsError>, E> {
        pay(self.knots().len() + self.points().len() + to.knots().len())?;
        let (curve, missing) = match self.elevated_towards(to) {
            Ok(found) => found,
            Err(e) => return Ok(Err(e)),
        };
        let made = if missing.is_empty() {
            Ok(curve)
        } else {
            curve.with_knots_raised_paid(&missing, Factors::Direct, pay)?
        };
        Ok(made.and_then(|curve| {
            (curve.knots() == to.knots())
                .then_some(curve)
                .ok_or(NurbsError::NotContained)
        }))
    }

    /// The curve with its degree raised to `to`'s, and the knots `to` adds to it, each with its
    /// multiplicity in `to`.
    fn elevated_towards(&self, to: &KnotVector) -> Result<(Self, Vec<(f64, usize)>), NurbsError> {
        let (from, onto) = (self.domain(), to.domain());
        if from.min() != onto.min() || from.max() != onto.max() || self.degree() > to.degree() {
            return Err(NurbsError::NotContained);
        }
        let rise = to.degree() - self.degree();
        let curve = if rise == 0 {
            self.clone()
        } else {
            self.elevate(rise)?
        };
        // The knots `to` adds: a merge of the two sorted vectors.
        let mut missing: Vec<(f64, usize)> = Vec::new();
        // the knot of `to` read last, and how many times so far
        let mut run: Option<(f64, usize)> = None;
        let mut have = curve.knots().iter().peekable();
        for &x in to.knots() {
            let times = run.filter(|&(y, _)| y == x).map_or(1, |(_, n)| n + 1);
            run = Some((x, times));
            match have.peek() {
                Some(&&k) if k == x => {
                    have.next();
                }
                Some(&&k) if k < x => return Err(NurbsError::NotContained),
                _ => {
                    if !(onto.min() < x && x < onto.max()) {
                        return Err(NurbsError::NotContained);
                    }
                    match missing.last_mut() {
                        Some((y, n)) if *y == x => *n = times,
                        _ => missing.push((x, times)),
                    }
                }
            }
        }
        if have.next().is_some() {
            return Err(NurbsError::NotContained);
        }
        Ok((curve, missing))
    }
}
