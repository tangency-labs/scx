// Written for solidcorex. Apache-2.0.
//! The pieces of a section and which of them run into which: the walks from piece to piece of
//! `Work::across_joint`, and the joining of a walk's nets into one curve.
//!
//! What is asked again and again is found once: each piece's two end points, and for each piece
//! the pieces that start where it ends. A walk then takes one step a piece. The neighbours are
//! found by comparing every end with every start, one unit for each [`PER_UNIT`] comparisons;
//! every step and every join is charged too, and each polls the stop.

use std::sync::Arc;

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_nurbs::NurbsCurve;
use scx_ssi::analytic::IntersectionCurve;

/// The end points compared, or the control points copied, for one unit of work: each is a few
/// operations, a unit about a microsecond.
const PER_UNIT: usize = 64;

/// One turn of a loop that reads `items` things: at least one unit, and a poll of the stop.
pub(super) fn turn(items: usize, budget: &mut Budget, stop: &Stop) -> Result<(), CurveError> {
    budget
        .charge(items.div_ceil(PER_UNIT).max(1) as u64)
        .map_err(CurveError::Exhausted)?;
    Ok(stop.check()?)
}

/// The curve of `pc` where it is a clamped NURBS piece whose span is its whole domain.
pub(super) fn whole(pc: &IntersectionCurve) -> Option<Arc<NurbsCurve<3>>> {
    let Curve::Nurbs(n) = &pc.curve else {
        return None;
    };
    let d = n.domain();
    ((d.min() - pc.span.min()).abs() <= f64::EPSILON * (1.0 + d.min().abs())
        && (d.max() - pc.span.max()).abs() <= f64::EPSILON * (1.0 + d.max().abs()))
    .then(|| Arc::clone(n))
}

/// Which piece runs into which.
pub(super) struct Joints {
    /// For each piece the pieces that start within the tolerance of its end, in order.
    after: Vec<Vec<usize>>,
    /// For each piece how many end where it starts.
    before: Vec<usize>,
    /// Which pieces are [`whole`]: a walk goes on to these alone.
    whole: Vec<bool>,
}

impl Joints {
    pub(super) fn new(
        pieces: &[IntersectionCurve],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, CurveError> {
        let mut starts = Vec::with_capacity(pieces.len());
        let mut kept = Vec::with_capacity(pieces.len());
        for pc in pieces {
            turn(1, budget, stop)?;
            starts.push(pc.curve.point(pc.span.min()));
            kept.push(whole(pc).is_some());
        }
        let mut before = vec![0; pieces.len()];
        let mut after = Vec::with_capacity(pieces.len());
        for pc in pieces {
            turn(starts.len(), budget, stop)?;
            let end = pc.curve.point(pc.span.max());
            let mut next = Vec::new();
            for ((k, start), n) in starts.iter().enumerate().zip(&mut before) {
                if end.distance(*start) <= tol {
                    next.push(k);
                    *n += 1;
                }
            }
            after.push(next);
        }
        Ok(Self {
            after,
            before,
            whole: kept,
        })
    }

    /// The walk over whole pieces from `i`, each running into the next, no piece twice, until
    /// `done` says so of the walk's length and its last piece. `None` where it cannot go on.
    fn walk(
        &self,
        i: usize,
        done: impl Fn(usize, usize) -> bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<usize>>, CurveError> {
        let mut seen = vec![false; self.after.len()];
        let mut chain = vec![i];
        let mut cur = i;
        loop {
            let next = self.after.get(cur).map_or(&[][..], Vec::as_slice);
            turn(next.len(), budget, stop)?;
            if let Some(s) = seen.get_mut(cur) {
                *s = true;
            }
            if done(chain.len(), cur) {
                return Ok(Some(chain));
            }
            let free = |k: &usize| {
                seen.get(*k).is_some_and(|s| !s) && self.whole.get(*k).is_some_and(|w| *w)
            };
            let Some(k) = next.iter().copied().find(free) else {
                return Ok(None);
            };
            chain.push(k);
            cur = k;
        }
    }

    /// The run from piece `i` to piece `j`.
    pub(super) fn run(
        &self,
        i: usize,
        j: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<usize>>, CurveError> {
        self.walk(i, |_, cur| cur == j, budget, stop)
    }

    /// The loop from piece `i` round the others back into `i`.
    pub(super) fn round(
        &self,
        i: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<usize>>, CurveError> {
        let closes = |len, cur: usize| {
            let next = self.after.get(cur);
            len >= 2 && next.is_some_and(|n| n.binary_search(&i).is_ok())
        };
        self.walk(i, closes, budget, stop)
    }

    /// Whether `path` is a loop with no branch: one piece of the section after each of its
    /// pieces and one before it.
    pub(super) fn simple(
        &self,
        path: &[usize],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CurveError> {
        turn(path.len(), budget, stop)?;
        Ok(path.iter().all(|&k| {
            self.after.get(k).is_some_and(|n| n.len() == 1) && self.before.get(k) == Some(&1)
        }))
    }
}

/// `nets` joined end to end in their order, neighbours in pairs and then the pairs, so no point
/// is copied more often than the pairing has rounds. `None` where two do not join.
pub(super) fn joined(
    nets: &[Arc<NurbsCurve<3>>],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<NurbsCurve<3>>, CurveError> {
    let mut row: Vec<NurbsCurve<3>> = Vec::with_capacity(nets.len());
    for n in nets {
        turn(n.points().len(), budget, stop)?;
        row.push(NurbsCurve::clone(n));
    }
    while row.len() > 1 {
        let mut next = Vec::with_capacity(row.len().div_ceil(2));
        let mut left = row.into_iter();
        while let Some(a) = left.next() {
            let Some(b) = left.next() else {
                next.push(a);
                break;
            };
            turn(a.points().len() + b.points().len(), budget, stop)?;
            let Ok(one) = a.joined(&b, tol) else {
                return Ok(None);
            };
            next.push(one);
        }
        row = next;
    }
    Ok(row.pop())
}
