// Written for solidcorex. Apache-2.0.
//! The Sample arm of the curve check's tests 12 and 14 (row PF4439, `Owed::SampledCurveMinimum`,
//! a decision site): the pin's sampled minimiser in place of the certified run-by-run search.
//!
//! The pin (`BSplineCurve::assert_valid_with`) reads each test from one
//! `GlobalPropertyAnalysis` over the whole curve (`MinimizeFirstDerivative`,
//! `MinimizeRadiusOfCurvature`): on each leaf of its curve tree, the local solve
//! (`CurvePropertyGs::local_solve_branch`, `local_property_analysis`) runs `LocalSolve1d` with
//! `SM_SA_BRENT_MINIMIZE` (desired accuracy `SM_EFF_ZERO_SQ`, acceptable `SM_EFF_ZERO_SQRT`) from
//! the guesses at the leaf's middle, ends and quarters, in that order; nothing found from the
//! middle ends the leaf, a failed solve tries the next guess, three guesses that are themselves
//! the answer make the leaf a range, and the stop point of a minimisation is its answer where its
//! value is finite and below `SM_BIG_DOUBLE`. The answers are kept by `AddSortedSolution`
//! (by value, then parameter; only those within the separation of the best). Test 12 reads the
//! answers in that order, skips those on the curve's ends, and fails at the first whose speed is
//! below its tolerance; test 14 reads the first answer not inside a zero-speed end's stretch
//! (WR-668) and fails where its radius is below its tolerance. Each test reports one failure.
//!
//! As the pin does, each search is skipped where the whole curve's enclosure proves its
//! bound past the test's tolerance (`enclosed_bounds`, [`Run::enclosed_clears`]); both goals
//! are tried in one pass first, as the certified scan screens a run.
//!
//! Here the leaves are the certified search's pieces (the curve's knots and quarter turns,
//! `property::pieces`), as [`Curve::property_zeros_sampled`] reads them. A failure the caller's
//! `pass` passes over (a true knee) is read past to the next answer. The other tests are the
//! certified ones of both modes.
//!
//! At a regular curve slowed to a stop the search's least is the rounding of its own reading
//! beside the end. Where the stored control points themselves are such a stop
//! ([`ShapeCheck::stops_straight`], decided exactly) an answer beside the end is passed over as
//! far as the radius is proved past the tolerance, from the end itself out
//! ([`ShapeCheck::proved_from_stop`]; row `PF6392`: the oloid's rims). Where they only round to
//! one ([`rounds_to_straight`]) such an answer is left open, as the certified arm leaves the end
//! ([`ShapeCheck::limit_start`], rows `PF2421`, `PF6654`, `PF9038`): it is the rounding of the
//! points, unless the curve is proved to bend there by itself ([`ShapeCheck::bends_beside`]). Any other stop keeps its finding: the first piece
//! `limit_start` does not prove can hold a real tight turn.
//!
//! The search has no value at a stop itself, so it misses a straight stop whose limit radius is
//! below the tolerance; that limit is read enclosed at the end ([`ShapeCheck::tight_stop`], row
//! `PF6634`).
//!
//! Every answer is a sample: a least between guesses that no Brent search reaches is missed.
//! The edge owes `Owed::SampledCurveMinimum`; a re-run under `Proofs::Prove` proves it.

use std::sync::Arc;

use scx_algo::global_solve::{Accumulator, Join, Operation, SolveOptions};
use scx_algo::local_solve1d::{Goal, LocalSolve1d, Outcome, SolverAlgorithm};
use scx_algo::solution::{Solution, SortKey};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::math::{BIG_DOUBLE, EFF_ZERO, EFF_ZERO_SQ, EFF_ZERO_SQRT};
use scx_num::tol::is_zero;
use scx_nurbs::{Approach, NurbsCurve};

use super::minimum::{Named, NoValue};
use super::{
    EndSupport, Io, Run, ShapeCheck, ShapeTest, ShapeVerdict, Undecided, cross, distinct_inner,
    norm,
};
use crate::property::{charge_units, enclosure_units, pieces};
use crate::straight_stop::rounds_to_straight;
use crate::{Curve, PropertyError};

/// The fork's sampled arm: [`ShapeCheck::scan_with`] with tests 12 and 14 read here. It
/// cannot fail; the scan's own error is in the decision.
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
pub(super) fn scan(
    licence: &Licence<'_>,
    check: &ShapeCheck,
    io: &mut Io<'_>,
) -> Result<Unproved<super::Scanned>, core::convert::Infallible> {
    Ok(licence.unproved(check.scan_with(io, Some(licence))))
}

/// The values the pin's analysis minimises.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Least {
    /// `C' . C'` (`MinimizeFirstDerivative`).
    Speed,
    /// The radius of curvature (`MinimizeRadiusOfCurvature`).
    Radius,
}

/// The tolerances and stops of tests 12 and 14 ([`ShapeCheck::scan_with`]'s).
pub(super) struct Tests {
    /// Test 12's speed tolerance.
    pub(super) tol: f64,
    /// Test 14's radius tolerance (row PF4510).
    pub(super) radius_tol: f64,
    /// The control box's diagonal.
    pub(super) size: f64,
    /// The curve's ends that are zero-speed ends it may stop at.
    pub(super) stops: [bool; 2],
    /// Every failure is listed (one a test, as the pin reports), not only the first.
    pub(super) every: bool,
}

/// Tests 12 and 14 by the pin's sampled minimiser (module docs). `fail(test, at, kept)` is the
/// scan's: `Some` is its answer; `None` where the failure was listed (`every`) or passed over.
pub(super) fn tests_12_14(
    licence: &Licence<'_>,
    check: &ShapeCheck,
    tests: &Tests,
    fail: &mut dyn FnMut(ShapeTest, f64, bool) -> Option<ShapeVerdict>,
    note: &mut dyn FnMut(ShapeTest, Undecided),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ShapeVerdict>, PropertyError> {
    let c = &*check.curve;
    let domain = c.domain();
    let len = domain.length();
    let (lo_t, hi_t) = (domain.min(), domain.max());
    // the pin's `bounded_scale` separation, for both analyses
    let sep = tests.size / len.max(20.0);
    let curve = Curve::Nurbs(Arc::clone(&check.curve));
    let edge = EFF_ZERO * (1.0 + len);
    // The pin's screens first (`enclosed_bounds` over the whole curve, solidcraft#11574): a
    // test whose bound is proved past its tolerance on every span needs no search. The speed
    // must be proved positive for either (a radius goal of the least positive speed).
    let whole = Run {
        curve: &curve,
        a: lo_t,
        b: hi_t,
        inner: [false; 2],
        edge,
    };
    let breaks: Vec<f64> = distinct_inner(c.knots()).copied().collect();
    // perf: both goals in one pass first, as the certified scan screens a run; only where
    // that fails is each test screened on its own, as the pin does
    let both = whole.enclosed_clears(&breaks, tests.tol, tests.radius_tol, budget, stop)?;
    let speed_clears = both || whole.enclosed_clears(&breaks, tests.tol, 0.0, budget, stop)?;
    let radius_clears = both
        || whole.enclosed_clears(&breaks, f64::MIN_POSITIVE, tests.radius_tol, budget, stop)?;

    // Test 12: the answers in order, those on the curve's ends skipped.
    let speeds = if speed_clears {
        Vec::new()
    } else {
        least(licence, &curve, Least::Speed, sep, budget, stop)?
    };
    for (at, _) in speeds {
        if (at - lo_t).abs() <= edge || (at - hi_t).abs() <= edge {
            continue;
        }
        let side = if at >= hi_t {
            Approach::Below
        } else {
            Approach::Above
        };
        let speed = c.derivs::<2>(at, side).map(|[_, d1]| norm(d1));
        if speed.is_ok_and(|s| s >= tests.tol) {
            continue;
        }
        if let Some(v) = fail(ShapeTest::Speed, at, true) {
            return Ok(Some(v));
        }
        // listed: the pin reports one problem
        if tests.every {
            break;
        }
    }

    let radii = if radius_clears {
        Vec::new()
    } else {
        least(licence, &curve, Least::Radius, sep, budget, stop)?
    };
    // The objective has no value at a stop, so the search cannot answer there: a straight stop
    // whose limit radius is proved below the tolerance is read by itself (row `PF6634`).
    if !radius_clears {
        for (end, at) in [lo_t, hi_t].into_iter().enumerate() {
            if tests.stops.get(end) == Some(&true)
                && check.stops_straight(end)
                && check.tight_stop(end, tests.radius_tol)
            {
                if let Some(v) = fail(ShapeTest::Radius, at, true) {
                    return Ok(Some(v));
                }
                // listed: the pin reports one problem
                if tests.every {
                    return Ok(None);
                }
            }
        }
    }
    // Test 14: the first answer not inside a zero-speed end's stretch. The stretches are read
    // only where an answer is below the tolerance (perf: `grows` is a certified search).
    let mut stretch = [None; 2];
    let mut open = [None, None];
    if radii.first().is_some_and(|&(_, r)| r < tests.radius_tol) {
        for (end, slot) in stretch.iter_mut().enumerate() {
            if !tests.stops.get(end).copied().unwrap_or(false) {
                continue;
            }
            if check.stops_straight(end) {
                *slot = check.proved_from_stop(end, tests.radius_tol, budget, stop)?;
                continue;
            }
            let Some((s, local)) = check.stretch(end, tests.radius_tol) else {
                if let Some(slot) = open.get_mut(end) {
                    *slot = opened(licence, check, end, tests.radius_tol, budget, stop)?;
                }
                continue;
            };
            // a tangent end's stretch is the pin's reading; a planar outline's is proved to hold
            // no turn of its own (the pin's `stretch_clears`)
            let certified = match check.ends.get(end) {
                Some(EndSupport::FacesTangent) => true,
                Some(EndSupport::BoundsPlane) => {
                    ShapeCheck::grows(&local, end, s, tests.radius_tol, budget, stop)?
                }
                _ => false,
            };
            if certified {
                *slot = Some(s);
            }
        }
    }
    let growth = |at: f64| {
        stretch[0].is_some_and(|s| (at - lo_t).abs() <= s)
            || stretch[1].is_some_and(|s| (at - hi_t).abs() <= s)
    };
    for (at, radius) in radii {
        if radius < tests.radius_tol && growth(at) {
            continue;
        }
        // what the search reads beside an end that only rounds to a stop is that rounding,
        // neither a finding nor a pass, unless the curve is proved to bend there by itself (row
        // `PF9038`)
        let mut at = at;
        if radius < tests.radius_tol {
            let end = open
                .iter()
                .zip([lo_t, hi_t])
                .enumerate()
                .find_map(|(end, (o, t))| {
                    let near = o.as_ref().filter(|o| (at - t).abs() <= o.past)?;
                    Some((end, near, t))
                });
            if let Some((end, near, t)) = end {
                let Opened { from, local, .. } = near;
                let tol = tests.radius_tol;
                let bend = check.bends_beside(local, end, *from, tol, Some(at), budget, stop)?;
                let Some(bend) = bend else {
                    note(ShapeTest::Radius, Undecided::Touch { at: t });
                    continue;
                };
                at = bend;
            }
        }
        if radius >= tests.radius_tol {
            break;
        }
        if let Some(v) = fail(ShapeTest::Radius, at, true) {
            return Ok(Some(v));
        }
        if tests.every {
            break;
        }
    }
    Ok(None)
}

/// An end the search's answers under the tolerance are in doubt beside.
struct Opened {
    /// Where the certified reading starts ([`ShapeCheck::limit_start`]), no further than the
    /// first break.
    from: f64,
    /// How far from there the radius is proved past the tolerance ([`ShapeCheck::cleared`]).
    past: f64,
    /// The curve moved to the end.
    local: Curve,
}

/// The end `end` where the stored points leave it at rest and straight as far as they were
/// rounded ([`rounds_to_straight`]); `None` where an answer beside it is a finding.
fn opened(
    _: &Licence<'_>,
    check: &ShapeCheck,
    end: usize,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Opened>, PropertyError> {
    let tangent = check.ends.get(end) == Some(&EndSupport::FacesTangent);
    if !tangent || !rounds_to_straight(&check.curve, end) {
        return Ok(None);
    }
    let Some((from, local)) = check.limit_start(end, tol) else {
        return Ok(None);
    };
    let d = check.curve.domain();
    let at = if end == 0 { d.min() } else { d.max() };
    let past = ShapeCheck::cleared(&local, end, from, (at, d.length()), tol, budget, stop)?;
    Ok(Some(Opened { from, past, local }))
}

/// The pin's objective `(F, F')` of `which` at `t` (`CurvePropertyEfo`), read inside the piece
/// ending at `b`.
fn objective(
    _: &Licence<'_>,
    c: &NurbsCurve<3>,
    which: Least,
    t: f64,
    b: f64,
) -> Result<(f64, f64), NoValue> {
    let side = if t >= b {
        Approach::Below
    } else {
        Approach::Above
    };
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    match which {
        Least::Speed => {
            let [_, c1, c2] = c.derivs::<3>(t, side).map_err(|_| NoValue)?;
            Ok((dot(c1, c1), 2.0 * dot(c1, c2)))
        }
        Least::Radius => {
            let [_, c1, c2, c3] = c.derivs::<4>(t, side).map_err(|_| NoValue)?;
            let b = norm(c1);
            if is_zero(b) {
                // an ordinary cusp's limiting radius is zero (the pin's: exactly zero speed
                // and resolved noncollinearity)
                let turn = norm(cross(c2, c3));
                let scale = norm(c2) * norm(c3);
                if c1 == [0.0; 3]
                    && turn.is_finite()
                    && scale.is_finite()
                    && turn > EFF_ZERO * scale
                {
                    return Ok((0.0, 0.0));
                }
                return Err(NoValue);
            }
            let numer = b * b * b;
            let a = cross(c1, c2);
            let denom = norm(a);
            if is_zero(denom / numer) {
                // no curvature: not a least of the radius (the pin's guard, #2574)
                return Ok((BIG_DOUBLE, 0.0));
            }
            let f = numer / denom;
            let b_prime = dot(c1, c2) / b;
            let numer_prime = 3.0 * b * b * b_prime;
            let a_prime = cross(c1, c3);
            let denom_prime = dot(a, a_prime) / denom;
            Ok((f, (numer_prime - f * denom_prime) / denom))
        }
    }
}

/// The pin's `GlobalPropertyAnalysis` minimising `which` over the curve (module docs): its
/// answers as `(parameter, value)` (a range's start), in its order. One piece's units of the
/// budget per piece.
fn least(
    licence: &Licence<'_>,
    curve: &Curve,
    which: Least,
    sep: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, f64)>, PropertyError> {
    let Curve::Nurbs(c) = curve else {
        return Ok(Vec::new());
    };
    let domain = c.domain();
    let named = Named(domain);
    let mut found = Accumulator::new(SolveOptions::new(Operation::Minimize, sep));
    let units = enclosure_units(curve);
    let cuts = pieces(curve, domain)?;
    for w in cuts.windows(2) {
        let [a, b] = *w else { continue };
        let Some(piece) = Extent1d::new(a, b) else {
            continue;
        };
        charge_units(budget, stop, units)?;
        let solve = LocalSolve1d {
            domain: ParamDomain::Bounded(piece),
            algorithm: SolverAlgorithm::Brent(Goal::Minimize),
            desired_accuracy: EFF_ZERO_SQ,
            acceptable_accuracy: EFF_ZERO_SQRT,
            ..LocalSolve1d::new()
        };
        let at = |s: f64| a + (b - a) * s;
        let f = |t: f64| objective(licence, c, which, t, b);
        let mut serendipities = 0;
        for (k, guess) in [at(0.5), a, b, at(0.25), at(0.75)].into_iter().enumerate() {
            let (t, root) = match solve.solve(f, guess) {
                Ok(Outcome::Root(t)) => (t, true),
                Ok(Outcome::Best(t)) => (t, false),
                // another guess (a higher derivative may be zero here)
                Err(_) => continue,
            };
            // a minimisation's stop point is its answer where it has a value there
            let value = f(t).ok().map(|(v, _)| v);
            let value = match value {
                Some(v) if root || (v.is_finite() && v.abs() < BIG_DOUBLE) => v,
                // nothing from the middle: nothing in the piece
                _ if k == 0 => break,
                _ => continue,
            };
            if (guess - t).abs() <= EFF_ZERO {
                serendipities += 1;
            }
            if serendipities >= 3 {
                let range = Solution::range((value, [a]), (value, [b])).with_objects([Some(named)]);
                found.add_sorted(&range, SortKey::ByFirstParameter, Join::Touching);
                break;
            }
            let point = Solution::point(value, [t]).with_objects([Some(named)]);
            found.add_sorted(&point, SortKey::ByValueWithParameter, Join::Touching);
        }
    }
    Ok(found
        .solutions()
        .iter()
        .map(|s| (s.start().param(0), s.start().value))
        .collect())
}
