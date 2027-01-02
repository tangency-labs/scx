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
//! The verdict is the shape's, not the parameter's: each piece is read from its own start and in
//! fractions of its length ([`least`], row `PF14038`), so a curve whose knots are shifted or
//! scaled is read alike. Its tolerance is not: past a parameter length of 1 test 14's shrinks as
//! the length grows ([`super::bounded_radius_tol`], row PF4510, kept on purpose), so there a curve
//! whose knots are scaled up is held to a smaller radius.
//!
//! Every answer is a sample: a least between guesses that no Brent search reaches is missed.
//! The edge owes `Owed::SampledCurveMinimum`; a re-run under `Proofs::Prove` proves it.

use std::sync::Arc;

use scx_algo::local_solve1d::{Goal, LocalSolve1d, Outcome, SolverAlgorithm};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::math::{BIG_DOUBLE, EFF_ZERO, EFF_ZERO_SQ, EFF_ZERO_SQRT};
use scx_num::tol::{in_tol, is_zero};
use scx_nurbs::{Approach, NurbsCurve};

use super::minimum::NoValue;
use super::{
    Breaks, EndSupport, Io, Run, ShapeCheck, ShapeTest, ShapeVerdict, Undecided, cross, norm,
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
pub(super) struct Tests<'a> {
    /// Test 14 is decided independently on the used conic.
    pub(super) conic: bool,
    /// Test 12's speed tolerance.
    pub(super) tol: f64,
    /// Test 14's radius tolerance (row PF4510).
    pub(super) radius_tol: f64,
    /// The control box's diagonal.
    pub(super) size: f64,
    /// The curve's ends that are zero-speed ends it may stop at.
    pub(super) stops: [bool; 2],
    /// The curve's distinct inner knots, in order.
    pub(super) breaks: &'a Breaks,
    /// Every failure is listed (one a test, as the pin reports), not only the first.
    pub(super) every: bool,
}

/// The scan's own answer to a failure ([`tests_12_14`]).
type Fail<'a> =
    dyn FnMut(ShapeTest, f64, bool, &mut Budget) -> Result<Option<[f64; 2]>, super::Ended> + 'a;

/// Tests 12 and 14 by the pin's sampled minimiser (module docs). `fail(test, at, kept)` is the
/// scan's: `Err` is its answer; `Ok` where the failure was listed (`every`) or passed over, with
/// the stretch it was passed over with, if with one ([`super::Pass`]).
pub(super) fn tests_12_14(
    licence: &Licence<'_>,
    check: &ShapeCheck,
    tests: &Tests<'_>,
    fail: &mut Fail<'_>,
    note: &mut dyn FnMut(ShapeTest, Undecided),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ShapeVerdict>, PropertyError> {
    let c = &*check.curve;
    let domain = c.domain();
    let len = domain.length();
    let (lo_t, hi_t) = (domain.min(), domain.max());
    // the pin's zero speed for a curve of mean speed 1 or more, and in proportion for a slower
    // one, which its long parameter makes slow everywhere
    let still = EFF_ZERO * (tests.size / len).min(1.0);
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
    let breaks = tests.breaks;
    // perf: both goals in one pass first, as the certified scan screens a run; only where
    // that fails is each test screened on its own, as the pin does
    let both = whole.enclosed_clears(breaks, tests.tol, tests.radius_tol, budget, stop)?;
    let speed_clears = both || whole.enclosed_clears(breaks, tests.tol, 0.0, budget, stop)?;
    let radius_clears = tests.conic
        || both
        || whole.enclosed_clears(breaks, f64::MIN_POSITIVE, tests.radius_tol, budget, stop)?;

    // Test 12: the answers in order, those on the curve's ends skipped.
    let near = edge.min(2.0 * EFF_ZERO * len);
    let speeds = if speed_clears {
        Vec::new()
    } else {
        let tol = tests.tol * tests.tol;
        least(
            licence,
            &curve,
            Least::Speed,
            domain,
            tol,
            still,
            budget,
            stop,
        )?
    };
    for Place { at, off, .. } in speeds {
        if off.iter().any(|&o| o <= near) {
            continue;
        }
        if let Err(v) = fail(ShapeTest::Speed, at, true, budget) {
            return v.answer().map(Some);
        }
        // listed: the pin reports one problem
        if tests.every {
            break;
        }
    }

    let radii = if radius_clears {
        Vec::new()
    } else {
        least(
            licence,
            &curve,
            Least::Radius,
            domain,
            tests.radius_tol,
            still,
            budget,
            stop,
        )?
    };
    // The objective has no value at a stop, so the search cannot answer there: a straight stop
    // whose limit radius is proved below the tolerance is read by itself (row `PF6634`).
    if !radius_clears {
        for (end, at) in [lo_t, hi_t].into_iter().enumerate() {
            if tests.stops.get(end) == Some(&true)
                && check.stops_straight(end)
                && check.tight_stop(end, tests.radius_tol)
            {
                if let Err(v) = fail(ShapeTest::Radius, at, true, budget) {
                    return v.answer().map(Some);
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
    let mut grown = [None; 2];
    let mut open = [None, None];
    if !radii.is_empty() {
        for (end, slot) in grown.iter_mut().enumerate() {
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
    let growth = |off: [f64; 2]| (grown.iter().zip(off)).any(|(s, o)| s.is_some_and(|s| o <= s));
    let mut passed = Vec::new();
    for Place { at, off, .. } in radii {
        if growth(off) {
            continue;
        }
        // what the search reads beside an end that only rounds to a stop is that rounding,
        // neither a finding nor a pass, unless the curve is proved to bend there by itself (row
        // `PF9038`)
        let mut at = at;
        let end = open
            .iter()
            .zip([lo_t, hi_t].into_iter().zip(off))
            .enumerate()
            .find_map(|(end, (o, (t, off)))| {
                let near = o.as_ref().filter(|o| off <= o.past)?;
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
        match fail(ShapeTest::Radius, at, true, budget) {
            Ok(stretch) => passed.extend(stretch),
            Err(v) => return v.answer().map(Some),
        }
        if tests.every {
            break;
        }
    }
    // The search answers one least a piece, so a piece that holds an end of a stretch passed over
    // is searched again beside it (row PF11407).
    if passed.is_empty() {
        return Ok(None);
    }
    let cuts = pieces(&curve, domain)?;
    let mut sides = Vec::new();
    for [from, to] in passed {
        // each end's own piece, where the end is inside it
        for (at, before) in [(from, true), (to, false)] {
            let next = cuts.partition_point(|&k| k <= at);
            let piece = (
                next.checked_sub(1).and_then(|i| cuts.get(i)),
                cuts.get(next),
            );
            if let (Some(&a), Some(&b)) = piece
                && a < at
            {
                let (x, y) = if before { (a, at) } else { (at, b) };
                sides.extend(Extent1d::new(x, y));
            }
        }
    }
    while let Some(over) = sides.pop() {
        for Place { at, off, .. } in least(
            licence,
            &curve,
            Least::Radius,
            over,
            tests.radius_tol,
            still,
            budget,
            stop,
        )? {
            if growth(off) {
                continue;
            }
            let stretch = match fail(ShapeTest::Radius, at, true, budget) {
                Ok(stretch) => stretch,
                Err(v) => return v.answer().map(Some),
            };
            if let Some([from, to]) = stretch {
                let beside = [(over.min(), from), (to, over.max())];
                let real = beside.into_iter().filter(|(a, b)| a < b);
                sides.extend(real.filter_map(|(a, b)| Extent1d::new(a, b)));
            }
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
/// `c` ending at `end`. A speed of `still` or less is none.
fn objective(
    _: &Licence<'_>,
    c: &NurbsCurve<3>,
    which: Least,
    t: f64,
    end: f64,
    still: f64,
) -> Result<(f64, f64), NoValue> {
    let side = if t >= end {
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
            if in_tol(b, still) {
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

/// An answer of [`least`] below its tolerance.
#[derive(Clone, Copy, Debug)]
struct Place {
    /// The piece's number plus the fraction of the piece.
    number: f64,
    /// The curve's parameter there. Where it rounds to the end of a piece it lies inside of, the
    /// number before that end: a reader takes the span above it.
    at: f64,
    /// The objective's value.
    value: f64,
    /// How far it lies from the curve's start and end, not read from `at`, which is rounded.
    off: [f64; 2],
}

/// Two answers this near, against the length of a piece, with values within [`SAME_VALUE`], are
/// one (the pin's `IdenticalSolutions`, which takes it of the whole curve's parameter).
const SAME_PLACE: f64 = 1e-4;

/// The part of the tolerance two values are the same within (the pin's `SM_EFF_ZERO_SQRT`, a
/// length, where the tolerance is a micrometre: a curve of 10 mm).
const SAME_VALUE: f64 = 1e-3;

/// The places below `tol` that the pin's `GlobalPropertyAnalysis` finds minimising `which` on
/// `curve` over `over` (module docs): the least first, but of those within [`SAME_VALUE`] of it
/// the first along the curve, then the others by value. A speed of `still` or less is none.
///
/// Each piece is searched as a curve of its own whose parameter runs from 0
/// ([`NurbsCurve::piece_from`]), in fractions of it. The solver's steps and thresholds are
/// lengths of the parameter, and far from the parameter 0 a short piece holds few floats or
/// none; so neither where a piece lies nor how long its knots make it changes what is found.
///
/// The pin makes a piece a range where three guesses are themselves the answer, with the value
/// of one of them, and a range takes in the points and ranges it meets whatever their values.
/// A tighter place was lost in it. Here such a piece is one answer only where its
/// values agree, and no piece's answer takes in another's.
///
/// One piece's units of the budget per piece: at most five answers a piece are held and sorted.
#[allow(clippy::too_many_arguments)]
fn least(
    licence: &Licence<'_>,
    curve: &Curve,
    which: Least,
    over: Extent1d,
    tol: f64,
    still: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Place>, PropertyError> {
    let (Curve::Nurbs(c), Some(unit)) = (curve, Extent1d::new(0.0, 1.0)) else {
        return Ok(Vec::new());
    };
    let domain = c.domain();
    let units = enclosure_units(curve);
    let solve = LocalSolve1d {
        domain: ParamDomain::Bounded(unit),
        algorithm: SolverAlgorithm::Brent(Goal::Minimize),
        desired_accuracy: EFF_ZERO_SQ,
        acceptable_accuracy: EFF_ZERO_SQRT,
        ..LocalSolve1d::new()
    };
    let hair = SAME_VALUE * tol;
    let same = |x: f64, y: f64| (x - y).abs() <= hair;
    let mut found: Vec<Place> = Vec::new();
    for (i, w) in pieces(curve, over)?.windows(2).enumerate() {
        let [a, b] = *w else { continue };
        charge_units(budget, stop, units)?;
        // perf: a copy of the piece's own points, beside some fifty readings of it
        let piece = c.piece_from(a, b).ok_or(PropertyError::Breaks)?;
        let len = b - a;
        let f = |s: f64| {
            let (v, d) = objective(licence, &piece, which, len * s, len, still)?;
            Ok::<_, NoValue>((v, d * len))
        };
        let mut answers: Vec<(f64, f64)> = Vec::with_capacity(5);
        let mut serendipities = 0;
        for (k, guess) in [0.5, 0.0, 1.0, 0.25, 0.75].into_iter().enumerate() {
            let (s, root) = match solve.solve(f, guess) {
                Ok(Outcome::Root(s)) => (s, true),
                Ok(Outcome::Best(s)) => (s, false),
                // another guess (a higher derivative may be zero here)
                Err(_) => continue,
            };
            // a minimisation's stop point is its answer where it has a value there
            match f(s).ok().map(|(v, _)| v) {
                Some(v) if root || (v.is_finite() && v.abs() < BIG_DOUBLE) => answers.push((s, v)),
                // nothing from the middle: nothing in the piece
                _ if k == 0 => break,
                _ => continue,
            }
            if (guess - s).abs() <= EFF_ZERO {
                serendipities += 1;
            }
            if serendipities >= 3 {
                let least = answers.iter().map(|x| x.1).fold(f64::INFINITY, f64::min);
                if answers.iter().all(|&(_, v)| same(v, least)) {
                    answers = vec![(0.0, least)];
                }
                break;
            }
        }
        for (s, value) in answers {
            // a value that is no number is no answer above the tolerance
            if value >= tol {
                continue;
            }
            let number = i as f64 + s;
            let at = if s >= 1.0 {
                b
            } else {
                (a + len * s).min(b.next_down())
            };
            let off = [
                (a - domain.min()) + len * s,
                (domain.max() - b) + len * (1.0 - s),
            ];
            let new = Place {
                number,
                at,
                value,
                off,
            };
            // this piece's answers and those at the end of the one before: ten at most
            let held = (found.iter_mut().rev())
                .take_while(|h| h.number >= i as f64 - SAME_PLACE)
                .find(|h| (h.number - number).abs() <= SAME_PLACE && same(h.value, value));
            match held {
                Some(held) if value < held.value => *held = new,
                Some(_) => {}
                None => found.push(new),
            }
        }
    }
    found.sort_by(|x, y| (x.value.total_cmp(&y.value)).then(x.number.total_cmp(&y.number)));
    let least = found.first().map_or(0.0, |x| x.value);
    let ties = found.partition_point(|x| x.value <= least + hair);
    if let Some(ties) = found.get_mut(..ties) {
        ties.sort_by(|x, y| x.number.total_cmp(&y.number));
    }
    Ok(found)
}
