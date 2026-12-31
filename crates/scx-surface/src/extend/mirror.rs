// Written for solidcorex. Apache-2.0.
//! The distance solve of the pin's `Surface::extended_by_distance` (`surface/extend.rs`) for
//! the constructions made by [`SideRows::grown`] and [`SideRows::ruled_product`] one
//! parameter step at a time: Tangent, Curvature and Ruled, and Natural at the net's end (the
//! rows' own continuation, PF1866).
//!
//! The extension parameter `e` is solved so that the length across the side at the middle of
//! the face box, from the side to the extension's end, is the distance `d`: bracketed by
//! scaling the ask by `d` over what it gave, overshooting by a margin that doubles each try,
//! then Illinois false position on the enclosures' middles, until an enclosure is measured to
//! the stop and lies within it of `d` ([`Says::Met`]). Each ask is made afresh: a mirror's
//! rows past the side change with the step (the steps mirror the last), so no one curve
//! carries every ask, as the Natural continuation's does.
//!
//! **Measured.** The length is the grown surface's length across the side at the box's
//! middle, [`NurbsSurface::length_across_side`] (the pin's), its leaves cut to `REL = STOP / 2`
//! of their own length. It is measured to the stop (the pin's `exact`) where every leaf
//! converged, its truncation part is at most `STOP d` and its rounding part at most `1e-6 d`
//! (`ROUNDING`); the construction's own rounding bound ([`SideExtension::extension`]) must
//! also be at most `1e-6 d`. A length past the measure's leaf budget
//! ([`AcrossError::Leaves`]) is no measurement, as a leaf not converged.
//!
//! **Refusals**, each naming a distance that works where one was found (one extension of that
//! length was measured to the stop; asking for it solves anew):
//! - a weight not positive past the side bounds the bracket; where even the longest positive
//!   ask is short of `d`, [`SurfaceError::WeightVanishes`], naming the longest workable
//!   distance found by backing off from it;
//! - a length not measured to the stop bounds the bracket where a shorter measured ask reaches
//!   `d`; otherwise, and where every ask runs short and the length saturates (a Ruled net
//!   whose rows' end weight ratios differ), [`SurfaceError::NotExact`]. Ruled then tries the
//!   ruled surface itself ([`SideRows::ruled_product`]), which reaches any distance, and names
//!   the longer of the two forms' distances where that is refused too;
//! - a distance the side's least step is proved past ([`SideRows::least_step`]) is below the
//!   side's resolution: [`SurfaceError::BelowLeastStep`] (the pin answers `None`, the side
//!   left as it is).
//!
//! | solidcore at the pin (`surface/extend.rs`) | here |
//! |---|---|
//! | `solve`, `reaches`, `finish`, `Moved`, `Asked`, `Try`, `Made` | [`solve`] and its private names |
//! | `exact`, `Says`, `says`, `stop_allowance`, `workable` | [`exact`], [`Says`], [`says`], [`allowance`], [`workable`], on an [`Across`] |
//! | `below_resolution`, `below_least_step` | [`below_least_step`] |
//! | `Surface::length_across_side` (the `Across` enclosure, its truncation and rounding parts) | [`NurbsSurface::length_across_side`] on the grown surface |
//! | `keeps` (the source's net kept bit for bit) | not here: [`SideRows::grown`] keeps it, tested there |

// `!(lo < m && m < hi)` is the test that stops on a NaN too, as the pin's.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::cmp::Ordering;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{
    Across, AcrossError, Boundary, ExactContinuity, Growth, NurbsSurface, ParamAxis, SideExtension,
    SideRows,
};

use super::{ByDistance, ContinueAs, Continuity, Extended, Joint};
use crate::{Result, Surface, SurfaceError};

/// The pin's `STOP`: the length is met within this share of the distance.
const STOP: f64 = super::ACROSS_STOP;

/// The pin's `REL`: the bracket is halved to this share of the distance.
const REL: f64 = 0.5 * STOP;

/// The pin's `ROUNDING`: the rounding a measured length and the construction may carry, as
/// a share of the distance.
const ROUNDING: f64 = 1e-6;

/// The pin's `SOLVE_TRIES`: Illinois steps after the bracket.
const SOLVE_TRIES: usize = 200;

/// The pin's `BACK_OFFS`: asks backing off from the longest positive one.
const BACK_OFFS: usize = 30;

/// The pin's `BISECTIONS`: halvings to find the longest positive or workable ask.
const BISECTIONS: usize = 60;

/// An extension made: its surface (none where its net overflowed) and the construction's
/// rounding bound (infinite: none).
type Made<S = SideExtension> = (Option<S>, f64);

/// Makes the extension an ask gives, on the budget given.
type Makes<'a, S> = &'a dyn Fn(f64, &mut Budget) -> Result<Option<Made<S>>>;

/// An ask made: the ask, its extension and its length (none: not measured).
type Asked<S = SideExtension> = (f64, Made<S>, Option<Across>);

/// An ask and its length's middle less the distance.
type Try = Option<(f64, f64)>;

/// Whether a length `b` of an extension whose bound is `extension` is measured to the stop at
/// `d` (the pin's `exact`): every leaf converged, its truncation part at most `STOP d`, and
/// its rounding part and the bound each at most `1e-6 d`.
fn exact(b: &Across, extension: f64, d: f64) -> bool {
    b.converged
        && b.truncation <= STOP * d
        && b.rounding <= ROUNDING * d
        && extension <= ROUNDING * d
}

/// How near `d` a length counts as at `d` (the pin's `stop_allowance`): the stop, or the
/// enclosure's own truncation and rounding parts where wider.
fn allowance(b: &Across, d: f64) -> f64 {
    (STOP * d).max(b.truncation + b.rounding)
}

/// What a length proves of the distance.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Says {
    /// Measured to the stop, within its allowance of `d`.
    Met,
    /// Proved short of `d`, by its middle less `d`.
    Short(f64),
    /// Proved past `d`, by its middle less `d`.
    Past(f64),
    /// It holds `d` but is not measured to the stop, or it is no measurement.
    Unproved,
}

/// What the length `b` (none: no measurement) of an extension whose bound is `extension`
/// proves of `d` (the pin's `says`).
fn says(b: Option<&Across>, extension: f64, d: f64) -> Says {
    let Some(b) = b else {
        return Says::Unproved;
    };
    if !b.converged || !extension.is_finite() {
        return Says::Unproved;
    }
    let tol = allowance(b, d);
    if exact(b, extension, d) && b.lower >= d - tol && b.upper <= d + tol {
        Says::Met
    } else if b.upper < d {
        Says::Short(b.mid() - d)
    } else if b.lower > d {
        Says::Past(b.mid() - d)
    } else {
        Says::Unproved
    }
}

/// The distance an ask works for, where its length is measured to the stop at its own lower
/// end (the pin's `workable`): asking for that distance is met by this very extension.
fn workable(b: Option<&Across>, extension: f64) -> Option<f64> {
    let l = b?.lower;
    (l > 0.0 && says(b, extension, l) == Says::Met).then_some(l)
}

/// Whether the length `b` is measured and proved to reach `d` within its allowance (the pin's
/// `reaches`): at the least step, the shortest the side carries.
fn reaches(b: Option<&Across>, extension: f64, d: f64) -> bool {
    b.is_some_and(|b| b.converged && extension.is_finite() && b.lower >= d - allowance(b, d))
}

/// The side's least step made and measured is proved past `d` (the pin's `below_least_step`
/// with `below_resolution`).
fn below_least_step<S>(
    made: Makes<'_, S>,
    across: &dyn Fn(&Made<S>) -> Result<Option<Across>>,
    least: f64,
    d: f64,
    budget: &mut Budget,
) -> Result<bool> {
    Ok(match made(least, budget)? {
        Some(s) => matches!(says(across(&s)?.as_ref(), s.1, d), Says::Past(_)),
        None => false,
    })
}

/// How many times as far as at its last speed an extension is taken to run in the rest of a
/// bracket ([`out_of_reach`]). Towards a place a round's ball stops at, a foot's speed may grow
/// without end. Where it is `x^(p - 1)` itself, `x` the parameter left, the length left is `1 / p` times
/// the speed by `x`: a fold has `p = 1/2`, and this holds down to `p = 1/8`. Of any other speed it is an
/// estimate: how fast it grows at the end says nothing of the way there. So it only refuses.
const RUSH: f64 = 8.0;

/// How fast the length runs, where a longer ask runs on from a shorter one, the same surface (a
/// blend's spine; a mirror's rows change with the ask).
struct RunsOn<'a> {
    /// At the side.
    side: f64,
    /// At the end of an ask, read without making it (`None`: nothing there).
    at: &'a dyn Fn(f64, &mut Budget) -> Result<Option<f64>>,
}

/// Whether no ask less than `left` past one that ran `ran` is taken to reach `d`, the end of that one
/// running at `speed` ([`RUSH`]; an estimate, of a refusal only).
fn out_of_reach(ran: f64, speed: f64, left: f64, d: f64) -> bool {
    ran + RUSH * speed * left < d
}

/// The extension parameter solved for the distance `d` (module docs; the pin's `solve`).
///
/// `runs` is given where a longer ask runs on from a shorter one. The first ask is then the one that
/// goes `d` at the side's speed, as the pin's (`ask_at_speed`), the least step is not made first where
/// it is [`out_of_reach`] (an ask that comes down to it and is past `d` is refused all the same), and a search for the longest ask that works ends once the rest of its
/// bracket is: read from the speed at an ask's end before the ask is made, and from its length after.
///
/// # Errors
///
/// [`SurfaceError::BelowLeastStep`], [`SurfaceError::WeightVanishes`],
/// [`SurfaceError::NotExact`] and [`SurfaceError::NotReached`] (module docs); those of the
/// construction and the measure.
#[allow(clippy::too_many_lines)]
fn solve<S>(
    made: Makes<'_, S>,
    across: &dyn Fn(&Made<S>) -> Result<Option<Across>>,
    runs: Option<&RunsOn<'_>>,
    least: f64,
    range: f64,
    d: f64,
    budget: &mut Budget,
) -> Result<(Made<S>, Across)> {
    let far = runs.is_some_and(|r| out_of_reach(0.0, r.side, least, d));
    if !far && below_least_step(made, across, least, d, budget)? {
        return Err(SurfaceError::BelowLeastStep { distance: d });
    }
    let finish = |s: Made<S>, b: Option<Across>| -> Result<(Made<S>, Across)> {
        let b = b.ok_or(SurfaceError::Defect {
            reason: "a length met is a length measured",
        })?;
        Ok((s, b))
    };
    // the first ask: the parameter range times d over the source's length across it, or at the
    // side's speed
    let at_speed = runs
        .map(|r| d / r.side)
        .filter(|e| e.is_finite() && *e > 0.0);
    let mut ask = if let Some(e) = at_speed {
        e.max(least)
    } else if let Some(s) = made(range, budget)? {
        let l = across(&s)?.map_or(0.0, |b| b.mid());
        if l > 0.0 && l.is_finite() {
            (range * d / l).max(least)
        } else {
            range
        }
    } else {
        range
    };
    // the longest ask below `e` measured to the stop at its own length, by halving, stopping
    // at one that reaches d: its ask, its length's lower end and its middle
    let longest_workable = |e: f64, budget: &mut Budget| -> Result<Option<(f64, f64, f64)>> {
        let (mut lo, mut hi) = (0.0_f64, e);
        let mut found = None;
        for _ in 0..BISECTIONS {
            let m = (0.5 * (lo + hi)).max(least);
            if !(m > lo && m < hi) {
                break;
            }
            let at = match made(m, budget)? {
                Some(s) => {
                    let b = across(&s)?;
                    if m <= least && matches!(says(b.as_ref(), s.1, d), Says::Past(_)) {
                        return Err(SurfaceError::BelowLeastStep { distance: d });
                    }
                    workable(b.as_ref(), s.1).map(|l| (l, b.map_or(0.0, |b| b.mid())))
                }
                None => None,
            };
            if let Some((l, mid)) = at {
                lo = m;
                found = Some((m, l, mid));
                if l >= d {
                    break;
                }
            } else {
                hi = m;
            }
        }
        Ok(found)
    };
    // the longest ask known to give positive weights, and the shortest known not to
    let (mut good, mut bad) = (0.0_f64, f64::INFINITY);
    // an ask, or the longest positive one below it where its weights are not
    let mut try_ask = |e: f64, budget: &mut Budget| -> Result<Asked<S>> {
        let e = if e >= bad { 0.5 * (good + bad) } else { e }.max(least);
        if let Some(s) = made(e, budget)? {
            good = good.max(e);
            let b = across(&s)?;
            return Ok((e, s, b));
        }
        bad = e;
        let (mut lo, mut hi) = (good, e);
        for _ in 0..BISECTIONS {
            let m = (0.5 * (lo + hi)).max(least);
            if !(m > lo && m < hi) {
                break;
            }
            let speed = match runs {
                Some(r) => (r.at)(m, budget)?.map(|v| v.max(r.side)),
                None => None,
            };
            if speed.is_some_and(|v| out_of_reach(0.0, v, hi, d)) {
                return Err(SurfaceError::WeightVanishes { workable: None });
            }
            if let Some(s) = made(m, budget)? {
                lo = m;
                if let Some(speed) = speed
                    && let Some(b) = across(&s)?
                    && out_of_reach(b.upper, speed, hi - m, d)
                {
                    let workable = workable(Some(&b), s.1);
                    return Err(SurfaceError::WeightVanishes { workable });
                }
            } else {
                hi = m;
            }
        }
        good = lo;
        bad = hi;
        let longest = if lo > 0.0 { made(lo, budget)? } else { None };
        let Some(s) = longest else {
            return Err(SurfaceError::WeightVanishes { workable: None });
        };
        let b = across(&s)?;
        if matches!(says(b.as_ref(), s.1, d), Says::Met | Says::Past(_)) {
            return Ok((lo, s, b));
        }
        // not proved to reach d at the longest positive ask: the asks backing off from it are
        // measured; one measured to the stop that reaches d bounds the solve from above, else
        // the refusal names the longest workable one
        let mut longest = workable(b.as_ref(), s.1);
        let mut reaching: Option<Asked<S>> = None;
        let mut back = 0.5;
        // where the asks run on from one another, those below one short of `d` are shorter still
        let below = runs.is_some() && longest.is_some() && b.as_ref().is_some_and(|b| b.upper < d);
        for _ in 0..if below { 0 } else { BACK_OFFS } {
            let ask = (lo * (1.0 - back)).max(least);
            if let Some(s) = made(ask, budget)? {
                let b = across(&s)?;
                if let Some(l) = workable(b.as_ref(), s.1) {
                    longest = Some(longest.map_or(l, |x: f64| x.max(l)));
                    let tighter = reaching
                        .as_ref()
                        .and_then(|r| r.2.as_ref())
                        .is_none_or(|r| l < r.lower);
                    let meets = says(b.as_ref(), s.1, d) == Says::Met;
                    if (l >= d || meets) && tighter {
                        reaching = Some((ask, s, b));
                    }
                }
            }
            back *= 0.5;
        }
        if let Some(r) = reaching {
            return Ok(r);
        }
        if longest.is_none()
            && let Some((m, l, _)) = longest_workable(lo, budget)?
        {
            if l >= d
                && let Some(s) = made(m, budget)?
            {
                let b = across(&s)?;
                return Ok((m, s, b));
            }
            longest = Some(l);
        }
        Err(SurfaceError::WeightVanishes { workable: longest })
    };
    // an ask not measured to the stop: the longest ask below it that is. Reaching d it bounds
    // the bracket from above; short of d the extension is refused naming its distance.
    let unproved = |e: f64, budget: &mut Budget| -> Result<(f64, f64)> {
        match longest_workable(e, budget)? {
            Some((m, l, mid)) if l >= d => Ok((m, mid - d)),
            other => Err(SurfaceError::NotExact {
                workable: other.map(|(_, l, _)| l),
            }),
        }
    };
    let (mut short, mut past): (Try, Try) = (None, None);
    // the longest short ask's distance measured to the stop: what a saturating length reaches
    let mut reach: Option<f64> = None;
    let mut overshoot = 1e-6;
    for _ in 0..super::BRACKET_TRIES {
        let (made_ask, s, b) = try_ask(ask, budget)?;
        ask = made_ask;
        let f = match says(b.as_ref(), s.1, d) {
            Says::Met => return finish(s, b),
            // the least step, where it was not made first
            Says::Past(_) if ask <= least => {
                return Err(SurfaceError::BelowLeastStep { distance: d });
            }
            Says::Unproved if ask <= least && reaches(b.as_ref(), s.1, d) => {
                return finish(s, b);
            }
            Says::Short(f) => {
                short = Some((ask, f));
                if let Some(l) = workable(b.as_ref(), s.1) {
                    reach = Some(reach.map_or(l, |r: f64| r.max(l)));
                }
                f
            }
            Says::Past(f) => {
                past = Some((ask, f));
                f
            }
            Says::Unproved => {
                let (x, f) = unproved(ask, budget)?;
                past = Some((x, f));
                ask = x;
                f
            }
        };
        if short.is_some() && past.is_some() {
            break;
        }
        // scaled by d over what it gave, overshooting by a margin that doubles each try
        let got = f + d;
        overshoot *= 2.0;
        let push = 1.0 + overshoot;
        ask = if got > 0.0 {
            if got < d {
                ask * d / got * push
            } else {
                ask * d / got / push
            }
        } else {
            2.0 * ask
        };
        if !ask.is_finite() {
            break;
        }
    }
    let (Some((mut lo, mut flo)), Some((mut hi, mut fhi))) = (short, past) else {
        // every ask short of d, the length saturating: refused, naming the longest reached
        if past.is_none() && reach.is_some() {
            return Err(SurfaceError::NotExact { workable: reach });
        }
        return Err(SurfaceError::NotReached { distance: d });
    };
    // which end of the bracket moved last: Some(true) the low end
    let mut moved: Option<bool> = None;
    for _ in 0..SOLVE_TRIES {
        let x = hi - fhi * (hi - lo) / (fhi - flo);
        let inside = |x: f64| x > lo.min(hi) && x < lo.max(hi);
        let x = if inside(x) { x } else { 0.5 * (lo + hi) };
        if !inside(x) {
            // the bracket closed on two neighbouring asks, one short and one past, none
            // meeting d: the net's lengths jump over it
            return Err(SurfaceError::NotExact { workable: reach });
        }
        let (x, s, b) = try_ask(x, budget)?;
        let (x, f) = match says(b.as_ref(), s.1, d) {
            Says::Met => return finish(s, b),
            Says::Short(f) => {
                if let Some(l) = workable(b.as_ref(), s.1) {
                    reach = Some(reach.map_or(l, |r: f64| r.max(l)));
                }
                (x, f)
            }
            Says::Past(_) if x <= least => {
                return Err(SurfaceError::BelowLeastStep { distance: d });
            }
            Says::Past(f) => (x, f),
            Says::Unproved => unproved(x, budget)?,
        };
        if f < 0.0 {
            (lo, flo) = (x, f);
            if moved == Some(true) {
                fhi *= 0.5;
            }
            moved = Some(true);
        } else {
            (hi, fhi) = (x, f);
            if moved == Some(false) {
                flo *= 0.5;
            }
            moved = Some(false);
        }
    }
    Err(SurfaceError::NotReached { distance: d })
}

/// The direction across `side`.
const fn across_axis(side: Boundary) -> ParamAxis {
    match side {
        Boundary::UMin | Boundary::UMax => ParamAxis::U,
        Boundary::VMin | Boundary::VMax => ParamAxis::V,
    }
}

const fn is_high(side: Boundary) -> bool {
    matches!(side, Boundary::UMax | Boundary::VMax)
}

/// `n` continued past side `side` of its face box `dom` by `distance` as `how` says, a
/// mirror, a ruled span or the rows' Natural continuation ([`super::extend_by_distance`]), the
/// length across measured at the middle of `measured`'s side (`dom` but for a piece of the
/// surface, [`super::extend_by_distance_at`]).
///
/// # Errors
///
/// [`SurfaceError::SideNotAtFormEnd`] where `dom`'s side is not the end of the net; those of
/// [`SideRows::of`] and [`SideRows::grown`]; [`solve`]'s.
pub(super) fn by_distance(
    n: &NurbsSurface<3>,
    dom: Extent2d,
    measured: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
) -> Result<ByDistance> {
    let axis = across_axis(side);
    let high = is_high(side);
    let rows = SideRows::of(n, side)?;
    // straight rows: the mirror and Ruled are the same lines, and Ruled's form of them is not
    // held back by growing weights (the pin's switch in `extended_by_distance_from`, #30942)
    let how = if how == ContinueAs::Tangent && rows.is_straight() {
        ContinueAs::Ruled
    } else {
        how
    };
    let construction = match how {
        ContinueAs::Natural => ExactContinuity::Natural,
        ContinueAs::Tangent => ExactContinuity::Tangent,
        ContinueAs::Curvature => ExactContinuity::Curvature,
        ContinueAs::Ruled => ExactContinuity::Ruled,
    };
    let end = rows.end()?;
    let span = match axis {
        ParamAxis::U => dom.x_interval(),
        ParamAxis::V => dom.y_interval(),
    };
    let at = if high { span.max() } else { span.min() };
    if at.partial_cmp(&end) != Some(Ordering::Equal) {
        return Err(SurfaceError::SideNotAtFormEnd { at, end });
    }
    let made = |product: bool, e: f64| -> Result<Option<Made>> {
        let grown = if product {
            rows.ruled_product(e)?
        } else {
            rows.grown(construction, e)?
        };
        Ok(match grown {
            Growth::Grown(x) => {
                let bound = x.extension;
                Some((Some(*x), bound))
            }
            Growth::WeightNotPositive => None,
            Growth::Unproved => Some((None, f64::INFINITY)),
        })
    };
    let across = |m: &Made| -> Result<Option<Across>> {
        let Some(x) = &m.0 else {
            return Ok(None);
        };
        match x.surface.length_across_side(&measured, side, REL) {
            Ok(b) => Ok(Some(b)),
            // past the measure's leaf budget: no measurement, as a leaf not converged
            Err(AcrossError::Leaves) => Ok(None),
            Err(e) => Err(SurfaceError::AcrossSide(e)),
        }
    };
    let least = rows.least_step()?;
    let range = rows.range()?;
    let unpaid = &mut Budget::unlimited();
    let solved = match solve(
        &|e, _| made(false, e),
        &across,
        None,
        least,
        range,
        distance,
        unpaid,
    ) {
        // past the rows' reach: the ruled surface itself, or the refusal naming the longer of
        // the two forms' distances
        Err(SurfaceError::NotExact { workable: named })
            if how == ContinueAs::Ruled && rows.has_product_form() =>
        {
            match solve(
                &|e, _| made(true, e),
                &across,
                None,
                least,
                range,
                distance,
                unpaid,
            ) {
                Err(SurfaceError::NotExact { workable: reached }) => Err(SurfaceError::NotExact {
                    workable: match (named, reached) {
                        (Some(x), Some(y)) => Some(x.max(y)),
                        (x, y) => x.or(y),
                    },
                }),
                other => other,
            }
        }
        other => other,
    };
    let ((grown, extension), length) = solved?;
    let grown = grown.ok_or(SurfaceError::Defect {
        reason: "a length met is a surface made",
    })?;
    // a bound that is not finite certifies nothing of the extension
    if !extension.is_finite() {
        return Err(SurfaceError::NotExact { workable: None });
    }
    let reached = grown.surface.domain();
    let new = match axis {
        ParamAxis::U => reached.x_interval(),
        ParamAxis::V => reached.y_interval(),
    };
    let grown_span = if high {
        Extent1d::new(span.min(), new.max())
    } else {
        Extent1d::new(new.min(), span.max())
    }
    .ok_or(SurfaceError::Defect {
        reason: "a grown surface's domain reaches past the side",
    })?;
    let to = match axis {
        ParamAxis::U => Extent2d::from_intervals(grown_span, dom.y_interval()),
        ParamAxis::V => Extent2d::from_intervals(dom.x_interval(), grown_span),
    };
    // Natural carries the end piece's own polynomial on past the side.
    let continuity = match how {
        ContinueAs::Natural => Continuity::SamePiece,
        ContinueAs::Curvature => Continuity::Curvature,
        ContinueAs::Tangent | ContinueAs::Ruled => Continuity::Tangent,
    };
    Ok(ByDistance {
        extended: Extended {
            surface: Surface::Nurbs(Arc::new(grown.surface)),
            joints: vec![Joint {
                axis,
                at: end,
                continuity,
            }],
        },
        to,
        bound: (length.upper - distance).max(distance - length.lower),
        extension: Some(extension),
        source: grown.source,
        retried: None,
    })
}

/// Whether side `side` of `n`'s face box `dom` is the end of its net, so the side's rows make
/// its extensions ([`SideRows::of`]); `false` where the rows are not made (a side not clamped).
pub(super) fn at_form_end(n: &NurbsSurface<3>, dom: Extent2d, side: Boundary) -> bool {
    let Ok(end) = SideRows::of(n, side).and_then(|rows| rows.end()) else {
        return false;
    };
    let span = match across_axis(side) {
        ParamAxis::U => dom.x_interval(),
        ParamAxis::V => dom.y_interval(),
    };
    let at = if is_high(side) {
        span.max()
    } else {
        span.min()
    };
    at.partial_cmp(&end) == Some(Ordering::Equal)
}

/// Where a Natural continuation closes a full turn on the side's edge rows (the pin's
/// `Turn`, solidcore#3481).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Turn {
    /// The source's edge row makes the turn already (the turn is within the side's least step).
    Closed,
    /// The length across the side at the turn, enclosed (lower, upper).
    Across(f64, f64),
}

/// Where Natural closes a full turn on the side's edge rows of `n`
/// ([`SideRows::natural_turn`]), the length across measured at the middle of `measured`'s
/// side (the pin's `natural_turn_across` with `turn_across`). `None` where it is not proved:
/// `dom`'s side is not the net's end, no edge row is one ellipse's arc, the extension there
/// is not made or its length not measured to a converged enclosure.
///
/// The probe's own errors are that too, as the pin's (it decides nothing the ask did not;
/// the pin passes on only a cancellation or an unported path, which have no counterpart
/// here): the ask goes on as before and meets its own errors.
pub(super) fn natural_turn(
    n: &NurbsSurface<3>,
    dom: Extent2d,
    measured: Extent2d,
    side: Boundary,
) -> Option<Turn> {
    let probe = || -> Result<Option<Turn>> {
        let rows = SideRows::of(n, side)?;
        let span = match across_axis(side) {
            ParamAxis::U => dom.x_interval(),
            ParamAxis::V => dom.y_interval(),
        };
        let at = if is_high(side) {
            span.max()
        } else {
            span.min()
        };
        if at.partial_cmp(&rows.end()?) != Some(Ordering::Equal) {
            return Ok(None);
        }
        let Some(e) = rows.natural_turn()? else {
            return Ok(None);
        };
        if e < rows.least_step()? {
            return Ok(Some(Turn::Closed));
        }
        let Growth::Grown(x) = rows.grown(ExactContinuity::Natural, e)? else {
            return Ok(None);
        };
        let a = match x.surface.length_across_side(&measured, side, REL) {
            Ok(a) => a,
            Err(AcrossError::Leaves) => return Ok(None),
            Err(e) => return Err(SurfaceError::AcrossSide(e)),
        };
        Ok((a.converged && a.lower > 0.0 && a.upper.is_finite())
            .then_some(Turn::Across(a.lower, a.upper)))
    };
    probe().ok().flatten()
}

/// A Natural ask of `distance` past side `side` refused where it would run over a full turn
/// of the side's edge rows (the pin's check in `extended_by_distance_at`, solidcore#3481):
/// Natural keeps each row on its last span's conic, and an ellipse closes, so past the turn
/// the sheet would run over its own start. Where the turn is not proved
/// ([`natural_turn`]), the ask goes on as before.
///
/// # Errors
///
/// [`SurfaceError::BelowLeastStep`] for a distance the side's least step is proved past (no
/// extension, as on every path); otherwise [`SurfaceError::OverATurn`], naming the length
/// across at the turn (none where the source makes the turn already); those of the least
/// step made and measured.
pub(super) fn natural_turn_refused(
    n: &NurbsSurface<3>,
    dom: Extent2d,
    measured: Extent2d,
    side: Boundary,
    distance: f64,
) -> Result<()> {
    let workable = match natural_turn(n, dom, measured, side) {
        Some(Turn::Closed) => None,
        Some(Turn::Across(lower, upper)) if distance > upper => Some(lower),
        _ => return Ok(()),
    };
    let rows = SideRows::of(n, side)?;
    let made = |e: f64| -> Result<Option<Made>> {
        Ok(match rows.grown(ExactContinuity::Natural, e)? {
            Growth::Grown(x) => {
                let bound = x.extension;
                Some((Some(*x), bound))
            }
            Growth::WeightNotPositive => None,
            Growth::Unproved => Some((None, f64::INFINITY)),
        })
    };
    let across = |m: &Made| -> Result<Option<Across>> {
        let Some(x) = &m.0 else {
            return Ok(None);
        };
        match x.surface.length_across_side(&measured, side, REL) {
            Ok(b) => Ok(Some(b)),
            Err(AcrossError::Leaves) => Ok(None),
            Err(e) => Err(SurfaceError::AcrossSide(e)),
        }
    };
    let (least, unpaid) = (rows.least_step()?, &mut Budget::unlimited());
    if below_least_step(&|e, _| made(e), &across, least, distance, unpaid)? {
        return Err(SurfaceError::BelowLeastStep { distance });
    }
    Err(SurfaceError::OverATurn { workable })
}

/// A procedural blend continued along its spine past side `side` of its face box `dom` by
/// `distance`, measured across the side at the middle of `measured`'s side (the pin's
/// `surface::extend::blend::along`, the blend arm of `Surface::extended_by_distance_at`): each
/// ask is the blend [`extend`](super::extend)ed by its definition (the spans added solved and
/// certified, [`crate::BlendSurface`]'s edit), and the length is the extended net's, cut at
/// the ask ([`NurbsSurface::restrict`], so a side inside the spine is measured to the ask, not
/// to the net's end), solved by the same bracket and Illinois steps as a mirror's ([`solve`]).
/// An ask whose net cannot be built (a station that does not solve, a span not proved) works
/// as one whose weights are not positive: the refusal names the longest that does. The
/// construction's rounding is the pin's `gamma(16)` of the net's size.
///
/// Each ask is a net marched and certified over all it adds, paid for by the caller. Against the
/// pin: the pin keeps the spans it has marched between asks; here the search for the longest ask
/// that works ends as soon as the rest of its bracket cannot reach the distance ([`solve`]).
///
/// Against the pin: the pin runs this on its blend's whole section only, as here. Across the
/// section (past a foot) is [`across_by_distance`].
///
/// # Errors
///
/// [`SurfaceError::NotExtendable`] for a surface that is not a blend, and for a box short of
/// the whole section; those of [`solve`], of the edit and of the measure; across the
/// section, those of [`across_by_distance`].
pub(super) fn blend_by_distance(
    surface: &Surface,
    dom: Extent2d,
    measured: Extent2d,
    side: Boundary,
    distance: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ByDistance> {
    let axis = across_axis(side);
    let blend_of = |s: &Surface| match s {
        Surface::Procedural(p) => match p.definition() {
            crate::Definition::Blend(b) => Some(b.clone()),
            _ => None,
        },
        _ => None,
    };
    let net_of = |s: &Surface| blend_of(s).map(|b| b.net().clone());
    let Some(face) = blend_of(surface) else {
        return Err(SurfaceError::NotExtendable {
            axis,
            kind: "surface other than a blend, by a blend's spine",
        });
    };
    if axis == ParamAxis::V {
        return across_by_distance(&face, dom, measured, side, distance);
    }
    let net = face.net().clone();
    let section = net.domain().y_interval();
    if dom.y_interval() != section {
        return Err(SurfaceError::NotExtendable {
            axis,
            kind: "blend spine, on part of its section",
        });
    }
    let high = is_high(side);
    let span = dom.x_interval();
    let box_at = |e: f64| -> Result<Extent2d> {
        let u = if high {
            Extent1d::new(span.min(), span.max() + e)
        } else {
            Extent1d::new(span.min() - e, span.max())
        }
        .ok_or(SurfaceError::NotReached { distance })?;
        Ok(Extent2d::from_intervals(u, section))
    };
    // whether an ask was refused and `solve` backed off (the pin's retry, RD4)
    let backed_off = std::sync::OnceLock::new();
    let made = |e: f64, budget: &mut Budget| -> Result<Option<Made<(Extended, NurbsSurface<3>)>>> {
        let to = box_at(e)?;
        // perf: every probe re-solves and re-certifies each added span from the side; the pin
        // caches marched spans across probes (`MarchCache`); SD6, PF1209. Not measured: no corpus case.
        let grown = match super::extend_paid(surface, to, budget, stop) {
            Ok(x) => x,
            // The pin's retry (RD4, PF1208): an ask whose net is refused (a station or section
            // not solved at the new end) is taken as one that does not work, and `solve` backs
            // off to a shorter ask, as the pin's `surface::extend::blend::along` does
            // (`span_of_ask`, `feet_on` answering None). It comes back as
            // `ByDistance::retried` (Owed::PinRetry) for the caller to note.
            Err(SurfaceError::Procedural(crate::ProceduralError::BlendNet(_))) => {
                backed_off.get_or_init(|| ());
                return Ok(None);
            }
            Err(err) => return Err(err),
        };
        let Some(n) = net_of(&grown.surface) else {
            return Err(SurfaceError::Defect {
                reason: "a blend extended is a blend",
            });
        };
        let cut = n.restrict(&to)?;
        let w = cut.weights().map_or(1.0, |w| {
            w.points().iter().fold(0.0_f64, |m, x| m.max(x.abs()))
        });
        let size = cut
            .points()
            .points()
            .iter()
            .flatten()
            .fold(0.0_f64, |m, x| m.max(x.abs()))
            * w;
        let rounding = scx_num::certified::gamma(16) * size;
        Ok(Some((Some((grown, cut)), rounding)))
    };
    let across = |m: &Made<(Extended, NurbsSurface<3>)>| -> Result<Option<Across>> {
        let Some((_, cut)) = &m.0 else {
            return Ok(None);
        };
        match cut.length_across_side(&measured, side, REL) {
            Ok(b) => Ok(Some(b)),
            Err(AcrossError::Leaves) => Ok(None),
            Err(e) => Err(SurfaceError::AcrossSide(e)),
        }
    };
    let (u, on) = if high {
        (span.max(), Approach::Below)
    } else {
        (span.min(), Approach::Above)
    };
    let jet = net.jet::<1>([u, measured.y_interval().mid()], [on, Approach::Above]);
    let leaves = jet.ok().and_then(|j| {
        let [x, y, z] = j.get(1, 0)?;
        Some(Vec3::new(x, y, z).length())
    });
    let at =
        |e: f64, budget: &mut Budget| face.speed_at(if high { u + e } else { u - e }, budget, stop);
    let runs = leaves.map(|side| RunsOn { side, at: &at });
    let rows = SideRows::of(&net, side)?;
    let least = rows.least_step()?;
    let range = span.length();
    let ((grown, extension), length) = solve(
        &made,
        &across,
        runs.as_ref(),
        least,
        range,
        distance,
        budget,
    )?;
    let (grown, cut) = grown.ok_or(SurfaceError::Defect {
        reason: "a length met is a surface made",
    })?;
    if !extension.is_finite() {
        return Err(SurfaceError::NotExact { workable: None });
    }
    let reached = cut.domain().x_interval();
    let to = Extent2d::from_intervals(reached, section);
    Ok(ByDistance {
        extended: grown,
        to,
        bound: (length.upper - distance).max(distance - length.lower),
        extension: Some(extension),
        source: 0.0,
        retried: backed_off.get().map(|()| Owed::PinRetry),
    })
}

/// A procedural blend continued across its section, past the foot at side `side` of its face
/// box `dom`, by `distance` measured across the side at the middle of `measured`'s side (the
/// pin's `surface::extend::blend::blend_extended`, its across-`t` branch, PF1203): each ask
/// is the face past the foot ([`BlendSurface::across`], the net continued Natural and its
/// bound grown by Chebyshev's growth, `crate::procedural::blend`'s docs), and its length the
/// continued net's across the side, solved by the same bracket and Illinois steps as a
/// mirror's ([`solve`]) on the same continuation the pin measures ([`SideRows::grown`]
/// Natural). The construction's rounding is that continuation's bound. An ask whose
/// continued weights are not positive bounds the bracket, as a mirror's does.
///
/// Against the pin: the pin measures at the middle of the whole box's side (it is handed
/// `dom` only); here at `measured`'s, as every other extension by distance does.
///
/// # Errors
///
/// [`SurfaceError::SideNotAtFormEnd`] where `dom`'s side is not the net's end;
/// [`SurfaceError::NotExact`] where the face's bound past the foot is not finite (an
/// unproven net's); [`SurfaceError::NotExtendable`] for a section the growth does not cover
/// (a Gⁿ, conic or two-arc one); those of [`solve`], of the continuation and of the measure.
fn across_by_distance(
    face: &crate::BlendSurface,
    dom: Extent2d,
    measured: Extent2d,
    side: Boundary,
    distance: f64,
) -> Result<ByDistance> {
    let net = face.net();
    let rows = SideRows::of(net, side)?;
    let end = rows.end()?;
    let span = dom.y_interval();
    let high = is_high(side);
    let at = if high { span.max() } else { span.min() };
    if at.partial_cmp(&end) != Some(Ordering::Equal) {
        return Err(SurfaceError::SideNotAtFormEnd { at, end });
    }
    // the surface's v is the base's t, negated where flipped
    let base_high = high != face.flip()[1];
    let section = face.base().net().domain().y_interval();
    let now = face.across().unwrap_or(section);
    let made = |e: f64| -> Result<Option<Made<crate::BlendSurface>>> {
        let to = if base_high {
            Extent1d::new(now.min(), now.max() + e)
        } else {
            Extent1d::new(now.min() - e, now.max())
        }
        .ok_or(SurfaceError::NotReached { distance })?;
        Ok(face
            .across_by(to)?
            .map(|(grown, rounding)| (Some(grown), rounding)))
    };
    let across = |m: &Made<crate::BlendSurface>| -> Result<Option<Across>> {
        let Some(grown) = &m.0 else {
            return Ok(None);
        };
        match grown.net().length_across_side(&measured, side, REL) {
            Ok(b) => Ok(Some(b)),
            Err(AcrossError::Leaves) => Ok(None),
            Err(e) => Err(SurfaceError::AcrossSide(e)),
        }
    };
    let least = rows.least_step()?;
    let range = rows.range()?;
    let ((grown, extension), length) = solve(
        &|e, _| made(e),
        &across,
        None,
        least,
        range,
        distance,
        &mut Budget::unlimited(),
    )?;
    let grown = grown.ok_or(SurfaceError::Defect {
        reason: "a length met is a surface made",
    })?;
    // a bound that is not finite certifies nothing past the foot (the pin's NotExact)
    if !(extension.is_finite() && grown.bound().is_finite()) {
        return Err(SurfaceError::NotExact { workable: None });
    }
    let new = grown.net().domain().y_interval();
    let grown_span = if high {
        Extent1d::new(span.min(), new.max())
    } else {
        Extent1d::new(new.min(), span.max())
    }
    .ok_or(SurfaceError::Defect {
        reason: "a grown surface's domain reaches past the side",
    })?;
    let surface = crate::Procedural::new(grown).map_err(SurfaceError::Procedural)?;
    Ok(ByDistance {
        extended: Extended {
            surface: Surface::Procedural(Arc::new(surface)),
            joints: vec![Joint {
                axis: ParamAxis::V,
                at: end,
                continuity: Continuity::SamePiece,
            }],
        },
        to: Extent2d::from_intervals(dom.x_interval(), grown_span),
        bound: (length.upper - distance).max(distance - length.lower),
        extension: Some(extension),
        source: 0.0,
        retried: None,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use super::*;
    use scx_num::fmath;

    /// A length with its enclosure, its truncation and rounding parts, and whether every
    /// leaf converged.
    fn m(lower: f64, upper: f64, truncation: f64, rounding: f64, converged: bool) -> Across {
        Across {
            lower,
            upper,
            truncation,
            rounding,
            converged,
            resolution: 0.0,
        }
    }

    /// An exact length of `x`.
    fn at(x: f64) -> Across {
        m(x, x, 0.0, 0.0, true)
    }

    /// The pin's `says` and `workable` on the enclosure's parts: met within the stop, short,
    /// past, and a length whose leaves did not converge unproved; the truncation part held to
    /// the stop and the rounding part to `1e-6 d`.
    #[test]
    fn a_length_says_met_short_past_or_unproved() {
        let d = 2.0;
        assert_eq!(
            says(Some(&m(2.0 - 1e-10, 2.0 + 1e-10, 2e-10, 0.0, true)), 0.0, d),
            Says::Met
        );
        assert!(matches!(says(Some(&at(1.0)), 0.0, d), Says::Short(f) if f == -1.0));
        assert!(matches!(says(Some(&at(3.0)), 0.0, d), Says::Past(f) if f == 1.0));
        assert_eq!(
            says(Some(&m(1.9, 2.1, 0.0, 0.0, false)), 0.0, d),
            Says::Unproved
        );
        assert_eq!(says(None, 0.0, d), Says::Unproved);
        // the rounding part: met where it is at most 1e-6 d, its width then the allowance
        assert_eq!(
            says(Some(&m(2.0 - 1e-7, 2.0 + 1e-7, 0.0, 2e-7, true)), 0.0, d),
            Says::Met
        );
        assert_eq!(
            says(Some(&m(2.0 - 1e-5, 2.0 + 1e-5, 0.0, 2e-5, true)), 0.0, d),
            Says::Unproved
        );
        // the truncation part past the stop is not measured to it
        assert_eq!(
            says(Some(&m(2.0 - 1e-8, 2.0 + 1e-8, 2e-8, 0.0, true)), 0.0, d),
            Says::Unproved
        );
        // the construction's bound counts as rounding
        assert_eq!(says(Some(&at(2.0)), 1e-5, d), Says::Unproved);
        assert_eq!(says(Some(&at(2.0)), f64::INFINITY, d), Says::Unproved);
        // a workable distance is the lower end, met by the same extension
        assert_eq!(
            workable(Some(&m(1.0, 1.0 + 1e-10, 1e-10, 0.0, true)), 0.0),
            Some(1.0)
        );
        assert_eq!(workable(Some(&m(1.0, 1.1, 0.0, 0.0, false)), 0.0), None);
        assert!(reaches(Some(&m(2.0, 2.5, 0.5, 0.0, true)), 0.0, d));
        assert!(!reaches(Some(&m(1.0, 2.5, 0.0, 0.0, true)), 0.0, d));
    }

    /// The asks [`solve`] makes of an extension whose length at an ask `e` is `length(e)` at the
    /// speed `rate(e)`, and that cannot be made past `end`: how many, and its answer.
    fn asked(
        length: &dyn Fn(f64) -> f64,
        rate: &dyn Fn(f64) -> f64,
        (runs_on, end, d): (bool, f64, f64),
    ) -> (u64, Result<f64>) {
        let made = |e: f64, asks: &mut Budget| -> Result<Option<Made<f64>>> {
            asks.record(1);
            Ok((e <= end).then_some((Some(e), 0.0)))
        };
        let across = |m: &Made<f64>| Ok(m.0.map(|e| at(length(e))));
        let ahead = |e: f64, _: &mut Budget| Ok((e <= end).then(|| rate(e)));
        let runs = runs_on.then_some(RunsOn {
            side: rate(0.0),
            at: &ahead,
        });
        let asks = &mut Budget::unlimited();
        let got = solve(&made, &across, runs.as_ref(), 1e-12, 1.0, d, asks);
        (asks.used(), got.map(|(_, b)| b.mid()))
    }

    /// A round that can run on by 5e-8 more is not asked for the last bit of that where the
    /// distance is far past it, and the answer is the same.
    #[test]
    fn an_extension_far_short_of_its_distance_ends_its_search_early() {
        let by = |runs_on| asked(&|e| 40.0 * e, &|_| 40.0, (runs_on, 5e-8, 54.0));
        let ((many, long), (few, short)) = (by(false), by(true));
        let weight = |r: &Result<f64>| match r {
            Err(SurfaceError::WeightVanishes { workable }) => workable.is_some(),
            other => panic!("{other:?}"),
        };
        // the asks past the end cost a station each; none that works is made
        assert!(weight(&long) && !weight(&short));
        assert!(many > 80, "{many}");
        assert!(few <= 32, "{few}");
    }

    /// A grant that ends in the search, at whichever ask, and a stop set at any of them come out as
    /// themselves, never as a length that cannot be made.
    #[test]
    fn a_grant_or_a_stop_that_ends_the_search_is_its_answer() {
        let across = |m: &Made<f64>| Ok(m.0.map(at));
        // met, short of the distance, and past the last ask that works at once
        for (end, d) in [(2.0, 1.0), (0.3, 1.0), (5e-8, 54.0)] {
            for runs_on in [false, true] {
                let by = |budget: &mut Budget, stop_after: u64| {
                    let stop = Stop::new();
                    let pay = |b: &mut Budget| -> Result<()> {
                        if stop.is_set() {
                            return Err(SurfaceError::Stopped);
                        }
                        b.charge(1).map_err(SurfaceError::Exhausted)?;
                        if b.used() == stop_after {
                            stop.set();
                        }
                        Ok(())
                    };
                    let made = |e: f64, b: &mut Budget| -> Result<Option<Made<f64>>> {
                        pay(b)?;
                        Ok((e <= end).then_some((Some(e), 0.0)))
                    };
                    let ahead = |e: f64, b: &mut Budget| {
                        pay(b)?;
                        Ok((e <= end).then_some(1.0))
                    };
                    let runs = runs_on.then_some(RunsOn {
                        side: 1.0,
                        at: &ahead,
                    });
                    solve(&made, &across, runs.as_ref(), 1e-12, 1.0, d, budget)
                        .map(|(_, b)| b.mid())
                };
                let plenty = &mut Budget::unlimited();
                let want = by(plenty, u64::MAX);
                assert_eq!(want.is_ok(), end > d, "{end} {runs_on}: {want:?}");
                let need = plenty.used();
                assert_eq!(
                    by(&mut Budget::new(need), u64::MAX),
                    want,
                    "{end} {runs_on}"
                );
                for k in 0..need {
                    let short = by(&mut Budget::new(k), u64::MAX);
                    assert!(
                        matches!(short, Err(SurfaceError::Exhausted(x)) if x.limit == k),
                        "{end} {runs_on} at {k} of {need}: {short:?}"
                    );
                    if k > 0 {
                        let cut = by(&mut Budget::unlimited(), k);
                        assert_eq!(cut, Err(SurfaceError::Stopped), "{end} {runs_on} at {k}");
                    }
                }
            }
        }
    }

    /// The speed at the side bounds nothing past it: a length that shoots up within the least step is
    /// below that step, whether the step was made first or not.
    #[test]
    fn a_least_step_past_the_distance_is_refused_whatever_the_side_says() {
        let length = |e: f64| e + 2e24 * e * e;
        for runs_on in [false, true] {
            let (_, got) = asked(&length, &|e| 1.0 + 4e24 * e, (runs_on, 2.0, 1.0));
            assert_eq!(got, Err(SurfaceError::BelowLeastStep { distance: 1.0 }));
        }
        // the least step is where the search comes down to, not the first ask past it
        let step = |e: f64| if e > 1e-12 { f64::NAN } else { 2.0 };
        let (_, got) = asked(&step, &|_| 1.0, (true, 2.0, 1.0));
        assert_eq!(got, Err(SurfaceError::BelowLeastStep { distance: 1.0 }));
    }

    /// A length whose speed grows without end towards the last ask that works, as at a fold,
    /// reaches any distance it reached without the early end.
    #[test]
    fn a_distance_just_short_of_the_last_ask_is_still_met() {
        let (end, all) = (0.3_f64, 7.0_f64);
        for p in [1.0, 0.5, 1.0 / 3.0, 0.125] {
            let left = |e: f64| ((end - e) / end).max(0.0);
            let length = |e: f64| all * (1.0 - fmath::powf(left(e), p));
            let rate = |e: f64| all * p / end * fmath::powf(left(e), p - 1.0);
            for part in [0.5, 0.9, 0.99, 0.999, 0.999_999] {
                let d = part * all;
                let (few, met) = asked(&length, &rate, (true, end, d));
                let (many, before) = asked(&length, &rate, (false, end, d));
                // one step of the parameter there is more length than the stop
                let Ok(before) = before else {
                    assert!(p < 0.4 && part > 0.98, "{p} {part}");
                    continue;
                };
                assert!((before - d).abs() <= 2e-9 * d, "{p} {part}: {before}");
                assert!((met.unwrap() - before).abs() <= 2e-9 * d, "{p} {part}");
                assert!(few <= many, "{p} {part}: {few} for {many}");
            }
        }
    }
}
