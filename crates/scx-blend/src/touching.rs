// Written for solidcorex. Apache-2.0.
//! A lead-in asked by the circle it touches ([`Size::Touches`]).
//!
//! A lead-in's middle lies on the middle of the circular round of a radius `R`, whatever its length
//! `L`, and its rails are the feet of a larger ball, of radius `(1 + 0.91 L) R`
//! ([`LeadIn::ball`](scx_surface::blend::LeadIn::ball)). The two are in one ratio at every angle
//! between the faces, so the ask is read as that ball's once, where a blend or a trace begins, and all
//! of it is that of a ball ([`Size::Radius`]). What it answers is put back in the terms asked: a size
//! a refusal names for an asked edge is the circle's ([`Read::refused`]). An edge made on the way, asked
//! by nobody, is told where all the asks have one circle and one ball. Among unlike asks it is not: a
//! size that fits is left out there, and the size refused stays the ball's.
//!
//! **Beside which faces.** That the middle is the circle's holds where both faces' sections square to
//! the edge are straight. Beside a face that bends across the round the feet's tangents meet away from
//! the edge, by more the larger the ball, and the section, drawn to where they meet, misses the
//! circle: on a flat along a bar of radius 12 a lead-in of 1 on a circle of 1.5 by a tenth of that
//! circle, and on one of 3 it *added* to the bar. So a lead-in of any size is built only where the
//! sections are straight at one angle all along the edge ([`beside_straight`]), and refused by name
//! elsewhere ([`SizeError::LeadInBesideBend`]).
//!
//! **Work.** Paid from the caller's budget before it is done, the stop asked each time.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_surface::blend::{Fullness, Measure, Section, Size as DefSize};

use crate::by_radius::Read;
use crate::flat::Halt;
use crate::insert::InsertError;
use crate::{BlendAsk, Chain, Plan, PlanError, Run, Size, SizeError, Trace, TraceError};

/// The circle `ask` names for its edges, with the first of them; `None` for another size, and for an
/// ask of no edge, which is the plan's to refuse.
fn circle(ask: &BlendAsk) -> Option<(Length, EdgeId)> {
    match (&ask.size, ask.edges.first()) {
        (Size::Touches(circle), Some(&edge)) => Some((*circle, edge)),
        _ => None,
    }
}

/// The asks or edges read between two looks at the stop.
const AT_ONCE: usize = 512;

/// Takes `n` units, before what they pay for.
fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    stop.check().map_err(|_| Halt::Stopped)?;
    budget.charge(n as u64).map_err(Halt::Exhausted)
}

/// Whether one of `asks` names a circle. Every blend asks this, so fewer than [`AT_ONCE`] asks are
/// looked at for nothing; each full stretch of more is one unit, paid first.
fn any_circle(asks: &[BlendAsk], budget: &mut Budget, stop: &Stop) -> Result<bool, Halt> {
    for some in asks.chunks(AT_ONCE) {
        if some.len() == AT_ONCE {
            pay(1, budget, stop)?;
        }
        if some.iter().any(|a| circle(a).is_some()) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// `ask` with its size `ball`, or its own where it names no circle; each stretch of its edges is
/// paid, a unit an edge, before it is copied and `each` reads it.
fn copied(
    ask: &BlendAsk,
    ball: Option<Length>,
    mut each: impl FnMut(&[EdgeId]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BlendAsk, Halt> {
    pay(1, budget, stop)?;
    let mut edges = Vec::new();
    for some in ask.edges.chunks(AT_ONCE) {
        pay(some.len(), budget, stop)?;
        edges.extend_from_slice(some);
        each(some);
    }
    Ok(BlendAsk {
        edges,
        size: ball.map_or_else(|| ask.size.clone(), Size::Radius),
        section: ask.section,
    })
}

/// `asks` with each circle touched read as the ball whose feet the rails are; `None` where no ask
/// names one for an edge, so that the asks read are never read again. A unit an ask and an edge,
/// where one does.
///
/// # Errors
///
/// [`SizeError::NotPositive`], and [`SizeError::TouchesNeedsLeadIn`] for a section that is no
/// lead-in, on the ask's first edge; the budget's and the stop's.
pub(crate) fn read(
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Read>, PlanError> {
    if !any_circle(asks, budget, stop)? {
        return Ok(None);
    }
    let (mut sizes, mut others) = (BTreeMap::new(), BTreeSet::new());
    let mut out = Vec::new();
    for ask in asks {
        out.push(if let Some((circle, edge)) = circle(ask) {
            let ball = Size::ball_touching(circle, ask.section).map_err(|cause| of(edge, cause))?;
            let both = [circle.mm(), ball.mm()];
            let each = |some: &[EdgeId]| sizes.extend(some.iter().map(|&e| (e, both)));
            copied(ask, Some(ball), each, budget, stop)?
        } else {
            copied(ask, None, |some| others.extend(some), budget, stop)?
        });
    }
    Ok(Some(Read::in_ratio(out, sizes, others)))
}

/// `asks` with each circle touched read as its ball, for what is read of a corner of a plan already
/// made ([`crate::classify`], the setbacks and the hole): there the sizes are the balls'. One that
/// can't be read has no plan, and stays as it is. Paid as [`read`] is.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn as_balls<'a>(
    asks: &'a [BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cow<'a, [BlendAsk]>, Halt> {
    if !any_circle(asks, budget, stop)? {
        return Ok(Cow::Borrowed(asks));
    }
    let mut out = Vec::new();
    for ask in asks {
        let ball = match circle(ask).map(|(c, _)| Size::ball_touching(c, ask.section)) {
            Some(Err(_)) => return Ok(Cow::Borrowed(asks)),
            Some(Ok(ball)) => Some(ball),
            None => None,
        };
        out.push(copied(ask, ball, |_| {}, budget, stop)?);
    }
    Ok(Cow::Owned(out))
}

/// What a caller's own trace of `chain` gives ([`crate::trace()`] and the two beside it): `trace`
/// asked with the ball where `size` is a circle touched, its refusal back in the circle's measure,
/// and no run given out that [`bent`] refuses.
///
/// # Errors
///
/// `trace`'s, [`SizeError::TouchesNeedsLeadIn`], [`SizeError::NotPositive`],
/// [`SizeError::LeadInBesideBend`] and [`SizeError::SectionLeavesFace`].
pub(crate) fn traced(
    body: &Brep,
    chain: &Chain,
    (size, section): (&Size, Section),
    budget: &mut Budget,
    stop: &Stop,
    trace: impl FnOnce(&Size, &mut Budget) -> Result<Trace, TraceError>,
) -> Result<Trace, TraceError> {
    let made = match (size, chain.links().first()) {
        (Size::Touches(circle), Some(link)) => {
            let edge = link.lead();
            let ball = Size::ball_touching(*circle, section)
                .map_err(|cause| TraceError::Size { edge, cause })?;
            // one size along the chain: every edge of it is told by the first's
            let sizes = BTreeMap::from([(edge, [circle.mm(), ball.mm()])]);
            let read = Read::in_ratio(Vec::new(), sizes, BTreeSet::new());
            trace(&Size::Radius(ball), budget).map_err(|e| read.trace_refused(e))?
        }
        _ => trace(size, budget)?,
    };
    match bent(body, made.runs(), budget, stop)? {
        Some(refused) => Err(refused),
        None => Ok(made),
    }
}

/// The refusal of the first of `runs` whose section is not the one asked or leaves the part beside a
/// face that bends across it: a lead-in beside one that is not proved straight at one angle with the
/// other (module docs), and another smooth section where it passes a face
/// ([`crate::section_out::refused`]). `None` where there is none.
///
/// perf: for a smooth section only, two normals a run and one recognition for each NURBS face beside
/// one, and what [`crate::section_out::refused`] reads.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn bent<'a>(
    body: &Brep,
    runs: impl IntoIterator<Item = &'a Run>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<TraceError>, TraceError> {
    for run in runs {
        let refused = if !lead_in(run.blend().section()) {
            crate::section_out::refused(body, run, budget, stop)?
        } else if bends(body, run, budget, stop)? {
            let edge = run.lead();
            let cause = SizeError::LeadInBesideBend { edge };
            Some(TraceError::Size { edge, cause })
        } else {
            None
        };
        if refused.is_some() {
            return Ok(refused);
        }
    }
    Ok(None)
}

/// Whether the faces beside `run` are not proved straight across it, at one angle all along.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn bends(
    body: &Brep,
    run: &Run,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let one = (run.lead(), run.faces(), size_of(run.blend().size()));
    match crate::by_radius::first_bent(body, [one], budget, stop) {
        Ok(edge) => Ok(edge.is_some()),
        Err(InsertError::Exhausted(e)) => Err(TraceError::Exhausted(e)),
        Err(_) => Err(TraceError::Stopped),
    }
}

/// Whether `section` is a lead-in.
const fn lead_in(section: Section) -> bool {
    matches!(
        section,
        Section::Smooth {
            fullness: Fullness::LeadIn(_),
            ..
        }
    )
}

/// Refuses a smooth round of `plan` that is not what was asked, on an edge or rolled on past one,
/// beside a face that bends across it ([`bent`]). A piece past a seam that is traced only with the faces is asked there.
///
/// # Errors
///
/// [`SizeError::LeadInBesideBend`] or [`SizeError::SectionLeavesFace`] at the first such edge, and the budget's and the stop's.
pub(crate) fn beside_straight(
    body: &Brep,
    plan: &Plan,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), PlanError> {
    for planned in plan.chains() {
        let traced = planned.trace().map_or(&[][..], Trace::runs);
        let runs = traced.iter().chain(planned.rolled());
        match bent(body, runs, budget, stop) {
            Ok(None) => {}
            Ok(Some(TraceError::Size { edge, cause })) => return Err(of(edge, cause)),
            Ok(Some(cause)) => return Err(PlanError::trace(planned.ask(), cause)),
            Err(TraceError::Exhausted(e)) => return Err(PlanError::Exhausted(e)),
            Err(_) => return Err(PlanError::Stopped),
        }
    }
    Ok(())
}

/// The one size, as asked, that is no smaller than the definition's `size` anywhere along an edge.
fn size_of(size: &DefSize) -> Size {
    match size {
        DefSize::ChordWidth(w) => Size::ChordWidth(*w),
        DefSize::Law(law) if law.measure() == Measure::ChordWidth => {
            Size::ChordWidth(size.length())
        }
        _ => Size::Radius(size.farthest()),
    }
}

/// The refusal of the size asked at `edge`.
fn of(edge: EdgeId, cause: SizeError) -> PlanError {
    PlanError::Read {
        edge,
        cause: TraceError::Size { edge, cause },
    }
}

#[cfg(test)]
mod tests;
