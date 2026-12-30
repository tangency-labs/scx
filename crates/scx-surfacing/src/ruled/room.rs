// Written for solidcorex. Apache-2.0.
//! How wide a strip may be before it folds over itself, and where it folds first (row `PF11819`;
//! the pin's `fold_limit`).
//!
//! **The width.** Off an edge `B(t)` along unit rulings `r(t)` the far edge of a strip `w` wide is
//! `B + w r`. It turns back where `B' + w r'` has no part left along `B'`: past that it runs
//! against its edge. The rulings are square to the edge all along, `r . B' = 0`, so
//! `r' . B' = -r . B''`, and the width is
//!
//! ```text
//! w = |B'|^2 / (r . B'')
//! ```
//!
//! the radius of the edge's bend over the cosine of the angle between the ruling and the side the
//! edge bends to; there is none where the ruling is square to that side or points away from it. How
//! the rulings turn about the edge does not count. A strip along one direction has rulings that
//! never cross and need not be square to its edge, and one on handles has the far edge it was
//! given: of neither is there a width.
//!
//! **Where.** The width is read at both ends of each span of the edge, from inside the span (the
//! bend may jump at a knot), and at [`PER_SPAN`] steps between, then narrowed down beside each place
//! tighter than its neighbours. At a corner inside an edge that turns towards the rulings no strip
//! of any width fits.
//!
//! The pin takes the rulings' turn from differences and leaves out rulings that pass each other
//! at different heights. A strip off such an edge is refused here all the same once its far edge
//! runs back, so the width is that one.
//!
//! **Measured, never a proof.** A bend between two of the places read that shows at neither is
//! missed, and a strip narrower than the width may still meet itself elsewhere
//! ([`StripRefusal::CrossesItself`]). Nothing is built or accepted by it.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use super::follow::{pay, spans};
use super::{
    Edge, Field, Picks, RuledStrip, Rulings, SAME_RULING, StripError, StripRefusal, WIDEST,
    base_form, chained, checked, ends_of, unit,
};

/// Steps a span is read at (the pin's `BEND_SAMPLES`).
const PER_SPAN: usize = 16;
/// Rounds of narrowing down one place: each keeps [`GOLDEN`] of the range, a ten-thousand-millionth
/// after all.
const ROUNDS: usize = 48;
/// The golden section.
const GOLDEN: f64 = 0.618_033_988_749_894_9;
/// How much tighter (in parts of the bend) another place must be to be taken for the tightest: along
/// an arc the bend is the same but for rounding.
const TIGHTER: f64 = 1e-12;

/// Where a strip first folds as it is made wider, and how wide one fits there ([`fold_measured`]).
///
/// Both are measured at places along the edge: an estimate to show or to try next, never a proof
/// that a strip of that width can be made.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct MeasuredFold {
    /// The point of the edge the strip folds at first: where the edge bends most tightly towards
    /// the rulings (the first measured along the chain where several are as tight, as on an arc).
    pub at: Point3,
    /// The width (mm) the strip folds at there; 0 at a corner within the edge.
    pub widest: f64,
}

/// The tightest place so far, `1 / width` there.
#[derive(Clone, Copy)]
struct Tightest {
    at: Point3,
    bend: f64,
}

/// An edge whose bend towards its rulings is read.
struct Bent<'a> {
    edge: &'a Edge<'a>,
    form: &'a NurbsCurve<3>,
    field: Field,
}

impl Bent<'_> {
    /// The point at the parameter `t` and `1 / width` there, read from `side`. No bend where the
    /// edge stands still.
    fn read(
        &self,
        t: f64,
        side: Approach,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Tightest, StripError> {
        let [p, along, turn] = self.form.derivs::<3>(t, side)?;
        let (at, along, turn) = (Point3::from_array(p), Vec3::from(along), Vec3::from(turn));
        if unit(along).is_none() {
            return Ok(Tightest { at, bend: 0.0 });
        }
        let ruling = self.edge.read(at, along, &self.field, budget, stop)?.ruling;
        let bend = ruling.dot(turn) / along.length_squared();
        Ok(Tightest {
            at,
            bend: if bend.is_finite() { bend } else { 0.0 },
        })
    }

    /// The tightest place between `lo` and `hi`, both within one span.
    fn narrowed(
        &self,
        [mut lo, mut hi]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Tightest, StripError> {
        let mut read = |t: f64| self.read(t, Approach::Above, budget, stop);
        let (mut a, mut b) = (hi - (hi - lo) * GOLDEN, lo + (hi - lo) * GOLDEN);
        let (mut at_a, mut at_b) = (read(a)?, read(b)?);
        for _ in 0..ROUNDS {
            if at_a.bend >= at_b.bend {
                hi = b;
                (b, at_b) = (a, at_a);
                a = hi - (hi - lo) * GOLDEN;
                at_a = read(a)?;
            } else {
                lo = a;
                (a, at_a) = (b, at_b);
                b = lo + (hi - lo) * GOLDEN;
                at_b = read(b)?;
            }
        }
        Ok(if at_a.bend >= at_b.bend { at_a } else { at_b })
    }

    /// The corner the edge has at its knot `t`: whether it turns towards the rulings. `None` for no
    /// corner. The face beside it has a crease there and one normal for both sides, that of one of
    /// them, so the ruling read is square to the edge on that side alone and shows the turn on the
    /// other.
    fn corner(&self, t: f64, budget: &mut Budget, stop: &Stop) -> Result<Option<bool>, StripError> {
        let mut sides = [Approach::Below, Approach::Above].into_iter().map(|side| {
            let [p, along] = self.form.derivs::<2>(t, side)?;
            Ok::<_, StripError>((Point3::from_array(p), Vec3::from(along)))
        });
        let (Some(before), Some(after)) = (sides.next(), sides.next()) else {
            return Ok(None);
        };
        let (before, after) = (before?, after?);
        let (Some(from), Some(to)) = (unit(before.1), unit(after.1)) else {
            return Ok(None);
        };
        if (to - from).length() <= SAME_RULING {
            return Ok(None);
        }
        let mut ruling = |(p, along)| -> Result<Vec3, StripError> {
            Ok(self.edge.read(p, along, &self.field, budget, stop)?.ruling)
        };
        let (first, last) = (ruling(before)?, ruling(after)?);
        Ok(Some(
            first.dot(to) > SAME_RULING || last.dot(from) < -SAME_RULING,
        ))
    }

    /// The place all along the edge whose bend is the tightest towards the rulings, `None` where a
    /// strip of any width there is ([`WIDEST`]) folds nowhere.
    fn tightest(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<MeasuredFold>, StripError> {
        let mut most: Option<Tightest> = None;
        let mut take = |now: Tightest| {
            if now.bend * WIDEST > 1.0 && most.is_none_or(|m| now.bend > m.bend * (1.0 + TIGHTER)) {
                most = Some(now);
            }
        };
        let spans = spans(self.form, budget, stop)?;
        // whether the span starts at a corner: beside one the ruling may be the other side's
        let mut cornered = false;
        for (k, &[a, z]) in spans.iter().enumerate() {
            let next = if k + 1 < spans.len() {
                self.corner(z, budget, stop)?
            } else {
                None
            };
            let place = |i: usize| a + (z - a) * i as f64 / PER_SPAN as f64;
            let mut read = Vec::with_capacity(PER_SPAN + 1);
            for i in 0..PER_SPAN {
                read.push(self.read(place(i), Approach::Above, budget, stop)?);
            }
            let last = self.read(z, Approach::Below, budget, stop)?;
            if next == Some(true) {
                return Ok(Some(MeasuredFold {
                    at: last.at,
                    widest: 0.0,
                }));
            }
            read.push(last);
            if let (true, Some(start)) = (cornered, read.first_mut()) {
                start.bend = 0.0;
            }
            if let (true, Some(end)) = (next.is_some(), read.last_mut()) {
                end.bend = 0.0;
            }
            cornered = next.is_some();
            for (i, &now) in read.iter().enumerate() {
                take(now);
                let than = |j: Option<usize>| {
                    j.and_then(|j| read.get(j))
                        .is_none_or(|by: &Tightest| now.bend >= by.bend)
                };
                if now.bend > 0.0 && than(i.checked_sub(1)) && than(Some(i + 1)) {
                    let between = [place(i.saturating_sub(1)), place((i + 1).min(PER_SPAN))];
                    take(self.narrowed(between, budget, stop)?);
                }
            }
        }
        Ok(most.map(|m| MeasuredFold {
            at: m.at,
            widest: 1.0 / m.bend,
        }))
    }
}

/// Where strip `strip` of the chain (its place, as [`StripRefusal::Folds`] gives it) folds first
/// as it is made wider, and how wide one fits there: what a caller can say beside that refusal
/// (or [`StripRefusal::FarStrays`], as which a strip far past its fold may be refused), or ask
/// before a strip is made. `r`'s distance has no part in it.
///
/// `None` where it is not known: the rulings close in on each other nowhere, or only past the
/// widest strip there is (a straight edge, the outside of an arc), run along one direction
/// ([`Rulings::Direction`]), or the strip has handles.
///
/// The two values are measured at places along the edge, never proved: an estimate. A bend shorter
/// than a sixteenth of its span can lie between two of the places and be missed. So `None` can also
/// mean a missed bend, and [`MeasuredFold::widest`] can be too large. Where several places are as
/// tight, to a part in `1e12`, it is the first measured along the chain.
///
/// # Errors
///
/// As [`ruled_strip`](super::ruled_strip) for the settings, then [`StripRefusal::Edges`] for a
/// place the chain does not have. Only where a width can be known are the chain, the face beside
/// the strip's edge and that edge's curve read, with their errors.
pub fn fold_measured(
    body: &Brep,
    edges: &[EdgeId],
    r: &RuledStrip,
    strip: usize,
    cx: &mut Cx<'_>,
) -> Result<Option<MeasuredFold>, StripError> {
    let mut budget = cx.budget();
    let found = measured(body, edges, r, strip, &mut budget, cx.stop);
    // it has no report of its own
    cx.scratch.note_unreported(budget.used());
    found
}

fn measured(
    body: &Brep,
    edges: &[EdgeId],
    r: &RuledStrip,
    strip: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<MeasuredFold>, StripError> {
    let rulings = checked(r)?;
    pay(1, budget, stop)?;
    let missing = StripError::Refused(StripRefusal::Edges(strip));
    if strip >= edges.len() {
        return Err(missing);
    }
    if matches!(rulings, Rulings::Direction(_)) || r.handles.get(strip).is_some_and(Option::is_some)
    {
        return Ok(None);
    }
    let (chain, closed) = chained(body, edges, budget, stop)?;
    // an edge given twice is one strip
    let Some(&(e, forward)) = chain.get(strip) else {
        return Err(missing);
    };
    let mut picks = Picks::of(body, &chain, closed, r.face, budget, stop)?;
    // a neighbour's form is made only where the choice of a face has to be carried past it
    let mut ends = |j: usize, budget: &mut Budget, stop: &Stop| match chain.get(j) {
        Some(&(e, forward)) => Ok(ends_of(&base_form(body, e, forward, budget, stop)?)),
        None => Ok(None),
    };
    picks.carry(Some(strip), &mut ends, budget, stop)?;
    let edge = picks.side(strip)?;
    let (form, ..) = base_form(body, e, forward, budget, stop)?;
    let field = Field {
        rulings,
        flip: r.flip,
        distance: r.distance,
    };
    Bent {
        edge: &edge,
        form: &form,
        field,
    }
    .tightest(budget, stop)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests;
