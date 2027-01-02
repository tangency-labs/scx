// Written for solidcorex. Apache-2.0.
//! The sections of a cavity by its outline, for a drafted prism that is not the intersection of its
//! sides: with inside corners or holes, or with a corner of its own that runs out (row `PF12184`).
//!
//! The outline is moved in as the draft moves it ([`scx_planar::offset_charged`]), from one event to the
//! next. With an inside corner it is read only where no flat wall runs out and no neck closes on the way
//! up the cavity, so that the same flat walls meet at every height. Without one a wall may run out.
//! [`joints`] measures the corners.

use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan2, sin_cos};
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Vec2;
use scx_planar::{Corner, Draft, PastError, Region, Segment, offset_charged};

use crate::error::OffsetError;

/// How far from straight on a joint may turn and still be a smooth one.
const SMOOTH: f64 = 1.0e-6;

/// A unit for each of `n` things read next, the stop polled first.
pub(super) fn pay(budget: &mut Budget, n: usize, stop: &Stop) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    let n = u64::try_from(n).unwrap_or(u64::MAX);
    budget.charge(n).map_err(|_| OffsetError::Exhausted)
}

fn loops(r: &Region) -> impl Iterator<Item = &[Segment]> {
    core::iter::once(r.outer().segments()).chain(r.holes().iter().map(scx_planar::Loop::segments))
}

/// The number of `r`'s segments.
pub(super) fn size(r: &Region) -> usize {
    loops(r).map(<[Segment]>::len).sum()
}

/// The turn from `a`'s end to `b`'s start, to the left above zero.
fn turn(a: &Segment, b: &Segment) -> f64 {
    let (u, v): (Vec2, Vec2) = (a.derivative_at(1.0), b.derivative_at(0.0));
    atan2(u.x * v.y - u.y * v.x, u.x * v.x + u.y * v.y)
}

/// Whether `r` turns one way all round and has no hole. A joint that turns back by less than a smooth
/// one may is none.
pub(super) fn convex(r: &Region) -> bool {
    let segments = r.outer().segments();
    let next = segments.iter().cycle().skip(1);
    r.holes().is_empty()
        && segments.iter().zip(next).all(|(a, b)| {
            let bends_in = matches!(
                a,
                Segment::Arc {
                    sense: Sense::Reversed,
                    ..
                }
            );
            !bends_in && (segments.len() == 1 || turn(a, b) > -SMOOTH)
        })
}

/// Whether `a` and `b` have as many loops and as many straight sides.
pub(super) fn same_walls(a: &Region, b: &Region) -> bool {
    let flat = |r: &Region| {
        let all = loops(r).flatten();
        all.filter(|s| matches!(s, Segment::Line { .. })).count()
    };
    a.holes().len() == b.holes().len() && flat(a) == flat(b)
}

/// The number of `r`'s rounded inside corners and round holes.
pub(super) fn inside_arcs(r: &Region) -> usize {
    let bends_in = |s: &&Segment| {
        matches!(
            s,
            Segment::Arc {
                sense: Sense::Reversed,
                ..
            } | Segment::Circle {
                sense: Sense::Reversed,
                ..
            }
        )
    };
    loops(r).flatten().filter(bends_in).count()
}

/// `p` with every side moved in by `d` (out where `d` is below zero), corners sharp where they open;
/// `None` where that is not told. Nothing is left of a part that closes on the way.
///
/// # Errors
///
/// The stop's and the budget's: for each event the square of the sides it is looked for among, which
/// the offset doesn't tell, and what that charges.
pub(super) fn inset(
    p: &Region,
    d: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Region>>, OffsetError> {
    let Ok(draft) = Draft::new(core::f64::consts::FRAC_PI_4.copysign(d)) else {
        return Ok(None);
    };
    let whole = d / draft.slope();
    let (mut going, mut done) = (vec![(p.clone(), whole)], Vec::new());
    // An event takes a side away or parts the outline, so there are no more of them than this.
    let mut events = 4 * size(p) + 4;
    while let Some((r, left)) = going.pop() {
        if left <= 0.0 {
            done.push(r);
            continue;
        }
        let n = size(&r);
        pay(budget, n.saturating_mul(n), stop)?;
        let moved = match offset_charged(&r, draft, Corner::Extend, left, budget, stop) {
            Ok(moved) => moved,
            Err(e) => return OffsetError::of_spent(e.kind()).map_or(Ok(None), Err),
        };
        let Some(event) = moved.first_event().filter(|e| e.bracket[0] <= left) else {
            let Ok(s) = moved.section(left) else {
                return Ok(None);
            };
            let Ok(r) = Region::new(s.outer, s.holes, res) else {
                return Ok(None);
            };
            done.push(r);
            continue;
        };
        if events == 0 {
            return Ok(None);
        }
        events -= 1;
        let rest = left - event.height;
        match moved.past(budget, stop) {
            Ok(parts) => going.extend(parts.into_iter().map(|a| (a.region, rest))),
            Err(PastError::Closes { .. }) => {}
            Err(e) => return OffsetError::of_spent(e.kind()).map_or(Ok(None), Err),
        }
    }
    // Walls that touch along a line bound no cavity.
    let whole = done.iter().all(|r| r.pinches().is_empty());
    Ok(whole.then_some(done))
}

/// The sines of half the least turn between two flat walls that meet in `r` or, once the corner
/// between them has run out, further up the draft, where the sides have moved out by `further` (in where
/// it is below zero); and of half the least angle inside one. `None` where other walls than flat ones
/// meet in a corner.
pub(super) fn joints(r: &Region, further: f64, tol: f64) -> Option<[f64; 2]> {
    let mut least = [1.0_f64; 2];
    let mut hold = |turn: f64| {
        let (sin, cos) = sin_cos(0.5 * turn.abs());
        least = [least[0].min(sin), least[1].min(cos)];
    };
    let flat = |s: &Segment| matches!(s, Segment::Line { .. });
    for l in loops(r).filter(|l| l.len() > 1) {
        let next = l.iter().cycle().skip(1);
        for ((a, b), c) in l.iter().zip(next.clone()).zip(next.skip(1)) {
            if flat(a) && flat(b) {
                hold(turn(a, b));
            } else if turn(a, b).abs() > SMOOTH {
                return None;
            }
            let &Segment::Arc {
                centre,
                start,
                sense: Sense::Forward,
                ..
            } = b
            else {
                continue;
            };
            if (start - centre).length() + further <= tol {
                if !(flat(a) && flat(c)) {
                    return None;
                }
                hold(turn(a, c));
            }
        }
    }
    Some(least)
}
