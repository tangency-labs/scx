// Written for solidcorex. Apache-2.0.
//! Whether the crease trim's cutting solids are proved apart where a turned round is one of them
//! (row PF6244): every round's region and every corner piece ([`corner_piece`]) as it is taken,
//! before any of them is made.
//!
//! Each part is bounded in closed form along a direction: a straight round's by its prism
//! ([`heights`]), a turned round's by its section turned over the span its region covers, a
//! corner piece by both its rounds' windows, which it is the common part of. Two parts that meet
//! at no corner are apart where some direction read off them (their sides, their axes, the line
//! between their middles) separates them by more than the zone; the directions turn with the
//! part, so the answer does not depend on how the body is placed.
//!
//! Two rounds that meet at a corner touch there, so they are proved apart by the corner's own
//! cuts instead ([`joined`]): each region lies on its side of the cut plane, and what a long
//! turn brings back past that plane ([`excess`]) is compared with the other as any other part.
//!
//! The pin has no such check: it imprints the rounds' sheets on each other and on the body
//! (`trim_at_creases`).

use std::collections::BTreeMap;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId};
use scx_num::budget::Budget;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

use super::{
    Check, CreaseError, Cut, Round, Turned, heights, keep_side, kept_turns, rounding, run_past,
    section_kept, section_reach, unit,
};
use crate::{InsertError, RollWhy};

/// A round's region between its cuts, or the part of a turned round over a span of angles.
#[derive(Clone, Copy)]
struct Part<'a> {
    r: &'a Round,
    cuts: [Cut; 2],
    /// A turned round's angles from the edge's start.
    span: (f64, f64),
}

/// What is compared: a [`Part`], or the common part of two (a corner piece).
#[derive(Clone, Copy)]
struct Held<'a>(Part<'a>, Option<Part<'a>>);

/// The spans a turned round's region is turned over ([`turned_region`]): from the first angle
/// to the last, in two parts split at `middle` where each end cut is kept to its own part.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Turns {
    pub(super) from: f64,
    pub(super) to: f64,
    pub(super) middle: Option<f64>,
}

/// Whether the end cut `c` of the turned round `r` at its end `k` is a plane along the axis that
/// cuts the region, not the plane through the axis the turn ends on.
pub(super) fn along(r: &Round, t: &Turned, k: usize, c: &Cut) -> bool {
    let end = if k == 0 { 0.0 } else { t.sweep };
    !c.touches && c.normal.cross(t.turn(r.dir, end)).length() > 1e-9
}

/// The [`Turns`] of the turned round `r` between `cuts`, decided from the geometry before the
/// region is made.
///
/// Each end is run on past its vertex where its cut leaves the section straddling the end face
/// there ([`turned_cap`], [`run_past`]), or where it is cut on the wall of a turned round it
/// crosses (row PF5936, [`crossed`]): to where the section is wholly past it.
///
/// A cut along the axis whose plane would clip the region at the edge's other end too (row
/// PF2306: a boss's rim arc the long way round a plate's corner, ending on two of the plate's
/// sides) is kept to its own part: the region is split in the middle of the longest stretch of
/// the sweep where both cuts keep the whole section ([`kept_turns`]).
///
/// Where no turn keeps the whole section from both, the region is unsplit and cut by both only
/// where both cuts are proved to apply all along it ([`wedge`]); otherwise [`RollWhy::Short`].
pub(super) fn turns(r: &Round, t: &Turned, cuts: &[Option<Cut>; 2], tol: f64) -> Check<Turns> {
    let mut ran = [0.0_f64; 2];
    if !t.whole {
        for ((k, cut), slot) in cuts.iter().enumerate().zip(&mut ran) {
            let Some(c) = cut
                .as_ref()
                .filter(|c| c.past.is_some() || c.crossing.is_some())
            else {
                continue;
            };
            let end = if k == 0 { 0.0 } else { t.sweep };
            *slot =
                run_past(r, t, end, c.at, c.normal, tol).ok_or(RollWhy::Short { edge: r.edge })?;
        }
    }
    let (from, to) = (-ran[0], t.sweep + ran[1]);
    let split = !t.whole
        && cuts.iter().enumerate().any(|(k, c)| {
            c.as_ref().is_some_and(|c| {
                let other = if k == 0 { t.sweep } else { 0.0 };
                along(r, t, k, c) && !section_kept(r, t, other, c.at, c.normal, tol)
            })
        });
    if !split {
        return Ok(Turns {
            from,
            to,
            middle: None,
        });
    }
    let mut spans = vec![(0.0, t.sweep)];
    for c in cuts.iter().flatten().filter(|c| !c.touches) {
        spans = kept_turns(r, t, c.at, c.normal, tol, spans);
    }
    let middle = spans
        .into_iter()
        .max_by(|x, y| (x.1 - x.0).total_cmp(&(y.1 - y.0)))
        .map(|(a, b)| 0.5 * (a + b));
    if middle.is_none() && !wedge(r, t, cuts, (from, to)) {
        return Err(RollWhy::Short { edge: r.edge });
    }
    Ok(Turns { from, to, middle })
}

/// Whether both `cuts` of the turned round `r` apply over its whole span `(from, to)`: the arc
/// is shorter than its round is wide, both ends cut on the walls of the rounds it crosses there
/// ([`crossed`]), and the region is the wedge between the two walls (row PF6244: the dimple's
/// side arcs, 1.25 long, chamfered 2).
///
/// A point of the section `x` out from the axis is `x a cos(s - phi) + k` from a cut's plane at
/// the turn `s`. Where that grows all the way from the cut's own end to the other, for one `x`
/// and so for every `x > 0`, the plane clips each circle of the section from its own end on and
/// never again: it does not bite the remote end (row PF2306), which is what the split is for. A
/// cut on an end face is no such pair: the face may end short of the other end.
fn wedge(r: &Round, t: &Turned, cuts: &[Option<Cut>; 2], (from, to): (f64, f64)) -> bool {
    let w = r.start - t.centre;
    let Some(x0) = unit(w - t.axis * w.dot(t.axis)) else {
        return false;
    };
    let y0 = t.axis.cross(x0);
    let [near, _] = section_reach(r, w, x0);
    near > 0.0
        && to - from < core::f64::consts::PI
        && cuts.iter().enumerate().all(|(k, c)| {
            let Some(c) = c.filter(|c| c.crossing.is_some() && along(r, t, k, c)) else {
                return false;
            };
            // the slope over the turns at both ends of the span: over less than half a turn
            // it changes sign at most once, so the same sign at both ends is the sign between
            let slope =
                |s: f64| y0.dot(c.normal) * fmath::cos(s) - x0.dot(c.normal) * fmath::sin(s);
            let inward = if k == 0 { 1.0 } else { -1.0 };
            inward * slope(from) >= 0.0 && inward * slope(to) >= 0.0
        })
}

/// The angle a corner piece's window spans either way from the vertex on the turned round `x`:
/// its reach at the section's nearest to the axis; `None` where that is a quarter turn or more.
pub(super) fn window(x: &Round, t: &Turned, reach: f64, x0: Vec3) -> Option<f64> {
    let [near, _] = section_reach(x, x.start - t.centre, x0);
    let span = reach / near;
    (near > 0.0 && span.is_finite() && span < core::f64::consts::FRAC_PI_2).then_some(span)
}

/// The two planes a straight round's window ends on: `reach` either way from `at`.
pub(super) fn window_cuts(x: &Round, at: Point3, reach: f64) -> [Cut; 2] {
    let plane = |at: Point3, normal: Vec3| Cut {
        at,
        normal,
        past: None,
        cliff: None,
        on: None,
        gap: None,
        crossing: None,
        wall: None,
        beside: None,
        end_wall: None,
        touches: false,
        against: None,
        ledge: false,
        owed: None,
    };
    // the start cut keeps what is past it along the edge, the end cut what is before it
    [
        plane(at - x.dir * reach, x.dir),
        plane(at + x.dir * reach, -x.dir),
    ]
}

impl Part<'_> {
    /// Bounds on the part's heights along the unit vector `n`. A straight round's are its
    /// section triangle's, which a wall's arc bulges past: [`all_clear`] compares none that is
    /// walled.
    fn heights(&self, n: Vec3) -> Option<(f64, f64)> {
        let r = self.r;
        let Some(t) = r.turned else {
            return heights(r, &self.cuts, n);
        };
        let w = r.start - t.centre;
        let x0 = unit(w - t.axis * w.dot(t.axis))?;
        let y0 = t.axis.cross(x0);
        // the section's box in its plane: out from the axis, and along it
        let xs = section_reach(r, w, x0);
        let ys = section_reach(r, w, t.axis);
        // a point x out from the axis stands x a cos(s - phi) over it at the turn s
        let (p, q) = (x0.dot(n), y0.dot(n));
        let (a, phi) = (fmath::hypot(p, q), fmath::atan2(q, p));
        let (from, to) = self.span;
        let tau = core::f64::consts::TAU;
        // whether the span holds the turn `s` or one a whole number of turns from it
        let holds = |s: f64| from + (s - from).rem_euclid(tau) <= to;
        let ends = [from, to].map(|s| a * fmath::cos(s - phi));
        let top = if holds(phi) { a } else { ends[0].max(ends[1]) };
        let bottom = if holds(phi + core::f64::consts::PI) {
            -a
        } else {
            ends[0].min(ends[1])
        };
        let up = t.axis.dot(n);
        let base = t.centre.to_vec().dot(n);
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for x in xs {
            for y in ys {
                for c in [bottom, top] {
                    let h = base + y * up + x * c;
                    (lo, hi) = (lo.min(h), hi.max(h));
                }
            }
        }
        // the rounding of the few products above
        let pad =
            rounding(t.centre) + 16.0 * f64::EPSILON * (xs[1].abs() + ys[0].abs() + ys[1].abs());
        (lo.is_finite() && hi.is_finite()).then_some((lo - pad, hi + pad))
    }

    /// The directions the part is bounded by: its sides and its ends, or its axis, its ends and
    /// the way out from the axis at its middle.
    fn sides(&self) -> [Vec3; 5] {
        let r = self.r;
        let [a, b] = r.feet;
        let [c0, c1] = self.cuts.map(|c| c.normal);
        match r.turned {
            Some(t) => {
                let out = self.middle() - t.centre;
                let out = out - t.axis * out.dot(t.axis);
                [t.axis, out, c0, c1, t.axis.cross(out)]
            }
            None => [c0, c1, r.dir.cross(a), r.dir.cross(b), r.dir.cross(b - a)],
        }
    }

    /// The edge's point at the part's middle.
    fn middle(&self) -> Point3 {
        let r = self.r;
        if let Some(t) = r.turned {
            return t.centre + t.turn(r.start - t.centre, 0.5 * (self.span.0 + self.span.1));
        }
        let [c0, c1] = self.cuts.map(|c| c.at);
        c0 + (c1 - c0) * 0.5
    }
}

impl Held<'_> {
    /// Bounds on the heights along the unit vector `n`; a corner piece lies within both its
    /// parts'.
    fn heights(&self, n: Vec3) -> Option<(f64, f64)> {
        let (lo, hi) = self.0.heights(n)?;
        match &self.1 {
            None => Some((lo, hi)),
            Some(p) => p.heights(n).map(|(l, h)| (lo.max(l), hi.min(h))),
        }
    }

    fn sides(&self) -> impl Iterator<Item = Vec3> + '_ {
        core::iter::once(&self.0)
            .chain(&self.1)
            .flat_map(Part::sides)
    }

    /// Whether a plane lies between the two with more than `gap` left.
    fn apart(&self, o: &Self, gap: f64) -> bool {
        self.sides()
            .chain(o.sides())
            .chain([self.0.middle() - o.0.middle()])
            .filter_map(unit)
            .any(|n| match (self.heights(n), o.heights(n)) {
                (Some((a0, a1)), Some((b0, b1))) => a0 - b1 > gap || b0 - a1 > gap,
                _ => false,
            })
    }
}

/// A round's region as it is compared: its cuts and the angles it is turned over.
struct Taken<'a> {
    r: &'a Round,
    cuts: [Cut; 2],
    turns: Turns,
}

impl<'a> Taken<'a> {
    fn new(r: &'a Round, cuts: &[Cut; 2], tol: f64) -> Check<Self> {
        let turns = match &r.turned {
            Some(t) => turns(r, t, &cuts.map(Some), tol)?,
            None => Turns {
                from: 0.0,
                to: 0.0,
                middle: None,
            },
        };
        Ok(Self {
            r,
            cuts: *cuts,
            turns,
        })
    }

    fn part(&self, span: (f64, f64)) -> Held<'a> {
        Held(
            Part {
                r: self.r,
                cuts: self.cuts,
                span,
            },
            None,
        )
    }

    fn whole(&self) -> Held<'a> {
        self.part((self.turns.from, self.turns.to))
    }

    /// The parts of the region that may lie past the plane of its own end cut `k`: none of a
    /// straight round's, a convex prism its cuts bound, nor of a turned one's the plane cuts all
    /// along; of a turn the plane cuts only one part of, or that ends on a plane through its
    /// axis, the turns whose section the plane does not keep ([`kept_turns`]).
    fn excess(&self, k: usize, tol: f64) -> Vec<Held<'a>> {
        let (Some(t), Some(c)) = (&self.r.turned, self.cuts.get(k)) else {
            return Vec::new();
        };
        let Turns { from, to, middle } = self.turns;
        let span = match (along(self.r, t, k, c), middle) {
            (true, None) => return Vec::new(),
            (true, Some(m)) if k == 0 => (m, to),
            (true, Some(m)) => (from, m),
            (false, _) => (from, to),
        };
        let mut kept = kept_turns(self.r, t, c.at, c.normal, tol, vec![span]);
        kept.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut out = Vec::new();
        let mut at = span.0;
        for (a, b) in kept.into_iter().chain([(span.1, span.1)]) {
            if a > at {
                out.push(self.part((at, a)));
            }
            at = at.max(b);
        }
        out
    }

    /// Whether everything of the region past its end cut `k` is apart from `o`.
    fn clears(&self, k: usize, o: &Held<'_>, (tol, gap): (f64, f64)) -> bool {
        self.excess(k, tol).iter().all(|x| x.apart(o, gap))
    }
}

/// Whether the regions of two rounds that meet at a corner are proved apart but for that
/// corner, by the cuts matched there:
/// - one plane, each region cut on its own side of it (a mitre, a plain join): what either
///   brings back past the plane ([`Taken::excess`]) is apart from the other; or
/// - each cut on the other's wall ([`crossed`]): a round's region lies wholly behind its own
///   wall, so the plane parts it from the other, which is cut on it, but for what the other
///   brings back past it. Their common part past the corner is the corner's piece.
///
/// Sharing the vertex alone proves nothing: a long turn may come back to its neighbour.
fn joined(a: &Taken<'_>, b: &Taken<'_>, (tol, gap): (f64, f64)) -> bool {
    let behind = |x: &Taken<'_>, k: usize, o: &Taken<'_>| {
        x.cuts.get(k).is_some_and(|c| {
            o.whole()
                .heights(c.normal)
                .is_some_and(|(_, hi)| hi <= c.at.to_vec().dot(c.normal) + gap)
        }) && x.clears(k, &o.whole(), (tol, gap))
    };
    a.r.ends.iter().zip(&a.cuts).enumerate().any(|(i, (v, c))| {
        b.r.ends.iter().zip(&b.cuts).enumerate().any(|(j, (u, d))| {
            if v != u {
                return false;
            }
            if c.crossing.is_some_and(|x| x.with == b.r.edge)
                && d.crossing.is_some_and(|x| x.with == a.r.edge)
            {
                return behind(a, i, b) || behind(b, j, a);
            }
            c.at == d.at
                && (c.normal + d.normal).length() <= 1e-9
                && a.clears(i, &b.whole(), (tol, gap))
                && b.clears(j, &a.whole(), (tol, gap))
        })
    })
}

/// A corner piece before it is made: its two rounds and, for each, the end it is at.
struct Corner<'a> {
    of: [(usize, usize); 2],
    held: Held<'a>,
}

/// The corner pieces the rounds' crossings make ([`corner_piece`]), each once.
fn corners<'a>(regions: &[Taken<'a>], budget: &mut Budget) -> Result<Vec<Corner<'a>>, InsertError> {
    let index: BTreeMap<EdgeId, usize> = regions
        .iter()
        .enumerate()
        .map(|(i, x)| (x.r.edge, i))
        .collect();
    let part = |x: &Taken<'a>, k: usize, reach: f64| -> Option<Part<'a>> {
        let at = x.cuts.get(k)?.at;
        let span = match &x.r.turned {
            Some(t) => {
                let w = x.r.start - t.centre;
                let x0 = unit(w - t.axis * w.dot(t.axis))?;
                let a = if k == 0 { 0.0 } else { t.sweep };
                let s = window(x.r, t, reach, x0)?;
                (a - s, a + s)
            }
            None => (0.0, 0.0),
        };
        let mut cuts = window_cuts(x.r, at, reach);
        // a straight round shorter than the reach: the piece takes nothing of the body past
        // that round's other end ([`piece_stays`]), so it is bounded there
        let other = 1 - k.min(1);
        if let (None, Some(own), Some(back)) = (&x.r.turned, x.cuts.get(other), cuts.get_mut(other))
            && (own.at - at).length() < reach
        {
            *back = *own;
        }
        Some(Part { r: x.r, cuts, span })
    };
    let mut out = Vec::new();
    for (i, x) in regions.iter().enumerate() {
        for (k, c) in x.cuts.iter().enumerate() {
            let Some(cross) = c.crossing.filter(|c| c.with > x.r.edge) else {
                continue;
            };
            budget.charge(1)?;
            let Some((j, o)) = index
                .get(&cross.with)
                .and_then(|j| Some((*j, regions.get(*j)?)))
            else {
                continue;
            };
            // the pair's other end, and the piece's two windows; one that is not made is
            // refused by the piece itself
            let made = o.cuts.iter().enumerate().find_map(|(m, d)| {
                let back = d.crossing.filter(|b| b.with == x.r.edge)?;
                Some((m, part(x, k, cross.reach)?, part(o, m, back.reach)?))
            });
            if let Some((m, a, b)) = made {
                out.push(Corner {
                    of: [(i, k), (j, m)],
                    held: Held(a, Some(b)),
                });
            }
        }
    }
    Ok(out)
}

/// Whether the regions and corner pieces of `rounds` between `ends` are proved apart but where
/// they meet at a corner, the pairs of straight regions being [`all_apart`]'s. Closed form, no
/// region made; every pair visited is charged and none is kept. A straight round on a circular
/// wall is proved apart from no other.
///
/// A piece's own two rounds are not compared with it (it is their common part), nor a round one
/// of them meets at its other end, which that end's cut parts from the piece where the piece
/// stays on its side of it ([`piece_stays`]).
pub(super) fn all_clear(
    rounds: &[Round],
    ends: &[[Option<Cut>; 2]],
    (tol, gap): (f64, f64),
    budget: &mut Budget,
) -> Result<Check<bool>, InsertError> {
    let mut regions = Vec::with_capacity(rounds.len());
    for (r, cuts) in rounds.iter().zip(ends) {
        let [Some(c0), Some(c1)] = *cuts else {
            return Ok(Ok(false));
        };
        match Taken::new(r, &[c0, c1], tol) {
            Ok(x) => regions.push(x),
            Err(why) => return Ok(Err(why)),
        }
    }
    let meet = |a: &Taken<'_>, b: &Taken<'_>| a.r.ends.iter().any(|v| b.r.ends.contains(v));
    for (i, a) in regions.iter().enumerate() {
        for b in regions.iter().take(i) {
            budget.charge(1)?;
            if a.r.turned.is_none() && b.r.turned.is_none() {
                continue;
            }
            // a straight round's section bulges past its triangle along a wall's arc, and only
            // the triangle is bounded ([`heights`]); a turned round's walls are read
            // ([`section_reach`])
            if [a, b].iter().any(|x| x.r.turned.is_none() && x.r.walled()) {
                return Ok(Ok(false));
            }
            let clear = if meet(a, b) {
                joined(a, b, (tol, gap))
            } else {
                a.whole().apart(&b.whole(), gap)
            };
            if !clear {
                return Ok(Ok(false));
            }
        }
    }
    let corners = corners(&regions, budget)?;
    for (n, p) in corners.iter().enumerate() {
        let own = p.of.map(|(i, _)| i);
        for (k, x) in regions.iter().enumerate() {
            if own.contains(&k) {
                continue;
            }
            budget.charge(1)?;
            // a round the piece's own round meets at its other end: beyond that end's cut, but
            // for what it brings back past the cut
            let beyond = own.iter().filter_map(|i| regions.get(*i)).any(|o| {
                x.r.ends
                    .iter()
                    .enumerate()
                    .any(|(e, v)| o.r.ends.contains(v) && x.clears(e, &p.held, (tol, gap)))
            });
            if !(beyond || x.whole().apart(&p.held, gap)) {
                return Ok(Ok(false));
            }
        }
        for q in corners.iter().take(n) {
            budget.charge(1)?;
            // two pieces of one round, at its two ends: each on its side of the other's cut
            let shared = q.of.iter().any(|(i, _)| own.contains(i));
            if !(shared || p.held.apart(&q.held, gap)) {
                return Ok(Ok(false));
            }
        }
    }
    Ok(Ok(true))
}

/// Whether the corner piece `piece` of the rounds of `of` (each with its end cuts and the index
/// of the end at the corner) takes nothing of `body` past either round's other end: it is the
/// common part of the two rounds run on *both* ways past the corner, so on a round shorter than
/// its reach it runs on past that round's other cut too, where the region was cut. Read from
/// the windows' heights where they stay on the kept side; otherwise what is past the plane is
/// cut off and must hold nothing of the body (the dimple's side arcs, row PF6244: past the
/// notch's front there the slope has ended the part).
// perf: two Booleans for each such end, only where the regions are to be proved apart
pub(super) fn piece_stays(
    piece: &Brep,
    of: [(&[Option<Cut>; 2], usize); 2],
    body: &Brep,
    gap: f64,
    cx: &mut Cx<'_>,
) -> Result<bool, CreaseError> {
    let Some(b) = piece.bounding_box() else {
        return Ok(false);
    };
    for (cuts, k) in of {
        let Some(c) = cuts.get(1 - k.min(1)).and_then(Option::as_ref) else {
            return Ok(false);
        };
        let n = c.normal;
        // the lowest corner of the piece's box over the plane
        if b.span_along(c.at, n)[0] >= -gap {
            continue;
        }
        let Some(e1) = unit(n.cross(if n.x.abs() < 0.9 * n.length() {
            Vec3::X
        } else {
            Vec3::Y
        })) else {
            return Ok(false);
        };
        let middle = b.mid();
        let foot = middle - n * (middle - c.at).dot(n);
        let big = 2.0 * b.max_length() + 1.0;
        let past = keep_side(piece, foot, -n, e1, big, cx)?;
        if past.faces().next().is_none() {
            continue;
        }
        let held = boolean(&past, body, BooleanOp::Intersect, cx)
            .map_err(CreaseError::Boolean)?
            .body;
        if held.faces().next().is_some() {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

    use scx_brep::VertexId;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    use super::super::{Crossing, Wall};
    use super::*;

    const TOL: f64 = 1e-6;
    const GAP: f64 = 1e-5;
    const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

    /// A block, for edges, vertices and faces to name the rounds by.
    fn names() -> Brep {
        let doc = scx_brep::Document::default();
        scx_make::block(
            &Frame::WORLD,
            [Length::from_mm(1.0); 3],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    }

    /// A chamfer named by `body`'s edge `k`, from the vertices `ends`.
    fn chamfer(
        body: &Brep,
        k: usize,
        ends: [usize; 2],
        start: Point3,
        dir: Vec3,
        feet: [Vec3; 2],
        turned: Option<Turned>,
    ) -> Round {
        let v = |k: usize| body.vertices().nth(k).unwrap().id();
        Round {
            chain: k,
            edge: body.edges().nth(k).unwrap().id(),
            ask: 0,
            start,
            dir,
            feet,
            circle: None,
            equal_chamfer: None,
            ends: ends.map(v),
            faces: [body.faces().next().unwrap().id(); 2],
            blend: None,
            turned,
            walls: [None; 2],
            taper: None,
            off: [false; 2],
            floors: [None; 2],
            note: None,
            arcs: Vec::new(),
            across: Vec::new(),
            beside: Vec::new(),
            landed: <[_; 2]>::default(),
        }
    }

    /// A chamfer turned about `axis` through `centre` from `start` by `sweep`, its feet `out`
    /// along the radius and `up` along the axis.
    fn arc(
        body: &Brep,
        k: usize,
        ends: [usize; 2],
        (centre, axis, start, sweep): (Point3, Vec3, Point3, f64),
        (out, up): (f64, f64),
    ) -> Round {
        let w = start - centre;
        let x0 = unit(w).unwrap();
        let t = Turned {
            centre,
            axis,
            radius: w.length(),
            sweep,
            whole: false,
        };
        chamfer(
            body,
            k,
            ends,
            start,
            axis.cross(x0),
            [x0 * out, axis * up],
            Some(t),
        )
    }

    fn plane(at: Point3, normal: Vec3) -> Cut {
        let line = chamfer(&names(), 0, [0, 1], at, Vec3::X, [Vec3::Y, Vec3::Z], None);
        Cut {
            normal,
            ..window_cuts(&line, at, 0.0)[0]
        }
    }

    /// The planes through the axis at both ends of the turned round `r`.
    fn square(r: &Round) -> [Option<Cut>; 2] {
        let t = r.turned.unwrap();
        let end = t.centre + t.turn(r.start - t.centre, t.sweep);
        [
            Some(plane(r.start, r.dir)),
            Some(plane(end, -t.turn(r.dir, t.sweep))),
        ]
    }

    fn crossing(at: Point3, normal: Vec3, o: &Round) -> Cut {
        Cut {
            crossing: Some(Crossing {
                with: o.edge,
                reach: 3.1,
            }),
            ..plane(at, normal)
        }
    }

    fn clear(rounds: &[Round], ends: &[[Option<Cut>; 2]]) -> bool {
        all_clear(rounds, ends, (TOL, GAP), &mut Budget::unlimited())
            .unwrap()
            .unwrap()
    }

    /// Two arcs of radius 50 meeting at the origin, in the walls `y = 0` (from `x < 0`) and
    /// `x = 0` (from `y < 0`), chamfered 1 onto `y > 0` and `x > 0`: each is cut on the other's
    /// wall, and their corner piece fills `0 < x, y < 1` past both. A third arc about z near the
    /// diagonal, its centre `c` out along x and y, radius 3 and foot 0.3 towards the corner.
    fn turn_and_third(c: f64) -> (Vec<Round>, Vec<[Option<Cut>; 2]>) {
        let body = names();
        let above = Point3::new(0.0, 0.0, 50.0);
        let from = |axis: Vec3| {
            let w = ORIGIN - above;
            above + (w * fmath::cos(-0.2) + axis.cross(w) * fmath::sin(-0.2))
        };
        let (y, x) = (-Vec3::Y, Vec3::X);
        let r = arc(&body, 0, [0, 1], (above, y, from(y), 0.2), (1.0, -1.0));
        let o = arc(&body, 1, [2, 1], (above, x, from(x), 0.2), (1.0, 1.0));
        assert!(
            from(y).x < -9.0 && from(x).y < -9.0,
            "both arrive at the origin"
        );
        let mid = Point3::new(c, c, 0.0);
        let turned = |a: f64| mid + Vec3::new(fmath::cos(a), fmath::sin(a), 0.0) * 3.0;
        let third = arc(
            &body,
            2,
            [3, 4],
            (mid, Vec3::Z, turned(225.0_f64.to_radians() - 0.15), 0.3),
            (0.3, -0.3),
        );
        let ends = vec![
            [square(&r)[0], Some(crossing(ORIGIN, -Vec3::X, &o))],
            [square(&o)[0], Some(crossing(ORIGIN, -Vec3::Y, &r))],
            square(&third),
        ];
        (vec![r, o, third], ends)
    }

    /// A third region that enters only the piece the corner adds, clear of both regions the
    /// piece joins (both end at the walls, 0.3 mm short of it), is not proved apart from the
    /// tool; one past the piece is.
    #[test]
    fn a_third_region_in_the_corner_piece_alone_is_not_clear() {
        let (rounds, ends) = turn_and_third(3.0);
        let of = |k: usize| {
            Taken::new(&rounds[k], &ends[k].map(Option::unwrap), TOL)
                .unwrap()
                .whole()
        };
        // the pairs of regions alone are apart
        assert!(of(2).apart(&of(0), GAP) && of(2).apart(&of(1), GAP));
        assert!(!clear(&rounds, &ends));
        // in any order of the rounds
        let (mut rounds, mut ends) = turn_and_third(3.0);
        rounds.reverse();
        ends.reverse();
        assert!(!clear(&rounds, &ends));
        let (rounds, ends) = turn_and_third(5.0);
        assert!(clear(&rounds, &ends));
        // and the two rounds of the corner without the third
        assert!(clear(&rounds[..2], &ends[..2]));
    }

    /// An arc of radius 10 about z leaving `(10, 0, 0)` towards y, joined there to the straight
    /// round that arrives along `x = 10` from `y = -10`, both chamfered 1 inward: turned a
    /// quarter or three quarters round it is clear of the line; turned 340 degrees it comes back
    /// over the line's region (`9 < x < 10`, `y < 0`) and the shared vertex excuses nothing.
    #[test]
    fn a_long_turn_back_to_its_neighbour_is_not_clear() {
        let body = names();
        let at = Point3::new(10.0, 0.0, 0.0);
        let is = |degrees: f64| {
            let r = arc(
                &body,
                0,
                [0, 1],
                (ORIGIN, Vec3::Z, at, degrees.to_radians()),
                (-1.0, -1.0),
            );
            let from = Point3::new(10.0, -10.0, 0.0);
            let feet = [-Vec3::X, -Vec3::Z];
            let line = chamfer(&body, 1, [2, 0], from, Vec3::Y, feet, None);
            let ends = [
                square(&r),
                [Some(plane(from, Vec3::Y)), Some(plane(at, -Vec3::Y))],
            ];
            clear(&[r, line], &ends)
        };
        assert!(is(90.0));
        assert!(is(270.0));
        assert!(!is(340.0));
    }

    /// A straight round along z between the plane `x = 0` and a wall of radius 1 about
    /// `(0, 1)`, and a small arc about z in the wall's bulge: past the chord from the edge to
    /// the wall's foot, so past the section's triangle, but inside the wall's circle. Taken for
    /// its triangle the straight round would be clear of the arc; it is not, in either order.
    /// A turned round's own wall is read, and stays eligible.
    #[test]
    fn a_turned_region_in_a_straight_rounds_wall_bulge_is_not_clear() {
        let body = names();
        let root = 3.0_f64.sqrt();
        let offset = root / (2.0 + root);
        // on the wall, and on the plane
        let feet = [
            Vec3::new(root / 2.0, 0.5, 0.0),
            Vec3::new(0.0, 1.0 - 0.5 * (1.0 - offset), 0.0),
        ];
        let wall = Wall {
            k: 0,
            centre: Vec3::Y,
            radius: 1.0,
        };
        let line = |walled: bool| Round {
            walls: [walled.then_some(wall), None],
            ..chamfer(&body, 0, [0, 1], ORIGIN, Vec3::Z, feet, None)
        };
        let line_ends = [
            Some(plane(ORIGIN, Vec3::Z)),
            Some(plane(Point3::new(0.0, 0.0, 10.0), -Vec3::Z)),
        ];
        let small = |x: f64| {
            let centre = Point3::new(x, 0.2, 5.0);
            let start = centre + Vec3::X * 0.04;
            arc(
                &body,
                1,
                [2, 3],
                (centre, Vec3::Z, start, 0.3),
                (-0.03, -0.03),
            )
        };
        let third = small(0.5);
        // the arc's region: inside the wall's circle, beyond the chord
        let t = third.turned.unwrap();
        for a in [0.0, 0.15, 0.3] {
            for out in [0.0, -0.03] {
                let q = t.centre + t.turn(Vec3::X * (0.04 + out), a);
                assert!(fmath::hypot(q.x, q.y - 1.0) < 0.99, "{q:?}");
                assert!(0.5 * q.x - 0.5 * root * q.y > 0.05, "{q:?}");
            }
        }
        let is = |line: Round, third: Round, swap: bool| {
            let mut ends = vec![line_ends, square(&third)];
            let mut rounds = vec![line, third];
            if swap {
                rounds.reverse();
                ends.reverse();
            }
            clear(&rounds, &ends)
        };
        for swap in [false, true] {
            // on two planes the triangle is the section
            assert!(is(line(false), small(0.5), swap));
            assert!(!is(line(true), small(0.5), swap));
            // a wall of the turned round itself, bulging 0.03 at most
            let walled = Round {
                walls: [
                    Some(Wall {
                        k: 0,
                        centre: Vec3::new(-0.015, 0.0, 0.015),
                        radius: 0.015 * core::f64::consts::SQRT_2,
                    }),
                    None,
                ],
                ..small(3.0)
            };
            assert!(is(line(false), walled, swap));
        }
    }

    /// Two straight rounds, 3.1 and 1.58 long, crossing at a skew corner whose reach (8.5) is
    /// longer than both, and a third past their other ends: the piece is bounded by those ends,
    /// so the third is clear, as it is of the two regions run on past the corner.
    #[test]
    fn a_piece_is_bounded_by_the_other_ends_of_short_rounds() {
        let body = names();
        let (b, r2) = (0.2573, 2.654);
        let (sin, cos) = (fmath::sin(b), fmath::cos(b));
        let (d2, f2) = (Vec3::new(cos, sin, 0.0), Vec3::new(-sin, cos, 0.0));
        let (from, from2) = (ORIGIN - Vec3::Y * 3.099, ORIGIN - d2 * 1.576);
        let down = -Vec3::Z;
        let r = chamfer(&body, 0, [0, 1], from, Vec3::Y, [Vec3::X, down], None);
        let o = chamfer(&body, 1, [2, 1], from2, d2, [f2 * r2, down * r2], None);
        let start = Point3::new(-0.730_607_9, -3.283_358, -2.629_442_4);
        let dir = unit(Vec3::new(-0.599_030_8, 0.485_383, 0.636_840_2)).unwrap();
        let e = Vec3::new(0.797_258_4, 0.287_610_1, 0.530_716);
        let e = unit(e - dir * e.dot(dir)).unwrap();
        let feet = [e * 1.423, dir.cross(e) * 1.423];
        let third = chamfer(&body, 2, [3, 4], start, dir, feet, None);
        let cut = |normal: Vec3, x: &Round| {
            Some(Cut {
                crossing: Some(Crossing {
                    with: x.edge,
                    reach: 3.1 * r2 / cos,
                }),
                ..plane(ORIGIN, normal)
            })
        };
        let ends = [
            [Some(plane(from, Vec3::Y)), cut(-f2, &o)],
            [Some(plane(from2, d2)), cut(-Vec3::X, &r)],
            [
                Some(plane(start, dir)),
                Some(plane(start + dir * 4.204, -dir)),
            ],
        ];
        assert!(clear(&[r, o, third], &ends));
    }

    /// The end cuts of the arc `r` about z on the planes at its ends whose normals (towards the
    /// side kept) are `normals`; crossings where `pair`, else caps.
    fn cut_on(r: &Round, normals: [Vec3; 2], pair: bool) -> [Option<Cut>; 2] {
        let [a, b] = square(r).map(|c| c.unwrap().at);
        [(a, normals[0]), (b, normals[1])].map(|(at, n)| {
            Some(if pair {
                crossing(at, n, r)
            } else {
                plane(at, n)
            })
        })
    }

    /// The dimple's side arc (radius 7.72, between `y = 5` and `x = 5`, 1.25 long) chamfered so
    /// that the two walls cross within its section: the wedge between them where both ends are
    /// crossings, refused where they are caps. Beside it a 150-degree arc whose two planes each
    /// bite the other end (row PF2306): no turn keeps the whole section there either, and it is
    /// refused, crossings or not.
    #[test]
    fn only_a_short_crossing_pair_is_cut_unsplit() {
        let body = names();
        let radius = 59.64_f64.sqrt();
        let a = fmath::asin(5.0 / radius);
        let start = Point3::new(radius * fmath::cos(a), 5.0, 0.0);
        let sweep = core::f64::consts::FRAC_PI_2 - 2.0 * a;
        let short = arc(
            &body,
            0,
            [0, 1],
            (ORIGIN, Vec3::Z, start, sweep),
            (-1.3, -1.5),
        );
        let t = short.turned.unwrap();
        let walls = [Vec3::Y, Vec3::X];
        let got = turns(&short, &t, &cut_on(&short, walls, true), TOL).unwrap();
        assert_eq!(got.middle, None);
        let refused = |got: Check<Turns>| matches!(got, Err(RollWhy::Short { .. }));
        assert!(refused(turns(
            &short,
            &t,
            &cut_on(&short, walls, false),
            TOL
        )));

        let start = Point3::new(10.0, 0.0, 0.0);
        let sweep = 150.0_f64.to_radians();
        let long = arc(
            &body,
            0,
            [0, 1],
            (ORIGIN, Vec3::Z, start, sweep),
            (-1.2, -1.0),
        );
        let t = long.turned.unwrap();
        let towards = |d: f64| {
            let d = d.to_radians();
            Vec3::new(fmath::cos(d), fmath::sin(d), 0.0)
        };
        let bite = [towards(40.0), towards(110.0)];
        assert!(refused(turns(&long, &t, &cut_on(&long, bite, true), TOL)));
        assert!(refused(turns(&long, &t, &cut_on(&long, bite, false), TOL)));
        // planes that keep a common stretch split it there
        let wide = [towards(70.0), towards(80.0)];
        let got = turns(&long, &t, &cut_on(&long, wide, true), TOL).unwrap();
        assert!((got.middle.unwrap() - 0.5 * sweep).abs() < 1e-9);
    }

    /// Forty arcs in a row, the last over the one before it: refused by the closed forms, each
    /// pair charged once (40 * 39 / 2 at most), and a budget short of them runs out instead.
    #[test]
    fn a_crowded_refusal_is_charged_by_the_pair() {
        let body = names();
        let mut rounds = Vec::new();
        for k in 0..40_u32 {
            let y = 5.0 * f64::from(k.min(38));
            let centre = Point3::new(0.0, y, 0.0);
            let start = Point3::new(2.0, y, 0.0);
            let ends = if k % 2 == 0 { [0, 1] } else { [2, 3] };
            let mut r = arc(&body, 0, ends, (centre, Vec3::Z, start, 1.0), (-0.5, -0.5));
            // arcs that share no vertex
            r.ends = [0, 1].map(|j| VertexId::from_raw(100 + 2 * k + j));
            rounds.push(r);
        }
        let ends: Vec<_> = rounds.iter().map(square).collect();
        let mut budget = Budget::new(10_000);
        let got = all_clear(&rounds, &ends, (TOL, GAP), &mut budget);
        assert!(matches!(got, Ok(Ok(false))));
        assert_eq!(budget.used(), 40 * 39 / 2);
        let mut budget = Budget::new(100);
        let got = all_clear(&rounds, &ends, (TOL, GAP), &mut budget);
        assert!(got.is_err());
        let (rounds, ends) = (&rounds[..39], &ends[..39]);
        assert!(clear(rounds, ends));
    }
}
