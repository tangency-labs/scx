// Written for solidcorex. Apache-2.0.
//! Reading a loop whose boundary holds a segment no longer than the resolution (the pin's
//! `prism::sheet` `short_seg` and `short_runs`, SolidCraft #24489).
//!
//! A [`Region`] refuses a line shorter than the resolution
//! ([`Degenerate::Short`](crate::Degenerate)). The pin's loose profile keeps such a segment: a
//! sheet whose strip is no wider than the tolerance has one across the strip's end. A reader
//! of such a profile ([`Region::new_collapsing`]) merges its two ends instead: the segment
//! goes, and its neighbours meet where it was, within the resolution, so the strip reads back
//! within the resolution of the pin's answer.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `short_seg(s, near)`: every point of `s` within `near` of its start, by a bound for the whole segment | [`is_short`]: a line's end; an arc's end where it turns at most half a turn, its diameter where it turns more; a cubic's control points; an ellipse arc and a whole circle never (a circle has no ends, and the ellipse's bound is its box) |
//! | `short_runs`: a chain of short segments is one run | a chain of short segments is removed whole; the joint it leaves must close within the resolution, as every joint of a [`Region`] (`PlanarError::Open` where the chain is longer) |
//! | the loop kept with the short segment, its starts not split as one point | the loop without it |
//! | `region_loops_with_data`, `sheet_regions_with_data`, `planar_face_regions_with_data`: data per segment | the data of the piece a boundary came from is the arrangement's own (`Kept`, [`Profile::outer_pieces`](crate::Profile)) |

use scx_num::certified::Verdict;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};

use std::collections::VecDeque;

use crate::cert::{IP, Iv, greater};
use crate::general::sweep;
use crate::region::joint_closes;
use crate::winding::arc_sweep;
use crate::{PlanarError, Region, Segment};

/// Whether every point of `s` lies within `near` of its start, by a bound that holds for the
/// whole segment. A straight side exactly `near` long stays, as in [`Region::new`].
#[must_use]
pub fn is_short(s: &Segment, near: f64) -> bool {
    let start = s.start();
    let within = |q: Point2| q.distance(start) <= near;
    match *s {
        Segment::Line { end, .. } => crate::cert::shorter(start, end, near),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            if !within(end) {
                return false;
            }
            // within half a turn the end is the farthest point; past it, the diameter bounds
            let turn = {
                let a = scx_num::fmath::atan2(start.y - centre.y, start.x - centre.x);
                let b = scx_num::fmath::atan2(end.y - centre.y, end.x - centre.x);
                let d = match sense {
                    Sense::Forward => b - a,
                    Sense::Reversed => a - b,
                };
                d.rem_euclid(core::f64::consts::TAU)
            };
            turn <= core::f64::consts::PI || 2.0 * centre.distance(start) <= near
        }
        Segment::Cubic { c1, c2, end, .. } => [c1, c2, end].into_iter().all(within),
        // within the hull of its control points (positive weights)
        Segment::Conic { apex, end, .. } => [apex, end].into_iter().all(within),
        Segment::Bezier(b) => b.controls().iter().skip(1).copied().all(within),
        Segment::Circle { .. } | Segment::Ellipse { .. } => false,
    }
}

/// A segment that is left, as the walk over a loop's joints has it.
#[derive(Clone, Copy)]
struct Kept {
    /// As it is now: one a sliver was cut from, or whose end met such a cut, is no longer as given.
    now: Segment,
    /// As it was given.
    was: Segment,
    /// A removed run follows it: its joint is still to be looked at.
    run: bool,
    /// The joint after it is where a sliver was, whose two ends may have stood too far apart.
    sliver: bool,
}

/// `loop_`'s segments less those [`is_short`] finds (the chains of them whole), and less the
/// sliver such a removal leaves: where the two lines either side of what was removed run back
/// along each other within `near`, the shorter is gone and the longer is cut where the shorter
/// began (a strip no wider than `near` and its short end are both within the resolution, and
/// a region could not hold the two sides touching). Where the sliver's ends stood further apart
/// than `near`, its neighbours are then made to meet if that is within `near` of the loop as given
/// ([`meet`]); else the joint stays open. A loop of no short segment comes back as it is.
#[must_use]
pub fn without_short(loop_: Vec<Segment>, near: f64) -> Vec<Segment> {
    if !loop_.iter().any(|s| is_short(s, near)) {
        return loop_;
    }
    let mut kept: VecDeque<Kept> = VecDeque::new();
    let loop_first_short = loop_.first().is_some_and(|s| is_short(s, near));
    for s in loop_ {
        if is_short(&s, near) {
            if let Some(last) = kept.back_mut() {
                last.run = true;
            }
        } else {
            kept.push_back(Kept {
                now: s,
                was: s,
                run: false,
                sliver: false,
            });
        }
    }
    // The loop is cyclic: a run removed before the first kept segment follows the last.
    if loop_first_short && let Some(last) = kept.back_mut() {
        last.run = true;
    }
    while let Some(k) = kept.iter().position(|x| x.run) {
        // turned so that the joint's two segments are the last and the first
        kept.rotate_left(k + 1);
        let (Some(&a), Some(&b)) = (kept.back(), kept.front()) else {
            break;
        };
        let found = (kept.len() > 2)
            .then(|| sliver(&a.now, &b.now, near))
            .flatten();
        match found {
            Some(Sliver::A(cut)) => {
                // `a` goes and `b` starts where it began; the joint before `a` is one now
                kept.pop_back();
                if let Some(first) = kept.front_mut() {
                    first.now = cut;
                }
                if let Some(before) = kept.pop_back() {
                    // the joint, made to meet where `b` now starts
                    let moved = before.now.moved_to([before.now.start(), cut.start()]);
                    kept.extend(moved.segments().iter().map(|&now| Kept {
                        now,
                        run: false,
                        sliver: false,
                        ..before
                    }));
                }
                if let Some(before) = kept.back_mut() {
                    before.run = true;
                }
            }
            Some(Sliver::B(cut)) => {
                kept.pop_front();
                // (a curved neighbour stays as it is, and the cut may have to meet its start)
                if let Some(first) = kept.front_mut()
                    && let Segment::Line { end, .. } = first.now
                {
                    first.now = Segment::line(cut.end(), end);
                }
                if let Some(last) = kept.back_mut() {
                    *last = Kept {
                        now: cut,
                        run: true,
                        sliver: true,
                        ..a
                    };
                }
            }
            Some(Sliver::Both) => {
                kept.pop_back();
                kept.pop_front();
                if let Some(before) = kept.back_mut() {
                    before.run = true;
                    before.sliver = true;
                }
            }
            None => {
                if let Some(last) = kept.back_mut() {
                    last.run = false;
                }
            }
        }
    }
    meet(kept.make_contiguous(), near);
    kept.into_iter().map(|x| x.now).collect()
}

/// Makes the segments beside each dropped sliver meet, where it left them apart by more than
/// [`Region::new`] closes and no more than its own two ends can be, `near` along it and `near`
/// across ([`joined`] says how).
///
/// A segment may have such a joint at both its ends. So the joints are all answered from the
/// segments as they stand, whichever is first in the loop, and every segment that moves is then
/// held to the loop as given, with both its ends moved ([`stays`]). One not proved within `near` of
/// it over its whole length keeps its ends, and the joints there stay open for [`Region::new`] to
/// name.
fn meet(kept: &mut [Kept], near: f64) {
    let n = kept.len();
    if n < 2 {
        return;
    }
    let reach = near * (1.0 + 1e-9);
    let mut joints: Vec<Option<Joined>> = kept
        .iter()
        .zip(kept.iter().cycle().skip(1))
        .map(|(last, first)| {
            last.sliver
                .then(|| joined(last, first, near, reach))
                .flatten()
        })
        .collect();
    // Each round opens a joint, so there are no more rounds than joints.
    while joints.iter().any(Option::is_some) {
        let before = joints.iter().cycle().skip(n - 1);
        let next = kept
            .iter()
            .cycle()
            .skip(1)
            .zip(joints.iter().cycle().skip(1));
        let off: Vec<bool> = kept
            .iter()
            .zip(before.zip(&joints))
            .zip(next)
            .map(|((k, (before, after)), (next, _))| {
                let start = before.and_then(|j| j.start);
                let end = after.and_then(|j| j.end);
                if start.is_none() && end.is_none() {
                    return false;
                }
                // the reader's own move at the other end, which comes after
                let read = || {
                    let to = next.now.start();
                    (after.is_none() && joint_closes(k.now.end(), to, near)).then_some(End {
                        at: to,
                        given: false,
                    })
                };
                !stays(k, start, end.or_else(read), reach)
            })
            .collect();
        if !off.contains(&true) {
            break;
        }
        for (i, _) in off.iter().enumerate().filter(|(_, off)| **off) {
            for k in [i, (i + n - 1) % n] {
                if let Some(j) = joints.get_mut(k) {
                    *j = None;
                }
            }
        }
    }
    let starts: Vec<Option<End>> = (0..n)
        .map(|i| joints.get((i + n - 1) % n).copied().flatten()?.start)
        .collect();
    for ((k, start), after) in kept.iter_mut().zip(starts).zip(&joints) {
        let ends = [
            start.map_or_else(|| k.now.start(), |e| e.at),
            after
                .and_then(|j| j.end)
                .map_or_else(|| k.now.end(), |e| e.at),
        ];
        if ends != [k.now.start(), k.now.end()] {
            k.now = k.now.with_ends(ends);
        }
    }
}

/// Where an end is put.
#[derive(Clone, Copy)]
struct End {
    at: Point2,
    /// Whether that is a point of the loop as given.
    given: bool,
}

/// How a joint is closed: where the segment before it ends and the one after it starts, `None` for
/// one that stays.
#[derive(Clone, Copy)]
struct Joined {
    end: Option<End>,
    start: Option<End>,
}

/// How `last` and `first` are made to meet; `None` where [`Region::new`] closes them itself, where
/// they are further apart than a sliver's two ends, and where neither can move:
///
/// - two lines meet half way (where that rounds to, which [`stays`] asks);
/// - beside a curve a line alone moves, to the curve's end;
/// - of an arc and the curve after it the arc's end moves, about its own centre;
/// - any other curve before a curve stays: its end would move by more than `near`, and its end
///   tangent says nothing of how far the rest of it goes.
fn joined(last: &Kept, first: &Kept, near: f64, reach: f64) -> Option<Joined> {
    let (from, to) = (last.now.end(), first.now.start());
    if joint_closes(from, to, near) || from.distance(to) > core::f64::consts::SQRT_2 * reach {
        return None;
    }
    let (end, start) = match (last.now, first.now) {
        (Segment::Line { .. }, Segment::Line { .. }) => {
            let mid = End {
                at: from + (to - from) * 0.5,
                given: false,
            };
            (Some(mid), Some(mid))
        }
        (_, Segment::Line { .. }) => {
            let given = from == last.was.end();
            (None, Some(End { at: from, given }))
        }
        (Segment::Line { .. } | Segment::Arc { .. }, _) => {
            let given = to == first.was.start();
            (Some(End { at: to, given }), None)
        }
        _ => return None,
    };
    Some(Joined { end, start })
}

/// Whether every point of `k`, its ends put at `start` and `end` where there is one, is proved
/// within `reach` of `k` as given or of a point of the loop as given.
fn stays(k: &Kept, start: Option<End>, end: Option<End>, reach: f64) -> bool {
    let own = |at| End { at, given: false };
    let ends = [
        start.unwrap_or_else(|| own(k.now.start())),
        end.unwrap_or_else(|| own(k.now.end())),
    ];
    match (k.was, k.now) {
        (Segment::Line { start, end }, Segment::Line { .. }) => {
            line_stays([start, end], ends, reach)
        }
        (Segment::Arc { .. }, Segment::Arc { .. }) => {
            let [s, e] = ends;
            s.at == k.was.start() && e.given && arc_stays(&k.was, e.at, reach)
        }
        _ => false,
    }
}

/// [`stays`] of the line `was`, put between `ends`: proved in enclosures, so a doubt is a no.
///
/// Each new end is read by how far it is from its own old end, along `was` and across it: read from
/// the other end of a long line, a move of the size of the zone is lost in the rounding. In that
/// frame the new line is no further across than its two ends are. Where it runs on past an end of
/// `was`, its points are within `reach` of that end if the new end is; else the new end has to be a
/// point of the loop, and the point as far from the one as from the other is the furthest from both.
fn line_stays(was: [Point2; 2], ends: [End; 2], reach: f64) -> bool {
    let along = IP::exact(was[1]).sub(IP::exact(was[0]));
    let len2 = along.norm2();
    if len2.pos() != Verdict::Yes {
        return false;
    }
    let len = len2.sqrt();
    let limit = Iv::exact(reach);
    let within = |v: IP| greater(v.norm2(), limit.sq()) == Verdict::No;
    // each move, as given and along and across the line
    let [a, b] = [(was[0], ends[0]), (was[1], ends[1])].map(|(old, new)| {
        let by = IP::exact(new.at).sub(IP::exact(old));
        let framed = IP {
            x: by.dot(along).div(len),
            y: along.cross(by).div(len),
        };
        (by, framed)
    });
    if greater(a.1.y.sq(), limit.sq()) != Verdict::No
        || greater(b.1.y.sq(), limit.sq()) != Verdict::No
    {
        return false;
    }
    // it runs the way it did, and over some of the old line
    let (start, end) = (a.1.x, len + b.1.x);
    if greater(end, start) != Verdict::Yes
        || greater(len, start) != Verdict::Yes
        || end.pos() != Verdict::Yes
    {
        return false;
    }
    // `new` is the move of one end, `across` how far across the other end is, and `run` how far it is
    // from here along the line, back over it
    let past = |given: bool, by: IP, new: IP, across: Iv, run: Iv| {
        if within(by) {
            return true;
        }
        if !given {
            return false;
        }
        // where the line passes the old end
        let q = IP {
            x: Iv::exact(0.0),
            y: new.y + (across - new.y) * new.x.div(new.x + run),
        };
        let w2 = by.norm2();
        let half = Iv::exact(0.5) * w2;
        let at = q.dot(new);
        greater(half, at) == Verdict::No
            || within(q.add(new.sub(q).scale((half - at).div(w2 - at))))
    };
    // outward from the line at each end
    let back = IP {
        x: -a.1.x,
        y: a.1.y,
    };
    let no_further = |x: Iv| greater(x, Iv::exact(0.0)) == Verdict::No;
    (no_further(back.x) || past(ends[0].given, a.0, back, b.1.y, end))
        && (no_further(b.1.x) || past(ends[1].given, b.0, b.1, a.1.y, len - start))
}

/// [`stays`] of the arc `was`, its end put at `to`, a point of the loop: it turns about its centre
/// the way it did, and neither loses its sweep nor gains a whole turn. Proved in enclosures, and
/// asked of the sweeps the crate will read back for it ([`turn_as_read`]).
///
/// Over the angles it had, a point moves by no more than the radii differ. Past them the arc is in
/// the box `[0, l] x [0, h]` of angle and radius that has its old end and `to` at opposite corners
/// (`l` the angle at the greatest radius, so no distance is longer than it is in the box), and no
/// point of a box is further than `(l^2 + h^2) / (2 max(l, h))` from the nearer of the two. The
/// differences are read from the moves themselves, not from two radii or two angles.
fn arc_stays(was: &Segment, to: Point2, reach: f64) -> bool {
    let Segment::Arc {
        centre,
        start,
        end: from,
        sense,
    } = *was
    else {
        return false;
    };
    let (u, v) = (from - centre, to - centre);
    let turn = sense.sign() * scx_num::fmath::atan2(u.cross(v), u.dot(v));
    let [Some(old), Some(new)] =
        [from, to].map(|end| turn_as_read(centre, [start, end], sense, reach))
    else {
        return false;
    };
    // the same angle but for whole turns
    if (new - (old + turn)).abs() > 1.0 {
        return false;
    }
    let [s, u, v] = [start, from, to].map(|q| IP::exact(q).sub(IP::exact(centre)));
    let [r0, r1, r2] = [s, u, v].map(|q| q.norm2().sqrt());
    // `|b| - |a|`, by `(b - a) . (a + b) / (|a| + |b|)`
    let apart = |(p, a, ra): (Point2, IP, Iv), (q, b, rb): (Point2, IP, Iv)| {
        let d = IP::exact(q).sub(IP::exact(p)).dot(a.add(b)).div(ra + rb).0;
        d.hi.max(-d.lo)
    };
    let off = apart((start, s, r0), (from, u, r1));
    let h = apart((from, u, r1), (to, v, r2));
    let by = IP::exact(to).sub(IP::exact(from));
    let (across, facing) = (Iv::exact(sense.sign()) * u.cross(by), u.dot(v));
    let l = if greater(across, Iv::exact(0.0)) == Verdict::No {
        0.0
    } else if facing.pos() == Verdict::Yes {
        // an angle under a quarter turn, no more than its tangent
        let tan = across.div(facing).hi();
        let angle = scx_num::fmath::atan(tan) * (1.0 + 8.0 * f64::EPSILON);
        (Iv::exact(tan.min(angle)) * r0.hull(r1).hull(r2)).hi()
    } else {
        return false;
    };
    let (l, h) = (Iv::exact(l), Iv::exact(h));
    let most = Iv::exact(l.hi().max(h.hi()));
    let past = if l.hi() > 0.0 {
        (l.sq() + h.sq()).div(Iv::exact(2.0) * most).hi()
    } else {
        0.0
    };
    // (an arc given with its ends on two circles is that much nearer neither)
    let all = Iv::exact(past.max(h.hi())) + Iv::exact(off);
    greater(all, Iv::exact(reach)) == Verdict::No
}

/// The angle in `(0, 2 pi)` an arc turns through from the first of `ends` to the second, the way
/// `sense` says; `None` where that is not proved, and where a sweep the crate reads for the arc would
/// end more than `reach` from the arc's own end.
///
/// The points of an arc are read from the difference of its two ends' polar angles
/// ([`Segment::point_at`], [`Segment::points`]), its area and length from the angle between its radii
/// ([`arc_sweep`]). On a circle so wide that the polar angles of both ends round to one number, the
/// first is a whole turn where the second is the short arc. So both are held to the side the end is
/// proved to be on, read from the chord.
fn turn_as_read(
    centre: Point2,
    [start, end]: [Point2; 2],
    sense: Sense,
    reach: f64,
) -> Option<f64> {
    use core::f64::consts::TAU;
    let [u, v] = [start, end].map(|q| IP::exact(q).sub(IP::exact(centre)));
    let chord = IP::exact(end).sub(IP::exact(start));
    let (across, facing) = (Iv::exact(sense.sign()) * u.cross(chord), u.dot(v));
    let [(a, da), (f, df)] = [across, facing].map(|x| (0.5 * (x.0.lo + x.0.hi), x.0.hi - x.0.lo));
    let angle = scx_num::fmath::atan2(a, f);
    let turn = if across.pos() == Verdict::Yes {
        angle
    } else if across.neg_sign() == Verdict::Yes {
        angle + TAU
    } else if facing.neg_sign() == Verdict::Yes {
        // half a turn, from either side of it
        angle.rem_euclid(TAU)
    } else {
        return None;
    };
    // twice the first order of what the two widths can turn it by, and the rounding of the turn
    let slack = 2.0 * (da * f.abs() + df * a.abs()) / (a * a + f * f) + 8.0 * f64::EPSILON * turn;
    let radius = u.norm2().hull(v.norm2()).sqrt().hi();
    let angle_at = |w: Point2| scx_num::fmath::atan2(w.y - centre.y, w.x - centre.x);
    [
        arc_sweep(centre, start, end, sense),
        sweep(angle_at(start), angle_at(end), sense),
    ]
    .into_iter()
    .all(|read| ((sense.sign() * read - turn).abs() + slack) * radius <= reach)
    .then_some(turn)
}

/// What of two lines running back along each other is left.
enum Sliver {
    /// The first is within `near` of the second: it goes, and the second starts here.
    A(Segment),
    /// The second is within `near` of the first: it goes, and the first ends here.
    B(Segment),
    /// Each is within `near` of the other.
    Both,
}

/// The sliver of the lines `a` then `b` (a joint where a short run was removed): their
/// directions are opposite and the one's ends are within `near` of the other's line.
fn sliver(a: &Segment, b: &Segment, near: f64) -> Option<Sliver> {
    let (Segment::Line { start: a0, end: a1 }, Segment::Line { start: b0, end: b1 }) = (*a, *b)
    else {
        return None;
    };
    let (da, db) = (a1 - a0, b1 - b0);
    let (la, lb) = (da.length(), db.length());
    if !(la > 0.0 && lb > 0.0) {
        return None;
    }
    let (ua, ub) = (da * (1.0 / la), db * (1.0 / lb));
    // opposite, and a hair off parallel over the shorter: `near` at its far end
    if !(ua.dot(ub) < 0.0 && (ua.x * ub.y - ua.y * ub.x).abs() * la.min(lb) <= near * (1.0 + 1e-9))
    {
        return None;
    }
    // the first's start is within `near` of the second's line, and the second's end of the first's
    let off = |p: Point2, q: Point2, u: Vec2| {
        let d = p - q;
        (d.x * u.y - d.y * u.x).abs()
    };
    // (`near` to a rounding: a strip exactly the resolution wide is one)
    let reach = near * (1.0 + 1e-9);
    if off(a0, b0, ub) > reach || off(b1, a0, ua) > reach {
        return None;
    }
    let onto = |p: Point2, q: Point2, u: Vec2| {
        let d = p - q;
        q + u * (d.x * u.x + d.y * u.y)
    };
    if la + near < lb {
        // `b` runs on past where `a` began: it starts there
        Some(Sliver::A(Segment::line(onto(a0, b0, ub), b1)))
    } else if lb + near < la {
        Some(Sliver::B(Segment::line(a0, onto(b1, a0, ua))))
    } else {
        Some(Sliver::Both)
    }
}

impl Region {
    /// [`Region::new`] over loops whose short segments ([`is_short`]) are merged
    /// away first ([`without_short`] at `res.zone()`; module docs): the reader of a sheet.
    ///
    /// # Errors
    ///
    /// Those of [`Region::new`]; a loop all of whose segments are short is
    /// [`PlanarError::Empty`].
    pub fn new_collapsing(
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
        res: Resolution,
    ) -> Result<Self, PlanarError> {
        let near = res.zone().mm();
        Self::new(
            without_short(outer, near),
            holes.into_iter().map(|h| without_short(h, near)).collect(),
            res,
        )
    }
}

#[cfg(test)]
#[allow(clippy::expect_used)]
mod tests {
    use super::*;
    use scx_num::units::Length;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// The two either side of a sliver, made to meet; `None` where they stay as they are.
    fn met(last: &Segment, first: &Segment, near: f64) -> Option<(Segment, Segment)> {
        let kept = |s: &Segment, sliver| Kept {
            now: *s,
            was: *s,
            run: false,
            sliver,
        };
        let mut pair = [kept(last, true), kept(first, false)];
        meet(&mut pair, near);
        let [a, b] = pair.map(|k| k.now);
        ((a, b) != (*last, *first)).then_some((a, b))
    }

    #[test]
    fn sliver_both_with_diagonal_offset_stays_closed() {
        let res = Resolution::DEFAULT;
        let d = 0.9 * res.zone().mm();
        // Horizontal sliver sticking right from (0,0) to (10,0), short vertical tip `d`,
        // returning slightly longer to (-d, d); main square lies above y = d.
        let outer = vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, d)),
            Segment::line(p(10.0, d), p(-d, d)),
            Segment::line(p(-d, d), p(-d, 10.0)),
            Segment::line(p(-d, 10.0), p(-10.0, 10.0)),
            Segment::line(p(-10.0, 10.0), p(-10.0, 0.0)),
            Segment::line(p(-10.0, 0.0), p(0.0, 0.0)),
        ];
        let region = Region::new_collapsing(outer, Vec::new(), res).expect("region closes");
        assert!(
            (region.area() - 100.0).abs() < 1e-3,
            "area {}",
            region.area()
        );
    }

    #[test]
    fn sliver_b_followed_by_arc_snaps_arc_start() {
        let res = Resolution::DEFAULT;
        let near = res.zone().mm();
        let y0 = near;
        let y1 = near * (1.0 + 5e-10);
        // `a`: (0,0)->(10,0), short: (10,0)->(10,y0) (length near <= near),
        // `b`: (10,y0)->(4,y1) (lb ≈ 6 < la = 10 -> Sliver::B; off(b1, a0, ua) = y1 > near),
        // followed by a semicircle arc from (4,y1) up to (4, 4+y1), then closing back to (0,0).
        let outer = vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, y0)),
            Segment::line(p(10.0, y0), p(4.0, y1)),
            Segment::arc(
                p(4.0, 2.0 + y1),
                p(4.0, y1),
                p(4.0, 4.0 + y1),
                Sense::Forward,
            ),
            Segment::line(p(4.0, 4.0 + y1), p(0.0, 4.0 + y1)),
            Segment::line(p(0.0, 4.0 + y1), p(0.0, 0.0)),
        ];
        let region = Region::new_collapsing(outer, Vec::new(), res).expect("region closes");
        assert!(region.area() > 5.0);
    }

    /// A turn about the origin and then a move, by which a loop is placed.
    type Place = (f64, Vec2);

    fn placed(q: Point2, (angle, by): Place) -> Point2 {
        let (s, c) = scx_num::fmath::sin_cos(angle);
        p(q.x * c - q.y * s, q.x * s + q.y * c) + by
    }

    /// The sliver of the first test, `d` along by `d` across, between the neighbours `last` (ending
    /// at the origin) and `first` (starting where the sliver ends), the loop closed by `rest`, from
    /// every start, both ways round, as drawn, turned and 1000 mm off.
    fn between(
        last: Segment,
        d: f64,
        first: Segment,
        rest: &[Segment],
    ) -> Vec<(Vec<Segment>, Place)> {
        let mut loop_ = vec![
            last,
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, d)),
            Segment::line(p(10.0, d), first.start()),
            first,
        ];
        loop_.extend_from_slice(rest);
        let back: Vec<Segment> = loop_.iter().rev().map(Segment::reversed).collect();
        let mut all = Vec::new();
        for l in [loop_, back] {
            for k in 0..l.len() {
                for angle in [0.0, 0.7, 2.9] {
                    for by in [Vec2::new(0.0, 0.0), Vec2::new(1000.0, -1000.0)] {
                        let to = |q| placed(q, (angle, by));
                        let mut turned: Vec<Segment> = l
                            .iter()
                            .map(|s| match *s {
                                Segment::Arc {
                                    centre,
                                    start,
                                    end,
                                    sense,
                                } => Segment::arc(to(centre), to(start), to(end), sense),
                                Segment::Cubic { start, c1, c2, end } => {
                                    Segment::cubic(to(start), to(c1), to(c2), to(end))
                                }
                                Segment::Line { start, end } => Segment::line(to(start), to(end)),
                                _ => unreachable!("no loop here has another kind"),
                            })
                            .collect();
                        turned.rotate_left(k);
                        all.push((turned, (angle, by)));
                    }
                }
            }
        }
        all
    }

    /// Each arc's centre, and how far its two ends are from it.
    fn arcs(segments: &[Segment]) -> Vec<(Point2, [f64; 2])> {
        segments
            .iter()
            .filter_map(|s| match *s {
                Segment::Arc {
                    centre, start, end, ..
                } => Some((centre, [start, end].map(|q| centre.distance(q)))),
                _ => None,
            })
            .collect()
    }

    /// Between two lines the joint is half way: neither end moves by the zone.
    #[test]
    fn two_lines_meet_half_way() {
        let res = Resolution::DEFAULT;
        let d = 0.9 * res.zone().mm();
        let last = Segment::line(p(-10.0, 0.0), p(0.0, 0.0));
        let first = Segment::line(p(-d, d), p(-d, 10.0));
        let rest = [
            Segment::line(p(-d, 10.0), p(-10.0, 10.0)),
            Segment::line(p(-10.0, 10.0), p(-10.0, 0.0)),
        ];
        for (l, place) in between(last, d, first, &rest) {
            let region = Region::new_collapsing(l, Vec::new(), res).expect("closes");
            let segments = region.outer().segments();
            assert_eq!(segments.len(), 4);
            let mid = placed(p(-0.5 * d, 0.5 * d), place);
            let off = segments
                .iter()
                .map(|s| s.start().distance(mid))
                .fold(f64::INFINITY, f64::min);
            assert!(off < 1e-11, "{off:e}");
            // the trapezoid's corners are the square's, but the joint at (-d/2, d/2)
            let want = 100.0 - 10.0 * d + 0.25 * d * d;
            assert!((region.area() - want).abs() < 1e-7, "{}", region.area());
        }
    }

    /// Beside one arc or between two, every arc keeps its centre and its radius, whichever side of
    /// the sliver it is on; one beside a line keeps both its ends too.
    #[test]
    fn an_arc_beside_a_sliver_stays_on_its_circle() {
        let res = Resolution::DEFAULT;
        let d = 0.8 * res.zone().mm();
        // a quarter arc into the origin from below left, its tangent there along +x
        let into = Segment::arc(p(0.0, 5.0), p(-5.0, 5.0), p(0.0, 0.0), Sense::Forward);
        // a half arc from the sliver's end up and round to the left, over the first one's start
        let out = Segment::arc(p(-d, 5.0 + d), p(-d, d), p(-d, 10.0 + d), Sense::Forward);
        // a quarter arc up from the sliver's end; at each arc's ends the loop has a corner, for an
        // arc that ends beside its circle is not proved clear of a neighbour that runs on smoothly
        let up = Segment::arc(
            p(-3.0 - d, d),
            p(-d, d),
            p(-3.0 - d, 3.0 + d),
            Sense::Forward,
        );
        let two = between(
            into,
            d,
            up,
            &[
                Segment::line(p(-3.0 - d, 3.0 + d), p(-3.0 - d, 12.0)),
                Segment::line(p(-3.0 - d, 12.0), p(-8.0, 12.0)),
                Segment::line(p(-8.0, 12.0), p(-8.0, 5.0)),
                Segment::line(p(-8.0, 5.0), p(-5.0, 5.0)),
            ],
        );
        let one = between(
            Segment::line(p(-10.0, 0.0), p(0.0, 0.0)),
            d,
            out,
            &[
                Segment::line(p(-d, 10.0 + d), p(-10.0, 10.0 + d)),
                Segment::line(p(-10.0, 10.0 + d), p(-10.0, 0.0)),
            ],
        );
        for (loops, count) in [(one, 1), (two, 2)] {
            for (l, _) in loops {
                let had = arcs(&l);
                let region = Region::new_collapsing(l, Vec::new(), res).expect("closes");
                let got = arcs(region.outer().segments());
                assert_eq!((had.len(), got.len()), (count, count));
                let mut moved = 0;
                for (c, [r, _]) in &had {
                    let (_, ends) = got.iter().find(|(k, _)| k == c).expect("its centre");
                    let off = ends.map(|q| (q - r).abs());
                    assert!(off.iter().all(|&o| o <= 1.01 * d), "{off:?}");
                    assert!(off.iter().any(|&o| o <= 1e-11), "{off:?}");
                    moved += usize::from(off.iter().any(|&o| o > 1e-11));
                }
                // of two arcs one ends beside its circle, as where a region closes a joint
                assert_eq!(moved, count - 1);
            }
        }
    }

    /// What `met` will not do: a joint further apart than a sliver's own ends stays open, and so
    /// does one whose line would leave where it was by more than `near` across.
    #[test]
    fn a_joint_no_sliver_explains_is_left_open() {
        let near = 1e-5;
        let line = |a: Point2, b: Point2| Segment::line(a, b);
        let arc = |s: Point2| Segment::arc(p(s.x, s.y + 2.0), s, p(s.x, s.y + 4.0), Sense::Forward);
        let last = line(p(-10.0, 0.0), p(0.0, 0.0));
        let at = |x: f64, y: f64| p(x * near, y * near);
        // within `near`: every reader closes it
        assert!(met(&last, &arc(at(0.5, 0.5)), near).is_none());
        // along the line and across it, each within `near`: the line meets the arc
        let (moved, first) = met(&last, &arc(at(0.9, 0.9)), near).expect("met");
        assert_eq!(moved, line(p(-10.0, 0.0), at(0.9, 0.9)));
        assert_eq!(first, arc(at(0.9, 0.9)));
        // the same gap all across the line
        assert!(met(&last, &arc(at(0.0, 1.2)), near).is_none());
        // two lines take it, half each
        assert!(met(&last, &line(at(0.0, 1.2), p(0.0, 9.0)), near).is_some());
        // too far for a sliver no wider than `near`
        assert!(met(&last, &line(at(1.1, 1.1), p(0.0, 9.0)), near).is_none());
    }

    /// The reviewer's loop on PR #921: a cubic into the origin, a sliver `d` by `d`, and an arc from
    /// its end. The cubic's end tangent is along the sliver, so its end moves by `d` across it, but
    /// with the end the curve goes 1.22 zones off just before it: it stays open, as it does where
    /// the last inner control is the end and there is no tangent. The same loop backwards moves the
    /// arc, which has a bound, and a line in the arc's place meets the cubic's end.
    #[test]
    fn a_cubic_before_a_curve_is_left_open() {
        let res = Resolution::DEFAULT;
        let near = res.zone().mm();
        let d = 0.95 * near;
        let rest = |end: Point2| {
            [
                Segment::line(end, p(0.0, 17.0)),
                Segment::line(p(0.0, 17.0), p(-10.0, 10.0)),
            ]
        };
        let arc = Segment::arc(
            p(10.0 + d, d),
            p(d, d),
            p(10.0 + d, 10.0 + d),
            Sense::Reversed,
        );
        let line = Segment::line(p(d, d), p(5.0, 12.0));
        // the second is straight: a region holds it as a line
        for (c1, c2, straight) in [
            (p(-5.0, 5.0), p(-near, 0.0), false),
            (p(-5.0, 5.0), p(0.0, 0.0), true),
            (p(-5.0, 6.0), p(0.0, 0.0), false),
        ] {
            let cubic = Segment::cubic(p(-10.0, 10.0), c1, c2, p(0.0, 0.0));
            let loops = between(cubic, d, arc, &rest(arc.end()));
            let half = loops.len() / 2;
            for (i, (l, _)) in loops.into_iter().enumerate() {
                let had = arcs(&l);
                let got = Region::new_collapsing(l, Vec::new(), res);
                if i < half {
                    assert!(matches!(got, Err(PlanarError::Open { .. })), "{got:?}");
                    continue;
                }
                let region = got.expect("the arc moves");
                let now = arcs(region.outer().segments());
                let ([(c, [r, _])], [(k, ends)]) = (had.as_slice(), now.as_slice()) else {
                    panic!("one arc, {had:?}, {now:?}");
                };
                assert_eq!(c, k);
                assert!(ends.iter().all(|q| (q - r).abs() <= 1.001 * d), "{ends:?}");
            }
            for (l, _) in between(cubic, d, line, &rest(line.end())) {
                let had = cubics(&l);
                let region = Region::new_collapsing(l, Vec::new(), res).expect("the line moves");
                // a region turns its outer loop counter-clockwise
                let got = cubics(region.outer().segments());
                let back: Vec<Segment> = got.iter().map(Segment::reversed).collect();
                let kept = if straight {
                    got.is_empty()
                } else {
                    got == had || back == had
                };
                assert!(kept, "{got:?}, {had:?}");
            }
        }
    }

    fn cubics(segments: &[Segment]) -> Vec<Segment> {
        let cubic = |s: &&Segment| matches!(s, Segment::Cubic { .. });
        segments.iter().filter(cubic).copied().collect()
    }

    /// The reviewer's second loop: a gap [`Region::new`] closes is that reader's, to the bit, and
    /// one just over the zone is met half way.
    #[test]
    fn a_gap_within_the_zone_is_the_readers() {
        let res = Resolution::DEFAULT;
        let near = res.zone().mm();
        let a = 0.6 * near;
        for (d, own) in [
            (0.799_999_999_5 * near, true),
            (0.800_000_000_5 * near, false),
        ] {
            let corners = [
                p(-a, d),
                p(-a, 10.0),
                p(-10.0, 10.0),
                p(-10.0, 0.0),
                p(0.0, 0.0),
                p(10.0, 0.0),
                p(10.0, d),
            ];
            let line = |i: usize| Segment::line(corners[i], corners[(i + 1) % 7]);
            let loop_: Vec<Segment> = (0..7).map(line).collect();
            let bare: Vec<Segment> = (0..4).map(line).collect();
            let back =
                |l: &[Segment]| -> Vec<Segment> { l.iter().rev().map(Segment::reversed).collect() };
            // the joint is where the segment after it starts
            for (l, bare, at) in [
                (back(&loop_), back(&bare), corners[4]),
                (loop_, bare, corners[0]),
            ] {
                let plain = Region::new(bare, Vec::new(), res);
                assert_eq!(plain.is_ok(), own);
                let region = Region::new_collapsing(l, Vec::new(), res).expect("closes");
                let starts: Vec<Point2> = region
                    .outer()
                    .segments()
                    .iter()
                    .map(Segment::start)
                    .collect();
                assert_eq!(starts.contains(&at), own);
                assert_eq!(starts.contains(&p(-0.5 * a, 0.5 * d)), !own);
                if let Ok(plain) = plain {
                    assert!(
                        plain
                            .outer()
                            .segments()
                            .iter()
                            .all(|s| starts.contains(&s.start()))
                    );
                }
            }
        }
        // ulp by ulp at the border, what one leaves the other takes
        let last = Segment::line(p(-10.0, 0.0), p(0.0, 0.0));
        for ulp in 0..9_u64 {
            let gap = f64::from_bits(near.to_bits() - 4 + ulp);
            let first = Segment::line(p(0.0, gap), p(-5.0, 9.0));
            let bare = vec![last, first, Segment::line(p(-5.0, 9.0), p(-10.0, 0.0))];
            let open = Region::new(bare, Vec::new(), res).is_err();
            assert_eq!(met(&last, &first, near).is_some(), open, "{ulp}");
        }
    }

    /// Of the curves only an arc has its end moved, and only where it keeps the way it turns: the
    /// other kinds are held, before a line or after one.
    #[test]
    fn only_a_line_or_an_arc_moves() {
        let near = 1e-5;
        let at = |x: f64, y: f64| p(x * near, y * near);
        let o = p(0.0, 0.0);
        let next = Segment::arc(p(0.0, 5.0), at(0.9, 0.9), p(5.0, 5.0), Sense::Forward);
        let up = Segment::line(at(0.9, 0.9), p(0.0, 9.0));
        let start = p(-4.0, 1.0);
        let curves = [
            Segment::cubic(start, p(-3.0, 0.0), p(-1.0, 0.0), o),
            Segment::conic(start, p(-2.0, 0.0), o, 0.7).expect("conic"),
        ];
        for c in curves {
            assert!(met(&c, &next, near).is_none(), "{c:?}");
            let (held, line) = met(&c, &up, near).expect("the line moves");
            assert_eq!((held, line), (c, Segment::line(o, p(0.0, 9.0))));
            let (line, held) = met(&up.reversed(), &c.reversed(), near).expect("the line moves");
            assert_eq!((line.end(), held), (o, c.reversed()));
        }
        // an arc a little longer than the gap: its end would pass its start and turn all but once
        let tiny = |sense| Segment::arc(p(-0.55 * near, -9.0), at(-1.1, 0.0), o, sense);
        let behind = Segment::line(at(-1.2, 0.5), p(-5.0, 9.0));
        let back = Segment::cubic(behind.start(), p(-1.0, 3.0), p(-2.0, 5.0), p(-5.0, 9.0));
        assert!(met(&tiny(Sense::Reversed), &back, near).is_none());
        // one that turns all but once, its end past its start
        let r = 9.0;
        let whole = Segment::arc(p(0.0, r), at(0.5, 0.0), at(-0.7, 0.0), Sense::Forward);
        let on = Segment::cubic(at(0.6, 0.2), p(1.0, -3.0), p(2.0, -5.0), p(5.0, -9.0));
        assert!(met(&whole, &on, near).is_none());
    }

    /// Two slivers with one line between them, the reviewer's loop: its left end meets an arc 0.995
    /// zones above it, its right end another 1.12 above. Each is within the zone of the line the
    /// other move leaves, but its middle would be 1.0575 off the line as given. It stays open from
    /// every start and both ways round; with the right arc at 0.995 too it is read from each.
    #[test]
    fn a_line_moved_at_both_ends_is_held_to_where_it_was() {
        let res = Resolution::DEFAULT;
        let t = res.zone().mm();
        let q = |x: f64, y: f64| p(x * t, y * t);
        for (h, read) in [(1.12, false), (0.995, true)] {
            let corners = [
                q(0.8, 0.995),
                q(-10.0, 0.995),
                q(-10.0, 0.0),
                q(0.0, 0.0),
                q(6.0, 0.0),
                q(15.8, -1.9),
                q(15.8 + 0.18, -1.9 + 0.93),
                q(5.2, h),
            ];
            let mut loop_ = vec![Segment::arc(
                q(-4.2, 0.995),
                q(-4.2, 5.995),
                corners[0],
                Sense::Reversed,
            )];
            loop_.extend(corners.windows(2).map(|c| Segment::line(c[0], c[1])));
            let top = q(10.2, h + 5.0);
            loop_.push(Segment::arc(q(10.2, h), corners[7], top, Sense::Reversed));
            loop_.push(Segment::line(top, q(-4.2, 5.995)));
            assert_eq!(loop_.len(), 10);
            let back: Vec<Segment> = loop_.iter().rev().map(Segment::reversed).collect();
            for l in [loop_, back] {
                for k in 0..l.len() {
                    let mut l = l.clone();
                    l.rotate_left(k);
                    let got = Region::new_collapsing(l, Vec::new(), res);
                    if !read {
                        assert!(matches!(got, Err(PlanarError::Open { .. })), "{k}: {got:?}");
                        continue;
                    }
                    let region = got.expect("closes");
                    let ends = [corners[0], corners[7]];
                    let between =
                        |s: &&Segment| ends.contains(&s.start()) && ends.contains(&s.end());
                    assert_eq!(region.outer().segments().iter().filter(between).count(), 1);
                }
            }
        }
    }

    /// Far off, the point half way between two ends can round onto one of them, and the other line
    /// would take the whole gap: it is the stored point that is asked.
    #[test]
    fn a_middle_that_rounds_onto_an_end_leaves_the_joint_open() {
        let near = 1e-5;
        let o = f64::from(2_u32.pow(31)) * 16.0 + 100.0;
        let ulp = f64::from(2_u32.pow(17)).recip();
        let last = Segment::line(p(o - 10.0, o), p(o, o));
        let first = Segment::line(p(o - ulp, o + ulp), p(o - ulp, o + 10.0));
        assert!(last.end().distance(first.start()) > near);
        assert!(met(&last, &first, near).is_none());
    }

    /// A line from far off along the diagonal to a sliver at the origin, which an arc follows: the
    /// move is a zone at the near end, and the far one is so far that a product with it rounds by
    /// more. The first two loops go 1.00168 and 1.00000035 zones off inside the line; the third
    /// 0.98 zones.
    #[test]
    fn a_long_line_s_end_is_read_from_where_it_was() {
        let res = Resolution::DEFAULT;
        let t = res.zone().mm();
        for (o, x, y, read) in [
            (9e8, 0.888, 0.530, false),
            (1e5, 0.92, 0.494_214_2, false),
            (9e8, 0.888, 0.50, true),
        ] {
            let (x, y) = (x * t, y * t);
            let corners = [p(-o, -o), p(0.0, 0.0), p(10.0, 0.0), p(10.0, y), p(-x, y)];
            let mut loop_: Vec<Segment> = corners
                .windows(2)
                .map(|c| Segment::line(c[0], c[1]))
                .collect();
            let top = p(-10.0 - x, 10.0 + y);
            loop_.push(Segment::arc(
                p(-10.0 - x, y),
                corners[4],
                top,
                Sense::Forward,
            ));
            loop_.push(Segment::line(top, p(-o, 10.0 + y)));
            loop_.push(Segment::line(p(-o, 10.0 + y), corners[0]));
            let back: Vec<Segment> = loop_.iter().rev().map(Segment::reversed).collect();
            for l in [loop_, back] {
                for k in 0..l.len() {
                    let mut l = l.clone();
                    l.rotate_left(k);
                    let got = Region::new_collapsing(l, Vec::new(), res);
                    if read {
                        assert_eq!(got.expect("closes").outer().segments().len(), 4);
                    } else {
                        assert!(matches!(got, Err(PlanarError::Open { .. })), "{k}: {got:?}");
                    }
                }
            }
        }
    }

    /// The same of an arc of a radius of 1.3e9: its end goes off its circle by 1.0027 zones, or by
    /// 0.98, and along it by a quarter of one.
    #[test]
    fn a_wide_arc_s_end_is_read_from_where_it_was() {
        let t = 1e-5;
        let o = 9e8;
        let reach = t * (1.0 + 1e-9);
        for (x, y, stays) in [(0.888, 0.530, false), (0.888, 0.498, true)] {
            for sign in [1.0, -1.0] {
                // about (-o, -o), from the far side of a quarter turn to the origin
                let (start, sense) = if sign > 0.0 {
                    (p(0.0, -2.0 * o), Sense::Forward)
                } else {
                    (p(-2.0 * o, 0.0), Sense::Reversed)
                };
                let was = Segment::arc(p(-o, -o), start, p(0.0, 0.0), sense);
                for (x, y) in [(x, y), (y, x), (-x, -y), (-y, -x)] {
                    let to = p(x * t, y * t);
                    assert_eq!(arc_stays(&was, to, reach), stays, "{x} {y} {sign}");
                }
            }
        }
    }

    /// The resolution of the next test, fine enough that the polar angles of an arc's two ends
    /// can round to one number within the coordinates a region takes.
    fn fine() -> Resolution {
        Resolution::new(Length::from_mm(1e-5 / 64.0)).expect("a resolution")
    }

    /// A region of about 110 mm² whose first side is a short arc about `(o, -o)`, from `(s, s)`
    /// (in zones, as `e`) to a sliver by the origin, before another arc: closed, its end moves from
    /// `(e, e)` to the origin. `turned` is the same mirrored in the x axis, which turns the arc the
    /// other way and only changes the sign of each polar angle. Each both ways round.
    fn short_arc_of_a_wide_circle(o: f64, [s, e]: [f64; 2], turned: bool) -> [Vec<Segment>; 2] {
        let t = fine().zone().mm();
        let (s, e) = (p(s * t, s * t), p(e * t, e * t));
        let at = |q: Point2| if turned { p(q.x, -q.y) } else { q };
        let sense = if turned {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        let arc = |c, a, b| Segment::arc(at(c), at(a), at(b), sense);
        let line = |a, b| Segment::line(at(a), at(b));
        let zero = p(0.0, 0.0);
        let (q, r) = (p(5.0, -15.0), p(15.0, -5.0));
        let loop_ = vec![
            arc(p(o, -o), s, e),
            line(e, p(10.0, e.y)),
            line(p(10.0, e.y), p(10.0, 0.0)),
            line(p(10.0, 0.0), zero),
            arc(p(32.5, 2.5), zero, q),
            line(q, r),
            line(r, s),
        ];
        let back = loop_.iter().rev().map(Segment::reversed).collect();
        [loop_, back]
    }

    /// The reviewer's arc: with its end put at the origin it is 1.02 zones long, and its two ends
    /// have one polar angle, which reads as a whole turn. The joint stays open, whichever way the
    /// arc turns and from every start. Where the angles can be told apart, on the same circle or on a
    /// smaller one, the loop is read and the arc is the short one. The other way round it is the arc
    /// after the sliver that comes before the joint and moves, and the wide one stays as given.
    #[test]
    fn an_arc_that_would_read_as_a_whole_turn_is_left_open() {
        let res = fine();
        let t = res.zone().mm();
        for (o, s, read) in [
            (468_750_000.0, 0.72, false),
            (468_750_000.0, 0.90, false),
            (468_750_000.0, 3.0, true),
            (1e8, 0.72, true),
            (1e6, 0.72, true),
        ] {
            for turned in [false, true] {
                let [there, back] = short_arc_of_a_wide_circle(o, [s, -0.71], turned);
                let ways = [(&there, read, s), (&back, true, s + 0.71)];
                for ((l, read, long), k) in ways
                    .into_iter()
                    .flat_map(|w| (0..w.0.len()).map(move |k| (w, k)))
                {
                    let mut l = l.clone();
                    l.rotate_left(k);
                    let got = Region::new_collapsing(l, Vec::new(), res);
                    if !read {
                        assert!(matches!(got, Err(PlanarError::Open { .. })), "{k}: {got:?}");
                        continue;
                    }
                    let region = got.expect("closes");
                    let wide =
                        region.outer().segments().iter().find(
                            |x| matches!(x, Segment::Arc { centre, .. } if centre.x.abs() == o),
                        );
                    let wide = wide.expect("the short arc");
                    let chord = wide.start().distance(wide.end());
                    assert!((chord - long * core::f64::consts::SQRT_2 * t).abs() < 1e-3 * t);
                    for middle in [wide.point_at(0.5), wide.points().point(0.5)] {
                        assert!(middle.distance(wide.start()) < chord, "{o} {k}: {middle:?}");
                        assert!(middle.distance(wide.end()) < chord, "{o} {k}: {middle:?}");
                    }
                }
            }
        }
    }

    /// The turn itself: an end past the start by as little as a coordinate can say is all but a
    /// whole turn, the start itself is no answer, and half a turn is one from either side.
    #[test]
    fn a_turn_is_read_from_the_side_the_end_is_on() {
        use core::f64::consts::{PI, TAU};
        let (reach, o) = (1e-5, 5e8);
        for sense in [Sense::Forward, Sense::Reversed] {
            // forward the arc leaves the origin down and to the left
            let at = |q: f64| p(q * sense.sign(), q * sense.sign());
            let turn = |end| turn_as_read(p(o, -o), [p(0.0, 0.0), end], sense, reach);
            for d in [1e-3, 1e-5] {
                let read = turn(at(-d)).expect("a short arc");
                assert!((read * o - d).abs() < 1e-3 * d, "{read}");
                let read = turn(at(d)).expect("all but a turn");
                assert!((TAU - read) * o < 2.0 * d && read < TAU, "{read}");
            }
            // both angles round to one: a whole turn as read, and the end is just before it ...
            assert!(turn(at(1e-9)).is_some());
            // ... or just past the start
            assert!(turn(at(-1e-9)).is_none());
            assert!(turn(p(0.0, 0.0)).is_none());
            for y in [-1e-9, 0.0, 1e-9] {
                let half = turn_as_read(p(0.0, 0.0), [p(9.0, 0.0), p(-9.0, y)], sense, reach);
                assert!((half.expect("half a turn") - PI).abs() < 1e-8);
            }
        }
    }
}
