// Written for solidcorex. Apache-2.0.
//! Whether a closed loop is proved to cross itself ([`loop_crossing`]), for a caller that takes
//! loops a [`Region`](crate::Region) would refuse for other reasons (a loft's sections: pieces
//! that touch, short pieces, cubics that turn a half turn).
//!
//! # What is asked
//!
//! The pairs [`Region::new`](crate::Region::new)'s contacts do not prove apart. The region gives
//! what lies within a joint's reach (`4 sqrt(r res) + 4 res`) to the joint, so neighbours that
//! leave their corner on the wrong sides of each other and cross again just beyond it pass there.
//! Here neighbours are asked too wherever they turn enough to meet again inside that reach
//! ([`may_meet_again`]): a bound, not a sample. A cubic or a Bézier whose tangent turns a half
//! turn or more is halved first, so its own loop is found between its halves.
//!
//! # What is a crossing
//!
//! [`crossings`] says where to look. What it finds is a crossing of the curves it was given: arcs
//! as rational quadratics, each segment's end moved onto the next one's start. An arc is the one
//! its own two ends give ([`Segment::conic_pieces`]) with its last control point moved: read
//! again from the end it is closed on, one whose ends lie nearly on one ray from its centre would
//! go nearly all the way round where it was drawn a hair long, or the other way about. Where two sides
//! leave a joint almost along each other the strip between them is far thinner than it is long
//! (3e-9 mm by 3e-4 for sides of radius 14 that cross 9e-6 radians past their tangent), and an
//! arc of radius `r` and length `l` whose far end is off by `d` crosses one it should touch about
//! `r d / l` from there. So a
//! crossing is named only where every loop the numbers may stand for has one (`Track::unsure`):
//! as drawn or as closed, at either of the two radii an arc's ends give it.
//!
//! The proof is a winding number. For pieces `a` over `[s0, s1]` and `b` over `[t0, t1]` the
//! difference `a(s) - b(t)` turns about 0 as `(s, t)` runs round the rectangle; where it stays
//! further from 0 than the two curves are unsure, any two curves within that of them turn alike,
//! and a winding number other than 0 is a common point inside the rectangle. The rectangle keeps
//! clear of the joint: there it would hold the point the two share by right.

use std::collections::BTreeSet;

use scx_num::budget::{Budget, Stop};
use scx_num::certified::Verdict;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};

use crate::cert::{IP, Iv, greater};
use crate::contact::{Contact, Shape, joint_reach};
use crate::cross::{CrossError, Curve2, Meet, crossings};
use crate::error::{LoopId, PlanarError};
use crate::general::{Param, sweep};
use crate::own_crossing::crosses_itself;
use crate::profiles::{HALVINGS, halves};
use crate::region::{Pending, Walls, check_numbers, contacts_until};
use crate::segment::Segment;

/// What [`loop_crossing`] finds of a closed loop.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LoopCrossing {
    /// No crossing was found. Not a proof that the loop is simple: segments may touch, a cubic
    /// that turns a half turn in every one of its parts may cross itself inside one.
    NoneFound,
    /// Nothing was found, and the search of two segments did not finish: the arithmetic could not
    /// settle what they do, or which way round an arc runs, its ends on one ray from its centre
    /// to rounding. Or no search was made, for a segment a region does not take (a coordinate out
    /// of its range, a circle among others): that one.
    Undecided {
        /// The two segments, the lesser first; the same twice for one against itself, or for one
        /// a region does not take.
        segments: [usize; 2],
    },
    /// Two segments may cross, which the numbers they are drawn with do not settle: a cusp or a
    /// touch drawn to a few digits, or a crossing too shallow for them.
    Unresolved {
        /// The two segments, the lesser first; the same twice for one against itself.
        segments: [usize; 2],
        /// Where.
        at: Point2,
    },
    /// Two segments cross, whichever loop the numbers stand for.
    Crosses {
        /// The two segments, the lesser first; the same twice for one that crosses itself.
        segments: [usize; 2],
        /// Where, to what the segments are unsure.
        at: Point2,
    },
}

/// Whether two segments of the closed loop `segments` cross more than the resolution `res` from
/// a joint they share: the first two proved to, else the first two that may, else the first two
/// whose search did not finish. Each segment ends where the next one starts, as a
/// [`Region`](crate::Region) and a loft's skin close the loop.
///
/// # Errors
///
/// [`CrossError::Exhausted`] and [`CrossError::Stopped`], by `budget` or `stop`: one unit is
/// charged and the stop read for each segment, for each pair of them as it is found or asked, and
/// as [`crossings`] does, so no list outgrows what was charged for it but by the segments' number.
pub fn loop_crossing(
    segments: &[Segment],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<LoopCrossing, CrossError> {
    search(segments, res, false, budget, stop)
}

/// [`loop_crossing`], passing over a crossing beside a joint where the strip between the two
/// segments is no wider than the resolution: to the resolution that is the joint, as a
/// [`Region`](crate::Region) reads it. The width alone decides, however near the joint the two
/// cross. Each side of the strip is measured against the other at
/// sixteenths of its way, so one a hair wider may be passed over too; one that is named has a point
/// of one side further than the resolution from all of the other.
///
/// # Errors
///
/// [`loop_crossing`]'s.
pub fn loop_crossing_wider(
    segments: &[Segment],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<LoopCrossing, CrossError> {
    search(segments, res, true, budget, stop)
}

/// How many points of each side of a strip [`thin`] asks: at the sixteenths between its ends.
const ASKED: u32 = 15;

/// Whether the segments `p` and `q` of the loop `segments`, which cross at `at`, stay within the
/// `zone` of each other from there to a joint they share: each point asked of either between the
/// two lies that near the other's stretch between the two. Both are asked, for a short straight
/// side lies all of it near the ends of one that bows far from it. For one segment against itself,
/// whether its own loop reaches no further. `false` for two that share no joint.
///
/// # Errors
///
/// By `budget` or `stop`: a unit is charged for each point before one side of a strip is asked.
fn thin(
    segments: &[Segment],
    [p, q]: [usize; 2],
    at: Point2,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CrossError> {
    let (Some(a), Some(b)) = (segments.get(p), segments.get(q)) else {
        return Ok(false);
    };
    if p == q {
        return Ok(matches!(a, Segment::Cubic { .. }) && !crosses_itself(a, zone));
    }
    // the stretch of `s` between its joint, at its start or its end, and the crossing
    let stretch = |s: &Segment, start: bool| {
        let there = s.closest_param(at)?;
        if start {
            s.part(0.0, there)
        } else {
            s.part(there, 1.0)
        }
    };
    let n = segments.len();
    // where a joint is shared, whether it is the start of `a`; the other then ends there
    for (shared, start) in [((q + 1) % n == p, true), ((p + 1) % n == q, false)] {
        if !shared {
            continue;
        }
        let (Some(a), Some(b)) = (stretch(a, start), stretch(b, !start)) else {
            continue;
        };
        let mut near = true;
        for (one, other) in [(a, b), (b, a)] {
            budget.charge(u64::from(ASKED))?;
            stop.check()?;
            near = near
                && (1..=ASKED).all(|k| {
                    let on = one.point_at(f64::from(k) / f64::from(ASKED + 1));
                    let foot = other.closest_param(on);
                    foot.is_some_and(|t| on.distance(other.point_at(t)) <= zone)
                });
        }
        if near {
            return Ok(true);
        }
    }
    Ok(false)
}

/// [`loop_crossing`], or with `wider` [`loop_crossing_wider`].
fn search(
    segments: &[Segment],
    res: Resolution,
    wider: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<LoopCrossing, CrossError> {
    let mut drawn = Vec::with_capacity(segments.len());
    // The segment each part is of, and the parts of each.
    let mut of = Vec::with_capacity(segments.len());
    let mut parts_of = Vec::with_capacity(segments.len());
    for (k, s) in segments.iter().enumerate() {
        go_on(budget, stop)?;
        let first = drawn.len();
        halves(*s, HALVINGS, &mut drawn);
        of.resize(drawn.len(), k);
        parts_of.push(first..drawn.len());
    }
    let n = drawn.len();
    let mut cut = drawn.clone();
    let mut gaps = Vec::with_capacity(n);
    // The parts every other is asked against: an arc closed as a region closes it, whose contacts
    // would not be the drawn one's, and one whose way round its numbers do not tell.
    let mut round = BTreeSet::new();
    for (k, (s, next)) in cut.iter_mut().zip(drawn.iter().cycle().skip(1)).enumerate() {
        if matches!(s, Segment::Circle { .. }) {
            gaps.push(0.0);
            continue;
        }
        let next = next.start();
        gaps.push(s.end().distance(next));
        let closed = s.with_end(next);
        if !one_way_round(s) || turns_over(s, &closed) {
            round.insert(k);
        } else {
            *s = closed;
        }
    }
    let whole = Pending {
        id: LoopId::Outer,
        segments: cut,
        open: false,
    };
    if let Err(e) = check_numbers(&whole, true) {
        let at = match e {
            PlanarError::NotFinite { at }
            | PlanarError::OutOfRange { at }
            | PlanarError::CircleWithOthers { at } => of.get(at.segment),
            _ => None,
        };
        return Ok(
            at.map_or(LoopCrossing::NoneFound, |&k| LoopCrossing::Undecided {
                segments: [k, k],
            }),
        );
    }
    let zone = res.zone().mm();
    let found = contacts_until(
        core::slice::from_ref(&whole),
        zone,
        Walls::Closed,
        &[],
        || go_on(budget, stop),
    )?;
    let mut near: BTreeSet<(usize, usize)> = found
        .into_iter()
        .filter(|&(c, _, _)| c != Contact::Apart)
        .map(|(_, a, b)| (a.segment, b.segment))
        .collect();
    let nexts = whole.segments.iter().cycle().skip(1);
    for (i, (s, next)) in whole.segments.iter().zip(nexts).enumerate() {
        stop.check()?;
        let j = (i + 1) % n;
        if i != j && may_meet_again(s, next, zone) {
            near.insert((i.min(j), i.max(j)));
        }
    }
    // The curves of a whole segment, for a crossing may lie at a cut: made once, when first asked.
    let mut tracks: Vec<Option<Track>> = Vec::new();
    tracks.resize_with(segments.len(), || None);
    let mut doubt = LoopCrossing::NoneFound;
    // The pairs asked, least first, the later parts of one part at a time: all of them for an arc
    // of `round`, which listed together would be as many as the pairs of the loop.
    let asked = (0..n).flat_map(|i| {
        let later: BTreeSet<usize> = if round.contains(&i) {
            (i + 1..n).collect()
        } else {
            let near = near.range((i, i + 1)..(i, n)).map(|&(_, j)| j);
            near.chain(round.range(i + 1..).copied()).collect()
        };
        later.into_iter().map(move |j| (i, j))
    });
    for (i, j) in asked {
        go_on(budget, stop)?;
        let (Some(&p), Some(&q)) = (of.get(i), of.get(j)) else {
            continue;
        };
        for k in [p, q] {
            let (Some(slot), Some(parts)) = (tracks.get_mut(k), parts_of.get(k)) else {
                continue;
            };
            if slot.is_none() {
                let gap = |k: usize| gaps.get(k).copied().unwrap_or(0.0);
                // The joint before it too: a loft of a loop drawn the other way round starts there.
                let gaps = gap(parts.end - 1) + gap((parts.start + n - 1) % n);
                let end = drawn.get(parts.end % n).map(Segment::start);
                *slot = drawn
                    .get(parts.clone())
                    .zip(end)
                    .and_then(|(own, end)| Track::new(own, end, gaps));
            }
        }
        let side = |k: usize, part: usize| {
            let first = parts_of.get(k)?.start;
            tracks.get(k)?.as_ref()?.side(part - first)
        };
        let of_loop = segments;
        let segments = [p, q];
        let (Some(a), Some(b)) = (side(p, i), side(q, j)) else {
            // An arc with no conics to it, its numbers degenerate.
            if doubt == LoopCrossing::NoneFound {
                doubt = LoopCrossing::Undecided { segments };
            }
            continue;
        };
        let pair = Tracks {
            a,
            b,
            joints: [(i + 1) % n == j, (j + 1) % n == i],
            alone: p == q,
            clear: if wider {
                // any crossing the numbers part from the joint: the strip's width decides
                a.track.unsure + b.track.unsure
            } else {
                zone
            },
        };
        let passed = |at: Point2, budget: &mut Budget| {
            Ok(wider && thin(of_loop, segments, at, zone, budget, stop)?)
        };
        match pair.cross(res, passed, budget, stop)? {
            Pair::Apart => {}
            Pair::Undecided => {
                if doubt == LoopCrossing::NoneFound {
                    doubt = LoopCrossing::Undecided { segments };
                }
            }
            Pair::Unresolved(at) => {
                if !matches!(doubt, LoopCrossing::Unresolved { .. }) {
                    doubt = LoopCrossing::Unresolved { segments, at };
                }
            }
            Pair::Crosses(at) => return Ok(LoopCrossing::Crosses { segments, at }),
        }
    }
    Ok(doubt)
}

/// One unit of `budget`, and `stop` read.
fn go_on(budget: &mut Budget, stop: &Stop) -> Result<(), CrossError> {
    budget.charge(1)?;
    stop.check()?;
    Ok(())
}

/// An arc's or an ellipse arc's signed sweep and its shorter semi-axis; `None` for other kinds.
fn swept(s: &Segment) -> Option<(f64, f64)> {
    match *s {
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let angle = |p: Point2| fmath::atan2(p.y - centre.y, p.x - centre.x);
            let r = start.distance(centre).min(end.distance(centre));
            Some((sweep(angle(start), angle(end), sense), r))
        }
        Segment::Ellipse { major, ratio, .. } => {
            let (_, sweep) = s.ellipse_angles()?;
            Some((sweep, major.length() * ratio.min(1.0)))
        }
        _ => None,
    }
}

/// Whether the numbers of `s` tell which way round it runs: an arc whose two ends lie on one ray
/// from its centre to rounding is one of next to no length or a whole turn. One that ends at the
/// very point it starts from is a whole turn.
fn one_way_round(s: &Segment) -> bool {
    let Some((sweep, b)) = swept(s) else {
        return true;
    };
    let size = s.coordinates().iter().fold(b, |m, x| m.max(x.abs()));
    let short = sweep.abs().min(core::f64::consts::TAU - sweep.abs());
    s.start() == s.end() || short * b > ROUNDING * size
}

/// Whether the arc `s` closed as `closed`, its end moved within the loop's gap there, goes the
/// rest of the way round instead: its end has passed the ray to its start.
fn turns_over(s: &Segment, closed: &Segment) -> bool {
    match (swept(s), swept(closed)) {
        (Some((a, _)), Some((b, _))) => (a - b).abs() > core::f64::consts::PI,
        _ => false,
    }
}

/// Whether `s` and `next`, which share the joint between them, may meet again within its reach
/// (past it their contact tells). Where they do, the chord from the joint to there leaves it no
/// further from either side's tangent than that side turns ([`turned`]), so the corner is no
/// wider than the two turns together.
fn may_meet_again(s: &Segment, next: &Segment, zone: f64) -> bool {
    let (back, on) = (s.derivative_at(1.0) * -1.0, next.derivative_at(0.0));
    if !(back.length() > 0.0 && on.length() > 0.0) {
        return true;
    }
    let corner = fmath::atan2(back.cross(on).abs(), back.dot(on));
    let round = |s: &Segment| matches!(s, Segment::Arc { .. } | Segment::Ellipse { .. });
    let reach = if round(s) || round(next) {
        let r = [s, next].map(|s| crate::general::reach(&Shape::new(s), zone));
        joint_reach(r[0].max(r[1]), zone)
    } else {
        // No other kind's bound reads it.
        0.0
    };
    // The slack is past what the angles' rounding is.
    corner <= turned(s, reach) + turned(next, reach) + 1e-9
}

/// A bound on the angle between a segment's tangent at an end and a chord from there to a point
/// of it no further off than `reach`: for an arc of at most a half turn half the angle that chord
/// subtends, else all its control legs turn, whose cone holds every chord.
///
/// An ellipse's arc of at most a half turn, its radius of curvature at least `r = b^2 / a`, turns
/// by `f` over a chord of at least `2 r sin(f / 2)`: along the bisector of its end tangents the
/// chord is the sum of `cos` over the length, and the length `r` or more for each unit turned.
fn turned(s: &Segment, reach: f64) -> f64 {
    let points = match *s {
        Segment::Line { .. } => return 0.0,
        Segment::Arc { centre, start, .. } => {
            let r = start.distance(centre);
            let Some(pieces) = s.conic_pieces() else {
                return f64::INFINITY;
            };
            if pieces.controls.len() <= 5 {
                return fmath::asin((0.5 * reach / r).min(1.0));
            }
            pieces.controls
        }
        Segment::Cubic { start, c1, c2, end } => vec![start, c1, c2, end],
        Segment::Conic {
            start, apex, end, ..
        } => vec![start, apex, end],
        Segment::Bezier(b) => b.controls().to_vec(),
        Segment::Ellipse { major, ratio, .. } => {
            let (a, b) = (major.length(), major.length() * ratio);
            let r = (b * b / a).min(a * a / b);
            let Some(pieces) = s.conic_pieces() else {
                return f64::INFINITY;
            };
            if pieces.controls.len() <= 5 {
                return 2.0 * fmath::asin((0.5 * reach / r).min(1.0));
            }
            pieces.controls
        }
        Segment::Circle { .. } => return f64::INFINITY,
    };
    let legs: Vec<Vec2> = points
        .iter()
        .zip(points.iter().skip(1))
        .map(|(a, b)| *b - *a)
        .filter(|leg| leg.length() > 0.0)
        .collect();
    legs.iter()
        .zip(legs.iter().skip(1))
        .map(|(a, b)| fmath::atan2(a.cross(*b).abs(), a.dot(*b)))
        .sum()
}

/// A bound on the rounding of a point placed on an arc or an ellipse, in units of the largest
/// coordinate: its angle is within a few ulps of 2 pi, the point within that times its size.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// A segment as its pieces end to end, the `k`-th over `[k, k + 1]`.
struct Track {
    pieces: Vec<Param>,
    /// The pieces as [`crossings`] takes them.
    curves: Vec<Curve2>,
    /// Whether the pieces are one part (an arc's conics), not a part each (a cubic's halves).
    one: bool,
    /// How far from here any curve the segment may stand for runs, at the like parameter.
    unsure: f64,
    /// Whether its numbers tell which way round it runs ([`one_way_round`]).
    settled: bool,
}

/// A part of a segment.
#[derive(Clone, Copy)]
struct Side<'a> {
    track: &'a Track,
    /// The curves of the part, and the range they are.
    curves: &'a [Curve2],
    part: [f64; 2],
}

/// What a pair of segments does.
enum Pair {
    Apart,
    Undecided,
    Unresolved(Point2),
    Crosses(Point2),
}

impl Track {
    /// The segment of the `parts` end to end (more than one only of a cubic or a Bézier) as drawn,
    /// closed onto `end`, its ends off its neighbours' by `gaps` in all.
    fn new(parts: &[Segment], end: Point2, gaps: f64) -> Option<Self> {
        let s = parts.first()?;
        let (mut controls, weight) = match *s {
            // A whole circle is a loop alone, and has no pair.
            Segment::Line { .. }
            | Segment::Cubic { .. }
            | Segment::Bezier(_)
            | Segment::Circle { .. } => (Vec::new(), 1.0),
            Segment::Conic {
                start,
                apex,
                end,
                weight,
            } => (vec![start, apex, end], weight),
            Segment::Arc { .. } | Segment::Ellipse { .. } => s
                .conic_pieces()
                .map_or((Vec::new(), 1.0), |c| (c.controls, c.weight)),
        };
        // An end control point moved by `g` moves a Bézier's or a conic's points by `g` at most,
        // as here. An arc or an ellipse read again between its moved ends, the same way round,
        // moves its angles instead, by `g / b` on the shorter semi-axis `b`, and so its points by
        // `pi / 2 (a / b) g` at most (an arcsine is within `pi / 2` of its sine), and an arc's
        // mean radius by `g / 2`: with the `g` here under 4 `g`, and 3 `a / b g` for an ellipse.
        let (mut unsure, mut size) = match *s {
            Segment::Arc {
                centre, start, end, ..
            } => {
                let (r0, r1) = (start.distance(centre), end.distance(centre));
                // Either radius, against their mean here.
                let radii = (r1 - r0).abs();
                (4.0 * gaps + radii, centre.to_vec().length() + r0.max(r1))
            }
            Segment::Ellipse {
                centre,
                major,
                ratio,
                ..
            } => (
                3.0 * gaps / ratio.min(1.0 / ratio),
                centre.to_vec().length() + major.length() * ratio.max(1.0),
            ),
            _ => (gaps, 0.0),
        };
        // Its own start and the next one's, so that neighbours share their joint exactly.
        if let [first, .., last] = controls.as_mut_slice() {
            unsure += first.distance(s.start()).max(last.distance(s.end()));
            (*first, *last) = (s.start(), end);
        }
        let conics: Vec<Segment> = controls
            .iter()
            .step_by(2)
            .zip(controls.iter().skip(1).step_by(2))
            .zip(controls.iter().skip(2).step_by(2))
            .map(|((&start, &apex), &end)| Segment::Conic {
                start,
                apex,
                end,
                weight,
            })
            .collect();
        let one = !conics.is_empty();
        let mut pieces = if one { conics } else { parts.to_vec() };
        if let Some(last) = pieces.last_mut() {
            *last = last.with_end(end);
        }
        for p in &pieces {
            size = p.coordinates().iter().fold(size, |m, x| m.max(x.abs()));
        }
        unsure += ROUNDING * size;
        Some(Self {
            curves: pieces.iter().filter_map(curve).collect(),
            pieces: pieces.iter().map(Param::of).collect(),
            one,
            unsure,
            settled: one_way_round(s),
        })
    }

    /// Its `k`-th part.
    fn side(&self, k: usize) -> Option<Side<'_>> {
        let range = if self.one {
            0..self.curves.len()
        } else {
            k..k + 1
        };
        #[allow(clippy::cast_precision_loss, reason = "at most 2^4 pieces")]
        let part = [range.start as f64, range.end as f64];
        Some(Side {
            track: self,
            curves: self.curves.get(range)?,
            part,
        })
    }

    fn len(&self) -> f64 {
        #[allow(clippy::cast_precision_loss, reason = "at most 2^4 pieces")]
        let n = self.pieces.len() as f64;
        n
    }

    /// The piece holding `s` and the parameter there on it.
    fn piece(&self, s: f64) -> Option<(&Param, f64)> {
        let mut k = 0.0;
        for p in &self.pieces {
            if s <= k + 1.0 {
                return Some((p, s - k));
            }
            k += 1.0;
        }
        None
    }

    fn point(&self, s: f64) -> Option<IP> {
        let (p, t) = self.piece(s)?;
        Some(p.point(Iv::exact(t)))
    }

    /// The angle the direction from `q` to the curve turns by as it runs over `[s0, s1]`, every
    /// point of it proved further than `margin` from `q`; `None` where one is not.
    fn turn_about(
        &self,
        [s0, s1]: [f64; 2],
        q: IP,
        margin: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, CrossError> {
        let mut sum = 0.0;
        let mut k = 0.0;
        for p in &self.pieces {
            let (from, to) = ((s0 - k).max(0.0), (s1 - k).min(1.0));
            k += 1.0;
            if from >= to {
                continue;
            }
            let mut ranges = vec![[from, to]];
            while let Some([lo, hi]) = ranges.pop() {
                budget.charge(1)?;
                stop.check()?;
                let mid = lo + 0.5 * (hi - lo);
                match one_side(p, [lo, mid, hi], q, margin) {
                    Some(true) => {
                        let v = |t: f64| middle(p.point(Iv::exact(t)).sub(q));
                        let (u, w) = (v(lo), v(hi));
                        sum += fmath::atan2(u.cross(w), u.dot(w));
                    }
                    Some(false) if lo < mid && mid < hi => {
                        ranges.push([mid, hi]);
                        ranges.push([lo, mid]);
                    }
                    _ => return Ok(None),
                }
            }
        }
        Ok(Some(sum))
    }
}

impl Side<'_> {
    /// The range about the meet over `at`: on each side out to half the way back from the
    /// nearest of the `others`, or, by the share `ends` of it, from the part's end, or from the
    /// next part's where the meet lies near the cut and `alone` does not forbid it.
    fn range(
        &self,
        at: [f64; 2],
        others: impl Iterator<Item = [f64; 2]>,
        ends: [f64; 2],
        alone: bool,
    ) -> [f64; 2] {
        let c = 0.5 * (at[0] + at[1]);
        let [mut from, mut to] = self.part;
        if !alone && c - from < 0.125 {
            from = (from - 1.0).max(0.0);
        }
        if !alone && to - c < 0.125 {
            to = (to + 1.0).min(self.track.len());
        }
        let (mut lo, mut hi) = (from + (c - from) * ends[0], to - (to - c) * ends[1]);
        for m in others {
            if m[1] < at[0] {
                lo = lo.max(0.5 * (m[1] + c));
            } else if m[0] > at[1] {
                hi = hi.min(0.5 * (m[0] + c));
            }
        }
        [lo, hi]
    }
}

/// Whether the curve over `[lo, hi]` is proved to lie on one side of a line further than `margin`
/// from `q`; `None` where its point at `mid` is within `margin` of `q`, so no part of it helps.
///
/// Along a direction `d` the curve is `d.(P(m) - q) + d.P'(m) (s - m) + d.P''(x) (s - m)^2 / 2`.
/// Two directions are asked: the one to the curve's middle, and square to its tangent there,
/// which a curve passing `q` closely stays on one side of far longer.
fn one_side(p: &Param, [lo, mid, hi]: [f64; 3], q: IP, margin: f64) -> Option<bool> {
    let g = p.point(Iv::exact(mid)).sub(q);
    let margin = Iv::exact(margin);
    if greater(g.norm2(), margin.sq()) != Verdict::Yes {
        return None;
    }
    let slope = p.deriv(Iv::exact(mid));
    let [_, bend, ..] = p.derivs(Iv(Ivl::new(lo, hi)));
    let step = Iv(Ivl::new(lo, hi)) - Iv::exact(mid);
    let half = step.sq() * Iv::exact(0.5);
    let toward = middle(g);
    let across = middle(slope.perp());
    let across = if across.dot(toward) < 0.0 {
        across * -1.0
    } else {
        across
    };
    Some([toward, across].into_iter().any(|d| {
        let d = IP::exact(Point2::new(d.x, d.y));
        let along = d.dot(g) + d.dot(slope) * step + d.dot(bend) * half;
        greater(along, margin * d.norm2().sqrt()) == Verdict::Yes
    }))
}

fn middle(p: IP) -> Vec2 {
    Vec2::new(p.x.0.mid(), p.y.0.mid())
}

/// Two parts of a loop, and whether the first runs into the second and the second into the
/// first.
struct Tracks<'a> {
    a: Side<'a>,
    b: Side<'a>,
    joints: [bool; 2],
    /// Whether they are parts of one segment, whose ranges must not come to share a point.
    alone: bool,
    /// A meet this near a joint the two share is the joint.
    clear: f64,
}

impl Tracks<'_> {
    /// The first meet of the two proved a crossing, those `passed` left out.
    fn cross(
        &self,
        res: Resolution,
        passed: impl Fn(Point2, &mut Budget) -> Result<bool, CrossError>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Pair, CrossError> {
        let mut meets: Vec<Meet> = Vec::new();
        let mut settled = self.a.track.settled && self.b.track.settled;
        let told = settled;
        let mut i = self.a.part[0];
        for u in self.a.curves {
            let mut j = self.b.part[0];
            for v in self.b.curves {
                match crossings(u, v, res, budget, stop) {
                    Ok(found) => meets.extend(found.meets.into_iter().map(|m| Meet {
                        a: m.a.map(|s| s + i),
                        b: m.b.map(|t| t + j),
                        ..m
                    })),
                    Err(e @ (CrossError::Exhausted(_) | CrossError::Stopped(_))) => return Err(e),
                    Err(_) => settled = false,
                }
                j += 1.0;
            }
            i += 1.0;
        }
        let mut place = None;
        for m in &meets {
            // At a segment's own end it touches; as near their joint as `clear` two segments
            // share a point by right.
            let inside = |[lo, hi]: [f64; 2], t: &Track| lo > 0.0 && hi < t.len();
            let touches = m.exact && !m.crosses();
            let ends = self.ends();
            if touches
                || !inside(m.a, self.a.track)
                || !inside(m.b, self.b.track)
                || ends.iter().any(|joint| m.at.distance(*joint) <= self.clear)
                || passed(m.at, budget)?
            {
                continue;
            }
            if told && self.proved(m, &meets, &ends, budget, stop)? {
                return Ok(Pair::Crosses(m.at));
            }
            place = place.or(Some(m.at));
        }
        Ok(match place {
            Some(at) => Pair::Unresolved(at),
            None if settled => Pair::Apart,
            None => Pair::Undecided,
        })
    }

    /// The joints the two share.
    fn ends(&self) -> Vec<Point2> {
        let from = |t: &Side<'_>| Some(middle(t.track.point(t.part[0])?).to_point());
        let [ab, ba] = self.joints;
        let ab = ab.then(|| from(&self.b)).flatten();
        ab.into_iter()
            .chain(ba.then(|| from(&self.a)).flatten())
            .collect()
    }

    /// Whether the two are proved to have a point in common about the meet `m`, further than
    /// `clear` from their `joints`, wherever they run within what they are unsure.
    fn proved(
        &self,
        m: &Meet,
        meets: &[Meet],
        joints: &[Point2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CrossError> {
        let unsure = self.a.track.unsure + self.b.track.unsure;
        let [ab, ba] = self.joints;
        // The joint's share of the way from it to the meet that the rectangle leaves out: half,
        // where the strip between the sides is widest, or halfway to the circle of `clear`.
        let off = |joint: bool, at: Option<IP>| {
            let far = at.map_or(f64::INFINITY, |p| m.at.distance(middle(p).to_point()));
            if joint {
                0.5 + 0.5 * (self.clear / far).min(1.0)
            } else {
                0.5
            }
        };
        let ends = |t: &Side<'_>, [from, to]: [bool; 2]| {
            let [lo, hi] = t.part;
            [off(from, t.track.point(lo)), off(to, t.track.point(hi))]
        };
        let s = self.a.range(
            m.a,
            meets.iter().map(|m| m.a),
            ends(&self.a, [ba, ab]),
            self.alone,
        );
        let t = self.b.range(
            m.b,
            meets.iter().map(|m| m.b),
            ends(&self.b, [ab, ba]),
            self.alone,
        );
        for joint in joints {
            let clear = self.clear + unsure;
            let q = IP::exact(*joint);
            if self
                .a
                .track
                .turn_about(s, q, clear, budget, stop)?
                .is_none()
            {
                return Ok(false);
            }
        }
        // Round the rectangle: along `a` at `t0`, along `b` at `s1`, and back. The direction from
        // the point of `a` to `b` turns as the one from `b` to it does.
        let (a, b) = (self.a.track, self.b.track);
        let sides = [
            (a, s, b, t[0], 1.0),
            (b, t, a, s[1], 1.0),
            (a, s, b, t[1], -1.0),
            (b, t, a, s[0], -1.0),
        ];
        let mut sum = 0.0;
        for (along, over, other, at, way) in sides {
            let Some(q) = other.point(at) else {
                return Ok(false);
            };
            let Some(turn) = along.turn_about(over, q, unsure, budget, stop)? else {
                return Ok(false);
            };
            sum += way * turn;
        }
        // A whole number of turns, to rounding.
        Ok(sum.abs() > core::f64::consts::PI)
    }
}

/// The segment as [`crossings`] takes it, a line, a conic or a Bézier.
fn curve(s: &Segment) -> Option<Curve2> {
    Some(match *s {
        Segment::Line { start, end } => Curve2::Line { start, end },
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => Curve2::Conic {
            start,
            apex,
            end,
            weight,
        },
        Segment::Cubic { start, c1, c2, end } => Curve2::Bezier {
            points: vec![start, c1, c2, end],
            weights: vec![1.0; 4],
        },
        Segment::Bezier(b) => Curve2::Bezier {
            points: b.controls().to_vec(),
            weights: vec![1.0; b.controls().len()],
        },
        Segment::Arc { .. } | Segment::Ellipse { .. } | Segment::Circle { .. } => return None,
    })
}
