// Written for solidcorex. Apache-2.0.
//! Straight pieces of a sweep's path that the profile outruns between two turns.
//!
//! A point of the profile that stands `d` to one side of the path runs along the path's line moved
//! over by `d`. At a turn to that side the moved line is shorter than the path, at a turn away
//! from it longer, so a piece between turns runs out of length at some `d`. From there on its two
//! neighbours meet each other, and their corner stands on the plane halving *their* turn. The
//! planes at the piece's own two corners say nothing about it any more. Where the two turns are
//! opposite, one neighbour cut on them ends short of the other, and the union of the runs has a
//! notch. Where both turns go one way each reaches past the other: a profile that stands on the path
//! hides that in the union, one with a hole or off the path does not.
//!
//! [`outruns`] moves the lines of each stretch of the path in one plane outwards on either side,
//! drops each piece as it runs out and joins its neighbours, as often as it takes. What each end
//! of a run passes through on the way is its [`End`]: the plane at the corner first, and from each
//! piece lost on, the plane halving the turn between the two that are left.
//!
//! Only a stretch in one plane has such a moved line: out of it the two neighbours of a lost piece
//! pass each other. There a piece whose loss would leave one of them short is refused
//! ([`Refusal::MitresMeet`]), as is one whose loss no pair of lines closes where the runs on their
//! corners' planes leave a notch between them (`notched`). Where such a loss leaves none the
//! corners' planes stay, as they do where nothing is lost: a bar as wide as the ring it goes round
//! fills it so.
//!
//! The path's own first and last line are never lost: past the path's end they are met on their lines,
//! as on the corner's plane. Where nothing of one is left on the path, though, it cuts nobody back:
//! the ends beside it keep their corners' planes, and go on past them only over a notch.
//!
//! What is a notch is asked at each height of the section by itself (`heights`): a line sweeps a point
//! that stands `d` beside it only where the section is filled at `d` at that point's height.

use std::collections::BTreeMap;

use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;

use super::heights::{Cell, Heights, Limit, Pay};
use crate::error::{MakeError, Refusal};

/// One straight line of the path (pieces joined with no corner are one), or a piece that is none.
pub(super) struct Leg {
    /// Its pieces of the path, in order.
    pub(super) pieces: Vec<usize>,
    /// Where a line starts and ends; `None` for any other piece.
    pub(super) ends: Option<(Point3, Point3)>,
    /// The unit tangents it starts and ends along.
    pub(super) ways: Option<[Vec3; 2]>,
    /// The number of the corner it starts at, where it starts at one.
    pub(super) corner: Option<usize>,
}

/// How a run ends at a corner beside a lost piece: for each distance `d` to the side `n` how far
/// past the corner, along `along`, out of the run.
#[derive(Debug, Clone)]
pub(super) struct End {
    along: Vec3,
    n: Vec3,
    /// `(d, how far past the corner)`, `d` ascending, linear in between, from past the one edge of
    /// the profile to past the other.
    line: Vec<(f64, f64)>,
    /// The number of the plane each stretch of `line` stands on; `None` for the corner's own.
    planes: Vec<Option<usize>>,
    /// How far `line` goes on past the profile's edges, and the outline past the run's far end.
    pad: f64,
}

impl End {
    /// How far past the corner the run reaches at most.
    pub(super) fn lead(&self) -> f64 {
        self.line.iter().map(|p| p.1).fold(0.0, f64::max)
    }

    /// What is taken from the run, swept on by `lead` past the corner: everything past
    /// [`End::line`], as an outline about the corner in the axes `x` and `y`, counter-clockwise.
    pub(super) fn outline(&self, lead: f64, x: Vec3, y: Vec3) -> Vec<Point2> {
        let mut line = self.line.clone();
        let far = line.iter().map(|p| p.1).fold(lead, f64::max) + self.pad;
        if let (Some(&(lo, _)), Some(&(hi, _))) = (line.first(), line.last()) {
            line.extend([(hi, far), (lo, far)]);
        }
        let mut out: Vec<Point2> = line
            .iter()
            .map(|&(d, s)| {
                let v = self.along * s + self.n * d;
                Point2::new(v.dot(x), v.dot(y))
            })
            .collect();
        let round = out.iter().zip(out.iter().cycle().skip(1));
        if round
            .map(|(a, b)| a.to_vec().cross(b.to_vec()))
            .sum::<f64>()
            < 0.0
        {
            out.reverse();
        }
        out
    }

    /// Which of its planes hold all `points`, `at` its corner, by how far the farthest of them stands
    /// off each: `None` for the corner's own number.
    pub(super) fn planes<'a>(
        &'a self,
        at: Point3,
        points: &'a [Point3],
    ) -> impl Iterator<Item = (f64, Option<usize>)> + 'a {
        let parts = self.line.windows(2).zip(&self.planes);
        parts.filter_map(move |(w, &plane)| {
            let &[(d0, s0), (d1, s1)] = w else {
                return None;
            };
            let run = Vec2::new(d1 - d0, s1 - s0).normalized()?.as_vec();
            let off = points.iter().map(|p| {
                let v = *p - at;
                run.cross(Vec2::new(v.dot(self.n) - d0, v.dot(self.along) - s0))
                    .abs()
            });
            Some((off.fold(0.0, f64::max), plane))
        })
    }

    /// How many planes it ends on.
    pub(super) fn count(&self) -> usize {
        self.planes.len()
    }
}

/// What [`outruns`] finds.
#[derive(Default)]
pub(super) struct Outruns {
    /// The pieces of each stretch cut so: each has to be a run of its own.
    pub(super) pieces: Vec<usize>,
    /// By corner number, how the run that arrives there ends, and how the one that leaves starts.
    pub(super) ends: BTreeMap<usize, [End; 2]>,
}

impl Outruns {
    /// How the run that arrives (`exit`) or leaves at `corner` ends there, where it does so other than
    /// on the corner's plane.
    pub(super) fn end(&self, corner: usize, exit: bool) -> Option<&End> {
        let [arriving, leaving] = self.ends.get(&corner)?;
        Some(if exit { arriving } else { leaving })
    }
}

/// A line of a stretch, in the stretch's plane, the side it is moved to on its left.
#[derive(Clone, Copy)]
struct Flat {
    from: Vec2,
    to: Vec2,
    t: Vec2,
}

/// One end of a moving line: where it was at each change of its way, and its way since.
#[derive(Clone)]
struct Moving {
    track: Vec<(f64, Vec2)>,
    /// The number of the plane it stands on from each of them on; `None` for its corner's own.
    planes: Vec<Option<usize>>,
    way: Vec2,
    /// Its way on its corner's own plane.
    own: Vec2,
    /// From where on nothing meets it there any more.
    loose: Option<f64>,
    /// From where on the line left beside it runs back past it: nothing is between them there.
    shut: Option<f64>,
}

impl Moving {
    fn new(at: Vec2, way: Vec2) -> Self {
        Self {
            track: vec![(0.0, at)],
            planes: vec![None],
            way,
            own: way,
            loose: None,
            shut: None,
        }
    }

    fn at(&self, d: f64) -> Vec2 {
        self.track
            .last()
            .map_or(Vec2::new(0.0, 0.0), |&(since, at)| {
                at + self.way * (d - since)
            })
    }

    /// Where it is at `d`, at whichever change of its way that lies between.
    fn on(&self, d: f64) -> Vec2 {
        let next = self.track.partition_point(|t| t.0 <= d);
        let last = next.checked_sub(1).and_then(|k| self.track.get(k));
        match (last, self.track.get(next)) {
            (Some(&(d0, a)), Some(&(d1, b))) => a + (b - a) * ((d - d0) / (d1 - d0)),
            _ => self.at(d),
        }
    }

    /// On from `at`, reached at `d`, along `way`. A stretch shorter than `zone` is none.
    fn turn(&mut self, (d, at): (f64, Vec2), way: Vec2, plane: usize, zone: f64) {
        if self.track.len() > 1
            && self
                .track
                .last()
                .is_some_and(|l| (l.1 - at).length() < zone)
        {
            self.track.pop();
            self.planes.pop();
        }
        self.track.push((d, at));
        self.planes.push(Some(plane));
        self.way = way;
    }
}

/// How the ends of a group's lines go.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Goes {
    /// On their corners' own planes.
    Own,
    /// After the lines left to meet them.
    After,
    /// Whichever of the two is farther.
    Farther,
}

impl Moving {
    /// The points the end `e` of `line` (0 its start) passes out to the distance `to`, each as
    /// `(distance, how far past the corner)`, with the plane it comes to each on.
    fn along(
        &self,
        goes: Goes,
        line: &Flat,
        e: usize,
        to: f64,
        zone: f64,
    ) -> Vec<((f64, f64), Option<usize>)> {
        let corner = if e == 0 { line.from } else { line.to };
        let out_of = line.t * if e == 0 { -1.0 } else { 1.0 };
        let own = |d: f64| (self.own * d).dot(out_of);
        let on = |d: f64| (self.on(d) - corner).dot(out_of);
        if goes == Goes::Own {
            return vec![((to, own(to)), None)];
        }
        let mut out: Vec<((f64, f64), Option<usize>)> = Vec::new();
        let stops = self.track.iter().skip(1).map(|t| t.0).chain([to]);
        for ((&(from, _), stop), &number) in self.track.iter().zip(stops).zip(&self.planes) {
            let lead = [from, stop].map(|d| on(d) - own(d));
            let parts = match lead {
                _ if goes == Goes::After => [None, Some((stop, true))],
                // the two cross on the way, and not all but at either end of it
                [a, b]
                    if a * b < 0.0 && {
                        let cross = (stop - from) * a / (a - b);
                        cross.min(stop - from - cross) >= zone
                    } =>
                {
                    [
                        Some((from + (stop - from) * a / (a - b), a > 0.0)),
                        Some((stop, b > 0.0)),
                    ]
                }
                [a, b] => [None, Some((stop, a + b > 0.0))],
            };
            for (d, after) in parts.into_iter().flatten() {
                let (at, number) = if after {
                    (on(d), number)
                } else {
                    (own(d), None)
                };
                // on along one plane
                match out.last_mut() {
                    Some(last) if last.1 == number => last.0 = (d, at),
                    _ => out.push(((d, at), number)),
                }
            }
        }
        out
    }
}

/// How far the corner between lines along `a` and `b` moves as both move one to the left.
fn way(a: Vec2, b: Vec2) -> Vec2 {
    let (m, n) = (a.perp(), b.perp());
    (m + n) * (1.0 / (1.0 + m.dot(n)))
}

/// The turn from `a` to `b`, to the left positive.
fn turn(a: Vec2, b: Vec2) -> f64 {
    fmath::atan2(a.cross(b), a.dot(b))
}

/// A stretch moved to the left as far as the profile reaches.
struct Moved {
    /// Each line's start and end.
    ends: Vec<[Moving; 2]>,
    /// Which lines belong together: two with one number, by the pieces lost between them.
    group: Vec<usize>,
    /// By group, whether a line of it ends past its corner's plane, so the planes leave a notch.
    short: Vec<bool>,
    /// By group, a line lost where nothing says what meets after it.
    unclosed: Vec<Option<usize>>,
    /// By group, a line lost between two that turn by half a turn or more.
    turned: Vec<Option<usize>>,
    /// How far out each line is lost, the profile's reach for one that is not. For a line met on past
    /// the path's own end, how far out nothing of it is left on the path.
    lost: Vec<f64>,
    /// By group, whether it holds such a line with nothing left.
    spent: Vec<bool>,
}

impl Moved {
    /// Line `i`, along `t` and never lost, as far out as something of it is left on the path.
    #[allow(clippy::indexing_slicing)] // `i` is a line's
    fn spend(&mut self, i: usize, t: Vec2, reach: f64) {
        let [s, e] = &self.ends[i];
        let left = |d: f64| (e.on(d) - s.on(d)).dot(t);
        let mut at: Vec<f64> = s.track.iter().chain(&e.track).map(|p| p.0).collect();
        at.push(reach);
        at.sort_by(f64::total_cmp);
        let gone = at.windows(2).find_map(|w| {
            let &[a, b] = w else { return None };
            let (l, m) = (left(a), left(b));
            (m < 0.0).then(|| {
                if l > 0.0 {
                    a + (b - a) * l / (l - m)
                } else {
                    a
                }
            })
        });
        if let Some(d) = gone {
            self.lost[i] = d;
            self.spent[self.group[i]] = true;
        }
    }

    fn join(&mut self, a: usize, b: usize) {
        let (Some(&a), Some(&b)) = (self.group.get(a), self.group.get(b)) else {
            return;
        };
        if a == b {
            return;
        }
        for g in self.group.iter_mut().filter(|g| **g == b) {
            *g = a;
        }
        let short = self.short.get(b).copied().unwrap_or(false);
        let unclosed = self.unclosed.get(b).copied().flatten();
        if let Some(s) = self.short.get_mut(a) {
            *s |= short;
        }
        if let Some(u) = self.unclosed.get_mut(a) {
            *u = u.or(unclosed);
        }
        let turned = self.turned.get(b).copied().flatten();
        if let Some(t) = self.turned.get_mut(a) {
            *t = t.or(turned);
        }
    }

    /// `lines` moved to the left by up to `reach`; `round` where the last one's end is the first
    /// one's start, else `beside` says how the path goes on out of them at the two ends, `None` for the
    /// path's own end. `plane` numbers the next plane found. `pay` is asked before each reading of them
    /// all.
    #[allow(clippy::indexing_slicing)] // every index is below `lines.len()`
    fn of(
        lines: &[Flat],
        round: bool,
        beside: [Option<Vec2>; 2],
        reach: f64,
        zone: f64,
        plane: &mut usize,
        pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
    ) -> Result<Self, MakeError> {
        let n = lines.len();
        let after = |i: usize| (i + 1 < n).then_some(i + 1).or_else(|| round.then_some(0));
        let before = |i: usize| i.checked_sub(1).or_else(|| round.then(|| n - 1));
        let mut next: Vec<Option<usize>> = (0..n).map(after).collect();
        let mut prev: Vec<Option<usize>> = (0..n).map(before).collect();
        let ends = (0..n)
            .map(|i| {
                let l = lines[i];
                let square = l.t.perp();
                let [first, last] = beside;
                let into = prev[i].map(|p| lines[p].t);
                let out_of = next[i].map(|q| lines[q].t);
                let into = into.or_else(|| first.filter(|_| i == 0));
                let out_of = out_of.or_else(|| last.filter(|_| i + 1 == n));
                let start = into.map_or(square, |t| way(t, l.t));
                let end = out_of.map_or(square, |t| way(l.t, t));
                [Moving::new(l.from, start), Moving::new(l.to, end)]
            })
            .collect();
        let mut out = Self {
            ends,
            group: (0..n).collect(),
            short: vec![false; n],
            unclosed: vec![None; n],
            turned: vec![None; n],
            lost: vec![reach; n],
            spent: vec![false; n],
        };
        // the path's own first and last line are met on their lines past the path's end too, so
        // they are never lost: what is left of them past there is nothing, and hides nobody
        let [first, last] = beside;
        let stays =
            |i: usize| !round && ((i == 0 && first.is_none()) || (i + 1 == n && last.is_none()));
        let mut live: Vec<usize> = (0..n).filter(|&i| !stays(i)).collect();
        let mut now = 0.0_f64;
        loop {
            pay(n)?;
            // the next line to run out of length: that is linear in the distance
            let mut first: Option<(f64, usize)> = None;
            for &i in &live {
                let t = lines[i].t;
                let [s, e] = &out.ends[i];
                let rate = (s.way - e.way).dot(t);
                let whole = (e.at(0.0) - s.at(0.0)).dot(t);
                if rate > 0.0 && whole / rate < first.map_or(reach, |f| f.0) {
                    first = Some((whole / rate, i));
                }
            }
            let Some((d, i)) = first else {
                for i in (0..n).filter(|&i| stays(i)) {
                    out.spend(i, lines[i].t, reach);
                }
                return Ok(out);
            };
            now = now.max(d);
            live.retain(|&k| k != i);
            out.lost[i] = now;
            let (p, q) = (prev[i], next[i]);
            for k in [p, q].into_iter().flatten() {
                out.join(i, k);
            }
            let loose = [out.ends[i][0].loose, out.ends[i][1].loose];
            let meet = match (p, q) {
                (Some(p), Some(q)) if p != q && loose == [None, None] => {
                    let (a, b, c) = (lines[p].t, lines[i].t, lines[q].t);
                    let all = turn(a, b) + turn(b, c);
                    // a half turn and more is met by none: the two run back past each other
                    (all.abs() < core::f64::consts::PI - 1e-6).then_some((p, q, way(a, c)))
                }
                _ => None,
            };
            let Some((p, q, way)) = meet else {
                // (the stretch's own end is no line of it to meet either)
                let free = p.is_none() || q.is_none();
                if free || loose.iter().flatten().any(|l| now - l >= zone) {
                    let g = out.group[i];
                    out.unclosed[g] = out.unclosed[g].or(Some(i));
                }
                if !free {
                    let g = out.group[i];
                    out.turned[g] = out.turned[g].or(Some(i));
                }
                for (k, e) in [(p, 1), (q, 0)] {
                    let Some(k) = k else { continue };
                    let end = &mut out.ends[k][e];
                    end.loose.get_or_insert(now);
                    if !free {
                        end.shut.get_or_insert(now);
                    }
                }
                continue;
            };
            let at = out.ends[i][1].at(now);
            // how much farther each of the two goes than up to its plane with the lost one
            let left = reach - now;
            let on = (way - out.ends[p][1].way).dot(lines[p].t) * left;
            let back = (out.ends[q][0].way - way).dot(lines[q].t) * left;
            if on.abs() < zone && back.abs() < zone {
                // thinner than the resolution out to the profile's edge
                out.ends[p][1].loose.get_or_insert(now);
                out.ends[q][0].loose.get_or_insert(now);
                continue;
            }
            if on.max(back) >= zone {
                let g = out.group[i];
                out.short[g] = true;
            }
            out.ends[p][1].turn((now, at), way, *plane, zone);
            out.ends[q][0].turn((now, at), way, *plane, zone);
            *plane += 1;
            next[p] = Some(q);
            prev[q] = Some(p);
        }
    }
}

/// What it takes to compare a stretch's lines at the heights of the section.
struct Beside<'a> {
    lines: &'a [Flat],
    heights: &'a Heights,
    zone: f64,
}

impl Moved {
    /// Whether the lines `group` (one group's), each on its corners' own planes, leave open some of what
    /// they sweep where they follow each other, at a height the section has there. `None` where the
    /// section's outline does not tell.
    #[allow(clippy::indexing_slicing)] // every index is a line's
    fn notched(
        &self,
        group: &[usize],
        at: &Beside<'_>,
        pay: Pay<'_>,
    ) -> Result<Option<bool>, MakeError> {
        for &i in group {
            for e in 0..2 {
                let end = &self.ends[i][e];
                if end.track.len() < 2 {
                    continue;
                }
                let stop = end.shut.map_or(self.lost[i], |d| self.lost[i].min(d));
                // where the end goes on another way, or the section does
                let mut stops: Vec<f64> = end.track.iter().map(|t| t.0).collect();
                pay(stops.len() + at.heights.breaks.len())?;
                stops.extend(at.heights.breaks.iter().copied().chain([stop]));
                stops.retain(|d| (0.0..=stop).contains(d));
                stops.sort_by(f64::total_cmp);
                for w in stops.windows(2) {
                    let &[from, to] = w else { continue };
                    let gain = strip(end, &at.lines[i], e, [from, to], at.zone);
                    let (Some(gain), Some(band)) = (gain, at.heights.band(0.5 * (from + to)))
                    else {
                        continue;
                    };
                    let Some(cells) = at.heights.cells(band) else {
                        return Ok(None);
                    };
                    if self.open(group, i, &gain, cells, at, pay)? {
                        return Ok(Some(true));
                    }
                }
            }
        }
        Ok(Some(false))
    }

    /// Whether `strip`, beside line `i` where the section has `cells`, is swept by none of the
    /// other lines of `group` on its corners' own planes at some height the section has there.
    #[allow(clippy::indexing_slicing)] // every index is a line's
    fn open(
        &self,
        group: &[usize],
        i: usize,
        strip: &[Vec2],
        cells: &[Cell],
        at: &Beside<'_>,
        pay: Pay<'_>,
    ) -> Result<bool, MakeError> {
        for cell in cells {
            if !self.uncovered(group, i, strip, &at.heights.holds(cell, pay)?, at, pay)? {
                continue;
            }
            // one line may sweep some of its heights and another the rest
            let levels = at.heights.levels(cell);
            if levels.len() < 2 {
                return Ok(true);
            }
            for cell in &levels {
                if self.uncovered(group, i, strip, &at.heights.holds(cell, pay)?, at, pay)? {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Whether some of `strip`, beside line `i`, lies on none of the other lines of `group` within
    /// `holds` of it.
    #[allow(clippy::indexing_slicing)] // every index is a line's
    fn uncovered(
        &self,
        group: &[usize],
        i: usize,
        strip: &[Vec2],
        holds: &[[Limit; 2]],
        at: &Beside<'_>,
        pay: Pay<'_>,
    ) -> Result<bool, MakeError> {
        let beside = |l: &Flat| (l.t.perp(), l.t.perp().dot(l.from));
        let (n, c) = beside(&at.lines[i]);
        let mut rest = vec![strip.to_vec()];
        for &j in group.iter().filter(|&&j| j != i) {
            let l = &at.lines[j];
            let [s, e] = &self.ends[j];
            let (into, out_of) = (-s.own.perp(), e.own.perp());
            let (m, b) = beside(l);
            for &[lo, hi] in holds {
                // by the half planes, each a way in and how far along it that starts
                let sides = [
                    (into, into.dot(l.from)),
                    (out_of, out_of.dot(l.to)),
                    match lo {
                        Limit::At(d) => (m, b + d),
                        Limit::Same => (m - n, b - c),
                    },
                    match hi {
                        Limit::At(d) => (-m, -b - d),
                        Limit::Same => (n - m, c - b),
                    },
                ];
                pay(rest.iter().map(Vec::len).sum::<usize>() * sides.len())?;
                rest = rest.into_iter().flat_map(|p| less(p, &sides)).collect();
                rest.retain(|p| !thin(p, at.zone));
                if rest.is_empty() {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}

/// Between the distances `[from, to]`, over which it goes one way, the strip the end `e` of `line` (0 its
/// start) gains past its corner's own plane. `None` where that is thinner than `zone`.
fn strip(
    end: &Moving,
    line: &Flat,
    e: usize,
    [from, to]: [f64; 2],
    zone: f64,
) -> Option<Vec<Vec2>> {
    let corner = if e == 0 { line.from } else { line.to };
    let out_of = line.t * if e == 0 { -1.0 } else { 1.0 };
    let both = |d: f64| (corner + end.own * d, end.on(d));
    let gain = |(own, on): (Vec2, Vec2)| (on - own).dot(out_of);
    let (mut a, mut b) = (both(from), both(to));
    let (g, h) = (gain(a), gain(b));
    if g.max(h) < zone {
        return None;
    }
    // the two cross: the part on the one side only
    if g.min(h) < 0.0 {
        let k = g / (g - h);
        let cross = a.0 + (b.0 - a.0) * k;
        if g < 0.0 {
            a = (cross, cross);
        } else {
            b = (cross, cross);
        }
    }
    let whole = vec![a.0, b.0, b.1, a.1];
    (!thin(&whole, zone)).then_some(whole)
}

/// What of the convex polygon `whole` lies outside one of `sides`, each a way in and how far along it
/// that starts: convex polygons beside each other.
fn less(mut whole: Vec<Vec2>, sides: &[(Vec2, f64)]) -> Vec<Vec<Vec2>> {
    let mut out = Vec::new();
    for &(inward, from) in sides {
        let (mut inside, mut outside) = (Vec::new(), Vec::new());
        let next = whole.iter().cycle().skip(1);
        for (&p, &q) in whole.iter().zip(next) {
            let (a, b) = (p.dot(inward) - from, q.dot(inward) - from);
            if a >= 0.0 {
                inside.push(p);
            }
            if a <= 0.0 {
                outside.push(p);
            }
            if a * b < 0.0 {
                let cross = p + (q - p) * (a / (a - b));
                inside.push(cross);
                outside.push(cross);
            }
        }
        out.push(outside);
        whole = inside;
    }
    out
}

/// Whether the convex polygon `p` is thinner than `zone` across one of its edges, or no larger than half
/// of it at all (its edges have no way to measure across then).
fn thin(p: &[Vec2], zone: f64) -> bool {
    let next = p.iter().cycle().skip(1);
    let small = |&a: &Vec2| p.iter().all(|&c| (c - a).length() < 0.49 * zone);
    p.len() < 3
        || p.first().is_some_and(small)
        || p.iter().zip(next).any(|(&a, &b)| {
            (b - a).normalized().is_some_and(|t| {
                let off = p.iter().map(|&c| t.as_vec().cross(c - a).abs());
                off.fold(0.0, f64::max) < zone
            })
        })
}

/// How the runs of `legs`, the path's lines in order (`closed`: the last goes on into the first),
/// end beside the lines the profile outruns (module docs). `folded`: the path is a ring of lines in no
/// one plane, so only what would leave a notch is cut so, and whether the ring is built stays asked of
/// the whole of it. `place(k)` gives the ways the two
/// axes of `profile` point at the start of leg `k`, `reach(k, d)` how far it reaches from the path
/// there along `d`; `outrun(piece)` whether a
/// profile point's two mitres meet along that piece; `pay` is asked before the lines are read.
///
/// # Errors
///
/// [`Refusal::MitresMeet`] where a lost piece leaves a notch no pair of lines in one plane closes,
/// and those of `pay`.
#[allow(clippy::indexing_slicing)] // every index is a leg's
pub(super) fn outruns(
    legs: &[Leg],
    (closed, folded): (bool, bool),
    profile: &Region,
    place: &dyn Fn(usize) -> Option<(Vec3, Vec3)>,
    reach: &dyn Fn(usize, Vec3) -> f64,
    outrun: &mut dyn FnMut(usize) -> Result<bool, MakeError>,
    zone: f64,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<Outruns, MakeError> {
    let n = legs.len();
    let mut out = Outruns::default();
    pay(n)?;
    let refused = |k: usize| {
        let piece = legs[k].pieces.first().copied().unwrap_or(0);
        MakeError::Refused(Refusal::MitresMeet { piece })
    };
    let along: Vec<Option<Vec3>> = legs
        .iter()
        .map(|l| {
            let (a, b) = l.ends?;
            Some((b - a).normalized()?.as_vec())
        })
        .collect();
    let back = |k: usize| k.checked_sub(1).or_else(|| closed.then(|| n - 1));
    let on = |k: usize| (k + 1 < n).then_some(k + 1).or_else(|| closed.then_some(0));
    // the axis the path turns about where two lines meet at the start of leg `k`
    let axis = |k: usize| -> Option<Vec3> {
        legs[k].corner?;
        let (a, b) = (along[back(k)?]?, along[k]?);
        Some(a.cross(b).normalized()?.as_vec())
    };
    let axes: Vec<Option<Vec3>> = (0..n).map(axis).collect();
    // whether both corners of a line turn in one plane, to within the resolution as far as the
    // profile reaches
    let flat: Vec<Option<bool>> = (0..n)
        .map(|k| {
            let (a, b) = (axes[k]?, axes[on(k)?]?);
            let far = [a, -a, a.cross(along[k]?), along[k]?.cross(a)]
                .map(|d| reach(k, d).abs())
                .into_iter()
                .fold(0.0, f64::max);
            Some(a.dot(b).abs() > 0.5 && a.cross(b).length() * far <= zone)
        })
        .collect();
    for k in (0..n).filter(|&k| flat[k] == Some(false)) {
        let (Some(b), Some(a), Some(c)) = (
            along[k],
            back(k).and_then(|p| along[p]),
            on(k).and_then(|q| along[q]),
        ) else {
            continue;
        };
        // the neighbours' lines come nearest each other past where the one ends, or before where the
        // other starts: one of them short. Both at once is half a turn or more, where they run back
        // past each other and nothing is between them
        let (u, v, w) = (a.dot(b), b.dot(c), a.dot(c));
        if (u < v * w - 1e-9) == (v < u * w - 1e-9) {
            continue;
        }
        if outrun(legs[k].pieces.first().copied().unwrap_or(0))? {
            return Err(refused(k));
        }
    }
    // the stretches in one plane: from the line before a corner on through each flat line
    let ring = closed && n > 2 && flat.iter().all(|f| *f == Some(true));
    let starts: Vec<usize> = if ring {
        vec![0]
    } else {
        // (a line whose own corners lie in one plane is inside a stretch)
        (0..n)
            .filter(|&k| flat[k] != Some(true) && on(k).is_some_and(|q| axes[q].is_some()))
            .collect()
    };
    // (the corners have the numbers below)
    let mut plane = legs
        .iter()
        .filter_map(|l| l.corner)
        .max()
        .map_or(0, |c| c + 1);
    for s in starts {
        let mut stretch = vec![s];
        let mut k = s;
        while let Some(q) = on(k).filter(|&q| q != s && axes[q].is_some()) {
            stretch.push(q);
            k = q;
            if flat[q] != Some(true) {
                break;
            }
        }
        if stretch.len() < 3 {
            continue;
        }
        pay(stretch.len())?;
        let (Some(normal), Some((origin, _)), Some(x)) = (axes[stretch[1]], legs[s].ends, along[s])
        else {
            continue;
        };
        let y = normal.cross(x);
        // the profile's reach to the left and to the right, alike along the whole stretch
        let side = |k: usize| along[k].map(|t| normal.cross(t));
        let reaches: Vec<[f64; 2]> = stretch
            .iter()
            .filter_map(|&k| side(k).map(|m| [reach(k, m), reach(k, -m)]))
            .collect();
        let most = |i: usize| reaches.iter().map(|r| r[i]).fold(f64::MIN, f64::max);
        let least = |i: usize| reaches.iter().map(|r| r[i]).fold(f64::MAX, f64::min);
        let far = [most(0), most(1)];
        let alike = (0..2).all(|i| most(i) - least(i) <= zone);
        // how the path goes at the two ends of the stretch, out of it
        let outside = |k: usize, end: usize| {
            let other = if end == 0 { back(k) } else { on(k) }?;
            let [start, stop] = legs[other].ways?;
            Some(if end == 0 { stop } else { start })
        };
        let outsides = [outside(s, 0), outside(k, 1)];
        let mut moved = Vec::with_capacity(2);
        for (i, hand) in [1.0, -1.0].into_iter().enumerate() {
            let flat = |v: Vec3| Vec2::new(v.dot(x), v.dot(y) * hand);
            let lines: Vec<Flat> = stretch
                .iter()
                .filter_map(|&k| {
                    let (a, b) = legs[k].ends?;
                    Some(Flat {
                        from: flat(a - origin),
                        to: flat(b - origin),
                        t: flat(b - a).normalized()?.as_vec(),
                    })
                })
                .collect();
            if lines.len() != stretch.len() {
                break;
            }
            let beside = outsides.map(|w| Some(flat(w?).normalized()?.as_vec()));
            let m = Moved::of(&lines, ring, beside, far[i], zone, &mut plane, pay)?;
            moved.push((lines, m));
        }
        let [left, right] = &moved[..] else {
            continue;
        };
        let pad = 0.05 * (far[0].max(0.0) + far[1].max(0.0)) + 1e-3;
        // by side and line, how each of its ends goes: after the lines left to meet it where a line was
        // lost beside it and what is left meets again, else on its corner's plane, but not where that
        // leaves a notch
        let mut goes = [
            vec![Goes::Own; stretch.len()],
            vec![Goes::Own; stretch.len()],
        ];
        for (h, ((lines, m), goes)) in [left, right].into_iter().zip(&mut goes).enumerate() {
            let mut groups: Vec<Vec<usize>> = vec![Vec::new(); stretch.len()];
            for (i, &g) in m.group.iter().enumerate() {
                groups[g].push(i);
            }
            let hand = if h == 0 { 1.0 } else { -1.0 };
            let mut heights: Option<Heights> = None;
            for (g, group) in groups.iter().enumerate() {
                let met = |&i: &usize| m.ends[i].iter().any(|e| e.track.len() > 1);
                if !group.iter().any(met) {
                    continue;
                }
                // past half a turn the lines on either side run back past each other, and past a loss
                // that nothing closes, or beside a section that is not the same all along, nothing says
                // how they go
                let unclosed = m.unclosed[g].or(m.turned[g]);
                let unclosed = unclosed.or_else(|| (!alike).then_some(group[0]));
                if folded && !m.short[g] {
                    continue;
                }
                let go = if unclosed.is_none() && !m.spent[g] {
                    Goes::After
                } else if !m.short[g] {
                    Goes::Own
                } else {
                    let heights = match &mut heights {
                        Some(h) => h,
                        none => {
                            let at = place(stretch[0]).zip(side(stretch[0]));
                            let Some(((u, v), side)) = at else {
                                return Err(refused(stretch[group[0]]));
                            };
                            let side = side * hand;
                            let across = Vec2::new(u.dot(side), v.dot(side));
                            let up = Vec2::new(u.dot(normal), v.dot(normal));
                            none.insert(Heights::of(profile, across, up, zone, pay)?)
                        }
                    };
                    let beside = Beside {
                        lines,
                        heights,
                        zone,
                    };
                    // where nothing is left of the path's first or last line, what meets it past the
                    // path's end is cut by nothing there: such ends go on over a notch, and are not cut
                    // back
                    match (m.notched(group, &beside, pay)?, unclosed) {
                        (Some(false), _) => Goes::Own,
                        (Some(true), None) => Goes::Farther,
                        (_, lost) => return Err(refused(stretch[lost.unwrap_or(group[0])])),
                    }
                };
                for &i in group {
                    goes[i] = go;
                }
            }
        }
        let cut = |i: usize| goes.iter().any(|g| g[i] != Goes::Own);
        if !(0..stretch.len()).any(cut) {
            continue;
        }
        // one end of a line, `past` it: from the right through the corner to the left
        let end = |i: usize, e: usize| -> Option<End> {
            let k = stretch[i];
            let (t, m) = (along[k]?, side(k)?);
            let out_of = if e == 0 { -1.0 } else { 1.0 };
            // the points it passes going out to one side, and the plane it comes to each on
            let half = |h: usize, half: &(Vec<Flat>, Moved)| {
                let line = &half.0[i];
                // clear past the profile's edge, so no corner of the outline stands on it
                let ends = &half.1.ends[i][e];
                let last = ends.track.last().map_or(0.0, |p| p.0);
                ends.along(goes[h][i], line, e, far[h].max(last) + pad, zone)
            };
            let (left, right) = (half(0, left), half(1, right));
            // (through the corner itself it goes straight on: one stretch, on the corner's plane)
            let (other, this) = (right.iter().rev(), left.iter());
            let line = other
                .clone()
                .map(|((d, s), _)| (-d, *s))
                .chain(this.clone().map(|p| p.0))
                .collect();
            let planes = other
                .map(|p| p.1)
                .chain(this.skip(1).map(|p| p.1))
                .collect();
            Some(End {
                along: t * out_of,
                n: m,
                line,
                planes,
                pad,
            })
        };
        for (i, &k) in stretch.iter().enumerate() {
            if cut(i) {
                out.pieces.extend(&legs[k].pieces);
            }
        }
        // the corners between two lines, one of which ends other than on its corner's plane
        let last = if ring {
            stretch.len()
        } else {
            stretch.len() - 1
        };
        for i in 0..last {
            let j = (i + 1) % stretch.len();
            let bent = |i: usize, e: usize| {
                [left, right]
                    .iter()
                    .zip(&goes)
                    .any(|(h, g)| g[i] != Goes::Own && h.1.ends[i][e].track.len() > 1)
            };
            if !(bent(i, 1) || bent(j, 0)) {
                continue;
            }
            if let (Some(corner), Some(a), Some(b)) =
                (legs[stretch[j]].corner, end(i, 1), end(j, 0))
            {
                out.ends.insert(corner, [a, b]);
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The ends of a chord may lie on two of the planes a run ends on: three points of a face that are
    /// on no one line tell which it is.
    #[test]
    fn a_chord_on_two_planes_is_told_by_the_face() {
        let end = End {
            along: Vec3::X,
            n: Vec3::Y,
            line: vec![(-5.0, 0.0), (3.0, 0.0), (9.0, 6.0)],
            planes: vec![None, Some(7)],
            pad: 1.0,
        };
        let fits = |points: &[Vec3]| -> Vec<Option<usize>> {
            let points: Vec<Point3> = points.iter().map(|&p| Point3::ORIGIN + p).collect();
            let near = end.planes(Point3::ORIGIN, &points);
            near.filter(|f| f.0 < 1e-9).map(|f| f.1).collect()
        };
        // where the two cross
        let chord = [Vec3::new(0.0, 3.0, -2.0), Vec3::new(0.0, 3.0, 2.0)];
        assert_eq!(fits(&chord), [None, Some(7)]);
        assert_eq!(
            fits(&[chord[0], chord[1], Vec3::new(1.0, 4.0, 0.0)]),
            [Some(7)]
        );
        assert_eq!(
            fits(&[chord[0], chord[1], Vec3::new(0.0, 1.0, 0.0)]),
            [None]
        );
    }

    /// Points that are one to rounding have nothing across; a strip as wide as the resolution has.
    #[test]
    fn a_point_is_thin_and_a_resolved_strip_is_not() {
        let p = Vec2::new;
        let (x, y) = (5.251_547_155_8, 7.388_003_459_1);
        let point = [
            p(x, y),
            p(x + 1e-15, y),
            p(x + 1e-15, y + 3e-15),
            p(x, y + 1e-15),
        ];
        assert!(thin(&point, 1e-5));
        let strip = |w: f64| [p(0.0, 0.0), p(1.0, 0.0), p(1.0, w), p(0.0, w)];
        assert!(thin(&strip(0.9e-5), 1e-5));
        assert!(!thin(&strip(1.1e-5), 1e-5));
        assert!(!thin(&[p(0.0, 0.0), p(2e-5, 0.0), p(0.0, 2e-5)], 1e-5));
    }
}
