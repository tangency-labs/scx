// Written for solidcorex. Apache-2.0.
//! A corner of the raw offset that goes past a fold of the face it lies in.
//!
//! A roof folds, and an inside corner of two walls stands under one side of the fold. One of the walls moves,
//! and the corner goes past the fold: it leaves the face `f` through the middle of its edge with `g`. No edge
//! closes on the way and none turns round. But the raw offset keeps the corner in the plane of `f`, whose outline
//! crosses itself there, and keeps `g` whole. The three-sided piece of `f` beyond the fold is wound the wrong way,
//! and between it and `g` a piece stands outside the walls, under a roof that rises there. Where the roof falls
//! the piece is counted twice, and that does not show.
//!
//! From the fold on the two walls meet in `g`. So the edge of `f` and `g` ends at the one wall and goes on from the
//! other, `g` gets the corner of both walls, and `f` falls into two outlines there, or its hole opens
//! to the outside ([`Folds::part`]). The planes stay as they are. A corner may go past several folds: the first on
//! its way is taken first, and in the next face it is asked again.
//!
//! **Only where** neither of the two faces moves. A roof that is raised past its fold is another question: whether
//! what stood beyond goes on is not told by the walls. And only where `g` goes on with the roof that the
//! walls trim ([`super::shown::trims`]): a step of a floor was not asked for and stays.
//!
//! **Not where** the two walls stand no farther apart on the fold than the resolution at the end of the move: what is
//! between them there is no piece of the body.
//!
//! **Where the fold ends on one of the walls,** the corner comes to that end, and the edge between the two closes. That
//! is not told here: a step that the wall goes out over is meant to stay as it is ([`super::again`]). Only where
//! the corner would then leave the next face through the middle of an edge, and a piece shows, is the body refused as it
//! stands. It is then taken along past the edge that closed, and its corners are asked once more after that, each from
//! the part of the move at which it came. An edge that has to give way then is not followed again: the refusal stays.
//!
//! **Edges that close after that.** The fold may end where a third face of the roof begins, and the wall may go on past
//! that end. Then an edge that came here has turned round by the end of the move. The body is refused for it as it
//! stands, and the raw offset is taken along past the edges that close ([`super::again`]) with those that came here,
//! each from the part of the move at which it did.
//!
//! **Only where the piece shows:** where the walls' edge and the fold are both inside ones, or both outside
//! ones. Else it is counted twice, and the raw offset is left as it is, unless the corner goes on from there past a fold
//! where a piece shows.
//!
//! **Not at the bottom of a slot,** a moved wall whose edge with `f` ends at an inside corner on either side. A notch
//! in a riser whose floor goes down past a steep tread in front is a pit behind that tread. A slot in a flat roof whose
//! end goes in past a valley is the same body turned over, and the raw offset is left as it is for both (#3737).
//!
//! **Where the fold runs along the moved wall** there is no corner of the three. Where the piece shows the move is
//! refused, in either reading: taken along past the edges that close, the wall would trim the face beyond on the far
//! side of the corner as well.
//!
//! **Where it is not told** which edge the corner goes out over, as it passes an end of one closer than the
//! resolution, the move is refused.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Vec3;

use super::again::{Pair, key};
use super::{APART, Builder, Key, Pl, Poly, ZERO, get, meet3, shown};
use crate::between::read;
use crate::error::OffsetError;

/// The raw offset, its corners asked for folds.
pub(super) struct Folds<'a> {
    pub polys: &'a mut Vec<Poly>,
    /// Each polygon's plane, and the way its face looks out, `None` for a step's.
    pub on: &'a mut Vec<Key>,
    pub out: &'a mut Vec<Option<Vec3>>,
    pub planes: &'a mut Builder,
    /// Each plane's constant in the body as given.
    pub from: &'a [f64],
    /// The planes of the faces that move.
    pub moves: &'a BTreeSet<Key>,
    /// The three planes of each corner.
    pub corners: BTreeMap<usize, [Key; 3]>,
    /// The part of the move at which each edge came; none for one of the body as given.
    pub since: BTreeMap<Pair, f64>,
    /// The two walls of each corner at the bottom of a slot, read from the first raw offset that is asked.
    pub slots: &'a mut Option<BTreeSet<[Key; 2]>>,
    pub tol: f64,
}

/// A place before and after the move.
#[derive(Clone, Copy)]
struct Way([Vec3; 2]);

impl Way {
    fn at(self, t: f64) -> Vec3 {
        let [from, to] = self.0;
        from + (to - from) * t
    }
}

/// What came of it.
#[derive(Debug, Default)]
pub(super) struct Parted {
    /// The edges that came, or got another end, and at which part of the move.
    pub came: BTreeMap<Pair, f64>,
    /// What an edge is now that had the corner at one end.
    pub now: BTreeMap<Pair, Pair>,
    /// Those of them that have turned round by the end of the move.
    pub turned: BTreeSet<Pair>,
    /// Whether a piece shows that it is not told how to take away.
    pub untold: bool,
    /// Where that is so because the fold runs along the moved wall, which the edges that close do not tell either: the
    /// wall, the face at it and the one past the fold.
    pub level: Option<[Key; 3]>,
}

/// The corner `v` of the polygon `of`, which goes past the edge of the polygon `edge_of`.
struct Past {
    of: usize,
    /// The corners before `v`, `v`, and after it.
    round: [usize; 3],
    edge_of: usize,
    edge: [usize; 2],
    /// The walls before and after the corner, the face it leaves and the one it comes to.
    walls: [Key; 2],
    face: Key,
    next: Key,
    /// The part of the move at which it does.
    at: f64,
    /// That again; `None` where it may be over another edge.
    when: Option<f64>,
    /// The end of the edge that comes there with it, on one of the walls.
    with: Option<usize>,
    /// Whether the piece left as it is shows, or one that the corner leaves later on its way.
    shows: bool,
}

/// How a corner goes past an edge.
enum Passes {
    /// At this part of the move.
    At(f64),
    /// At this one, closer to an end of the edge than the resolution.
    BesideEnd(f64),
    /// At this one, together with this end of the edge, which is on one of the walls.
    WithEnd(f64, usize),
}

/// The parts of the move are not told apart by less.
const PART: f64 = 1e-9;

/// Each edge as a polygon runs it, with that polygon; `None` where two run it one way.
type Runs = BTreeMap<(usize, usize), Option<usize>>;

fn pairs(pts: &[usize]) -> impl Iterator<Item = (usize, usize)> + '_ {
    let next = pts.iter().cycle().skip(1);
    pts.iter().copied().zip(next.copied())
}

/// `pts` from the corner `first` on.
fn from_corner(pts: &[usize], first: usize) -> Option<Vec<usize>> {
    let i = pts.iter().position(|&p| p == first)?;
    let (before, after) = pts.split_at(i);
    Some([after, before].concat())
}

impl Folds<'_> {
    /// Takes every corner that a moved wall takes past a fold over to the face beyond ([the module](self)).
    ///
    /// perf: each corner beside a moved wall in a face that stays is held against every edge of that face.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`], each corner beside a moved wall charged the edges of the face it lies in;
    /// [`OffsetError::Stopped`].
    pub(super) fn part(mut self, budget: &mut Budget, stop: &Stop) -> Result<Parted, OffsetError> {
        let mut parted = Parted::default();
        if self.moves.is_empty() {
            return Ok(parted);
        }
        // No four planes are gone through twice.
        let mut seen: BTreeSet<[Key; 4]> = BTreeSet::new();
        loop {
            let mut runs: Runs = BTreeMap::new();
            for (i, poly) in self.polys.iter_mut().enumerate() {
                read(budget, poly.pts.len(), stop)?;
                super::again::tidy(&mut poly.pts);
                for run in pairs(&poly.pts) {
                    runs.entry(run)
                        .and_modify(|of| *of = None)
                        .or_insert(Some(i));
                }
            }
            if self.slots.is_none() {
                *self.slots = Some(self.read_slots(&runs, budget, stop)?);
            }
            let Some(mut past) = self.first(&runs, &seen, budget, stop)? else {
                return Ok(parted);
            };
            let mut four = [past.walls[0], past.walls[1], past.face, past.next];
            four.sort_unstable();
            seen.insert(four);
            if let Some(end) = past.with {
                // The edge between the two closes as they meet, which the second reading takes along.
                if self.goes_on(&past, &runs, budget, stop)? {
                    parted.turned.insert(key(past.round[1], end));
                }
                continue;
            }
            // A piece that is counted twice is left as it is, unless the corner goes on to one that shows.
            past.shows =
                past.shows || past.when.is_some() && self.goes_on(&past, &runs, budget, stop)?;
            if past.shows && self.over(&past, &runs, &mut parted).is_none() {
                parted.untold = true;
                let along = |wall| {
                    let keys = [wall, past.face, past.next];
                    (self.moved(wall) && self.meet(keys).is_none()).then_some(keys)
                };
                parted.level = parted
                    .level
                    .or_else(|| past.walls.into_iter().find_map(along));
            }
        }
    }

    fn moved(&self, on: Key) -> bool {
        self.moves.contains(&on)
    }

    fn way(&self, corner: usize) -> Option<Way> {
        self.meet(*self.corners.get(&corner)?)
    }

    fn meet(&self, keys: [Key; 3]) -> Option<Way> {
        let [a, b, c] = keys.map(|k| get(&self.planes.planes, k, Pl { n: ZERO, c: 0.0 }));
        let [p, q, r] = keys.map(|k| get(self.from, k, f64::NAN));
        Some(Way([
            meet3((a.n, p), (b.n, q), (c.n, r))?,
            meet3((a.n, a.c), (b.n, b.c), (c.n, c.c))?,
        ]))
    }

    /// The part of the move at which the edge between two corners came.
    fn since(&self, a: usize, b: usize) -> f64 {
        self.since.get(&key(a, b)).copied().unwrap_or(0.0)
    }

    /// The way the edge from `a` to `b` ran as it came, or at the end where it came with no length.
    fn along(&self, a: usize, b: usize) -> Option<Vec3> {
        let (p, q) = self.way(a).zip(self.way(b))?;
        let since = self.since(a, b);
        let was = q.at(since) - p.at(since);
        Some(if was.length() > self.tol {
            was
        } else {
            q.at(1.0) - p.at(1.0)
        })
    }

    /// Whether the edge from `a` to `b` is there at the part `t` of the move.
    fn stands(&self, a: usize, b: usize, t: f64) -> bool {
        let there = || {
            let (p, q) = self.way(a).zip(self.way(b))?;
            let is = q.at(t) - p.at(t);
            Some(is.dot(self.along(a, b)?.normalized()?.as_vec()) >= -self.tol)
        };
        t >= self.since(a, b) - PART && there().unwrap_or(false)
    }

    /// The plane across the edge that a polygon runs from `a` to `b`, and the polygon there.
    fn across(&self, runs: &Runs, (a, b): (usize, usize)) -> Option<(Key, usize)> {
        let of = (*runs.get(&(b, a))?)?;
        Some((*self.on.get(of)?, of))
    }

    /// The two walls of each corner where a moved wall's edge with a face that stays has an inside corner at either end.
    fn read_slots(
        &self,
        runs: &Runs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BTreeSet<[Key; 2]>, OffsetError> {
        let mut slots = BTreeSet::new();
        for (of, poly) in self.polys.iter().enumerate() {
            let Some(out) = get(self.out, of, None) else {
                continue;
            };
            read(budget, poly.pts.len(), stop)?;
            let round: Vec<(usize, usize)> = pairs(&poly.pts).collect();
            let next = round.iter().cycle();
            let turned = round.iter().zip(next.clone().skip(1)).zip(next.skip(2));
            for ((&before, &edge), &after) in turned.take(round.len()) {
                let on = |run| self.across(runs, run).map(|x| x.0);
                let Some(((a, wall), b)) = on(before).zip(on(edge)).zip(on(after)) else {
                    continue;
                };
                let inside = |s: (usize, usize), t: (usize, usize)| {
                    let ways = self.along(s.0, s.1).zip(self.along(t.0, t.1));
                    ways.is_some_and(|(s, t)| s.cross(t).dot(out) < 0.0)
                };
                if self.moved(wall) && inside(before, edge) && inside(edge, after) {
                    slots.extend([a, b].map(|side| [side.min(wall), side.max(wall)]));
                }
            }
        }
        Ok(slots)
    }

    /// The first corner on its way past a fold, none of `seen`.
    fn first(
        &self,
        runs: &Runs,
        seen: &BTreeSet<[Key; 4]>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Past>, OffsetError> {
        let mut first: Option<Past> = None;
        let mut best = f64::INFINITY;
        for (of, poly) in self.polys.iter().enumerate() {
            let face = get(self.on, of, 0);
            let Some(out) = get(self.out, of, None).filter(|_| !self.moved(face)) else {
                continue;
            };
            read(budget, poly.pts.len(), stop)?;
            for ((before, v), (_, after)) in
                pairs(&poly.pts).zip(pairs(&poly.pts).skip(1).chain(pairs(&poly.pts)))
            {
                let walls = (self.across(runs, (before, v))).zip(self.across(runs, (v, after)));
                let Some(((a, _), (b, _))) = walls else {
                    continue;
                };
                let mut own = [a, b, face];
                own.sort_unstable();
                if a == b || !(self.moved(a) || self.moved(b)) || self.corners.get(&v) != Some(&own)
                {
                    continue;
                }
                let slots = self.slots.as_ref();
                if slots.is_some_and(|s| s.contains(&[a.min(b), a.max(b)])) {
                    continue;
                }
                let Some(way) = self.way(v) else { continue };
                for (edge_of, other) in self.polys.iter().enumerate() {
                    if self.on.get(edge_of) != Some(&face) || other.of != poly.of {
                        continue;
                    }
                    read(budget, other.pts.len(), stop)?;
                    for (p, q) in pairs(&other.pts).filter(|&(p, q)| p != v && q != v) {
                        let Some((next, _)) = self.across(runs, (p, q)) else {
                            continue;
                        };
                        let mut four = [a, b, face, next];
                        four.sort_unstable();
                        if seen.contains(&four)
                            || !self.may_go([a, b], next, out)
                            || self.thin([a, b], face, next)
                        {
                            continue;
                        }
                        let way = (way, self.since(before, v).max(self.since(v, after)));
                        let (at, when, with) = match self.passes(way, [a, b], [p, q], next, out) {
                            Some(Passes::At(t)) => (t, Some(t), None),
                            Some(Passes::BesideEnd(t)) => (t, None, None),
                            Some(Passes::WithEnd(t, end)) => (t, None, Some(end)),
                            None => continue,
                        };
                        if best > at && self.stands(before, v, at) && self.stands(v, after, at) {
                            best = at;
                            let shows = self.shows([before, v], [p, q], out, runs);
                            first = Some(Past {
                                of,
                                round: [before, v, after],
                                edge_of,
                                edge: [p, q],
                                walls: [a, b],
                                face,
                                next,
                                at,
                                when,
                                with,
                                shows,
                            });
                        }
                    }
                }
            }
        }
        Ok(first)
    }

    /// The faces at an edge that goes with a corner of the walls `walls` over the plane `next`: that one stays, is none
    /// of the walls, and goes on with the roof a moved wall trims, which looks the way `out`.
    fn may_go(&self, walls: [Key; 2], next: Key, out: Vec3) -> bool {
        let n = |k: Key| get(&self.planes.planes, k, Pl { n: ZERO, c: 0.0 }).n;
        !walls.contains(&next)
            && !self.moved(next)
            && (walls.into_iter()).all(|w| !self.moved(w) || shown::trims(n(next), out, n(w)))
    }

    /// Whether the walls are no farther from one another on the edge of `face` and `next` than the resolution when the
    /// move is done: then nothing thicker is left between them.
    fn thin(&self, walls: [Key; 2], face: Key, next: Key) -> bool {
        let [a, b] = walls.map(|w| self.meet([w, face, next]).map(|w| w.at(1.0)));
        a.zip(b).is_some_and(|(a, b)| (a - b).length() <= self.tol)
    }

    /// Whether the corner, which went over the edge, goes on from the face there past the middle of another edge, and
    /// leaves a piece that shows. Every edge it comes to is gone through in turn.
    fn goes_on(
        &self,
        it: &Past,
        runs: &Runs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let ([before, v, _], [a, b]) = (it.round, it.walls);
        let (mut face, mut next, mut edge, mut t) = (it.face, it.next, it.edge, it.at);
        let mut seen = BTreeSet::from([face]);
        while seen.insert(next) {
            let of = runs.get(&(edge[1], edge[0])).copied().flatten();
            let Some((poly, out)) =
                of.and_then(|i| Some((self.polys.get(i)?, get(self.out, i, None)?)))
            else {
                return Ok(false);
            };
            let Some(way) = self.meet([a, b, next]) else {
                return Ok(false);
            };
            face = next;
            let mut on: Option<(f64, Key, [usize; 2], bool)> = None;
            for (i, other) in self.polys.iter().enumerate() {
                if self.on.get(i) != Some(&face) || other.of != poly.of {
                    continue;
                }
                read(budget, other.pts.len(), stop)?;
                for (p, q) in pairs(&other.pts) {
                    let Some((k, _)) = self.across(runs, (p, q)) else {
                        continue;
                    };
                    if seen.contains(&k)
                        || !self.may_go([a, b], k, out)
                        || self.thin([a, b], face, k)
                    {
                        continue;
                    }
                    let (at, middle) = match self.passes((way, t), [a, b], [p, q], k, out) {
                        Some(Passes::At(at)) => (at, true),
                        Some(Passes::WithEnd(at, _)) => (at, false),
                        Some(Passes::BesideEnd(_)) | None => continue,
                    };
                    if on.is_none_or(|x| at < x.0) {
                        on = Some((at, k, [p, q], middle));
                    }
                }
            }
            let Some((at, k, [p, q], middle)) = on else {
                return Ok(false);
            };
            if middle && self.shows([before, v], [p, q], out, runs) {
                return Ok(true);
            }
            (next, edge, t) = (k, [p, q], at);
        }
        Ok(false)
    }

    /// The part of the move at which a corner goes out over the edge from `p` to `q`, which its face, that looks
    /// the way `out`, runs with the plane `next` across, by more than the resolution at the end.
    fn passes(
        &self,
        (way, since): (Way, f64),
        walls: [Key; 2],
        [p, q]: [usize; 2],
        next: Key,
        out: Vec3,
    ) -> Option<Passes> {
        let ends = [p, q];
        let on_wall = |end: usize| {
            let own = self.corners.get(&end);
            own.is_some_and(|own| walls.iter().any(|wall| own.contains(wall)))
        };
        let pl = get(&self.planes.planes, next, Pl { n: ZERO, c: 0.0 });
        // The face lies to the left of its edge.
        let within = pl.n.dot(out.cross(self.along(p, q)?));
        let [from, to] = [since, 1.0].map(|t| {
            let at = way.at(t);
            let own = get(self.from, next, f64::NAN);
            (pl.n.dot(at) - (own + (pl.c - own) * t)) * within.signum()
        });
        if !(from > 0.0 && to < -self.tol) {
            return None;
        }
        let when = since + (1.0 - since) * from / (from - to);
        if !self.stands(p, q, when) {
            return None;
        }
        let (p, q) = self.way(p).zip(self.way(q))?;
        let (p, q) = (p.at(when), q.at(when));
        let along = (q - p).normalized()?.as_vec();
        let at = (way.at(when) - p).dot(along);
        // How far from the nearer end, less than nothing beyond it.
        let long = (q - p).length();
        let (inside, [end, _]) = if at < long - at {
            (at, ends)
        } else {
            (long - at, [ends[1], ends[0]])
        };
        if inside > self.tol {
            Some(Passes::At(when))
        } else if inside < -self.tol {
            None
        } else if on_wall(end) {
            Some(Passes::WithEnd(when, end))
        } else {
            Some(Passes::BesideEnd(when))
        }
    }

    /// Whether the piece past the edge from `p` to `q` shows if the corner `v` is left in its face: where the edge of
    /// its two walls and the fold are of one kind. `before` is the corner before it, on the first of the walls. Told
    /// so where it cannot be read.
    fn shows(&self, [before, v]: [usize; 2], [p, q]: [usize; 2], out: Vec3, runs: &Runs) -> bool {
        let inside = |n: Vec3, along: Vec3, other: Vec3| other.dot(n.cross(along)) > 0.0;
        let look = |of: usize| get(self.out, of, None);
        let told = || {
            let (_, beyond) = self.across(runs, (p, q))?;
            let (_, wall) = self.across(runs, (before, v))?;
            // The first wall runs from the far end of the walls' edge to the corner and on to `before`.
            let far = pairs(&self.polys.get(wall)?.pts).find(|run| run.1 == v)?.0;
            let (_, other) = self.across(runs, (far, v))?;
            let fold = inside(out, self.along(p, q)?, look(beyond)?);
            Some(inside(look(wall)?, self.along(far, v)?, look(other)?) == fold)
        };
        told().unwrap_or(true)
    }

    fn corner(&mut self, mut keys: [Key; 3]) -> Option<usize> {
        let [a, b, c] = keys;
        let at = self.planes.corner(a, b, c)?;
        keys.sort_unstable();
        self.corners.insert(at, keys);
        Some(at)
    }

    /// Takes the corner over to the face beyond the fold. `None`, and nothing changed, where that is not told.
    fn over(&mut self, it: &Past, runs: &Runs, parted: &mut Parted) -> Option<()> {
        let ([before, v, after], [p, q], [a, b]) = (it.round, it.edge, it.walls);
        let when = it.when?;
        let [on_a, on_b, on_next] =
            [(before, v), (v, after), (p, q)].map(|run| self.across(runs, run).map(|x| x.1));
        let (on_a, on_b, on_next) = (on_a?, on_b?, on_next?);
        let uses = self.polys.iter().flat_map(|p| &p.pts).filter(|&&x| x == v);
        if uses.count() != 3 {
            return None;
        }
        let far = pairs(&self.polys.get(on_a)?.pts).find(|run| run.1 == v)?.0;
        let at_a = self.corner([a, it.face, it.next])?;
        let at_b = self.corner([b, it.face, it.next])?;
        let top = self.corner([a, b, it.next])?;
        // Each edge at the new corners, from the part of the move at which they come.
        let mut turned = Vec::new();
        for (x, y) in [
            (p, at_b),
            (at_b, at_a),
            (at_a, q),
            (at_a, top),
            (at_b, top),
            (before, at_a),
            (at_b, after),
            (far, top),
        ] {
            let (from, to) = self.way(x).zip(self.way(y))?;
            let (was, is) = (to.at(when) - from.at(when), to.at(1.0) - from.at(1.0));
            // One that comes with no length only grows.
            if was.length() > self.tol && is.dot(was) < -APART * self.tol * was.length() {
                turned.push(key(x, y));
            }
        }
        // The face's own outline, or two of them.
        let pts = |i: usize| self.polys.get(i).map(|p| p.pts.as_slice());
        let own = pts(it.of).and_then(|pts| from_corner(pts, v))?;
        let own = own.get(1..)?;
        let (first, second) = if it.of == it.edge_of {
            let cut = own.iter().position(|&x| x == q)?;
            let (first, second) = own.split_at(cut);
            ([first, &[at_b]].concat(), Some([&[at_a], second].concat()))
        } else {
            let other = pts(it.edge_of).and_then(|pts| from_corner(pts, q))?;
            ([&[at_b], own, &[at_a], &other].concat(), None)
        };
        // An edge's new corners stand between its old ones.
        let mut put = |i: usize, old: usize, new: [usize; 2], beside: usize| {
            let Some(poly) = self.polys.get_mut(i) else {
                return;
            };
            let k = poly.pts.len();
            let Some(at) = poly.pts.iter().position(|&x| x == old) else {
                return;
            };
            let [near, far] = new;
            let ahead = poly.pts.get((at + 1) % k) == Some(&beside);
            let new = if ahead { [far, near] } else { [near, far] };
            poly.pts.splice(at..=at, new);
        };
        put(on_a, v, [at_a, top], before);
        put(on_b, v, [at_b, top], after);
        if let Some(poly) = self.polys.get_mut(on_next)
            && let Some(at) = poly.pts.iter().position(|&x| x == q)
        {
            poly.pts.splice(at..=at, [q, at_a, top, at_b]);
        }
        let poly = self.polys.get_mut(it.of)?;
        poly.pts = first;
        let (src, of) = (poly.src, poly.of);
        if let Some(pts) = second {
            self.polys.push(Poly { pts, src, of });
            self.on.push(it.face);
            let out = get(self.out, it.of, None);
            self.out.push(out);
        } else {
            self.polys.remove(it.edge_of);
            self.on.remove(it.edge_of);
            self.out.remove(it.edge_of);
        }
        for (x, y) in [
            (p, at_b),
            (at_b, at_a),
            (at_a, q),
            (at_a, top),
            (at_b, top),
            (before, at_a),
            (at_b, after),
            (far, top),
        ] {
            parted.came.insert(key(x, y), when);
            self.since.insert(key(x, y), when);
        }
        // An edge that got another end is not what it was.
        for (was, is) in [
            ((before, v), (before, at_a)),
            ((v, after), (at_b, after)),
            ((far, v), (far, top)),
        ] {
            let (was, is) = (key(was.0, was.1), key(is.0, is.1));
            for now in parted.now.values_mut().filter(|now| **now == was) {
                *now = is;
            }
            parted.now.insert(was, is);
            parted.came.remove(&was);
            self.since.remove(&was);
            parted.turned.remove(&was);
        }
        parted.came.remove(&key(p, q));
        self.since.remove(&key(p, q));
        parted.turned.remove(&key(p, q));
        parted.turned.extend(turned);
        Some(())
    }
}
