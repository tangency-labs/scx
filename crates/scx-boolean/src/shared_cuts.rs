// Written for solidcorex. Apache-2.0.
//! Two edges that run along each other are cut at the same places (`PF13477`).
//!
//! **The case.** A left-hand thread groove cut into a rod that has a right-hand one. Where the rod is a
//! whole number of pitches long, the root edges of the two grooves cross in the plane of the rod's end.
//! Three curves then pass one place: the two root edges and the root's circle in the end. A root edge
//! rises 0.06 for each unit it goes round, so where the three pairs of them meet is `2.4e-5` to `5e-5`
//! apart on the circle, though each curve is within `3e-6` of the others all along there. Stage 3 keeps the
//! three places, as they are farther apart than the coincidence, and finds each on the two curves that
//! meet there. Whether the third passes it within coincidence too, only a corner is asked.
//!
//! **The rule.** Stage 5 makes one edge of two pieces that run along each other ([`Lying::along`]), by the
//! merged points at their ends. So both edges have to be cut at every place where either is, over the
//! stretch they share: the ends of the stretch are places of the edge it runs along, and every place of
//! that edge between them is one of the edge that runs. Such a place is put on the other edge at its foot
//! there, where that is within the two edges' coincidence and farther than that from the edge's own
//! ends. The point holds the distance.
//!
//! **One edge carries a piece.** Where a groove's flank and its root edge leave a corner 0.06 wide, the other
//! groove's root edge runs along both for a while, and its place past the corner is on one of them alone.
//! The piece that ends there is then that edge's ([`carried`]); the other gets no place for it. At a
//! pitch of 1.75 the two are `1.14e-5` apart at that place, each within `1e-5` of the edge between
//! them: as one edge they would take a corner wider than the resolution with them.
//!
//! A stretch that lacks a place could not be matched, and was refused (`BooleanDefect::Piece`), so nothing
//! changes for a body that needs no such place. The faces beside an edge that got one, or lost a piece, are
//! noted ([`FaceFace::helped`]): the steps of stage 5 that go with this rule act in those alone.
//!
//! **Its work.** It goes in rounds ([`Work`]): the pieces waiting are asked which places their two edges
//! lack, and then all the new places are given out together, each to the pieces whose stretch holds it
//! ([`Stretches`]). A piece waits once, however many places it is to be asked for.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;

use crate::contact::On;
use crate::error::BooleanError;
use crate::faceface::{FaceFace, Lying, held_on};
use crate::geom::{EdgeFoot, Operands, Side, edge_foot, recorded};
use crate::passing_edge::{Walk, at, pay};
use crate::points::Point;

/// An edge of one of the two bodies.
type Of = (Side, EdgeId);

/// The places inside each edge of a set, in order along it: its parameter's [`rank`] and the point.
type Places = BTreeMap<Of, BTreeSet<(i64, usize)>>;

/// The entries [`Walk`] counts for a way down [`Stretches`]: a unit.
const WAY: usize = 64;

/// A whole number that orders parameters as they are, both noughts as one.
const fn rank(t: f64) -> i64 {
    let bits = (t + 0.0).to_bits().cast_signed();
    bits ^ (bits >> 63).cast_unsigned().wrapping_shr(1).cast_signed()
}

/// Stretches of one edge, each named by a number, to be found by a parameter they hold. An interval
/// tree over the [`rank`]s: a stretch is kept at the first middle it holds on the way down from nought by
/// halves, by its start and by its end. A way down has 64 steps at most, and of what is kept on it only
/// what holds the parameter is read.
#[derive(Default)]
struct Stretches(BTreeMap<i64, [BTreeSet<(i64, usize)>; 2]>);

impl Stretches {
    /// The middles on the way to where `toward` says to stop; it says on which side of one to go on.
    fn way(mut toward: impl FnMut(i64) -> Ordering) -> i64 {
        let (mut mid, mut step) = (0_i64, 1_i64 << 62);
        loop {
            match toward(mid) {
                Ordering::Less => mid -= step,
                Ordering::Greater => mid += step,
                Ordering::Equal => return mid,
            }
            if step == 0 {
                return mid;
            }
            step /= 2;
        }
    }

    /// Where the stretch from `lo` to `hi` is kept.
    fn home([lo, hi]: [i64; 2]) -> i64 {
        Self::way(|mid| {
            if hi < mid {
                Ordering::Less
            } else if lo > mid {
                Ordering::Greater
            } else {
                Ordering::Equal
            }
        })
    }

    fn put(&mut self, t: [f64; 2], k: usize) {
        let [lo, hi] = t.map(rank);
        let [starts, ends] = self.0.entry(Self::home([lo, hi])).or_default();
        starts.insert((lo, k));
        ends.insert((hi, k));
    }

    fn take(&mut self, t: [f64; 2], k: usize) {
        let [lo, hi] = t.map(rank);
        if let Some([starts, ends]) = self.0.get_mut(&Self::home([lo, hi])) {
            starts.remove(&(lo, k));
            ends.remove(&(hi, k));
        }
    }

    /// The stretches that hold `t`, their ends included.
    fn holding(&self, t: f64) -> Vec<usize> {
        let (t, mut out) = (rank(t), Vec::new());
        Self::way(|mid| {
            if let Some([starts, ends]) = self.0.get(&mid) {
                if t <= mid {
                    out.extend(starts.range(..=(t, usize::MAX)).map(|&(_, k)| k));
                } else {
                    out.extend(ends.range((t, 0)..).map(|&(_, k)| k));
                }
            }
            t.cmp(&mid)
        });
        out
    }
}

/// Gives both of two edges that run along each other the merged points of either (module docs), and cuts
/// the lying pieces there.
///
/// perf: a look at each lying piece; where one runs along an edge, one at what each point is on and a second at each
/// piece. Only where a piece lacks a place: a few units for each piece, and for each new place a foot, two
/// ways down [`Stretches`] and a look at each piece that holds it there.
pub(crate) fn shared_cuts(
    ops: Operands<'_>,
    points: &mut [Point],
    ff: &mut FaceFace,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let Some(mut work) = waiting(ops, points, ff, budget, stop)? else {
        return Ok(());
    };
    while !work.left.is_empty() {
        let new = work.ask()?;
        work.give(new)?;
    }
    work.finish()
}

/// The pieces of which one edge lacks a place; `None` where there is none.
fn waiting<'a>(
    ops: Operands<'a>,
    points: &'a mut [Point],
    ff: &'a mut FaceFace,
    budget: &'a mut Budget,
    stop: &'a Stop,
) -> Result<Option<Work<'a>>, BooleanError> {
    let mut walk = Walk::default();
    walk.on(ff.lying.len(), budget, stop)?;
    let mut places = Places::new();
    for l in &ff.lying {
        if let Some(e) = l.along {
            places.entry((l.side, l.edge)).or_default();
            places.entry((l.side.other(), e)).or_default();
        }
    }
    if places.is_empty() {
        return Ok(None);
    }
    for (i, p) in points.iter().enumerate() {
        walk.on(p.on.iter().map(Vec::len).sum(), budget, stop)?;
        for (side, on) in Side::BOTH.into_iter().zip(&p.on) {
            for o in on {
                if let On::Edge { edge, t } = *o
                    && let Some(cuts) = places.get_mut(&(side, edge))
                {
                    cuts.insert((rank(t), i));
                }
            }
        }
    }
    // where each place is in its edge's order; `None` for one the edge passes twice
    let mut order: BTreeMap<(Side, EdgeId, usize), Option<usize>> = BTreeMap::new();
    for (&(side, edge), cuts) in &places {
        walk.on(cuts.len(), budget, stop)?;
        for (k, &(_, i)) in cuts.iter().enumerate() {
            let seen = order.entry((side, edge, i));
            seen.and_modify(|k| *k = None).or_insert(Some(k));
        }
    }
    // a piece between two neighbouring places of the edge it runs along lacks none
    let mut left = BTreeMap::new();
    walk.on(ff.lying.len(), budget, stop)?;
    for (k, l) in ff.lying.iter().enumerate() {
        let Some(e) = l.along else { continue };
        let of = |i: usize| order.get(&(l.side.other(), e, i)).copied().flatten();
        let whole = matches!(l.ends.map(of), [Some(a), Some(b)] if a.abs_diff(b) == 1);
        if !whole && !lacking(ops, points, &places, (l, e), &mut walk, budget, stop)?.is_empty() {
            left.insert(k, Vec::new());
        }
    }
    if left.is_empty() {
        return Ok(None);
    }
    let mut work = Work {
        ops,
        points,
        ff,
        places,
        own: BTreeMap::new(),
        along: BTreeMap::new(),
        read: BTreeMap::new(),
        ending: BTreeMap::new(),
        joins: BTreeMap::new(),
        asked: BTreeSet::new(),
        gone: BTreeSet::new(),
        moved: false,
        left,
        walk,
        budget,
        stop,
    };
    work.index()?;
    Ok(Some(work))
}

/// The places that edges were given in one round, by edge: the parameter and the point.
type New = BTreeMap<Of, Vec<(f64, usize)>>;

/// [`shared_cuts`] once a piece lacks a place.
struct Work<'a> {
    ops: Operands<'a>,
    points: &'a mut [Point],
    ff: &'a mut FaceFace,
    places: Places,
    /// The pieces of each edge that has places, by their stretch of it. None that is `gone`.
    own: BTreeMap<Of, Stretches>,
    /// The pieces that run along each edge and have both ends on it, by their stretch of that edge. Every
    /// place there has been asked for. None that is `gone`.
    along: BTreeMap<Of, Stretches>,
    /// The stretch each piece has in `along`.
    read: BTreeMap<usize, [f64; 2]>,
    /// The pieces that run along an edge and end at a point.
    ending: BTreeMap<(Of, usize), BTreeSet<usize>>,
    /// The pieces that name an edge, by the two points they join, the lower one first. A piece that is
    /// `gone` stays, with the ends it had.
    joins: BTreeMap<(Of, [usize; 2]), BTreeSet<usize>>,
    /// Each place is asked of an edge once.
    asked: BTreeSet<(Side, EdgeId, usize)>,
    /// The pieces that are another edge's ([`carried`]). None is cut any more: a part of one would be a live
    /// piece again.
    gone: BTreeSet<usize>,
    /// Whether a piece was cut.
    moved: bool,
    /// The pieces to ask, and the places the edge each runs along has got inside it since it was asked.
    left: BTreeMap<usize, Vec<usize>>,
    walk: Walk,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

/// The two edges a piece names, and its points in order.
fn names(l: &Lying) -> (Of, Option<Of>, [usize; 2]) {
    let [a, b] = l.ends;
    let along = l.along.map(|e| (l.side.other(), e));
    ((l.side, l.edge), along, [a.min(b), a.max(b)])
}

impl Work<'_> {
    fn look(&mut self, n: usize) -> Result<(), BooleanError> {
        self.walk.on(n, self.budget, self.stop)
    }

    fn piece(&self, k: usize) -> Option<Lying> {
        self.ff.lying.get(k).copied()
    }

    /// Enters every piece. One that does not wait lacks no place.
    fn index(&mut self) -> Result<(), BooleanError> {
        for k in 0..self.ff.lying.len() {
            self.enter(k, !self.left.contains_key(&k))?;
        }
        Ok(())
    }

    /// Enters the piece `k` where it can be found. `read`: every place inside its stretch of the edge it runs
    /// along has been asked for.
    fn enter(&mut self, k: usize, read: bool) -> Result<(), BooleanError> {
        self.look(2 * WAY)?;
        let Some(l) = self.piece(k) else {
            return Ok(());
        };
        let (own, along, ends) = names(&l);
        if self.places.contains_key(&own) {
            let t = [l.t.min(), l.t.max()];
            self.own.entry(own).or_default().put(t, k);
        }
        self.joins.entry((own, ends)).or_default().insert(k);
        if let Some(e) = along {
            self.joins.entry((e, ends)).or_default().insert(k);
            for i in ends {
                self.ending.entry((e, i)).or_default().insert(k);
            }
            if read {
                self.stretch(k, &l, e)?;
            }
        }
        Ok(())
    }

    /// Enters the piece `k` by its stretch of the edge `of` it runs along, where both its ends are on that.
    fn stretch(&mut self, k: usize, l: &Lying, of: Of) -> Result<Option<[f64; 2]>, BooleanError> {
        let mut t = [None; 2];
        for (i, t) in l.ends.into_iter().zip(&mut t) {
            let on = self.points.get(i).map_or(0, listed);
            self.look(on)?;
            *t = (self.points.get(i)).and_then(|p| at(self.ops, of.0, of.1, p));
        }
        let [Some(a), Some(b)] = t else {
            return Ok(None);
        };
        self.look(WAY)?;
        let t = [a.min(b), a.max(b)];
        self.along.entry(of).or_default().put(t, k);
        self.read.insert(k, t);
        Ok(Some(t))
    }

    /// Takes the piece `k` out of what finds it by a place. Returns whether its places had been asked for.
    fn leave(&mut self, k: usize, l: &Lying) -> Result<bool, BooleanError> {
        self.look(2 * WAY)?;
        let (own, along, ends) = names(l);
        if let Some(s) = self.own.get_mut(&own) {
            s.take([l.t.min(), l.t.max()], k);
        }
        let Some(e) = along else { return Ok(false) };
        for i in ends {
            if let Some(s) = self.ending.get_mut(&(e, i)) {
                s.remove(&k);
            }
        }
        let read = self.read.remove(&k);
        if let (Some(t), Some(s)) = (read, self.along.get_mut(&e)) {
            s.take(t, k);
        }
        Ok(read.is_some())
    }

    /// Asks each waiting piece once: one that another edge carries goes, and for any other the places that one of
    /// its two edges lacks are put on that edge. Returns those.
    fn ask(&mut self) -> Result<New, BooleanError> {
        let mut new = New::new();
        for (k, inside) in std::mem::take(&mut self.left) {
            self.look(1)?;
            let Some(l) = self.piece(k).filter(|_| !self.gone.contains(&k)) else {
                continue;
            };
            let (own, Some(along), ends) = names(&l) else {
                continue;
            };
            let same = self.joins.get(&(own, ends));
            if carried(
                self.ops,
                self.points,
                (&self.ff.lying, same),
                (k, along.1),
                &self.asked,
                &mut self.walk,
                self.budget,
                self.stop,
            )? {
                self.leave(k, &l)?;
                self.gone.insert(k);
                note(self.ops, self.ff, [own, along], self.budget, self.stop)?;
                continue;
            }
            let lacks = if self.read.contains_key(&k) {
                self.missing(&l, &inside)?
            } else {
                let lacks = lacking(
                    self.ops,
                    self.points,
                    &self.places,
                    (&l, along.1),
                    &mut self.walk,
                    self.budget,
                    self.stop,
                )?;
                self.stretch(k, &l, along)?;
                lacks
            };
            for (side, edge, i) in lacks {
                if !self.asked.insert((side, edge, i)) {
                    continue;
                }
                let (ops, pair) = (self.ops, [own, along]);
                let at = (side, edge, i);
                let Some(foot) = place(ops, self.points, pair, at, self.budget, self.stop)? else {
                    continue;
                };
                if foot.owed.is_some() {
                    self.ff.feet.insert((side, edge));
                }
                put_on(ops, self.points, at, foot);
                note(ops, self.ff, pair, self.budget, self.stop)?;
                new.entry((side, edge)).or_default().push((foot.t, i));
            }
        }
        Ok(new)
    }

    /// Of the places `inside` that the edge `l` runs along has got, those `l`'s own edge lacks.
    fn missing(
        &mut self,
        l: &Lying,
        inside: &[usize],
    ) -> Result<Vec<(Side, EdgeId, usize)>, BooleanError> {
        let mut out = Vec::new();
        for &i in inside {
            self.look(1 + self.points.get(i).map_or(0, listed))?;
            let on = |p: &Point| held_on(self.ops, p, l.side, l.edge);
            if !l.ends.contains(&i) && self.points.get(i).is_some_and(|p| !on(p)) {
                out.push((l.side, l.edge, i));
            }
        }
        Ok(out)
    }

    /// Gives each new place to the pieces whose stretch holds it: a piece of that edge is cut there, and one
    /// that runs along the edge is to be asked for it.
    fn give(&mut self, mut new: New) -> Result<(), BooleanError> {
        let mut met = BTreeSet::new();
        for (&of, new) in &mut new {
            pay(1 + new.len() / WAY, self.budget, self.stop)?;
            new.sort_by(in_order);
            let mut cuts: BTreeMap<usize, Vec<(f64, usize)>> = BTreeMap::new();
            for &(t, i) in &*new {
                pay(1, self.budget, self.stop)?;
                self.places.entry(of).or_default().insert((rank(t), i));
                let held = self.own.get(&of).map(|s| s.holding(t));
                self.look(held.as_ref().map_or(0, Vec::len))?;
                for k in held.into_iter().flatten() {
                    cuts.entry(k).or_default().push((t, i));
                }
            }
            for (k, at) in cuts {
                self.cut(k, &at, &mut met)?;
            }
        }
        // a new piece may carry one that ends where it does
        for key in met {
            let same = self.joins.get(&key).map_or(0, BTreeSet::len);
            self.look(1 + same)?;
            for &k in self.joins.get(&key).into_iter().flatten() {
                self.left.entry(k).or_default();
            }
        }
        for (of, new) in new {
            for (t, i) in new {
                pay(1, self.budget, self.stop)?;
                let held = self.along.get(&of).map(|s| s.holding(t));
                let ending = self.ending.get(&(of, i));
                let long = held.as_ref().map_or(0, Vec::len) + ending.map_or(0, BTreeSet::len);
                self.walk.on(long, self.budget, self.stop)?;
                for &k in ending.into_iter().flatten() {
                    self.left.entry(k).or_default();
                }
                for k in held.into_iter().flatten() {
                    self.left.entry(k).or_default().push(i);
                }
            }
        }
        Ok(())
    }

    /// Cuts the piece `k` at the places `at`, which are [`in_order`]. Its parts wait, and `met` gets the points
    /// each joins.
    fn cut(
        &mut self,
        k: usize,
        at: &[(f64, usize)],
        met: &mut BTreeSet<(Of, [usize; 2])>,
    ) -> Result<(), BooleanError> {
        self.look(1 + at.len())?;
        let Some(whole) = self.piece(k) else {
            return Ok(());
        };
        let (mut rest, mut parts) = (whole, Vec::new());
        for &(t, i) in at {
            if let Some([first, last]) = cut(&rest, t, i) {
                parts.push(first);
                rest = last;
            }
        }
        if parts.is_empty() {
            return Ok(());
        }
        self.moved = true;
        let read = self.leave(k, &whole)?;
        let (own, along, ends) = names(&whole);
        for of in [Some(own), along].into_iter().flatten() {
            if let Some(s) = self.joins.get_mut(&(of, ends)) {
                s.remove(&k);
            }
        }
        if let Some(l) = self.ff.lying.get_mut(k) {
            *l = rest;
        }
        let first = self.ff.lying.len();
        self.ff.lying.extend(parts);
        for k in std::iter::once(k).chain(first..self.ff.lying.len()) {
            self.enter(k, read)?;
            let Some(l) = self.piece(k) else { continue };
            met.insert((own, names(&l).2));
            if l.along.is_some() {
                self.left.entry(k).or_default();
            }
        }
        Ok(())
    }

    /// Takes out the pieces that went, and sorts the others again where one was cut.
    fn finish(mut self) -> Result<(), BooleanError> {
        let long = self.ff.lying.len();
        if !self.gone.is_empty() {
            self.look(long)?;
            let mut k = 0..;
            let gone = &self.gone;
            (self.ff.lying).retain(|_| k.next().is_none_or(|k| !gone.contains(&k)));
        }
        if self.moved {
            // the order stage 4 gives them in
            self.look(long)?;
            self.ff.lying.sort_by(|p, q| {
                (p.side, p.edge, p.face)
                    .cmp(&(q.side, q.edge, q.face))
                    .then(p.t.min().total_cmp(&q.t.min()))
            });
        }
        Ok(())
    }
}

/// Notes the faces beside two edges that run along each other, where a place or a piece of theirs was changed.
fn note(
    ops: Operands<'_>,
    ff: &mut FaceFace,
    pair: [(Side, EdgeId); 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    for (side, edge) in pair {
        pay(1, budget, stop)?;
        let Some(e) = ops.of(side).edge(edge) else {
            continue;
        };
        ff.helped.extend(e.fins().map(|f| (side, f.face)));
    }
    Ok(())
}

/// Places of one edge by parameter, then by point.
fn in_order(a: &(f64, usize), b: &(f64, usize)) -> Ordering {
    a.0.total_cmp(&b.0).then(a.1.cmp(&b.1))
}

/// How many entries say what a point is on.
fn listed(p: &Point) -> usize {
    p.on.iter().map(Vec::len).sum()
}

/// Whether the piece `k`, said to run along `e`, ends where `e` has no place, and another edge of that body
/// carries the same piece between the same two places: the piece is that edge's then. A place put on
/// `e` (`asked`) is none that it had. `same` are the pieces that name the piece's edge and join the same two
/// places.
fn carried(
    ops: Operands<'_>,
    points: &[Point],
    (lying, same): (&[Lying], Option<&BTreeSet<usize>>),
    (k, e): (usize, EdgeId),
    asked: &BTreeSet<(Side, EdgeId, usize)>,
    walk: &mut Walk,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(l) = lying.get(k) else {
        return Ok(false);
    };
    let other = l.side.other();
    let ends = l.ends.map(|i| points.get(i));
    let long: usize = ends.into_iter().flatten().map(listed).sum();
    let holds = |e: EdgeId| {
        l.ends.iter().zip(&ends).all(|(&i, p)| {
            !asked.contains(&(other, e, i)) && p.is_some_and(|p| held_on(ops, p, other, e))
        })
    };
    walk.on(long, budget, stop)?;
    if holds(e) {
        return Ok(false);
    }
    for &m in same.into_iter().flatten() {
        walk.on(1, budget, stop)?;
        let Some(x) = lying.get(m).filter(|_| m != k) else {
            continue;
        };
        // the piece is said of this edge, or as one of the other edge that runs along it
        let by = if (x.side, x.edge) == (l.side, l.edge) {
            x.along
                .filter(|_| x.t.min() < l.t.mid() && l.t.mid() < x.t.max())
        } else {
            same_way_round(ops, l, x).then_some(x.edge)
        };
        if let Some(o) = by.filter(|&o| o != e) {
            walk.on(long, budget, stop)?;
            if holds(o) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether two pieces that run along each other between the same two places are the same way from one to
/// the other, and not the two ways round of a closed edge: their middles are nearer than half the ends
/// are. Of a circle's two ways the middles are a diameter apart.
fn same_way_round(ops: Operands<'_>, a: &Lying, b: &Lying) -> bool {
    let of = |l: &Lying| {
        let EdgeShape::Curve { curve, .. } = ops.of(l.side).edge(l.edge)?.shape() else {
            return None;
        };
        Some([l.t.min(), l.t.mid(), l.t.max()].map(|t| curve.point(t)))
    };
    let (Some([from, one, to]), Some([_, two, _])) = (of(a), of(b)) else {
        return false;
    };
    one.distance(two) < 0.5 * from.distance(to)
}

/// The places one of the piece `l`'s two edges lacks: the piece's own ends, on the edge `e` it runs
/// along, and that edge's places between them, on the piece's.
fn lacking(
    ops: Operands<'_>,
    points: &[Point],
    places: &Places,
    (l, e): (&Lying, EdgeId),
    walk: &mut Walk,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Side, EdgeId, usize)>, BooleanError> {
    let other = l.side.other();
    let mut out = Vec::new();
    let mut span = [None; 2];
    for (i, t) in l.ends.into_iter().zip(&mut span) {
        let Some(p) = points.get(i) else { continue };
        walk.on(listed(p), budget, stop)?;
        if held_on(ops, p, other, e) {
            *t = at(ops, other, e, p);
        } else {
            out.push((other, e, i));
        }
    }
    // the ends first: what lies between them is read once both are placed
    let [Some(a), Some(b)] = span else {
        return Ok(out);
    };
    let (lo, hi) = (rank(a.min(b)), rank(a.max(b)));
    let of = places.get(&(other, e));
    for &(_, i) in of
        .into_iter()
        .flat_map(|c| c.range((lo, 0)..=(hi, usize::MAX)))
    {
        walk.on(1, budget, stop)?;
        if !l.ends.contains(&i)
            && let Some(p) = points.get(i)
        {
            walk.on(listed(p), budget, stop)?;
            if !held_on(ops, p, l.side, l.edge) {
                out.push((l.side, l.edge, i));
            }
        }
    }
    Ok(out)
}

/// Where the point `i` is on `side`'s `edge`, one of the two that run along each other (`pair`): its foot
/// within the two's coincidence. `None` where it has none, or the foot is as near one of the edge's ends,
/// or the point is a corner of that side already.
fn place(
    ops: Operands<'_>,
    points: &[Point],
    pair: [(Side, EdgeId); 2],
    (side, edge, i): (Side, EdgeId, usize),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeFoot>, BooleanError> {
    let [one, two] = pair.map(|(side, e)| ops.of(side).edge(e));
    let (Some(one), Some(two), Some(p), Some(ed)) =
        (one, two, points.get(i), ops.of(side).edge(edge))
    else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok(None);
    };
    let [a, b] = &p.on;
    let on = if side == Side::A { a } else { b };
    if on.iter().any(|o| matches!(o, On::Vertex(_))) {
        return Ok(None);
    }
    let reach = ops.coincidence(recorded(one.accuracy()), recorded(two.accuracy()));
    let foot = edge_foot(ed, side, p.at, reach, budget, stop)?.filter(|f| f.distance <= reach);
    let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
    Ok(foot.filter(|f| ends.iter().all(|q| q.distance(f.point) > reach)))
}

/// Puts the point `i` on `side`'s `edge` at `foot`, in place of the faces the edge bounds.
fn put_on(
    ops: Operands<'_>,
    points: &mut [Point],
    (side, edge, i): (Side, EdgeId, usize),
    foot: EdgeFoot,
) {
    let (Some(p), Some(ed)) = (points.get_mut(i), ops.of(side).edge(edge)) else {
        return;
    };
    let [a, b] = &mut p.on;
    let on = if side == Side::A { a } else { b };
    on.retain(|o| !matches!(*o, On::Face { face, .. } if ed.fins().any(|f| f.face == face)));
    on.push(On::Edge { edge, t: foot.t });
    on.sort_by_key(On::key);
    // which edge crosses a face there is said of a side with faces alone
    p.inside.retain(|x| x.side != side);
    p.gap = p.gap.max(foot.distance);
}

/// The two parts of the piece `l` at the point `i` inside it, at `t`; `None` where `t` is not inside.
fn cut(l: &Lying, t: f64, i: usize) -> Option<[Lying; 2]> {
    if !(l.t.min() < t && t < l.t.max()) {
        return None;
    }
    let [from, to] = l.ends;
    Some([
        Lying {
            t: Extent1d::new(l.t.min(), t)?,
            ends: [from, i],
            ..*l
        },
        Lying {
            t: Extent1d::new(t, l.t.max())?,
            ends: [i, to],
            ..*l
        },
    ])
}

#[cfg(test)]
#[path = "shared_cuts_tests.rs"]
mod tests;
