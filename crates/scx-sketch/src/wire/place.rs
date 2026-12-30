// Written for solidcorex. Apache-2.0.
//! The points of a wire solve placed, with the curves that can't be built through them put back.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::vector3d::Point3;

use super::meter::{BLOCK, Meter, Short};
use super::rollback::{Rollback, in_range, off, same, to_blame};
use super::solve::{ACCEPT, dist};
use super::{CurveShape, WireCurve, WireSystem, arc_through};

/// What the solve made of each class of points.
pub(super) struct Classes<'a> {
    /// The class of each point.
    pub(super) of: &'a [usize],
    /// Where each class goes.
    pub(super) places: &'a BTreeMap<usize, Point3>,
    /// The unit of the group that solved a class.
    pub(super) group_of: &'a BTreeMap<usize, usize>,
    /// The joins and fixes that its points didn't meet where they were, and how far they were
    /// off.
    pub(super) movers: &'a BTreeMap<usize, Vec<(usize, f64)>>,
}

/// The units it takes to look at every point and read every curve once.
pub(super) fn first_reading(sys: &WireSystem) -> f64 {
    let n = sys.points.len();
    let read = |w: &WireCurve| {
        let slots = w.slots();
        if slots.end <= n { slots.len() } else { 0 }
    };
    n as f64 + sys.curves.iter().map(|w| read(w) as f64).sum::<f64>()
}

/// The points of each class: those of class `c` are `points[starts[c]..starts[c + 1]]`.
struct Members {
    starts: Vec<usize>,
    points: Vec<usize>,
}

impl Members {
    fn of(class: &[usize]) -> Self {
        let mut starts = vec![0; class.len() + 1];
        for c in class {
            if let Some(n) = starts.get_mut(c + 1) {
                *n += 1;
            }
        }
        let mut sum = 0;
        for n in &mut starts {
            sum += *n;
            *n = sum;
        }
        let mut points: Vec<usize> = (0..class.len()).collect();
        points.sort_by_key(|s| class.get(*s));
        Self { starts, points }
    }

    fn get(&self, c: usize) -> &[usize] {
        let at = |c: usize| self.starts.get(c).copied().unwrap_or(0);
        self.points.get(at(c)..at(c + 1)).unwrap_or(&[])
    }
}

/// The curves by the points they run through. It is as large as the list of curves, however
/// much they overlap.
struct Runs {
    /// First point and index of each curve that has points, by first point.
    curves: Vec<(usize, usize)>,
    /// The furthest end below each node of a binary tree over `curves`, whose root is node 1.
    ends: Vec<usize>,
}

impl Runs {
    fn of(sys: &WireSystem) -> Self {
        let n = sys.points.len();
        let mut runs: Vec<(usize, usize, usize)> = (sys.curves.iter().enumerate())
            .map(|(i, w)| (w.slots(), i))
            .filter(|(slots, _)| !slots.is_empty() && slots.end <= n)
            .map(|(slots, i)| (slots.start, i, slots.end))
            .collect();
        runs.sort_unstable();
        let leaves = runs.len().next_power_of_two();
        let mut ends = vec![0; 2 * leaves];
        for (at, (_, _, end)) in ends.iter_mut().skip(leaves).zip(&runs) {
            *at = *end;
        }
        for k in (1..leaves).rev() {
            let below = |k: usize| ends.get(k).copied().unwrap_or(0);
            let end = below(2 * k).max(below(2 * k + 1));
            if let Some(at) = ends.get_mut(k) {
                *at = end;
            }
        }
        let curves = runs.into_iter().map(|(first, i, _)| (first, i)).collect();
        Self { curves, ends }
    }

    /// Adds to `out` the curves through point `s` that `seen` doesn't have yet.
    fn through(
        &self,
        s: usize,
        seen: &mut [bool],
        out: &mut Vec<usize>,
        meter: &mut Meter<'_>,
    ) -> Result<(), Short> {
        let leaves = self.ends.len() / 2;
        let started = self.curves.partition_point(|(first, _)| *first <= s);
        // A node, with the first curve and the number of curves below it.
        let mut todo = vec![(1, 0, leaves)];
        while let Some((node, from, len)) = todo.pop() {
            meter.pay(1)?;
            if from >= started || self.ends.get(node).is_none_or(|end| *end <= s) {
                continue;
            }
            if len > 1 {
                let half = len / 2;
                todo.push((2 * node + 1, from + half, half));
                todo.push((2 * node, from, half));
            } else if let Some((_, i)) = self.curves.get(from)
                && let Some(seen) = seen.get_mut(*i)
                && !*seen
            {
                *seen = true;
                out.push(*i);
            }
        }
        Ok(())
    }
}

/// A curve that several causes broke. Two points stand for all of them, moved by different
/// causes: what is behind them has gone back, or is of the first one's cause.
#[derive(Clone, Copy)]
struct Waiting {
    /// Only points off by more than [`ACCEPT`] are looked at.
    far: bool,
    one: usize,
    other: usize,
    /// Whether a point of it has gone back since it was read.
    changed: bool,
}

/// The points as they are placed, and the curves judged on them.
struct Placing<'a> {
    sys: &'a WireSystem,
    classes: &'a Classes<'a>,
    placed: Vec<Point3>,
    waiting: BTreeMap<usize, Waiting>,
    /// The classes that go back next.
    at_fault: BTreeSet<usize>,
    /// The curves those are for, to be read whole again.
    broken: Vec<usize>,
}

impl Placing<'_> {
    fn class(&self, s: usize) -> usize {
        self.classes.of.get(s).copied().unwrap_or(s)
    }

    /// What class `c` goes back with: the classes of one group are one cause.
    fn cause(&self, c: usize) -> (bool, usize) {
        match self.classes.group_of.get(&c) {
            Some(group) => (true, *group),
            None => (false, c),
        }
    }

    /// Whether point `s` is moved, and its class not given up.
    fn is_moved(&self, s: usize, far: bool, rolled: &Rollback) -> bool {
        match (self.placed.get(s), self.sys.points.get(s)) {
            (Some(to), Some(at)) => {
                to != at && (!far || off(*to, *at) > ACCEPT) && !rolled.is_back(self.class(s))
            }
            _ => false,
        }
    }

    /// The first moved point of `slots` that is not of the cause `but`.
    fn mover(
        &self,
        slots: core::ops::Range<usize>,
        far: bool,
        but: Option<(bool, usize)>,
        rolled: &Rollback,
        meter: &mut Meter<'_>,
    ) -> Result<Option<usize>, Short> {
        for s in slots {
            meter.pay(1)?;
            if self.is_moved(s, far, rolled) && Some(self.cause(self.class(s))) != but {
                return Ok(Some(s));
            }
        }
        Ok(None)
    }

    /// Blames all that moved curve `i`, or all that moved it by more than [`ACCEPT`].
    fn blame(
        &mut self,
        i: usize,
        far: bool,
        rolled: &Rollback,
        meter: &mut Meter<'_>,
    ) -> Result<(), Short> {
        for s in self.sys.curves.get(i).map_or(0..0, WireCurve::slots) {
            meter.pay(1)?;
            if self.is_moved(s, far, rolled) {
                self.at_fault.insert(self.class(s));
            }
        }
        self.broken.push(i);
        Ok(())
    }

    /// Whether curve `w` can be built through its points as placed. It is read in blocks that
    /// share a point.
    fn builds(&self, w: &WireCurve, meter: &mut Meter<'_>) -> Result<bool, Short> {
        let Some(fit) = self.placed.get(w.slots()) else {
            // One that names points that are not there is none.
            return Ok(true);
        };
        if w.shape == CurveShape::Arc {
            meter.pay(3)?;
            return Ok(fit.len() == 3 && rebuilds(w, fit));
        }
        let mut from = 0;
        loop {
            let end = (from + BLOCK + 1).min(fit.len());
            let part = fit.get(from..end).unwrap_or(&[]);
            meter.pay(part.len())?;
            if !rebuilds(w, part) {
                return Ok(false);
            }
            if end == fit.len() {
                return Ok(true);
            }
            from = end - 1;
        }
    }

    /// Reads curve `i` whole. One with a single cause blames it, one with several waits.
    fn judge(&mut self, i: usize, rolled: &Rollback, meter: &mut Meter<'_>) -> Result<(), Short> {
        let Some(w) = self.sys.curves.get(i) else {
            return Ok(());
        };
        if self.builds(w, meter)? {
            return Ok(());
        }
        let slots = w.slots();
        for far in [true, false] {
            let Some(one) = self.mover(slots.clone(), far, None, rolled, meter)? else {
                continue;
            };
            let but = Some(self.cause(self.class(one)));
            let rest = one + 1..slots.end;
            let Some(other) = self.mover(rest, far, but, rolled, meter)? else {
                return self.blame(i, far, rolled, meter);
            };
            let changed = false;
            let waits = Waiting {
                far,
                one,
                other,
                changed,
            };
            self.waiting.insert(i, waits);
            return Ok(());
        }
        Ok(())
    }

    /// Judges curve `i` after the points `gone` went back, some of them its own.
    fn judge_again(
        &mut self,
        i: usize,
        gone: &[usize],
        rolled: &Rollback,
        meter: &mut Meter<'_>,
    ) -> Result<(), Short> {
        let Some(w) = self.sys.curves.get(i) else {
            return Ok(());
        };
        let slots = w.slots();
        if let Some(waits) = self.waiting.remove(&i) {
            let Waiting {
                far, one, other, ..
            } = waits;
            let (one_moved, other_moved) = (
                self.is_moved(one, far, rolled),
                self.is_moved(other, far, rolled),
            );
            let one = match (one_moved, other_moved) {
                (true, _) => Some(one),
                (false, true) => Some(other),
                (false, false) => self.mover(other + 1..slots.end, far, None, rolled, meter)?,
            };
            let other = match one {
                Some(_) if one_moved && other_moved => Some(other),
                Some(one) => {
                    let but = Some(self.cause(self.class(one)));
                    let rest = one.max(other) + 1..slots.end;
                    self.mover(rest, far, but, rolled, meter)?
                }
                None => None,
            };
            if let (Some(one), Some(other)) = (one, other) {
                let changed = true;
                let waits = Waiting {
                    far,
                    one,
                    other,
                    changed,
                };
                self.waiting.insert(i, waits);
                return Ok(());
            }
            return self.judge(i, rolled, meter);
        }
        if w.shape == CurveShape::Arc {
            return self.judge(i, rolled, meter);
        }
        // It stood: only what meets at those points has changed.
        let next = gone.partition_point(|s| *s < slots.start);
        for s in gone.iter().skip(next).take_while(|s| **s < slots.end) {
            meter.pay(3)?;
            let beside = s.saturating_sub(1).max(slots.start)..(s + 2).min(slots.end);
            if !self.placed.get(beside).is_none_or(|fit| rebuilds(w, fit)) {
                return self.judge(i, rolled, meter);
            }
        }
        Ok(())
    }
}

/// Every point where its class goes, but for the classes `rolled` leaves where they were.
///
/// A curve that can no longer be built through its moved points (an arc's points now in a
/// line) goes back to where it was, and so does a point placed out of the space. What moved it
/// fails: the group that solved the point, and the joins and fixes it didn't meet
/// ([`to_blame`]). The rest stay placed. The curves are judged in rounds, all of one round as
/// the points then stand, so their order changes nothing; from the second round on they are
/// those with a point that went back and those still broken.
///
/// Where a curve broke by one cause alone, a group or a class no group solved, that goes back
/// whatever else does. A round with such causes puts back only them: a curve broken by several
/// may stand without one of these. Only where there are none does all that is blamed go back.
///
/// Each point read, and each step of the tables, is paid to `meter` before it is taken. A curve
/// that stood is read again only beside a point that went back, and one that waits only once a
/// single cause of it is left, or no curve has a single one: so long curves are not read whole
/// each round. The tables are as large as the sketch, however much its curves overlap.
///
/// # Errors
///
/// [`Short`] when the meter ends it. What was placed is not judged then: no point of it may be
/// used.
pub(super) fn place(
    sys: &WireSystem,
    classes: &Classes<'_>,
    rolled: &mut Rollback,
    meter: &mut Meter<'_>,
) -> Result<Vec<Point3>, Short> {
    let was = &sys.points;
    let placed: Vec<Point3> = was
        .iter()
        .zip(classes.of)
        .map(|(at, c)| match classes.places.get(c) {
            Some(to) if !rolled.is_back(*c) => *to,
            _ => *at,
        })
        .collect();
    if placed == *was {
        return Ok(placed);
    }
    meter.pay_all(was.len())?;
    // The classes that moved a point to a place out of the space.
    let at_fault: BTreeSet<usize> = (placed.iter().zip(was).zip(classes.of))
        .filter(|((to, at), _)| !in_range(**to) && !same(**to, **at))
        .map(|(_, c)| *c)
        .collect();
    let mut on = Placing {
        sys,
        classes,
        placed,
        waiting: BTreeMap::new(),
        at_fault,
        broken: Vec::new(),
    };
    let mut given_up = rolled.back.len();
    // The curves to read whole, those that a point of went back, and all such points in order.
    let mut whole: Vec<usize> = (0..sys.curves.len()).collect();
    let mut touched: Vec<usize> = Vec::new();
    let mut gone: Vec<usize> = Vec::new();
    let mut tables = None;
    loop {
        for i in whole.drain(..) {
            meter.pay(1)?;
            on.judge(i, rolled, meter)?;
        }
        for i in touched.drain(..) {
            meter.pay(1)?;
            on.judge_again(i, &gone, rolled, meter)?;
        }
        if on.at_fault.is_empty() {
            // No curve has a single cause. Some of those that wait may stand by now.
            meter.pay_all(on.waiting.len())?;
            whole.extend(
                on.waiting
                    .iter()
                    .filter(|(_, w)| w.changed)
                    .map(|(i, _)| *i),
            );
            if !whole.is_empty() {
                on.waiting.retain(|_, w| !w.changed);
                continue;
            }
            for (i, w) in core::mem::take(&mut on.waiting) {
                on.blame(i, w.far, rolled, meter)?;
            }
        }
        if on.at_fault.is_empty() {
            return Ok(on.placed);
        }
        for c in core::mem::take(&mut on.at_fault) {
            let movers = classes.movers.get(&c).map_or(&[][..], Vec::as_slice);
            meter.pay_all(movers.len())?;
            rolled.name(to_blame(movers));
            if let Some(group) = classes.group_of.get(&c) {
                rolled.reject_paid(*group, meter)?;
            }
            rolled.put_back_paid(vec![c], meter)?;
        }
        if tables.is_none() {
            meter.pay_all(was.len())?;
            meter.pay_all(sys.curves.len())?;
            let seen = vec![false; sys.curves.len()];
            tables = Some((Members::of(classes.of), Runs::of(sys), seen));
        }
        let Some((members, runs, seen)) = &mut tables else {
            continue;
        };
        gone.clear();
        for c in rolled.back.iter().skip(given_up) {
            for s in members.get(*c) {
                meter.pay(1)?;
                // A point that stayed changes no curve.
                if let (Some(to), Some(at)) = (on.placed.get_mut(*s), was.get(*s))
                    && !same(*to, *at)
                {
                    *to = *at;
                    gone.push(*s);
                }
            }
        }
        given_up = rolled.back.len();
        gone.sort_unstable();
        whole.append(&mut on.broken);
        for i in &whole {
            if let Some(seen) = seen.get_mut(*i) {
                *seen = true;
            }
        }
        for s in &gone {
            runs.through(*s, seen, &mut touched, meter)?;
        }
        for i in whole.iter().chain(&touched) {
            if let Some(seen) = seen.get_mut(*i) {
                *seen = false;
            }
        }
    }
}

/// Whether a drawn curve can be built again through `fit`: every point in range, neighbouring
/// points apart, an arc's three points on a circle (the pin's rebuild of a moved curve).
fn rebuilds(curve: &WireCurve, fit: &[Point3]) -> bool {
    if fit.iter().any(|p| !in_range(*p)) {
        return false;
    }
    match curve.shape {
        CurveShape::Arc => match fit {
            [a, b, c] => arc_through(*a, *b, *c).is_some(),
            _ => false,
        },
        CurveShape::Through | CurveShape::Control => fit.windows(2).all(|w| match w {
            [a, b] => dist(*a, *b) >= 1e-9,
            _ => true,
        }),
    }
}
