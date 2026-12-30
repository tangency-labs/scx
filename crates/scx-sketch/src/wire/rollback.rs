// Written for solidcorex. Apache-2.0.
//! What a wire solve gives up: the classes of points that go back to where they were, with
//! everything that was held against them.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::vector3d::Point3;

use super::meter::{Meter, Short};
use super::solve::{ACCEPT, MAX_COORD};

/// Constraints that fail as one, with the classes of points that go back when they do: a
/// solved group, or one constraint between fixed points.
#[derive(Default)]
struct Unit {
    ids: Vec<usize>,
    moves: Vec<usize>,
}

/// The classes a solve gives up, and the constraints that failed.
///
/// A class goes back once, and each unit held against it fails then, whichever of them is found
/// first. One that never moved doesn't go back. The work is linear in the units' sizes.
#[derive(Default)]
pub(super) struct Rollback {
    units: Vec<Unit>,
    /// The units held against the place of a class that hasn't gone back.
    readers: BTreeMap<usize, Vec<usize>>,
    /// The classes left where their points were, in the order they went back.
    pub(super) back: Vec<usize>,
    is_back: BTreeSet<usize>,
    /// The classes that are fixed where all their points stand: they have nowhere to go back
    /// to, so what is held against them still holds.
    still: BTreeSet<usize>,
    /// The constraints that failed, each once, in the order they did.
    failing: Vec<usize>,
    named: BTreeSet<usize>,
}

impl Rollback {
    /// Adds the constraints `ids`, which take the classes `moves` back when they fail and are
    /// held against the places of `reads`. They fail at once where one of those is back
    /// already.
    pub(super) fn add(&mut self, ids: Vec<usize>, moves: Vec<usize>, reads: &[usize]) -> usize {
        let unit = self.units.len();
        self.units.push(Unit { ids, moves });
        if reads.iter().any(|c| self.is_back(*c)) {
            self.reject(unit);
        } else {
            for c in reads {
                self.readers.entry(*c).or_default().push(unit);
            }
        }
        unit
    }

    /// Notes the classes of `class` that `fixed` holds where all their points stand in `at`,
    /// but for those given up already: which place two fixes hold such a one at is open.
    pub(super) fn note_still(
        &mut self,
        fixed: &BTreeMap<usize, Point3>,
        class: &[usize],
        at: &[Point3],
    ) {
        if fixed.is_empty() {
            return;
        }
        let moved: BTreeSet<usize> = (class.iter().zip(at))
            .filter(|(c, at)| fixed.get(c).is_some_and(|to| !same(*to, **at)))
            .map(|(c, _)| *c)
            .collect();
        self.still = (fixed.keys().copied())
            .filter(|c| !moved.contains(c) && !self.is_back(*c))
            .collect();
    }

    /// Whether class `c` stays where its points were.
    pub(super) fn is_back(&self, c: usize) -> bool {
        self.is_back.contains(&c)
    }

    /// Names the constraints that failed.
    pub(super) fn name(&mut self, ids: impl IntoIterator<Item = usize>) {
        for id in ids {
            if self.named.insert(id) {
                self.failing.push(id);
            }
        }
    }

    /// Fails `unit`: its constraints are named and its classes go back.
    pub(super) fn reject(&mut self, unit: usize) {
        // Without a limit and a stop there is nothing to end it.
        let _ended = self.reject_paid(unit, &mut Meter::unlimited());
    }

    /// Leaves `classes` where their points were, and fails every unit held against one.
    pub(super) fn put_back(&mut self, classes: Vec<usize>) {
        let _ended = self.put_back_paid(classes, &mut Meter::unlimited());
    }

    /// [`Self::reject`], each constraint and class paid for before it is reached.
    pub(super) fn reject_paid(&mut self, unit: usize, meter: &mut Meter<'_>) -> Result<(), Short> {
        let mut todo = Vec::new();
        self.fail(unit, &mut todo, meter)?;
        self.put_back_paid(todo, meter)
    }

    /// [`Self::put_back`], each constraint and class paid for before it is reached.
    pub(super) fn put_back_paid(
        &mut self,
        classes: Vec<usize>,
        meter: &mut Meter<'_>,
    ) -> Result<(), Short> {
        let mut todo = classes;
        while let Some(c) = todo.pop() {
            meter.pay(1)?;
            if self.still.contains(&c) || !self.is_back.insert(c) {
                continue;
            }
            self.back.push(c);
            for unit in self.readers.remove(&c).unwrap_or_default() {
                self.fail(unit, &mut todo, meter)?;
            }
        }
        Ok(())
    }

    /// Names the constraints of `unit` and adds its classes to `todo`, once.
    fn fail(
        &mut self,
        unit: usize,
        todo: &mut Vec<usize>,
        meter: &mut Meter<'_>,
    ) -> Result<(), Short> {
        meter.pay(1)?;
        if let Some(unit) = self.units.get_mut(unit).map(core::mem::take) {
            meter.pay_all(unit.ids.len().saturating_add(unit.moves.len()))?;
            self.name(unit.ids);
            todo.extend(unit.moves);
        }
        Ok(())
    }

    /// Whether every constraint holds, and those that failed.
    pub(super) fn report(self) -> (bool, Vec<usize>) {
        (
            self.failing.is_empty() && self.back.is_empty(),
            self.failing,
        )
    }
}

/// How far two places are apart along the axis they are farthest along, as a join's residuals
/// have it: without end where one is no number.
pub(super) fn off(a: Point3, b: Point3) -> f64 {
    let d = a - b;
    [d.x, d.y, d.z].iter().fold(0.0, |far: f64, d| {
        if d.is_nan() {
            f64::INFINITY
        } else {
            far.max(d.abs())
        }
    })
}

/// Of what is each off by some distance, what is to blame for a curve that broke or for points
/// held apart: all that is off by more than a constraint may be ([`ACCEPT`]), and everything where
/// nothing is.
pub(super) fn to_blame(by: &[(usize, f64)]) -> impl Iterator<Item = usize> {
    let any = by.iter().any(|(_, off)| *off > ACCEPT);
    by.iter()
        .filter(move |(_, off)| !any || *off > ACCEPT)
        .map(|(what, _)| *what)
}

/// Whether two places are one, also where a coordinate is no number.
pub(super) fn same(a: Point3, b: Point3) -> bool {
    [(a.x, b.x), (a.y, b.y), (a.z, b.z)]
        .iter()
        .all(|(a, b)| a == b || (a.is_nan() && b.is_nan()))
}

/// A position a sketch accepts: finite and within [`MAX_COORD`].
pub(super) fn in_range(p: Point3) -> bool {
    [p.x, p.y, p.z]
        .iter()
        .all(|c| c.is_finite() && c.abs() < MAX_COORD)
}
