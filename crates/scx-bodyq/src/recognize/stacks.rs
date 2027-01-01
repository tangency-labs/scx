// Written for solidcorex. Apache-2.0.
//! [`hole_stacks`]: the bores that line up through two or more touching bodies (research 74
//! §2.3, §33, BW6; the pin's `eval::hole_stacks::stacks`).
//!
//! Two round holes meet when each one's axis sits within `axis_tolerance` of the other's and
//! their extents sit within `touching` of each other along either one's axis: the two readings
//! differ by a hair where the axes lean, and one of them is enough. Each end is let out by what
//! rounding may have done to it, `1e-9` mm at most, so a gap over `touching` by twice that at most
//! may still count. All that is read from the two alone, whatever other holes there are.
//! A stack is every hole that such pairs lead to, so its outermost holes need not meet each
//! other and may lie further apart than either length. It has one layer per body's stretch (a
//! counterbore and its through hole are one layer, of their narrowest opening), and a stack
//! needs two bodies. A slot joins the line of any round hole that runs through it; slots that
//! no round hole runs through stack on the axis through the middle of the length they share.
//!
//! **The two lengths are the caller's** ([`Options`]): how far apart layers may be and how
//! far apart axes may be are the design's, not the kernel's. Everything else is the
//! coincidence of the bodies: two axes are parallel when they part by no more than
//! `axis_tolerance` over the bores' extent, so there is no `1 - 1e-5` on a dot product.
//!
//! **The work is the budget's.** The pin refused past 4,000,000 comparisons and 20,000
//! faces; here each comparison charges one unit of the caller's budget, and running out is
//! [`BodyqError::Exhausted`]. The holes of one direction are looked for in a grid of
//! cells little wider than `axis_tolerance`, so a design of many parallel holes, however shallow,
//! compares neighbours only.
//!
//! **Deterministic.** Bores are visited in `(body, bore)` order, cells in key order, groups
//! in root order; stacks are sorted by their start points.

use std::cmp::Ordering;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use scx_num::budget::{Budget, Stop};
use scx_num::eft::two_sum;
use scx_num::expansion::{self, Expansion};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use scx_base::union_find;
use scx_brep::Brep;

use super::bores::{Bore, Slot, bores, parallel};
use crate::error::{BodyqError, BodyqRefusal};

/// What shapes the stacks.
#[derive(Debug, Clone, PartialEq)]
pub struct Options {
    touching: f64,
    axis_tolerance: f64,
    slots: bool,
    diameters: Vec<(f64, f64)>,
}

impl Options {
    /// The largest gap between the layers of one stack (`touching`, at least 0) and the
    /// largest offset between the axes of two holes that meet (`axis_tolerance`, above 0).
    ///
    /// # Errors
    ///
    /// [`BodyqRefusal::BadOption`] for a length that is not finite, a `touching` below 0 or
    /// an `axis_tolerance` of 0 or less.
    pub fn new(touching: Length, axis_tolerance: Length) -> Result<Self, BodyqError> {
        let (t, a) = (touching.mm(), axis_tolerance.mm());
        if !(t.is_finite() && t >= 0.0) {
            return Err(BodyqError::Refused(BodyqRefusal::BadOption {
                name: "touching",
            }));
        }
        if !(a.is_finite() && a > 0.0) {
            return Err(BodyqError::Refused(BodyqRefusal::BadOption {
                name: "axis_tolerance",
            }));
        }
        Ok(Self {
            touching: t,
            axis_tolerance: a,
            slots: true,
            diameters: Vec::new(),
        })
    }

    /// Whether obround slots count (they do unless set off). [`hole_stacks`] only.
    #[must_use]
    pub fn with_slots(mut self, slots: bool) -> Self {
        self.slots = slots;
        self
    }

    /// Only bores whose diameter (a slot's width) lies in one of these ranges `(min, max)`
    /// count; none given takes every size. [`hole_stacks`] only.
    ///
    /// # Errors
    ///
    /// [`BodyqRefusal::BadOption`] for a range that is not finite or has `min > max`.
    pub fn with_diameters(mut self, ranges: &[(Length, Length)]) -> Result<Self, BodyqError> {
        let mut out = Vec::with_capacity(ranges.len());
        for &(lo, hi) in ranges {
            let (lo, hi) = (lo.mm(), hi.mm());
            if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
                return Err(BodyqError::Refused(BodyqRefusal::BadOption {
                    name: "diameters",
                }));
            }
            out.push((lo, hi));
        }
        self.diameters = out;
        Ok(self)
    }

    fn keeps(&self, b: &Bore) -> bool {
        (self.slots || b.slot.is_none())
            && (self.diameters.is_empty()
                || self
                    .diameters
                    .iter()
                    .any(|&(lo, hi)| b.d >= lo && b.d <= hi))
    }
}

/// The hole stacks among `bodies`: every set of coaxial bores through two or more touching
/// bodies, and the bores in none. Each body's [`bores`] are read first; a slot with
/// `with_slots(false)` and a bore outside every diameter range count as not there. The
/// indices in the answer are into the bores each body kept, in [`bores`] order.
///
/// Which holes meet, and that a stack is all the holes such pairs lead to: [`stack_bores`].
///
/// One unit of `budget` per face read and per comparison made.
///
/// # Errors
///
/// As [`bores`] and [`stack_bores`].
pub fn hole_stacks(
    bodies: &[&Brep],
    o: &Options,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Stacks, BodyqError> {
    let mut all: Vec<Vec<Bore>> = Vec::with_capacity(bodies.len());
    for b in bodies {
        let mut kept = bores(b, budget, stop)?;
        kept.retain(|x| o.keeps(x));
        all.push(kept);
    }
    let slices: Vec<&[Bore]> = all.iter().map(Vec::as_slice).collect();
    stack_bores(&slices, o, budget, stop)
}

/// One layer of a stack: the bores of one body that run together.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Layer {
    /// The body, by its index into the `bodies` given.
    pub body: usize,
    /// The layer's narrowest bore, by its index into that body's bores.
    pub bore: usize,
    /// The layer's narrowest diameter.
    pub d: f64,
    /// The extent from the stack's start.
    pub t: [f64; 2],
    /// The narrowest bore's slot shape.
    pub slot: Option<Slot>,
}

/// Bores that line up through two or more touching bodies.
#[derive(Debug, Clone, PartialEq)]
pub struct Stack {
    /// Unit, from the start into the stack.
    pub axis: UnitVec3,
    /// The point on the axis the first layer starts at.
    pub start: Point3,
    /// The clamped thickness.
    pub grip: f64,
    /// The point on the axis the last layer ends at.
    pub end: Point3,
    /// The stack's layers, from its start along `axis`.
    pub layers: Vec<Layer>,
}

/// A bore in no stack, oriented the stack's way round: the largest component of `axis`
/// negative, `at` its entry point and `depth` its wall's extent.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Lone {
    /// The body, by its index into the `bodies` given.
    pub body: usize,
    /// The bore, by its index into that body's bores.
    pub bore: usize,
    /// The bore's entry point.
    pub at: Point3,
    /// Unit axis, from the entry point into the bore.
    pub axis: UnitVec3,
    /// The bore's diameter.
    pub d: f64,
    /// The wall's extent.
    pub depth: f64,
    /// The slot's shape.
    pub slot: Option<Slot>,
}

/// The stacks among bodies' bores, and the bores in none.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Stacks {
    /// The stacks, ordered by their start points.
    pub stacks: Vec<Stack>,
    /// The bores in no stack.
    pub lone: Vec<Lone>,
}

/// One line of holes: its axis and a point on it, and the bores that sit on it.
struct Line {
    point: Vec3,
    axis: Vec3,
    /// The bores that hang together, each run by itself.
    runs: Vec<Vec<usize>>,
}

/// A bore's reference: body and index.
type Ref = (usize, usize);

/// What a pass charges and polls.
struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    n: u64,
}

/// How many bores or places a pass reads for one unit.
const BLOCK: usize = 64;

/// How many places a median is taken of, at most, evenly through all.
const SAMPLE: usize = 1024;

impl Meter<'_> {
    /// Pays for one unit before it is done, and polls at the first and at every 64th: a unit is
    /// at most the 27 buckets of one width.
    fn tick(&mut self) -> Result<(), BodyqError> {
        self.budget.charge(1)?;
        if self.n.is_multiple_of(64) {
            self.stop.check()?;
        }
        self.n += 1;
        Ok(())
    }

    /// Pays for the `n`th item of a pass before it is read, a unit at the first of every `block`,
    /// and polls there.
    fn read(&mut self, n: &mut usize, block: usize) -> Result<(), BodyqError> {
        if n.is_multiple_of(block) {
            self.budget.charge(1)?;
            self.stop.check()?;
        }
        *n += 1;
        Ok(())
    }

    /// Pays for one comparison in exact numbers, which is the work of about 16 units.
    fn exact(&mut self) -> Result<(), BodyqError> {
        self.budget.charge(16)?;
        Ok(self.stop.check()?)
    }
}

/// The bores of all bodies, one after another, and which of them are round.
#[derive(Default)]
struct Gathered {
    refs: Vec<Ref>,
    /// Each bore a set of its own, for the lines.
    parent: Vec<usize>,
    /// Each bore a set of its own, for those of a line that hang together.
    runs: Vec<usize>,
    rounds: Vec<usize>,
    slots: Vec<usize>,
    /// The round bores' points that are numbers.
    points: Vec<Vec3>,
}

impl Gathered {
    /// A body is read as a bore is: many may have none.
    fn read(&mut self, bodies: &[&[Bore]], meter: &mut Meter<'_>) -> Result<(), BodyqError> {
        let mut n = 0;
        for (body, bores) in bodies.iter().enumerate() {
            meter.read(&mut n, BLOCK)?;
            for (index, b) in bores.iter().enumerate() {
                meter.read(&mut n, BLOCK)?;
                let r = self.refs.len();
                self.refs.push((body, index));
                self.parent.push(r);
                self.runs.push(r);
                if b.slot.is_some() {
                    self.slots.push(r);
                    continue;
                }
                self.rounds.push(r);
                let point = b.point.to_vec();
                if point.is_finite() {
                    self.points.push(point);
                }
            }
        }
        Ok(())
    }
}

/// The stacks among `bodies`' bores (each body's, from [`bores`](super::bores)), and the bores
/// in none.
///
/// Two round holes meet when each one's axis is within the axis tolerance of the other's and their
/// extents, read along either one's axis, are within `touching` of each other, with each end let
/// out by at most `1e-9` mm for rounding. A stack is every hole that such pairs lead to: its
/// outermost ones need not meet each other.
///
/// # Errors
///
/// [`BodyqError::Exhausted`] when the comparisons outrun `budget`, [`BodyqError::Cancelled`]
/// when `stop` is set.
pub fn stack_bores(
    bodies: &[&[Bore]],
    o: &Options,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Stacks, BodyqError> {
    stop.check()?;
    let mut meter = Meter { budget, stop, n: 0 };
    let mut gathered = Gathered::default();
    gathered.read(bodies, &mut meter)?;
    let Gathered {
        refs,
        mut parent,
        mut runs,
        rounds,
        slots,
        points,
    } = gathered;
    let bore = |r: usize| -> Option<&Bore> {
        refs.get(r)
            .and_then(|&(b, i)| bodies.get(b).and_then(|bs| bs.get(i)))
    };
    // Round holes join through their lines' feet ([`Lines`]), one direction with another, and only
    // those that may be on one line are compared, exactly. A line too far out for a foot is
    // compared with every other.
    let centre = middle(&points, &mut meter)?;
    let mut near: Vec<(usize, &Bore)> = Vec::new();
    let mut footless: Vec<usize> = Vec::new();
    for &r in &rounds {
        meter.tick()?;
        let Some(b) = bore(r).filter(|b| finite(b)) else {
            continue;
        };
        if has_foot(b, centre, o.axis_tolerance) {
            near.push((r, b));
        } else {
            footless.push(r);
        }
    }
    let on_one_line = |i: usize, j: usize, meter: &mut Meter<'_>| -> Result<bool, BodyqError> {
        // two that lie further apart than the largest number have no place on one line to give
        let far = |a: &Bore, b: &Bore| !(a.point - b.point).is_finite();
        let Some((a, b)) = bore(i).zip(bore(j)) else {
            return Ok(false);
        };
        if !finite(a) || !finite(b) || far(a, b) {
            return Ok(false);
        }
        if let Some(one) = one_line_rounded(a, b, o.axis_tolerance) {
            return Ok(one);
        }
        meter.exact()?;
        Ok(one_line_exact(a, b, o.axis_tolerance))
    };
    // `parent` holds the lines of round holes, `runs` those of a line that hang together: a pair is
    // joined there by what the two are and nothing else, so another hole, the order or the way
    // round an axis is given adds no pair and takes none away. The frames only find the pairs.
    let mut compare = |i: usize, j: usize, meter: &mut Meter<'_>| -> Result<(), BodyqError> {
        if union_find::root(&mut runs, i) == union_find::root(&mut runs, j)
            || !on_one_line(i, j, meter)?
        {
            return Ok(());
        }
        union_find::join(&mut parent, i, j);
        if let Some((a, b)) = bore(i).zip(bore(j))
            && touches(a, b, o.touching, meter)?
        {
            union_find::join(&mut runs, i, j);
        }
        Ok(())
    };
    let mut lines = Lines::of(&near, centre, o.axis_tolerance, &mut meter)?;
    for (few, many) in std::mem::take(&mut lines.pairs) {
        for at in 0..lines.ways.get(few).map_or(0, |w| w.members.len()) {
            let Some((i, mut met)) = lines.met(few, at, many, &mut meter)? else {
                continue;
            };
            while let Some(j) = met.next(&mut meter)? {
                // each pair of one direction once
                if few == many && j <= i {
                    continue;
                }
                meter.tick()?;
                compare(i, j, &mut meter)?;
            }
        }
    }
    for &i in &footless {
        for &j in &rounds {
            meter.tick()?;
            if i != j {
                compare(i, j, &mut meter)?;
            }
        }
    }
    // Each line of round holes, and the slots its axis runs through.
    let mut threaded = vec![false; refs.len()];
    let mut lines: Vec<Line> = Vec::new();
    for members in union_find::groups(&mut parent, rounds.iter().map(|&i| (i, i))) {
        let Some(first) = members.first().and_then(|&i| bore(i)) else {
            continue;
        };
        let (p, axis) = (first.point.to_vec(), canonical(*first.axis));
        let mut members = members;
        // The runs again, by place among the members: a slot may be on two lines and hold together
        // what it meets on each.
        let mut held: Vec<usize> = Vec::with_capacity(members.len());
        let mut first_of: BTreeMap<usize, usize> = BTreeMap::new();
        for (k, &m) in members.iter().enumerate() {
            let root = union_find::root(&mut runs, m);
            held.push(*first_of.entry(root).or_insert(k));
        }
        for &s in &slots {
            meter.tick()?;
            if let Some(sl) = bore(s)
                && parallel(*sl.axis, axis, reach(sl), o.axis_tolerance)
                && offset(p, axis, sl) <= o.axis_tolerance
            {
                // The slot joins the line only where a round bore could actually run with
                // it: a bore far along the axis never reaches the slot's stretch.
                let own = members.len();
                held.push(own);
                let mut near = false;
                for (k, &m) in members.iter().enumerate() {
                    meter.tick()?;
                    if union_find::root(&mut held, k) != union_find::root(&mut held, own)
                        && let Some(b) = bore(m)
                        && touches(sl, b, o.touching, &mut meter)?
                    {
                        near = true;
                        union_find::join(&mut held, k, own);
                    }
                }
                if near {
                    members.push(s);
                    if let Some(x) = threaded.get_mut(s) {
                        *x = true;
                    }
                } else {
                    held.pop();
                }
            }
        }
        let runs = union_find::groups(&mut held, members.into_iter().enumerate());
        lines.push(Line {
            point: p,
            axis,
            runs,
        });
    }
    // Slots that no round hole runs through, on one centre line: the axis through the middle
    // of the length they share.
    let free: Vec<usize> = slots
        .iter()
        .copied()
        .filter(|&s| !threaded.get(s).copied().unwrap_or(true))
        .collect();
    for (k, &i) in free.iter().enumerate() {
        for &j in free.iter().skip(k + 1) {
            meter.tick()?;
            if let (Some(a), Some(b)) = (bore(i), bore(j))
                && same_slot_line(a, b, o.axis_tolerance)
            {
                union_find::join(&mut parent, i, j);
            }
        }
    }
    for members in union_find::groups(&mut parent, free.iter().map(|&i| (i, i))) {
        let Some(first) = members.first().and_then(|&i| bore(i)) else {
            continue;
        };
        let Some(sa) = first.slot else { continue };
        // A chain of slots can run past the end of where it began (slots centred at 0, 5,
        // 10 and 15 mm): every pair meets its neighbour, but no one axis runs through all.
        // Cut the chain into runs that share a centre interval, earliest first, and run
        // each run's axis through the middle of what it shares.
        let mut spans: Vec<(f64, f64, usize)> = members
            .iter()
            .filter_map(|&i| bore(i).map(|h| (i, h)))
            .filter_map(|(i, h)| {
                let s = h.slot?;
                let c = (h.point - first.point).dot(*sa.along);
                let half = ((s.length - h.d) / 2.0).max(0.0);
                Some((c, half, i))
            })
            .collect();
        spans.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.2.cmp(&b.2)));
        let mut run: Vec<usize> = Vec::new();
        let mut lo = f64::NEG_INFINITY;
        let mut hi = f64::INFINITY;
        for (c, half, i) in spans {
            if lo.max(c - half) > hi.min(c + half) && !run.is_empty() {
                let mid = lo / 2.0 + hi / 2.0;
                let point = first.point.to_vec() + *sa.along * mid;
                let axis = canonical(*first.axis);
                let runs = slot_runs(
                    &std::mem::take(&mut run),
                    &bore,
                    (point, axis),
                    o,
                    &mut meter,
                )?;
                lines.push(Line { point, axis, runs });
                lo = f64::NEG_INFINITY;
                hi = f64::INFINITY;
            }
            run.push(i);
            lo = lo.max(c - half);
            hi = hi.min(c + half);
        }
        if !run.is_empty() {
            let mid = lo / 2.0 + hi / 2.0;
            let point = first.point.to_vec() + *sa.along * mid;
            let axis = canonical(*first.axis);
            let runs = slot_runs(&run, &bore, (point, axis), o, &mut meter)?;
            lines.push(Line { point, axis, runs });
        }
    }
    // Each run, one layer per body's stretch: a clevis around its lug gives two layers of one body.
    let mut in_stack = vec![false; refs.len()];
    let mut out = Vec::new();
    for line in &lines {
        for run in line.runs.iter().filter(|run| run.len() > 1) {
            // The layers are in the order of their ends along the least of the run's own round
            // holes, and go the line's own way.
            let rounds = run
                .iter()
                .filter_map(|&m| bore(m).filter(|b| b.slot.is_none()));
            let least = rounds.map(|b| (place(b), b)).min_by(|(a, _), (b, _)| {
                let by = a.iter().zip(b).map(|(a, b)| a.total_cmp(b));
                by.fold(Ordering::Equal, Ordering::then)
            });
            let (from, way) = least.map_or((line.point, line.axis), |(_, l)| {
                (l.point.to_vec(), canonical(*l.axis))
            });
            let mut pieces: Vec<Laid> = Vec::with_capacity(run.len());
            for &m in run {
                let Some(h) = bore(m) else { continue };
                let [first, last] = ends(h, from, way, &mut meter)?;
                pieces.push(if way.dot(line.axis) < 0.0 {
                    ([last.turned(), first.turned()], m)
                } else {
                    ([first, last], m)
                });
            }
            pieces.sort_by(in_order);
            let extents = pieces.iter().filter_map(|&(_, m)| {
                let (t0, t1) = extent(bore(m)?, line.point, line.axis);
                Some((t0, t1, m))
            });
            let run: Vec<(f64, f64, usize)> = extents.collect();
            let mut layers: Vec<(Layer, Vec<usize>)> = Vec::new();
            for (t0, t1, m) in &run {
                let (Some(h), Some(&(body, bi))) = (bore(*m), refs.get(*m)) else {
                    continue;
                };
                let layer = Layer {
                    body,
                    bore: bi,
                    d: h.d,
                    t: [*t0, *t1],
                    slot: h.slot,
                };
                match layers.last_mut() {
                    Some((l, ids)) if l.body == body => {
                        l.t[0] = l.t[0].min(layer.t[0]);
                        l.t[1] = l.t[1].max(layer.t[1]);
                        if layer.d < l.d {
                            l.d = layer.d;
                            l.slot = layer.slot;
                            l.bore = layer.bore;
                        }
                        ids.push(*m);
                    }
                    _ => layers.push((layer, vec![*m])),
                }
            }
            let distinct: BTreeSet<usize> = layers.iter().map(|(l, _)| l.body).collect();
            if distinct.len() < 2 {
                continue;
            }
            let t_start = layers
                .iter()
                .map(|(l, _)| l.t[0])
                .fold(f64::INFINITY, f64::min);
            let t_end = layers
                .iter()
                .map(|(l, _)| l.t[1])
                .fold(f64::NEG_INFINITY, f64::max);
            for (_, ids) in &layers {
                for i in ids {
                    if let Some(x) = in_stack.get_mut(*i) {
                        *x = true;
                    }
                }
            }
            let layers = layers
                .into_iter()
                .map(|(mut l, _)| {
                    l.t[0] -= t_start;
                    l.t[1] -= t_start;
                    l
                })
                .collect();
            let Some(axis) = line.axis.normalized() else {
                continue;
            };
            out.push(Stack {
                axis,
                start: (line.point + line.axis * t_start).to_point(),
                grip: t_end - t_start,
                end: (line.point + line.axis * t_end).to_point(),
                layers,
            });
        }
    }
    out.sort_by(|a, b| {
        a.start
            .x
            .total_cmp(&b.start.x)
            .then(a.start.y.total_cmp(&b.start.y))
            .then(a.start.z.total_cmp(&b.start.z))
    });
    let lone = (0..refs.len())
        .filter(|i| !in_stack.get(*i).copied().unwrap_or(true))
        .filter_map(|i| {
            let (body, index) = refs.get(i).copied()?;
            let h = bodies.get(body)?.get(index)?;
            // The stack's way round: the largest component negative, so a lone hole reports
            // from its top, and its entry point and depth come with it.
            let axis = canonical(*h.axis);
            let axis = axis.normalized()?;
            let t = if axis.dot(*h.axis) >= 0.0 {
                h.t
            } else {
                [-h.t[1], -h.t[0]]
            };
            Some(Lone {
                body,
                bore: index,
                at: (h.point.to_vec() + *axis * t[0]).to_point(),
                axis,
                d: h.d,
                depth: t[1] - t[0],
                slot: h.slot,
            })
        })
        .collect();
    Ok(Stacks { stacks: out, lone })
}

/// A bore's ends along a line, and which bore it is.
type Laid = ([End; 2], usize);

fn in_order((a, m): &Laid, (b, n): &Laid) -> Ordering {
    let ends = a.iter().zip(b).map(|(a, b)| a.total_cmp(b));
    ends.fold(Ordering::Equal, Ordering::then).then(m.cmp(n))
}

/// The runs of slots on one centre line, along the `frame` they share: a run reaches as far as the
/// furthest of its last ends, and the next slot is of it where it begins no more than `touching`
/// past that.
fn slot_runs<'b>(
    slots: &[usize],
    bore: &impl Fn(usize) -> Option<&'b Bore>,
    frame: (Vec3, Vec3),
    o: &Options,
    meter: &mut Meter<'_>,
) -> Result<Vec<Vec<usize>>, BodyqError> {
    let mut pieces: Vec<Laid> = Vec::with_capacity(slots.len());
    for &m in slots {
        if let Some(h) = bore(m) {
            pieces.push((ends(h, frame.0, frame.1, meter)?, m));
        }
    }
    pieces.sort_by(in_order);
    let mut runs: Vec<Vec<usize>> = Vec::new();
    let mut reach_end: Option<End> = None;
    for ([from, to], m) in pieces {
        match (runs.last_mut(), &mut reach_end) {
            (Some(run), Some(end)) if from.past(end) <= o.touching => {
                run.push(m);
                if end.total_cmp(&to).is_lt() {
                    *end = to;
                }
            }
            _ => {
                runs.push(vec![m]);
                reach_end = Some(to);
            }
        }
    }
    Ok(runs)
}

/// The extent a bore's wall reaches along its axis.
fn reach(h: &Bore) -> f64 {
    h.t[1] - h.t[0]
}

fn axes_parallel(a: &Bore, b: &Bore, tol: f64) -> bool {
    parallel(*a.axis, *b.axis, reach(a).max(reach(b)), tol)
}

/// What the rounding of a cross product or a sum along a line is under, for each unit of the
/// lengths in it: 36 half units in the last place.
const ROUNDING: f64 = 4e-15;

/// Where round bores' lines are looked for: at their feet, their nearest points to the middle of
/// all the bores, one direction at a time.
///
/// Two bores on one line need not be parallel to the last digit, and the feet of lines at a small
/// angle part by that angle times their distance from the middle. How far two may lean by what
/// [`parallel`] allows says little: over a thin plate that is a wide angle, though its holes are
/// all upright. So the bores are gathered in [`Way`]s, of one direction within `slack`. If a bore
/// is on one line with one of a way, its end `p` is within `axis_tolerance` of that one's line, and
/// `p`'s nearest point to the middle along the way's axis is off that one's foot by no more than
/// the tolerance and `slack` times `p`'s distance: only the feet that near are met. Between two
/// ways the bores of the smaller look for those of the larger.
struct Lines<'a> {
    ways: Vec<Way<'a>>,
    /// The ways that may share a line, the one with fewer bores first, and each with itself.
    pairs: Vec<(usize, usize)>,
    centre: Vec3,
    tol: f64,
    slack: f64,
}

/// Bores of about one direction, either way round.
struct Way<'a> {
    axis: Vec3,
    /// The greatest sine that [`parallel`] allows one of them against another bore.
    sine: f64,
    members: Vec<(usize, &'a Bore)>,
    /// The members' feet.
    feet: Near,
}

impl<'a> Lines<'a> {
    /// The finest grain of directions is the one that parts feet by about the tolerance. Where
    /// so many directions differ that comparing them outgrows the bores, a coarser one is taken.
    fn of(
        bores: &[(usize, &'a Bore)],
        centre: Vec3,
        tol: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Self, BodyqError> {
        let from = |&(_, b): &(usize, &Bore)| norm(b.point.to_vec() - centre);
        let usual = median(bores, from, meter)?.unwrap_or(0.0);
        let mut grain = 0.0625;
        while grain * usual > tol && grain > 1e-12 {
            grain *= 0.5;
        }
        loop {
            // in a cell of this grain, about its middle
            let slack = 3.0_f64.sqrt() * grain;
            let ways = Self::ways(bores, centre, tol, grain, meter)?;
            let most = (grain < 0.25).then_some(2 * bores.len());
            if let Some(pairs) = Self::pairs(&ways, grain, slack, most, meter)? {
                return Ok(Self {
                    ways,
                    pairs,
                    centre,
                    tol,
                    slack,
                });
            }
            grain *= 2.0;
        }
    }

    fn ways(
        bores: &[(usize, &'a Bore)],
        centre: Vec3,
        tol: f64,
        grain: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Vec<Way<'a>>, BodyqError> {
        let mut ways: Vec<Way<'a>> = Vec::new();
        let mut by: BTreeMap<[i64; 3], usize> = BTreeMap::new();
        let mut n = 0;
        for &(i, b) in bores {
            meter.read(&mut n, 16)?;
            let own = canonical(*b.axis);
            // An axis of the frame is in the middle of a cell, so noise in it parts nothing.
            let Vec3 { x, y, z } = own * (1.0 / grain);
            let cell = [x, y, z].map(|x| x.round() as i64);
            let at = *by.entry(cell).or_insert_with(|| {
                ways.push(Way {
                    axis: own,
                    sine: 0.0,
                    members: Vec::new(),
                    feet: Near::new(Vec::new(), tol),
                });
                ways.len() - 1
            });
            let Some(way) = ways.get_mut(at) else {
                continue;
            };
            // past a right angle there is no more to part by
            let long = reach(b);
            way.sine = way.sine.max(if long > tol { tol / long } else { 1.0 });
            let foot = across(b.point.to_vec() - centre, *b.axis);
            way.feet.places.push((i, foot));
            way.members.push((i, b));
        }
        Ok(ways)
    }

    /// The pairs of `ways` that may share a line, or `None` where there are more than `most` to
    /// compare.
    fn pairs(
        ways: &[Way<'_>],
        grain: f64,
        slack: f64,
        most: Option<usize>,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Vec<(usize, usize)>>, BodyqError> {
        let mut axes = Near::new(Vec::new(), grain);
        // The way each was last met by: both ways round may meet the same.
        let mut met_by = Vec::new();
        let mut n = 0;
        for (i, w) in ways.iter().enumerate() {
            meter.read(&mut n, BLOCK)?;
            axes.places.push((i, w.axis));
            met_by.push(None);
        }
        let (mut pairs, mut seen) = (Vec::new(), 0);
        for (i, a) in ways.iter().enumerate() {
            pairs.push((i, i));
            // Two unit vectors differ by no more than 1.42 times the sine between their lines.
            let apart = |sine: f64| 1.5 * sine + 2.0 * slack;
            for axis in [a.axis, -a.axis] {
                let mut met = axes.around(axis, apart(a.sine), meter)?;
                while let Some(j) = met.next(meter)? {
                    if j <= i {
                        continue;
                    }
                    let (Some(b), Some(by)) = (ways.get(j), met_by.get_mut(j)) else {
                        continue;
                    };
                    if by.replace(i) == Some(i) {
                        continue;
                    }
                    meter.tick()?;
                    seen += 1;
                    if most.is_some_and(|most| seen > most) {
                        return Ok(None);
                    }
                    let off = norm(a.axis - b.axis).min(norm(a.axis + b.axis));
                    if off <= apart(a.sine.min(b.sine)) {
                        let fewer = a.members.len() <= b.members.len();
                        pairs.push(if fewer { (i, j) } else { (j, i) });
                    }
                }
            }
        }
        Ok(Some(pairs))
    }

    /// The bore at `at` of the way `of`, and those of the way `to` that may be on its line.
    fn met(
        &mut self,
        of: usize,
        at: usize,
        to: usize,
        meter: &mut Meter<'_>,
    ) -> Result<Option<(usize, Met<'_>)>, BodyqError> {
        let Some(&(i, b)) = self.ways.get(of).and_then(|w| w.members.get(at)) else {
            return Ok(None);
        };
        let Some(way) = self.ways.get_mut(to) else {
            return Ok(None);
        };
        // The end's nearest point: the bore's own and how far its axis drifts from the way's by
        // there, apart, so that an end far along the way's axis has none of its length in it.
        let from = b.point.to_vec() - self.centre;
        let end = across(from, way.axis) + across(*b.axis, way.axis) * b.t[0];
        let far = norm(end_of(b, self.centre));
        // the quarter is for the rounding of the feet ([`has_foot`]), the last term for the end's
        let within = 1.25 * self.tol
            + self.slack * (far + self.tol)
            + 1e-12 * norm(from)
            + 1e-12 * b.t[0].abs()
            + 1e-12 * norm(self.centre);
        let met = way.feet.around(end, within, meter)?;
        Ok(Some((i, met)))
    }
}

/// Places by the buckets they fall in, of the widths asked for: `unit` times powers of two.
struct Near {
    places: Vec<(usize, Vec3)>,
    unit: f64,
    by_width: BTreeMap<u32, BTreeMap<[i64; 3], Vec<usize>>>,
}

impl Near {
    fn new(places: Vec<(usize, Vec3)>, unit: f64) -> Self {
        Self {
            places,
            unit,
            by_width: BTreeMap::new(),
        }
    }

    /// Those in the buckets around `at` that hold every place within `reach` of it, to be read one
    /// by one. A width is paid for when it is first asked for, a unit for every 16 places.
    fn around(
        &mut self,
        at: Vec3,
        reach: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Met<'_>, BodyqError> {
        let (mut width, mut level) = (self.unit, 0);
        while width < reach {
            width *= 2.0;
            level += 1;
        }
        let cell = |v: Vec3| [v.x, v.y, v.z].map(|x| bucket(x, width));
        let buckets = match self.by_width.entry(level) {
            Entry::Occupied(e) => e.into_mut(),
            Entry::Vacant(e) => {
                let mut buckets: BTreeMap<[i64; 3], Vec<usize>> = BTreeMap::new();
                let mut n = 0;
                for &(i, v) in &self.places {
                    meter.read(&mut n, 16)?;
                    buckets.entry(cell(v)).or_default().push(i);
                }
                e.insert(buckets)
            }
        };
        meter.tick()?;
        Ok(Met {
            at: cell(at),
            buckets,
            neighbours: 0..27,
            members: [].iter(),
            read: 1,
        })
    }
}

/// The members of a bucket and its neighbours, read and paid for as they are asked for, whatever
/// the caller does with them.
struct Met<'n> {
    at: [i64; 3],
    buckets: &'n BTreeMap<[i64; 3], Vec<usize>>,
    neighbours: Range<i64>,
    members: std::slice::Iter<'n, usize>,
    /// The members read, and one for the look at the buckets: its unit pays for the first block.
    read: usize,
}

impl Met<'_> {
    fn next(&mut self, meter: &mut Meter<'_>) -> Result<Option<usize>, BodyqError> {
        loop {
            if !self.members.as_slice().is_empty() {
                meter.read(&mut self.read, BLOCK)?;
                return Ok(self.members.next().copied());
            }
            let Some(k) = self.neighbours.next() else {
                return Ok(None);
            };
            if let Some(bucket) = neighbour(self.at, k).and_then(|c| self.buckets.get(&c)) {
                self.members = bucket.iter();
            }
        }
    }
}

/// What of `v` is square to the unit `axis`. The part along it cancels within each product, so a
/// `v` along the axis has none, however long it is.
fn across(v: Vec3, axis: Vec3) -> Vec3 {
    axis.cross(v.cross(axis))
}

/// The end of a bore its extent starts at, from `centre`.
fn end_of(b: &Bore, centre: Vec3) -> Vec3 {
    b.point.to_vec() - centre + *b.axis * b.t[0]
}

/// Whether a bore's line is near enough to `centre` to work out its foot to a quarter of `tol`
/// ([`across`] rounds by less than [`ROUNDING`] of the distance), and its end is a number.
fn has_foot(b: &Bore, centre: Vec3, tol: f64) -> bool {
    norm(b.point.to_vec() - centre) * ROUNDING <= 0.25 * tol
        && norm(end_of(b, centre)) <= 0.25 * f64::MAX
}

/// The length of `v`, also where its square is past the largest number.
fn norm(v: Vec3) -> f64 {
    fmath::hypot(fmath::hypot(v.x, v.y), v.z)
}

/// The middle of the bores' `points`, the median of each coordinate; the origin where there
/// is none. A few bores far from the rest leave it among the rest, whose drifts then stay small
/// (the middle of their box would be drawn half way to the farthest).
fn middle(points: &[Vec3], meter: &mut Meter<'_>) -> Result<Vec3, BodyqError> {
    Ok(Vec3::new(
        median(points, |p| p.x, meter)?.unwrap_or(0.0),
        median(points, |p| p.y, meter)?.unwrap_or(0.0),
        median(points, |p| p.z, meter)?.unwrap_or(0.0),
    ))
}

/// The median of `of` over `all`, or over [`SAMPLE`] of them at most: it only says where most lie
/// and how far apart, and decides the work and no answer.
fn median<T>(
    all: &[T],
    of: impl Fn(&T) -> f64,
    meter: &mut Meter<'_>,
) -> Result<Option<f64>, BodyqError> {
    let step = all.len().div_ceil(SAMPLE).max(1);
    let (mut some, mut n) = (Vec::new(), 0);
    for x in all.iter().step_by(step) {
        meter.read(&mut n, BLOCK)?;
        some.push(of(x));
    }
    let half = some.len() / 2;
    Ok((half < some.len()).then(|| *some.select_nth_unstable_by(half, f64::total_cmp).1))
}

/// Whether a bore's place and extent are numbers: one that has none is on no line.
fn finite(b: &Bore) -> bool {
    b.point.to_vec().is_finite() && b.t.iter().all(|t| t.is_finite())
}

/// The `k`th of the 27 that are a bucket and its neighbours. One far enough out to saturate has no
/// representable neighbour past the edge, and none is named.
fn neighbour([x, y, z]: [i64; 3], k: i64) -> Option<[i64; 3]> {
    Some([
        x.checked_add(k / 9 - 1)?,
        y.checked_add(k / 3 % 3 - 1)?,
        z.checked_add(k % 3 - 1)?,
    ])
}

/// The bucket a coordinate falls in. The cast saturates, so a coordinate beyond any bucket
/// only collides with the other coordinates out there, which the exact tests then reject.
fn bucket(x: f64, cell: f64) -> i64 {
    (x / cell).floor() as i64
}

/// The distance, across `axis`, from the axis line through `p` to a bore's centre line (a
/// point for a round hole, a segment for a slot).
fn offset(p: Vec3, axis: Vec3, h: &Bore) -> f64 {
    let flat = |v: Vec3| v - axis * v.dot(axis);
    let w = flat(h.point.to_vec() - p);
    match h.slot {
        None => w.length(),
        Some(s) => {
            let half = ((s.length - h.d) / 2.0).max(0.0);
            let along = w.dot(*s.along).clamp(-half, half);
            (w - *s.along * along).length()
        }
    }
}

/// A bore's extent along `axis`, measured from `p`: its own extent, turned round when its
/// axis points the other way.
fn extent(h: &Bore, p: Vec3, axis: Vec3) -> (f64, f64) {
    let base = (h.point.to_vec() - p).dot(axis);
    let d = h.axis.dot(axis);
    // A bore's ends land on the line at its own axial step times how much of its axis points
    // along the line's, either way round.
    let (t0, t1) = (h.t[0] * d.abs(), h.t[1] * d.abs());
    if d >= 0.0 {
        (base + t0, base + t1)
    } else {
        (base - t1, base - t0)
    }
}

/// An end of a bore along a line, `at + rest`, so that a length far along the line keeps its part
/// past the last digit.
#[derive(Clone, Copy)]
struct End {
    at: f64,
    /// Less than the last digit of `at`, so that ends are in the order of `at`, then of this.
    rest: f64,
}

impl End {
    /// The most an end is let out by.
    const OFF: f64 = 1e-9;

    fn new(at: f64, rest: f64) -> Self {
        let (sum, left) = two_sum(at, rest);
        if left.is_finite() {
            Self {
                at: sum,
                rest: left,
            }
        } else {
            Self { at, rest: 0.0 }
        }
    }

    fn total_cmp(&self, o: &Self) -> Ordering {
        self.at.total_cmp(&o.at).then(self.rest.total_cmp(&o.rest))
    }

    /// How far this end is past `before`.
    fn past(&self, before: &Self) -> f64 {
        (self.at - before.at) + (self.rest - before.rest)
    }

    /// The end as it lies along the line the other way.
    fn turned(self) -> Self {
        Self {
            at: -self.at,
            rest: -self.rest,
        }
    }
}

/// The [`extent`] of a bore along `axis`, measured from `p`, each end let out by what the bore's
/// own coordinates may be off by, as decimals are: a few last places of them, wherever `p` is, and
/// never more than [`End::OFF`]. Being in the ends, it is in their order too, and which of two bores with one
/// extent comes first decides nothing. Where rounding would tell by more than that, an end is
/// worked out exactly and rounded once, into two numbers.
///
/// Turning `axis` round, or `h`, gives the same two ends to the bit, each negated and in the other's
/// place where `axis` is turned.
fn ends(h: &Bore, p: Vec3, axis: Vec3, meter: &mut Meter<'_>) -> Result<[End; 2], BodyqError> {
    let deep = h.t[0].abs().max(h.t[1].abs());
    let off = (1e-15 * (norm(h.point.to_vec()) + deep)).min(End::OFF);
    let rounding = 1e-15 * (norm(h.point.to_vec() - p) + deep);
    if rounding <= End::OFF || !finite(h) || !p.is_finite() {
        let (t0, t1) = extent(h, p, axis);
        return Ok([End::new(t0, -off), End::new(t1, off)]);
    }
    meter.exact()?;
    let along = expansion::vec3(axis);
    let base = expansion::dot3(&expansion::difference3(h.point, p.to_point()), &along);
    let share = expansion::dot3(&expansion::vec3(*h.axis), &along);
    let end = |t: f64, off: f64| {
        let exact = base
            .add(&share.mul(&Expansion::of(t)))
            .add(&Expansion::of(off));
        let one = Expansion::of(1.0);
        let at = exact.quotient(&one);
        if at.is_finite() {
            End::new(at, exact.sub(&Expansion::of(at)).quotient(&one))
        } else {
            End { at, rest: 0.0 }
        }
    };
    let [t0, t1] = if share.sign() < 0 {
        [h.t[1], h.t[0]]
    } else {
        h.t
    };
    Ok([end(t0, -off), end(t1, off)])
}

/// Whether the extents of two bores on one line sit within `touching` of each other, measured from
/// either one's point along its axis: two that lean part by a little more along the one than along
/// the other, and the nearer counts. The points, axes and allowances are the two bores' own, and
/// which is named first or turned round changes none of them.
fn touches(a: &Bore, b: &Bore, touching: f64, meter: &mut Meter<'_>) -> Result<bool, BodyqError> {
    for (own, other) in [(a, b), (b, a)] {
        let (p, axis) = (own.point.to_vec(), *own.axis);
        // Rounded, where the gap clears `touching` by more than its rounding and what the ends may
        // be let out by.
        let (from, to) = extent(own, p, axis);
        let (other_from, other_to) = extent(other, p, axis);
        let gap = (other_from - to).max(from - other_to);
        let Vec3 { x, y, z } = other.point.to_vec() - p;
        let size = [
            x, y, z, own.t[0], own.t[1], other.t[0], other.t[1], touching,
        ];
        let doubt = 3.0 * End::OFF + ROUNDING * size.iter().map(|x| x.abs()).sum::<f64>();
        if gap + doubt <= touching {
            return Ok(true);
        }
        if gap - doubt > touching {
            continue;
        }
        let [from, to] = ends(own, p, axis, meter)?;
        let [other_from, other_to] = ends(other, p, axis, meter)?;
        if other_from.past(&to) <= touching && from.past(&other_to) <= touching {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A round bore's place, in numbers to order bores by: the same whichever way round its axis is
/// given, and whatever the signs of its zeros.
fn place(b: &Bore) -> [f64; 8] {
    let (p, a) = (b.point, canonical(*b.axis));
    let [t0, t1] = if a.dot(*b.axis) < 0.0 {
        [-b.t[1], -b.t[0]]
    } else {
        b.t
    };
    [p.x, p.y, p.z, a.x, a.y, a.z, t0, t1].map(|x| x + 0.0)
}

/// Whether two round bores are on one line: their axes part by no more than `tol` over the longer
/// one's extent, and each one's ends are within `tol` of the other's line. Skewed lines drift
/// apart along the axis, so one measurement at a frame origin can read tight while the bores sit
/// apart. Both bores' own ends are measured, so the answer is the same whichever comes first.
///
/// `None` where rounding could decide it, and [`one_line_exact`] has to: far along a slanted line
/// the products whose difference is the distance are rounded by a tenth of a millimetre.
fn one_line_rounded(a: &Bore, b: &Bore, tol: f64) -> Option<bool> {
    // whether `length`, of terms about `size`, is no more than `tol`
    let fits = |length: f64, size: f64| {
        let doubt = ROUNDING * (size + tol);
        let sure = length + doubt <= tol || length - doubt > tol;
        sure.then_some(length <= tol)
    };
    let long = reach(a).max(reach(b));
    let mut doubtful = false;
    match fits(norm(a.axis.cross(*b.axis)) * long, long) {
        Some(false) => return Some(false),
        Some(true) => {}
        None => doubtful = true,
    }
    for (of, line) in [(a, b), (b, a)] {
        // Square to the line each by itself, so that a length along it cancels before the drift
        // is taken `t` times.
        let between = of.point - line.point;
        let offset = between.cross(*line.axis);
        let drift = of.axis.cross(*line.axis);
        for t in of.t {
            match fits(norm(offset + drift * t), norm(between) + t.abs()) {
                Some(false) => return Some(false),
                Some(true) => {}
                None => doubtful = true,
            }
        }
    }
    (!doubtful).then_some(true)
}

/// [`one_line_rounded`]'s question in exact numbers, for bores whose places are numbers.
fn one_line_exact(a: &Bore, b: &Bore, tol: f64) -> bool {
    use expansion::{add3, cross3, difference3, dot3, scale3, vec3};
    let square = |x: &Expansion| x.mul(x);
    // whether |v| is no more than `tol` times the root of `unit`, the square of what stands for 1
    let limit = square(&Expansion::of(tol));
    let fits =
        |v: &expansion::ExactVec3, unit: &Expansion| dot3(v, v).sub(&limit.mul(unit)).sign() <= 0;
    let (u, v) = (vec3(*a.axis), vec3(*b.axis));
    let (uu, vv) = (dot3(&u, &u), dot3(&v, &v));
    let part = cross3(&u, &v);
    let parallel = [a, b].iter().all(|h| {
        let long = Expansion::difference(h.t[1], h.t[0]);
        fits(&scale3(&part, &long), &uu.mul(&vv))
    });
    let near = |of: &Bore, way: &expansion::ExactVec3, line: &Bore, along, unit| {
        let between = difference3(of.point, line.point);
        of.t.iter().all(|&t| {
            let end = add3(&between, &scale3(way, &Expansion::of(t)));
            fits(&cross3(&end, along), unit)
        })
    };
    parallel && near(a, &u, b, &v, &vv) && near(b, &v, a, &u, &uu)
}

/// Two slots on one axis line: parallel, the same way across, one centre line, overlapping.
fn same_slot_line(a: &Bore, b: &Bore, tol: f64) -> bool {
    let (Some(sa), Some(sb)) = (a.slot, b.slot) else {
        return false;
    };
    let across = sa.length.max(sb.length);
    if !axes_parallel(a, b, tol) || !parallel(*sa.along, *sb.along, across, tol) {
        return false;
    }
    let w = b.point.to_vec() - a.point.to_vec();
    let flat = w - *a.axis * w.dot(*a.axis);
    let along = flat.dot(*sa.along);
    let off = (flat - *sa.along * along).length();
    let (ha, hb) = (
        ((sa.length - a.d) / 2.0).max(0.0),
        ((sb.length - b.d) / 2.0).max(0.0),
    );
    off <= tol && along.abs() <= ha + hb + tol
}

/// The stack's way along an axis: the largest component negative (-z for a vertical axis), so
/// a stack of plates lying on the XY plane starts at its top.
fn canonical(a: Vec3) -> Vec3 {
    let big = if a.x.abs() >= a.y.abs() && a.x.abs() >= a.z.abs() {
        a.x
    } else if a.y.abs() >= a.z.abs() {
        a.y
    } else {
        a.z
    };
    if big > 0.0 { -a } else { a }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    fn upright() -> Bore {
        Bore {
            point: Point3::new(0.0, 0.0, 0.0),
            axis: UnitVec3::Z,
            d: 4.0,
            t: [0.0, 5.0],
            slot: None,
        }
    }

    /// The bores are gathered as they are paid for: as many for a grant from many as from few.
    #[test]
    fn a_short_grant_gathers_no_more_of_more_bores() {
        for count in [1000, 2000] {
            let bores = vec![upright(); count];
            for (grant, read) in [(0, 0), (1, 63), (3, 191)] {
                let (mut budget, stop) = (Budget::new(grant), Stop::new());
                let mut meter = Meter {
                    budget: &mut budget,
                    stop: &stop,
                    n: 0,
                };
                let mut all = Gathered::default();
                let got = all.read(&[&bores], &mut meter);
                assert_eq!(got, Err(BodyqError::Exhausted { limit: grant }));
                // the body itself is one of the first 64
                assert_eq!((all.refs.len(), all.parent.len()), (read, read), "{count}");
            }
        }
    }

    /// The members of one crowded bucket that are read before `meter` ends it.
    fn read_until_it_ends(
        crowd: &mut Near,
        budget: &mut Budget,
        stop: &Stop,
        stop_at: usize,
    ) -> (usize, Option<BodyqError>) {
        let mut meter = Meter { budget, stop, n: 1 };
        let mut met = crowd
            .around(Vec3::new(0.0, 0.0, 0.0), 1.0, &mut meter)
            .unwrap();
        let mut read = 0;
        loop {
            if read == stop_at {
                stop.set();
            }
            match met.next(&mut meter) {
                Ok(Some(_)) => read += 1,
                Ok(None) => return (read, None),
                Err(e) => return (read, Some(e)),
            }
        }
    }

    /// One look at a crowded bucket reads no more of it than is paid for, and ends within a block
    /// of the stop, however many it holds; all of it costs a unit for every 64.
    #[test]
    fn a_crowded_bucket_is_read_as_it_is_paid_for() {
        for count in [1000, 2000] {
            let places = (0..count).map(|i| (i, Vec3::new(0.0, 0.0, 0.0))).collect();
            let mut crowd = Near::new(places, 1.0);
            let mut budget = Budget::unlimited();
            let all = read_until_it_ends(&mut crowd, &mut budget, &Stop::new(), usize::MAX);
            assert_eq!(all, (count, None));
            let warm = budget.used();

            let mut budget = Budget::unlimited();
            read_until_it_ends(&mut crowd, &mut budget, &Stop::new(), usize::MAX);
            let looked = 1 + count as u64 / 64;
            assert_eq!(budget.used(), looked, "{count} members");
            assert_eq!(warm, looked + count.div_ceil(16) as u64, "the width, once");

            for (grant, read) in [(1, 63), (4, 255)] {
                let mut budget = Budget::new(grant);
                let got = read_until_it_ends(&mut crowd, &mut budget, &Stop::new(), usize::MAX);
                let out = BodyqError::Exhausted { limit: grant };
                assert_eq!(got, (read, Some(out)), "{count} members");
            }
            let mut budget = Budget::unlimited();
            let got = read_until_it_ends(&mut crowd, &mut budget, &Stop::new(), 100);
            assert_eq!(got, (127, Some(BodyqError::Cancelled)), "{count} members");
        }
    }
}
