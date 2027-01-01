// Written for solidcorex. Apache-2.0.
//! [`Stack`]: a region's boundary arranged against copies of the region moved along y by
//! whole steps, the plan a coil whose turns meet is built from (research 88 `PF656`; the
//! pin's `sweep/screw/overlap.rs`, solidcore #24205).
//!
//! A stack is copies `lo..=hi` of one region, copy `k` moved by `k step`. Its boundary has
//! the same shape wherever the same copies are near, so the arrangement is held once, modulo
//! the step: a [strand](Stack::sides) is a piece of the boundary between cuts, placed at
//! `q step` for any whole `q`, and its ends are points placed the same way. For each strand
//! the arrangement knows which copies hold the area on its left and on its right, so whether
//! a stack covers either side is a count.
//!
//! The cuts are the certified [`crossings`](crate::crossings) the region Boolean makes, one
//! copy at a time, with curves within the resolution of touching taken as one point of both.

use core::ops::RangeInclusive;
use std::collections::BTreeMap;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;

use crate::boolean::{
    Bbox, Geo, Kept, Pair, Touches, Vertices, Vtx, cut_pairs, dist, lies_on, near_pairs,
    place_along, segment_of, trace, turn,
};
use crate::winding::{signed_area, winding};
use crate::{Atom, Place, Region, RegionBooleanError, Segment, Which};

/// A point of a [`Stack`]: one of its [`points`](Stack::points), moved by `step` steps.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct StackCorner {
    /// The index in [`Stack::points`].
    pub point: usize,
    /// The whole steps it is moved by.
    pub step: i64,
}

/// A strand of a [`Stack`] placed and directed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Directed {
    /// The strand.
    pub strand: usize,
    /// The whole steps it is moved by.
    pub step: i64,
    /// Whether it runs from its start to its end.
    pub forward: bool,
}

/// A copy of the region and the segment of it a strand lies on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct StackSource {
    /// The copy.
    pub copy: i64,
    /// The loop: 0 the outer one, `1 + k` hole `k`.
    pub in_loop: usize,
    /// The segment, as the region holds the loop.
    pub segment: usize,
}

#[derive(Debug, Clone)]
struct Strand {
    geo: Geo,
    from: StackCorner,
    to: StackCorner,
    /// The copies it is on the boundary of, as it is placed at step 0, each with whether
    /// the copy's own boundary runs the same way (its area is on the left).
    on: Vec<(StackSource, bool)>,
    /// Running counts of the copies with area on the left, on the right, and undecided.
    /// Entry `i` counts the first `i` copies in [`Stack::counted`].
    counts: Vec<[u32; 3]>,
}

impl Strand {
    /// The extremes of the sorted source copies, which always include copy zero.
    fn sources(&self) -> (i64, i64) {
        let first = self.on.first().map_or(0, |(o, _)| o.copy);
        let last = self.on.last().map_or(0, |(o, _)| o.copy);
        (first, last)
    }
}

/// A region's boundary arranged against its copies moved along y by whole steps (module
/// docs).
#[derive(Debug, Clone)]
pub struct Stack {
    step: f64,
    reach: i64,
    met: i64,
    points: Vec<Point2>,
    strands: Vec<Strand>,
}

/// The points of the boundary modulo the step: the first met of each is its place, and the
/// lookup holds them moved into `[0, step)`.
struct Points {
    step: f64,
    folded: Vertices,
    places: Vec<Point2>,
}

impl Points {
    fn of(&mut self, p: Point2) -> StackCorner {
        let high = self.step.abs();
        let y = p.y.rem_euclid(high);
        let near = [0.0, high, -high]
            .into_iter()
            .find_map(|d| self.folded.find(Point2::new(p.x, y + d)));
        let id = near.map_or_else(|| self.folded.of(Point2::new(p.x, y)).id, |v| v.id);
        if id == self.places.len() {
            self.places.push(p);
        }
        let at = self.places.get(id).map_or(p.y, |r| r.y);
        StackCorner {
            point: id,
            step: ((p.y - at) / self.step).round() as i64,
        }
    }
}

/// A piece of one segment between two cuts.
struct Piece {
    segment: usize,
    geo: Geo,
    from: StackCorner,
    to: StackCorner,
}

/// The budget and the stop flag of a walk whose steps are paid one by one, those that find
/// nothing too.
struct Paid<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// Sets the flag once so much is used, for a stop within a walk.
    #[cfg(test)]
    halt: Option<u64>,
}

impl<'a> Paid<'a> {
    const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            #[cfg(test)]
            halt: None,
        }
    }

    /// Asks the flag, then takes `units` before their work is done.
    fn pay(&mut self, units: u64) -> Result<(), RegionBooleanError> {
        #[cfg(test)]
        if self.halt.is_some_and(|at| self.budget.used() >= at) {
            self.stop.set();
        }
        self.stop.check().map_err(|_| RegionBooleanError::Stopped)?;
        self.budget
            .charge(units)
            .map_err(RegionBooleanError::Exhausted)
    }
}

fn moved(p: Point2, dy: f64) -> Point2 {
    Point2::new(p.x, p.y + dy)
}

fn moved_geo(geo: Geo, dy: f64) -> Geo {
    geo.moved_up(dy)
}

fn moved_segment(s: &Segment, dy: f64) -> Segment {
    match *s {
        Segment::Line { start, end } => Segment::line(moved(start, dy), moved(end, dy)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(moved(centre, dy), moved(start, dy), moved(end, dy), sense),
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => Segment::circle_from(moved(centre, dy), radius, seam, sense),
        other => other,
    }
}

/// The middle of the piece of `geo` from `a` to `b`: a whole circle's, where they are one.
fn middle(geo: Geo, a: Point2, b: Point2) -> Point2 {
    match geo {
        Geo::Line => Point2::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y)),
        Geo::Arc { c, r, ccw } => {
            let half = if ccw {
                0.5 * turn(c, a, b)
            } else {
                -0.5 * turn(c, b, a)
            };
            let at = fmath::atan2(a.y - c.y, a.x - c.x) + half;
            Point2::new(c.x + r * fmath::cos(at), c.y + r * fmath::sin(at))
        }
        // A region with an ellipse or a hyperbola arc is refused up front (`GeneralCurve`).
        Geo::Ellipse { .. } | Geo::Rational(_) => crate::boolean::mid(geo, a, b),
    }
}

/// The atoms of `segments` moved along y by `dy`, each tagged with its segment's index.
fn atoms_of(segments: &[(usize, usize, Segment)], dy: f64, which: Which) -> Vec<Atom> {
    segments
        .iter()
        .enumerate()
        .flat_map(|(i, (_, _, s))| Atom::split(moved_segment(s, dy), which, i))
        .collect()
}

/// Where each segment is cut by the region's copies up to `met` steps away: the meets with
/// the copies above, and those moved back down to the copy's own segment.
fn meets(
    segments: &[(usize, usize, Segment)],
    atoms: &[Atom],
    step: f64,
    met: i64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<Point2>>, RegionBooleanError> {
    let mut out = vec![Vec::new(); segments.len()];
    for m in 1..=met {
        let dy = m as f64 * step;
        let mut both = atoms.to_vec();
        both.extend(atoms_of(segments, dy, Which::B));
        let mut pairs = near_pairs(&both, res.zone().mm());
        pairs.retain(|&(i, j)| i < atoms.len() && j >= atoms.len());
        budget
            .charge(pairs.len() as u64)
            .map_err(RegionBooleanError::Exhausted)?;
        let found = cut_pairs(
            &both,
            &pairs,
            res,
            Touches::Decided,
            &|_, _| None,
            &|_, _| false,
            budget,
            stop,
        )?;
        for (i, at) in found.at {
            let Some(atom) = both.get(i) else { continue };
            let back = if i < atoms.len() { 0.0 } else { -dy };
            if let Some(list) = out.get_mut(atom.index()) {
                list.extend(at.into_iter().map(|p| moved(p, back)));
            }
        }
    }
    Ok(out)
}

/// Carries every cut and end of a segment to each copy's segment it lies on, moved by the
/// whole steps up to `reach` (those beyond are apart), until no new point is carried.
///
/// A strand is asked about the copies within `met` of a copy it lies on ([`Stack::sides`]),
/// and is cut by those ([`meets`]). A strand also on copy `k` is asked about the copies
/// within `met` of `k`, however far `k` is from `0`: a copy `m` there crosses the
/// piece of segment `s` at `p` only where it crosses the piece of segment `u` it shares the
/// stretch with, at `p - k step`, and `|m - k| <= met`, so `u` is cut there already, and the
/// cut carried along the stretch cuts `s`. The same holds for an end of either segment
/// inside the other. So the two pieces end alike and group as one strand, which no copy
/// asked about crosses. A piece on one copy only is asked about the copies it is cut by.
/// (PF969 cut every segment by every copy up to `2 met`, as the pin's arrangement against
/// its neighbours does: twice the work on a coil whose turns share no stretch, SD19.)
///
/// A point carried that is not on a shared stretch is a meet of the segment with that copy,
/// which only cuts a piece more.
///
/// perf: a side `n` steps high takes `n` cuts, each asked at `2 n` steps, so whether a point is
/// known is looked up ([`Vertices`]), not read through the side's cuts. Every step is paid by
/// the boxes it reads, met or not, and a lookup by the points it may read.
fn carried(
    segments: &[(usize, usize, Segment)],
    atoms: &[Atom],
    cuts: &mut [Vec<Point2>],
    step: f64,
    reach: i64,
    zone: f64,
    paid: &mut Paid<'_>,
) -> Result<(), RegionBooleanError> {
    let ends = |i: usize| -> Vec<Point2> {
        match segments.get(i) {
            Some((_, _, s @ (Segment::Line { .. } | Segment::Arc { .. }))) => {
                vec![s.start(), s.end()]
            }
            _ => Vec::new(),
        }
    };
    let mut work: Vec<Point2> = Vec::new();
    let mut known: Vec<Vertices> = Vec::with_capacity(cuts.len());
    for (i, list) in cuts.iter().enumerate() {
        let mut on = Vertices::new(zone);
        for p in ends(i).into_iter().chain(list.iter().copied()) {
            paid.pay(1)?;
            on.add(p);
            work.push(p);
        }
        known.push(on);
    }
    while let Some(q) = work.pop() {
        for k in (-reach..=reach).filter(|&k| k != 0) {
            paid.pay(atoms.len() as u64)?;
            let p = moved(q, k as f64 * step);
            for atom in atoms.iter().filter(|a| !a.bbox().misses(p, zone)) {
                let s = atom.index();
                if !lies_on(atom, p, zone) {
                    continue;
                }
                let (Some(list), Some(on)) = (cuts.get_mut(s), known.get_mut(s)) else {
                    continue;
                };
                paid.pay(on.reads(p))?;
                if on.find(p).is_none() {
                    on.add(p);
                    list.push(p);
                    work.push(p);
                }
            }
        }
    }
    Ok(())
}

/// Cuts segment `i` at `cuts` into `pieces`. A circle starts at its first cut, or with none
/// at its own start.
fn cut_segment(
    i: usize,
    s: &Segment,
    ends: Option<[StackCorner; 2]>,
    cuts: &[Point2],
    points: &mut Points,
    pieces: &mut Vec<Piece>,
) {
    let geo = match *s {
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Geo::Arc {
            c: centre,
            r: 0.5 * (dist(centre, start) + dist(centre, end)),
            ccw: sense == Sense::Forward,
        },
        Segment::Circle {
            centre,
            radius,
            sense,
            ..
        } => Geo::Arc {
            c: centre,
            r: radius,
            ccw: sense == Sense::Forward,
        },
        _ => Geo::Line,
    };
    let (first, last, a, b) = if let Some([from, to]) = ends {
        (from, to, s.start(), s.end())
    } else {
        // a whole circle uncut starts at its seam
        let at = cuts.first().copied().unwrap_or_else(|| s.start());
        let c = points.of(at);
        (c, c, at, at)
    };
    let mut mids: Vec<(f64, StackCorner)> = cuts
        .iter()
        .map(|&p| (place_along(geo, a, b, p), points.of(p)))
        .filter(|(_, c)| *c != first && *c != last)
        .collect();
    mids.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
    let mut chain = vec![first];
    for (_, c) in mids {
        if chain.last() != Some(&c) {
            chain.push(c);
        }
    }
    // A whole circle ends where it starts; any other piece with one end is a point.
    if chain.last() != Some(&last) || ends.is_none() {
        chain.push(last);
    }
    for w in chain.windows(2) {
        if let [from, to] = *w {
            pieces.push(Piece {
                segment: i,
                geo,
                from,
                to,
            });
        }
    }
}

impl Stack {
    /// Arranges `region` against its copies moved by up to `copies` steps of `step` either
    /// way; `None` where none of them comes within the resolution of it.
    ///
    /// # Errors
    ///
    /// As [`boolean`](crate::boolean()):
    /// - [`RegionBooleanError::GeneralCurve`] for a region with an ellipse arc or a cubic.
    /// - [`RegionBooleanError::Undecided`] and [`RegionBooleanError::TouchAtResolution`]
    ///   where a meet is not settled within the resolution, or where the step is not more
    ///   than a few resolutions.
    /// - [`RegionBooleanError::Exhausted`] and [`RegionBooleanError::Stopped`].
    pub fn new(
        region: &Region,
        step: f64,
        copies: u32,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, RegionBooleanError> {
        if !region.pinches().is_empty() {
            return Err(RegionBooleanError::Pinched);
        }
        let res = region.resolution();
        let zone = res.zone().mm();
        let segments: Vec<(usize, usize, Segment)> = core::iter::once(region.outer())
            .chain(region.holes())
            .enumerate()
            .flat_map(|(l, lp)| {
                let each = lp.segments().iter().enumerate();
                each.map(move |(i, s)| (l, i, *s))
            })
            .collect();
        if segments.iter().any(|(_, _, s)| s.is_general()) {
            return Err(RegionBooleanError::GeneralCurve);
        }
        // Points of one copy more than the resolution apart stay so modulo the step.
        if !(step.is_finite() && step.abs() > 8.0 * zone) {
            return Err(RegionBooleanError::Undecided);
        }
        let atoms: Vec<Atom> = atoms_of(&segments, 0.0, Which::A);
        let Some(bbox) = atoms.iter().map(Atom::bbox).reduce(|a, b| a.join(&b)) else {
            return Ok(None);
        };
        let reach = ((bbox.hi.y - bbox.lo.y + zone) / step.abs()).floor() as i64;
        let met = reach.min(i64::from(copies));
        if met < 1 {
            return Ok(None);
        }
        // Each segment is cut by the copies met; where it shares a stretch with another
        // copy's boundary, also where that copy's segment is cut (`carried`), so the two
        // pieces there end alike and are one strand (PF969, SD19).
        let mut cuts = meets(&segments, &atoms, step, met, res, budget, stop)?;
        carried(
            &segments,
            &atoms,
            &mut cuts,
            step,
            reach,
            zone,
            &mut Paid::new(budget, stop),
        )?;
        let mut points = Points {
            step,
            folded: Vertices::new(zone),
            places: Vec::new(),
        };
        let ends: Vec<Option<[StackCorner; 2]>> = segments
            .iter()
            .map(|(_, _, s)| match s {
                Segment::Circle { .. } => None,
                _ => Some([points.of(s.start()), points.of(s.end())]),
            })
            .collect();
        let apart =
            cuts.iter().all(Vec::is_empty) && ends.iter().flatten().flatten().all(|c| c.step == 0);
        if apart {
            return Ok(None);
        }
        let mut pieces = Vec::new();
        for (i, ((_, _, s), ends)) in segments.iter().zip(&ends).enumerate() {
            let cuts = cuts.get(i).map_or(&[][..], Vec::as_slice);
            cut_segment(i, s, *ends, cuts, &mut points, &mut pieces);
        }
        let mut stack = Self {
            step,
            reach,
            met,
            points: points.places,
            strands: Vec::new(),
        };
        stack.group(&segments, &pieces, zone);
        let paid = &mut Paid::new(budget, stop);
        stack.count(region, &bbox, segments.len() as u64, paid)?;
        Ok(Some(stack))
    }

    /// Groups the pieces that coincide modulo the step into strands.
    fn group(&mut self, segments: &[(usize, usize, Segment)], pieces: &[Piece], zone: f64) {
        // By the two ends in the lesser order, the first at step 0: the strands between them,
        // each with its middle there, its first piece's step, and whether that ran this way.
        type Near = Vec<(usize, Point2, i64, bool)>;
        let mut by_ends: BTreeMap<(usize, usize, i64), Near> = BTreeMap::new();
        for p in pieces {
            let rise = p.to.step - p.from.step;
            let (ahead, back) = (
                (p.from.point, p.to.point, rise),
                (p.to.point, p.from.point, -rise),
            );
            let forward = ahead <= back;
            let (key, base) = if forward {
                (ahead, p.from.step)
            } else {
                (back, p.to.step)
            };
            let m = middle(p.geo, self.at(p.from), self.at(p.to));
            let m = moved(m, -(base as f64) * self.step);
            let (in_loop, segment) = segments.get(p.segment).map_or((0, 0), |&(l, i, _)| (l, i));
            let near = by_ends.entry(key).or_default();
            if let Some(&(s, _, first, along)) = near.iter().find(|n| dist(n.1, m) <= zone) {
                let source = StackSource {
                    copy: first - base,
                    in_loop,
                    segment,
                };
                if let Some(strand) = self.strands.get_mut(s) {
                    strand.on.push((source, along == forward));
                }
                continue;
            }
            near.push((self.strands.len(), m, base, forward));
            self.strands.push(Strand {
                geo: p.geo,
                from: p.from,
                to: p.to,
                on: vec![(
                    StackSource {
                        copy: 0,
                        in_loop,
                        segment,
                    },
                    true,
                )],
                counts: Vec::new(),
            });
        }
        for strand in &mut self.strands {
            strand.on.sort_unstable();
        }
    }

    /// A strand can be placed by any of its sources. Each can be asked about neighbours
    /// up to `met` steps away. The sources themselves can be farther apart: the bottom
    /// and top of a rectangle three steps high share a strand even when only one step
    /// is met. Beyond `reach` even the bounding boxes are apart.
    fn counted(&self, strand: &Strand) -> RangeInclusive<i64> {
        let (first, last) = strand.sources();
        first.saturating_sub(self.met).max(-self.reach)
            ..=last.saturating_add(self.met).min(self.reach)
    }

    /// Counts, for each strand, the copies holding the area beside it.
    fn count(
        &mut self,
        region: &Region,
        bbox: &Bbox,
        segments: u64,
        paid: &mut Paid<'_>,
    ) -> Result<(), RegionBooleanError> {
        let zone = region.resolution().zone().mm();
        let mut all = Vec::with_capacity(self.strands.len());
        for strand in &self.strands {
            let m = middle(strand.geo, self.at(strand.from), self.at(strand.to));
            let mut sum = [0_u32; 3];
            let mut counts = vec![sum];
            // Walk the sorted sources once, even when every step shares this strand.
            let mut sources = strand.on.iter().peekable();
            for copy in self.counted(strand) {
                // An entry is written for each, the strand's own and those out of reach too.
                paid.pay(1)?;
                while sources.peek().is_some_and(|(s, _)| s.copy < copy) {
                    sources.next();
                }
                let own = sources.peek().copied().filter(|(s, _)| s.copy == copy);
                let p = moved(m, -(copy as f64) * self.step);
                let beside = if let Some(&(_, same)) = own {
                    [same, !same, false]
                } else if bbox.misses(p, zone) {
                    [false; 3]
                } else {
                    paid.pay(segments)?;
                    match region.classify(p) {
                        Ok(Place::Inside) => [true, true, false],
                        Ok(Place::Outside) => [false; 3],
                        _ => [false, false, true],
                    }
                };
                for (n, b) in sum.iter_mut().zip(beside) {
                    *n += u32::from(b);
                }
                counts.push(sum);
            }
            all.push(counts);
        }
        for (strand, counts) in self.strands.iter_mut().zip(all) {
            strand.counts = counts;
        }
        Ok(())
    }

    /// The points, each where it was first met. [`Self::at`] places a corner.
    #[must_use]
    pub fn points(&self) -> &[Point2] {
        &self.points
    }

    /// Where `corner` is.
    #[must_use]
    pub fn at(&self, corner: StackCorner) -> Point2 {
        self.points
            .get(corner.point)
            .map_or(Point2::new(0.0, 0.0), |&p| {
                moved(p, corner.step as f64 * self.step)
            })
    }

    /// The strands on the boundary of some copy among `copies`, each at the steps where it
    /// is, as it runs from its start.
    pub fn strands(&self, copies: RangeInclusive<i64>) -> impl Iterator<Item = Directed> + '_ {
        let (lo, hi) = (*copies.start(), *copies.end());
        self.strands.iter().enumerate().flat_map(move |(i, s)| {
            let (first, last) = s.sources();
            (lo - last..=hi - first)
                .filter(move |q| s.on.iter().any(|(o, _)| (lo..=hi).contains(&(o.copy + q))))
                .map(move |step| Directed {
                    strand: i,
                    step,
                    forward: true,
                })
        })
    }

    /// Whether the stack of `copies` covers the left and the right of `d`, which is on the
    /// boundary of a copy no further from any of them than the arrangement met.
    ///
    /// # Errors
    ///
    /// [`RegionBooleanError::Undecided`] where a copy's boundary is within the resolution of
    /// the strand's middle, but is not the strand.
    pub fn sides(
        &self,
        d: Directed,
        copies: RangeInclusive<i64>,
    ) -> Result<[bool; 2], RegionBooleanError> {
        let strand = self
            .strands
            .get(d.strand)
            .ok_or(RegionBooleanError::Defect)?;
        let counted = self.counted(strand);
        let lo = (copies.start() - d.step).max(*counted.start());
        let hi = (copies.end() - d.step).min(*counted.end());
        if lo > hi {
            return Ok([false; 2]);
        }
        let upto = |shift: i64| {
            usize::try_from(shift - counted.start())
                .ok()
                .and_then(|i| strand.counts.get(i))
                .ok_or(RegionBooleanError::Defect)
        };
        let (a, b) = (upto(lo)?, upto(hi + 1)?);
        if a[2] != b[2] {
            return Err(RegionBooleanError::Undecided);
        }
        let (left, right) = (a[0] != b[0], a[1] != b[1]);
        Ok(if d.forward {
            [left, right]
        } else {
            [right, left]
        })
    }

    /// The lowest copy among `copies` whose boundary `d` is on, and the segment of it.
    #[must_use]
    pub fn source(&self, d: Directed, copies: RangeInclusive<i64>) -> Option<StackSource> {
        let on = &self.strands.get(d.strand)?.on;
        on.iter()
            .map(|&(s, _)| StackSource {
                copy: s.copy + d.step,
                ..s
            })
            .find(|s| copies.contains(&s.copy))
    }

    /// Where `d` starts and ends.
    #[must_use]
    pub fn ends(&self, d: Directed) -> Option<[StackCorner; 2]> {
        let s = self.strands.get(d.strand)?;
        let moved = |c: StackCorner| StackCorner {
            point: c.point,
            step: c.step + d.step,
        };
        let (a, b) = (moved(s.from), moved(s.to));
        Some(if d.forward { [a, b] } else { [b, a] })
    }

    /// The curve of `d`, its ends exactly where [`Self::at`] places [`Self::ends`]; a whole
    /// circle is an arc from its start to itself.
    #[must_use]
    pub fn segment(&self, d: Directed) -> Option<Segment> {
        let s = self.strands.get(d.strand)?;
        let [from, to] = self.ends(d)?;
        let (a, b) = (self.at(from), self.at(to));
        Some(match moved_geo(s.geo, d.step as f64 * self.step) {
            Geo::Line => Segment::line(a, b),
            Geo::Arc { c, ccw, .. } => {
                let sense = if ccw == d.forward {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                Segment::arc(c, a, b, sense)
            }
            geo @ (Geo::Ellipse { .. } | Geo::Rational(_)) => {
                segment_of(if d.forward { geo } else { geo.reversed() }, a, b)
            }
        })
    }

    /// The boundary `edges` of some area, each with the area on its left, as the area's
    /// pieces: for each its outer loop, then its holes.
    ///
    /// # Errors
    ///
    /// [`RegionBooleanError::Defect`] where the edges do not close, and
    /// [`RegionBooleanError::Undecided`] where a hole's piece is not settled.
    pub fn outlines(
        &self,
        edges: &[Directed],
    ) -> Result<Vec<Vec<Vec<Directed>>>, RegionBooleanError> {
        let mut ids: BTreeMap<StackCorner, usize> = BTreeMap::new();
        let mut vertex = |c: StackCorner| {
            let next = ids.len();
            Vtx {
                id: *ids.entry(c).or_insert(next),
                at: self.at(c),
            }
        };
        let mut kept = Vec::with_capacity(edges.len());
        for (i, &d) in edges.iter().enumerate() {
            let ([from, to], Some(s)) = (
                self.ends(d).ok_or(RegionBooleanError::Defect)?,
                self.strands.get(d.strand),
            ) else {
                return Err(RegionBooleanError::Defect);
            };
            let geo = match moved_geo(s.geo, d.step as f64 * self.step) {
                Geo::Arc { c, r, ccw } => Geo::Arc {
                    c,
                    r,
                    ccw: ccw == d.forward,
                },
                Geo::Line => Geo::Line,
                geo @ (Geo::Ellipse { .. } | Geo::Rational(_)) => {
                    if d.forward {
                        geo
                    } else {
                        geo.reversed()
                    }
                }
            };
            kept.push(Kept {
                from: vertex(from),
                to: vertex(to),
                geo,
                // The edge's own index, to read the traced loops back.
                faces: Pair {
                    a: vec![i],
                    b: Vec::new(),
                },
                srcs: Vec::new(),
                curves: Vec::new(),
                chord: false,
            });
        }
        let mut outer: Vec<(Vec<Vec<Directed>>, Vec<Segment>)> = Vec::new();
        let mut holes = Vec::new();
        // The vertices are the stack's own corners, exact: no zone to read an order across.
        for lp in trace(&kept, Touches::Decided, 0.0, &|_, _| None)? {
            let run: Vec<Directed> = lp
                .iter()
                .filter_map(|k| k.faces.a.first().and_then(|&i| edges.get(i)).copied())
                .collect();
            let curves: Vec<Segment> = run
                .iter()
                .filter_map(|&d| self.segment(d))
                .map(|s| match s {
                    Segment::Arc {
                        centre,
                        start,
                        end,
                        sense,
                    } if start == end => match (start - centre).normalized() {
                        // a whole turn seamed where it starts
                        Some(seam) => {
                            Segment::circle_from(centre, dist(centre, start), seam, sense)
                        }
                        None => s,
                    },
                    other => other,
                })
                .collect();
            if signed_area(&curves).0 > 0.0 {
                outer.push((vec![run], curves));
            } else {
                holes.push((run, curves));
            }
        }
        for (run, curves) in holes {
            // Every point of a hole is inside its piece; its first edge's middle is clear of
            // every other loop.
            let within = |o: &[Segment]| -> Result<bool, RegionBooleanError> {
                let p = curves
                    .first()
                    .map(|s| s.point_at(0.5))
                    .ok_or(RegionBooleanError::Defect)?;
                winding(o, p)
                    .map(|w| w != 0)
                    .ok_or(RegionBooleanError::Undecided)
            };
            let mut home = None;
            for (i, (_, o)) in outer.iter().enumerate() {
                if within(o)? {
                    home = Some(i);
                    break;
                }
            }
            home.and_then(|i| outer.get_mut(i))
                .ok_or(RegionBooleanError::Defect)?
                .0
                .push(run);
        }
        Ok(outer.into_iter().map(|(loops, _)| loops).collect())
    }
}

#[cfg(test)]
mod tests {
    use core::f64::consts::PI;

    use super::*;
    fn res() -> Resolution {
        Resolution::DEFAULT
    }

    /// The region with corners `(z, r)`, as the pin's tests give them: `x` the radius.
    fn polygon(zr: &[(f64, f64)]) -> Region {
        let p: Vec<Point2> = zr.iter().map(|&(z, r)| Point2::new(r, z)).collect();
        let n = p.len();
        of((0..n)
            .map(|i| Segment::line(p[i], p[(i + 1) % n]))
            .collect())
    }

    fn of(segments: Vec<Segment>) -> Region {
        Region::new(segments, Vec::new(), res()).unwrap()
    }

    fn disc(r: f64, radius: f64) -> Region {
        of(vec![Segment::circle(
            Point2::new(r, 0.0),
            radius,
            Sense::Forward,
        )])
    }

    fn arrange(r: &Region, step: f64, copies: u32) -> Result<Option<Stack>, RegionBooleanError> {
        Stack::new(r, step, copies, &mut Budget::unlimited(), &Stop::new())
    }

    /// The boundary of the stack of `copies`, its area on the left.
    fn boundary(s: &Stack, copies: RangeInclusive<i64>) -> Vec<Directed> {
        s.strands(copies.clone())
            .filter_map(|d| match s.sides(d, copies.clone()).unwrap() {
                [true, false] => Some(d),
                [false, true] => Some(Directed {
                    forward: false,
                    ..d
                }),
                _ => None,
            })
            .collect()
    }

    fn area(s: &Stack, copies: RangeInclusive<i64>) -> (usize, f64) {
        let pieces = s.outlines(&boundary(s, copies)).unwrap();
        let sum = pieces
            .iter()
            .flatten()
            .map(|l| {
                let c: Vec<Segment> = l.iter().map(|&d| s.segment(d).unwrap()).collect();
                signed_area(&c).0
            })
            .sum();
        (pieces.len(), sum)
    }

    fn assert_near(a: f64, b: f64) {
        assert!((a - b).abs() <= 1e-9 * (1.0 + b.abs()), "{a} is not {b}");
    }

    /// The lines round `at` in order, their atoms, and a cut list for each.
    type Outline = (Vec<(usize, usize, Segment)>, Vec<Atom>, Vec<Vec<Point2>>);

    fn outline(at: &[(f64, f64)]) -> Outline {
        let p = |i: usize| Point2::new(at[i % at.len()].0, at[i % at.len()].1);
        let segments: Vec<_> = (0..at.len())
            .map(|i| (0, i, Segment::line(p(i), p(i + 1))))
            .collect();
        let atoms = atoms_of(&segments, 0.0, Which::A);
        let cuts = vec![Vec::new(); at.len()];
        (segments, atoms, cuts)
    }

    /// `carried` as it read every point through all the known ones, nothing paid.
    fn carried_by_scan(
        segments: &[(usize, usize, Segment)],
        atoms: &[Atom],
        cuts: &mut [Vec<Point2>],
        step: f64,
        reach: i64,
        zone: f64,
    ) {
        let ends = |i: usize| [segments[i].2.start(), segments[i].2.end()];
        let mut work = Vec::new();
        for (i, list) in cuts.iter().enumerate() {
            work.extend(ends(i).into_iter().chain(list.iter().copied()));
        }
        while let Some(q) = work.pop() {
            for k in (-reach..=reach).filter(|&k| k != 0) {
                let p = moved(q, k as f64 * step);
                for a in atoms.iter().filter(|a| !a.bbox().misses(p, zone)) {
                    let s = a.index();
                    let mut known = ends(s).into_iter().chain(cuts[s].iter().copied());
                    if lies_on(a, p, zone) && !known.any(|c| dist(c, p) <= zone) {
                        cuts[s].push(p);
                        work.push(p);
                    }
                }
            }
        }
    }

    /// Past `GRID_REACH` cells of the zone a lookup reads every point (`x` = 2^35).
    const NEAR_AND_FAR: [f64; 2] = [20.0, 34_359_738_368.0];

    /// The lookup finds the cuts the scan finds, in its order, near and far; more of them than
    /// the lookup scans, and two given closer than the zone, of which both stay known.
    #[test]
    fn carried_cuts_keep_the_order_of_a_scan() {
        let zone = res().zone().mm();
        for x in NEAR_AND_FAR {
            for at in [
                vec![(x, 0.0), (x + 1.0, 0.0), (x + 1.0, 90.0), (x, 90.0)],
                vec![(x, 0.0), (x + 1.0, 0.25), (x + 1.0, 89.5), (x, 90.0)],
                vec![(x, 0.0), (x + 2.0, 0.0), (x, 90.0)],
            ] {
                for step in [1.0, -1.0] {
                    let (segments, atoms, mut cuts) = outline(&at);
                    let last = cuts.len() - 1;
                    cuts[last].extend([10.5, 10.5 + 0.75 * zone].map(|y| Point2::new(x, y)));
                    let mut scanned = cuts.clone();
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let paid = &mut Paid::new(&mut budget, &stop);
                    carried(&segments, &atoms, &mut cuts, step, 90, zone, paid).unwrap();
                    carried_by_scan(&segments, &atoms, &mut scanned, step, 90, zone);
                    assert!(cuts[last].len() > 90);
                    let bits = |c: &[Vec<Point2>]| -> Vec<Vec<[u64; 2]>> {
                        let of = |p: &Point2| [p.x.to_bits(), p.y.to_bits()];
                        c.iter().map(|l| l.iter().map(of).collect()).collect()
                    };
                    assert_eq!(bits(&cuts), bits(&scanned), "x {x}, step {step}");
                }
            }
        }
    }

    /// A side 100,000 steps high: the first point asks 100,000 steps down that meet nothing.
    /// A short grant ends in the first fill, in those, or among the lookups, and a stop ends
    /// there too, with no more than one step's work past it; near and far.
    #[test]
    fn a_long_walk_is_paid_and_stopped_where_nothing_is_met() {
        const HIGH: i64 = 100_000;
        let zone = res().zone().mm();
        for x in NEAR_AND_FAR {
            let (segments, atoms, cuts) = outline(&[(x, 0.0), (x + 2.0, 0.0), (x, HIGH as f64)]);
            // six ends, then three boxes for each step down
            let misses = 6 + 3 * HIGH as u64;
            // one step: its boxes, and a lookup on each of three sides
            let step = 1000;
            for at in [0, 3, 6, 100, misses - 1, misses + 10_000] {
                let mut budget = Budget::new(at);
                let stop = Stop::new();
                let mut kept = cuts.clone();
                let paid = &mut Paid::new(&mut budget, &stop);
                let got = carried(&segments, &atoms, &mut kept, 1.0, HIGH, zone, paid);
                assert!(
                    matches!(got, Err(RegionBooleanError::Exhausted(_))),
                    "{got:?}"
                );
                assert!(budget.used() <= at + step, "{at}: {}", budget.used());
                assert_eq!(kept.iter().all(Vec::is_empty), at < misses, "{at}");

                let (mut budget, mut kept) = (Budget::unlimited(), cuts.clone());
                let paid = &mut Paid::new(&mut budget, &stop);
                paid.halt = Some(at);
                let got = carried(&segments, &atoms, &mut kept, 1.0, HIGH, zone, paid);
                assert_eq!(got, Err(RegionBooleanError::Stopped));
                assert!(budget.used() <= at + step, "{at}: {}", budget.used());
            }
        }
    }

    /// Each copy a strand is counted over is paid, its own and those its middle misses too.
    #[test]
    fn counted_copies_are_paid_and_stopped() {
        let r = polygon(&[(0.0, 20.0), (0.0, 21.0), (40.0, 21.0), (40.0, 20.0)]);
        let made = arrange(&r, 1.0, 1).unwrap().unwrap();
        let atoms = atoms_of(&[(0, 0, r.outer().segments()[0])], 0.0, Which::A);
        let bbox = r
            .outer()
            .segments()
            .iter()
            .flat_map(|s| Atom::split(*s, Which::A, 0))
            .map(|a| a.bbox())
            .fold(atoms[0].bbox(), |a, b| a.join(&b));
        let count = |limit: Option<u64>, halt: Option<u64>| {
            let mut budget = limit.map_or_else(Budget::unlimited, Budget::new);
            let stop = Stop::new();
            let mut paid = Paid::new(&mut budget, &stop);
            paid.halt = halt;
            let got = made.clone().count(&r, &bbox, 4, &mut paid);
            (got, budget.used())
        };
        let entries: usize = made.strands.iter().map(|s| s.counts.len() - 1).sum();
        let (got, all) = count(None, None);
        assert_eq!(got, Ok(()));
        assert!(all >= entries as u64);
        for at in [0, 1, 20, all / 2, all - 1] {
            let (got, used) = count(Some(at), None);
            assert!(matches!(got, Err(RegionBooleanError::Exhausted(_))));
            assert!(used <= at + 4);
            let (got, used) = count(None, Some(at));
            assert_eq!(got, Err(RegionBooleanError::Stopped));
            assert!(used <= at + 4);
        }
    }

    /// The pin's `the_issues_trapezoid_is_arranged_against_its_neighbours`.
    #[test]
    fn a_trapezoid_wider_than_the_step_is_cut_by_its_neighbours() {
        let r = polygon(&[(-1.3, 8.0), (-0.7, 8.0), (-0.15, 6.0), (-1.85, 6.0)]);
        let s = arrange(&r, 1.6, 8).unwrap().unwrap();
        // Four corners and one crossing modulo the step.
        assert_eq!(s.points().len(), 5);
        let cut = 3.4 / 0.55;
        assert_eq!(
            s.points()
                .iter()
                .filter(|p| (p.x - cut).abs() < 1e-9)
                .count(),
            1
        );
        // The flanks in two, the root in three: the root's cuts are its ends' copies.
        assert_eq!(s.strands.iter().filter(|s| s.on.len() == 2).count(), 1);
        let one = 2.0 * 0.5 * (0.6 + 1.7);
        let overlap = 0.5 * 0.1 * (cut - 6.0);
        for n in 1..=8_i64 {
            let (pieces, a) = area(&s, 0..=n - 1);
            assert_eq!(pieces, 1);
            assert_near(a, n as f64 * one - (n - 1) as f64 * overlap);
        }
    }

    /// The top and bottom share a strand in opposite directions, even when neither
    /// reaches the other in the stack being built. Both must still bound a single copy.
    #[test]
    fn a_tall_rectangle_keeps_both_ends_of_each_copy() {
        let r = polygon(&[(0.0, 20.0), (0.0, 21.0), (3.0, 21.0), (3.0, 20.0)]);
        for step in [1.0, -1.0] {
            let s = arrange(&r, step, 1).unwrap().unwrap();
            for copy in [-1, 0, 1] {
                let one = copy..=copy;
                let edges = boundary(&s, one.clone());
                assert_eq!(edges.len(), 8);
                for d in edges {
                    let [a, b] = s.ends(d).unwrap().map(|c| s.at(c));
                    if a.y == b.y {
                        // Only the edge at the far end of this copy lies inside the next.
                        let next = copy + 1;
                        let y = a.y - next as f64 * step;
                        let inside = y > 0.0 && y < 3.0;
                        assert_eq!(s.sides(d, next..=next).unwrap(), [inside; 2]);
                    }
                }
                assert_eq!(area(&s, one), (1, 3.0));
                assert_eq!(area(&s, copy..=copy + 1), (1, 4.0));
            }
        }
    }

    /// PF969: three copies reach over the region's height but only two are met. A side's
    /// piece moved by the farthest step asked must still end where another copy's piece
    /// does, so every side is decided and each stack's area is `1 x (h + (n - 1) p)`.
    #[test]
    fn copies_asked_beyond_those_met_cut_the_sides_they_cover() {
        let (h, p) = (1.662592294022045, 0.5489166581800072);
        let r = polygon(&[(0.0, 5.0), (0.0, 6.0), (h, 6.0), (h, 5.0)]);
        let s = arrange(&r, p, 2).unwrap().unwrap();
        for n in 1..=3_i64 {
            let (pieces, a) = area(&s, 0..=n - 1);
            assert_eq!(pieces, 1);
            assert_near(a.abs(), h + (n - 1) as f64 * p);
        }
    }

    /// SD19: discs that share no stretch are cut by the copies met only. A disc of radius 2
    /// at pitch 1, two turns: copies 1 and 2 away cross it at `y = +-d/2`, two points each
    /// modulo the step. Those 3 and 4 away, asked about only of a strand on two copies, add
    /// none, and every stack's area is still the discs' union.
    #[test]
    fn discs_sharing_no_stretch_are_cut_by_the_copies_met_only() {
        let s = arrange(&disc(20.0, 2.0), 1.0, 2).unwrap().unwrap();
        assert_eq!(s.points().len(), 4);
        for (d, x) in [(1.0_f64, 15.0_f64.sqrt() / 2.0), (2.0, 3.0_f64.sqrt())] {
            let y = (0.5 * d).rem_euclid(1.0);
            for x in [20.0 - x, 20.0 + x] {
                let near = |p: &&Point2| {
                    let m = (p.y - y).rem_euclid(1.0);
                    (p.x - x).abs() < 1e-9 && (m < 1e-9 || m > 1.0 - 1e-9)
                };
                assert_eq!(s.points().iter().filter(near).count(), 1, "{d} {x}");
            }
        }
        let lens = 8.0 * fmath::acos(0.25) - 0.5 * 15.0_f64.sqrt();
        for n in 1..=3_i64 {
            let (pieces, a) = area(&s, 0..=n - 1);
            assert_eq!(pieces, 1);
            assert_near(a, n as f64 * 4.0 * PI - (n - 1) as f64 * lens);
        }
    }

    /// The pin's `a_section_narrower_than_the_pitch_has_no_arrangement`.
    #[test]
    fn a_region_no_copy_reaches_has_no_stack() {
        let r = polygon(&[(-1.3, 8.0), (-0.7, 8.0), (-0.2875, 6.5), (-1.7125, 6.5)]);
        assert!(arrange(&r, 1.6, 8).unwrap().is_none());
        // Nor one taller than the step whose copies pass it by.
        let l = polygon(&[(0.0, 5.0), (3.0, 7.0), (3.2, 7.0), (0.2, 5.0)]);
        assert!(arrange(&l, 1.0, 8).unwrap().is_none());
        // Nor one with no other copy.
        let sq = polygon(&[(0.0, 5.0), (3.0, 5.0), (3.0, 6.0), (0.0, 6.0)]);
        assert!(arrange(&sq, 1.0, 0).unwrap().is_none());
    }

    /// The pin's `a_square_one_pitch_wide_meets_its_neighbour_flank_to_flank` and
    /// `flanks_within_tolerance_of_a_neighbouring_turn_are_arranged`.
    #[test]
    fn a_square_one_step_high_meets_its_neighbour_flank_to_flank() {
        for w in [1.0, 1.0 - 0.5 * res().zone().mm()] {
            let r = polygon(&[(0.0, 5.0), (w, 5.0), (w, 6.0), (0.0, 6.0)]);
            for step in [1.0, -1.0] {
                let s = arrange(&r, step, 3).unwrap().unwrap();
                assert_eq!(s.points().len(), 2);
                // The two flanks are one strand, of opposed copies.
                let both: Vec<_> = s.strands.iter().filter(|s| s.on.len() == 2).collect();
                assert_eq!(both.len(), 1);
                assert_ne!(both[0].on[0].1, both[0].on[1].1);
                let (pieces, a) = area(&s, 0..=2);
                assert_eq!(pieces, 1);
                assert!((a - 3.0).abs() < 1e-5);
            }
        }
    }

    /// The pin's `a_notch_end_cap_keeps_the_wall_that_the_exposed_rule_gives_the_stretch_to`:
    /// a notch a copy's own wall bounds.
    #[test]
    fn a_notch_is_filled_by_the_next_copies() {
        let r = polygon(&[
            (0.0, 5.0),
            (3.0, 5.0),
            (3.0, 8.0),
            (2.5, 8.0),
            (2.5, 7.0),
            (1.0, 7.0),
            (1.0, 8.0),
            (0.0, 8.0),
        ]);
        let s = arrange(&r, 1.0, 3).unwrap().unwrap();
        // Copy 0 has z in [0, 1] and [2.5, 3] above 7; copy 1 adds [1, 2], [3.5, 4]; copy 2
        // [2, 3], [4.5, 5].
        let (pieces, a) = area(&s, 0..=1);
        assert_eq!(pieces, 1);
        assert_near(a, 4.0 * 2.0 + 2.0 + 1.0);
        let (pieces, a) = area(&s, 0..=2);
        assert_eq!(pieces, 1);
        assert_near(a, 5.0 * 2.0 + 3.0 + 1.0);
    }

    /// The pin's `round_wires_that_only_touch_are_refused`: the touch is one point of both,
    /// and the solid's maker refuses it.
    #[test]
    fn round_wires_that_only_touch_meet_in_one_point() {
        let s = arrange(&disc(10.0, 1.0), 2.0, 3).unwrap().unwrap();
        assert_eq!(s.points().len(), 1);
        assert_eq!(s.strands.len(), 2);
        assert_eq!(boundary(&s, 0..=2).len(), 6);
    }

    /// The pin's `a_touch_inside_a_third_turn_is_no_refusal`, and the round wires of
    /// `issue_22576_round_wires_that_overlap_build_their_union`.
    #[test]
    fn round_wires_that_overlap_make_their_union() {
        let s = arrange(&disc(20.0, 2.0), 1.0, 6).unwrap().unwrap();
        // The overlap of a disc with those before it, past the first, is that with the next.
        let lens = 8.0 * fmath::acos(0.25) - 0.5 * 15.0_f64.sqrt();
        for n in 1..=7_i64 {
            let (pieces, a) = area(&s, 0..=n - 1);
            assert_eq!(pieces, 1);
            assert_near(a, n as f64 * 4.0 * PI - (n - 1) as f64 * lens);
        }
    }

    #[test]
    fn a_ring_stacked_keeps_its_holes() {
        let outer = Segment::circle(Point2::new(10.0, 0.0), 2.0, Sense::Forward);
        let inner = Segment::circle(Point2::new(10.0, 0.0), 0.5, Sense::Reversed);
        let r = Region::new(vec![outer], vec![vec![inner]], res()).unwrap();
        // The hole is clear of the next ring, so it is a whole circle.
        let s = arrange(&r, 3.5, 3).unwrap().unwrap();
        let (pieces, a) = area(&s, 0..=1);
        assert_eq!(pieces, 1);
        let lens = 8.0 * fmath::acos(3.5 / 4.0) - 0.5 * 3.5 * (16.0_f64 - 3.5 * 3.5).sqrt();
        assert_near(a, 2.0 * (4.0 - 0.25) * PI - lens);
        assert_eq!(s.outlines(&boundary(&s, 0..=1)).unwrap()[0].len(), 3);
    }

    #[test]
    fn a_step_within_the_resolution_and_a_spent_budget_are_refused() {
        let r = disc(10.0, 1.0);
        assert_eq!(
            arrange(&r, res().zone().mm(), 3).unwrap_err(),
            RegionBooleanError::Undecided
        );
        let spent = Stack::new(&r, 1.0, 3, &mut Budget::new(0), &Stop::new());
        assert!(matches!(spent, Err(RegionBooleanError::Exhausted(_))));
    }
}
