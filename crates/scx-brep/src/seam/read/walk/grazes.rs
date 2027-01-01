// Written for solidcorex. Apache-2.0.
//! A few zones on the seam's line are one meeting ([`Walk::grazes`]).
//!
//! How a curve is cut into stretches hangs on its knots and on which end it is read from, and so does
//! what of it is found to lie on the line. So nothing here is measured from a stretch as found. The
//! curve's places on the line are carried on to where it leaves the line, how two of them
//! stand to each other is asked of all that lies between them, and a place is chosen by its distance
//! in space from the two ends of what it stands for.

use std::collections::VecDeque;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;

use super::super::{GRAZE, Halt, PIECE, box_size, part_over, root, sign};
use super::{Beside, Near, PARTS, Walk};
use crate::boundary::part_work;

/// Where the curve is known to have left the line: to this share of a zone.
const FINE: f64 = 1.0 / 64.0;

/// A place on the line: a hit, or a stretch, of the `near`-th of the stretches in the band.
#[derive(Debug, Clone, Copy)]
struct Mark {
    at: [f64; 2],
    near: usize,
}

/// How a mark stands to the next one.
#[derive(Debug, Clone, Copy)]
enum Link {
    /// The curve is on the line all the way.
    Joined,
    /// It is off the line between these two, and nowhere farther than a zone.
    Beside([f64; 2]),
    /// It is farther than a zone somewhere, or the two are more than [`GRAZE`] zones apart in space.
    Apart([f64; 2]),
    /// Neither is known.
    Open,
}

/// How far a stretch of the curve goes from the seam, against a zone of the document.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Depth {
    Within,
    Past,
    Open,
}

/// The boxes `box_of` gives over `[a, b]` as one, each of few `spans` and paid for before it is read.
fn paid_box<T>(
    [a, b]: [f64; 2],
    spans: impl Fn(f64, f64) -> usize,
    box_of: impl Fn(f64, f64) -> T,
    hull: impl Fn(T, T) -> T,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<T, Halt> {
    let mut out: Option<T> = None;
    let mut left: Vec<(f64, f64)> = Vec::new();
    let (mut x, mut y) = (a, b);
    loop {
        let n = spans(x, y).max(1);
        let m = 0.5 * (x + y);
        if n > PIECE && x < m && m < y {
            Halt::charge(budget, stop)?;
            left.push((m, y));
            y = m;
            continue;
        }
        Halt::charge_by(budget, stop, n)?;
        let next = box_of(x, y);
        let all = match out.take() {
            Some(o) => hull(o, next),
            None => next,
        };
        let Some(more) = left.pop() else {
            return Ok(all);
        };
        out = Some(all);
        (x, y) = more;
    }
}

impl Walk<'_> {
    /// The curve's box over `[a, b]`, paid by the spans it reads.
    fn curve_box(
        &self,
        a: f64,
        b: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point3<Ivl>, Halt> {
        let (a, b) = self.wide(a, b);
        let curve: &Curve = self.rail.curve;
        paid_box(
            [a, b],
            |a, b| curve.spans_over(a, b),
            |a, b| curve.enclose_over(a, b),
            |p: Point3<Ivl>, q| Point3::new(p.x.hull(q.x), p.y.hull(q.y), p.z.hull(q.z)),
            budget,
            stop,
        )
    }

    /// The pcurve's box over `[a, b]`, paid by the spans it reads.
    fn pcurve_box(
        &self,
        a: f64,
        b: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point2<Ivl>, Halt> {
        let (a, b) = self.wide(a, b);
        let pcurve: &Curve2 = self.rail.pcurve;
        paid_box(
            [a, b],
            |a, b| part_work(pcurve, a, b),
            |a, b| pcurve.enclose_over(a, b),
            |p: Point2<Ivl>, q| Point2::new(p.x.hull(q.x), p.y.hull(q.y)),
            budget,
            stop,
        )
    }

    /// The stretches of `n` that run along the line: longer than the reach, or the whole curve.
    pub(super) fn runs(
        &self,
        n: &Near,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[f64; 2]>, Halt> {
        let over = self.rail.over;
        let mut out = Vec::new();
        for &[a, b] in &n.flats {
            if a <= over.min() && b >= over.max()
                || a < b && box_size(self.curve_box(a, b, budget, stop)?) > self.piece.reach
            {
                out.push([a, b]);
            }
        }
        Ok(out)
    }

    /// `nears`, those on the line for more than the reach made one place with what lies beside them, where
    /// all of it is a few zones ([`GRAZE`]) and never farther from the seam than one zone: a curve that only
    /// just comes to the line, or bends through it, lies on it that long, and rounding may cut the stretch
    /// in two. The zones are the piece's ([`super::super::SeamPiece`]): the document's in an edit, whatever
    /// accuracy the edges have. How long all of it is, is the diagonal of the box about it.
    ///
    /// Two places belong together where the curve between them is proved within a zone of the seam, the
    /// gaps included, and apart where it is proved farther somewhere or they are more than [`GRAZE`]
    /// zones apart. Where neither is known nothing is made of either. What belongs together is one
    /// place only where the curve is off the line on a known side before and after and it is beside the
    /// piece's inside; else all of it stays as it is. The two sides say whether it is a touch or a
    /// crossing. A crossing is where the curve changes sides, the middle one of them where it does so more
    /// than once; a touch is midway, in space, between the ends of what is on the line.
    // perf: a unit for each place on the line; for one there longer than the reach some tens of boxes each
    // way to where it leaves the line, and as many to the next. Each box is paid by its spans, and what lies
    // between two places is read for those two alone.
    pub(super) fn grazes(
        &self,
        nears: Vec<Near>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Near>, Halt> {
        // The chart alone does not say how long a run is there.
        if self.chart || nears.is_empty() {
            return Ok(nears);
        }
        let mut marks: Vec<Mark> = Vec::new();
        let mut long: Vec<usize> = Vec::new();
        for (near, n) in nears.iter().enumerate() {
            Halt::charge(budget, stop)?;
            let mut hits = n.hits.iter().copied().peekable();
            let hit = |t: f64| Mark { at: [t, t], near };
            for &at in &n.flats {
                while let Some(t) = hits.next_if(|&t| t < at[0]) {
                    self.mark(hit(t), &mut marks, &mut long, budget, stop)?;
                }
                while hits.next_if(|&t| t <= at[1]).is_some() {
                    Halt::charge(budget, stop)?;
                }
                self.mark(Mark { at, near }, &mut marks, &mut long, budget, stop)?;
            }
            for t in hits {
                self.mark(hit(t), &mut marks, &mut long, budget, stop)?;
            }
        }
        if long.is_empty() {
            return Ok(nears);
        }
        let mut links: Vec<Option<Link>> = vec![None; marks.len()];
        // What is one place, each with the first and the last of its `nears`.
        let mut found: Vec<([usize; 2], Near)> = Vec::new();
        let mut past = 0;
        for i in long {
            // One group is read once, from the first long mark in it.
            if i < past {
                continue;
            }
            let (mut first, mut last) = (i, i);
            while last + 1 < marks.len() {
                match self.linked(last, &marks, &mut links, budget, stop)? {
                    Link::Joined | Link::Beside(_) => last += 1,
                    Link::Apart(_) | Link::Open => break,
                }
            }
            past = last + 1;
            while let Some(before) = first.checked_sub(1) {
                match self.linked(before, &marks, &mut links, budget, stop)? {
                    Link::Joined | Link::Beside(_) => first = before,
                    Link::Apart(_) | Link::Open => break,
                }
            }
            found.extend(self.graze([first, last], &nears, &marks, &links, budget, stop)?);
        }
        let mut out = Vec::new();
        let mut left = nears.into_iter().enumerate().peekable();
        for ([first, last], one) in found {
            while let Some((_, n)) = left.next_if(|(i, _)| *i < first) {
                out.push(n);
            }
            while left.next_if(|(i, _)| *i <= last).is_some() {}
            out.push(one);
        }
        out.extend(left.map(|(_, n)| n));
        Ok(out)
    }

    /// `mark` into `marks`, and its index into `long` where the curve may be on the line there for longer
    /// than the reach.
    fn mark(
        &self,
        mark: Mark,
        marks: &mut Vec<Mark>,
        long: &mut Vec<usize>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Halt> {
        Halt::charge(budget, stop)?;
        let [a, b] = mark.at;
        let over = self.rail.over;
        // On it for longer than the reach, it is so a quarter of that before or after.
        let speed = self.rail.curve.jet::<1>(a, Approach::Above).d[0].length();
        let step = 0.25 * self.piece.reach / speed;
        let near = |t: f64| {
            let t = if t.is_finite() {
                over.clamp_value(t)
            } else {
                a
            };
            let d = self.d(t);
            d.abs() <= self.flat(Ivl::from(self.at + d), Ivl::from(self.w(t)))
        };
        if a < b || near(a - step) || near(a + step) {
            long.push(marks.len());
        }
        marks.push(mark);
        Ok(())
    }

    /// How the `i`-th of the `marks` stands to the next: read once.
    fn linked(
        &self,
        i: usize,
        marks: &[Mark],
        links: &mut [Option<Link>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Link, Halt> {
        let (Some(a), Some(b), Some(link)) = (marks.get(i), marks.get(i + 1), links.get_mut(i))
        else {
            return Ok(Link::Open);
        };
        if let Some(known) = link {
            return Ok(*known);
        }
        let (from, to) = (a.at[1], b.at[0]);
        let new = if let Some(x) = self.leaves(from, to, budget, stop)? {
            // Read from the other side it leaves the line as well.
            let ends = [x, self.leaves(to, from, budget, stop)?.unwrap_or(to)];
            let far = (self.point(ends[1]) - self.point(ends[0])).length();
            if far > GRAZE * self.piece.zone {
                Link::Apart(ends)
            } else {
                match self.depth(from, to, budget, stop)? {
                    Depth::Within => Link::Beside(ends),
                    Depth::Past => Link::Apart(ends),
                    Depth::Open => Link::Open,
                }
            }
        } else {
            Link::Joined
        };
        *link = Some(new);
        Ok(new)
    }

    /// How far from `from`, where it is on the line, the curve stays on it towards `to`, to [`FINE`] of a
    /// zone: `None` where it does all the way.
    fn leaves(
        &self,
        from: f64,
        to: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Halt> {
        let k = self.line.across;
        let fine = FINE * self.piece.zone;
        // The nearest on top.
        let mut left = vec![(from, to)];
        while let Some((x, y)) = left.pop() {
            let (a, b) = (x.min(y), x.max(y));
            if a >= b {
                continue;
            }
            let p = self.pcurve_box(a, b, budget, stop)?;
            let (c, w) = (part_over(p, k), part_over(p, 1 - k));
            let d = c - Ivl::from(self.at);
            if d.is_finite() && d.mag() <= self.flat(c, w) {
                continue;
            }
            let m = 0.5 * (a + b);
            if m <= a
                || m >= b
                || (self.point(b) - self.point(a)).length() <= fine
                    && box_size(self.curve_box(a, b, budget, stop)?) <= fine
            {
                return Ok(Some(x));
            }
            left.extend([(m, y), (x, m)]);
        }
        Ok(None)
    }

    /// The most a point of the curve over `[a, b]` may be from the seam, the pcurve there in `p`: as
    /// [`Walk::touches`] has it. Infinite where that has no bound.
    pub(super) fn farthest(&self, [a, b]: [f64; 2], p: Point2<Ivl>) -> f64 {
        let k = self.line.across;
        let off = (part_over(p, k) - Ivl::from(self.at)).mag() + self.line.loose;
        if !off.is_finite() || self.any_turn(off) {
            return f64::INFINITY;
        }
        let c = Ivl::new((self.at - off).next_down(), (self.at + off).next_up());
        let speed = self.speeds.over(c, part_over(p, 1 - k));
        let far = Ivl::from(off.next_up()) * Ivl::from(speed.whole)
            + Ivl::from(self.step(k, c))
            + Ivl::from(self.gap_over(a, b))
            + Ivl::from(self.own);
        if far.hi.is_nan() {
            f64::INFINITY
        } else {
            far.hi
        }
    }

    /// Whether the curve at `t` is proved farther than a zone from the seam's line.
    fn past_a_zone(&self, t: f64) -> bool {
        let k = self.line.across;
        let p = self.over(t, t);
        let c = part_over(p, k);
        let off = ((c - Ivl::from(self.at)).mig() - self.line.loose).next_down();
        // A quarter of a turn off, the line's next copy may be the nearer.
        if !(off > 0.0 && off.is_finite()) || self.any_turn(2.0 * off) {
            return false;
        }
        let loose = self.line.loose;
        let c = c.hull(Ivl::new(
            (self.at - loose).next_down(),
            (self.at + loose).next_up(),
        ));
        let speed = self.speeds.over(c, part_over(p, 1 - k));
        let far = Ivl::from(off) * Ivl::from(speed.off.lo)
            - Ivl::from(self.step(k, c))
            - Ivl::from(self.gap)
            - Ivl::from(self.own);
        far.lo > self.piece.zone
    }

    /// How far the curve over `[a, b]` goes from the seam.
    // perf: the widest boxes first, so that a place far off is found soon; no more of them are cut than
    // there are spans and a few.
    fn depth(&self, a: f64, b: f64, budget: &mut Budget, stop: &Stop) -> Result<Depth, Halt> {
        let mut left = VecDeque::from([(a, b)]);
        let most = 8 * PARTS as usize + 4 * part_work(self.rail.pcurve, a, b);
        let mut cuts = 0;
        while let Some((a, b)) = left.pop_front() {
            let p = self.pcurve_box(a, b, budget, stop)?;
            if self.farthest([a, b], p) <= self.piece.zone {
                continue;
            }
            let m = 0.5 * (a + b);
            if self.past_a_zone(m) {
                return Ok(Depth::Past);
            }
            cuts += 1;
            if cuts > most || m <= a || m >= b {
                return Ok(Depth::Open);
            }
            left.extend([(a, m), (m, b)]);
        }
        Ok(Depth::Within)
    }

    /// The marks from `first` to `last`, that belong together, as one place, with the first and the last of
    /// their `nears`; `None` where they are not known to be one, or none is on the line for longer than the
    /// reach.
    fn graze(
        &self,
        [first, last]: [usize; 2],
        nears: &[Near],
        marks: &[Mark],
        links: &[Option<Link>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<([usize; 2], Near)>, Halt> {
        let (Some(ours), Some(between)) = (marks.get(first..=last), links.get(first..last)) else {
            return Ok(None);
        };
        let (Some(from), Some(to)) = (ours.first(), ours.last()) else {
            return Ok(None);
        };
        let of = [from.near, to.near];
        let before = first.checked_sub(1);
        let link = |i: Option<usize>| i.and_then(|i| links.get(i).copied().flatten());
        let (left, right) = (link(before), link(Some(last)));
        // A stretch in the band is in it whole or not at all, and where it is not known whether a
        // neighbour belongs to it this is not either.
        let shared = before
            .and_then(|i| marks.get(i))
            .is_some_and(|m| m.near == of[0])
            || marks.get(last + 1).is_some_and(|m| m.near == of[1]);
        if shared || matches!(left, Some(Link::Open)) || matches!(right, Some(Link::Open)) {
            return Ok(None);
        }
        let Some(group) = nears.get(of[0]..=of[1]) else {
            return Ok(None);
        };
        let (Some(head), Some(tail)) = (group.first(), group.last()) else {
            return Ok(None);
        };
        let mut band = 0.0_f64;
        for n in group {
            Halt::charge(budget, stop)?;
            if n.lost {
                return Ok(None);
            }
            band = band.max(n.band);
        }
        let beside = [head.beside[0], tail.beside[1]];
        let [Beside::Side(mut side), Beside::Side(after)] = beside else {
            return Ok(None);
        };
        if self.any_turn(band) {
            return Ok(None);
        }
        // Where the curve comes to the line and where it leaves it for good.
        let over = self.rail.over;
        let start = match left {
            Some(Link::Apart([_, x])) => Some(x),
            _ => self.leaves(from.at[0], over.min(), budget, stop)?,
        };
        let end = match right {
            Some(Link::Apart([x, _])) => Some(x),
            _ => self.leaves(to.at[1], over.max(), budget, stop)?,
        };
        let (Some(start), Some(end)) = (start, end) else {
            return Ok(None);
        };
        // The stretches on the line, each with the curve's side after it.
        let mut stretches: Vec<([f64; 2], f64)> = Vec::new();
        let mut x = start;
        for link in between {
            Halt::charge(budget, stop)?;
            match link {
                Some(Link::Joined) => {}
                Some(Link::Beside([p, q])) => {
                    stretches.push(([x, *p], sign(self.d(0.5 * (p + q)))));
                    x = *q;
                }
                _ => return Ok(None),
            }
        }
        stretches.push(([x, end], after));
        let reach = self.piece.reach;
        let mut long = stretches
            .iter()
            .any(|([p, q], _)| (self.point(*q) - self.point(*p)).length() > reach);
        for n in group {
            long = long || !self.runs(n, budget, stop)?.is_empty();
        }
        let [a, b] = [head.over[0].min(start), tail.over[1].max(end)];
        if !long
            || box_size(self.curve_box(start, end, budget, stop)?) > GRAZE * self.piece.zone
            || !self.inside_box([a, b], self.pcurve_box(a, b, budget, stop)?)
            || self.depth(a, b, budget, stop)? != Depth::Within
        {
            return Ok(None);
        }
        stretches.retain(|(_, to)| {
            let crossed = *to != side;
            side = *to;
            crossed
        });
        let [p, q] = match stretches.get(stretches.len() / 2) {
            Some(&(at, _)) if stretches.len() % 2 == 1 => at,
            _ => [start, end],
        };
        let at = self.midway(p, q);
        Ok(Some((
            of,
            Near {
                over: [a, b],
                beside,
                hits: vec![at],
                flats: Vec::new(),
                lost: false,
                low: [at, 0.0],
                band,
                one: true,
            },
        )))
    }

    /// The place between `a` and `b` as far in space from the one as from the other.
    fn midway(&self, a: f64, b: f64) -> f64 {
        let (p, q) = (self.point(a), self.point(b));
        if a >= b || (p - q).length() <= 0.0 {
            return 0.5 * (a + b);
        }
        let nearer = |t: f64| {
            let x = self.point(t);
            (x - p).length() - (x - q).length()
        };
        root(nearer, a, b)
    }
}
