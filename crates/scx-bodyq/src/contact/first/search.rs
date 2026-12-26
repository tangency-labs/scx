// Written for solidcorex. Apache-2.0.
//! The search along the way ([`walk`]).
//!
//! The way is cut into spans, and a span carries the pairs of parts that are not proved apart all
//! over it. The spans are taken from the start on, so what lies before the one at hand is proved
//! clear, and the first span in which a pair stays within the clearance holds the first place.
//!
//! A pair that is not proved apart over a span is cut further or left for the span's halves. Where
//! two points of the pair at the middle of the span are farther apart than the bound there says, by
//! more than the motion over the span takes off it, the bound is loose and the parts are cut; else
//! the span is too long.

use std::collections::{BTreeMap, BTreeSet, BinaryHeap};

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, UvSide};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::vector3d::Vec3;
use scx_surface::Short;

use super::super::{Cell, Of, Part, Piece, ROUND, Sides, piece, split, tops, trim};
use super::apart::{Apart, By, Look, Pair, Span, look, size, towards};
use super::cross::crosses;
use super::near::{Near, On, near, onto};
use super::strike::{Strike, Ways, strike};
use super::travel::Travel;
use crate::error::{BodyqDefect, BodyqError};

/// A span is not cut finer than moves a point by this many roundings: its two ends are one place.
const FINE: f64 = 64.0;

/// The share of the aim a span is cut to before a meeting is looked for in it.
const SHARE: f64 = 0.25;

/// The pairs of a span that a meeting is looked for in, the nearest first.
const TRIED: usize = 8;

/// The ways beside two points on edges that run along each other, as shares of the aim, and how
/// many spans in a row are looked at so.
const BESIDE: [f64; 2] = [0.125, 1.0 / 64.0];
const BESIDE_SPANS: u32 = 3;

/// The share of the gap that a bound and what the parts are wide along it must come to, to say
/// which of them to cut.
const TELLS: f64 = 0.5;

/// The share of its size that a part counts for beside its width, when one of two is cut.
const SIZED: f64 = 0.25;

/// The most pairs held at once, those of the spans that wait among them: a resource policy as
/// [`super::super::MOST_WAITING`].
pub(super) const MOST_HELD: usize = 1 << 20;

/// What a walk proves the pairs to be past.
#[derive(Clone, Copy)]
pub(super) enum Goal {
    /// The clearance: the walk ends at the first place that is not.
    Clear(f64),
    /// The least gap on the way less a width, with the gap at the nearest place known so far: the
    /// walk goes on where a nearer one is found.
    Least { floor: f64, width: f64 },
}

/// How a walk ended.
pub(super) enum End<'a> {
    /// The whole way is proved past the goal. The least of the bounds that prove it, and the
    /// nearest real pair met with its place.
    Clear {
        least: f64,
        nearest: Option<(f64, Near<'a>)>,
    },
    /// The first place is after `from` and no later than that of `near`.
    Met { from: f64, near: (f64, Near<'a>) },
    /// The way is proved up to a place and no farther. Where the least gap is asked, no gap on the
    /// whole way is under `least`.
    Short {
        to: f64,
        least: f64,
        near: Option<(f64, Near<'a>)>,
        why: Short,
    },
}

/// A part, how far what it stands for may stand off it, and the face whose boundary it is for.
type Made<'a> = (Part<'a>, f64, Option<FaceId>);

/// One body in the search.
pub(super) struct Body<'a> {
    of: &'a Brep,
    sides: Sides<'a>,
    /// The part that stands for each edge and its faces' trims: its own piece with how far these
    /// may stand off it, or where that is not proved all of them. `None` where one has no box.
    edges: BTreeMap<EdgeId, Option<(Part<'a>, f64)>>,
}

impl<'a> Body<'a> {
    pub(super) fn new(body: &'a Brep) -> Self {
        Self {
            of: body,
            sides: Sides::default(),
            edges: BTreeMap::new(),
        }
    }

    /// The part that stands for the whole of `edge`, and how far the trims along it may stand off
    /// it.
    fn edge(
        &mut self,
        edge: Edge<'a>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Part<'a>, f64)>, BodyqError> {
        if let Some(e) = self.edges.get(&edge.id()) {
            return Ok(*e);
        }
        budget.charge(1)?;
        let zone = self.of.resolution().zone();
        let made = match trim::rim(edge, None) {
            Some(Part::Rim(r)) => {
                let r = self.sides.measured(&r, zone, budget, stop)?.unwrap_or(r);
                Some(r.off_edge().unwrap_or((Part::Rim(r), 0.0)))
            }
            other => other.map(|p| (p, 0.0)),
        };
        self.edges.insert(edge.id(), made);
        Ok(made)
    }

    /// The parts the search starts from.
    fn tops(&mut self, budget: &mut Budget, stop: &Stop) -> Result<Vec<Made<'a>>, BodyqError> {
        let mut out = Vec::new();
        for top in tops(self.of, None)? {
            if let Part::Cell(c) = &top {
                self.loose(c, &mut out, budget, stop)?;
            }
            out.push((top, 0.0, None));
        }
        Ok(out)
    }

    /// The parts `part` is cut into, and with the cells of a face the edges that stand off it: they
    /// are of the boundary and no cell holds them.
    fn kids(
        &mut self,
        part: &Part<'a>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Made<'a>>>, BodyqError> {
        let Some(kids) = split(part, Some(self.of), budget, &mut self.sides, stop)? else {
            return Ok(None);
        };
        let mut out = Vec::with_capacity(kids.len());
        for kid in kids {
            if let (Part::Node(_), Part::Cell(c)) = (part, &kid) {
                self.loose(c, &mut out, budget, stop)?;
            }
            out.push((kid, 0.0, None));
        }
        Ok(Some(out))
    }

    /// The edges of the face of `c` that stand off it.
    fn loose(
        &mut self,
        c: &Cell<'a>,
        out: &mut Vec<Made<'a>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BodyqError> {
        for u in c.face.uses() {
            if trim::stray_of(u.edge(), None) == 0.0 {
                continue;
            }
            let Some((p, off)) = self.edge(u.edge(), budget, stop)? else {
                let edge = u.edge().id();
                return Err(BodyqError::Defect(BodyqDefect::NoEdgeBox { edge }));
            };
            out.push((p, off, Some(c.face.id())));
        }
        Ok(())
    }

    /// The edges of the face of `c` that may be in the cell: they stand for it once no point inside
    /// the face can be nearest. `None` where one has no box, or no proof of how far its trim is.
    fn rim(
        &mut self,
        c: &Cell<'a>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<(Part<'a>, f64)>>, BodyqError> {
        let mut out: Vec<(EdgeId, Part<'a>, f64)> = Vec::new();
        if c.side == UvSide::Inside {
            return Ok(Some(Vec::new()));
        }
        for u in c.face.uses() {
            let id = u.edge().id();
            if out.iter().any(|(e, ..)| *e == id) {
                continue;
            }
            let Some((p, off)) = self.edge(u.edge(), budget, stop)? else {
                return Ok(None);
            };
            let by = off + 4.0 * ROUND * c.bx.max_dimension();
            if p.bx()
                .expanded(by)
                .is_none_or(|b| b.intersect(c.bx).is_some())
            {
                out.push((id, p, off));
            }
        }
        Ok(Some(out.into_iter().map(|(_, p, off)| (p, off)).collect()))
    }
}

/// What a search asks: the two bodies, the way, and the pairs of faces left out of it.
pub(super) struct Search<'a, 't> {
    pub(super) a: Body<'a>,
    pub(super) b: Body<'a>,
    pub(super) there: &'t Travel,
    pub(super) back: &'t Travel,
    pub(super) out: &'t BTreeSet<(FaceId, FaceId)>,
    /// The largest coordinate of the two bodies.
    pub(super) size: f64,
    /// The longest path of a point of the second body over the whole way.
    pub(super) path: f64,
    /// The longest path a point may go between the two ends of the answer.
    pub(super) aim: f64,
    /// The most pairs held at once ([`MOST_HELD`]).
    pub(super) most: usize,
}

/// A pair waiting in a span.
struct Held<'a> {
    apart: Apart,
    seq: u64,
    pair: Pair<'a>,
}

impl PartialEq for Held<'_> {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o).is_eq()
    }
}

impl Eq for Held<'_> {}

impl PartialOrd for Held<'_> {
    fn partial_cmp(&self, o: &Self) -> Option<core::cmp::Ordering> {
        Some(self.cmp(o))
    }
}

impl Ord for Held<'_> {
    /// Reversed, so the heap gives the pair first that is likely the nearest: by its bound, and
    /// some of what cutting it may gain.
    fn cmp(&self, o: &Self) -> core::cmp::Ordering {
        o.apart
            .likely()
            .total_cmp(&self.apart.likely())
            .then_with(|| o.seq.cmp(&self.seq))
    }
}

/// What a walk has found so far.
struct Found<'a> {
    goal: Goal,
    /// The least of the bounds of the pairs proved past the goal.
    least: f64,
    /// The bound of the span at hand, which is no more than that of any span still waiting where
    /// the least gap is asked.
    waiting: f64,
    /// Where the least gap is asked, the least bound of a place that no cutting raises to the goal.
    stuck: f64,
    /// The nearest real pair, and its place.
    nearest: Option<(f64, Near<'a>)>,
    /// A place at which the bodies are proved within the clearance.
    met: Option<(f64, Near<'a>)>,
    /// The direction the bodies were last nearest along.
    hint: Option<Vec3>,
}

impl<'a> Found<'a> {
    /// The distance a pair must be proved past.
    fn past(&self) -> f64 {
        match self.goal {
            Goal::Clear(c) => c,
            Goal::Least { floor, width } => {
                let nearest = self.nearest.as_ref().map_or(f64::INFINITY, |(_, n)| n.gap);
                floor.max(self.stuck.min(nearest - width))
            }
        }
    }

    fn saw(&mut self, at: f64, near: &Near<'a>) {
        self.hint = near.line().or(self.hint);
        if !near.is_real() {
            return;
        }
        if self.nearest.as_ref().is_none_or(|(_, n)| near.gap < n.gap) {
            self.nearest = Some((at, *near));
        }
        if let Goal::Clear(c) = self.goal
            && near.gap <= c
        {
            self.meets(at, near);
        }
    }

    fn meets(&mut self, at: f64, near: &Near<'a>) {
        if self.met.as_ref().is_none_or(|(s, _)| at < *s) {
            self.met = Some((at, *near));
        }
    }
}

/// A span of the way and the pairs not proved apart over the span it is half of, which are proved
/// `bound` apart.
struct Todo<'a> {
    from: f64,
    to: f64,
    bound: f64,
    pairs: Vec<Pair<'a>>,
}

/// A pair that is not proved past the goal all over a span.
struct Left<'a> {
    pair: Pair<'a>,
    /// How far apart it is proved.
    all: f64,
    /// Two of its points at the middle of the span, and how far apart they are.
    near: Option<Near<'a>>,
}

impl Left<'_> {
    fn gap(&self) -> f64 {
        self.near.as_ref().map_or(f64::INFINITY, |n| n.gap)
    }
}

/// The span to look at next: the first of the way, or with `nearest` the one with the least bound.
fn next<'a>(stack: &mut Vec<Todo<'a>>, nearest: bool) -> Option<Todo<'a>> {
    if !nearest {
        return stack.pop();
    }
    let by = |(_, x): &(usize, &Todo<'a>), (_, y): &(usize, &Todo<'a>)| {
        x.bound.total_cmp(&y.bound).then(x.from.total_cmp(&y.from))
    };
    let (i, _) = stack.iter().enumerate().min_by(by)?;
    Some(stack.swap_remove(i))
}

impl<'a> Search<'a, '_> {
    /// Walks the way from `from` to `to`. `nearest` is what an earlier walk found.
    pub(super) fn walk(
        &mut self,
        [from, to]: [f64; 2],
        goal: Goal,
        nearest: Option<&(f64, Near<'a>)>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<End<'a>, BodyqError> {
        let mut found = Found {
            goal,
            least: f64::INFINITY,
            waiting: 0.0,
            stuck: f64::INFINITY,
            nearest: nearest.copied(),
            met: None,
            hint: None,
        };
        let mut done = from;
        let got = self.spans([from, to], &mut found, &mut done, budget, stop);
        match got {
            Ok(end) => Ok(end),
            Err(e) => Ok(End::Short {
                to: done,
                least: found.least.min(found.waiting),
                near: found.met.or(found.nearest),
                why: why(e)?,
            }),
        }
    }

    fn spans(
        &mut self,
        [from, to]: [f64; 2],
        found: &mut Found<'a>,
        done: &mut f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<End<'a>, BodyqError> {
        let mut first = Vec::new();
        let tops_b = self.b.tops(budget, stop)?;
        for (a, off_a, via_a) in self.a.tops(budget, stop)? {
            stop.check()?;
            for (b, off_b, via_b) in &tops_b {
                let pair = Pair {
                    a,
                    b: *b,
                    off: off_a + off_b,
                    via: [via_a, *via_b],
                    line: None,
                };
                if self.asked(&pair) {
                    self.has_room(first.len(), budget)?;
                    first.push(pair);
                }
            }
        }
        let mut stack = Vec::new();
        let nearest = matches!(found.goal, Goal::Least { .. });
        let bound = 0.0;
        if nearest {
            // (a gap that opens or closes all along is least at an end)
            for at in [from, to] {
                let pairs = first.clone();
                stack.push(Todo {
                    from: at,
                    to: at,
                    bound,
                    pairs,
                });
            }
        }
        let pairs = first;
        stack.push(Todo {
            from,
            to,
            bound,
            pairs,
        });
        let fine = FINE * ROUND * (self.size + self.path);
        let mut beside = 0;
        while let Some(todo) = next(&mut stack, nearest) {
            stop.check()?;
            let Todo {
                from,
                to,
                bound,
                pairs,
            } = todo;
            found.waiting = bound;
            if bound > found.past() {
                found.least = found.least.min(bound);
                continue;
            }
            let middle = 0.5 * (from + to);
            let width = (to - from) * self.path;
            let waiting = stack.iter().map(|t: &Todo<'a>| t.pairs.len()).sum();
            let mut left = self.span([from, to], (pairs, waiting), fine, found, budget, stop)?;
            if left.is_empty() {
                *done = to;
                continue;
            }
            left.sort_by(|x, y| x.gap().total_cmp(&y.gap()));
            if let Goal::Clear(clearance) = found.goal {
                let near_enough = |found: &Found<'a>| {
                    let (at, near) = found.met.as_ref()?;
                    ((at - from) * self.path <= self.aim).then_some(End::Met {
                        from,
                        near: (*at, *near),
                    })
                };
                if clearance <= fine
                    && from < to
                    && near_enough(found).is_none()
                    && width <= SHARE * self.aim
                {
                    let by = (beside < BESIDE_SPANS).then_some(BESIDE);
                    self.strikes(&left, [from, to], by, found, budget, stop)?;
                    beside += 1;
                }
                if let Some(end) = near_enough(found) {
                    return Ok(end);
                }
            }
            let least = left.iter().map(|l| l.all).fold(f64::INFINITY, f64::min);
            let bound = bound.max(least);
            if width <= fine || !(from < middle && middle < to) {
                if nearest {
                    found.stuck = found.stuck.min(bound);
                    found.least = found.least.min(bound);
                    continue;
                }
                let near = left.iter().find_map(|l| l.near);
                return Ok(End::Short {
                    to: from,
                    least: found.least.min(bound),
                    near: near.map(|n| (middle, n)).or(found.nearest),
                    why: Short::Precision,
                });
            }
            let pairs: Vec<Pair<'a>> = left.into_iter().map(|l| l.pair).collect();
            let met = found.met.as_ref().map(|(at, _)| *at);
            if let Some(at) = met.filter(|at| from < *at && *at <= middle) {
                stack.push(Todo {
                    from,
                    to: at,
                    bound,
                    pairs,
                });
                continue;
            }
            stack.push(Todo {
                from: middle,
                to,
                bound,
                pairs: pairs.clone(),
            });
            stack.push(Todo {
                from,
                to: middle,
                bound,
                pairs,
            });
        }
        Ok(End::Clear {
            least: found.least,
            nearest: found.nearest,
        })
    }

    /// Whether one more pair can be held beside `held`; the budget counts as run out where none can.
    fn has_room(&self, held: usize, budget: &Budget) -> Result<(), BodyqError> {
        if held < self.most {
            return Ok(());
        }
        Err(BodyqError::Exhausted {
            limit: budget.limit(),
        })
    }

    /// The pairs not proved past the goal all over the span, `waiting` more being held for others.
    fn span(
        &mut self,
        [from, to]: [f64; 2],
        (pairs, waiting): (Vec<Pair<'a>>, usize),
        fine: f64,
        found: &mut Found<'a>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Left<'a>>, BodyqError> {
        let span = Span::new(self.there, self.back, [from, to], self.size);
        let middle = 0.5 * (from + to);
        let long = (to - from) * self.path > fine;
        let by = if from < to { By::Way } else { By::Place };
        let mut heap = BinaryHeap::new();
        let mut seq = 0;
        let mut seen = BTreeSet::new();
        let mut fresh = pairs;
        let mut left = Vec::new();
        // whether two points are found that the span is too long for
        let mut settled = false;
        loop {
            while let Some(pair) = fresh.pop() {
                stop.check()?;
                budget.charge(1)?;
                let held = waiting + fresh.len() + heap.len() + left.len();
                self.has_room(held, budget)?;
                let mut got = look(&pair, &span, found.past(), found.hint, by);
                let sides: &[usize] = match got {
                    Some(Look::Aside(0)) => &[0],
                    Some(Look::Aside(_)) => &[1],
                    Some(Look::Ends) => &[0, 1],
                    _ => &[],
                };
                if !sides.is_empty() {
                    if let Some(edges) = self.aside(&pair, sides, &mut seen, budget, stop)? {
                        fresh.extend(edges);
                        continue;
                    }
                    // (the cells close on such a pair by themselves, at more work)
                    got = look(&pair, &span, found.past(), found.hint, By::Bounds);
                }
                let apart = match got {
                    Some(Look::Apart(a)) => a,
                    _ => Apart::unknown(&pair),
                };
                if apart.all > found.past() {
                    found.least = found.least.min(apart.all);
                    continue;
                }
                heap.push(Held { apart, seq, pair });
                seq += 1;
            }
            let Some(Held {
                mut apart,
                mut pair,
                ..
            }) = heap.pop()
            else {
                break;
            };
            stop.check()?;
            // (the goal may have come down since)
            if apart.all > found.past() {
                found.least = found.least.min(apart.all);
                continue;
            }
            // (or the first place is not past the middle)
            if settled || found.met.as_ref().is_some_and(|(at, _)| *at <= middle) {
                let (all, near) = (apart.all, None);
                left.push(Left { pair, all, near });
                continue;
            }
            // (a bound that ends at 0 does not say what the motion takes)
            let near = match near(&pair, &span, budget, stop)? {
                Some(n) if !n.is_real() => Some(self.mended(&pair, n, &span, budget, stop)?),
                n => n,
            };
            if let Some(n) = &near {
                found.saw(middle, n);
                if matches!(found.goal, Goal::Clear(c) if c <= fine)
                    && n.is_real()
                    && crosses(n, middle, self.ways(), budget)?
                {
                    found.meets(middle, n);
                    let all = apart.all;
                    left.push(Left { pair, all, near });
                    continue;
                }
            }
            if let Some(n) = near.as_ref().and_then(Near::line) {
                pair.line = Some(n);
                towards(&pair, &span, n, &mut apart);
                if apart.all > found.past() {
                    found.least = found.least.min(apart.all);
                    continue;
                }
            }
            let gap = near.as_ref().map_or(0.0, |n| n.gap);
            let close = near.as_ref().is_some_and(Near::is_close);
            let mut moves = apart.mid - apart.all;
            if apart.all <= 0.0 {
                moves = moves.max(match &near {
                    Some(n) if close => n.closes(&span.b),
                    _ => span.b.far(span.b.point(pair.b.bx().mid())),
                });
            }
            // Two points of the bodies that come within the goal while they close in at their speed
            // there: no cutting proves this span, and what is left waits for its halves.
            if close
                && found.past().is_finite()
                && near
                    .as_ref()
                    .is_some_and(|n| gap - n.closes(&span.b) <= found.past() + fine)
            {
                let all = apart.all;
                left.push(Left { pair, all, near });
                settled = true;
                continue;
            }
            // what cutting the parts may gain, and what is lost of it to the motion or to rounding
            let loose = if close {
                gap - apart.mid
            } else {
                apart.width().max(gap - apart.mid)
            };
            let cut = loose > if long { moves.max(fine) } else { fine };
            let kids = if cut {
                self.cut(&pair, &apart, near.as_ref(), budget, stop)?
            } else {
                None
            };
            if let Some(kids) = kids {
                fresh.extend(kids);
            } else {
                let all = apart.all;
                left.push(Left { pair, all, near });
            }
        }
        Ok(left)
    }

    /// The pairs a pair is cut into, at the part that the bound loses the most by: the one that is
    /// wider along the direction of the bound, its size counting for a little too.
    fn cut(
        &mut self,
        pair: &Pair<'a>,
        apart: &Apart,
        near: Option<&Near<'a>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Pair<'a>>>, BodyqError> {
        // (a bound that would not come near the gap by cutting the parts it reads as wide says
        // nothing of what to cut: a wall's axis, say, where the rest of its round is open)
        let tells = near.is_none_or(|n| apart.mid + apart.width() > TELLS * n.gap);
        let [wide_a, wide_b] = if tells { apart.wide } else { [0.0; 2] };
        let loses = |part: &Part<'a>, wide: f64| wide + SIZED * size(&part.bx());
        let first = loses(&pair.a, wide_a) >= loses(&pair.b, wide_b);
        for of_a in [first, !first] {
            let (body, part) = if of_a {
                (&mut self.a, &pair.a)
            } else {
                (&mut self.b, &pair.b)
            };
            let Some(kids) = body.kids(part, budget, stop)? else {
                continue;
            };
            let mut out = Vec::with_capacity(kids.len());
            for (kid, off, via) in kids {
                let mut p = *pair;
                let (part, face) = if of_a {
                    (&mut p.a, &mut p.via[0])
                } else {
                    (&mut p.b, &mut p.via[1])
                };
                *part = kid;
                *face = via.or(*face);
                p.off += off;
                if self.asked(&p) {
                    out.push(p);
                }
            }
            return Ok(Some(out));
        }
        Ok(None)
    }

    /// Whether a pair is asked about: not where its two faces are left out.
    fn asked(&self, p: &Pair<'a>) -> bool {
        if self.out.is_empty() {
            return true;
        }
        let face = |part: &Part<'a>, via: Option<FaceId>| match part {
            Part::Cell(c) => Some(c.face.id()),
            _ => via,
        };
        match (face(&p.a, p.via[0]), face(&p.b, p.via[1])) {
            (Some(a), Some(b)) => !self.out.contains(&(a, b)),
            _ => true,
        }
    }

    /// The pairs that stand for one whose cells on `sides` have no nearest point inside their
    /// faces: the edges of each there against the other part. Each is given once a span.
    fn aside(
        &mut self,
        pair: &Pair<'a>,
        sides: &[usize],
        seen: &mut BTreeSet<[Key; 2]>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Pair<'a>>>, BodyqError> {
        let mut out = Vec::new();
        for &side in sides {
            let (body, part) = if side == 0 {
                (&mut self.a, &pair.a)
            } else {
                (&mut self.b, &pair.b)
            };
            let (ends, face) = match part {
                Part::Cell(c) => (body.rim(c, budget, stop)?, Some(c.face.id())),
                Part::Piece(e) => (tips(e), None),
                _ => (None, None),
            };
            let Some(ends) = ends else {
                return Ok(None);
            };
            for (end, off) in ends {
                let mut p = *pair;
                if side == 0 {
                    p.a = end;
                    p.via[0] = face.or(p.via[0]);
                } else {
                    p.b = end;
                    p.via[1] = face.or(p.via[1]);
                }
                p.off += off;
                if self.out.is_empty() {
                    p.via = [None; 2];
                }
                let fresh = match (key(&p.a, p.via[0]), key(&p.b, p.via[1])) {
                    (Some(a), Some(b)) => seen.insert([a, b]),
                    _ => true,
                };
                if fresh {
                    out.push(p);
                }
            }
        }
        Ok(Some(out))
    }

    /// `near` with each point that is not proved to be of its face put on the face's nearest edge
    /// there, for a cell that lies across its face's boundary.
    fn mended(
        &mut self,
        pair: &Pair<'a>,
        mut near: Near<'a>,
        span: &Span<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Near<'a>, BodyqError> {
        for side in [0, 1] {
            let (body, part, on, to) = if side == 0 {
                (&mut self.a, &pair.a, near.a, near.moved)
            } else {
                let to = span.b.point_back(near.a.point);
                (&mut self.b, &pair.b, near.b, to)
            };
            let Part::Cell(c) = part else { continue };
            if on.real {
                continue;
            }
            let Some(edges) = body.rim(c, budget, stop)? else {
                continue;
            };
            let mut best: Option<On<'a>> = None;
            for (edge, _) in &edges {
                let Some(q) = onto(edge, to, budget, stop)? else {
                    continue;
                };
                if best.is_none_or(|b| q.point.distance(to) < b.point.distance(to)) {
                    best = Some(q);
                }
            }
            let Some(q) = best else { continue };
            let (a, b) = if side == 0 { (q, near.b) } else { (near.a, q) };
            near = Near::of(a, b, &span.b).unwrap_or(near);
        }
        Ok(near)
    }

    pub(super) const fn ways(&self) -> Ways<'_> {
        Ways {
            there: self.there,
            back: self.back,
            size: self.size,
        }
    }

    /// Looks for a meeting in the pairs left of a span, the nearest first.
    fn strikes(
        &self,
        left: &[Left<'a>],
        [from, to]: [f64; 2],
        beside: Option<[f64; 2]>,
        found: &mut Found<'a>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BodyqError> {
        let ways = self.ways();
        let s = 0.5 * (from + to);
        let enough = |found: &Found<'a>| {
            found
                .met
                .as_ref()
                .is_some_and(|(at, _)| (at - from) * self.path <= self.aim)
        };
        let shares = beside.into_iter().flatten().map(|k| Some(k * self.aim));
        for by in core::iter::once(None).chain(shares) {
            for near in left.iter().filter_map(|l| l.near.as_ref()).take(TRIED) {
                if let Some(Strike { at, near }) =
                    strike(near, s, by, self.out, ways, budget, stop)?
                    && at >= from
                {
                    found.meets(at, &near);
                }
                if enough(found) {
                    return Ok(());
                }
            }
        }
        Ok(())
    }
}

/// The vertices of its edge that a piece ends at. `None` where one has no box.
fn tips<'a>(e: &Piece<'a>) -> Option<Vec<(Part<'a>, f64)>> {
    let (Of::Edge(edge), Some((curve, t0, t1))) = (e.of, e.span) else {
        return None;
    };
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return None;
    };
    let mut out = Vec::new();
    for (at, is_end) in [(t0, t0 <= interval.min()), (t1, t1 >= interval.max())] {
        if is_end {
            out.push((Part::Piece(piece(e.of, Some((curve, at, at)))?), 0.0));
        }
    }
    Some(out)
}

/// What tells a cell or a piece from another: its face or edge, the face it stands for, and its
/// parameters.
type Key = (Option<FaceId>, Option<EdgeId>, Option<FaceId>, [u64; 4]);

fn key(p: &Part<'_>, via: Option<FaceId>) -> Option<Key> {
    match p {
        Part::Cell(c) => {
            let (lo, hi) = (c.uv.min(), c.uv.max());
            let uv = [lo.x, lo.y, hi.x, hi.y].map(f64::to_bits);
            Some((Some(c.face.id()), None, via, uv))
        }
        Part::Piece(Piece {
            of: Of::Edge(e),
            span,
            ..
        }) => {
            let [t0, t1] = span.map_or([0.0; 2], |(_, t0, t1)| [t0, t1]);
            let t = [t0.to_bits(), t1.to_bits(), 0, 0];
            Some((None, Some(e.id()), via, t))
        }
        _ => None,
    }
}

/// Why a search ended short: the budget or the caller's stop. Any other error stays one.
pub(super) fn why(e: BodyqError) -> Result<Short, BodyqError> {
    match e {
        BodyqError::Exhausted { limit } => Ok(Short::Exhausted(Exhausted { limit })),
        BodyqError::Cancelled => Ok(Short::Stopped),
        e => Err(e),
    }
}
