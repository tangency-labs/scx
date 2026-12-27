// Written for solidcorex. Apache-2.0.
//! Curves and joints joined end to end, read from their ends alone: a tangent chain and the way
//! round it, joints that make one path and the places along it, runs joined where they meet, and
//! the gap between two runs (PF5072, research 107 slice S6).
//!
//! | SolidCraft (`cad_geom`) | here |
//! |---|---|
//! | `chain::{CurveEnds, tangent_chain_order, Branches}`, a curve `(usize, bool)` | [`CurveEnds`], [`tangent_chain_order`], [`Branches`], [`Step`] |
//! | `chain::chain(ends, lengths, reach) -> Option<Chain>` | [`Chain::of`] over [`Piece`]s, refused as [`NotOnePath`]; the chain keeps each piece's length, so nothing below takes them again |
//! | `chain::{chain_stretches, chain_point, chain_place}` | [`Chain::shares`], [`Chain::point`], [`Chain::place`] |
//! | `chain::stretches -> (count, length)` | [`stretch_count`]; the length is the caller's sum |
//! | `chain::gap_probe` | [`gap_probe`] |
//! | `run::joined` | [`joined`] |
//!
//! Two answers differ from SolidCraft's (docs/12 `pin-chain-misses-a-branch`): a chain that comes
//! round to a curve it has taken where another also goes on branches there, and pieces of which
//! three ends meet at one point make no one path in whatever order they are listed.

use std::collections::VecDeque;

use scx_base::union_find;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

/// A curve's end: the point, and the curve's direction there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurveEnd {
    /// The point.
    pub point: Point3,
    /// The unit tangent there, the way the curve runs.
    pub tangent: UnitVec3,
}

/// A curve as its two ends.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurveEnds {
    /// Where it starts.
    pub start: CurveEnd,
    /// Where it ends.
    pub end: CurveEnd,
}

/// One curve of a walk: its index in the caller's list, and whether it is walked from its end
/// to its start.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Step {
    /// The curve's index.
    pub index: usize,
    /// Walked against its own direction.
    pub reversed: bool,
}

impl Step {
    /// The curve walked the way it runs.
    #[must_use]
    pub const fn along(index: usize) -> Self {
        let reversed = false;
        Self { index, reversed }
    }

    /// The curve walked against the way it runs.
    #[must_use]
    pub const fn against(index: usize) -> Self {
        let reversed = true;
        Self { index, reversed }
    }

    /// The ends `[start, end]` in the order they are walked.
    fn walked<T>(self, [start, end]: [T; 2]) -> [T; 2] {
        if self.reversed {
            [end, start]
        } else {
            [start, end]
        }
    }
}

/// Two curves go on from one point of a tangent chain, so it has no one way round.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Branches;

impl core::fmt::Display for Branches {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str("the tangent chain branches at a point")
    }
}

impl core::error::Error for Branches {}

/// The order the tangent chain through curve `i` of `curves` is walked: from its far end behind
/// `i`, through `i` the way it runs, to its far end ahead. A curve goes on from a point of the
/// walk where one of its ends lies within `tolerance(point)` of it and leaves it in a direction
/// whose dot product with the walk's is at least `cos`. A closed chain starts with `i`. `None`
/// when no curve goes on from `i`, or there is no curve `i`.
///
/// A curve whose two ends lie within the tolerance of each other is read as closed on itself.
///
/// # Errors
///
/// [`Branches`] where two curves go on from one point of the walk, a curve already walked
/// counted, going round either way: a closed chain with a tail leaving it branches there,
/// whichever of its curves is picked and whichever way they run.
pub fn tangent_chain_order(
    curves: &[CurveEnds],
    i: usize,
    cos: f64,
    tolerance: impl Fn(Point3) -> f64,
) -> Result<Option<Vec<Step>>, Branches> {
    if i >= curves.len() {
        return Ok(None);
    }
    // The walk on from the far end of `first`, to where nothing goes on or it comes round to a
    // curve it has walked. Each step takes a curve, so it ends.
    let walk = |first: Step| -> Result<Vec<Step>, Branches> {
        let mut taken = vec![false; curves.len()];
        // Marks a curve taken; false for one that was.
        let mut take = |k: usize| {
            taken
                .get_mut(k)
                .is_some_and(|t| !core::mem::replace(t, true))
        };
        take(first.index);
        let mut last = first;
        let mut out = Vec::new();
        while let Some(c) = curves.get(last.index) {
            let [_, at] = last.walked([c.start, c.end]);
            let dir = if last.reversed {
                -at.tangent
            } else {
                at.tangent
            };
            let near = |p: Point3| p.distance(at.point) <= tolerance(at.point);
            let mut on = curves.iter().enumerate().filter_map(|(k, c)| {
                // Not back over the end just reached.
                let back = |reversed: bool| k == last.index && reversed != last.reversed;
                if !back(false) && near(c.start.point) && c.start.tangent.dot(*dir) >= cos {
                    Some(Step::along(k))
                } else if !back(true) && near(c.end.point) && (-c.end.tangent).dot(*dir) >= cos {
                    Some(Step::against(k))
                } else {
                    None
                }
            });
            match (on.next(), on.next()) {
                (Some(_), Some(_)) => return Err(Branches),
                (Some(step), None) if take(step.index) => {
                    out.push(step);
                    last = step;
                }
                // Nothing goes on, or the chain has come round to a curve already walked.
                _ => break,
            }
        }
        Ok(out)
    };
    // Each way whole, whatever the other took: a tail leaving a closed chain goes on from it one
    // way round only, and may lie on the way the first walk did not go.
    let ahead = walk(Step::along(i))?;
    let mut behind = walk(Step::against(i))?;
    // Where the chain is closed both walks go round it: it is listed once, ahead.
    if let Some(met) = behind
        .iter()
        .position(|b| ahead.iter().any(|a| a.index == b.index))
    {
        behind.truncate(met);
    }
    if ahead.is_empty() && behind.is_empty() {
        return Ok(None);
    }
    let turned = |s: Step| Step {
        index: s.index,
        reversed: !s.reversed,
    };
    let mut order: Vec<Step> = behind.into_iter().rev().map(turned).collect();
    order.push(Step::along(i));
    order.extend(ahead);
    Ok(Some(order))
}

/// How many stretches the curves with ends `ends` make, curves whose ends meet within `reach`
/// one stretch (a ring of arcs, or an edge split by a vertex, is one): curves in more than one
/// stop at a gap and start again past it.
#[must_use]
pub fn stretch_count(ends: &[[Point3; 2]], reach: f64) -> usize {
    // Each curve's stretch: the lowest curve it is joined to, end to end.
    let mut up: Vec<usize> = (0..ends.len()).collect();
    for (i, a) in ends.iter().enumerate() {
        for (j, b) in ends.iter().enumerate().skip(i + 1) {
            if a.iter().any(|&p| b.iter().any(|&q| meet(p, q, reach))) {
                union_find::join(&mut up, i, j);
            }
        }
    }
    (0..ends.len())
        .filter(|&i| union_find::root(&mut up, i) == i)
        .count()
}

/// Whether two ends meet within `reach`: the squares compared as they round.
fn meet(p: Point3, q: Point3, reach: f64) -> bool {
    p.distance_squared(q) <= reach * reach
}

/// Where to look into the gap between a run of curves ending at `ends` and one starting again at
/// `past`: the middle of the gap between their nearest ends, nearest by the largest of the three
/// axis differences as the pin measures it, a quarter of the gap's length so measured off it
/// against `normal`, and no more than `most`. A wall's side over a notch is read there: its face
/// stops at the joint line in the gap where the joint runs on past the notch. `most` keeps the
/// probe near the line, where a face that runs on across it is still met however narrow it is.
/// `None` where either run has no end.
#[must_use]
pub fn gap_probe(ends: &[Point3], past: &[Point3], normal: Vec3, most: f64) -> Option<Point3> {
    let apart = |a: Point3, b: Point3| (a - b).max_dimension();
    let (a, b) = ends
        .iter()
        .flat_map(|&a| past.iter().map(move |&b| (a, b)))
        .min_by(|x, y| apart(x.0, x.1).total_cmp(&apart(y.0, y.1)))?;
    Some(a.midpoint(b) - normal * (apart(a, b) / 4.0).min(most))
}

/// `runs`, each its two ends, joined where one ends within `tol` of where another starts or
/// ends: each chain in order along it. Every run is in exactly one chain, the chains in the order
/// of their first run's index; a run that meets none is a chain of its own. A chain that closes
/// on itself (a tube's end all round) starts with its lowest run. Where three runs meet at one
/// point, the first listed goes on.
#[must_use]
pub fn joined(runs: &[[Point3; 2]], tol: f64) -> Vec<Vec<Step>> {
    let ends = |s: Step| runs.get(s.index).map(|&r| s.walked(r));
    let mut left: Vec<usize> = (0..runs.len()).collect();
    let mut out = Vec::new();
    while let Some(&first) = left.first() {
        left.retain(|&i| i != first);
        let mut chain = VecDeque::from([Step::along(first)]);
        // On from the chain's end: a run that starts there, or one that ends there, turned.
        while let Some([_, at]) = chain.back().and_then(|&s| ends(s)) {
            let next = left.iter().find_map(|&i| {
                [Step::along(i), Step::against(i)]
                    .into_iter()
                    .find(|&s| ends(s).is_some_and(|[from, _]| meet(from, at, tol)))
            });
            let Some(next) = next else { break };
            left.retain(|&i| i != next.index);
            chain.push_back(next);
        }
        // Back from its start: a run that ends there, or one that starts there, turned.
        while let Some([at, _]) = chain.front().and_then(|&s| ends(s)) {
            let before = left.iter().find_map(|&i| {
                [Step::along(i), Step::against(i)]
                    .into_iter()
                    .find(|&s| ends(s).is_some_and(|[_, to]| meet(to, at, tol)))
            });
            let Some(before) = before else { break };
            left.retain(|&i| i != before.index);
            chain.push_front(before);
        }
        out.push(chain.into());
    }
    out
}

/// A joint as a chain reads it: its ends and its length along its own curve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Piece {
    /// Its start and its end.
    pub ends: [Point3; 2],
    /// Its length between them.
    pub length: f64,
}

/// Why pieces make no one path ([`Chain::of`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NotOnePath {
    /// There are none.
    Empty,
    /// This piece has an end that is not finite, or a length that is not finite and above 0.
    Unmeasured(usize),
    /// More than two ends meet at an end of this piece.
    Branch(usize),
    /// They stand apart.
    Gap,
    /// Pieces no longer than the reach fit in more than one way as well, or there are more than
    /// [`MAX_SHORT`] of them.
    Ambiguous,
    /// The sum of their lengths is not finite.
    TooLong,
}

impl core::fmt::Display for NotOnePath {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Empty => f.write_str("there are no pieces to join"),
            Self::Unmeasured(i) => write!(f, "piece {i} has no finite ends and length"),
            Self::Branch(i) => write!(f, "more than two ends meet at an end of piece {i}"),
            Self::Gap => f.write_str("the pieces stand apart"),
            Self::Ambiguous => f.write_str("short pieces fit in the path in more than one way"),
            Self::TooLong => f.write_str("the sum of the lengths is not finite"),
        }
    }
}

impl core::error::Error for NotOnePath {}

/// One piece of a [`Chain`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Link {
    /// The piece, and the way the path walks it.
    pub step: Step,
    /// Its length.
    pub length: f64,
}

/// Pieces that meet end to end as one path.
#[derive(Debug, Clone, PartialEq)]
pub struct Chain {
    links: Vec<Link>,
    length: f64,
    ends: [Point3; 2],
}

/// The shortest share of a piece [`Chain::shares`] keeps, in mm (the pin's): a span that ends at
/// a corner reaches the next piece by no more than rounding.
const LEAST_SHARE: f64 = 1e-3;

/// The most pieces no longer than the reach that [`Chain::of`] fits into a path: every way they
/// go in is tried.
pub const MAX_SHORT: usize = 6;

/// A sum that is the same to the last bit in whatever order its terms come: least first.
fn total(terms: &mut [f64]) -> f64 {
    terms.sort_by(f64::total_cmp);
    terms.iter().sum()
}

/// The way found that fits most closely, and how closely the next one does.
struct Best {
    path: VecDeque<Step>,
    /// Its gaps' [`total`], an open path's ends counted as the reach apart.
    gap: f64,
    /// The next way's, where there is another.
    next: Option<f64>,
}

/// A path that [`Fit::grow`] goes on from, and how far it has tried the pieces left.
struct Grown {
    /// The path's start and end.
    ends: [Point3; 2],
    /// What its gaps come to.
    gap: f64,
    /// Whether it goes on from its end, or back from its start.
    onward: bool,
    /// The ways tried: two for each piece left, along it and against it.
    tried: usize,
    /// Whether a piece went on.
    went_on: bool,
    /// The piece put on, by its place in the list of the pieces left and its index.
    put: Option<(usize, usize)>,
}

/// Every way pieces fit into one path through the first.
// perf: the pin takes the first piece that fits. Six pieces much shorter than the reach between two
// long ones take up to 7.6 ms here and 0.5 us there; six nearly as long as the reach 4.3 us and
// 0.5 us, and with none short a joint costs about three times the pin's (0.3 us and 0.1 us for two).
// PF6589: with six short pieces at most, a table of the best and the next way by the short pieces
// used, the last of them and its sense takes the place of this search. Pieces are not to be merged
// where their ends are within the reach: that does not carry over from one pair to the next.
struct Fit<'a> {
    pieces: &'a [Piece],
    reach: f64,
    any_short: bool,
    /// The gaps of the path being grown.
    gaps: Vec<f64>,
    best: Option<Best>,
}

impl Fit<'_> {
    fn walked(&self, step: Step) -> Option<[Point3; 2]> {
        self.pieces.get(step.index).map(|p| step.walked(p.ends))
    }

    /// The most a sum of gaps that comes to `gap` may be out by its rounding.
    fn rounding(&self, gap: f64) -> f64 {
        let n = u32::try_from(self.pieces.len()).map_or(f64::INFINITY, f64::from);
        f64::EPSILON * n * gap
    }

    /// Whether a way whose gaps come to `gap` is as close as one of `best`: not past it by more
    /// than eight times the sum's rounding, the gaps' own counted in.
    fn as_close(&self, gap: f64, best: f64) -> bool {
        gap <= best + 8.0 * self.rounding(best)
    }

    /// Tries every way on from `path` with the pieces `left`: each piece that meets its end and,
    /// once nothing more is put there, its start. The stack of [`Grown`] paths is on the heap, so
    /// the number of pieces has no limit.
    fn grow(&mut self, path: &mut VecDeque<Step>, left: &mut Vec<usize>) {
        let mut stack = Vec::with_capacity(left.len() + 1);
        stack.extend(self.reached(path, left, 0.0, true));
        while let Some(top) = stack.last_mut() {
            // All that comes of the piece put on last is found: it goes back.
            if let Some((at, index)) = top.put.take() {
                if top.onward {
                    path.pop_back();
                } else {
                    path.pop_front();
                }
                self.gaps.pop();
                left.insert(at, index);
            }
            let next = if let Some((at, step, apart)) = self.next_fit(top, left) {
                top.put = Some((at, step.index));
                left.remove(at);
                self.gaps.push(apart);
                if top.onward {
                    path.push_back(step);
                } else {
                    path.push_front(step);
                }
                self.reached(path, left, top.gap + apart, top.onward)
            } else {
                // The path's end stays as it is, and it goes back from its start. With no short
                // piece at most one goes on from an end, so where one does there is no other way.
                let back = top.onward && (self.any_short || !top.went_on);
                let gap = top.gap;
                stack.pop();
                back.then(|| self.reached(path, left, gap, false)).flatten()
            };
            stack.extend(next);
        }
    }

    /// `path`, whose gaps come to `gap`, ready to go on from its end (`onward`) or its start.
    /// `None` where nothing more comes of it: it holds every piece, and is counted, or it is
    /// already less close than the best.
    fn reached(
        &mut self,
        path: &VecDeque<Step>,
        left: &[usize],
        gap: f64,
        onward: bool,
    ) -> Option<Grown> {
        // No gap is below 0, so what comes of it is no closer. `gap` is summed as the path grows;
        // less its rounding it is no more than the path's total.
        let least = gap - self.rounding(gap);
        if let Some(best) = &self.best
            && !self.as_close(least, best.gap)
        {
            return None;
        }
        let [start, _] = self.walked(*path.front()?)?;
        let [_, end] = self.walked(*path.back()?)?;
        if left.is_empty() {
            self.settle(path, [start, end]);
            return None;
        }
        Some(Grown {
            ends: [start, end],
            gap,
            onward,
            tried: 0,
            went_on: false,
            put: None,
        })
    }

    /// The next piece of `left` that meets the end `from` goes on from: its place in `left`, the
    /// way it is walked and its gap.
    fn next_fit(&self, from: &mut Grown, left: &[usize]) -> Option<(usize, Step, f64)> {
        let [start, end] = from.ends;
        loop {
            let at = from.tried / 2;
            let index = *left.get(at)?;
            let step = Step {
                index,
                reversed: from.tried % 2 == 1,
            };
            from.tried += 1;
            let Some([a, b]) = self.walked(step) else {
                continue;
            };
            let (p, q) = if from.onward { (end, a) } else { (b, start) };
            if meet(p, q, self.reach) {
                from.went_on = true;
                return Some((at, step, p.distance(q)));
            }
        }
    }

    /// Counts `path`, which holds every piece: the closest two ways are kept, and compared when
    /// all are found, so what is as close does not depend on which is found first.
    fn settle(&mut self, path: &VecDeque<Step>, [start, end]: [Point3; 2]) {
        let closed = path.len() > 1 && meet(start, end, self.reach);
        // A closed path is found from each of its pieces: it starts with the first.
        if closed && path.front().is_some_and(|s| s.index != 0) {
            return;
        }
        let mut gaps = self.gaps.clone();
        gaps.push(if closed {
            start.distance(end)
        } else {
            self.reach
        });
        let gap = total(&mut gaps);
        match &mut self.best {
            Some(best) if gap >= best.gap => {
                best.next = Some(best.next.map_or(gap, |next| next.min(gap)));
            }
            best => {
                let next = best.as_ref().map(|b| b.gap);
                *best = Some(Best {
                    path: path.clone(),
                    gap,
                    next,
                });
            }
        }
    }
}

impl Chain {
    /// The path `pieces` make, each meeting the next end to end within `reach`, walked through
    /// the first the way it runs. The answer is the same path in whatever order they are listed.
    ///
    /// A piece no longer than `reach` is a point at that reach: its ends count towards no branch,
    /// and either may meet the piece before it and the one after. Of the ways every piece fits,
    /// the path is the one whose ends meet most closely, the gaps between them summed; where
    /// another's come to the same, to rounding, it is [`NotOnePath::Ambiguous`].
    ///
    /// # Errors
    ///
    /// [`NotOnePath`].
    pub fn of(pieces: &[Piece], reach: f64) -> Result<Self, NotOnePath> {
        if pieces.is_empty() {
            return Err(NotOnePath::Empty);
        }
        let measured = |p: &Piece| {
            p.ends.iter().all(|e| e.is_finite()) && p.length.is_finite() && p.length > 0.0
        };
        if let Some(i) = pieces.iter().position(|p| !measured(p)) {
            return Err(NotOnePath::Unmeasured(i));
        }
        let long = |p: &&Piece| p.length > reach;
        let there = |e: Point3| {
            let ends = pieces.iter().filter(long).flat_map(|p| p.ends);
            ends.filter(|&q| meet(e, q, reach)).count()
        };
        let forks = |p: &Piece| long(&p) && p.ends.iter().any(|&e| there(e) > 2);
        if let Some(i) = pieces.iter().position(forks) {
            return Err(NotOnePath::Branch(i));
        }
        let short = pieces.iter().filter(|p| !long(p)).count();
        if short > MAX_SHORT {
            return Err(NotOnePath::Ambiguous);
        }
        let mut fit = Fit {
            pieces,
            reach,
            any_short: short > 0,
            gaps: Vec::with_capacity(pieces.len()),
            best: None,
        };
        let mut left: Vec<usize> = (1..pieces.len()).collect();
        fit.grow(&mut VecDeque::from([Step::along(0)]), &mut left);
        let Some(Best { path, gap, next }) = fit.best.take() else {
            return Err(NotOnePath::Gap);
        };
        if next.is_some_and(|next| fit.as_close(next, gap)) {
            return Err(NotOnePath::Ambiguous);
        }
        let walked = |s: &Step| pieces.get(s.index).map(|p| s.walked(p.ends));
        let first = path.front().and_then(walked);
        let last = path.back().and_then(walked);
        let Some(([start, _], [_, end])) = first.zip(last) else {
            return Err(NotOnePath::Empty);
        };
        let ends = [start, end];
        let length = total(&mut pieces.iter().map(|p| p.length).collect::<Vec<_>>());
        if !length.is_finite() {
            return Err(NotOnePath::TooLong);
        }
        let link = |step: Step| {
            let length = pieces.get(step.index)?.length;
            Some(Link { step, length })
        };
        Ok(Self {
            links: path.into_iter().filter_map(link).collect(),
            length,
            ends,
        })
    }

    /// The pieces in the path's order.
    #[must_use]
    pub fn links(&self) -> &[Link] {
        &self.links
    }

    /// The path's length, its pieces' together.
    #[must_use]
    pub const fn length(&self) -> f64 {
        self.length
    }

    /// The path's start and end; the same place where it closes.
    #[must_use]
    pub const fn ends(&self) -> [Point3; 2] {
        self.ends
    }

    /// Each piece's share of `spans`, fractions of the path from its start, in order: as
    /// fractions of the piece from its own start, in order, one list per piece in the caller's
    /// order. A share no longer than 1e-3 mm is left out.
    #[must_use]
    pub fn shares(&self, spans: &[[f64; 2]]) -> Vec<Vec<[f64; 2]>> {
        let mut out = vec![Vec::new(); self.links.len()];
        let mut from = 0.0;
        for &Link { step, length } in &self.links {
            let share = |&[a, b]: &[f64; 2]| {
                let a = (a * self.length - from).max(0.0);
                let b = (b * self.length - from).min(length);
                let own = if step.reversed {
                    [1.0 - b / length, 1.0 - a / length]
                } else {
                    [a / length, b / length]
                };
                (b - a > LEAST_SHARE).then_some(own)
            };
            let mut mine: Vec<[f64; 2]> = spans.iter().filter_map(share).collect();
            if step.reversed {
                mine.reverse();
            }
            if let Some(slot) = out.get_mut(step.index) {
                *slot = mine;
            }
            from += length;
        }
        out
    }

    /// The point at the fraction `at` of the path from its start. `paths` holds each piece's
    /// points from its own start, its two ends at least; the point is on the line through them,
    /// each piece's share of the path its own length.
    #[must_use]
    pub fn point(&self, paths: &[Vec<Point3>], at: f64) -> Point3 {
        let [_, end] = self.ends;
        let mut left = at * self.length;
        for &Link { step, length } in &self.links {
            if left <= length {
                let t = (left / length).clamp(0.0, 1.0);
                let points = shared(paths, step);
                for (&(a, ta), &(b, tb)) in points.iter().zip(points.iter().skip(1)) {
                    if t <= tb && tb > ta {
                        return a.lerp(b, ((t - ta) / (tb - ta)).clamp(0.0, 1.0));
                    }
                }
                return points.last().map_or(end, |&(p, _)| p);
            }
            left -= length;
        }
        end
    }

    /// Where on the path the point nearest `p` lies, as a fraction of the path from its start;
    /// `paths` as [`Chain::point`] takes them. A closed path has no end to lay lengths from, so
    /// they start from a saved point.
    #[must_use]
    pub fn place(&self, paths: &[Vec<Point3>], p: Point3) -> f64 {
        let (mut best, mut place, mut from) = (f64::INFINITY, 0.0, 0.0);
        for &Link { step, length } in &self.links {
            let points = shared(paths, step);
            for (&(a, ta), &(b, tb)) in points.iter().zip(points.iter().skip(1)) {
                let d = b - a;
                let dd = d.length_squared();
                let s = if dd > 0.0 {
                    ((p - a).dot(d) / dd).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let gap = a.lerp(b, s).distance(p);
                if gap < best {
                    (best, place) = (gap, from + (ta + (tb - ta) * s) * length);
                }
            }
            from += length;
        }
        (place / self.length).clamp(0.0, 1.0)
    }
}

/// The points of the piece `step` walks, as it walks them, each with its share of the way along
/// them (0 to 1).
fn shared(paths: &[Vec<Point3>], step: Step) -> Vec<(Point3, f64)> {
    let mut points = paths.get(step.index).cloned().unwrap_or_default();
    if step.reversed {
        points.reverse();
    }
    let mut run = 0.0;
    let mut runs = vec![run];
    for (p, q) in points.iter().zip(points.iter().skip(1)) {
        run += p.distance(*q);
        runs.push(run);
    }
    let share = |r: f64| if run > 0.0 { r / run } else { 0.0 };
    points
        .into_iter()
        .zip(runs)
        .map(|(p, r)| (p, share(r)))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Each length is finite but their sum is not, so no place on the path is a fraction of it.
    #[test]
    fn a_path_whose_length_overflows_is_refused() {
        let on = |x: f64, length| Piece {
            ends: [x, x + 1.0].map(|x| Point3::new(x, 0.0, 0.0)),
            length,
        };
        let of = |length| Chain::of(&[on(0.0, length), on(1.0, length)], 0.1);
        assert_eq!(of(1e308), Err(NotOnePath::TooLong));
        assert_eq!(of(8e307).unwrap().length(), 1.6e308);
    }

    /// A path of many pieces needs no more of the thread's stack than a path of one. The stack
    /// here is small, so a call for each piece overflows it.
    #[test]
    #[cfg_attr(target_os = "wasi", ignore = "wasi has no threads")]
    fn a_long_path_does_not_fill_the_stack() {
        let count = 3000;
        let on = |i: u32| Piece {
            ends: [i, i + 1].map(|x| Point3::new(f64::from(x), 0.0, 0.0)),
            length: 1.0,
        };
        let pieces: Vec<Piece> = (0..count).map(on).collect();
        let chain = std::thread::Builder::new()
            .stack_size(128 * 1024)
            .spawn(move || Chain::of(&pieces, 1e-3))
            .unwrap()
            .join()
            .unwrap()
            .unwrap();
        let steps: Vec<Step> = chain.links().iter().map(|l| l.step).collect();
        let want: Vec<Step> = (0..steps.len()).map(Step::along).collect();
        assert_eq!(steps.len(), 3000);
        assert_eq!(steps, want);
        assert_eq!(chain.length(), f64::from(count));
    }
}
