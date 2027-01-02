// Written for solidcorex. Apache-2.0.
//! The joints that stay open so that no joint of the stitch closes a one-sided ring
//! ([`OneSided::LeaveOpen`](crate::OneSided::LeaveOpen), issue 4480).
//!
//! - **A joint** is all the pairs of edges that join the same two connected sets of faces, turn
//!   them against each other alike, and follow each other end to end. It is made or left whole.
//! - **Which stays open.** The joints are taken best first: the smallest distance, then the
//!   greatest length, then the place of the middle, then of the ends. One that contradicts how
//!   the faces joined so far are turned stays open.
//! - **Steps.** Each value is rounded to whole steps of the resolution and only the steps are
//!   compared. Values within a tolerance of each other are no classes (the first may be near the
//!   second and the second near the third alone), so such an order could follow the sheets'.
//!   Where distance and length are equal the place decides, which follows the frame: a body that
//!   is turned can leave another joint open, as can a value near the edge of a step.
//! - **Who has a say.** An edge of three or more sheets, a solid's face and a set of faces that
//!   came in one-sided say nothing about how faces are turned. Where a third sheet's edge runs along
//!   part of a joint left open, the three are one edge there and only the rest stays open: the ring is
//!   then closed through the edge of three.
//! - **The ends.** Nothing is joined in the pass that finds such a joint. The stitch is made
//!   again, with the joint's ends one vertex only where edges that do join bring them together,
//!   and with no cut made for the joint alone ([`Apart`]). So the sheets do not hang together at
//!   the two ends of a gap.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::Sets;
use scx_brep::{Brep, EdgeId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Mark;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_surface::{Aim, GapError, Short, curve_curve_gap};

use super::{GAP_WIDTH, PairTest, Piece, SheetEdge, UNIT, keep_order, paired};
use crate::error::{StitchDefect, StitchError};
use crate::orient::InSets;
use crate::own::{SEGMENTS, polygon};
use crate::report::Left;
use crate::stitch::{Build, Index};

/// What a stitch made again keeps apart.
#[derive(Debug, Clone, Default)]
pub(crate) struct Apart {
    /// The pairs of sheet edges that stay open, each edge with its sheet, the lesser first, and the
    /// parts of the two that do: beside an edge of three sheets on the rest of them they join there.
    edges: BTreeMap<[(usize, EdgeId); 2], Vec<[Extent1d; 2]>>,
    /// The items at the ends of those edges.
    at: BTreeMap<usize, Corner>,
    /// The sheet edges not cut at an item.
    uncut: BTreeSet<((usize, EdgeId), usize)>,
    /// The marks of the sampled tests that chose those pairs: the pairs are not tested again, and the
    /// body owes the decisions.
    pub(super) marks: Vec<Mark>,
}

/// An item at an end of a joint left open.
#[derive(Debug, Clone, Copy)]
struct Corner {
    /// The lowest item of all that lie there.
    place: usize,
    /// The lowest item of those that are one vertex with it.
    vertex: usize,
}

impl Apart {
    pub(crate) fn is_empty(&self) -> bool {
        self.edges.is_empty() && self.at.is_empty()
    }

    /// Adds what a pass made with this found besides.
    pub(crate) fn add(&mut self, more: Self) {
        for (pair, parts) in more.edges {
            self.edges.entry(pair).or_default().extend(parts);
        }
        self.uncut.extend(more.uncut);
        self.marks.extend(more.marks);
        for (k, new) in more.at {
            let corner = self.at.entry(k).or_insert(new);
            corner.vertex = new.vertex;
        }
    }

    /// Whether the whole sheet edges `a` and `b` stay open beside each other.
    pub(super) fn keeps_open(&self, a: (usize, EdgeId), b: (usize, EdgeId)) -> bool {
        self.edges.contains_key(&[a.min(b), a.max(b)])
    }

    /// Whether the parts `a` and `b` of two sheet edges stay open beside each other.
    pub(super) fn parts_open(
        &self,
        a: ((usize, EdgeId), Extent1d),
        b: ((usize, EdgeId), Extent1d),
    ) -> bool {
        let [a, b] = if b.0 < a.0 { [b, a] } else { [a, b] };
        let open = self.edges.get(&[a.0, b.0]);
        open.is_some_and(|all| all.iter().any(|&[x, y]| share(a.1, x) && share(b.1, y)))
    }

    /// Whether items `i` and `j`, within coincidence of each other, are one vertex.
    pub(crate) fn merges(&self, i: usize, j: usize) -> bool {
        match (self.at.get(&i), self.at.get(&j)) {
            (Some(a), Some(b)) => a.place != b.place || a.vertex == b.vertex,
            _ => true,
        }
    }

    /// `found`, the pairs of items that are one vertex, without those kept apart.
    pub(crate) fn of(&self, found: &[(usize, usize)]) -> Vec<(usize, usize)> {
        let merged = found.iter().copied().filter(|&(i, j)| self.merges(i, j));
        merged.collect()
    }

    /// Whether the sheet edge `edge`, which ends at the items `ends`, is not cut at a vertex that
    /// stands for `items`: it is not to be cut there, or ends beside it.
    pub(super) fn keeps_whole(
        &self,
        edge: (usize, EdgeId),
        ends: [usize; 2],
        items: &[usize],
    ) -> bool {
        items.iter().any(|&i| {
            self.uncut.contains(&(edge, i)) || ends.into_iter().any(|e| !self.merges(i, e))
        })
    }

    /// What is apart already where sheets come with a joint left open, `parted` saying which: their
    /// corners there, within coincidence of each other, stay two vertices. Another sheet's vertex
    /// at the same place goes with the corner whose edge its own edge runs along from there, by
    /// the ends of both. Where that would bring the two corners together it goes with neither.
    ///
    /// # Errors
    ///
    /// [`StitchError::Exhausted`] and [`StitchError::Cancelled`], where a sheet came so.
    pub(crate) fn given(
        ix: &Index<'_>,
        sheets: &[&Brep],
        found: &[(usize, usize)],
        parted: impl Fn(usize) -> bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, StitchError> {
        let mut out = Self::default();
        if !(0..sheets.len()).any(&parted) {
            return Ok(out);
        }
        let edges: usize = sheets.iter().map(|s| s.edges().len()).sum();
        pay(found.len() + edges, budget, stop)?;
        let sheet = |k: usize| ix.items.get(k).map(|it| it.operand.index());
        let mut places: Sets<usize> = Sets::default();
        for &(i, j) in found {
            places.join(i, j);
        }
        let split: BTreeSet<usize> = found
            .iter()
            .filter(|&&(i, j)| sheet(i) == sheet(j) && sheet(i).is_some_and(&parted))
            .map(|&(i, _)| places.root(i))
            .collect();
        if split.is_empty() {
            return Ok(out);
        }
        let near: BTreeSet<(usize, usize)> = found.iter().map(|&(i, j)| paired(i, j)).collect();
        // The other ends of the edges at an item.
        let mut others: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (n, s) in sheets.iter().enumerate() {
            for e in s.edges() {
                let [a, b] = e.ends().map(|v| ix.item(n, v));
                if let (Some(a), Some(b)) = (a, b) {
                    others.entry(a).or_default().push(b);
                    if a != b {
                        others.entry(b).or_default().push(a);
                    }
                }
            }
        }
        let others = |k: usize| others.get(&k).map_or(&[][..], Vec::as_slice);
        let mut one: Sets<usize> = Sets::default();
        for &(i, j) in found {
            if !split.contains(&places.root(i)) || sheet(i) == sheet(j) {
                continue;
            }
            let (a, b) = (others(i), others(j));
            pay(a.len().saturating_mul(b.len()), budget, stop)?;
            if a.iter()
                .any(|&x| b.iter().any(|&y| near.contains(&paired(x, y))))
            {
                one.join(i, j);
            }
        }
        let mut members: BTreeMap<usize, BTreeMap<usize, Vec<usize>>> = BTreeMap::new();
        for k in places.keys().filter(|&k| split.contains(&places.root(k))) {
            let at = members.entry(places.root(k)).or_default();
            at.entry(one.root(k)).or_default().push(k);
        }
        for (place, vertices) in members {
            let twice = vertices.values().any(|ks| {
                let of: BTreeSet<_> = ks.iter().map(|&k| sheet(k)).collect();
                of.len() < ks.len()
            });
            for (vertex, ks) in vertices {
                out.at.extend(ks.into_iter().map(|k| {
                    let vertex = if twice { k } else { vertex };
                    (k, Corner { place, vertex })
                }));
            }
        }
        Ok(out)
    }
}

/// A piece of a sheet's edge: its edge in the draft, its middle and where it is on the sheet's.
type Part = (EdgeId, Point3, Extent1d);

/// Whether the parts `a` and `b` of one edge, each from cut to cut, are the same or one in the other:
/// two that only end at one cut are not, whatever its parameter was read as.
fn share(a: Extent1d, b: Extent1d) -> bool {
    let within = |t: f64, e: Extent1d| e.min() <= t && t <= e.max();
    within(a.mid(), b) || within(b.mid(), a)
}

/// The parts of a step a distance is read to.
const PART: f64 = 16.0;

/// A pair of edges to be joined, as it turns the two sets of faces it joins.
struct Link {
    pair: (usize, usize),
    /// The two sets, the lesser first.
    sets: [usize; 2],
    /// Whether the two sets then face apart, each as its least face.
    apart: bool,
    allowance: f64,
}

/// How a sheet edge comes to a vertex.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum End {
    /// It ends at this item.
    Item(usize),
    /// This edge of a sheet is cut there.
    Cut(usize, EdgeId),
}

/// The order joints are taken in, in steps.
type Rank = (i64, Reverse<i64>, Vec<[i64; 3]>, Vec<[i64; 3]>);

/// Sets of faces joined so far, each facing as its root or apart from it.
struct Turned(Vec<(usize, bool)>);

impl Turned {
    fn new(n: usize) -> Self {
        Self((0..n).map(|k| (k, false)).collect())
    }

    /// The root of set `k`, and whether it faces apart from it. What was walked points at the root
    /// after, so a long row of sets is not walked again and again.
    fn root(&mut self, k: usize) -> (usize, bool) {
        let mut way = Vec::new();
        let mut at = k;
        while let Some(&(up, turn)) = self.0.get(at) {
            if up == at {
                break;
            }
            way.push((at, turn));
            at = up;
        }
        let mut apart = false;
        for (k, turn) in way.into_iter().rev() {
            apart ^= turn;
            if let Some(slot) = self.0.get_mut(k) {
                *slot = (at, apart);
            }
        }
        (at, apart)
    }

    /// Joins the two sets of `l`, or says that it contradicts what is joined.
    fn join(&mut self, l: &Link) -> bool {
        let [(a, x), (b, y)] = l.sets.map(|k| self.root(k));
        if a == b {
            return x ^ y == l.apart;
        }
        if let Some(slot) = self.0.get_mut(a.max(b)) {
            *slot = (a.min(b), x ^ y ^ l.apart);
        }
        true
    }
}

fn lost() -> StitchError {
    StitchError::Defect(StitchDefect::Draft)
}

/// Pays for a look at `n` of anything, before it is made.
fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), StitchError> {
    stop.check()?;
    Ok(budget.charge(u64::try_from(n).unwrap_or(u64::MAX))?)
}

/// `p` in whole steps.
fn steps(p: Point3, step: f64) -> [i64; 3] {
    [p.x, p.y, p.z].map(|x| whole(x, step))
}

fn whole(x: f64, step: f64) -> i64 {
    (x / step).round() as i64
}

impl Build<'_> {
    /// Of the pairs of `tests` to be joined, `joins` naming them, those that stay open (module
    /// docs).
    ///
    /// # Errors
    ///
    /// [`StitchError::Exhausted`] when `budget` runs out and [`StitchError::Cancelled`] when
    /// `stop` is set.
    pub(super) fn ring_closers(
        &self,
        tests: &[PairTest],
        joins: impl Fn(&PairTest) -> bool,
        (edges, pieces): (&[SheetEdge<'_>], &[Piece]),
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BTreeSet<(usize, usize)>, StitchError> {
        let (sides, n) = self.faces_in_sets(budget, stop)?;
        let mut links = Vec::new();
        for t in tests.iter().filter(|t| joins(t)) {
            stop.check()?;
            budget.charge(UNIT)?;
            links.extend(self.link(t, &sides, (edges, pieces))?);
        }
        // no ring turns back on itself, whatever the order
        let mut turned = Turned::new(n);
        if links.iter().all(|l| turned.join(l)) {
            return Ok(BTreeSet::new());
        }
        let mut ranked = Vec::new();
        for joint in joints(&links, pieces) {
            ranked.push((
                Self::rank(&joint, (edges, pieces), zone, budget, stop)?,
                joint,
            ));
        }
        ranked.sort_by(|a, b| a.0.cmp(&b.0));
        let mut turned = Turned::new(n);
        let mut open = BTreeSet::new();
        for (_, joint) in &ranked {
            // (the links of a joint turn its two sets alike: the first says it for all)
            if joint.first().is_some_and(|l| !turned.join(l)) {
                open.extend(joint.iter().map(|l| l.pair));
            }
        }
        Ok(open)
    }

    /// The pair of `t` as it turns the sets of faces it joins, each face's in `sides`; none where
    /// an edge of it has no face or two already, or a face that is in no set.
    fn link(
        &self,
        &(i, j, _, allowance): &PairTest,
        sides: &InSets,
        (edges, pieces): (&[SheetEdge<'_>], &[Piece]),
    ) -> Result<Option<Link>, StitchError> {
        let (a, b) = (piece(edges, pieces, i)?, piece(edges, pieces, j)?);
        let side = |p: &Piece| -> Result<_, StitchError> {
            let edge = self.draft.edge(p.at).ok_or_else(lost)?;
            let fins: Vec<_> = edge.fins().collect();
            let [fin] = fins.as_slice() else {
                return Ok(None);
            };
            Ok(sides
                .get(&fin.face)
                .map(|&(set, apart)| (set, apart, fin.sense)))
        };
        let (Some((s, x, along)), Some((t, y, with))) = (side(a.1)?, side(b.1)?) else {
            return Ok(None);
        };
        // Two uses in one sense of the joined edge face apart.
        let apart = (along == with) ^ self.against(a, b)?;
        Ok(Some(Link {
            pair: paired(i, j),
            sets: [s.min(t), s.max(t)],
            apart: x ^ y ^ apart,
            allowance,
        }))
    }

    /// The place of `joint` in the order joints are taken in.
    fn rank(
        joint: &[&Link],
        (edges, pieces): (&[SheetEdge<'_>], &[Piece]),
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Rank, StitchError> {
        let step = zone.max(GAP_WIDTH);
        let (mut gap, mut lengths) = (0.0_f64, Vec::new());
        let (mut middles, mut ends) = (Vec::new(), Vec::new());
        for l in joint {
            stop.check()?;
            let (a, b) = (
                piece(edges, pieces, l.pair.0)?,
                piece(edges, pieces, l.pair.1)?,
            );
            // Read from the piece that is kept to the other, whichever sheet came first.
            let (keep, gone) = if keep_order(a, b).is_gt() {
                (b, a)
            } else {
                (a, b)
            };
            gap = gap.max(distance(l.allowance, keep, gone, step, budget, stop)?);
            budget.charge(u64::from(SEGMENTS))?;
            let (curve, on) = (keep.0.curve, keep.1.interval);
            lengths.push(polygon(curve, on));
            middles.push(steps(curve.point(on.mid()), step));
            ends.extend([on.min(), on.max()].map(|t| steps(curve.point(t), step)));
        }
        // Added in an order of their own: a sum's last bit follows the order.
        lengths.sort_unstable_by(f64::total_cmp);
        let length: f64 = lengths.iter().sum();
        middles.sort_unstable();
        ends.sort_unstable();
        Ok((
            whole(gap, step),
            Reverse(whole(length, step)),
            middles,
            ends,
        ))
    }

    /// What the stitch made again keeps apart for the pairs `open`, of `tests`.
    pub(super) fn apart_for(
        &self,
        open: &BTreeSet<(usize, usize)>,
        tests: &[PairTest],
        (edges, pieces): (&[SheetEdge<'_>], &[Piece]),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Apart, StitchError> {
        let mut out = Apart::default();
        pay(self.at.len() + tests.len(), budget, stop)?;
        let mut items: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for (k, at) in self.at.iter().enumerate() {
            if let Some(v) = at {
                items.entry(*v).or_default().push(k);
            }
        }
        // What meets at each end of a pair left open, and what of it the other joints there
        // bring together: an edge as it ends at an item, or as it is cut there.
        let mut met: BTreeMap<VertexId, Sets<End>> = BTreeMap::new();
        for &(i, j) in open {
            let pair = [piece(edges, pieces, i)?, piece(edges, pieces, j)?];
            let mut parts = pair.map(|(e, p)| ((e.sheet, e.id), p.interval));
            parts.sort_unstable_by_key(|p| p.0);
            let open = out.edges.entry(parts.map(|p| p.0)).or_default();
            open.push(parts.map(|p| p.1));
            for v in pair[0].1.ends {
                let all = items.get(&v).map_or(&[][..], Vec::as_slice);
                let new = !met.contains_key(&v);
                let here = met.entry(v).or_default();
                if new {
                    pay(all.len(), budget, stop)?;
                    for &k in all {
                        here.add(End::Item(k));
                    }
                }
                for (e, _) in pair {
                    here.add(self.end_at(e, v)?);
                }
            }
        }
        for &(i, j, t, _) in tests {
            if matches!(t, super::Test::Beyond) || open.contains(&paired(i, j)) {
                continue;
            }
            let (a, b) = (piece(edges, pieces, i)?, piece(edges, pieces, j)?);
            for v in a.1.ends {
                if let Some(here) = met.get_mut(&v) {
                    here.join(self.end_at(a.0, v)?, self.end_at(b.0, v)?);
                }
            }
        }
        for (v, ends) in met {
            let here = items.get(&v).ok_or_else(lost)?;
            let place = here.first().copied().ok_or_else(lost)?;
            let root = |k: usize| ends.root(End::Item(k));
            // the first item of each vertex, ascending as the items are
            let mut first: BTreeMap<End, usize> = BTreeMap::new();
            for &k in here {
                let vertex = *first.entry(root(k)).or_insert(k);
                out.at.insert(k, Corner { place, vertex });
            }
            for cut in ends.keys() {
                if let End::Cut(sheet, e) = cut {
                    pay(here.len(), budget, stop)?;
                    let apart = here.iter().filter(|&&k| root(k) != ends.root(cut));
                    out.uncut.extend(apart.map(|&k| ((sheet, e), k)));
                }
            }
        }
        Ok(out)
    }

    /// Each pair kept apart as the report names it: of edges cut for other joints, the two pieces
    /// of the parts left open that are beside each other, by their middles.
    pub(super) fn left_open(
        &self,
        edges: &[SheetEdge<'_>],
        pieces: &[Piece],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Left>, StitchError> {
        if self.apart.edges.is_empty() {
            return Ok(Vec::new());
        }
        pay(pieces.len(), budget, stop)?;
        let mut of: BTreeMap<(usize, EdgeId), Vec<Part>> = BTreeMap::new();
        for p in pieces {
            if let Some(e) = edges.get(p.edge) {
                let middle = e.curve.point(p.interval.mid());
                of.entry((e.sheet, e.id))
                    .or_default()
                    .push((p.at, middle, p.interval));
            }
        }
        let pieces = |name| of.get(name).map_or(&[][..], Vec::as_slice);
        // Two parts left open can be one piece now, where the cut between them was for the joint.
        let mut out: BTreeSet<[EdgeId; 2]> = BTreeSet::new();
        for ([a, b], parts) in &self.apart.edges {
            for &[on_a, on_b] in parts {
                pay(
                    pieces(a).len().saturating_mul(pieces(b).len()),
                    budget,
                    stop,
                )?;
                let pairs = pieces(a)
                    .iter()
                    .filter(|x| share(x.2, on_a))
                    .flat_map(|x| pieces(b).iter().map(move |y| (x, y)))
                    .filter(|(_, y)| share(y.2, on_b));
                let nearest = pairs.min_by(|(x, y), (z, w)| {
                    let (here, there) = (x.1.distance(y.1), z.1.distance(w.1));
                    here.total_cmp(&there).then((x.0, y.0).cmp(&(z.0, w.0)))
                });
                out.extend(nearest.map(|(x, y)| [x.0.min(y.0), x.0.max(y.0)]));
            }
        }
        let named = out.into_iter();
        Ok(named
            .map(|[edge, with]| Left::OneSided { edge, with })
            .collect())
    }

    /// How `e` comes to the draft's vertex `v`, which a piece of it ends at.
    fn end_at(&self, e: &SheetEdge<'_>, v: VertexId) -> Result<End, StitchError> {
        let ends = self.end_items(e)?;
        let mut here = ends
            .into_iter()
            .filter(|&k| self.at.get(k).copied().flatten() == Some(v));
        Ok(here.next().map_or(End::Cut(e.sheet, e.id), End::Item))
    }

    /// The items `e` ends at.
    pub(super) fn end_items(&self, e: &SheetEdge<'_>) -> Result<[usize; 2], StitchError> {
        let edge = self.sheet(e.sheet)?.edge(e.id).ok_or_else(lost)?;
        let [a, b] = edge.ends().map(|v| self.ix.item(e.sheet, v));
        Ok([a.ok_or_else(lost)?, b.ok_or_else(lost)?])
    }
}

/// How far apart the joined pieces `a` and `b` are at most, certified and no more than a small part
/// of a step above the distance, read from `a` to `b` and then back. It is at most `allowance`.
///
/// # Errors
///
/// [`StitchError::Exhausted`] when `budget` runs out: a coarser distance could choose another
/// joint. [`StitchError::Cancelled`] when `stop` is set.
fn distance(
    allowance: f64,
    a: (&SheetEdge<'_>, &Piece),
    b: (&SheetEdge<'_>, &Piece),
    step: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, StitchError> {
    let mut upper = 0.0_f64;
    for ((e, p), (f, q)) in [(a, b), (b, a)] {
        let (on, to) = (&p.interval, &q.interval);
        let aim = Aim::Width(step / PART);
        upper = upper.max(
            match curve_curve_gap(e.curve, on, f.curve, to, aim, budget, stop) {
                Ok(b) => b.upper(),
                Err(GapError::Undecided { reached, why }) => match why {
                    Short::Exhausted(spent) => return Err(spent.into()),
                    Short::Stopped => return Err(StitchError::Cancelled),
                    _ => reached.upper(),
                },
                Err(_) => allowance,
            },
        );
    }
    Ok(upper.min(allowance))
}

/// Piece `k` with its sheet edge.
fn piece<'a, 'b>(
    edges: &'b [SheetEdge<'a>],
    pieces: &'b [Piece],
    k: usize,
) -> Result<(&'b SheetEdge<'a>, &'b Piece), StitchError> {
    let p = pieces.get(k).ok_or_else(lost)?;
    Ok((edges.get(p.edge).ok_or_else(lost)?, p))
}

/// `links` in joints (module docs).
fn joints<'a>(links: &'a [Link], pieces: &[Piece]) -> Vec<Vec<&'a Link>> {
    let mut sets: Sets<usize> = Sets::default();
    let mut ends: BTreeMap<([usize; 2], bool, VertexId), usize> = BTreeMap::new();
    let mut whole: BTreeMap<([usize; 2], bool, [usize; 2]), usize> = BTreeMap::new();
    for (k, l) in links.iter().enumerate() {
        sets.add(k);
        let (Some(a), Some(b)) = (pieces.get(l.pair.0), pieces.get(l.pair.1)) else {
            continue;
        };
        for v in a.ends {
            let first = *ends.entry((l.sets, l.apart, v)).or_insert(k);
            sets.join(first, k);
        }
        let pair = [a.edge.min(b.edge), a.edge.max(b.edge)];
        let first = *whole.entry((l.sets, l.apart, pair)).or_insert(k);
        sets.join(first, k);
    }
    let mut out: BTreeMap<usize, Vec<&Link>> = BTreeMap::new();
    for (k, l) in links.iter().enumerate() {
        out.entry(sets.root(k)).or_default().push(l);
    }
    out.into_values().collect()
}
