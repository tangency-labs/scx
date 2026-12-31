// Written for solidcorex. Apache-2.0.
//! The ring a rail in arcs leaves of a face (rows `PF4803`, `PF7192`, `PF7553`), read as a whole
//! before any of it changes: which vertices become one, where each side is cut at the other's, which
//! old piece takes each new piece's place, and whether every one of them is held by the faces that
//! receive it. [`Insert::arc_ring`](super::Insert::arc_ring) then does what the [`Taken`] says, or
//! leaves the face as it is.

use core::f64::consts::TAU;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{
    Draft, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, VertexId, edge_too_short,
};
use scx_curve::circle_gap::circle_on_arc;
use scx_curve::{Circle, Curve, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::certified::gamma;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::pcurve_of;

use super::{
    InsertError, NOT_TOLD, along_within, inside, invert_on, not_told, round_holds, same_circle,
};

/// Pays for `steps` places about to be looked at, and looks whether to stop: before every walk of a
/// ring's lists, one that finds nothing too.
pub(super) fn pay(steps: usize, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    budget.charge(u64::try_from(steps).unwrap_or(u64::MAX))?;
    look(stop)
}

/// The steps of a walk of no known end paid for at once, before they are made: the stop is asked between
/// two such.
pub(super) const BLOCK: usize = 128;

/// Looks whether to stop, at a place of a walk already paid for.
pub(super) fn look(stop: &Stop) -> Result<(), InsertError> {
    #[cfg(test)]
    tests::tick(stop);
    Ok(stop.check()?)
}

/// What [`Sides::of`] reads of a face.
#[derive(Debug, PartialEq)]
pub(super) enum Read {
    /// Its two sides.
    Sides(Sides),
    /// One loop of new edges alone: which side each is of only its rail tells
    /// ([`Sides::back_along`]).
    OneLoop,
    /// A side has no edge.
    NoRing,
}

/// The edges of a face that may be a ring, in order of their ids.
#[derive(Debug, PartialEq)]
pub(super) struct Sides {
    /// Those that go.
    pub(super) new: Vec<EdgeId>,
    /// Those that take their place.
    pub(super) old: Vec<EdgeId>,
}

impl Sides {
    /// The new edges (`made`) of a face and its old ones.
    ///
    /// Where both rims are rounded in one ask every edge is new: the loop with the first-made edge
    /// is kept, as [`outlives`](super::outlives) keeps the first made of a closed pair. Each edge
    /// must belong to just one of the two loops, once.
    pub(super) fn of(
        rec: &FaceRecord,
        made: &BTreeSet<EdgeId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Read, InsertError> {
        let mut ids = |l: &LoopRecord| -> Result<Vec<EdgeId>, InsertError> {
            pay(1 + l.uses.len(), budget, stop)?;
            Ok(l.uses.iter().map(|u| u.edge).collect())
        };
        let (mut new, mut old) = (Vec::new(), Vec::new());
        for l in &rec.loops {
            for e in ids(l)? {
                let side = if made.contains(&e) {
                    &mut new
                } else {
                    &mut old
                };
                side.push(e);
            }
        }
        let uses = new.len();
        for side in [&mut new, &mut old] {
            side.sort_unstable();
            side.dedup();
        }
        if old.is_empty()
            && let [a, b] = rec.loops.as_slice()
            && uses == new.len()
            && let Some(first) = new.first()
        {
            let (mut a, mut b) = (ids(a)?, ids(b)?);
            a.sort_unstable();
            b.sort_unstable();
            (old, new) = if a.first() == Some(first) {
                (a, b)
            } else {
                (b, a)
            };
        }
        Ok(if new.is_empty() {
            Read::NoRing
        } else if !old.is_empty() {
            Read::Sides(Self { new, old })
        } else if rec.loops.len() == 1 {
            Read::OneLoop
        } else {
            Read::NoRing
        })
    }

    /// The two sides of a ring that is the one loop `l` of new edges alone, once round along one
    /// rail and back along another (row `PF11549`): each rail was cut at its wall's seam, and where
    /// the two run together the seam between them had no length and went. `rail_of` names the rail
    /// an edge is of, `start` where a use begins. `None` where the loop is not of just two rails,
    /// passes an edge twice, or does not go along each in one run ([`two_runs`]). The rail with the
    /// first-made edge is kept, as in [`Sides::of`].
    pub(super) fn back_along(
        l: &LoopRecord,
        rail_of: impl Fn(EdgeId) -> Option<(usize, usize)>,
        start: impl Fn(&EdgeUse) -> Option<VertexId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        pay(2 * l.uses.len(), budget, stop)?;
        let mut by_rail: BTreeMap<(usize, usize), Vec<EdgeId>> = BTreeMap::new();
        for u in &l.uses {
            look(stop)?;
            let Some(rail) = rail_of(u.edge) else {
                return Ok(None);
            };
            by_rail.entry(rail).or_default().push(u.edge);
        }
        let first = by_rail.keys().next().copied();
        if by_rail.len() != 2 || !two_runs(l, |e| rail_of(e) == first, start) {
            return Ok(None);
        }
        let mut sides: Vec<Vec<EdgeId>> = by_rail.into_values().collect();
        for side in &mut sides {
            side.sort_unstable();
            side.dedup();
        }
        // the one with the first-made edge first
        sides.sort_unstable();
        let Ok([old, new]) = <[Vec<EdgeId>; 2]>::try_from(sides) else {
            return Ok(None);
        };
        Ok((old.len() + new.len() == l.uses.len()).then_some(Self { new, old }))
    }
}

/// Whether loop `l` goes along the edges of one side (`one`) in one run and along the others in one,
/// the two changing over at one vertex both times, wherever the loop begins.
fn two_runs(
    l: &LoopRecord,
    one: impl Fn(EdgeId) -> bool,
    start: impl Fn(&EdgeUse) -> Option<VertexId>,
) -> bool {
    let before = l.uses.iter().cycle().skip(l.uses.len().saturating_sub(1));
    let mut turns = before
        .zip(&l.uses)
        .filter(|(a, b)| one(a.edge) != one(b.edge))
        .map(|(_, b)| start(b));
    matches!(
        [turns.next(), turns.next(), turns.next()],
        [Some(Some(v)), Some(Some(w)), None] if v == w
    )
}

/// A ring that goes: what is done to it, in this order.
#[derive(Debug, Default, PartialEq)]
pub(super) struct Taken {
    /// The vertices that become one: the one kept, then the one gone.
    pub(super) merges: Vec<[VertexId; 2]>,
    /// The edges cut.
    pub(super) cuts: Vec<Cuts>,
    /// Each new piece with the old one that takes its place.
    pub(super) pairs: Vec<[Piece; 2]>,
}

/// Where an edge is cut: its parameters, increasing, each with the vertex the cut is made.
#[derive(Debug, PartialEq)]
pub(super) struct Cuts {
    pub(super) edge: EdgeId,
    pub(super) at: Vec<(f64, VertexId)>,
}

/// The `nth` piece of an edge from its start, `0` where it is not cut.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct Piece {
    pub(super) edge: EdgeId,
    pub(super) nth: usize,
}

/// Whether two stretches, a new edge's and an old one's, are proved not to be one edge.
pub(super) type Apart<'a> =
    dyn Fn([(EdgeId, Extent1d); 2], &mut Budget) -> Result<bool, InsertError> + 'a;

/// Of two vertices that become one, the one kept, then the one gone.
pub(super) type Survivor<'a> =
    dyn Fn([VertexId; 2], &mut Budget) -> Result<[VertexId; 2], InsertError> + 'a;

/// What the ring `face` is read with.
pub(super) struct RingReader<'a> {
    pub(super) draft: &'a Draft,
    pub(super) face: FaceId,
    pub(super) survivor: &'a Survivor<'a>,
    pub(super) apart: &'a Apart<'a>,
    pub(super) reach: f64,
    pub(super) res: Resolution,
    pub(super) stop: &'a Stop,
}

/// How a face's two sides are told to be a ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Told {
    /// The arcs of one circle, each side once round it, in closed form: they are one curve.
    Circle,
    /// The face's two loops, or its one loop there and back, of any curves: one curve only where
    /// their pieces are proved so.
    Loops,
}

/// An edge of the ring and where the other side cuts it.
struct Arc<'a> {
    edge: EdgeId,
    curve: &'a Curve,
    over: Extent1d,
    ends: [VertexId; 2],
    cuts: Vec<(f64, VertexId)>,
}

/// A stretch of an [`Arc`] between two of its cuts.
struct Stretch<'a> {
    piece: Piece,
    curve: &'a Curve,
    over: Extent1d,
    /// In order of their ids.
    ends: [VertexId; 2],
    /// Whether it is a part of its edge, cut from it here.
    cut: bool,
}

impl<'a> RingReader<'a> {
    /// What is done to the ring between the edges `new` and `old`; `None` where the face stays: it
    /// is no ring of no width, or an old piece is not proved to be held by a face it is put on
    /// ([`round_holds`], row `PF7192`). Each piece is asked of every face its own new piece bounds,
    /// as the edges will be cut: an old arc the round's vertices part goes on several of them.
    ///
    /// # Errors
    ///
    /// Arcs of one circle whose pieces do not match one for one: [`InsertError::Ring`]. Other curves
    /// not decided to be one: [`InsertError::OneCurve`]. Two feet not told to be one point or two, or a
    /// piece between two that is not told to be longer than its accuracy: [`InsertError::SeamFeet`].
    // perf: a projection per vertex left inside the other side, a curve-to-surface gap per piece and
    // face it goes on, and a curve-to-curve gap per piece each way beside a rail that is no circle
    pub(super) fn read(
        &self,
        new: &[EdgeId],
        old: &[EdgeId],
        budget: &mut Budget,
    ) -> Result<Option<Taken>, InsertError> {
        self.pay(new.len() + old.len(), budget)?;
        let (Some(mut a), Some(mut b)) = (self.arcs(new), self.arcs(old)) else {
            return Ok(None);
        };
        let Some(told) = self.told(&a, &b, budget)? else {
            return Ok(None);
        };
        // sides told to be one curve that do not match are refused, any others are no ring
        let unmatched = || match told {
            Told::Circle => Err(InsertError::Ring { face: self.face }),
            Told::Loops => Ok(None),
        };
        let within = self.within(told, &a, &b);
        let Some(merges) = self.merges(&mut a, &mut b, within, budget)? else {
            return unmatched();
        };
        if !(self.cut(&mut a, &b, within, budget)? && self.cut(&mut b, &a, within, budget)?) {
            return unmatched();
        }
        self.pay(a.iter().chain(&b).map(|x| 1 + x.cuts.len()).sum(), budget)?;
        let (Some(news), Some(olds)) = (stretches(&a), stretches(&b)) else {
            return unmatched();
        };
        let Some(pairs) = self.pairs(&news, &olds, within, budget)? else {
            return unmatched();
        };
        for (n, o) in &pairs {
            for f in self.beside(n.piece.edge, budget)? {
                if !self.holds(f, o, budget)? {
                    return Ok(None);
                }
            }
        }
        let mut open = false;
        for (n, o) in &pairs {
            self.pay(1, budget)?;
            if (self.apart)([(o.piece.edge, o.over), (n.piece.edge, n.over)], budget)? {
                return unmatched();
            }
            match self.runs_with(n, o, within, budget)? {
                Some(true) => {}
                Some(false) => return unmatched(),
                None => open = true,
            }
        }
        if open {
            return Err(InsertError::OneCurve { face: self.face });
        }
        self.pay(pairs.len(), budget)?;
        if !pairs.iter().all(|(_, o)| !o.cut || self.stands(o)) {
            return Err(InsertError::SeamFeet { face: self.face });
        }
        let pairs = pairs.iter().map(|(n, o)| [n.piece, o.piece]).collect();
        let cuts = a
            .into_iter()
            .chain(b)
            .filter(|x| !x.cuts.is_empty())
            .map(|x| Cuts {
                edge: x.edge,
                at: x.cuts,
            })
            .collect();
        Ok(Some(Taken {
            merges,
            cuts,
            pairs,
        }))
    }

    fn pay(&self, steps: usize, budget: &mut Budget) -> Result<(), InsertError> {
        pay(steps, budget, self.stop)
    }

    /// How near points of the two sides are one: the reach, and for two circles what the rounding of
    /// their coordinates alone may add ([`not_told`], row `PF10289`), as the two rims are read.
    fn within(&self, told: Told, a: &[Arc<'_>], b: &[Arc<'_>]) -> f64 {
        let more = match (told, a.first(), b.first()) {
            (Told::Circle, Some(a), Some(b)) => not_told(a.curve, b.curve, self.reach),
            _ => 0.0,
        };
        self.reach + more
    }

    /// The edges `set` as they are; `None` where one has no curve.
    fn arcs(&self, set: &[EdgeId]) -> Option<Vec<Arc<'a>>> {
        set.iter()
            .map(|&edge| {
                let e = self.draft.edge(edge)?;
                let EdgeShape::Curve { curve, interval } = e.shape()? else {
                    return None;
                };
                Some(Arc {
                    edge,
                    curve,
                    over: *interval,
                    ends: e.ends(),
                    cuts: Vec::new(),
                })
            })
            .collect()
    }

    /// Whether the arcs `new` and `old` may each go once round one curve, within the reach, and by
    /// what: the arcs of one circle by their turn; any others (row `PF7553`: a G2 round's rail is a
    /// row of its net) as the two loops of the face, unless an arc's middle is in the box of none of
    /// the other loop's.
    fn told(
        &self,
        new: &[Arc<'_>],
        old: &[Arc<'_>],
        budget: &mut Budget,
    ) -> Result<Option<Told>, InsertError> {
        let circles = |set: &[Arc<'_>]| {
            set.iter()
                .map(|x| match x.curve {
                    Curve::Circle(c) => Some((*c, x.over)),
                    _ => None,
                })
                .collect::<Option<Vec<(Circle, Extent1d)>>>()
        };
        self.pay(new.len() + old.len(), budget)?;
        if let (Some(a), Some(b)) = (circles(new), circles(old)) {
            let Some((first, _)) = a.first().or_else(|| b.first()) else {
                return Ok(None);
            };
            let whole = |arcs: &[(Circle, Extent1d)]| {
                let turn = arcs.iter().map(|(_, i)| i.length()).sum::<f64>();
                !arcs.is_empty() && (turn - TAU).abs() * first.radius().mm() <= self.reach
            };
            let one = a
                .iter()
                .chain(&b)
                .all(|(c, _)| same_circle(first, c) <= self.within(Told::Circle, new, old));
            return Ok((one && whole(&a) && whole(&b)).then_some(Told::Circle));
        }
        let Some(rec) = self.draft.face(self.face).map(scx_brep::Face::record) else {
            return Ok(None);
        };
        let [mut news, mut olds] = [new, old].map(|x| x.iter().map(|x| x.edge).collect::<Vec<_>>());
        news.sort_unstable();
        olds.sort_unstable();
        let mut all = |l: &LoopRecord, set: &[EdgeId]| -> Result<bool, InsertError> {
            if l.uses.len() != set.len() {
                return Ok(false);
            }
            self.pay(set.len(), budget)?;
            Ok(l.uses.iter().all(|u| set.binary_search(&u.edge).is_ok()))
        };
        let two = match rec.loops.as_slice() {
            [l, m] => (all(l, &news)? && all(m, &olds)?) || (all(l, &olds)? && all(m, &news)?),
            [l] => self.there_and_back(l, &news, &olds, budget)?,
            _ => false,
        };
        if !two {
            return Ok(None);
        }
        let (a, b) = (self.places(new, budget)?, self.places(old, budget)?);
        let both = self.near(&b, &a, budget)? && self.near(&a, &b, budget)?;
        Ok(both.then_some(Told::Loops))
    }

    /// Whether the one loop `l` goes once round along the edges `news` and once along `olds`, each
    /// side in one run and closed on the vertex where the two change over (row `PF11549`,
    /// [`Sides::back_along`]). Both sets are sorted.
    fn there_and_back(
        &self,
        l: &LoopRecord,
        news: &[EdgeId],
        olds: &[EdgeId],
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        if l.uses.len() != news.len() + olds.len() {
            return Ok(false);
        }
        self.pay(2 * l.uses.len(), budget)?;
        let is_new = |e: EdgeId| news.binary_search(&e).is_ok();
        if !l
            .uses
            .iter()
            .all(|u| is_new(u.edge) || olds.binary_search(&u.edge).is_ok())
        {
            return Ok(false);
        }
        let start = |u: &EdgeUse| self.draft.edge(u.edge).map(|e| e.geometry().start(u.sense));
        Ok(two_runs(l, is_new, start))
    }

    /// The middle of each arc of `set` and the box it lies in, a unit for each pole of a net's row.
    fn places(
        &self,
        set: &[Arc<'_>],
        budget: &mut Budget,
    ) -> Result<Vec<(Point3, [Ivl; 3])>, InsertError> {
        let place = |x: &Arc<'_>| {
            let poles = match x.curve {
                Curve::Nurbs(c) => c.points().len(),
                _ => 1,
            };
            self.pay(poles, budget)?;
            let b = x.curve.enclose_over(x.over.min(), x.over.max());
            Ok((x.curve.point(x.over.mid()), [b.x, b.y, b.z]))
        };
        set.iter().map(place).collect()
    }

    /// Whether the middle of each of `set` is within the reach of the box of one of `by`.
    fn near(
        &self,
        set: &[(Point3, [Ivl; 3])],
        by: &[(Point3, [Ivl; 3])],
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        for (p, _) in set {
            let mut found = false;
            for (_, b) in by {
                self.pay(1, budget)?;
                found = b
                    .iter()
                    .zip([p.x, p.y, p.z])
                    .all(|(b, p)| b.lo - self.reach <= p && p <= b.hi + self.reach);
                if found {
                    break;
                }
            }
            if !found {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The vertices of the two sides that become one, each new end with the first old one `within`
    /// that, and the sides' ends as they are then; `None` where a vertex is not there.
    fn merges(
        &self,
        new: &mut [Arc<'a>],
        old: &mut [Arc<'a>],
        within: f64,
        budget: &mut Budget,
    ) -> Result<Option<Vec<[VertexId; 2]>>, InsertError> {
        let arcs = new.len() + old.len();
        self.pay(arcs, budget)?;
        let mut merges = Vec::new();
        let mut olds = ends_of(old);
        // read as the sides came: a merge moves no curve
        let ways = [&*new, &*old].map(|side| {
            let side: Vec<_> = side.iter().map(|x| (x.curve, x.over, x.ends)).collect();
            ways_of(&side)
        });
        let [news_way, olds_way] = ways;
        for v in ends_of(new) {
            if olds.binary_search(&v).is_ok() {
                continue;
            }
            let Some(at) = self.point(v) else {
                return Ok(None);
            };
            let (mut one, mut refused) = (None, None);
            for &w in &olds {
                self.pay(1, budget)?;
                let ways =
                    [(&news_way, v), (&olds_way, w)].map(|(x, v)| x.get(&v).copied().flatten());
                let allowed = allowance(self.draft, [v, w], self.res);
                let said = self.point(w).map_or(Feet::Two, |p| {
                    one_foot([at, p], ways, within, allowed, self.res)
                });
                if said == Feet::One {
                    one = Some(w);
                    break;
                }
                refused = refused.or_else(|| said.refusal(self.face));
            }
            if let (None, Some(why)) = (one, refused) {
                return Err(why);
            }
            let Some(w) = one else { continue };
            let [keep, gone] = (self.survivor)([w, v], budget)?;
            self.pay(arcs, budget)?;
            for x in new.iter_mut().chain(old.iter_mut()) {
                for end in x.ends.iter_mut().filter(|end| **end == gone) {
                    *end = keep;
                }
            }
            olds = ends_of(old);
            merges.push([keep, gone]);
        }
        Ok(Some(merges))
    }

    /// Cuts the arcs `side` where the ends of `by` that are none of theirs stand inside them;
    /// whether each stands inside one.
    fn cut(
        &self,
        side: &mut [Arc<'_>],
        by: &[Arc<'_>],
        within: f64,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        self.pay(side.len() + by.len(), budget)?;
        let own = ends_of(side);
        for v in ends_of(by) {
            if own.binary_search(&v).is_ok() {
                continue;
            }
            let Some(p) = self.point(v) else {
                return Ok(false);
            };
            let mut inside_one = false;
            for x in side.iter_mut() {
                self.pay(1, budget)?;
                if let Some(t) = inside(x.curve, x.over, p, within, budget, self.stop)? {
                    x.cuts.push((t, v));
                    inside_one = true;
                    break;
                }
            }
            if !inside_one {
                return Ok(false);
            }
        }
        for x in side {
            self.pay(1 + x.cuts.len(), budget)?;
            x.cuts.sort_by(|p, q| p.0.total_cmp(&q.0));
        }
        Ok(true)
    }

    /// Each of `news` with the one of `olds` between the same vertices, and every one of them used
    /// once; of two there (a ring in two arcs) the one its middle is beside. `None` where they do
    /// not match so.
    fn pairs<'s>(
        &self,
        news: &'s [Stretch<'a>],
        olds: &'s [Stretch<'a>],
        within: f64,
        budget: &mut Budget,
    ) -> Result<Option<Vec<(&'s Stretch<'a>, &'s Stretch<'a>)>>, InsertError> {
        if news.len() != olds.len() {
            return Ok(None);
        }
        self.pay(news.len() + olds.len(), budget)?;
        // those between the same vertices together, in the order they were, each with whether it is
        // taken
        let mut by_ends: BTreeMap<[VertexId; 2], Vec<(&'s Stretch<'a>, bool)>> = BTreeMap::new();
        for o in olds {
            by_ends.entry(o.ends).or_default().push((o, false));
        }
        let mut pairs = Vec::with_capacity(news.len());
        for n in news {
            self.pay(1, budget)?;
            let Some(ends) = by_ends.get_mut(&n.ends) else {
                return Ok(None);
            };
            let found = if let [_] = ends.as_slice() {
                Some(0)
            } else {
                let mid = n.curve.point(n.over.mid());
                let mut found = None;
                for (k, (o, _)) in ends.iter().enumerate() {
                    self.pay(1, budget)?;
                    if let Some(Inversion::Inside(foot)) =
                        invert_on(o.curve, &o.over, mid, budget, self.stop)?
                        && (o.curve.point(foot.at) - mid).length() <= within
                    {
                        found = Some(k);
                        break;
                    }
                }
                found
            };
            let Some((o, taken)) = found.and_then(|k| ends.get_mut(k)) else {
                return Ok(None);
            };
            if core::mem::replace(taken, true) {
                return Ok(None);
            }
            pairs.push((n, *o));
        }
        Ok(Some(pairs))
    }

    /// Whether the stretches `n` and `o` run along each other from end to end, each `within` that of
    /// the other everywhere; `None` where that is not decided.
    ///
    /// Two arcs about one axis in parallel planes, but for a rounding ([`one_axis`]), are a gap apart
    /// that is constant only where they are exactly coaxial, and each is bounded over its own angles
    /// against the other's in closed form ([`circle_on_arc`]): a search for that gap ends with a
    /// bracket too wide to say anything of two that are just the reach apart (row `PF10289`). The gap of any other two, tilted or off one axis, changes along them, and what
    /// holds at their ends and middles says nothing of the rest: it is searched for both ways.
    fn runs_with(
        &self,
        n: &Stretch<'_>,
        o: &Stretch<'_>,
        within: f64,
        budget: &mut Budget,
    ) -> Result<Option<bool>, InsertError> {
        self.pay(2, budget)?;
        if let (Curve::Circle(c), Curve::Circle(d)) = (n.curve, o.curve)
            && one_axis(c, d)
            && circle_on_arc(c, n.over, d, o.over, within)
            && circle_on_arc(d, o.over, c, n.over, within)
        {
            return Ok(Some(true));
        }
        let mut all = Some(true);
        for (on, x) in [(o, n), (n, o)] {
            match along_within(
                (on.curve, &on.over),
                (x.curve, &x.over),
                self.reach,
                budget,
                self.stop,
            )? {
                Some(true) => {}
                Some(false) => return Ok(Some(false)),
                None => all = None,
            }
        }
        Ok(all)
    }

    /// The faces edge `e` bounds beside the ring.
    fn beside(&self, e: EdgeId, budget: &mut Budget) -> Result<Vec<FaceId>, InsertError> {
        let edge = self.draft.edge(e);
        self.pay(1 + edge.map_or(0, |e| e.fins().len()), budget)?;
        let mut faces: Vec<FaceId> = edge
            .into_iter()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .filter(|&f| f != self.face)
            .collect();
        faces.sort_unstable();
        faces.dedup();
        Ok(faces)
    }

    /// Whether face `f` is proved to hold the old stretch `o` put on it. One whose distance is not
    /// known is held only by its closed form there.
    fn holds(&self, f: FaceId, o: &Stretch<'_>, budget: &mut Budget) -> Result<bool, InsertError> {
        let Some(f) = self.draft.face(f) else {
            return Ok(false);
        };
        let surface = &f.record().surface;
        let held = round_holds(
            surface,
            (o.curve, o.over),
            (self.res, self.res.zone().mm()),
            true,
            budget,
            self.stop,
        )?;
        Ok(held.unwrap_or_else(|| pcurve_of(o.curve, surface, o.over, self.res).is_ok()))
    }

    /// Whether the piece `o` cut from an old edge is told to be an edge: its ends two places and itself
    /// longer than its accuracy, as the finish and the Full check measure both.
    fn stands(&self, o: &Stretch<'_>) -> bool {
        let [v, w] = o.ends;
        let two = v == w
            || matches!((self.point(v), self.point(w)), (Some(p), Some(q))
                if surely_apart([p, q], allowance(self.draft, o.ends, self.res)));
        let own = self
            .draft
            .edge(o.piece.edge)
            .and_then(scx_brep::Edge::accuracy);
        two && edge_too_short(o.curve, o.over, self.res).is_none()
            && surely_longer(o.curve, o.over, reach_of(own, self.res))
    }

    fn point(&self, v: VertexId) -> Option<Point3> {
        self.draft.vertex(v).map(scx_brep::Vertex::point)
    }
}

/// Whether two circles stand about one axis in parallel planes, but for the rounding of their
/// coordinates. A screen: the gap between them is the same all round only where they are exactly
/// coaxial, and the caller bounds it.
fn one_axis(a: &Circle, b: &Circle) -> bool {
    let (p, q, z) = (
        a.frame().origin(),
        b.frame().origin(),
        b.frame().z().as_vec(),
    );
    let place = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
    let far = place(p)
        .max(place(q))
        .max(a.radius().mm())
        .max(b.radius().mm());
    a.frame().z().as_vec().cross(z).length() <= EFF_ZERO_RAD
        && (p - q).cross(z).length() <= rounding_of_copies(far).mm()
}

/// How a rim runs on through one of its vertices.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Way {
    /// Which way, a unit vector.
    dir: Vec3,
    /// The size of what the curve's points are summed from, about its own middle: what their rounding
    /// goes by beside that of the coordinates themselves.
    size: f64,
}

impl Way {
    /// How `curve` runs at `t`, read on the side `from`, over the run `over`.
    pub(super) fn of(curve: &Curve, over: Extent1d, t: f64, from: Approach) -> Option<Self> {
        let size = match curve {
            Curve::Line(_) => 0.0,
            Curve::Circle(c) => c.radius().mm(),
            _ => {
                let foot = curve.point(t);
                [over.min(), over.mid(), over.max()]
                    .map(|t| (curve.point(t) - foot).length())
                    .into_iter()
                    .fold(0.0, f64::max)
            }
        };
        let dir = curve.tangent_dir(t, from).map(Vec3::from)?;
        Some(Self { dir, size })
    }
}

/// How a rim runs on through each of its vertices; `None` where it turns there. The rim's edges are
/// given by their curves, runs and ends.
pub(super) fn ways_of(
    side: &[(&Curve, Extent1d, [VertexId; 2])],
) -> BTreeMap<VertexId, Option<Way>> {
    let mut ways: BTreeMap<VertexId, Option<Way>> = BTreeMap::new();
    for (curve, over, ends) in side {
        let at = [(over.min(), Approach::Above), (over.max(), Approach::Below)];
        for (&v, (t, from)) in ends.iter().zip(at) {
            let way = Way::of(curve, *over, t, from);
            ways.entry(v)
                .and_modify(|had| {
                    *had = had.zip(way).and_then(|(a, b)| {
                        a.dir
                            .is_parallel_to(b.dir, PARALLEL_ANGLE_RAD)
                            .then(|| Way {
                                size: a.size.max(b.size),
                                ..a
                            })
                    });
                })
                .or_insert(way);
        }
    }
    ways
}

/// How near a place is taken for the one a record stands at: its accuracy, at least the resolution.
fn reach_of(recorded: Option<&Recorded>, res: Resolution) -> f64 {
    let zone = res.zone().mm();
    recorded.map_or(zone, |r| r.acc.length().mm().max(zone))
}

/// How near each other two vertices are one place, as the Full check reads them: the wider of their
/// reaches. One the draft does not hold has none of its own.
pub(super) fn allowance(draft: &Draft, of: [VertexId; 2], res: Resolution) -> f64 {
    of.into_iter()
        .map(|v| reach_of(draft.vertex(v).and_then(scx_brep::Vertex::accuracy), res))
        .fold(0.0, f64::max)
}

/// Whether two stored points are farther apart than `allowed`, proved: by the enclosure of their
/// distance.
fn surely_apart([p, q]: [Point3; 2], allowed: f64) -> bool {
    over([p, q].map(|p| [p.x, p.y, p.z].map(Ivl::from)), allowed)
}

/// Whether two enclosed points are farther apart than `allowed` wherever they lie.
fn over([p, q]: [[Ivl; 3]; 2], allowed: f64) -> bool {
    let [x, y, z] = [(p[0], q[0]), (p[1], q[1]), (p[2], q[2])].map(|(a, b)| (a - b) * (a - b));
    (x + y + z).sqrt().lo > allowed
}

/// Whether `curve` spans more than `allowed` over the run `run`, proved: exactly where its span has a
/// closed form, else by the enclosures of its ends and its middle.
fn surely_longer(curve: &Curve, run: Extent1d, allowed: f64) -> bool {
    if let Some(span) = curve.exact_span(&run) {
        return !span.within(allowed);
    }
    let [a, m, b] = [0.0, 0.5, 1.0].map(|s| {
        let p = curve.point_over(Ivl::from(run.min() + (run.max() - run.min()) * s));
        [p.x, p.y, p.z]
    });
    [[a, m], [a, b], [m, b]]
        .into_iter()
        .any(|x| over(x, allowed))
}

/// What the feet of two seams on a ring's two rims are, once the ring goes ([`one_foot`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Feet {
    /// One point.
    One,
    /// Two points.
    Two,
    /// One or two: their stored places do not say.
    Untold,
    /// One along the rims, but farther from each other than the rims are one within: the ring between
    /// them is wider than the resolution, and is no ring of no width.
    RingBetween,
}

impl Feet {
    /// Why a blend that leaves such feet on the ring `face` is refused; `None` where it need not be.
    pub(super) fn refusal(self, face: FaceId) -> Option<InsertError> {
        match self {
            Self::One | Self::Two => None,
            Self::Untold => Some(InsertError::SeamFeet { face }),
            Self::RingBetween => Some(InsertError::RingBetween { face }),
        }
    }
}

/// Whether the feet `at` of two seams on a ring's two rims are one point of the one rim that is left
/// (row `PF11782`), `ways` how each rim runs on there ([`ways_of`]), the rims one `within` that.
///
/// The rims are one within the reach, which is more than the resolution: across the rim the feet may be
/// the ring's width apart and are one point still. Along it they are two places as any two are, the
/// resolution or more apart, and only two nearer than that are one. One vertex for both ends a seam
/// beside the ruling its wall closes on, and a wall closes on no more than the resolution. At a corner
/// of either rim there is no along: one ball says.
///
/// How far apart they are along the rim is the difference of the two points, which is near exact, and
/// is off by what each was rounded by along the rim ([`off_along`]): how far out the feet are square to
/// the rim says nothing. One where it is less than the resolution for certain. Else two, but only where
/// the points as they are stored are farther apart than `allowed` for certain ([`allowance`]): a
/// distance that is the resolution as far as its rounding tells may be stored on either side of it.
/// Where it tells no better than [`NOT_TOLD`] of the resolution, there is no answer either.
///
/// Feet that are one along the rims and still more than `within` from each other lie on rims farther apart
/// than the resolution (`within` is at least twice it): one point for both would take a ring away that is
/// wide enough to stay (D190), so there is none ([`Feet::RingBetween`]).
pub(super) fn one_foot(
    at: [Point3; 2],
    ways: [Option<Way>; 2],
    within: f64,
    allowed: f64,
    res: Resolution,
) -> Feet {
    let [p, q] = at;
    let apart = q - p;
    let [Some(a), Some(b)] = ways else {
        return if apart.length() <= within {
            Feet::One
        } else {
            Feet::Two
        };
    };
    let zone = res.zone().mm();
    let said = [a, b].map(|way| {
        let along = apart.dot(way.dir);
        if (apart - way.dir * along).length() > within {
            return Some(false);
        }
        let (along, off) = (along.abs(), off_along(at, way));
        if along + off < zone {
            Some(true)
        } else if along - off >= zone || off <= NOT_TOLD * zone {
            Some(false)
        } else {
            None
        }
    });
    if said.contains(&Some(true)) {
        if apart.length() <= within {
            Feet::One
        } else {
            Feet::RingBetween
        }
    } else if said.contains(&None) || !surely_apart(at, allowed) {
        Feet::Untold
    } else {
        Feet::Two
    }
}

/// How far off the distance of the points `at` along `way` may be by their rounding: that of each
/// coordinate, by its part of the way, and that of the sum about the rim's own middle each point is.
fn off_along(at: [Point3; 2], way: Way) -> f64 {
    let [p, q] = at;
    let d = way.dir;
    let places: f64 = [(d.x, p.x, q.x), (d.y, p.y, q.y), (d.z, p.z, q.z)]
        .into_iter()
        .map(|(d, p, q)| d.abs() * (p.abs() + q.abs()))
        .sum();
    gamma(4) * places + rounding_of_copies(way.size).mm()
}

/// The ends of `side`, each once.
fn ends_of(side: &[Arc<'_>]) -> Vec<VertexId> {
    let mut ends: Vec<VertexId> = side.iter().flat_map(|x| x.ends).collect();
    ends.sort_unstable();
    ends.dedup();
    ends
}

/// The stretches of `side` between its cuts; `None` where two cuts are at one parameter.
fn stretches<'a>(side: &[Arc<'a>]) -> Option<Vec<Stretch<'a>>> {
    let mut out = Vec::new();
    for x in side {
        let [start, end] = x.ends;
        let mut from = (x.over.min(), start);
        let last = (x.over.max(), end);
        for (nth, &to) in x.cuts.iter().chain([&last]).enumerate() {
            let mut ends = [from.1, to.1];
            ends.sort_unstable();
            out.push(Stretch {
                piece: Piece { edge: x.edge, nth },
                cut: !x.cuts.is_empty(),
                curve: x.curve,
                over: Extent1d::new(from.0, to.0).filter(|i| i.length() > 0.0)?,
                ends,
            });
            from = to;
        }
    }
    Some(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]
pub(super) mod tests {
    use core::f64::consts::PI;

    use scx_brep::{EdgeGeom, FaceRecord, LoopRecord, ShellRecord, UseGeom, VertexRecord};
    use scx_curve::{Curve2, Line, Line2};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_surface::{Plane, Surface, Torus};

    use super::*;

    /// What the insert joins two vertices within: twice the resolution, and a trace's bound.
    const REACH: f64 = 2.42e-5;

    /// The runs stopped during their walks, each known by its own [`Stop`], and how many more times
    /// [`pay`] looks before that is set.
    static LOOKS: std::sync::Mutex<Vec<(usize, usize)>> = std::sync::Mutex::new(Vec::new());

    /// Sets `stop` once [`pay`] has looked as often as [`stopped_after`] says.
    pub(super) fn tick(stop: &Stop) {
        let key = std::ptr::from_ref(stop) as usize;
        let mut runs = LOOKS.lock().unwrap();
        if let Some(run) = runs.iter_mut().find(|r| r.0 == key) {
            match run.1.checked_sub(1) {
                Some(left) => run.1 = left,
                None => stop.set(),
            }
        }
    }

    /// `run` with its `stop` set at the look after `looks` of them, as one that comes during its
    /// walks.
    pub(in crate::insert) fn stopped_after<T>(
        stop: &Stop,
        looks: usize,
        run: impl FnOnce() -> T,
    ) -> T {
        let key = std::ptr::from_ref(stop) as usize;
        LOOKS.lock().unwrap().push((key, looks));
        let out = run();
        LOOKS.lock().unwrap().retain(|r| r.0 != key);
        out
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn up(z: f64) -> Frame {
        let [z_axis, x_axis] = [Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)];
        Frame::new(Point3::new(0.0, 0.0, z), z_axis, x_axis).unwrap()
    }

    /// The tube of radius 1 under the plane `z = 0`, touching it along the circle of 5: a round
    /// that runs on past its rail there.
    fn tube() -> Torus {
        Torus::new(up(-1.0), mm(5.0), mm(1.0), Sense::Forward).unwrap()
    }

    /// The part of [`tube`] inside the circle of 5 between two angles as a net, which ends at its
    /// rail.
    fn ending([from, to]: [f64; 2]) -> Surface {
        // in turns: from the tube's top round to its inner side
        let over = Extent2d::from_bounds(from / TAU, 0.25, to / TAU, 0.5).unwrap();
        Surface::Nurbs(std::sync::Arc::new(tube().to_nurbs(&over).unwrap()))
    }

    /// A face on `surface` with the edges of each of `loops` in turn.
    fn face(draft: &mut Draft, surface: Surface, loops: &[&[EdgeId]]) -> FaceId {
        let region = draft.add_region(true).unwrap();
        let shell = draft.add_shell(ShellRecord::new(region)).unwrap();
        let line = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let loops = loops
            .iter()
            .map(|l| {
                let uses = l
                    .iter()
                    .map(|&e| EdgeUse::new(e, Sense::Forward, geom.clone()));
                LoopRecord::new(uses.collect())
            })
            .collect();
        draft
            .add_face(FaceRecord::new(surface, [shell; 2], loops))
            .unwrap()
    }

    fn read(
        draft: &Draft,
        face: FaceId,
        new: &[EdgeId],
        old: &[EdgeId],
    ) -> Result<Option<Taken>, InsertError> {
        let stop = Stop::new();
        let reader = RingReader {
            draft,
            face,
            survivor: &|[a, b], _| Ok(if b < a { [b, a] } else { [a, b] }),
            apart: &|_, _| Ok(false),
            reach: REACH,
            res: Resolution::default(),
            stop: &stop,
        };
        reader.read(new, old, &mut Budget::unlimited())
    }

    /// The ring of `z = 0` from the circle of 5, a round's rim in two arcs that part at the angles
    /// `0` and `at`, out to the circle `gap` wider, one edge from the angle `0`. The arc `ends` (0
    /// up to `at`, 1 past it) is the rail of the net that ends there, the other of the tube that
    /// runs on. `swapped` makes the arc past `at` first.
    fn ring(gap: f64, at: f64, ends: usize, swapped: bool) -> Result<Option<Taken>, InsertError> {
        let mut draft = Draft::new();
        let circle = |r: f64| Circle::new(up(0.0), mm(r), Sense::Forward).unwrap();
        let mut vertex = |r: f64, a: f64| {
            let p = circle(r).point(a);
            draft.add_vertex(VertexRecord::new(p)).unwrap()
        };
        let [w, u, v] = [vertex(5.0 + gap, 0.0), vertex(5.0, 0.0), vertex(5.0, at)];
        let mut edge = |r: f64, [from, to]: [f64; 2], ends: [VertexId; 2]| {
            let shape = EdgeShape::Curve {
                curve: Curve::Circle(circle(r)),
                interval: Extent1d::new(from, to).unwrap(),
            };
            draft.add_edge(EdgeGeom::new(shape, ends)).unwrap()
        };
        let old = edge(5.0 + gap, [0.0, TAU], [w, w]);
        let mut new = [([0.0, at], [u, v]), ([at, TAU], [v, u])];
        if swapped {
            new.reverse();
        }
        let overs = new.map(|(over, _)| over);
        let new = new.map(|(over, ends)| edge(5.0, over, ends));
        for (k, e) in new.into_iter().enumerate() {
            let past = usize::from(swapped) ^ k;
            let on = if past == ends {
                ending(overs[k])
            } else {
                Surface::Torus(tube())
            };
            face(&mut draft, on, &[&[e]]);
        }
        let top = face(
            &mut draft,
            Surface::Plane(Plane::new(up(0.0))),
            &[&[old], &new],
        );
        read(&draft, top, &new, &[old])
    }

    /// Which rail each of four edges, two of each of two rails, is of; and the uses of one loop in
    /// `order`, each with the vertex it starts at.
    fn one_loop(order: &[(u32, u32)]) -> Result<Option<Sides>, InsertError> {
        let line = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let uses = order
            .iter()
            .map(|&(e, _)| EdgeUse::new(EdgeId::from_raw(e), Sense::Forward, geom.clone()));
        let starts: BTreeMap<EdgeId, VertexId> = order
            .iter()
            .map(|&(e, v)| (EdgeId::from_raw(e), VertexId::from_raw(v)))
            .collect();
        let rail = |e: EdgeId| {
            let on = [[0, 1], [2, 3]].map(|r| r.map(EdgeId::from_raw).contains(&e));
            on.iter().position(|&x| x).map(|k| (0, k))
        };
        Sides::back_along(
            &LoopRecord::new(uses.collect()),
            rail,
            |u| starts.get(&u.edge).copied(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    /// Review 1380Q: two rails in two halves each make a ring only where the loop goes once round
    /// each in one run, wherever it begins. The halves in turn (A, B, A, B) add up to two whole
    /// circles as well, and so do two runs that change over at two places; neither is one.
    #[test]
    fn one_loop_is_a_ring_only_in_two_whole_runs() {
        let ids = |x: [u32; 2]| x.map(EdgeId::from_raw).to_vec();
        let both = Sides {
            old: ids([0, 1]),
            new: ids([2, 3]),
        };
        for by in 0..4 {
            let mut runs = [(0, 7), (1, 8), (2, 7), (3, 8)];
            runs.rotate_left(by);
            assert_eq!(one_loop(&runs).unwrap().as_ref(), Some(&both), "by {by}");
            let mut turns = [(0, 7), (2, 8), (1, 7), (3, 8)];
            turns.rotate_left(by);
            assert_eq!(one_loop(&turns).unwrap(), None, "by {by}");
            let mut apart = [(0, 7), (1, 8), (2, 9), (3, 8)];
            apart.rotate_left(by);
            assert_eq!(one_loop(&apart).unwrap(), None, "by {by}");
        }
    }

    /// Review 1240T: an old rim the round's two arcs part goes on two faces. The tube holds its
    /// part of a rim 1.5e-5 away; the net, which ends at its rail, does not, wherever the parting is
    /// and whichever of the two is made first, though the rim's middle is on the tube. A rim 6e-6
    /// away is held by both.
    #[test]
    fn each_part_of_a_rim_is_asked_of_the_face_it_goes_on() {
        // 270 and 90 degrees, and the parting on either side of the rim's middle
        for (at, ends, swapped) in [
            (1.5 * PI, 1, false),
            (0.5 * PI, 0, true),
            (1.01 * PI, 1, true),
            (0.99 * PI, 0, false),
        ] {
            let what = format!("{at} {ends} {swapped}");
            assert_eq!(ring(1.5e-5, at, ends, swapped).unwrap(), None, "{what}");
            let taken = ring(6e-6, at, ends, swapped).unwrap().unwrap();
            assert_eq!(taken.merges.len(), 1, "{what}");
            let [cut] = taken.cuts.as_slice() else {
                panic!("{what}: {taken:?}")
            };
            assert_eq!(cut.at.len(), 1, "{what}");
            assert!((cut.at[0].0 - at).abs() < 1e-9, "{what}");
            let mut old = taken.pairs.iter().map(|[_, o]| o.nth).collect::<Vec<_>>();
            old.sort_unstable();
            assert_eq!(old, [0, 1], "{what}");
        }
    }

    /// The control: where both arcs are the tube's, a rim 1.5e-5 away goes.
    #[test]
    fn a_rim_both_faces_hold_goes() {
        assert!(ring(1.5e-5, 1.5 * PI, 2, false).unwrap().is_some());
    }

    /// Review 1240T: two loops of the sides of a square, one with a spike at a corner that is under
    /// the reach along every axis and `sqrt 3` times that long. Its tip is on nothing of the other
    /// loop, so the two are not one curve. The control is the loop without it.
    #[test]
    fn a_piece_shorter_than_the_reach_is_still_measured() {
        for spike in [false, true] {
            let mut draft = Draft::new();
            let side = |draft: &mut Draft, pts: &[Point3]| -> Vec<EdgeId> {
                let at: Vec<VertexId> = pts
                    .iter()
                    .map(|&p| draft.add_vertex(VertexRecord::new(p)).unwrap())
                    .collect();
                (0..pts.len())
                    .map(|i| {
                        let j = (i + 1) % pts.len();
                        let d = pts[j] - pts[i];
                        let shape = EdgeShape::Curve {
                            curve: Curve::Line(Line::new(pts[i], d).unwrap()),
                            interval: Extent1d::new(0.0, d.length()).unwrap(),
                        };
                        draft
                            .add_edge(EdgeGeom::new(shape, [at[i], at[j]]))
                            .unwrap()
                    })
                    .collect()
            };
            let square = |by: f64| {
                [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
                    .map(|[x, y]| Point3::new(x, y, by))
                    .to_vec()
            };
            let old = side(&mut draft, &square(0.0));
            let mut pts = square(1e-6);
            if spike {
                let d = 0.95 * REACH;
                // out from the first corner and back to a point 1e-6 beside it
                pts.push(Point3::new(0.0, 1e-6, 1e-6));
                pts.push(Point3::new(-d, -d, d));
            }
            let new = side(&mut draft, &pts);
            let plane = || Surface::Plane(Plane::new(up(0.0)));
            face(&mut draft, plane(), &[&new]);
            let top = face(&mut draft, plane(), &[&old, &new]);
            let got = read(&draft, top, &new, &old).unwrap();
            assert_eq!(got.is_none(), spike, "{got:?}");
        }
    }

    /// Two circles about the origin, both from the X axis and split at 60 degrees, the first of
    /// `radii` tilted about that axis by the angle of sine `sin`, as the two rims of a ring. The rim
    /// `new` of the two is the new one, and lies on faces that hold the other.
    fn tilted(radii: [f64; 2], sin: f64, new: usize) -> Result<Option<Taken>, InsertError> {
        let mut draft = Draft::new();
        let z = Vec3::new(0.0, -sin, (1.0 - sin * sin).sqrt());
        let frames = [
            Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
            up(0.0),
        ];
        let rims = [0, 1].map(|k: usize| {
            let circle = Circle::new(frames[k], mm(radii[k]), Sense::Forward).unwrap();
            let [a, b] = [0.0, PI / 3.0].map(|t| {
                let v = VertexRecord::new(circle.point(t));
                draft.add_vertex(v).unwrap()
            });
            [([0.0, PI / 3.0], [a, b]), ([PI / 3.0, TAU], [b, a])].map(|([from, to], ends)| {
                let shape = EdgeShape::Curve {
                    curve: Curve::Circle(circle),
                    interval: Extent1d::new(from, to).unwrap(),
                };
                draft.add_edge(EdgeGeom::new(shape, ends)).unwrap()
            })
        });
        let old = 1 - new;
        for e in rims[new] {
            face(&mut draft, Surface::Plane(Plane::new(frames[old])), &[&[e]]);
        }
        let top = Surface::Plane(Plane::new(up(0.0)));
        let top = face(&mut draft, top, &[&rims[new], &rims[old]]);
        read(&draft, top, &rims[new], &rims[old])
    }

    /// Review 1369C: two tilted circles whose ends and middles are all within the reach of each other,
    /// and which part by more at 270 degrees, inside the long arc. They are not one, whichever of the
    /// two is new. The controls, one with half the tilt and one about one axis, are.
    #[test]
    fn tilted_circles_that_part_between_their_middles_are_not_one() {
        // the reach is 1.21 times 2e-5 here
        let (r, big) = (1.21e-4, 1.210_012_1e-4);
        let sin: f64 = 0.1999;
        let (h, out) = (r * sin, big - r * (1.0 - sin * sin).sqrt());
        assert!(scx_num::fmath::hypot(h, out) > REACH && r * sin + big - r < REACH);
        for new in [0, 1] {
            let got = tilted([r, big], sin, new);
            assert!(!matches!(got, Ok(Some(_))), "{new}: {got:?}");
            for clear in [0.1, 0.0] {
                let got = tilted([r, big], clear, new);
                let taken = got.unwrap().unwrap();
                assert_eq!(taken.pairs.len(), 2, "{new} {clear}");
            }
        }
    }

    /// Row `PF11782`: along the rim two feet are one nearer than the resolution and two farther; across it
    /// the ring's width says nothing. The resolution itself is told only where the points as stored are
    /// farther apart than that for certain. At a corner there is no along.
    #[test]
    fn two_feet_are_told_apart_along_the_rim_alone() {
        // powers of two: 268 km, 4 295 km and up
        const P28: f64 = 268_435_456.0;
        const P32: f64 = 16.0 * P28;
        const P36: f64 = 16.0 * P32;
        const P40: f64 = 16.0 * P36;
        let res = Resolution::default();
        let x = |s: f64, size: f64| {
            let dir = Vec3::new(s, 0.0, 0.0);
            Some(Way { dir, size })
        };
        // the feet from `p`, the second `along` and `across` farther
        let one = |p: [f64; 3], along: f64, across: f64, ways| {
            let [x, y, z] = p;
            let q = Point3::new(x + along, y + across, z);
            match one_foot([Point3::new(x, y, z), q], ways, 2e-5, res.zone().mm(), res) {
                Feet::One => Some(true),
                Feet::Two => Some(false),
                Feet::Untold => None,
                Feet::RingBetween => panic!("a ring between {p:?} and {q:?}"),
            }
        };
        let gaps = [
            (0.0, true),
            (9.5e-6, true),
            (9.9e-6, true),
            (1.1e-5, false),
            (2e-5, false),
        ];
        for (along, is_one) in gaps {
            for along in [along, -along] {
                // both ways round, on lines and on circles of 10 m
                for ways in [[x(1.0, 0.0); 2], [x(1.0, 1e4), x(-1.0, 1e4)]] {
                    let what = format!("{along} {ways:?}");
                    for across in [0.0, 1.7e-5] {
                        assert_eq!(one([0.0; 3], along, across, ways), Some(is_one), "{what}");
                    }
                    // however far out square to the rim
                    for far in [-1.0, P28, P32, -P40] {
                        for p in [[0.0, far, 0.0], [0.0, 0.0, far], [0.0, far, far]] {
                            assert_eq!(one(p, along, 0.0, ways), Some(is_one), "{what} {p:?}");
                        }
                    }
                    // and so far along it that the points are rounded to steps of 1.5e-11
                    assert_eq!(
                        one([1e5, 0.0, 0.0], along, 0.0, ways),
                        Some(is_one),
                        "{what}"
                    );
                    // steps of 6e-8 tell all but what is as near to the resolution
                    let said = one([P28, 0.0, 0.0], along, 0.0, ways);
                    let near = (along.abs() - 1e-5).abs() < 2e-7;
                    assert_eq!(said, (!near).then_some(is_one), "{what}");
                }
                assert_eq!(one([0.0; 3], along, 0.0, [x(1.0, 0.0), None]), Some(true));
            }
        }
        // the resolution and a rounding either side of it, on a circle of 10 m: not told by points a
        // rounding from it, told by those the ring's width apart as well
        let round = [x(1.0, 1e4), x(-1.0, 1e4)];
        for d in [1e-5, 1e-5 + 1e-14, 1e-5 - 1e-14] {
            for d in [d, -d] {
                for far in [0.0, P28, -P40] {
                    let said = one([0.0, 0.0, far], d, 0.0, round);
                    assert_eq!(said, (d.abs() > 1e-5).then_some(false), "{d:e} {far}");
                    assert_eq!(one([0.0, 0.0, far], d, 1.9e-5, round), Some(false));
                }
                assert_eq!(one([P28, 0.0, 0.0], d, 0.0, round), None, "{d:e}");
            }
        }
        // no farther apart than one of them is accurate: not two, and not one either
        let feet = [Point3::ORIGIN, Point3::new(1.5e-5, 0.0, 0.0)];
        for (allowed, said) in [
            (1.4e-5, Feet::Two),
            (1.5e-5, Feet::Untold),
            (1e-4, Feet::Untold),
        ] {
            assert_eq!(one_foot(feet, round, 2e-5, allowed, res), said, "{allowed}");
        }
        // steps of 1e-6: the same point is one, half as much again as the resolution is two, and
        // neither side of it near by is told; of 1.5e-5, not even the same point
        let along = |far: f64, d: f64| one([far, 0.0, 0.0], d, 0.0, [x(1.0, 0.0); 2]);
        assert_eq!(along(P32, 0.0), Some(true));
        assert_eq!(along(P32, 1.5e-5), Some(false));
        for d in [9.5e-6, 1.1e-5] {
            assert_eq!(along(P32, d), None);
        }
        assert_eq!(along(P36, 0.0), None);
    }

    /// The piece of an old rim between two feet is told to be an edge only where it is longer than the
    /// resolution and than its own accuracy for certain; its enclosure near the resolution holds that.
    #[test]
    fn a_piece_as_long_as_the_resolution_is_not_told_to_be_an_edge() {
        let res = Resolution::default();
        for up_by in [0.0, 268_435_456.0] {
            let rim = Curve::Circle(Circle::new(up(up_by), mm(11.0), Sense::Forward).unwrap());
            let run = |d: f64| Extent1d::new(0.0, d / 11.0).unwrap();
            for (d, allowed, longer) in [
                (9.5e-6, 1e-5, false),
                (1e-5 - 1e-14, 1e-5, false),
                (1e-5, 1e-5, false),
                (1.1e-5, 1e-5, true),
                (1.1e-5, 1.2e-5, false),
                // all but closed: its ends are near, its middle is not
                (11.0 * TAU - 1e-6, 1e-5, true),
                (11.0 * PI * 0.9, 1e-5, true),
            ] {
                assert_eq!(
                    surely_longer(&rim, run(d), allowed),
                    longer,
                    "{up_by} {d:e}"
                );
            }
            assert!(edge_too_short(&rim, run(9.5e-6), res).is_some());
        }
        // a line is decided to the last bit
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        for (d, longer) in [(1e-5, false), (1e-5_f64.next_up(), true)] {
            let run = Extent1d::new(0.0, d).unwrap();
            assert_eq!(surely_longer(&line, run, 1e-5), longer);
        }
    }

    /// Review 1395R: feet nearer than the resolution along the rims are one only where they are no more
    /// than the rims' reach from each other. Farther, the ring between the rims is wider than the
    /// resolution and is not taken away; under it, a ring 9e-6 wide is, at the same spacings.
    #[test]
    fn feet_across_a_ring_that_stays_are_not_one() {
        let res = Resolution::default();
        let ways = [Some(Way {
            dir: Vec3::new(0.0, 1.0, 0.0),
            size: 11.0,
        }); 2];
        for up in [0.0, 268_435_456.0] {
            for along in [9e-6, 9.5e-6] {
                for along in [along, -along] {
                    for (wide, said) in [(9e-6, Feet::One), (1.9e-5, Feet::RingBetween)] {
                        let at =
                            [[11.0, 0.0], [11.0 + wide, along]].map(|[x, y]| Point3::new(x, y, up));
                        let got = one_foot(at, ways, 2e-5, res.zone().mm(), res);
                        assert_eq!(got, said, "{up} {along:e} {wide:e}");
                    }
                }
            }
        }
    }

    /// Two edges that run on through a vertex, whichever way each is stored, give the rim its way
    /// there; two that turn give none.
    #[test]
    fn a_rim_has_no_way_at_a_corner() {
        let mut draft = Draft::new();
        let mut vertex = |x: f64, y: f64| {
            let p = Point3::new(x, y, 0.0);
            draft.add_vertex(VertexRecord::new(p)).unwrap()
        };
        let [a, b, c, d] = [
            vertex(0.0, 0.0),
            vertex(1.0, 0.0),
            vertex(2.0, 0.0),
            vertex(2.0, 1.0),
        ];
        let line = |from: [f64; 2], way: [f64; 2]| {
            let at = Point3::new(from[0], from[1], 0.0);
            Curve::Line(Line::new(at, Vec3::new(way[0], way[1], 0.0)).unwrap())
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let curves = [
            line([0.0, 0.0], [1.0, 0.0]),
            line([2.0, 0.0], [-1.0, 0.0]),
            line([2.0, 0.0], [0.0, 1.0]),
        ];
        let side = [
            (&curves[0], over, [a, b]),
            (&curves[1], over, [c, b]),
            (&curves[2], over, [c, d]),
        ];
        let ways = ways_of(&side);
        assert!(ways[&b].is_some_and(|w| w.dir.x.abs() == 1.0));
        assert_eq!(ways[&c], None);
    }
}
