// Written for solidcorex. Apache-2.0.
//! Where a support's seam that ends on a blended chain leaves the strip the blend takes (row
//! `PF7074`). The seam's foot is a vertex of the chain where two links run on smoothly
//! ([`JoinKind::Plain`]), so it lies inside the removed strip. The strip's border on the
//! support is the chain's rails, and the seam may leave it across any of them: a rail of its
//! own two links, or one further along (a sphere's seam meeting the junction loop of a box
//! just short of the box's rounded upright edge leaves across that corner's rail).
//!
//! Every rail of the chain on the seam's face is read, on the one reading of a seam
//! ([`scx_brep::seam::SeamPiece::meets`]), before anything is written. The seam is not moved: its one
//! transversal crossing from the strip into the kept face is where it ends from then on.
//!
//! It ends at a rail's own end only where that end stands on the seam, within the zone of it, and
//! the rail between the crossing and the end is proved to stay so. A crossing farther from an
//! end than that is a vertex of its own, however short the edge between them. A touch of what is
//! kept of the seam refuses by name.
//!
//! **A seam in pieces** ([`Insert::last_exit`], #2623). A wall pulled up by a part joined onto it has
//! the seams of both, one over the other, and between them what is left of the old rim: one run with a
//! step in it. A blend larger than the pull leaves the wall below the step, across the old wall's seam.
//! Where the border passes over such a run several times or runs along a piece of it, the seam is kept
//! from its far end to the first passage met from there, as [`super::seam_foot`] keeps one; the rest
//! goes. A closed edge has its seam at its own vertex, and its rail is cut there by
//! [`Insert::crossings`], which looks at the seam's first piece alone: past that piece it is read here.
//!
//! **Which reading.** A seam in pieces is kept from its far end only where that reading shows the far
//! end to lie outside the strip (the last passage goes out of it); every other seam is read whole from
//! its foot ([`Insert::seam_exit`]), and is refused unless that decides every passage and touch on it.
//!
//! A seam may come back into the strip, where its other end is in it too (row `PF12387`: a pin on
//! a ring where the ring's two seams cross, whose foot both seams end on at both ends). It ends
//! where it first leaves, and its other end is read from there; what the strip still crosses of it
//! after that is cut once the blend is in ([`scx_brep::seam::cut_across_holes`]).
//!
//! A seam that does not leave the strip at all ends at a vertex in it where the face's other seams
//! go on (the point where a ring's two seams cross, beside the foot and inside the strip). It goes
//! as a whole ([`Insert::drop_inside`]), and the other seams, which run into the strip there, are
//! cut across it by the same cut, before the body is finished.
//!
//! So does one that runs from the edge to a pole of its surface inside the strip (row `PF12538`: a
//! bore through a ball beside its pole), with the pole and its line. The seam's other piece, from the
//! far side of the edge, is read like any other and is then the face's one seam ([`super::pole_passed`]).

use super::clear::pay;
use super::seam_foot::FootCut;
use super::{
    CornerKind, EdgeId, FaceId, FaceRail, Insert, InsertError, JoinKind, Point3, VertexId, ring,
    spend,
};
use crate::geom::BlendFace;
use core::cell::OnceCell;
use core::cmp::Ordering;
use scx_brep::record::LoopRecord;
use scx_brep::seam::{
    Bound, Contacts, Found, Met, OnWall, SeamEdge, Stand, Turn, Unread, seam_edges_paid,
};
use scx_brep::{Draft, EdgeShape};
use scx_curve::{Curve, enclosure_units};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_surface::{Aim, GapError, Short, curve_curve_gap};
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

/// The most pairs of pieces one search for the places where two curves come near each other looks at
/// ([`Curve::proved_places`]).
const PAIRS: u64 = 2048;

/// The most stored spans of two curves together that such a search is asked for. It makes the hulls of
/// both whole before it first looks whether to stop, and for a pair those of what it halves: so it is
/// kept from curves where that alone takes long.
const SPANS: u64 = 256;

/// The seams read so far, and the draft's edges by the vertices they end at.
#[derive(Debug, Default)]
struct SeamsOf {
    /// Each face's seam pieces by their edges, read the first time one of its seams is asked for;
    /// `None` for a face whose seams are not read.
    faces: BTreeMap<FaceId, Option<BTreeMap<EdgeId, SeamEdge>>>,
    /// Read the first time a seam is followed.
    stars: Option<Stars>,
    /// What the links of the last chain asked for take.
    chain: Option<(usize, Links)>,
}

impl SeamsOf {
    /// The seam pieces of `face`.
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`] and [`InsertError::Stopped`]: each step is paid for
    /// before it is done ([`seam_edges_paid`]).
    fn on(
        &mut self,
        face: FaceId,
        of: &Insert<'_>,
        budget: &mut Budget,
    ) -> Result<Option<&BTreeMap<EdgeId, SeamEdge>>, InsertError> {
        let slot = match self.faces.entry(face) {
            Entry::Occupied(read) => return Ok(read.into_mut().as_ref()),
            Entry::Vacant(slot) => slot,
        };
        let zone = of.body.resolution().zone().mm();
        let read = seam_edges_paid(of.draft, face, zone, &mut |n| pay(budget, of.stop, n))?.ok();
        let by_edge = |all: Vec<SeamEdge>| all.into_iter().map(|s| (s.edge, s)).collect();
        Ok(slot.insert(read.map(by_edge)).as_ref())
    }

    /// The edges at each vertex of the draft, which does not change while the exits are read.
    fn stars(&mut self, of: &Insert<'_>, budget: &mut Budget) -> Result<&Stars, InsertError> {
        if self.stars.is_none() {
            self.stars = Some(Stars::read(of.draft, budget, of.stop)?);
        }
        Ok(self.stars.get_or_insert_default())
    }

    /// What `got`, the links of `chain`, take.
    fn links(
        &mut self,
        (chain, got): (usize, &[BlendFace]),
        of: &Insert<'_>,
        budget: &mut Budget,
    ) -> Result<&Links, InsertError> {
        if self.chain.as_ref().is_none_or(|c| c.0 != chain) {
            self.chain = Some((chain, of.links_of(got, budget)?));
        }
        Ok(&self.chain.get_or_insert_default().1)
    }
}

/// The edges of a draft by the vertices they end at. A draft keeps no such table: asked for one
/// vertex's edges, it looks through all of them.
#[derive(Debug, Default)]
struct Stars(Vec<(VertexId, EdgeId)>);

impl Stars {
    /// A unit for each place of the edge table, a deleted edge's too, and the stop asked at each.
    fn read(draft: &Draft, budget: &mut Budget, stop: &Stop) -> Result<Self, InsertError> {
        let mut all = Vec::new();
        for slot in (0_u32..).take(draft.edge_slots()) {
            ring::pay(1, budget, stop)?;
            let id = EdgeId::from_raw(slot);
            if let Some([a, b]) = draft.edge(id).map(scx_brep::Edge::ends) {
                all.push((a, id));
                if a != b {
                    all.push((b, id));
                }
            }
        }
        all.sort_unstable();
        Ok(Self(all))
    }

    /// The edges that end at `v`, each once.
    fn at(&self, v: VertexId) -> impl Iterator<Item = EdgeId> + '_ {
        let from = self.0.partition_point(|x| x.0 < v);
        let on = self.0.iter().skip(from).take_while(move |x| x.0 == v);
        on.map(|x| x.1)
    }
}

/// What a chain's links take.
#[derive(Debug, Default)]
struct Links {
    /// Their edges.
    own: BTreeSet<EdgeId>,
    /// Whether every end of theirs is a plain join: the strip runs on all round.
    joined: bool,
}

/// Where a seam's foot lies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Foot {
    /// In the strip: it is on the blended chain.
    Taken,
    /// In the strip or outside it: it is on an edge the strip crosses.
    Either,
}

/// Where on a rail a seam leaves the strip.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum At {
    /// Inside its run, at this parameter: the rail is cut there.
    Inside(f64),
    /// At its start (0) or end (1), whose vertex the seam takes.
    End(usize),
}

/// A seam's one exit from the strip of its chain.
#[derive(Debug, Clone)]
pub(super) struct SeamExit {
    /// The seam's edge at the chain, and the chain's vertex it ends at.
    pub(super) foot: (EdgeId, VertexId),
    /// The rail it leaves across: its chain, face and side.
    pub(super) rail: [usize; 3],
    pub(super) at: At,
    /// The piece of the seam that leaves (`foot`'s own unless the seam is split inside the
    /// strip), and that piece's vertex on the strip's side.
    pub(super) leaves: (EdgeId, VertexId),
    /// The pieces wholly inside the strip, each with its far vertex: they go.
    pub(super) gone: Vec<(EdgeId, VertexId)>,
    /// What it owes where a rail read to find it was not decided by proof ([`owes`]).
    pub(super) owed: Option<Owed>,
}

/// What [`Insert::seam_exits`] read before anything is written.
#[derive(Debug, Default)]
pub(super) struct SeamExits {
    /// Each seam read, by its edge and vertex on the chain: no other search looks for it.
    read: Vec<(EdgeId, VertexId)>,
    exits: Vec<SeamExit>,
    /// Those of the seams that end on an edge the strip crosses, at a vertex it takes
    /// ([`Insert::crossed_exits`]): written with that edge.
    crossed: Vec<SeamExit>,
    /// What the readings owe that a closed rim's seams leave the strip in no piece but their first,
    /// by the rim's vertex, one reason for each seam that owes one ([`owes`]): the crossings the
    /// rail's own reading finds at that vertex rest on them.
    past: BTreeMap<VertexId, BTreeSet<Owed>>,
    /// The seams that do not leave the strip.
    inside: Vec<Inside>,
    /// Their pieces, each with its face.
    dropped: BTreeMap<EdgeId, FaceId>,
    /// Those that lie in the strip whole, up to the vertex of a closed edge the round rolls over and
    /// back ([`Insert::back_on`]): each one's pieces, from the chain's vertex on, with their far
    /// vertices.
    over: Vec<Vec<(EdgeId, VertexId)>>,
    /// The pieces of [`Self::over`].
    gone: BTreeSet<EdgeId>,
}

/// A seam wholly in the strip, from its foot to a vertex other seams of the face go on from.
#[derive(Debug, Clone)]
struct Inside {
    face: FaceId,
    /// Its pieces.
    pieces: Vec<EdgeId>,
    /// The vertices between them, and the pole it ends at.
    between: Vec<VertexId>,
    /// The lines of that pole.
    lines: Vec<EdgeId>,
}

/// What a seam that starts in the strip does.
enum Way {
    /// It leaves the strip here.
    Out(SeamExit),
    /// It stays in it up to a vertex of the chain's or of other seams.
    Stays(Inside),
    /// It stays in it up to the vertex of a closed edge the round rolls over, which goes with it: its
    /// pieces, with their far vertices.
    Over(Vec<(EdgeId, VertexId)>),
}

impl SeamExits {
    /// The face the seam piece `x` goes from as a whole ([`Insert::drop_inside`]); `None` for any
    /// other.
    pub(super) fn inside_on(&self, x: EdgeId) -> Option<FaceId> {
        self.dropped.get(&x).copied()
    }

    /// The faces a seam went from as a whole, each once.
    pub(super) fn faces_inside(&self) -> Vec<FaceId> {
        let on: BTreeSet<FaceId> = self.dropped.values().copied().collect();
        on.into_iter().collect()
    }

    /// Notes the `way` of the seam from edge `x` at its vertex `v`.
    fn take(&mut self, at: (EdgeId, VertexId), way: Way) {
        self.read.push(at);
        match way {
            Way::Out(exit) => self.exits.push(exit),
            // one whose both ends are feet in the strip is read from each, and is the same pieces
            Way::Stays(i) if self.inside_on(at.0).is_none() => {
                self.dropped.extend(i.pieces.iter().map(|&x| (x, i.face)));
                self.inside.push(i);
            }
            Way::Stays(_) => {}
            Way::Over(run) => {
                self.gone.extend(run.iter().map(|p| p.0));
                self.over.push(run);
            }
        }
    }

    /// What a cut the rail's own reading finds at a closed rim's vertex `v`, or the rail's end where
    /// it finds none, owes: its own gap unless it is `proved`, and what is owed for the seams there
    /// not to be crossed past their first piece. That reading does not say which seam it cut, so where
    /// two seams end at `v` the one's debt is on the other's cut too: more is owed than need be, never
    /// less, and no cut moves by it. A seam with an exit of its own is not among them: its debt is its
    /// exit's.
    pub(super) fn owed_on(&self, v: VertexId, proved: bool) -> Vec<Owed> {
        let mut all = Vec::new();
        all.extend((!proved).then_some(Owed::RailEnd));
        all.extend(self.past.get(&v).into_iter().flatten());
        all
    }

    /// Whether the seam `x` ending at `v` was read here.
    pub(super) fn holds(&self, x: EdgeId, v: VertexId) -> bool {
        self.read.contains(&(x, v))
    }

    /// The seams that go with the vertex of an edge the round rolls over.
    pub(super) fn over(&self) -> &[Vec<(EdgeId, VertexId)>] {
        &self.over
    }

    /// Whether the seam piece `x` is one of [`Self::over`]'s.
    pub(super) fn goes_over(&self, x: EdgeId) -> bool {
        self.gone.contains(&x)
    }

    /// The exits across one rail.
    pub(super) fn across(&self, rail: [usize; 3]) -> impl Iterator<Item = &SeamExit> {
        self.exits.iter().filter(move |e| e.rail == rail)
    }

    /// The exits of the seams that end on an edge the strip crosses, over every rail.
    pub(super) fn crossed(&self) -> &[SeamExit] {
        &self.crossed
    }

    /// The exit of a seam ending at `v` that `on` holds of.
    pub(super) fn at(&self, v: Option<VertexId>, on: impl Fn(EdgeId) -> bool) -> Option<&SeamExit> {
        self.exits
            .iter()
            .find(|e| Some(e.foot.1) == v && on(e.foot.0))
    }

    /// The exit of seam `x` ending at `v`.
    pub(super) fn of(&self, x: EdgeId, v: VertexId) -> Option<&SeamExit> {
        self.exits.iter().find(|e| e.foot == (x, v))
    }
}

/// What two readings of one seam owe together, one reason for both: the first's, unless only the second
/// owes, or the first owes no more than a rail's own gap ([`Owed::RailEnd`]) and the second something else.
fn owes(a: Option<Owed>, b: Option<Owed>) -> Option<Owed> {
    match (a, b) {
        (None | Some(Owed::RailEnd), Some(b)) => Some(b),
        (a, _) => a,
    }
}

/// What a reading gives and what it owes: `None` proved, else taken in either mode, and owed, as no
/// proof stands beside it yet. `None` where it gives nothing.
fn told(met: Met) -> Option<(Found, Option<Owed>)> {
    Some(match met {
        Met::Miss => (Found::Miss, None),
        Met::Contacts(c) => (Found::Contacts(c), None),
        Met::Undecided(u) => {
            let u = u.unproved?;
            (u.found, Some(u.owed.unwrap_or(Owed::RailEnd)))
        }
    })
}

/// One rail read against one piece of a seam: what it owes, `None` where it is proved.
struct Reading {
    owed: Option<Owed>,
}

/// A place on the seam, going from its foot: the piece of its run, and how far along that piece in
/// its parameter. The vertex two pieces share is the later one's start.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
struct Along(usize, f64);

/// A place on the seam, and the vertex between two of its pieces where it is that.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Place {
    along: Along,
    joint: Option<VertexId>,
}

/// One end of a rail that stands on the seam.
#[derive(Debug, Clone, Copy)]
struct Standing {
    point: Point3,
    place: Place,
    rail: [usize; 3],
    end: usize,
    /// The chain's vertex the end is made at: the next rail's end there has the same.
    key: VertexId,
    /// Whether the face's loop arrives at the seam by this end, or leaves it.
    arrives: bool,
    /// The side the rail runs on beside the end: positive where the kept face lies ahead.
    side: f64,
}

/// One passage of the strip's border over the seam.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Passage {
    point: Point3,
    place: Place,
    rail: [usize; 3],
    at: At,
    /// The chain's vertex of the rail's end it is at, where it is at one.
    key: Option<VertexId>,
    /// From the strip into the kept face, going along the seam from its foot.
    out: bool,
}

/// One place where the strip's border comes to the seam and goes back to the side it came from.
#[derive(Debug, Clone, Copy)]
struct Touched {
    point: Point3,
    along: Along,
    /// The chain's vertex, where two rails' ends make it.
    key: Option<VertexId>,
}

/// Where the strip's border leaves what was read of a seam for the last time ([`Border::last_exit`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Last {
    /// Here, out of the strip.
    Out(Passage),
    /// It does not come to what was read at all.
    Elsewhere,
    /// The seam comes back into the strip, or the border comes to it again beside that passage or past it.
    Undecided,
}

/// Where a seam in pieces leaves its strip ([`Insert::last_exit`]).
#[derive(Debug)]
enum Left {
    /// Here.
    At(SeamExit),
    /// In none of the pieces read, and what that owes.
    Nowhere(Option<Owed>),
    /// No rail of the strip lies on its face: the seam is not this reading's.
    OffFace,
    /// Its far end is not shown to lie outside the strip: from there it is not this reading's. With
    /// the edge that leaves it so.
    Untold(EdgeId),
}

/// What the rails of a strip do with one seam.
#[derive(Debug, Default)]
struct Border {
    standing: Vec<Standing>,
    passed: Vec<Passage>,
    touched: Vec<Touched>,
}

impl Border {
    /// How many ends, passages and touches it has.
    const fn len(&self) -> [usize; 3] {
        [self.standing.len(), self.passed.len(), self.touched.len()]
    }

    /// Only the first so many of each.
    fn keep(&mut self, [standing, passed, touched]: [usize; 3]) {
        self.standing.truncate(standing);
        self.passed.truncate(passed);
        self.touched.truncate(touched);
    }

    /// The first passage out of the strip, points within `reach` being one. `None` where there is
    /// none, or the passages after it do not go in and out by turns, each farther than `reach` from
    /// the next, or the border touches what is kept of the seam, a point neither would have a
    /// vertex at. (What it touches inside the strip goes.) And whether the seam comes back after it.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's: a unit for each passage, and for each touch one for each place it
    /// is measured against.
    fn first_exit(
        &self,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Passage, bool)>, InsertError> {
        ring::pay(self.passed.len(), budget, stop)?;
        let along = |p: &Passage| p.place.along;
        let mut sorted: Vec<&Passage> = self.passed.iter().collect();
        sorted.sort_by(|a, b| along(a).partial_cmp(&along(b)).unwrap_or(Ordering::Equal));
        let mut places: Vec<&Passage> = Vec::with_capacity(sorted.len());
        for p in sorted {
            // one passage read on both pieces at the vertex they share, which is one place along the
            // seam: the two stand side by side in the order
            let same = |q: &Passage| {
                q.place.joint.is_some()
                    && q.place.joint == p.place.joint
                    && (q.rail, q.key, q.out) == (p.rail, p.key, p.out)
                    && q.point.distance(p.point) <= reach
            };
            match places.last() {
                Some(q) if same(q) => {}
                Some(q) if !(along(q) < along(p)) || q.point.distance(p.point) <= reach => {
                    return Ok(None);
                }
                _ => places.push(p),
            }
        }
        // out first, and in and out by turns
        if (places.iter().zip([true, false].into_iter().cycle())).any(|(p, out)| p.out != out) {
            return Ok(None);
        }
        let keys: BTreeSet<VertexId> = places.iter().filter_map(|p| p.key).collect();
        for t in &self.touched {
            // perf: each touch against each place, paid for before
            ring::pay(places.len(), budget, stop)?;
            // kept past an odd number of passages: out of the strip and not back in it
            let kept = places.partition_point(|p| t.along >= along(p)) % 2 == 1;
            let own = t.key.is_some_and(|k| keys.contains(&k));
            let beside = |p: &&Passage| {
                !(t.key.is_some() && t.key == p.key) && t.point.distance(p.point) <= reach
            };
            if (kept && !own) || places.iter().any(beside) {
                return Ok(None);
            }
        }
        Ok(places.first().map(|&p| (*p, places.len() > 1)))
    }

    /// Whether the border is proved to neither pass over the seam nor touch it: from its foot in the
    /// strip the seam stays there, and may go. `owed` is what the border's reading owes: what no proof
    /// says takes no seam away.
    fn stays_clear(&self, owed: Option<Owed>) -> bool {
        owed.is_none() && self.passed.is_empty() && self.touched.is_empty()
    }

    /// The passage farthest from the foot, where it goes out of the strip and the border does not come to
    /// the seam again within `reach` of it or past it. The rails' ends are told before
    /// ([`Self::at_ends`]).
    fn last_exit(&self, reach: f64) -> Last {
        let along = |p: &&Passage| p.place.along;
        let last = (self.passed.iter())
            .max_by(|a, b| along(a).partial_cmp(&along(b)).unwrap_or(Ordering::Equal));
        let Some(&last) = last else {
            return if self.touched.is_empty() {
                Last::Elsewhere
            } else {
                Last::Undecided
            };
        };
        let near = |p: Point3| p.distance(last.point) <= reach;
        let again = (self.passed.iter()).filter(|p| near(p.point)).count() > 1
            || (self.touched.iter()).any(|t| {
                !(t.key.is_some() && t.key == last.key)
                    && (t.along >= last.place.along || near(t.point))
            });
        if last.out && !again {
            Last::Out(last)
        } else {
            Last::Undecided
        }
    }

    /// Whether the seam's foot is outside the strip: the border's first passage over the seam goes
    /// into the strip, or there is none. `None` where a touch lies nearer the foot, or beside that
    /// first passage another that goes the other way: the two are not told apart.
    fn starts_outside(&self) -> Option<bool> {
        let along = |p: &&Passage| p.place.along;
        let first = self
            .passed
            .iter()
            .min_by(|a, b| along(a).partial_cmp(&along(b)).unwrap_or(Ordering::Equal));
        let Some(first) = first else {
            return self.touched.is_empty().then_some(true);
        };
        let nearer = self.touched.iter().any(|t| t.along <= first.place.along);
        let both =
            (self.passed.iter()).any(|p| p.place.along == first.place.along && p.out != first.out);
        (!nearer && !both).then_some(!first.out)
    }

    /// The two rails' ends at one vertex of the chain are one place: a passage where the border
    /// changes sides there, else a touch, which is no exit. `None` where that is not decided:
    /// one of the two is off the seam, they stand apart or on two pieces, or one runs along it.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's: a unit for each end that stands on the seam.
    fn at_ends(
        &mut self,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<()>, InsertError> {
        ring::pay(self.standing.len(), budget, stop)?;
        Ok(self.join_ends(reach))
    }

    /// [`Self::at_ends`], paid for.
    fn join_ends(&mut self, reach: f64) -> Option<()> {
        let standing = core::mem::take(&mut self.standing);
        let mut ends: BTreeMap<([usize; 3], usize), Standing> = BTreeMap::new();
        for s in standing {
            match ends.entry((s.rail, s.end)) {
                Entry::Vacant(e) => {
                    e.insert(s);
                }
                // read on both pieces at the vertex they share, the side the same
                Entry::Occupied(e)
                    if e.get().place.joint.is_some()
                        && e.get().place.joint == s.place.joint
                        && (e.get().side > 0.0, e.get().side < 0.0)
                            == (s.side > 0.0, s.side < 0.0) => {}
                Entry::Occupied(_) => return None,
            }
        }
        let mut at: BTreeMap<VertexId, Vec<Standing>> = BTreeMap::new();
        for s in ends.into_values() {
            at.entry(s.key).or_default().push(s);
        }
        for here in at.into_values() {
            let (a, b) = match here.as_slice() {
                [a, b] | [b, a] if a.arrives && !b.arrives => (*a, *b),
                _ => return None,
            };
            if a.side == 0.0
                || b.side == 0.0
                || a.place.along.0 != b.place.along.0
                || a.point.distance(b.point) > reach
            {
                return None;
            }
            if (a.side > 0.0) == (b.side > 0.0) {
                self.touched.extend([a, b].map(|s| Touched {
                    point: s.point,
                    along: s.place.along,
                    key: Some(s.key),
                }));
            } else {
                self.passed.push(Passage {
                    point: a.point,
                    place: a.place,
                    rail: a.rail,
                    at: At::End(a.end),
                    key: Some(a.key),
                    out: b.side > 0.0,
                });
            }
        }
        Some(())
    }
}

/// The pieces of a seam from its foot, each with the vertex it starts from.
struct Run<'a>(&'a [SeamEdge], Vec<VertexId>);

impl<'a> Run<'a> {
    /// `pieces`, the first of them from its end at `foot`.
    fn new(pieces: &'a [SeamEdge], foot: VertexId) -> Self {
        let mut from = Vec::with_capacity(pieces.len());
        let mut at = foot;
        for s in pieces {
            from.push(at);
            at = if s.ends[0] == at {
                s.ends[1]
            } else {
                s.ends[0]
            };
        }
        Self(pieces, from)
    }

    /// The pieces, each with its far vertex.
    fn ends(&self) -> Vec<(EdgeId, VertexId)> {
        let far = self.1.iter().skip(1).copied().chain(self.far());
        self.0.iter().map(|s| s.edge).zip(far).collect()
    }

    /// The vertex the last piece runs to.
    fn far(&self) -> Option<VertexId> {
        let (s, &from) = self.0.last().zip(self.1.last())?;
        Some(if s.ends[0] == from {
            s.ends[1]
        } else {
            s.ends[0]
        })
    }

    /// The exit at `p` of the seam that ends at `foot`: the pieces before `p`'s go. `None` where the
    /// run has no such piece.
    fn exit(&self, foot: (EdgeId, VertexId), p: &Passage, owed: Option<Owed>) -> Option<SeamExit> {
        let piece = p.place.along.0;
        let (last, &start) = (self.0.get(piece)?, self.1.get(piece)?);
        let gone = (self.0.iter())
            .zip(self.1.iter().skip(1))
            .take(piece)
            .map(|(s, &far)| (s.edge, far))
            .collect();
        Some(SeamExit {
            foot,
            rail: p.rail,
            at: p.at,
            leaves: (last.edge, start),
            gone,
            owed,
        })
    }

    /// Where `stand` on piece `i` is, going from the foot. `None` where the run has no such piece.
    fn place(&self, i: usize, stand: Stand) -> Option<Place> {
        let (s, &start) = (self.0.get(i)?, self.1.get(i)?);
        let its = s.piece.interval();
        let turned = s.ends[0] != start;
        let along = |t: f64| Along(i, if turned { its.max() - t } else { t - its.min() });
        Some(match stand {
            Stand::Inside(t) => Place {
                along: along(t),
                joint: None,
            },
            Stand::End(k) if (k == 1) == turned => Place {
                along: Along(i, 0.0),
                joint: (i > 0).then_some(start),
            },
            // its far end: the next piece's start, where there is one
            Stand::End(_) => match self.1.get(i + 1) {
                Some(&next) => Place {
                    along: Along(i + 1, 0.0),
                    joint: Some(next),
                },
                None => Place {
                    along: Along(i, its.length()),
                    joint: None,
                },
            },
        })
    }
}

/// The spans a reading of all of `curve` passes: a spline's knots, the quarters of a turn, else one.
fn spans(curve: &Curve) -> u64 {
    match curve {
        Curve::Nurbs(n) => n.knots().len() as u64,
        Curve::Circle(_) | Curve::Ellipse(_) => 5,
        _ => 1,
    }
}

/// Whether two curves over their ranges are proved to stay more than `reach` apart. Not where they have
/// more than [`SPANS`] spans together: they are not looked at then.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`]: paid for before, each pair of pieces the
/// search may look at as a reading of all spans of both.
fn stand_apart(
    (a, on_a): (&Curve, Extent1d),
    (b, on_b): (&Curve, Extent1d),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    spend(budget, stop)?;
    if spans(a) + spans(b) > SPANS {
        return Ok(false);
    }
    let one = spans(a) * enclosure_units(a) + spans(b) * enclosure_units(b);
    pay(budget, stop, PAIRS * one)?;
    let places = a.proved_places(on_a, b, on_b, reach, stop)?;
    Ok(places.is_some_and(|p| p.is_empty()))
}

/// The loops `all` of a face without its seam `x`: the uses between the seam's two are a loop each, or the two loops
/// it stood in are one from the seam's one side to the other. `None` where it has not two uses.
fn without_seam(all: &mut Vec<LoopRecord>, x: EdgeId) -> Option<()> {
    let mut at = (all.iter().enumerate())
        .flat_map(|(i, l)| l.uses.iter().enumerate().map(move |(k, u)| (i, k, u.edge)))
        .filter(|&(.., e)| e == x);
    let (Some((i, a, _)), Some((j, b, _)), None) = (at.next(), at.next(), at.next()) else {
        return None;
    };
    // the uses after the first round to it again
    let mut round = core::mem::take(&mut all.get_mut(i)?.uses);
    round.rotate_left(a);
    round.remove(0);
    if i == j {
        let mut on = round.split_off(b - a - 1);
        on.remove(0);
        if round.is_empty() {
            // nothing between the two on this side: one loop still, in its place (a face's first is
            // its outer one)
            round = on;
        } else {
            all.push(LoopRecord::new(on));
        }
    } else {
        let mut on = core::mem::take(&mut all.get_mut(j)?.uses);
        on.rotate_left(b);
        on.remove(0);
        round.append(&mut on);
    }
    all.get_mut(i)?.uses = round;
    all.retain(|l| !l.uses.is_empty());
    Some(())
}

impl Insert<'_> {
    /// Each seam's exit from its chain's strip, over every chain of `all`.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] where a rail's crossings with a seam are not decided, the
    /// seam neither leaves the strip nor goes with it whole, or the kept seam touches the strip's
    /// border.
    pub(super) fn seam_exits(
        &self,
        all: &[Vec<BlendFace>],
        budget: &mut Budget,
    ) -> Result<SeamExits, InsertError> {
        let mut out = SeamExits::default();
        let mut seams = SeamsOf::default();
        // perf: both are made for the first seam that asks, and most blends have none
        let turns = OnceCell::new();
        for (chain, got) in all.iter().enumerate() {
            let strip = OnceCell::new();
            let mut joins: Vec<VertexId> = Vec::new();
            let mut closed = Vec::new();
            for f in got {
                let Some(ends) = self.old_ends(f) else {
                    continue;
                };
                if ends[0] == ends[1] {
                    closed.push(ends[0]);
                }
                joins.extend(self.all_ends(f));
            }
            joins.sort_unstable();
            joins.dedup();
            // a closed edge's rail is split at its own vertex (row BL33); a seam there is read
            // here only where it leaves the strip past its first piece
            closed.sort_unstable();
            closed.dedup();
            joins.retain(|v| !closed.contains(v));
            for v in joins {
                let join =
                    (self.plan.corner(v)).filter(|c| c.kind() == CornerKind::Join(JoinKind::Plain));
                let others = match join {
                    Some(corner) => corner.others().to_vec(),
                    // no corner of the plan, but the vertex a seam parts a pair at (row PF7118)
                    None => self.beside_pair(got, v),
                };
                for x in others {
                    if self.ended_apart(x, v) {
                        continue;
                    }
                    let Some((face, run)) = self.seam_run(x, v, &mut seams, budget)? else {
                        continue;
                    };
                    let strip = strip.get_or_init(|| {
                        self.strip(all, chain, turns.get_or_init(|| self.turns(all)))
                    });
                    if let Some(way) =
                        self.way_of(strip, (x, v), face, (&run, &mut seams), budget)?
                    {
                        out.take((x, v), way);
                    }
                }
            }
            for v in closed {
                for x in self.split_seams(v, budget)? {
                    if out.holds(x, v) || self.ended_apart(x, v) {
                        continue;
                    }
                    let Some((face, run)) = self.seam_run(x, v, &mut seams, budget)? else {
                        continue;
                    };
                    let strip = strip.get_or_init(|| {
                        self.strip(all, chain, turns.get_or_init(|| self.turns(all)))
                    });
                    // in the piece that ends on the rim the rail's own reading finds it
                    // ([`Insert::crossings`]), and says so where nothing is found. That reading sees
                    // no other piece, so it is asked only where none of them is crossed
                    match self.last_exit(strip, (x, v), face, (&run, 1), budget)? {
                        Left::At(exit) => {
                            out.read.push((x, v));
                            out.exits.push(exit);
                        }
                        Left::Nowhere(Some(owed)) => {
                            out.past.entry(v).or_default().insert(owed);
                        }
                        Left::Nowhere(None) | Left::OffFace => {}
                        Left::Untold(edge) => {
                            // it comes back: read whole, and left to the rail's own reading, which
                            // sees no other piece, only where it first leaves in its first
                            let at = (x, v);
                            let way =
                                self.seam_exit(strip, at, face, (&run, &mut seams), budget)?;
                            match way {
                                Some(Way::Out(e)) if e.leaves.0 == x => {
                                    out.past.entry(v).or_default().extend(e.owed);
                                }
                                _ => {
                                    return Err(InsertError::SeamUndecided {
                                        face,
                                        seam: x,
                                        edge,
                                    });
                                }
                            }
                        }
                    }
                }
            }
            for (x, w) in self.passed_seams(got, budget)? {
                if out.holds(x, w) || self.ended_apart(x, w) {
                    continue;
                }
                let Some((face, run)) = self.seam_run(x, w, &mut seams, budget)? else {
                    continue;
                };
                spend(budget, self.stop)?;
                let strip = strip
                    .get_or_init(|| self.strip(all, chain, turns.get_or_init(|| self.turns(all))));
                if let Some(way) =
                    self.seam_exit(strip, (x, w), face, (&run, &mut seams), budget)?
                {
                    out.take((x, w), way);
                }
            }
            self.crossed_exits((chain, got), &mut out, &mut seams, budget)?;
        }
        Ok(out)
    }

    /// The seams at a closed edge's vertex `v` that go on past their other end in another piece of
    /// one face: two walls joined end to end keep each its own seam, and what is left of the edge
    /// between them runs from the one to the other.
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`] and [`InsertError::Stopped`]: each edge at `v` takes a unit.
    // perf: topology alone, so a rim whose seam is one piece reads no face. The body has each
    // vertex's edges at hand; what the draft made of them since is [`Self::seam_run`]'s to say
    fn split_seams(&self, v: VertexId, budget: &mut Budget) -> Result<Vec<EdgeId>, InsertError> {
        let face_of = |x: EdgeId| {
            let e = self.body.edge(x)?;
            let mut fins = e.fins().map(|f| f.face);
            match (fins.next(), fins.next(), fins.next()) {
                (Some(a), Some(b), None) if a == b && e.ends()[0] != e.ends()[1] => Some(a),
                _ => None,
            }
        };
        let goes_on = |x: EdgeId| {
            let face = face_of(x)?;
            let far = self.body.edge(x)?.ends().into_iter().find(|&w| w != v)?;
            let mut on = self.body.vertex(far)?.edges().map(scx_brep::Edge::id);
            let two = (on.next()?, on.next()?, on.next());
            let (a, b, None) = two else { return None };
            let next = if a == x { b } else { a };
            (face_of(next)? == face).then_some(x)
        };
        let mut out = Vec::new();
        for &x in self.plan.corner(v).map_or(&[][..], |c| c.others()) {
            spend(budget, self.stop)?;
            out.extend(goes_on(x));
        }
        Ok(out)
    }

    /// Whether a roll takes the edge `x` or ends it anew at `v`: it has no exit of its own there.
    fn ended_apart(&self, x: EdgeId, v: VertexId) -> bool {
        self.rolls.removes(x)
            || self.rolls.sliver_reend(x, v).is_some()
            || self.back_over(x, v).is_some()
            || self.rolled_past(v, x).is_some()
    }

    /// The seams that end inside the strip of `got` beside a corner, not on the chain: a rail's end
    /// at the corner lies past the seam's vertex on the side edge ([`Insert::seam_steps_to`]), and
    /// the rail does not cross the seam on its way there (row `PF11507`: a post's seam under the
    /// round of a slot's upright, along it). It leaves the strip across a rail further along.
    fn passed_seams(
        &self,
        got: &[BlendFace],
        budget: &mut Budget,
    ) -> Result<Vec<(EdgeId, VertexId)>, InsertError> {
        let mut out = Vec::new();
        for f in got {
            spend(budget, self.stop)?;
            let Some(ends) = self.old_ends(f).filter(|e| e[0] != e[1]) else {
                continue;
            };
            for r in f.rails().iter().filter(|r| !r.is_pole()) {
                for v in ends {
                    for (seam, at, found) in self.steps_crossed(v, r, budget)? {
                        if found.is_none() {
                            out.push((seam, at));
                        }
                    }
                }
            }
        }
        Ok(out)
    }

    /// The exits of the seams that end at a vertex of an edge the round `got` rolls over
    /// and back ([`super::passed::Passed`]), where the strip takes that vertex: a circle has one,
    /// and it may lie anywhere on it, so on the arc the round covers too.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] as [`Self::seam_exits`] has it.
    fn crossed_exits(
        &self,
        (chain, got): (usize, &[BlendFace]),
        out: &mut SeamExits,
        seams: &mut SeamsOf,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let mut creases = self.passed.crossed_by(got);
        // of an open one gone over whole, the overflow's own plan re-ends what ends there
        let whole = self.passed.whole_by(got, budget, self.stop)?;
        creases.extend(whole.into_iter().filter(|e| self.closes(*e)));
        let mut ends: BTreeSet<VertexId> = BTreeSet::new();
        for crease in &creases {
            spend(budget, self.stop)?;
            ends.extend(self.draft.edge(*crease).iter().flat_map(|e| e.ends()));
        }
        let at = super::passed::edges_at(self.draft, Some(&ends), budget, self.stop)?;
        for crease in creases {
            let Some(ends) = self.draft.edge(crease).map(|e| BTreeSet::from(e.ends())) else {
                continue;
            };
            for v in ends {
                let others = (at.get(&v).into_iter().flatten()).filter(|x| **x != crease);
                for &x in others {
                    let Some((face, run)) = self.seam_run(x, v, seams, budget)? else {
                        continue;
                    };
                    let way = self.seam_exit_of(
                        &[(chain, got)],
                        (x, v),
                        face,
                        (&run, Foot::Either, &mut *seams),
                        budget,
                    )?;
                    if let Some(Way::Out(exit)) = way {
                        out.crossed.push(exit);
                    }
                }
            }
        }
        Ok(())
    }

    /// The cuts `feet` for seams whose feet go (row `PF7121`), without those that are the place
    /// a seam's exit was read at already: the same rail, within the zone.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] where the two readings end one seam at two places.
    pub(super) fn feet_beside_exits(
        &self,
        feet: Vec<FootCut>,
        all: &[Vec<BlendFace>],
    ) -> Result<Vec<FootCut>, InsertError> {
        let zone = self.body.resolution().zone().mm();
        let mut out = Vec::with_capacity(feet.len());
        for c in feet {
            let exit = self.exits.exits.iter().find(|e| {
                e.foot.0 == c.seam || e.leaves.0 == c.seam || e.gone.iter().any(|g| g.0 == c.seam)
            });
            let Some(e) = exit else {
                out.push(c);
                continue;
            };
            let [chain, i, j] = c.rail;
            let link = all.get(chain).and_then(|got| got.get(i));
            let same = e.rail == c.rail
                && link.and_then(|f| f.rails().get(j)).is_some_and(|r| {
                    let t = match e.at {
                        At::Inside(t) => t,
                        At::End(0) => r.over().min(),
                        At::End(_) => r.over().max(),
                    };
                    r.curve().point(t).distance(r.curve().point(c.t)) <= zone
                });
            if !same {
                let face = (self.draft.edge(c.seam)).and_then(|e| e.fins().next().map(|f| f.face));
                let (Some(face), Some(link)) = (face, link) else {
                    return Err(InsertError::Trim {
                        edge: c.seam,
                        vertex: c.foot,
                    });
                };
                return Err(InsertError::SeamUndecided {
                    face,
                    seam: c.seam,
                    edge: link.lead(),
                });
            }
        }
        Ok(out)
    }

    /// The chains whose rails border one strip with those of `chain`: itself, and each chain that
    /// goes on from one of them at a Turn, where the two rounds' rails end at one mitre. A seam
    /// whose foot is within a round of the corner leaves across the next chain's rail.
    fn strip<'b>(
        &self,
        all: &'b [Vec<BlendFace>],
        chain: usize,
        turns: &BTreeMap<VertexId, Vec<usize>>,
    ) -> Vec<(usize, &'b [BlendFace])> {
        let mut on = vec![chain];
        let mut held = BTreeSet::from([chain]);
        let mut next = 0;
        while let Some(got) = on.get(next).and_then(|&k| all.get(k)) {
            next += 1;
            for v in self.ends_of(got) {
                for &k in turns.get(&v).into_iter().flatten() {
                    if held.insert(k) {
                        on.push(k);
                    }
                }
            }
        }
        on.into_iter()
            .filter_map(|k| Some((k, all.get(k)?.as_slice())))
            .collect()
    }

    /// The edges that end at `v` beside a pair of `got`'s that a seam parts there: none where `v`
    /// is no such vertex.
    pub(super) fn beside_pair<'b>(
        &self,
        got: impl IntoIterator<Item = &'b BlendFace>,
        v: VertexId,
    ) -> Vec<EdgeId> {
        // the body's own ends: the draft's edges may be in the blend's hands by now
        let parted = got.into_iter().find(|f| {
            f.edges().single().is_none()
                && (f.edges().ends(self.body)).is_some_and(|ends| !ends.contains(&v))
                && (f.edges().iter().filter_map(|e| self.body.edge(e)))
                    .any(|e| e.ends().contains(&v))
        });
        let Some((f, at)) = parted.zip(self.body.vertex(v)) else {
            return Vec::new();
        };
        (at.edges().map(scx_brep::Edge::id))
            .filter(|&e| !f.covers(e))
            .collect()
    }

    /// The ends of a chain's edges.
    fn ends_of<'b>(&'b self, got: &'b [BlendFace]) -> impl Iterator<Item = VertexId> + 'b {
        got.iter().flat_map(move |f| self.all_ends(f))
    }

    /// The chains that end at each Turn.
    fn turns(&self, all: &[Vec<BlendFace>]) -> BTreeMap<VertexId, Vec<usize>> {
        let mut at: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for (k, got) in all.iter().enumerate() {
            for v in self.ends_of(got) {
                if (self.plan.corner(v)).is_some_and(|c| c.kind() == CornerKind::Turn) {
                    at.entry(v).or_default().push(k);
                }
            }
        }
        at
    }

    /// The seam from edge `x` at its end `v`, on into the pieces a vertex of the seam alone
    /// splits it in, and its face. `None` where `x` is no seam.
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`] and [`InsertError::Stopped`]: a face's seams are read once
    /// ([`SeamsOf`]), paid for before, and each piece passed takes a unit.
    fn seam_run(
        &self,
        x: EdgeId,
        v: VertexId,
        seams: &mut SeamsOf,
        budget: &mut Budget,
    ) -> Result<Option<(FaceId, Vec<SeamEdge>)>, InsertError> {
        spend(budget, self.stop)?;
        let Some(e) = self.draft.edge(x) else {
            return Ok(None);
        };
        let mut fins = e.fins().map(|f| f.face);
        let (Some(face), Some(twin), None) = (fins.next(), fins.next(), fins.next()) else {
            return Ok(None);
        };
        if face != twin || e.ends()[0] == e.ends()[1] {
            return Ok(None);
        }
        let mut run: Vec<SeamEdge> = Vec::new();
        let mut passed: BTreeSet<EdgeId> = BTreeSet::new();
        let (mut at, mut next) = (v, x);
        loop {
            spend(budget, self.stop)?;
            let read = seams.on(face, self, budget)?;
            let Some(s) = read.and_then(|p| p.get(&next)).filter(|s| !s.slit) else {
                return Ok(None);
            };
            let far = if s.ends[0] == at {
                s.ends[1]
            } else {
                s.ends[0]
            };
            run.push(s.clone());
            passed.insert(next);
            // on through a vertex only the seam's two pieces end at
            let on = {
                let mut star = seams.stars(self, budget)?.at(far);
                match (star.next(), star.next(), star.next()) {
                    (Some(a), Some(b), None) => Some([a, b]),
                    _ => None,
                }
            };
            let Some(pieces) = seams.on(face, self, budget)? else {
                return Ok(None);
            };
            let more =
                (on.into_iter().flatten()).find(|e| pieces.contains_key(e) && !passed.contains(e));
            let Some(more) = more else {
                return Ok(Some((face, run)));
            };
            (at, next) = (far, more);
        }
    }

    /// The way of the seam `run` of `face`, whose foot is in the `strip`: from its far end where that is
    /// shown to lie outside the strip ([`Self::last_exit`]), else from its foot ([`Self::seam_exit`]).
    ///
    /// # Errors
    ///
    /// [`Self::seam_exit`]'s.
    fn way_of(
        &self,
        strip: &[(usize, &[BlendFace])],
        at: (EdgeId, VertexId),
        face: FaceId,
        (run, seams): (&[SeamEdge], &mut SeamsOf),
        budget: &mut Budget,
    ) -> Result<Option<Way>, InsertError> {
        if run.len() > 1 {
            match self.last_exit(strip, at, face, (run, 0), budget)? {
                Left::At(exit) => return Ok(Some(Way::Out(exit))),
                Left::OffFace => return Ok(None),
                // proved piece by piece, those the reading from the foot can't tell too
                Left::Nowhere(None) => {
                    ring::pay(run.len(), budget, self.stop)?;
                    if let Some(over) = self.way_over(&Run::new(run, at.1), face, budget)? {
                        return Ok(Some(over));
                    }
                }
                Left::Nowhere(_) | Left::Untold(_) => {}
            }
        }
        self.seam_exit(strip, at, face, (run, seams), budget)
    }

    /// Where the seam `run` of `face` first leaves the `strip` of its chains, or that it stays in it.
    /// `None` where no rail of the strip lies on `face`: the seam is not this reading's.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] where that is not told: also of a seam that is found to cross
    /// nothing and may not go whole ([`Self::goes_whole`]), nor runs to an edge the round rolls over
    /// ([`Self::way_over`]).
    fn seam_exit(
        &self,
        strip: &[(usize, &[BlendFace])],
        at: (EdgeId, VertexId),
        face: FaceId,
        (run, seams): (&[SeamEdge], &mut SeamsOf),
        budget: &mut Budget,
    ) -> Result<Option<Way>, InsertError> {
        self.seam_exit_of(strip, at, face, (run, Foot::Taken, seams), budget)
    }

    /// [`Self::seam_exit`] of a seam whose foot is in the strip, or may be. `None` also where the
    /// foot is not: the strip's border does not cross the seam, or first crosses it inwards.
    fn seam_exit_of(
        &self,
        strip: &[(usize, &[BlendFace])],
        (x, v): (EdgeId, VertexId),
        face: FaceId,
        (run, foot, seams): (&[SeamEdge], Foot, &mut SeamsOf),
        budget: &mut Budget,
    ) -> Result<Option<Way>, InsertError> {
        let undecided = |edge: EdgeId| InsertError::SeamUndecided {
            face,
            seam: x,
            edge,
        };
        let run = Run::new(run, v);
        let mut border = Border::default();
        let (mut owed, mut any) = (None, false);
        let links = strip
            .iter()
            .flat_map(|&(chain, got)| got.iter().enumerate().map(move |(i, f)| (chain, i, f)));
        for (chain, i, f) in links {
            for (j, r) in f.rails().iter().enumerate() {
                if r.is_pole() || r.face() != face {
                    continue;
                }
                any = true;
                for piece in 0..run.0.len() {
                    let rail = ([chain, i, j], f, r);
                    let known = border.len();
                    let read = self.read_rail(rail, (piece, &run), &mut border, budget)?;
                    // beside a pole a place in the chart is a poor measure: a rail not told there, or
                    // told to miss unproved, may still be proved clear of the piece in space
                    let missed = border.len() == known;
                    if read
                        .as_ref()
                        .is_none_or(|read| missed && read.owed.is_some())
                        && self.clear_of(&[rail], run.0.get(piece), budget)?
                    {
                        border.keep(known);
                        continue;
                    }
                    let read = read.ok_or_else(|| undecided(f.lead()))?;
                    owed = owes(owed, read.owed);
                }
            }
        }
        if !any {
            return Ok(None);
        }
        (border.at_ends(self.reach, budget, self.stop)?).ok_or_else(|| undecided(x))?;
        if foot == Foot::Either && border.starts_outside().ok_or_else(|| undecided(x))? {
            return Ok(None);
        }
        if foot == Foot::Taken && border.stays_clear(owed) {
            if let Some(over) = self.way_over(&run, face, budget)? {
                return Ok(Some(over));
            }
            if let Some(far) = run.far()
                && let Some(lines) = self.goes_whole(strip, face, far, seams, budget)?
                && !self.closed_seam_at(v, face, seams, budget)?
            {
                let pole = (!lines.is_empty()).then_some(far);
                return Ok(Some(Way::Stays(Inside {
                    face,
                    pieces: run.0.iter().map(|s| s.edge).collect(),
                    between: run.1.iter().skip(1).copied().chain(pole).collect(),
                    lines,
                })));
            }
        }
        let (p, back) =
            (border.first_exit(self.reach, budget, self.stop)?).ok_or_else(|| undecided(x))?;
        if back && self.closed_seam_at(v, face, seams, budget)? {
            return Err(undecided(x));
        }
        let exit = run.exit((x, v), &p, owed).ok_or_else(|| undecided(x))?;
        Ok(Some(Way::Out(exit)))
    }

    /// Where the seam `run` of `face`, whose foot is in the `strip`, leaves the strip for the last
    /// time, read from its far end down to its piece `first`.
    ///
    /// Two walls joined end to end keep each its own seam, and what is left of the edge between them
    /// runs from the one to the other, along the rim: a rail may cross that step several times or run
    /// along it. What is kept, from the far end to the first passage met, lies in the kept face as a
    /// whole. What lies nearer the foot goes, in the strip or not. That holds only of a run as
    /// [`Self::seam_run`] gives it, whose far end is kept: its pieces have the one face on both sides and
    /// no other edge ends between them, so they are a cut in the face's chart, and the face keeps one from
    /// the exit on. It is no ground to take away an edge between two faces, or a seam with both its ends
    /// in the strip.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's. Where a piece before that passage is not decided, or the passage
    /// goes into the strip, the far end may be in it too: [`Left::Untold`], no refusal yet.
    // perf: from the far end, so the pieces before the exit are not read
    fn last_exit(
        &self,
        strip: &[(usize, &[BlendFace])],
        foot: (EdgeId, VertexId),
        face: FaceId,
        (run, first): (&[SeamEdge], usize),
        budget: &mut Budget,
    ) -> Result<Left, InsertError> {
        let undecided = |edge: EdgeId| InsertError::SeamUndecided {
            face,
            seam: foot.0,
            edge,
        };
        let mut rails = Vec::new();
        for &(chain, got) in strip {
            for (i, f) in got.iter().enumerate() {
                spend(budget, self.stop)?;
                let on = (f.rails().iter().enumerate())
                    .filter(|(_, r)| !r.is_pole() && r.face() == face);
                rails.extend(on.map(|(j, r)| ([chain, i, j], f, r)));
            }
        }
        if rails.is_empty() {
            return Ok(Left::OffFace);
        }
        let run = Run::new(run, foot.1);
        // the pieces past the exit are not crossed: it owes that as well
        let mut owed = None;
        for piece in (first..run.0.len()).rev() {
            let mut border = Border::default();
            let (mut owes_here, mut unread) = (None, None);
            for &rail in &rails {
                let Some(read) = self.read_rail(rail, (piece, &run), &mut border, budget)? else {
                    unread = Some(rail.1.lead());
                    break;
                };
                owes_here = owes(owes_here, read.owed);
            }
            let told =
                unread.is_none() && (border.at_ends(self.reach, budget, self.stop)?).is_some();
            let last = if told {
                border.last_exit(self.reach)
            } else {
                Last::Undecided
            };
            // a rail along the piece at the zone's very edge isn't read, but doesn't cross it either
            if last == Last::Undecided && self.clear_of(&rails, run.0.get(piece), budget)? {
                continue;
            }
            owed = owes(owed, owes_here);
            match last {
                Last::Undecided => return Ok(Left::Untold(unread.unwrap_or(foot.0))),
                Last::Elsewhere => {}
                Last::Out(p) => {
                    let exit = run.exit(foot, &p, owed);
                    return exit.map(Left::At).ok_or_else(|| undecided(foot.0));
                }
            }
        }
        Ok(Left::Nowhere(owed))
    }

    /// Whether every one of `rails` is proved to stay more than half the zone away from the piece
    /// `s` of a seam, as curves in space: none crosses it, however near the zone's edge it runs. It
    /// says nothing of the rail's images in the faces, which stand off it by what the rail owes.
    // perf: one search a rail, only where the piece's own reading is not decided
    fn clear_of(
        &self,
        rails: &[([usize; 3], &BlendFace, &FaceRail)],
        s: Option<&SeamEdge>,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        let Some(s) = s else {
            return Ok(false);
        };
        let half = 0.5 * self.body.resolution().zone().mm();
        let seam = (s.piece.curve(), s.piece.interval());
        for (_, _, r) in rails {
            if !stand_apart((r.curve(), r.over()), seam, half, budget, self.stop)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The way of the seam `run`, proved to stay in the strip, where it ends at the one vertex of a
    /// closed edge the round rolls over, off `face` and back; `None` where it does not. A unit for each
    /// such edge, and for each piece where it goes.
    fn way_over(
        &self,
        run: &Run<'_>,
        face: FaceId,
        budget: &mut Budget,
    ) -> Result<Option<Way>, InsertError> {
        let Some(far) = run.far() else {
            return Ok(None);
        };
        for boundary in self.passed.over_from(face) {
            spend(budget, self.stop)?;
            let ends = self.draft.edge(boundary).map(scx_brep::Edge::ends);
            if ends == Some([far, far]) {
                ring::pay(run.0.len(), budget, self.stop)?;
                return Ok(Some(Way::Over(run.ends())));
            }
        }
        Ok(None)
    }

    /// Whether edge `e` is closed: it has one vertex.
    pub(super) fn closes(&self, e: EdgeId) -> bool {
        self.draft
            .edge(e)
            .is_some_and(|x| x.ends()[0] == x.ends()[1])
    }

    /// Whether another seam of `face` starts and ends at `v`: a ring's, where the point its two seams
    /// cross at lies on the edge itself. Its two ends have one name here, and are not told apart.
    fn closed_seam_at(
        &self,
        v: VertexId,
        face: FaceId,
        seams: &mut SeamsOf,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        for e in seams.stars(self, budget)?.at(v) {
            spend(budget, self.stop)?;
            if self.draft.edge(e).is_some_and(|e| e.ends() == [v, v]) && self.is_seam_of(e, face) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether `face` alone uses edge `e`, on both its sides.
    fn is_seam_of(&self, e: EdgeId, face: FaceId) -> bool {
        self.draft.edge(e).is_some_and(|e| {
            let mut on = e.fins().map(|f| f.face);
            (on.next(), on.next(), on.next()) == (Some(face), Some(face), None)
        })
    }

    /// Whether `e` is the line of a pole of `face`, which no other face uses.
    fn is_line_of(
        &self,
        e: EdgeId,
        face: FaceId,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        let Some(e) = self.draft.edge(e) else {
            return Ok(false);
        };
        if !matches!(e.shape(), Some(EdgeShape::Collapsed)) {
            return Ok(false);
        }
        for (n, f) in e.fins().enumerate() {
            if n % ring::BLOCK == 0 {
                ring::pay(ring::BLOCK, budget, self.stop)?;
            }
            if f.face != face {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The edges of the links `got`, and whether their ends are all plain joins.
    fn links_of(&self, got: &[BlendFace], budget: &mut Budget) -> Result<Links, InsertError> {
        let plain = |v: VertexId| {
            (self.plan.corner(v)).is_some_and(|c| c.kind() == CornerKind::Join(JoinKind::Plain))
        };
        let (mut own, mut joined) = (BTreeSet::new(), true);
        for f in got {
            for e in f.edges().iter() {
                spend(budget, self.stop)?;
                own.insert(e);
            }
            joined &= (f.edges().ends(self.body)).is_some_and(|e| e.into_iter().all(plain));
        }
        Ok(Links { own, joined })
    }

    /// Whether a seam of `face` that starts in the `strip` and does not cross its border may go as a
    /// whole, up to the vertex `far` it runs to: the strip is one chain all round, with no end the
    /// seam could leave it by, and at `far` stand only the chain's own edges and seams of `face`; or
    /// `far` is a pole of `face`, with this seam alone and its lines, which are the answer (none
    /// anywhere else). `None` where it may not go.
    fn goes_whole(
        &self,
        strip: &[(usize, &[BlendFace])],
        face: FaceId,
        far: VertexId,
        seams: &mut SeamsOf,
        budget: &mut Budget,
    ) -> Result<Option<Vec<EdgeId>>, InsertError> {
        let &[one] = strip else {
            return Ok(None);
        };
        if !seams.links(one, self, budget)?.joined || self.draft.vertex(far).is_none() {
            return Ok(None);
        }
        seams.stars(self, budget)?;
        let (Some(stars), Some((_, links))) = (&seams.stars, &seams.chain) else {
            return Ok(None);
        };
        let (mut lines, mut others) = (Vec::new(), 0_usize);
        for e in stars.at(far) {
            spend(budget, self.stop)?;
            if self.is_line_of(e, face, budget)? {
                lines.push(e);
                continue;
            }
            others += 1;
            if !links.own.contains(&e) && !self.is_seam_of(e, face) {
                return Ok(None);
            }
        }
        // a pole where something else ends too is a corner of the face
        Ok((lines.is_empty() || others == 1).then_some(lines))
    }

    /// Lets the seam piece `x` in the strip end where the rail on `face` now has the foot `v`, until
    /// it goes ([`Self::drop_inside`]): another rail that crosses the face's seams has its pieces
    /// put in order in the one loop this seam still holds together. Its curve is not asked again.
    ///
    /// # Errors
    ///
    /// [`InsertError::Trim`] where the rail has no vertex there, or `x` no end.
    pub(super) fn hold_inside(
        &mut self,
        x: EdgeId,
        v: VertexId,
        face: FaceId,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let trim = InsertError::Trim { edge: x, vertex: v };
        pay(budget, self.stop, self.verts.len() as u64)?;
        let to = (self.verts.iter()).find(|n| n.at == v && n.faces.contains(&face));
        let to = to.ok_or_else(|| trim.clone())?.id;
        let g = self.draft.edge_mut(x).ok_or_else(|| trim.clone())?;
        *g.ends.iter_mut().find(|e| **e == v).ok_or(trim)? = to;
        Ok(())
    }

    /// Takes the seams that do not leave the strip out of their faces, once the rails are in.
    /// A seam's two uses are one line of the face, a period apart: without it the loop it stood in
    /// twice is two, and two loops it joined are one.
    ///
    /// # Errors
    ///
    /// [`InsertError::Loop`] where a face does not use such a seam twice.
    pub(super) fn drop_inside(&mut self, budget: &mut Budget) -> Result<(), InsertError> {
        for i in core::mem::take(&mut self.exits.inside) {
            let Inside {
                face,
                pieces,
                between,
                lines,
            } = i;
            let bad = InsertError::Loop { face };
            let rec = self.draft.face(face).ok_or_else(|| bad.clone())?.record();
            ring::pay(rec.loops.len(), budget, self.stop)?;
            // each piece's two uses are looked for in all of them, and the record may be copied once
            let uses: usize = rec.loops.iter().map(|l| l.uses.len()).sum();
            let looks = 1 + pieces.len() + lines.len();
            ring::pay(uses.saturating_mul(looks), budget, self.stop)?;
            let taken = self.draft.edit_face(face, |rec| {
                // the seam's two uses stand on both sides of its pole's lines
                for l in &mut rec.loops {
                    l.uses.retain(|u| !lines.contains(&u.edge));
                }
                (pieces.iter()).try_for_each(|&x| without_seam(&mut rec.loops, x))
            });
            taken.flatten().ok_or(bad)?;
            for x in pieces.into_iter().chain(lines) {
                self.draft.remove_edge(x);
            }
            for w in between {
                self.draft.remove_vertex(w);
            }
        }
        Ok(())
    }

    /// Whether rail `r` between its parameters `a` and `b` stays within the zone of the piece `s`
    /// of the seam, proved either way; `None` where neither is.
    // perf: one gap search, only for a crossing beside an end that stands on the seam
    fn stays_within(
        &self,
        r: &FaceRail,
        (a, b): (f64, f64),
        s: &SeamEdge,
        budget: &mut Budget,
    ) -> Result<Option<bool>, InsertError> {
        let Some(over) = Extent1d::new(a.min(b), a.max(b)) else {
            return Ok(None);
        };
        let zone = self.body.resolution().zone().mm();
        let (seam, its) = (s.piece.curve(), s.piece.interval());
        let near = Aim::near(zone);
        match curve_curve_gap(r.curve(), &over, seam, &its, near, budget, self.stop) {
            Ok(gap) => Ok(gap.exceeds(zone).map(|past| !past)),
            Err(GapError::Undecided { why, reached }) => match why {
                Short::Stopped => Err(InsertError::Stopped),
                Short::Exhausted(e) => Err(e.into()),
                _ => Ok(reached.exceeds(zone).map(|past| !past)),
            },
            Err(_) => Ok(None),
        }
    }

    /// Reads one rail against one piece of the seam `run`: its passages and touches, and its ends
    /// that stand on the piece. What the reading owes where it is not proved (a rail's own gap
    /// unproved: [`Owed::RailEnd`]); `None` where undecided.
    fn read_rail(
        &self,
        (rail, f, r): ([usize; 3], &BlendFace, &FaceRail),
        (piece, run): (usize, &Run<'_>),
        border: &mut Border,
        budget: &mut Budget,
    ) -> Result<Option<Reading>, InsertError> {
        spend(budget, self.stop)?;
        let (Some(s), Some(&start)) = (run.0.get(piece), run.1.get(piece)) else {
            return Ok(None);
        };
        let Some(keys) = self
            .old_ends(f)
            .map(|[a, b]| super::seam_keys(f, if f.against { [b, a] } else { [a, b] }))
        else {
            return Ok(None);
        };
        let over = r.over();
        let on_wall = OnWall {
            curve: r.curve(),
            pcurve: r.on_support(),
            over,
            gap: match (r.bound(), f.sampled()) {
                (None, _) => Bound::Unknown,
                // a closed form's 0 on a net states no measure ([`FaceRail::bound`])
                (Some(b), None) if b == 0.0 && r.closed_form() && f.exact().is_none() => {
                    Bound::Unknown
                }
                (Some(b), None) => Bound::Proved(b),
                (Some(b), Some(_)) => Bound::Sampled(b),
            },
            // no end of a rail is a vertex of the seam yet
            held: [None; 2],
        };
        let first = s.piece.meets(&on_wall, budget, self.stop);
        // perf: where the rail's gap alone is in doubt (too loose, not known, or measured at
        // samples: main's closed forms on a net state none, a rail traced sampled no proved one)
        // it is measured against its curve, by proof, and the rail read once more
        let near = match &first {
            Ok(Met::Undecided(u))
                if (u.unproved.as_ref()).is_none_or(|u| u.as_pcurve || u.owed.is_none()) =>
            {
                s.piece.gap_of(&on_wall, budget, self.stop)
            }
            _ => Ok(None),
        };
        let read = match near {
            Ok(None) => first,
            Ok(Some(gap)) => {
                let gap = Bound::Proved(gap);
                (s.piece).meets(&OnWall { gap, ..on_wall }, budget, self.stop)
            }
            Err(e) => Err(e),
        };
        let (found, owed) = match read.map(told) {
            Ok(None) => return Ok(None),
            Ok(Some((Found::Miss, owed))) => return Ok(Some(Reading { owed })),
            Ok(Some((Found::Contacts(c), owed))) => (c, owed),
            Err(Unread::Stopped) => return Err(InsertError::Stopped),
            Err(Unread::Exhausted) => {
                // the budget's own refusal
                budget.charge(budget.remaining().saturating_add(1))?;
                return Ok(None);
            }
        };
        let Contacts {
            events,
            ends: on,
            along,
        } = found;
        if !along.is_empty() {
            return Ok(None);
        }
        let Some(back) = self.loop_runs_back(f, r.face(), budget)? else {
            return Ok(None);
        };
        let ends = [over.min(), over.max()].map(|t| r.curve().point(t));
        // the piece's sides are told along it, from its start
        let turned = s.ends[0] != start;
        let foot = usize::from(turned);
        for e in &events {
            let point = r.curve().point(e.t);
            let Some(place) = run.place(piece, e.stand) else {
                return Ok(None);
            };
            let Turn::Cross { ahead } = e.turn else {
                border.touched.push(Touched {
                    point,
                    along: place.along,
                    key: None,
                });
                continue;
            };
            // through the foot itself, a vertex the rails go round
            if e.stand == Stand::End(foot) && piece == 0 {
                return Ok(None);
            }
            // where the rail runs on from here to an end that itself stands on the seam, and
            // never leaves the zone of it on the way, what lies between is no face: the seam ends
            // at the rail's end. However near an end is, it is not that end's without both
            let next = [events.first(), events.last()];
            let mut at = At::Inside(e.t);
            for (k, end) in [over.min(), over.max()].into_iter().enumerate() {
                if on.get(k).is_none_or(Option::is_none)
                    || next.get(k).copied().flatten().is_none_or(|n| n.t != e.t)
                {
                    continue;
                }
                match (self.stays_within(r, (end, e.t), s, budget)?, at) {
                    (Some(true), At::Inside(_)) => at = At::End(k),
                    (Some(false), _) => {}
                    // the whole rail is within the zone, or the stretch is not told
                    (Some(true), At::End(_)) | (None, _) => return Ok(None),
                }
            }
            border.passed.push(Passage {
                point,
                place,
                rail,
                at,
                key: match at {
                    At::Inside(_) => None,
                    At::End(k) => keys.get(k).copied(),
                },
                out: (ahead != back) != turned,
            });
        }
        for (end, ((on, point), key)) in on.iter().zip(ends).zip(keys).enumerate() {
            if let Some(on) = on {
                let Some(place) = run.place(piece, on.stand) else {
                    return Ok(None);
                };
                border.standing.push(Standing {
                    point,
                    place,
                    rail,
                    end,
                    key,
                    arrives: (end == 1) != back,
                    side: if turned { -on.side } else { on.side },
                });
            }
        }
        Ok(Some(Reading { owed }))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::{
        Along, At, BTreeSet, Border, Bound, Budget, Curve, EdgeId, Extent1d, Found, InsertError,
        Last, LoopRecord, Met, OnWall, Owed, PAIRS, Passage, Place, Point3, SPANS, SeamEdge,
        SeamExit, SeamExits, Standing, Stars, Stop, Touched, VertexId, owes, stand_apart, told,
        without_seam,
    };
    use crate::insert::owe_vertex;
    use crate::insert::ring::tests::stopped_after;
    use scx_brep::op::PlainCx;
    use scx_brep::record::{EdgeGeom, EdgeShape, EdgeUse, UseGeom, VertexRecord};
    use scx_brep::seam::{Undecided, Unproved, seam_edges};
    use scx_brep::{Document, Draft, EntityKind};
    use scx_curve::{Circle, Line};
    use scx_make::torus;
    use scx_num::cert::Basis;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::pcurve_of;
    use std::sync::Arc;

    const REACH: f64 = 4e-5;

    fn vertices<const N: usize>() -> [VertexId; N] {
        let mut d = Draft::new();
        [(); N].map(|()| {
            d.add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
                .unwrap()
        })
    }

    fn at(x: f64) -> Point3 {
        Point3::new(x, 0.0, 0.0)
    }

    /// A passage inside rail `rail`, `along` piece `piece` of the seam (which runs along x).
    fn passage(
        rail: usize,
        (piece, along): (usize, f64),
        joint: Option<VertexId>,
        out: bool,
    ) -> Passage {
        Passage {
            point: at(10.0 * piece as f64 + along),
            place: Place {
                along: Along(piece, along),
                joint,
            },
            rail: [0, rail, 0],
            at: At::Inside(0.5),
            key: None,
            out,
        }
    }

    /// The end of rail `rail` that arrives at (else leaves) chain vertex `key`, `x` along the seam.
    fn end(rail: usize, key: VertexId, x: f64, arrives: bool, side: f64) -> Standing {
        Standing {
            point: at(x),
            place: Place {
                along: Along(0, x),
                joint: None,
            },
            rail: [0, rail, 0],
            end: usize::from(arrives),
            key,
            arrives,
            side,
        }
    }

    fn border(passed: &[Passage], standing: &[Standing]) -> Border {
        Border {
            standing: standing.to_vec(),
            passed: passed.to_vec(),
            touched: Vec::new(),
        }
    }

    fn way_out(mut b: Border) -> Option<Passage> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        b.at_ends(REACH, &mut budget, &stop).unwrap()?;
        (b.first_exit(REACH, &mut budget, &stop).unwrap()).map(|(p, _)| p)
    }

    fn last_of(mut b: Border) -> Last {
        let told = b.at_ends(REACH, &mut Budget::unlimited(), &Stop::new());
        told.unwrap()
            .map_or(Last::Undecided, |()| b.last_exit(REACH))
    }

    #[test]
    fn a_seam_that_comes_back_ends_where_it_first_leaves() {
        // read in any order, and on into a later piece
        let out = passage(0, (0, 2.0), None, true);
        let back = passage(1, (0, 6.0), None, false);
        let again = passage(2, (1, 1.0), None, true);
        assert_eq!(way_out(border(&[back, out], &[])).unwrap().rail, [0, 0, 0]);
        assert!(way_out(border(&[again, back, out], &[])).is_some());
        // two ways out with none back in between, or in first
        assert!(way_out(border(&[out, again], &[])).is_none());
        assert!(way_out(border(&[back, again], &[])).is_none());
        // out and back within the reach are not told apart
        let near = passage(1, (0, 2.0 + 0.5 * REACH), None, false);
        assert!(way_out(border(&[out, near], &[])).is_none());
        // a touch counts only on what is kept
        let touched = |x: f64| {
            let mut b = border(&[out, back], &[]);
            b.touched.push(Touched {
                point: at(x),
                along: Along(0, x),
                key: None,
            });
            way_out(b)
        };
        assert!(touched(1.0).is_some());
        assert!(touched(4.0).is_none());
        assert!(touched(8.0).is_some());
    }

    #[test]
    fn a_loop_without_its_seam_is_two_and_two_loops_are_one() {
        let mut d = Draft::new();
        let [v] = [d.add_vertex(VertexRecord::new(at(0.0))).unwrap()];
        let mut edge = || {
            let e = EdgeGeom::new(EdgeShape::Collapsed, [v, v]);
            d.add_edge(e).unwrap()
        };
        let [x, a, b, c] = [edge(), edge(), edge(), edge()];
        let uses = |on: &[EdgeId]| {
            let of = |&e: &EdgeId| EdgeUse::new(e, Sense::Forward, UseGeom::Point(Point2::ORIGIN));
            LoopRecord::new(on.iter().map(of).collect())
        };
        let without = |loops: &[&[EdgeId]]| {
            let mut all: Vec<LoopRecord> = loops.iter().map(|l| uses(l)).collect();
            without_seam(&mut all, x)?;
            let left = |l: &LoopRecord| l.uses.iter().map(|u| u.edge).collect::<Vec<_>>();
            Some(all.iter().map(left).collect::<Vec<_>>())
        };
        let one = without(&[&[a, x, b, x, c]]).unwrap();
        assert_eq!(one, [vec![b], vec![c, a]]);
        assert_eq!(without(&[&[a, x, b], &[c, x]]).unwrap(), [vec![b, a, c]]);
        assert_eq!(without(&[&[x, x, a]]).unwrap(), [vec![a]]);
        // the outer loop stays the first, on whichever side of the seam it was
        for outer in [&[x, x, a][..], &[x, a, x]] {
            assert_eq!(without(&[outer, &[b]]).unwrap(), [vec![a], vec![b]]);
        }
        assert!(without(&[&[a, x, b]]).is_none());
    }

    #[test]
    fn two_rails_ends_at_one_vertex_are_an_exit_only_where_the_side_changes() {
        let [v, w] = vertices();
        let pair = |a: f64, b: f64| [end(0, v, 1.0, true, a), end(1, v, 1.0, false, b)];
        let p = way_out(border(&[], &pair(-1.0, 1.0))).unwrap();
        assert_eq!((p.rail, p.at, p.key), ([0, 0, 0], At::End(1), Some(v)));
        // the same read in the other order
        let [a, b] = pair(-1.0, 1.0);
        assert!(way_out(border(&[], &[b, a])).is_some());
        // into the strip; a touch; one end along the seam; one rail's end alone
        assert!(way_out(border(&[], &pair(1.0, -1.0))).is_none());
        assert!(way_out(border(&[], &pair(1.0, 1.0))).is_none());
        assert!(way_out(border(&[], &pair(0.0, 1.0))).is_none());
        assert!(way_out(border(&[], &[a])).is_none());
        // two ends that are near but made at two vertices of the chain are not one place
        let other = end(1, w, 1.0, false, 1.0);
        assert!(way_out(border(&[], &[a, other])).is_none());
        // nor two at one vertex that stand apart
        let far = end(1, v, 1.0 + 2.0 * REACH, false, 1.0);
        assert!(way_out(border(&[], &[a, far])).is_none());
    }

    /// A seam up to a vertex the round takes goes whole only where every rail is proved to miss it: a
    /// miss that owes leaves nothing to owe it on, and a rail not read says nothing.
    #[test]
    fn a_seam_goes_whole_only_on_a_proved_miss() {
        let missed = |owed| {
            Met::Undecided(Undecided {
                at: at(0.0),
                unproved: Some(Unproved {
                    found: Found::Miss,
                    owed,
                    as_pcurve: false,
                }),
            })
        };
        let unread = Met::Undecided(Undecided {
            at: at(0.0),
            unproved: None,
        });
        // the rails one after another, as they are read
        let whole = |rails: &[Met]| {
            let mut owed = None;
            for met in rails {
                let (found, more) = told(met.clone())?;
                assert_eq!(found, Found::Miss);
                owed = owes(owed, more);
            }
            Some(Border::default().stays_clear(owed))
        };
        assert_eq!(whole(&[Met::Miss]), Some(true));
        assert_eq!(whole(&[Met::Miss, Met::Miss]), Some(true));
        // a rail's own gap not proved is named for it
        for owed in [Some(Owed::RailMeetings), Some(Owed::SeamWallSpeed), None] {
            let named = Some(owed.unwrap_or(Owed::RailEnd));
            assert_eq!(told(missed(owed)), Some((Found::Miss, named)));
            assert_eq!(whole(&[missed(owed)]), Some(false));
            assert_eq!(whole(&[Met::Miss, missed(owed)]), Some(false));
            assert_eq!(whole(&[missed(owed), Met::Miss]), Some(false));
        }
        assert_eq!(whole(core::slice::from_ref(&unread)), None);
        assert_eq!(whole(&[Met::Miss, unread]), None);
        // a seam the border passes has an exit to look for, which owes for itself
        let passed = border(&[passage(0, (0, 5.0), None, true)], &[]);
        for owed in [None, Some(Owed::RailMeetings)] {
            assert!(!passed.stays_clear(owed));
        }
    }

    #[test]
    fn no_passage_is_no_exit() {
        assert!(way_out(Border::default()).is_none());
    }

    #[test]
    fn a_passage_at_the_vertex_between_two_pieces_is_one_only_in_one_direction() {
        let [j, k] = vertices();
        let here = passage(0, (1, 0.0), Some(j), true);
        assert!(way_out(border(&[here, here], &[])).is_some());
        // out and back in, however near, are two; so are two rails', and two with no shared vertex
        let back = Passage { out: false, ..here };
        assert!(way_out(border(&[here, back], &[])).is_none());
        let next = Passage {
            rail: [0, 1, 0],
            ..here
        };
        assert!(way_out(border(&[here, next], &[])).is_none());
        let elsewhere = Passage {
            place: Place {
                joint: Some(k),
                ..here.place
            },
            ..here
        };
        assert!(way_out(border(&[here, elsewhere], &[])).is_none());
        let inside = passage(0, (0, 10.0), None, true);
        assert!(way_out(border(&[inside, inside], &[])).is_none());
    }

    #[test]
    fn the_last_passage_out_is_the_exit_of_a_seam_in_pieces() {
        // out, back in over the step, and out for good
        let [first, back, last] = [
            passage(0, (1, 1.0), None, true),
            passage(0, (1, 4.0), None, false),
            passage(0, (1, 8.0), None, true),
        ];
        let all = [last, first, back];
        // read from its foot, the same seam ends at the first
        assert_eq!(way_out(border(&all, &[])), Some(first));
        let got = last_of(border(&all, &[]));
        assert_eq!(got, Last::Out(last));
        // it ends in the strip, or goes back in at the same place: not decided
        assert_eq!(last_of(border(&[first, back], &[])), Last::Undecided);
        let beside = passage(0, (1, 8.0 - 0.5 * REACH), None, false);
        assert_eq!(last_of(border(&[last, beside], &[])), Last::Undecided);
        // nothing of the border here: the piece before is asked
        assert_eq!(last_of(Border::default()), Last::Elsewhere);
        // a touch goes with what is nearer the foot, and is not decided past the exit or alone
        let touched = |x: f64, passed: &[Passage]| {
            let mut b = border(passed, &[]);
            b.touched.push(Touched {
                point: at(10.0 + x),
                along: Along(1, x),
                key: None,
            });
            last_of(b)
        };
        assert_eq!(touched(3.0, &[last]), Last::Out(last));
        assert_eq!(touched(9.0, &[last]), Last::Undecided);
        assert_eq!(touched(3.0, &[]), Last::Undecided);
    }

    #[test]
    fn a_touch_past_the_exit_is_undecided_and_one_before_it_goes() {
        let exit = passage(0, (0, 5.0), None, true);
        let with = |x: f64| {
            let mut b = border(&[exit], &[]);
            b.touched.push(Touched {
                point: at(x),
                along: Along(0, x),
                key: None,
            });
            way_out(b)
        };
        assert!(with(3.0).is_some());
        assert!(with(7.0).is_none());
        assert!(with(5.0 - 0.5 * REACH).is_none());
        assert!(with(5.0 - 2.0 * REACH).is_some());
    }

    #[test]
    fn the_rails_end_an_exit_is_taken_to_is_no_touch_of_its_own() {
        let [v] = vertices();
        // the rail crosses just short of its end, and both rails' ends stand on the seam beyond
        let near = Passage {
            at: At::End(1),
            key: Some(v),
            ..passage(0, (0, 1.0), None, true)
        };
        let ends = [end(0, v, 1.0, true, 1.0), end(1, v, 1.0, false, 1.0)];
        assert_eq!(way_out(border(&[near], &ends)).unwrap().at, At::End(1));
        // the same ends beside an exit that is not taken to them
        let inside = passage(0, (0, 1.0), None, true);
        assert!(way_out(border(&[inside], &ends)).is_none());
    }

    /// A reading no proof stands beside takes no seam away, though it says the same: the seam round
    /// a ring's tube and an arc along the tube's top nearly all round the ring, that ends 0.3 rad to each
    /// side of it, told with its gap and with none known. (Their boxes overlap: curves whose boxes stand
    /// apart are proved apart whatever the gap.)
    #[test]
    fn only_a_proved_miss_lets_a_seam_go() {
        let doc = Document::default();
        let ring = torus(
            &Frame::WORLD,
            Length::from_mm(20.0),
            Length::from_mm(6.0),
            &mut PlainCx::new().cx(&doc),
        );
        let draft = ring.unwrap().body.edit();
        let face = draft.faces().next().unwrap().id();
        let zone = doc.resolution().zone().mm();
        let seams = seam_edges(&draft, face, zone).unwrap();
        // the seam round the rim is level, the one round the tube is not
        let level = |s: &&SeamEdge| {
            let its = s.piece.interval();
            let z = |k: f64| s.piece.curve().point(its.min() + k * its.length()).z;
            [0.1, 0.4, 0.8].iter().all(|&k| z(k).abs() < 1e-9)
        };
        let tube = seams.iter().find(|s| !level(s)).unwrap();
        // from the seam's own side of the ring, +x
        let top = Frame::new(Point3::new(0.0, 0.0, 6.0), Vec3::Z, Vec3::X).unwrap();
        let curve = Curve::Circle(Circle::new(top, Length::from_mm(20.0), Sense::Forward).unwrap());
        let over = Extent1d::new(0.3, core::f64::consts::TAU - 0.3).unwrap();
        let surface = draft.face(face).unwrap().record().surface.clone();
        let pcurve = pcurve_of(&curve, &surface, over, doc.resolution()).unwrap();
        let read = |gap: Bound| {
            let rail = OnWall {
                curve: &curve,
                pcurve: &pcurve,
                over,
                gap,
                held: [None; 2],
            };
            let met = tube
                .piece
                .meets(&rail, &mut Budget::unlimited(), &Stop::new());
            told(met.unwrap()).unwrap()
        };
        let (found, owed) = read(Bound::Proved(1e-9));
        assert_eq!((found, owed), (Found::Miss, None));
        assert!(Border::default().stays_clear(owed));
        let (found, owed) = read(Bound::Unknown);
        assert_eq!((found, owed), (Found::Miss, Some(Owed::RailEnd)));
        assert!(!Border::default().stays_clear(owed));
    }

    /// A closed rim's vertex where one seam's pieces past its first are missed by a reading that owes a
    /// proof, and another seam has an exit of its own.
    #[test]
    fn every_seam_s_debt_at_a_rim_s_vertex_is_kept() {
        let [v, w] = vertices();
        let [x, y] = [0, 1].map(EdgeId::from_raw);
        let mut exits = SeamExits {
            past: [(v, BTreeSet::from([Owed::RailMeetings]))].into(),
            ..SeamExits::default()
        };
        // the cut found on the first piece is proved and still rests on the miss; the same for the
        // rail's own end where no cut is found, whose gap doesn't take the place of that reason
        assert_eq!(exits.owed_on(v, true), [Owed::RailMeetings]);
        assert_eq!(exits.owed_on(v, false), [Owed::RailEnd, Owed::RailMeetings]);
        assert_eq!(exits.owed_on(w, true), []);
        assert_eq!(exits.owed_on(w, false), [Owed::RailEnd]);
        // a second seam's exit at the vertex owes its own reason and leaves the first's
        exits.read.push((y, v));
        exits.exits.push(SeamExit {
            foot: (y, v),
            rail: [0; 3],
            at: At::End(0),
            leaves: (y, v),
            gone: Vec::new(),
            owed: Some(Owed::LeaveCross),
        });
        assert!(exits.holds(y, v) && !exits.holds(x, v));
        assert!(exits.of(x, v).is_none());
        assert_eq!(exits.of(y, v).unwrap().owed, Some(Owed::LeaveCross));
        assert_eq!(exits.owed_on(v, true), [Owed::RailMeetings]);
        // all of them on one vertex, as the insert writes them there
        let mut d = Draft::new();
        let at = VertexRecord::new(Point3::new(0.0, 0.0, 0.0));
        let id = d.add_vertex(at).unwrap();
        let mut all = exits.owed_on(v, false);
        all.extend(exits.of(y, v).unwrap().owed);
        for &owed in &all {
            owe_vertex(&mut d, id, 0.0, owed);
        }
        let basis = (d.vertex(id).unwrap().accuracy()).unwrap().basis;
        let want = (all.iter()).map(|&owed| Basis::Sampled { owed });
        assert_eq!(basis, want.reduce(Basis::join).unwrap());
        for owed in all {
            let one = Basis::Sampled { owed };
            assert_eq!(basis.join(one), basis, "{owed:?}");
        }
    }

    /// A zigzag of `n` straight spans along x, and the line `y` beside it.
    fn zigzag(n: usize, y: f64) -> [(Curve, Extent1d); 2] {
        let knots = (0..=n).flat_map(|k| {
            let ends = usize::from(k == 0) + usize::from(k == n);
            core::iter::repeat_n(k as f64, 1 + ends)
        });
        let poles = (0..=n).map(|k| [k as f64, 0.01 * (k % 2) as f64, 0.0]);
        let knots = KnotVector::new(1, knots.collect()).unwrap();
        let zig = NurbsCurve::new(knots, poles.collect(), None).unwrap();
        let line = Line::new(Point3::new(0.0, y, 0.0), Vec3::X).unwrap();
        let over = Extent1d::new(0.0, n as f64).unwrap();
        [
            (Curve::Nurbs(Arc::new(zig)), over),
            (Curve::Line(line), over),
        ]
    }

    #[test]
    fn a_rail_of_many_spans_is_not_searched() {
        let asked = |n: usize, y: f64, budget: &mut Budget, stop: &Stop| {
            let [(a, on_a), (b, on_b)] = zigzag(n, y);
            stand_apart((&a, on_a), (&b, on_b), 5e-6, budget, stop)
        };
        let (go, most) = (Stop::new(), SPANS as usize - 4);
        for n in [8, most] {
            let mut budget = Budget::unlimited();
            assert!(asked(n, 2.0, &mut budget, &go).unwrap());
            let cost = budget.used();
            assert!(cost > PAIRS * n as u64, "{n}: {cost}");
            // it crosses the line
            assert!(!asked(n, 0.005, &mut Budget::unlimited(), &go).unwrap());
            let short = asked(n, 2.0, &mut Budget::new(cost - 1), &go);
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{n}");
        }
        for n in [most + 1, 8_192, 32_768] {
            let mut budget = Budget::unlimited();
            assert!(!asked(n, 2.0, &mut budget, &go).unwrap());
            assert_eq!(budget.used(), 1, "{n}");
        }
        let (stopped, mut budget) = (Stop::new(), Budget::unlimited());
        stopped.set();
        for n in [8, 32_768] {
            let got = asked(n, 2.0, &mut budget, &stopped);
            assert!(matches!(got, Err(InsertError::Stopped)), "{n}");
        }
    }

    /// The edges at the vertices are read in one pass over the table, freed places too, each paid for
    /// before; a stop is heard inside them.
    #[test]
    fn the_edges_at_the_vertices_are_read_in_one_paid_pass() {
        const SPARE: u32 = 10_000;
        let doc = Document::default();
        let ring = torus(
            &Frame::WORLD,
            Length::from_mm(20.0),
            Length::from_mm(6.0),
            &mut PlainCx::new().cx(&doc),
        );
        let mut draft = ring.unwrap().body.edit();
        draft.skip(EntityKind::Edge, SPARE).unwrap();
        let slots = draft.edge_slots() as u64;
        assert!(slots >= u64::from(SPARE));
        let mut budget = Budget::new(slots);
        let stars = Stars::read(&draft, &mut budget, &Stop::new()).unwrap();
        assert_eq!(budget.used(), slots);
        for v in draft.vertices() {
            let scan: Vec<EdgeId> = v.edges().map(scx_brep::Edge::id).collect();
            assert_eq!(stars.at(v.id()).collect::<Vec<_>>(), scan);
        }
        let short = Stars::read(&draft, &mut Budget::new(slots - 1), &Stop::new());
        assert!(matches!(short, Err(InsertError::Exhausted(_))));
        let (stop, mut budget) = (Stop::new(), Budget::unlimited());
        let stopped = stopped_after(&stop, 5_000, || Stars::read(&draft, &mut budget, &stop));
        assert!(matches!(stopped, Err(InsertError::Stopped)));
        assert_eq!(budget.used(), 5_001);
    }

    /// Many passages cost a unit each and are compared with the next alone; a touch costs one for each
    /// of them. A short grant and a stop end it.
    #[test]
    fn the_way_out_is_paid_for_by_what_it_compares() {
        let many = |n: usize| {
            let all: Vec<Passage> = (0..n)
                .map(|k| passage(k, (0, 1.0 + k as f64), None, k % 2 == 0))
                .collect();
            border(&all, &[])
        };
        let ask = |b: &Border, grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let got = b.first_exit(REACH, &mut budget, stop);
            (got.map(|p| p.is_some()), budget.used())
        };
        for n in [64_usize, 8192] {
            let mut b = many(n);
            let all = n as u64;
            assert_eq!(ask(&b, all, &Stop::new()), (Ok(true), all));
            assert!(matches!(
                ask(&b, all - 1, &Stop::new()).0,
                Err(InsertError::Exhausted(_))
            ));
            // two touches of what goes: after the second passage, and after the fourth
            for x in [2.5, 4.5] {
                b.touched.push(Touched {
                    point: at(x),
                    along: Along(0, x),
                    key: None,
                });
            }
            assert_eq!(ask(&b, 3 * all, &Stop::new()), (Ok(true), 3 * all));
            let stop = Stop::new();
            let (stopped, used) = stopped_after(&stop, 1, || ask(&b, u64::MAX, &stop));
            assert!(matches!(stopped, Err(InsertError::Stopped)));
            assert_eq!(used, 2 * all);
        }
    }
}
