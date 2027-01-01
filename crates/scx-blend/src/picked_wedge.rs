// Written for solidcorex. Apache-2.0.
//! A blend of one wedge of an edge that more than two faces share (scx#3251).
//!
//! Two blocks that touch along an edge, or two pockets, share it: an edge of four faces. Round it,
//! material and empty space take turns, and a blend of the edge can mean any of these wedges: a
//! wedge of material loses its sharp edge, a wedge of space is filled. [`WedgePick`] says which, by the
//! two uses of the edge that bound it.
//!
//! The edge is split first into one for each wedge on the picked one's side, material or space
//! ([`scx_local::split_touching_edge_keeping`]), so that each picked wedge is an ordinary edge of two
//! faces. The body is blended, and what is left of the touch is joined again, as after
//! [`crate::blended_fans`]. The wedge picked first in the order of its uses keeps the edge's id. The
//! result is told in the ids of the body given: a made face names the shared edge, and a wedge that
//! stays has an edge made from it.
//!
//! All wedges picked of one edge lie on one side. A wedge of material and one of space share a face
//! or leave uses between them that bound no wedge.

use core::fmt;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_base::union_find::Sets;
use scx_brep::op::{Cx, Warning, WarningKind};
use scx_brep::{
    Across, Brep, Edge, EdgeId, EdgePairs, EdgeShape, Entity, Face, FaceId, Fin, Origin, UsePairs,
    Vertex, VertexId,
};
use scx_curve::Curve;
use scx_local::TouchSide;
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::error::ErrorKind;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

use crate::blended_fans::{Split, Touch, fans, paid};
use crate::ends::BlendEnd;
use crate::opposite::pay;
use crate::plan::BlendAsk;
use crate::{BlendOptions, Blended, InsertError, Size};

/// The items read from one payment, and look at the stop, to the next.
const BLOCK: usize = 256;

/// The sine under which two lines from one vertex leave it the same way.
const ALONG: f64 = 1e-9;

/// The wedge an ask means of an edge that more than two faces share
/// ([`BlendOptions::wedges`]).
///
/// To blend several wedges of one edge give an entry for each: with one ask, which then blends them all
/// alike, or with an ask of its own size for each. A law ([`Size::Law`]) runs along one wedge: give each
/// wedge an ask of its own.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct WedgePick {
    /// The ask, by its place in the asks given. It lists `edge`.
    pub ask: usize,
    /// The edge.
    pub edge: EdgeId,
    /// The two uses of the edge that bound the wedge, in either order: next to each other round the
    /// edge. An edge of only two uses is one wedge: naming its two is the same as asking the edge.
    pub uses: [Fin; 2],
}

/// A wedge of an edge that more than two faces share, as [`WedgeWhy`] lists them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct Wedge {
    /// The two uses that bound it, the one that comes first counter-clockwise about the edge first.
    pub uses: [Fin; 2],
    /// What lies in it: [`Across::Material`] or [`Across::Space`].
    pub across: Across,
}

/// Why the wedge of a shared edge is not taken ([`InsertError::Wedge`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum WedgeWhy {
    /// The ask names no wedge. These are the edge's, those of material first.
    Unnamed {
        /// The edge's wedges.
        wedges: Vec<Wedge>,
    },
    /// The two uses bound no wedge of the edge. These are the ones it has.
    NotAWedge {
        /// The edge's wedges.
        wedges: Vec<Wedge>,
    },
    /// The entry's ask is not given, or does not list the edge.
    NotAsked,
    /// Wedges of material and of space are picked of one edge in one blend.
    BothSides,
    /// The edge has no wedges to pick: the order of its faces round it is not certain, or material and
    /// space do not take turns (a sheet, or a wall between two cells).
    NoOrder,
    /// The wedges on that side can't be parted from each other: the two faces of one leave the edge the
    /// same way, or the split would make one space of two.
    Held,
    /// The blend is so large that it runs past a face beside it, which is not built where another
    /// part of the body stands at the edge's end.
    PastItsFaces {
        /// The two uses that bound the wedge, the one whose faces hold the least of its size.
        uses: [Fin; 2],
        /// A size of its ask that builds, as [`Size::scale`] reads one: the request was blended so before
        /// this was said, with any other wedge too large for its faces brought down in the same way.
        /// `None` where none is known.
        fits: Option<Length>,
    },
    /// The wedge's edge runs on past the touch, and the blend would stop where the touch does: its corner
    /// there would touch the rest of the body in one point.
    EndsAtAPoint {
        /// The two uses that bound the wedge.
        uses: [Fin; 2],
        /// The edges it runs on in, one at each such end: listed in the wedge's ask as well, the blend
        /// runs on along them. Empty where none carries on from it.
        add: Vec<EdgeId>,
    },
}

impl WedgeWhy {
    /// The stable code.
    #[must_use]
    pub const fn code(&self) -> &'static str {
        match self {
            Self::Unnamed { .. } => "blend_wedge_unnamed",
            Self::NotAWedge { .. } => "blend_wedge_not_a_wedge",
            Self::NotAsked => "blend_wedge_not_asked",
            Self::BothSides => "blend_wedge_both_sides",
            Self::NoOrder => "blend_wedge_no_order",
            Self::Held => "blend_wedge_held",
            Self::PastItsFaces { .. } => "blend_wedge_past_its_faces",
            Self::EndsAtAPoint { .. } => "blend_wedge_ends_at_a_point",
        }
    }
}

impl fmt::Display for WedgeWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Unnamed { .. } => "say which wedge to blend",
            Self::NotAWedge { .. } => "the two uses named bound no wedge of it",
            Self::NotAsked => "a wedge is named for an ask that does not list the edge",
            Self::BothSides => {
                "a wedge of material and one of empty space can't be blended at once"
            }
            Self::NoOrder => "its faces bound no wedges in a certain order",
            Self::Held => "the wedge can't be parted from the others",
            Self::EndsAtAPoint { add, .. } => {
                f.write_str(
                    "stopped where the touch ends, the wedge would still touch it in a point",
                )?;
                for (i, e) in add.iter().enumerate() {
                    write!(f, "{}{e}", if i == 0 { ": add " } else { " and " })?;
                }
                return Ok(());
            }
            Self::PastItsFaces { fits: None, .. } => {
                "the blend is too large for the faces beside the wedge"
            }
            Self::PastItsFaces {
                fits: Some(fits), ..
            } => {
                return write!(
                    f,
                    "the blend is too large for the faces beside the wedge: {} mm builds",
                    fits.mm()
                );
            }
        })
    }
}

/// A use's place in an order that does not hang on how the edge holds its uses.
fn place(f: Fin) -> (FaceId, bool) {
    (f.face, matches!(f.sense, Sense::Reversed))
}

/// The use of a wedge that comes first by [`place`].
fn first([a, b]: [Fin; 2]) -> Fin {
    if place(a) <= place(b) { a } else { b }
}

/// Two uses in an order of their own, to look a wedge up by them however they are given.
fn both(uses: [Fin; 2]) -> [(FaceId, bool); 2] {
    let [a, b] = uses.map(place);
    if a <= b { [a, b] } else { [b, a] }
}

/// The wedges between `fins`, the uses of an edge in order round it, material first; `None` where
/// material and space do not take turns.
fn wedges(body: &Brep, fins: &[Fin]) -> Option<Vec<Wedge>> {
    let mut out = Vec::with_capacity(fins.len());
    for across in [Across::Material, Across::Space] {
        let mut on: Vec<_> = body.fins_across(fins, across == Across::Material)?;
        on.sort_by_key(|u| u.map(place));
        out.extend(on.into_iter().map(|uses| Wedge { uses, across }));
    }
    Some(out)
}

/// A body with the picked wedges' edges split, and the request told in its ids.
struct Parted {
    split: Split,
    asks: Vec<BlendAsk>,
    opts: BlendOptions,
    /// The edge given of each edge made for a wedge.
    back: BTreeMap<EdgeId, EdgeId>,
    /// The two uses of each edge that is a picked wedge's own.
    uses: BTreeMap<EdgeId, [Fin; 2]>,
}

impl Parted {
    /// The edge given that `e` was.
    fn edge(&self, e: EdgeId) -> EdgeId {
        self.back.get(&e).copied().unwrap_or(e)
    }
}

/// Whether `asks` lists an edge of more than two faces.
///
/// One look-up an asked edge, as the request's other checks make.
fn shared(body: &Brep, asks: &[BlendAsk]) -> bool {
    let shared = |&e: &EdgeId| body.edge(e).is_some_and(|e| e.fins().len() > 2);
    asks.iter().flat_map(|a| &a.edges).any(shared)
}

/// Whether the request has a wedge to read: one is named, or an asked edge has several.
fn concerned(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> bool {
    !opts.wedges.is_empty() || shared(body, asks)
}

/// `opts` without the wedges named, for a request whose every edge is one wedge: its steps blend other
/// bodies, on which the entries say nothing.
fn plain(opts: &BlendOptions) -> BlendOptions {
    BlendOptions {
        wedges: Vec::new(),
        ..opts.clone()
    }
}

/// The picked wedges of the asked edges that more than two faces share: of each edge the side they lie
/// on and, for each, its uses and the asks that blend it.
type Picked = BTreeMap<EdgeId, (Across, Vec<([Fin; 2], BTreeSet<usize>)>)>;

/// The wedges of an edge that a request names, each with the asks that blend it.
struct Choices {
    wedges: Vec<Wedge>,
    /// The place of each wedge in `wedges`, by its uses ([`both`]).
    at: BTreeMap<[(FaceId, bool); 2], usize>,
    /// The side the wedges named lie on.
    side: Option<Across>,
    /// The asks of each wedge.
    asks: Vec<BTreeSet<usize>>,
}

impl Choices {
    /// Of `edge`, none named yet.
    ///
    /// # Errors
    ///
    /// As [`listed`]; a spent budget and a stop.
    fn of(
        body: &Brep,
        edge: Edge<'_>,
        pairs: Option<&UsePairs<'_>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        pay(budget, stop, edge.fins().len())?;
        let fins: Vec<Fin> = edge.fins().collect();
        let wedges = listed(body, edge.id(), &fins, pairs)?;
        let mut at = BTreeMap::new();
        for (i, w) in wedges.iter().enumerate() {
            at.entry(both(w.uses)).or_insert(i);
        }
        Ok(Self {
            asks: vec![BTreeSet::new(); wedges.len()],
            side: None,
            wedges,
            at,
        })
    }
}

/// [`Picked`] of the request, each entry checked.
///
/// An edge's wedges are listed once, however often it is named.
///
/// # Errors
///
/// [`InsertError::Wedge`]; a spent budget and a stop.
fn picked(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Picked, InsertError> {
    let (out, owed) = paid(cx, |budget, stop| {
        stop.check()?;
        let named = asks.iter().map(|a| a.edges.len()).sum::<usize>() + opts.wedges.len();
        budget.charge((asks.len() + named) as u64)?;
        // the body is walked only where an asked edge has more than one wedge
        let pairs = if shared(body, asks) {
            let read = UsePairs::read(body, budget, stop).map_err(|e| match e {
                scx_brep::need::Unsettled::Exhausted(x) => InsertError::Exhausted(x),
                scx_brep::need::Unsettled::Stopped => InsertError::Stopped,
            })?;
            Some(read)
        } else {
            None
        };
        let out = chosen(body, asks, opts, pairs.as_ref(), budget, stop)?;
        let owed = pairs.and_then(|p| p.owed()).filter(|_| !out.is_empty());
        Ok((out, owed))
    })?;
    if let Some(owed) = owed {
        cx.scratch.owe(owed, None);
    }
    Ok(out)
}

/// [`picked`], one look-up for each edge an ask lists and each entry paid for by the caller.
///
/// # Errors
///
/// As [`picked`].
fn chosen(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    pairs: Option<&UsePairs<'_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Picked, InsertError> {
    let refuse = |edge, why| Err(InsertError::Wedge { edge, why });
    // the edges each ask lists; without an entry nobody looks in it
    let mut lists: BTreeSet<(usize, EdgeId)> = BTreeSet::new();
    if !opts.wedges.is_empty() {
        for (i, a) in asks.iter().enumerate() {
            stop.check()?;
            lists.extend(a.edges.iter().map(|&e| (i, e)));
        }
    }
    let mut named: BTreeSet<(usize, EdgeId)> = BTreeSet::new();
    let mut choices: BTreeMap<EdgeId, Choices> = BTreeMap::new();
    for w in &opts.wedges {
        stop.check()?;
        if !lists.contains(&(w.ask, w.edge)) {
            return refuse(w.edge, WedgeWhy::NotAsked);
        }
        // the plan refuses an edge the body does not have, by name
        let Some(edge) = body.edge(w.edge) else {
            continue;
        };
        if edge.fins().len() == 2 {
            let mut fins = edge.fins();
            if let (Some(a), Some(b)) = (fins.next(), fins.next())
                && both([a, b]) == both(w.uses)
            {
                continue;
            }
            return refuse(w.edge, WedgeWhy::NotAWedge { wedges: Vec::new() });
        }
        let of = match choices.entry(w.edge) {
            Entry::Occupied(of) => of.into_mut(),
            Entry::Vacant(slot) => slot.insert(Choices::of(body, edge, pairs, budget, stop)?),
        };
        let at = of.at.get(&both(w.uses)).copied();
        let Some((wedge, by)) = at.and_then(|i| Some((of.wedges.get(i)?, of.asks.get_mut(i)?)))
        else {
            let wedges = of.wedges.clone();
            return refuse(w.edge, WedgeWhy::NotAWedge { wedges });
        };
        if *of.side.get_or_insert(wedge.across) != wedge.across {
            return refuse(w.edge, WedgeWhy::BothSides);
        }
        by.insert(w.ask);
        named.insert((w.ask, w.edge));
    }
    for (i, a) in asks.iter().enumerate() {
        stop.check()?;
        for &e in &a.edges {
            let Some(edge) = body.edge(e).filter(|e| e.fins().len() > 2) else {
                continue;
            };
            if !named.contains(&(i, e)) {
                let wedges = Choices::of(body, edge, pairs, budget, stop)?.wedges;
                return refuse(e, WedgeWhy::Unnamed { wedges });
            }
        }
    }
    let mut out = Picked::new();
    for (edge, of) in choices {
        let Some(side) = of.side else {
            continue;
        };
        let mut on: Vec<([Fin; 2], BTreeSet<usize>)> = (of.wedges.into_iter().zip(of.asks))
            .filter(|(_, by)| !by.is_empty())
            .map(|(w, by)| (w.uses, by))
            .collect();
        on.sort_by_key(|(uses, _)| place(first(*uses)));
        out.insert(edge, (side, on));
    }
    Ok(out)
}

/// The wedges of `edge`, whose uses are `fins`.
///
/// # Errors
///
/// [`WedgeWhy::NoOrder`].
fn listed(
    body: &Brep,
    edge: EdgeId,
    fins: &[Fin],
    pairs: Option<&UsePairs<'_>>,
) -> Result<Vec<Wedge>, InsertError> {
    // an uncertain order at another edge leaves this one's certain
    let unsure = matches!(pairs.and_then(|p| p.of(edge)), Some(EdgePairs::Uncertain { edge: at, .. }) if at == edge);
    (wedges(body, fins).filter(|_| !unsure)).ok_or(InsertError::Wedge {
        edge,
        why: WedgeWhy::NoOrder,
    })
}

/// The request on the body whose picked wedges have edges of their own; `None` where no asked edge is
/// shared by more than two faces.
///
/// # Errors
///
/// [`InsertError::Wedge`]; [`InsertError::Fans`] where a split failed; a spent budget and a stop.
fn parted(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Parted>, InsertError> {
    let picked = picked(body, asks, opts, cx)?;
    let mut split: Option<Split> = None;
    let mut back: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    let mut uses: BTreeMap<EdgeId, [Fin; 2]> = BTreeMap::new();
    // for each ask, the wedges' edges in the place of the edge given
    let mut now: BTreeMap<(usize, EdgeId), Vec<EdgeId>> = BTreeMap::new();
    for (&edge, (across, wedges)) in &picked {
        let on = split.as_ref().map_or(body, |s| &s.body);
        let (Some(whole), Some(&(kept, _))) = (body.edge(edge), wedges.first()) else {
            continue;
        };
        let vertex = whole.start().id();
        let side = match across {
            Across::Material => TouchSide::Material,
            _ => TouchSide::Void,
        };
        let Some(made) = scx_local::split_touching_edge_keeping(on, edge, side, first(kept), cx)
            .map_err(|cause| fans(vertex, cause, cx))?
        else {
            let why = WedgeWhy::Held;
            return Err(InsertError::Wedge { edge, why });
        };
        // the edge made for each use
        let on: BTreeMap<_, _> = (made.edges.iter())
            .filter_map(|&e| made.done.body.edge(e))
            .flat_map(|e| e.fins().map(move |f| (place(f), e.id())))
            .collect();
        for (wedge, by) in wedges {
            let [a, b] = wedge.map(|f| on.get(&place(f)).copied());
            let Some(own) = a.filter(|_| a == b) else {
                let why = WedgeWhy::Held;
                return Err(InsertError::Wedge { edge, why });
            };
            uses.insert(own, *wedge);
            for &ask in by {
                now.entry((ask, edge)).or_default().push(own);
            }
        }
        back.extend(
            made.edges
                .iter()
                .filter(|&&e| e != edge)
                .map(|&e| (e, edge)),
        );
        let points: Vec<_> = (made.made.iter())
            .filter_map(|&v| made.done.body.vertex(v).map(Vertex::point))
            .collect();
        let touch = Touch::new(vertex, &made);
        let next = Split::then(split.take(), made.done);
        let next = split.insert(next);
        next.points.extend(points);
        next.touches.push(touch);
    }
    let Some(split) = split else {
        return Ok(None);
    };
    let ids = Ids {
        given: body,
        split: &split.body,
    };
    // every asked edge as it was and as it is, by ask; a shared one listed twice is asked once
    let edges = paid(cx, |budget, stop| {
        let mut edges: Vec<Vec<[EdgeId; 2]>> = Vec::with_capacity(asks.len());
        for (i, a) in asks.iter().enumerate() {
            stop.check()?;
            budget.charge(1 + a.edges.len() as u64)?;
            let mut list = Vec::with_capacity(a.edges.len());
            for &e in &a.edges {
                match now.get_mut(&(i, e)).map(core::mem::take) {
                    Some(own) => {
                        budget.charge(own.len() as u64)?;
                        list.extend(own.into_iter().map(|n| [e, n]));
                    }
                    None => list.push([e, e]),
                }
            }
            edges.push(list);
        }
        Ok(edges)
    })?;
    let asks = (asks.iter().zip(&edges))
        .map(|(a, edges)| BlendAsk {
            edges: edges.iter().map(|e| e[1]).collect(),
            size: match &a.size {
                Size::Law(law) => {
                    let from = law.from();
                    let at = edges.iter().find_map(|&e| ids.end(e, from));
                    Size::Law(Arc::new(
                        crate::EdgeLaw::clone(law).starting_at(at.unwrap_or(from)),
                    ))
                }
                size => size.clone(),
            },
            section: a.section,
        })
        .collect();
    let opts = paid(cx, |budget, stop| ids.options(opts, &edges, budget, stop))?;
    Ok(Some(Parted {
        split,
        asks,
        opts,
        back,
        uses,
    }))
}

/// The body given and the one split, to tell an id of the one in the other.
struct Ids<'a> {
    given: &'a Brep,
    split: &'a Brep,
}

impl Ids<'_> {
    /// The vertex of the body split that `v`, an end of `was` in the body given, is on the edge `now`
    /// made of it; `None` where `v` is no end of it.
    fn end(&self, [was, now]: [EdgeId; 2], v: VertexId) -> Option<VertexId> {
        let [was, now] = [self.given.edge(was)?.ends(), self.split.edge(now)?.ends()];
        was.into_iter().zip(now).find(|(w, _)| *w == v).map(|p| p.1)
    }

    /// `opts` on the body split, where the asked edges are `edges`, each as it was and as it is. A choice
    /// for an edge holds for each wedge of it asked; one that names nothing asked is left as given, for
    /// the blend to refuse or to say.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn options(
        &self,
        opts: &BlendOptions,
        edges: &[Vec<[EdgeId; 2]>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BlendOptions, InsertError> {
        let on_edges = (opts.setbacks.iter().map(|x| x.edge))
            .chain(opts.edge_turns.iter().map(|x| x.edge))
            .chain(opts.edge_extensions.iter().map(|x| x.edge))
            .chain(opts.end_at.iter().map(|x| x.edge));
        let given = opts.setbacks.len()
            + opts.edge_turns.len()
            + opts.edge_extensions.len()
            + opts.end_at.len()
            + opts.corner_at.len();
        // what each edge is now, and each vertex at an end of one
        let mut own: BTreeMap<EdgeId, BTreeSet<EdgeId>> = BTreeMap::new();
        let mut at: BTreeMap<VertexId, BTreeSet<VertexId>> = BTreeMap::new();
        if given > 0 {
            stop.check()?;
            budget.charge((given + edges.iter().map(Vec::len).sum::<usize>()) as u64)?;
            for &[was, now] in edges.iter().flatten() {
                if own.entry(was).or_default().insert(now)
                    && let (Some(was), Some(now)) = (self.given.edge(was), self.split.edge(now))
                {
                    for (was, now) in was.ends().into_iter().zip(now.ends()) {
                        at.entry(was).or_default().insert(now);
                    }
                }
            }
            // what is written below
            let made = on_edges.map(|e| own.get(&e).map_or(1, BTreeSet::len));
            let made = made.sum::<usize>()
                + (opts.corner_at.iter())
                    .map(|c| at.get(&c.vertex).map_or(1, BTreeSet::len))
                    .sum::<usize>();
            stop.check()?;
            budget.charge(made as u64)?;
        }
        let of = |e: EdgeId| -> Vec<[EdgeId; 2]> {
            (own.get(&e)).map_or_else(|| vec![[e, e]], |own| own.iter().map(|&n| [e, n]).collect())
        };
        let end = |p: [EdgeId; 2], v: VertexId| self.end(p, v).unwrap_or(v);
        let mut out = BlendOptions {
            wedges: Vec::new(),
            ..opts.clone()
        };
        out.setbacks = (opts.setbacks.iter())
            .flat_map(|s| {
                of(s.edge).into_iter().map(move |p| crate::SetBack {
                    edge: p[1],
                    vertex: s.vertex.map(|v| end(p, v)),
                    ..*s
                })
            })
            .collect();
        out.edge_turns = (opts.edge_turns.iter())
            .flat_map(|t| {
                of(t.edge).into_iter().map(move |p| crate::EdgeTurn {
                    edge: p[1],
                    vertex: t.vertex.map(|v| end(p, v)),
                    ..*t
                })
            })
            .collect();
        out.edge_extensions = (opts.edge_extensions.iter())
            .flat_map(|x| {
                of(x.edge).into_iter().map(move |p| crate::EdgeExtension {
                    edge: p[1],
                    vertex: x.vertex.map(|v| end(p, v)),
                    ..*x
                })
            })
            .collect();
        out.end_at = (opts.end_at.iter())
            .flat_map(|x| {
                of(x.edge).into_iter().map(move |p| crate::EndAt {
                    edge: p[1],
                    vertex: end(p, x.vertex),
                    ..*x
                })
            })
            .collect();
        out.corner_at = (opts.corner_at.iter())
            .flat_map(|c| {
                let now = (at.get(&c.vertex))
                    .map_or_else(|| vec![c.vertex], |now| now.iter().copied().collect());
                now.into_iter()
                    .map(move |vertex| crate::CornerAt { vertex, ..*c })
            })
            .collect();
        Ok(out)
    }
}

/// `blend` of the request, each picked wedge an edge of its own (module docs). The split, the blend and
/// the join are one operation on one budget.
///
/// # Errors
///
/// [`InsertError::Wedge`]; `blend`'s, told in the ids of `body`; [`InsertError::Fans`] where the touch is
/// not parted or joined.
///
/// Where the blend is too large for the faces beside a picked wedge, the size read off them is blended
/// before it is named ([`WedgeWhy::PastItsFaces`]).
pub(crate) fn blended(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    blend: impl Fn(&Brep, &[BlendAsk], &BlendOptions, &mut Cx<'_>) -> Result<Blended, InsertError>,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    if !concerned(body, asks, opts) {
        return blend(body, asks, opts, cx);
    }
    let mut left = cx.budget();
    let mut past = None;
    let made = cx.metered(&mut left, |cx| {
        on_its_edges(body, asks, opts, (&blend, &mut past), cx)
    });
    let (Err(_), Some(Past { edge, uses, less })) = (&made, past) else {
        return made;
    };
    let mut fits = None;
    if let Some((asks, to)) = less {
        let tried = cx.metered(&mut left, |cx| {
            on_its_edges(body, &asks, opts, (&blend, &mut None), cx)
        });
        match tried {
            Ok(_) => fits = Some(to),
            Err(e) if matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled) => {
                return Err(e);
            }
            Err(_) => {}
        }
    }
    let why = WedgeWhy::PastItsFaces { uses, fits };
    Err(InsertError::Wedge { edge, why })
}

/// A blend too large for the faces beside a picked wedge.
struct Past {
    /// The edge given, and the wedge's uses.
    edge: EdgeId,
    uses: [Fin; 2],
    /// The asks with every such size brought to what the faces hold, and the size of the wedge's ask.
    less: Option<(Vec<BlendAsk>, Length)>,
}

/// [`blended`] of a request with a wedge to read, at the sizes asked. `past` is written where it is refused
/// for one too large.
fn on_its_edges(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    (blend, past): (
        impl Fn(&Brep, &[BlendAsk], &BlendOptions, &mut Cx<'_>) -> Result<Blended, InsertError>,
        &mut Option<Past>,
    ),
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mark = cx.scratch.owed_mark();
    let mut left = cx.budget();
    let parted = cx.metered(&mut left, |cx| parted(body, asks, opts, cx))?;
    let read = left.used();
    let Some(on) = parted else {
        let mut made = cx.metered(&mut left, |cx| blend(body, asks, &plain(opts), cx))?;
        made.done.report.work += read;
        return Ok(made);
    };
    let mut made = cx
        .metered(&mut left, |cx| {
            blend(&on.split.body, &on.asks, &on.opts, cx)
        })
        .map_err(|e| {
            *past = past_its_faces(asks, &on, &e);
            crate::insert::picked_named(e, &on.back)
        })?;
    for m in &mut made.made {
        m.wedge = on.uses.get(&m.edge).copied();
        m.edge = on.edge(m.edge);
    }
    let mut ends = core::mem::take(&mut made.ends);
    let wedges: Vec<_> = on
        .uses
        .iter()
        .map(|(&e, &uses)| (on.edge(e), uses))
        .collect();
    let Parted { split, back, .. } = on;
    // the vertex given of each made at an end of a shared edge
    let was: BTreeMap<VertexId, VertexId> = (split.changes.vertices.created.iter())
        .filter_map(|(v, from)| match from.as_slice() {
            [Origin::Vertex(from)] => Some((*v, *from)),
            _ => None,
        })
        .collect();
    let edge = |e: EdgeId| back.get(&e).copied().unwrap_or(e);
    let vertex = |v: VertexId| was.get(&v).copied().unwrap_or(v);
    for x in &mut ends {
        (x.edge, x.vertex) = (edge(x.edge), vertex(x.vertex));
    }
    let about = (split.changes, split.points, split.touches);
    let mut made = cx.metered(&mut left, |cx| crate::blended_fans::join(about, made, cx))?;
    made.ends = ends;
    let done = &mut made.done;
    done.report.work += read;
    for w in &mut done.report.warnings {
        given(w, &done.body, edge, vertex);
    }
    done.report.warnings.sort();
    done.report.warnings.dedup();
    done.settle(cx.scratch, mark);
    let before = left.used();
    let point = cx.metered(&mut left, |cx| {
        paid(cx, |budget, stop| {
            ends_at_a_point((body, asks), &wedges, &made.done.body, budget, stop)
        })
    })?;
    made.done.report.work += left.used().saturating_sub(before);
    match point {
        Some(refused) => Err(refused),
        None => Ok(made),
    }
}

/// Whether the blend `out` of the picked `wedges` of `body` touches itself in a point at an end of one,
/// where `body` did not: its fans of faces there, joined by the edge before, are more
/// ([`WedgeWhy::EndsAtAPoint`]).
///
/// # Errors
///
/// A spent budget and a stop.
fn ends_at_a_point(
    (body, asks): (&Brep, &[BlendAsk]),
    wedges: &[(EdgeId, [Fin; 2])],
    out: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<InsertError>, InsertError> {
    let zone = body.resolution().zone().mm();
    let read = |b: &Brep, budget: &mut Budget| -> Result<Vec<(Point3, usize)>, InsertError> {
        // its tables, then the uses of every face, whose loops are paid for before they are counted
        stop.check()?;
        budget.charge((b.face_slots() + b.edge_slots() + b.vertex_slots()) as u64)?;
        for f in b.faces() {
            uses_paid::<InsertError>(f, budget, stop)?;
        }
        Ok(scx_check::pinched(b)
            .into_iter()
            .filter_map(|p| Some((b.vertex(p.vertex)?.point(), p.pieces)))
            .collect())
    };
    let now = read(out, budget)?;
    if now.is_empty() {
        return Ok(None);
    }
    let was = read(body, budget)?;
    let pieces = |of: &[(Point3, usize)], at: Point3| {
        let there = of.iter().filter(|(p, _)| p.distance(at) <= zone);
        there.map(|p| p.1).max().unwrap_or(1)
    };
    let asked: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let mut first: Option<(EdgeId, [Fin; 2])> = None;
    for &(edge, uses) in wedges {
        let mut add = Vec::new();
        for v in body
            .edge(edge)
            .into_iter()
            .flat_map(|e| [e.start(), e.end()])
        {
            stop.check()?;
            budget.charge((now.len() + was.len()) as u64)?;
            if pieces(&now, v.point()) <= pieces(&was, v.point()) {
                continue;
            }
            for e in v.edges() {
                budget.charge(1 + e.fins().len() as u64)?;
            }
            first.get_or_insert((edge, uses));
            add.extend(v.edges().map(Edge::id).filter(|e| {
                !asked.contains(e)
                    && (body.edge(*e))
                        .is_some_and(|e| uses.iter().all(|u| e.fins().any(|f| f.face == u.face)))
            }));
        }
        if !add.is_empty() {
            add.sort_unstable();
            add.dedup();
            let why = WedgeWhy::EndsAtAPoint { uses, add };
            return Ok(Some(InsertError::Wedge { edge, why }));
        }
    }
    Ok(first.map(|(edge, uses)| {
        let add = Vec::new();
        let why = WedgeWhy::EndsAtAPoint { uses, add };
        InsertError::Wedge { edge, why }
    }))
}

/// The uses of the face `f`, paid for: its loops before they are counted, then the uses in them.
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn uses_paid<E: From<Exhausted> + From<Stopped>>(
    f: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), E> {
    for loops in f.record().loops.chunks(BLOCK) {
        stop.check()?;
        budget.charge(loops.len() as u64)?;
        budget.charge(loops.iter().map(|l| l.uses.len()).sum::<usize>() as u64)?;
    }
    Ok(())
}

/// What a blend too large for the faces beside a picked wedge comes down to, where `e` is the refusal of
/// the trim that cuts such a blend: it takes no body with two vertices in one place, as the split leaves
/// them.
fn past_its_faces(asks: &[BlendAsk], on: &Parted, e: &InsertError) -> Option<Past> {
    let InsertError::Crease {
        cause:
            crate::CreaseError::Boolean(scx_boolean::BooleanError::Refused(
                scx_boolean::BooleanRefusal::VerticesWithinCoincidence { vertices, .. },
            )),
        ..
    } = e
    else {
        return None;
    };
    let [a, b] = vertices.map(|v| crate::made_corner::source(&on.split.changes, v));
    if a != b {
        return None;
    }
    // what is held of each wedge's size, as a share of it, the wedge held least first
    let mut held: Vec<(f64, usize, EdgeId, [Fin; 2])> = Vec::new();
    for (i, ask) in on.asks.iter().enumerate() {
        for e in &ask.edges {
            if let Some(uses) = on.uses.get(e) {
                held.push((share(&on.split.body, *e, ask).unwrap_or(1.0), i, *e, *uses));
            }
        }
    }
    held.sort_by(|a, b| a.0.total_cmp(&b.0));
    let &(least, ask, edge, uses) = held.first()?;
    let edge = on.edge(edge);
    let mut less = asks.to_vec();
    let mut brought: BTreeSet<usize> = BTreeSet::new();
    for &(k, i, ..) in held.iter().filter(|h| h.0 < 1.0) {
        // the least share of an ask of several wedges comes first
        if brought.insert(i) {
            let ask = less.get_mut(i)?;
            if let Some(size) = crate::corner::size_at(&ask.size, ask.size.scale().mm() * k) {
                ask.size = size;
            }
        }
    }
    let to = less.get(ask).map(|a| a.size.scale());
    let less = to
        .filter(|_| least > 0.0 && least < 1.0)
        .map(|to| (less, to));
    Some(Past { edge, uses, less })
}

/// How much of `ask`'s size the faces beside its edge `e` hold at the edge's ends, as a share of it: how
/// far the straight edge beside it runs from `e` on each, against the size's setback there. `None` where
/// that is not read: a law, an edge that is no line.
fn share(body: &Brep, e: EdgeId, ask: &BlendAsk) -> Option<f64> {
    let edge = body.edge(e)?;
    let faces: Vec<_> = edge.fins().map(|f| f.face).collect();
    let &[f, g] = faces.as_slice() else {
        return None;
    };
    let mut least = f64::INFINITY;
    for v in edge.ends() {
        let into = |f| crate::corner::into_face(body, f, e, v).ok();
        let into = [into(f)?, into(g)?];
        let wedge = scx_num::fmath::acos(into[0].dot(into[1]).clamp(-1.0, 1.0));
        let at = ask.size.at_wedge(e, [f, g], wedge, ask.section).ok()?;
        for ((f, into), setback) in [f, g].into_iter().zip(into).zip(at.setbacks) {
            let side = body.edge(crate::corner::beside(body, f, e, v).ok()?)?;
            if !matches!(
                side.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) {
                return None;
            }
            let far = if side.start().id() == v {
                side.end()
            } else {
                side.start()
            };
            let room = (far.point() - body.vertex(v)?.point()).dot(into);
            least = least.min(room / setback);
        }
    }
    least.is_finite().then_some(least)
}

/// The asks of each pass.
type Passes = Vec<Vec<BlendAsk>>;

/// The passes for chamfers of straight edges that leave one vertex the same way: wedges the body touches
/// itself between, which at that end stand on one another's faces (two pockets that touch, at their
/// floors). Each is an ordinary end once the other is cut. Every asked edge that shares a corner with one
/// of them is in its pass, and what shares none is in the first. `None` where no two leave a vertex so,
/// another asked edge ends there too, or they share a corner elsewhere. The reading is paid for and noted
/// in the scratch, whatever it finds.
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn passes(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Passes>, InsertError> {
    let flat = |a: &BlendAsk| a.section == Section::Chord && !matches!(a.size, Size::Law(_));
    let count = asks.iter().map(|a| a.edges.len()).sum::<usize>();
    if count < 2 || !asks.iter().any(flat) {
        return Ok(None);
    }
    paid(cx, |budget, stop| {
        // the asked edges at each vertex, and whether each is a chord or a chamfer
        let mut at: BTreeMap<VertexId, BTreeMap<EdgeId, bool>> = BTreeMap::new();
        for a in asks {
            stop.check()?;
            budget.charge(1)?;
            for edges in a.edges.chunks(BLOCK) {
                stop.check()?;
                budget.charge(edges.len() as u64)?;
                for &e in edges {
                    for v in body.edge(e).into_iter().flat_map(Edge::ends) {
                        *at.entry(v).or_default().entry(e).or_insert(true) &= flat(a);
                    }
                }
            }
        }
        let (mut apart, mut joined) = (Vec::new(), Vec::new());
        for (v, on) in at {
            let same = same_way(body, v, &on, budget, stop)?;
            let on: Vec<EdgeId> = on.into_keys().collect();
            if same { &mut apart } else { &mut joined }.push(on);
        }
        if apart.is_empty() {
            return Ok(None);
        }
        in_passes(asks, &apart, &joined, budget, stop)
    })
}

/// Whether two asked edges or more, all chords or chamfers of straight edges, leave the vertex `v` the
/// same way. Every edge is paid for as it is read.
///
/// # Errors
///
/// A spent budget and a stop.
fn same_way(
    body: &Brep,
    v: VertexId,
    on: &BTreeMap<EdgeId, bool>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let away = |e: EdgeId| {
        let e = body.edge(e)?;
        let EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } = e.shape()
        else {
            return None;
        };
        let [a, b] = [e.start(), e.end()];
        let far = if a.id() == v { b } else { a };
        let way = (far.point() - body.vertex(v)?.point()).normalized()?;
        Some(way.as_vec())
    };
    let mut same = on.len() > 1;
    let mut first = None;
    for (&e, &flat) in on {
        pay(budget, stop, 1)?;
        if same {
            same = flat
                && away(e).is_some_and(|w| {
                    let first = *first.get_or_insert(w);
                    w.dot(first) > 0.0 && w.cross(first).length() < ALONG
                });
        }
    }
    Ok(same)
}

/// `asks` in passes, no two edges of one of `apart` in one pass, those linked by `joined` in one. Each of
/// both is the asked edges that meet at a vertex.
///
/// One group of `n` edges can take `n` passes: the free numbers of a group are counted up once, and every
/// edge asked is put in its pass once, each step paid for before it is made.
///
/// # Errors
///
/// A spent budget and a stop.
fn in_passes(
    asks: &[BlendAsk],
    apart: &[Vec<EdgeId>],
    joined: &[Vec<EdgeId>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Passes>, InsertError> {
    let mut links = Sets::default();
    for on in joined {
        for pair in on.windows(2) {
            pay(budget, stop, 1)?;
            if let [a, b] = pair {
                links.join(*a, *b);
            }
        }
    }
    let mut pass: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut last = 0;
    for on in apart {
        // the numbers the group's edges have from the groups before, and those that have none yet
        let (mut taken, mut fresh) = (BTreeSet::new(), BTreeSet::new());
        for &e in on {
            pay(budget, stop, 1)?;
            let root = links.root(e);
            let alone = match pass.get(&root) {
                Some(&k) => taken.insert(k),
                None => fresh.insert(root),
            };
            if !alone {
                return Ok(None);
            }
        }
        // `next` passes each number taken once
        let mut next = 0;
        for root in fresh {
            pay(budget, stop, 1)?;
            while taken.remove(&next) {
                next += 1;
            }
            pass.insert(root, next);
            last = last.max(next);
            next += 1;
        }
    }
    let mut turns: Passes = vec![Vec::new(); last + 1];
    for a in asks {
        pay(budget, stop, 1)?;
        let mut own: BTreeMap<usize, Vec<EdgeId>> = BTreeMap::new();
        for &e in &a.edges {
            pay(budget, stop, 1)?;
            let k = pass.get(&links.root(e)).copied().unwrap_or(0);
            own.entry(k).or_default().push(e);
        }
        for (k, edges) in own {
            if let Some(turn) = turns.get_mut(k) {
                turn.push(BlendAsk {
                    edges,
                    size: a.size.clone(),
                    section: a.section,
                });
            }
        }
    }
    Ok(Some(turns))
}

/// `w`, said of a wedge's edge or its end that `out` no longer has, said of the edge or vertex given.
fn given(
    w: &mut Warning,
    out: &Brep,
    edge: impl Fn(EdgeId) -> EdgeId,
    vertex: impl Fn(VertexId) -> VertexId,
) {
    match &mut w.entity {
        Entity::Edge(e) if out.edge(*e).is_none() => *e = edge(*e),
        Entity::Vertex(v) if out.vertex(*v).is_none() => *v = vertex(*v),
        _ => {}
    }
    if let WarningKind::BlendRanPastEnd { end, .. } | WarningKind::BlendStoppedAtEnd { end, .. } =
        &mut w.kind
    {
        *end = vertex(*end);
    }
    if let WarningKind::BlendLeftLand { between, .. } = &mut w.kind {
        *between = between.map(|e| if out.edge(e).is_none() { edge(e) } else { e });
    }
}

/// `list` of the ends of the request's blend, each picked wedge an edge of its own.
///
/// # Errors
///
/// [`InsertError::Wedge`]; `list`'s.
pub(crate) fn ends(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    list: impl FnOnce(
        &Brep,
        &[BlendAsk],
        &BlendOptions,
        &mut Cx<'_>,
    ) -> Result<Vec<BlendEnd>, InsertError>,
    cx: &mut Cx<'_>,
) -> Result<Vec<BlendEnd>, InsertError> {
    if !concerned(body, asks, opts) {
        return list(body, asks, opts, cx);
    }
    let mut left = cx.budget();
    let Some(on) = cx.metered(&mut left, |cx| parted(body, asks, opts, cx))? else {
        return cx.metered(&mut left, |cx| list(body, asks, &plain(opts), cx));
    };
    let mut ends = cx
        .metered(&mut left, |cx| list(&on.split.body, &on.asks, &on.opts, cx))
        .map_err(|e| crate::insert::picked_named(e, &on.back))?;
    for x in &mut ends {
        (x.edge, x.piece) = (on.edge(x.edge), on.edge(x.piece));
        x.vertex = crate::made_corner::source(&on.split.changes, x.vertex);
    }
    Ok(ends)
}

#[cfg(test)]
mod tests;
