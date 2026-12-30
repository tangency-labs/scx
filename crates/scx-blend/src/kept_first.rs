// Written for solidcorex. Apache-2.0.
//! Which rounds of a request of several edges keep an outer far edge of the face beside them (row
//! `PF7336`, Brett D123), decided once, on the body as picked, before anything is cut.
//!
//! A round wider than a face beside its edge keeps that face's far edge
//! ([`EdgeOverflow::KeepEdges`], [`crate::outline`]). Whether it does is read for each picked edge
//! exactly as for that edge picked alone ([`crate::outline::outer_kept`]), so the answer does not depend
//! on how many edges are picked or in which order; an edge picked in pieces is one edge before this
//! ([`crate::own_splits`]), and a far edge in pieces is one rim ([`crate::outline::foot_beside`]). The
//! pin keeps the edge only where one edge is picked (docs/12 `far-edge-kept-only-when-picked-alone`).
//! A wall's foot has its own rule, of rounds and chamfers (`insert::feet_in_turns`, row `PF7858`).
//!
//! **Given up** only where both cannot hold:
//! - the far edge is itself picked: its own round takes it away;
//! - a picked round that keeps no edge rolls over it: one and the same piece of that edge bounds the face
//!   the round runs off, runs side by side with it for a stretch, and is passed by it there, not only
//!   reached. That is told of parallel straight edges, the round's between planes ([`crate::side_by_side`]);
//!   where it is undecided the edge is not kept on a guess, and the round rolls past it, named as below,
//!   which does not show that the other round took the edge;
//! - at a face's concave corner the round there beside it keeps no far edge: the two are mitred, and a
//!   mitre of a kept and a rolled round is not built;
//! - a corner style, a setback or a swept turn is asked by name at the vertex where it meets another
//!   pick: kept rounds end there in a crease, which is not what was asked. Only the picks that end at
//!   that vertex give their edge up for it, and each is named; one elsewhere keeps its own.
//!
//! A round whose far edge is to be kept and cannot be built refuses the request, as alone, unless one of
//! these gives the edge up.
//!
//! **Built** by one Boolean difference per kept round, of its own region, each read on the body as
//! picked. Differences commute: where two regions meet at a convex corner or on a face they share, the
//! result is both rounds alone intersected, with a crease (rule B). At a face's concave corner both
//! rounds run on past the corner and what both take there goes too, which is their mitre: of the material
//! that corner stands on, not of a tongue or a solid beyond a gap that the two also reach. Told inside the
//! intersection of the two regions with the part: the pieces of it at the corner go, and one joined to
//! them only by material outside that intersection does not. The rest of
//! the request is blended on what is left ([`crate::insert::after_lead`]). Nothing is tried twice: a
//! kept round whose region does not finish refuses the request.
//!
//! **Named.** Keeping the edge is a preference: where no ball holds it, or it is given up unpicked, the
//! round rolls past it, alone and in a request alike, and its pick is named by a
//! [`NotHonoured::EdgeRolledPast`](scx_brep::op::NotHonoured::EdgeRolledPast) warning
//! ([`crate::outline::feet_passed`]).
//!
//! **Rolled past still**, and named: a round along a tangent chain of different curves (a plate's
//! rounded outline), row `PF7336`'s second slice.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, RegionId, VertexId};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::balance::{Share, on_balance};
use crate::crease::CreaseError;
use crate::earlier_cut::CutEdges;
use crate::insert::{Lead, Onward, after_lead};
use crate::on_edge::{Touch, face_edges, faces_of};
use crate::plan::Earlier;
use crate::side_by_side::{Shape, Shapes, Told};
use crate::{
    BlendAsk, BlendOptions, Blended, CornerChoice, EdgeOverflow, InsertError, MadeFace, Overflow,
    Plan, Size, TurnChoice,
};

/// A picked edge whose round is to keep a far edge, read as if picked alone.
struct Pick {
    edge: EdgeId,
    /// Its ask's place in the request.
    ask: usize,
    /// What it keeps; `None` once it gives the edge up ([`give_up`]).
    far: Option<Far>,
}

/// A far edge to be kept.
enum Far {
    /// The ball touching it.
    Kept(Box<Touch>),
    /// It cannot be kept, by the refusal of the round alone: the request's, unless the edge is given up.
    Refused {
        by: InsertError,
        /// The face the round runs off.
        off: FaceId,
        /// The edge, where it was read ([`crate::outline::foot_beside`]).
        edge: Option<EdgeId>,
    },
}

/// Pays for the lists this module walks: a unit of the budget and a look at the stop before each
/// [`BLOCK`] items are read, whatever the items turn out to be.
pub(crate) struct Walk<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The items paid for and not yet read.
    left: usize,
}

/// The items [`Walk`] reads for one unit.
const BLOCK: usize = 16;

impl<'a> Walk<'a> {
    pub(crate) const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            left: 0,
        }
    }

    /// One more item is about to be read.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(crate) fn step(&mut self) -> Result<(), InsertError> {
        if self.left == 0 {
            self.budget.charge(1)?;
            self.stop.check()?;
            self.left = BLOCK;
        }
        self.left -= 1;
        Ok(())
    }

    /// The budget and the stop, for a read between two steps that pays for itself.
    pub(crate) const fn parts(&mut self) -> (&mut Budget, &Stop) {
        (self.budget, self.stop)
    }

    /// `n` more.
    ///
    /// # Errors
    ///
    /// As [`Self::step`].
    pub(crate) fn steps(&mut self, n: usize) -> Result<(), InsertError> {
        (0..n).try_for_each(|_| self.step())
    }

    /// [`face_edges`], paid for before they are gathered.
    ///
    /// # Errors
    ///
    /// As [`Self::step`].
    fn face_edges(&mut self, body: &Brep, f: FaceId) -> Result<Vec<EdgeId>, InsertError> {
        for l in body.face(f).into_iter().flat_map(scx_brep::Face::loops) {
            self.steps(1 + l.uses().len())?;
        }
        Ok(face_edges(body, f))
    }
}

/// The picked edges of a request by the vertices they end at.
struct Corners {
    at: BTreeMap<VertexId, Vec<(EdgeId, usize)>>,
}

impl Corners {
    /// Of `edges`, each with its ask's place.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn of(
        body: &Brep,
        edges: impl Iterator<Item = (EdgeId, usize)>,
        walk: &mut Walk<'_>,
    ) -> Result<Self, InsertError> {
        let mut at: BTreeMap<VertexId, Vec<(EdgeId, usize)>> = BTreeMap::new();
        for (e, ask) in edges {
            walk.step()?;
            for v in ends_of(body, e) {
                at.entry(v).or_default().push((e, ask));
            }
        }
        Ok(Self { at })
    }

    /// The other edges that end where `e` does, each with its ask's place and the vertex. Both vertices
    /// of one that ends at both.
    fn beside(
        &self,
        body: &Brep,
        e: EdgeId,
    ) -> impl Iterator<Item = (EdgeId, usize, VertexId)> + '_ {
        ends_of(body, e).into_iter().flat_map(move |v| {
            let at = self.at.get(&v).map_or(&[][..], Vec::as_slice);
            at.iter()
                .filter(move |(x, _)| *x != e)
                .map(move |&(x, ask)| (x, ask, v))
        })
    }
}

/// The vertices `e` ends at, one where it is closed.
fn ends_of(body: &Brep, e: EdgeId) -> Vec<VertexId> {
    let mut ends = body.edge(e).map_or_else(Vec::new, |e| e.ends().to_vec());
    ends.dedup();
    ends
}

/// The rounds of a request that keep an outer far edge ([`judge`]).
struct Judged {
    kept: Vec<(EdgeId, usize, Box<Touch>)>,
    /// The whole request's plan.
    plan: Plan,
}

/// The blend of a request of several edges some of whose rounds keep an outer far edge: those cut
/// first, the rest on what they leave. `None` where none does. `feet` gives the picks that keep a wall's
/// foot apart from the others, read on `body` too. `short` has the edges a pass before cut short: which
/// far edge a round keeps does not hang on where it ends, the passes after do.
///
/// # Errors
///
/// [`judge`]'s and [`cut`]'s, and as the blend of the other picks refuses.
pub(crate) fn first(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    short: &CutEdges,
    cx: &mut Cx<'_>,
    feet: impl FnOnce(&mut Budget, &mut Cx<'_>) -> Result<Vec<BlendAsk>, InsertError>,
) -> Result<Option<Blended>, InsertError> {
    first_but(body, asks, &BTreeSet::new(), opts, short, cx, feet)
}

/// [`first`], the picks `on_feet` keeping none.
///
/// # Errors
///
/// As [`first`].
fn first_but(
    body: &Brep,
    asks: &[BlendAsk],
    on_feet: &BTreeSet<EdgeId>,
    opts: &BlendOptions,
    short: &CutEdges,
    cx: &mut Cx<'_>,
    feet: impl FnOnce(&mut Budget, &mut Cx<'_>) -> Result<Vec<BlendAsk>, InsertError>,
) -> Result<Option<Blended>, InsertError> {
    // the option of a request of several edges that asks to keep edges (`insert::ordinary`)
    if opts.edge_overflow != EdgeOverflow::KeepGrooveRim || body.resolution() != cx.doc.resolution()
    {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let judged = judge(body, asks, on_feet, opts, &mut budget, cx);
    let (of, feet) = match judged {
        Ok(Some(of)) => {
            let feet = feet(&mut budget, cx);
            (of, feet)
        }
        other => {
            cx.scratch.note_charged(budget.used());
            return other.map(|_| None);
        }
    };
    cx.scratch.note_charged(budget.used());
    let feet = feet?;
    let (read, noted) = (budget.used(), cx.scratch.charged());
    let first = cut(body, &of, &mut budget, cx);
    // what the steps inside noted themselves is counted once
    let inside = cx.scratch.charged().saturating_sub(noted);
    cx.scratch
        .note_charged((budget.used() - read).saturating_sub(inside));
    let first = first?;
    let read = budget.used();
    let rest = left_of(asks, &of, &mut Walk::new(&mut budget, cx.stop));
    cx.scratch.note_charged(budget.used() - read);
    let rest = rest?;
    let edges: Vec<EdgeId> = of.kept.iter().map(|(e, _, _)| *e).collect();
    let lead = Lead {
        first,
        edges,
        rest,
        carried: Vec::new(),
        waits: Vec::new(),
        swallowed: Vec::new(),
        onward: Onward::Whole(feet),
    };
    let past = BlendOptions {
        edge_overflow: EdgeOverflow::FeetDecided,
        ..opts.clone()
    };
    let faces = Earlier::default().cutting(short);
    // a round that runs past a face of what the kept ones left is too large for the body asked: that
    // refusal names faces only the first cut made, so it is sized on `body`
    let made = after_lead(
        body,
        &of.plan,
        asks,
        &past,
        lead,
        faces,
        &|e| e,
        &mut budget,
        cx,
    );
    match made {
        Err(e @ InsertError::Unrolled { .. }) => {
            Err(crate::insert::sized_by_faces(body, asks, &past, e, cx))
        }
        made => made.map(Some),
    }
}

/// The picks of `asks` that keep no far edge, each ask's place with its edges.
///
/// # Errors
///
/// A spent budget or a stop.
fn left_of(
    asks: &[BlendAsk],
    of: &Judged,
    walk: &mut Walk<'_>,
) -> Result<Vec<(usize, Vec<EdgeId>)>, InsertError> {
    walk.steps(of.kept.len())?;
    let kept: BTreeSet<EdgeId> = of.kept.iter().map(|(e, _, _)| *e).collect();
    let mut rest = Vec::new();
    for (i, a) in asks.iter().enumerate() {
        let mut left = Vec::new();
        for e in &a.edges {
            walk.step()?;
            if !kept.contains(e) {
                left.push(*e);
            }
        }
        if !left.is_empty() {
            rest.push((i, left));
        }
    }
    Ok(rest)
}

/// The blend of the picks `asks` on the part without the walls their blends end on
/// ([`crate::round_into_wall`]), where a round that ends on a wall is first read; `None` where none
/// keeps an outer far edge there. Those that keep a wall's foot were decided on the whole part, and the
/// picks `on_feet` ([`past_feet`]), beside a foot there that may be an outer edge here, are not read.
/// Nothing is where the request owes no far edge ([`EdgeOverflow::NoFarEdge`], a full round's).
///
/// # Errors
///
/// As [`first`].
pub(crate) fn without_walls(
    body: &Brep,
    asks: &[BlendAsk],
    on_feet: &BTreeSet<EdgeId>,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if opts.edge_overflow != EdgeOverflow::FeetDecided {
        return Ok(None);
    }
    let keep = BlendOptions {
        edge_overflow: EdgeOverflow::KeepGrooveRim,
        ..opts.clone()
    };
    first_but(body, asks, on_feet, &keep, CutEdges::none(), cx, |_, _| {
        Ok(Vec::new())
    })
}

/// The edges of `asks` whose rounds come past a wall's foot on `body`.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF7336: [`crate::outline::foot_beside`] per picked round
pub(crate) fn past_feet(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<EdgeId>, InsertError> {
    let mut on = BTreeSet::new();
    for ask in asks {
        if !matches!((&ask.size, ask.section), (Size::Radius(_), Section::Circle)) {
            continue;
        }
        Walk::new(budget, stop).steps(ask.edges.len())?;
        for &e in &ask.edges {
            let far = crate::outline::foot_beside(body, ask, (e, &[]), budget, stop)?;
            if far.is_some_and(|far| !far.outer) {
                on.insert(e);
            }
        }
    }
    Ok(on)
}

/// Whether one of `picks`, each an ask with an edge of `body`, is a round that comes past an outer far edge
/// of a flat face beside it, none `on_feet` read. Every pick is paid for, read or not.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF7336: [`crate::outline::foot_beside`] per picked round, up to the first that is one
pub(crate) fn any_past_outer<'a>(
    body: &Brep,
    picks: impl Iterator<Item = (&'a BlendAsk, EdgeId)>,
    on_feet: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let mut walk = Walk::new(budget, stop);
    for (ask, e) in picks {
        walk.step()?;
        let rolls = matches!((&ask.size, ask.section), (Size::Radius(_), Section::Circle));
        if !rolls || on_feet.contains(&e) {
            continue;
        }
        let far = crate::outline::foot_beside(body, ask, (e, &[]), walk.budget, stop)?;
        if far.is_some_and(|far| far.outer && !far.slanted) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The edges each of `picked` has become (`now`), of those `on_feet`. Every pick and every edge is paid for,
/// where there are any on feet.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn feet_now<'a>(
    picked: impl Iterator<Item = (EdgeId, &'a [EdgeId])>,
    on_feet: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<EdgeId>, InsertError> {
    let mut walk = Walk::new(budget, stop);
    let mut out = BTreeSet::new();
    if on_feet.is_empty() {
        return Ok(out);
    }
    for (e, now) in picked {
        walk.step()?;
        if on_feet.contains(&e) {
            walk.steps(now.len())?;
            out.extend(now);
        }
    }
    Ok(out)
}

/// Whether a straight edge `e` between a plane and a cylinder may pass a far edge of the cylinder's
/// face: another edge of that face runs along it. [`crate::outline::foot_beside`] reads planes only
/// beside a straight edge; the outline reads both.
fn beside_cylinder(
    body: &Brep,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let line = |x: EdgeId| {
        let ed = body.edge(x)?;
        let EdgeShape::Curve {
            curve: Curve::Line(l),
            ..
        } = ed.shape()
        else {
            return None;
        };
        l.direction().normalized().map(|d| *d)
    };
    let Some(du) = line(e) else {
        return Ok(false);
    };
    for f in faces_of(body, e) {
        let cylinder = body
            .face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_)));
        if !cylinder {
            continue;
        }
        let mut walk = Walk::new(budget, stop);
        for x in walk.face_edges(body, f)? {
            walk.step()?;
            let along = line(x).is_some_and(|d| du.cross(d).length() <= crate::outline::DIR_TOL);
            if x != e && along {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether the corner of the picked edges `a` and `b` at `v` is asked by name to be other than the
/// crease or mitre two kept rounds end in.
fn styled(opts: &BlendOptions, (a, b): (EdgeId, EdgeId), v: VertexId) -> bool {
    opts.corner_style(v) != CornerChoice::Auto
        || opts.turn_at(&[a, b], v) == TurnChoice::Swept
        || opts.setbacks.iter().any(|s| {
            [a, b].contains(&s.edge) && s.vertex.is_none_or(|x| x == v) && s.distance.mm() > 0.0
        })
}

/// Whether the round of `ask` on `e` runs on smoothly at an end along another pick of its size: a
/// tangent chain, whose rounds roll past (row `PF7336`'s second slice).
///
/// # Errors
///
/// A spent budget or a stop.
fn in_chain(
    body: &Brep,
    (asks, corners): (&[BlendAsk], &Corners),
    (ask, e, r): (&BlendAsk, EdgeId, Length),
    walk: &mut Walk<'_>,
) -> Result<bool, InsertError> {
    for (x, of, v) in corners.beside(body, e) {
        walk.step()?;
        let alike = (asks.get(of)).is_some_and(|a| a.size == ask.size && a.section == ask.section);
        // unread: the plan of the whole request tells ([`judge`])
        if alike && crate::chain::rolls_on(body, e, x, v, Some(r)).unwrap_or(false) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The pieces of the far edge `far` is of, along the picked edge `e`: of one in pieces `far` names any, which
/// may stand beside another stretch of the pick's line (a strip notched across its middle). Of an edge
/// not read, those of the face run off that are straight and parallel to a straight `e`. An edge of which that
/// is undecided ([`Told::Undecided`]) is among them: the far edge is not kept over a pick or a round that
/// may be on it.
///
/// # Errors
///
/// A spent budget or a stop.
fn far_pieces(
    body: &Brep,
    e: EdgeId,
    far: &Far,
    tol: f64,
    shapes: &mut Shapes,
    walk: &mut Walk<'_>,
) -> Result<Vec<EdgeId>, InsertError> {
    let (off, on) = match far {
        Far::Kept(t) => (t.off, Some(t.far)),
        Far::Refused { off, edge, .. } => (*off, *edge),
    };
    let mut pieces = Vec::new();
    for x in walk.face_edges(body, off)? {
        walk.step()?;
        let of_it = match on {
            Some(far) => shapes.piece_of(body, [x, far], walk)?,
            None if x == e => Told::No,
            None => shapes.along(body, [x, e], walk)?,
        };
        if of_it != Told::No && of_it.and(shapes.abreast(body, [e, x], tol, walk)?) != Told::No {
            pieces.push(x);
        }
    }
    if pieces.is_empty() {
        pieces.extend(on);
    }
    Ok(pieces)
}

/// Whether `a` and `b`, which share the vertex `v`, meet there at a concave corner of a face both run
/// along: `a` carried on past it runs into the part.
///
/// # Errors
///
/// A spent budget or a stop.
fn concave_corner(
    body: &Brep,
    (a, b): (EdgeId, EdgeId),
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let (Some(ea), Some(at)) = (body.edge(a), body.vertex(v)) else {
        return Ok(false);
    };
    let (s, t) = (ea.start(), ea.end());
    let out = if s.id() == v {
        s.point() - t.point()
    } else {
        t.point() - s.point()
    };
    let (fa, fb) = (faces_of(body, a), faces_of(body, b));
    let Some(on) = fa.iter().find(|f| fb.contains(f)) else {
        return Ok(false);
    };
    let Some(wall) = fb.iter().find(|f| *f != on) else {
        return Ok(false);
    };
    let n = crate::on_edge::outward_at(body, *wall, at.point(), budget, stop)
        .map_err(InsertError::from)?;
    Ok(n.is_some_and(|n| n.dot(out) < 0.0))
}

/// The pick `edge` of `ask` read alone: the ball that keeps its far edge. A plan that refuses, or a
/// rail into the part, is no kept round, its refusal the passes' to give; the refusal of a round whose
/// far edge, `read`, is to be kept and cannot be is held until it is known whether the edge is given up
/// ([`give_up`]), naming the ask by its place in the request.
///
/// # Errors
///
/// A defect, a spent budget or a stop.
fn alone(
    body: &Brep,
    ask: &BlendAsk,
    (edge, place): (EdgeId, usize),
    read: Option<EdgeId>,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Far>, InsertError> {
    let own = [BlendAsk {
        edges: vec![edge],
        size: ask.size.clone(),
        section: ask.section,
    }];
    let alone = BlendOptions {
        edge_overflow: EdgeOverflow::KeepEdges,
        setbacks: Vec::new(),
        corner_at: Vec::new(),
        corner: CornerChoice::Auto,
        ..opts.clone()
    };
    let halts = |e: InsertError| match e.kind() {
        ErrorKind::Exhausted | ErrorKind::Cancelled | ErrorKind::Defect => {
            Err(crate::insert::asks_as_given(e, &[place]))
        }
        ErrorKind::Refused | ErrorKind::Unsupported => Ok(None),
    };
    let tolerance = cx.doc.resolution().approx();
    let earlier = Earlier::default();
    let plan = crate::insert::checked_plan(body, &own, &alone, earlier, tolerance, cx, budget);
    let plan = match plan {
        Ok(plan) => plan,
        Err(e) => return halts(e),
    };
    let off = plan.overflows().iter().find_map(|o| match *o {
        Overflow::Off { face, .. } => Some(face),
        _ => None,
    });
    let Some(off) = off else { return Ok(None) };
    if let Err(e) = crate::insert::into_material(body, &plan, &own, &alone, budget, cx) {
        return halts(e);
    }
    match crate::outline::outer_kept(body, &plan, &own, &alone, budget, cx) {
        Err(e) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) => {
            Ok(Some(Far::Refused {
                by: crate::insert::asks_as_given(e, &[place]),
                off,
                edge: read,
            }))
        }
        Err(e) => halts(e),
        Ok(Some(t)) => {
            crate::insert::plan_owes(&plan, cx);
            Ok(Some(Far::Kept(t)))
        }
        Ok(None) => Ok(None),
    }
}

/// Which rounds of the request keep an outer far edge (module docs), read on `body`. `None` where none
/// does.
///
/// # Errors
///
/// The refusal of a round whose far edge is to be kept and cannot be; the whole request's plan's; a
/// spent budget or a stop.
fn judge(
    body: &Brep,
    asks: &[BlendAsk],
    on_feet: &BTreeSet<EdgeId>,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Judged>, InsertError> {
    let tol = body.resolution().zone().mm();
    let stop = cx.stop;
    let mut walk = Walk::new(budget, stop);
    let mut asked: BTreeSet<EdgeId> = BTreeSet::new();
    for &e in asks.iter().flat_map(|a| &a.edges) {
        walk.step()?;
        asked.insert(e);
    }
    let each = (asks.iter().enumerate()).flat_map(|(i, a)| a.edges.iter().map(move |&e| (e, i)));
    let corners = Corners::of(body, each, &mut walk)?;
    let mut picks: Vec<Pick> = Vec::new();
    // perf: PF7336: [`crate::outline::foot_beside`] per picked round of a request of several, and one plan
    // of its own for each that passes an outer edge and is no chain's
    for (ask, a) in asks.iter().enumerate() {
        let (Size::Radius(r), Section::Circle) = (&a.size, a.section) else {
            continue;
        };
        for &edge in a.edges.iter().filter(|e| !on_feet.contains(e)) {
            let read = crate::outline::foot_beside(body, a, (edge, &[]), budget, stop)?;
            let may = match read {
                Some(far) => far.outer && !far.slanted,
                None => beside_cylinder(body, edge, budget, stop)?,
            };
            let of = (a, edge, *r);
            if !may || in_chain(body, (asks, &corners), of, &mut Walk::new(budget, stop))? {
                continue;
            }
            let read = read.map(|far| far.edge);
            let far = alone(body, a, (edge, ask), read, opts, budget, cx)?;
            if far.is_some() {
                picks.push(Pick { edge, ask, far });
            }
        }
    }
    if picks.is_empty() {
        return Ok(None);
    }
    // perf: PF7336: the whole request planned once more, for its chains and what else rolls over an edge,
    // only where a round keeps its far edge
    let tolerance = cx.doc.resolution().approx();
    let earlier = Earlier::default();
    let plan = crate::insert::checked_plan(body, asks, opts, earlier, tolerance, cx, budget);
    let plan = match plan {
        Ok(plan) => plan,
        Err(e) => {
            // with nothing kept, and nothing to say that the edge is given up, the round's own refusal
            let refuses = matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported);
            let none = !picks.iter().any(|p| matches!(p.far, Some(Far::Kept(_))));
            let own = picks.into_iter().find_map(|p| match p.far {
                Some(Far::Refused { by, .. }) if refuses && none => Some(by),
                _ => None,
            });
            return Err(own.unwrap_or(e));
        }
    };
    let runs = Run::all(&plan, asks, &mut Walk::new(budget, stop))?;
    give_up(
        body,
        &runs,
        (&asked, &corners, opts),
        &mut picks,
        tol,
        budget,
        stop,
    )?;
    let mut kept = Vec::with_capacity(picks.len());
    for p in picks {
        match p.far {
            Some(Far::Kept(t)) => kept.push((p.edge, p.ask, t)),
            // nothing takes the edge it was to keep
            Some(Far::Refused { by, .. }) => return Err(by),
            None => {}
        }
    }
    Ok((!kept.is_empty()).then_some(Judged { kept, plan }))
}

/// The edges of a chain of the whole request's plan and the faces its round is too wide for.
struct Run<'a> {
    edges: Vec<EdgeId>,
    off: Vec<FaceId>,
    ask: Option<&'a BlendAsk>,
}

impl<'a> Run<'a> {
    /// Every chain of `plan`.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn all(
        plan: &Plan,
        asks: &'a [BlendAsk],
        walk: &mut Walk<'_>,
    ) -> Result<Vec<Self>, InsertError> {
        let mut runs = Vec::with_capacity(plan.chains().len());
        for c in plan.chains() {
            let mut edges = Vec::new();
            for l in c.chain().links() {
                for e in l.pieces().iter() {
                    walk.step()?;
                    edges.push(e);
                }
            }
            runs.push(Run {
                edges,
                off: Vec::new(),
                ask: asks.get(c.ask()),
            });
        }
        for o in plan.overflows() {
            walk.step()?;
            if let Overflow::Off { chain, face, .. } = *o
                && let Some(run) = runs.get_mut(chain)
                && run.off.last() != Some(&face)
            {
                run.off.push(face);
            }
        }
        Ok(runs)
    }

    /// Whether the round of these edges, which runs off `face`, takes the edge `x`: a piece `x` that bounds
    /// that face, runs side by side with one of these edges and is passed by its round. Told of parallel
    /// straight edges between planes; undecided of others that may.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn takes(
        &self,
        body: &Brep,
        face: FaceId,
        x: EdgeId,
        tol: f64,
        shapes: &mut Shapes,
        walk: &mut Walk<'_>,
    ) -> Result<Told, InsertError> {
        if !faces_of(body, x).contains(&face) {
            return Ok(Told::No);
        }
        let mut told = Told::No;
        for &y in &self.edges {
            let beside = shapes.abreast(body, [x, y], tol, walk)?;
            if beside == Told::No {
                continue;
            }
            match beside.and(self.passes(body, [y, x], shapes, walk)?) {
                Told::Yes => return Ok(Told::Yes),
                Told::Undecided => told = Told::Undecided,
                Told::No => {}
            }
        }
        Ok(told)
    }

    /// Whether the round on its edge `y` comes past the edge `x`, and not only up to it.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn passes(
        &self,
        body: &Brep,
        [y, x]: [EdgeId; 2],
        shapes: &mut Shapes,
        walk: &mut Walk<'_>,
    ) -> Result<Told, InsertError> {
        let (Shape::Line(l, _), Shape::Line(m, _)) =
            (shapes.of(body, y, walk)?, shapes.of(body, x, walk)?)
        else {
            return Ok(Told::Undecided);
        };
        let past = (self.ask).and_then(|a| crate::outline::comes_past(body, a, (y, &l), &m));
        Ok(past.map_or(Told::Undecided, Told::of))
    }
}

/// What each pick's edge hangs on, read once ([`give_up`]).
#[derive(Default)]
struct HangsOn {
    /// The runs whose rounds take its far edge unless they keep an edge of their own, each as the picks
    /// on it.
    over: Vec<Vec<usize>>,
    /// The picks it is mitred with at a face's concave corner.
    with: Vec<usize>,
}

/// Drops the far edges of the rounds that give them up (module docs). Giving one up may give up
/// another, never bring one back, so the order of the picks is no matter.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF7336: per pick that passes an outer edge, the edges of the face it runs off, the runs off the faces
// beside its far edge, and the picks at its ends; then passes over those lists while one drops a round
fn give_up(
    body: &Brep,
    runs: &[Run<'_>],
    (asked, corners, opts): (&BTreeSet<EdgeId>, &Corners, &BlendOptions),
    picks: &mut [Pick],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let mut walk = Walk::new(budget, stop);
    walk.steps(picks.len())?;
    let place: BTreeMap<EdgeId, usize> =
        picks.iter().enumerate().map(|(i, p)| (p.edge, i)).collect();
    // the runs by the faces they run off, the picks on each, and the picks that run on smoothly along
    // another picked edge: a chain's
    let mut off: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    let mut on: Vec<Vec<usize>> = Vec::with_capacity(runs.len());
    let mut chained: BTreeSet<EdgeId> = BTreeSet::new();
    for (i, run) in runs.iter().enumerate() {
        let several = (run.edges.first()).is_some_and(|e| run.edges.iter().any(|x| x != e));
        let mut of = Vec::new();
        for e in &run.edges {
            walk.step()?;
            if several {
                chained.insert(*e);
            }
            of.extend(place.get(e));
        }
        on.push(of);
        for &f in &run.off {
            walk.step()?;
            off.entry(f).or_default().push(i);
        }
    }
    // a corner asked by name is looked up in these lists
    let named = opts.corner_at.len() + opts.edge_turns.len() + opts.setbacks.len();
    // each edge read once
    let mut shapes = Shapes::default();
    let mut hangs: Vec<HangsOn> = Vec::with_capacity(picks.len());
    for pick in picks.iter_mut() {
        let mut held = HangsOn::default();
        let e = pick.edge;
        let Some(read) = &pick.far else {
            hangs.push(held);
            continue;
        };
        let far = far_pieces(body, e, read, tol, &mut shapes, &mut walk)?;
        let mut gone = chained.contains(&e);
        for x in &far {
            walk.step()?;
            gone |= asked.contains(x);
        }
        for (o, _, v) in corners.beside(body, e) {
            if gone {
                break;
            }
            walk.steps(1 + named)?;
            gone = styled(opts, (e, o), v);
            if !gone && concave_corner(body, (e, o), v, walk.budget, stop)? {
                match place.get(&o) {
                    Some(&o) => held.with.push(o),
                    // that one keeps none
                    None => gone = true,
                }
            }
        }
        if gone {
            pick.far = None;
            hangs.push(held);
            continue;
        }
        for &x in &far {
            for f in faces_of(body, x) {
                for &i in off.get(&f).into_iter().flatten() {
                    walk.step()?;
                    let (Some(run), Some(of)) = (runs.get(i), on.get(i)) else {
                        continue;
                    };
                    match run.takes(body, f, x, tol, &mut shapes, &mut walk)? {
                        Told::No => {}
                        // undecided, the edge is not kept on a guess: it rolls past, and is named, unless
                        // that round keeps an edge itself
                        Told::Yes | Told::Undecided => {
                            walk.steps(of.len())?;
                            held.over.push(of.clone());
                        }
                    }
                }
            }
        }
        hangs.push(held);
    }
    loop {
        // each pass drops a round or is the last: as many passes as rounds at most
        walk.steps(1 + picks.len())?;
        let kept: Vec<bool> = picks.iter().map(|p| p.far.is_some()).collect();
        let keeps = |i: &usize| kept.get(*i).copied().unwrap_or(false);
        let mut dropped = false;
        for (p, held) in picks.iter_mut().zip(&hangs) {
            if p.far.is_none() {
                continue;
            }
            let mut gone = false;
            for run in &held.over {
                walk.steps(1 + run.len())?;
                gone |= !run.iter().any(keeps);
            }
            walk.steps(held.with.len())?;
            if gone || !held.with.iter().all(keeps) {
                p.far = None;
                dropped = true;
            }
        }
        if !dropped {
            return Ok(());
        }
    }
}

/// `a` with `b` by `op`, on what `budget` has left ([`crate::balance`]).
///
/// # Errors
///
/// The Boolean's by `refused`; a spent budget.
fn booled(
    (a, b, op): (&Brep, &Brep, BooleanOp),
    refused: &dyn Fn(CreaseError) -> InsertError,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_boolean::NoItems>, InsertError> {
    cx.stop.check()?;
    on_balance(
        budget,
        cx,
        |cx| boolean(a, b, op, cx),
        |r| r.as_ref().map_or(0, |d| d.report.work),
    )?
    .map_err(|e| refused(CreaseError::Boolean(e)))
}

/// What of `both`, taken past the corner at `at`, is of the corner's own material: all of it where the
/// stock of `body` it holds is one piece, else the pieces that stand at the corner, connected inside this
/// intersection. Another is no part of the mitre, a bridge outside the intersection or not.
///
/// # Errors
///
/// The Boolean's, or that no piece stands there, by `refused`; a spent budget or a stop.
// perf: PF7336: one Boolean more for each concave corner of two kept rounds
fn at_the_corner(
    body: &Brep,
    at: Point3,
    both: Brep,
    refused: &dyn Fn(CreaseError) -> InsertError,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Brep, InsertError> {
    let stock = booled((body, &both, BooleanOp::Intersect), refused, budget, cx)?.body;
    let tol = body.resolution().zone().mm();
    let mut walk = Walk::new(budget, cx.stop);
    let mut lumps: Vec<RegionId> = Vec::new();
    for lump in stock.lumps() {
        walk.step()?;
        lumps.push(lump);
    }
    let mut here = Vec::new();
    for &lump in &lumps {
        walk.step()?;
        let faces = (stock.region(lump).into_iter())
            .flat_map(scx_brep::Region::shells)
            .flat_map(scx_brep::Shell::faces);
        'lump: for (f, _) in faces {
            for l in f.loops() {
                for u in l.uses() {
                    walk.step()?;
                    let ends = [u.edge().start(), u.edge().end()];
                    if ends.iter().any(|v| (v.point() - at).length() <= tol) {
                        here.push(lump);
                        break 'lump;
                    }
                }
            }
        }
    }
    if here.is_empty() {
        return Err(refused(CreaseError::PastEnds));
    }
    if here.len() == lumps.len() {
        return Ok(both);
    }
    let (part, _) = stock
        .part(&here, cx.doc)
        .map_err(|_| refused(CreaseError::NoRound))?;
    Ok(part)
}

/// What both of two kept rounds take past the concave corner `v` they meet at: their strips carried on
/// past it, intersected, of the material the corner stands on ([`at_the_corner`]).
///
/// # Errors
///
/// [`InsertError::KeptEdge`] where it is not made; a spent budget or a stop.
fn past_corner(
    body: &Brep,
    v: VertexId,
    pair: [&Touch; 2],
    refused: &dyn Fn(CreaseError) -> InsertError,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(None);
    };
    let res = cx.doc.resolution();
    let wide = |t: &Touch| (t.f - t.p).length().max((t.q - t.p).length());
    let dir = |t: &Touch| Vec3::from(t.sect.frame.z());
    let [a, b] = pair;
    // each strip as far as the other reaches across it
    let sine = dir(a).cross(dir(b)).length();
    let far = (wide(a) + wide(b)) / sine;
    if !far.is_finite() {
        return Ok(None);
    }
    let mut strips = Vec::with_capacity(2);
    for t in pair {
        let section =
            crate::on_edge::section_of(t, res).ok_or_else(|| refused(CreaseError::NoRound))?;
        let s = (at - t.sect.frame.origin()).dot(dir(t));
        // past the end `v` is, and back no farther than the edge runs
        let back = far.min(t.length);
        let (lo, hi) = if s > 0.5 * t.length {
            (s - back, s + far)
        } else {
            (s - far, s + back)
        };
        let span = Span {
            start: Length::from_mm(lo),
            end: Length::from_mm(hi),
        };
        cx.stop.check()?;
        // the maker charges the scratch itself
        let made = on_balance(
            budget,
            cx,
            |cx| extrude(&section, &t.sect.frame, span, cx),
            |_| 0,
        )?
        .map_err(|e| refused(CreaseError::Make(e)))?;
        strips.push(made.body);
    }
    let [x, y] = strips.as_slice() else {
        return Ok(None);
    };
    let both = booled((x, y, BooleanOp::Intersect), refused, budget, cx)?.body;
    at_the_corner(body, at, both, refused, budget, cx).map(Some)
}

/// The concave corners two of the kept rounds `edges` meet at, each as their places in it, in order.
///
/// # Errors
///
/// A spent budget or a stop.
fn concave_pairs(
    body: &Brep,
    edges: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(usize, usize, VertexId)>, InsertError> {
    let mut walk = Walk::new(budget, stop);
    let each = edges.iter().enumerate().map(|(i, &e)| (e, i));
    let corners = Corners::of(body, each, &mut walk)?;
    let mut pairs = Vec::new();
    for (i, &e) in edges.iter().enumerate() {
        walk.step()?;
        for (o, j, v) in corners.beside(body, e) {
            walk.step()?;
            if i < j && concave_corner(body, (e, o), v, walk.budget, stop)? {
                pairs.push((i, j, v));
            }
        }
    }
    pairs.sort_unstable();
    Ok(pairs)
}

/// The kept rounds of `of` cut from `body`, each its own region, and what two of them take past a
/// concave corner.
///
/// # Errors
///
/// [`InsertError::KeptEdge`] where a region or its Boolean does not finish; a spent budget or a stop.
// All on `budget`: what one round's strip and Booleans spent, the next has not.
// perf: PF7336: one region and one Boolean for each kept round, as alone; at a concave corner two regions
// and three Booleans more
fn cut(
    body: &Brep,
    of: &Judged,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mut chains: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut walk = Walk::new(budget, cx.stop);
    for (i, c) in of.plan.chains().iter().enumerate() {
        for l in c.chain().links() {
            for e in l.pieces().iter() {
                walk.step()?;
                chains.entry(e).or_insert(i);
            }
        }
    }
    let chain_of = |e: EdgeId| chains.get(&e).copied().unwrap_or(0);
    let named = |e: EdgeId, err: InsertError| match err {
        InsertError::KeptEdge { cause, .. } => InsertError::KeptEdge {
            chain: chain_of(e),
            cause,
        },
        err => err,
    };
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    let mut made: Vec<MadeFace> = Vec::new();
    for (e, ask, t) in &of.kept {
        // the faces made so far are carried over each cut
        Walk::new(budget, cx.stop).steps(1 + made.len())?;
        let so_far = (&at, changes.as_ref());
        let cut = crate::outline::cut_out(body, so_far, t, Share::One, budget, cx);
        let (done, c, faces, _) =
            cut.map_err(|err| crate::insert::asks_as_given(named(*e, err), &[*ask]))?;
        crate::keep_features::carry_made(&mut made, &mut [], &c, &done);
        made.extend(faces.into_iter().map(|m| MadeFace {
            chain: chain_of(*e),
            ask: *ask,
            ..m
        }));
        changes = Some(match changes {
            None => c,
            Some(before) => before.then(c, &done, |o| o),
        });
        at = done;
    }
    let tol = cx.doc.resolution().approx().mm();
    let edges: Vec<EdgeId> = of.kept.iter().map(|(e, _, _)| *e).collect();
    for (i, j, v) in concave_pairs(body, &edges, budget, cx.stop)? {
        let (Some((e, _, t)), Some((_, _, u))) = (of.kept.get(i), of.kept.get(j)) else {
            continue;
        };
        let refused = |cause| InsertError::KeptEdge {
            chain: chain_of(*e),
            cause,
        };
        let Some(both) = past_corner(body, v, [t, u], &refused, budget, cx)? else {
            continue;
        };
        let mut walk = Walk::new(budget, cx.stop);
        walk.steps(1 + made.len() + both.faces().count())?;
        // each round's cylinder on the tool names its edge
        let table: Vec<(FaceId, EdgeId)> = both
            .faces()
            .filter_map(|f| {
                let of = |t: &Touch| {
                    crate::on_edge::is_round(t, f.surface(), tol).map(|_| (f.id(), t.edge))
                };
                of(t).or_else(|| of(u))
            })
            .collect();
        let done = booled((&at, &both, BooleanOp::Subtract), &refused, budget, cx)?;
        let (c, rounds) = crate::crease::own(done.changes, &table);
        crate::keep_features::carry_made(&mut made, &mut [], &c, &done.body);
        for f in rounds {
            if made.iter().any(|m| m.face == f) {
                continue;
            }
            let Some(surface) = done.body.face(f).map(scx_brep::Face::surface) else {
                continue;
            };
            let of = [t, u]
                .into_iter()
                .find(|t| crate::on_edge::is_round(t, surface, tol).is_some());
            if let Some(m) = of
                .and_then(|t| made.iter().find(|m| m.edge == t.edge))
                .cloned()
            {
                made.push(MadeFace { face: f, ..m });
            }
        }
        changes = Some(match changes {
            None => c,
            Some(before) => before.then(c, &done.body, |o| o),
        });
        at = done.body;
    }
    let report = crate::insert::reported(&at, budget.used());
    let changes = changes.unwrap_or_default();
    Ok(Blended::new(
        Done::new(at, changes, report),
        made,
        Vec::new(),
    ))
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    /// The outline through `points` extruded from `lo` to `hi` along the normal of `frame`.
    fn prism(points: &[[f64; 2]], frame: &Frame, [lo, hi]: [f64; 2]) -> Brep {
        let doc = Document::default();
        let at = |i: usize| {
            let [x, y] = points[i % points.len()];
            Point2::new(x, y)
        };
        let outline = (0..points.len()).map(|i| Segment::line(at(i), at(i + 1)));
        let region = Region::new(outline.collect(), Vec::new(), doc.resolution()).unwrap();
        let span = Span {
            start: Length::from_mm(lo),
            end: Length::from_mm(hi),
        };
        extrude(&region, frame, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    fn block([x, y, z]: [[f64; 2]; 3]) -> Brep {
        let outline = [[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]];
        prism(&outline, &Frame::WORLD, z)
    }

    fn with(a: &Brep, op: BooleanOp, b: &Brep) -> Brep {
        let doc = Document::default();
        boolean(a, b, op, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// The edge whose middle is at `p`.
    fn edge(body: &Brep, [x, y, z]: [f64; 3]) -> EdgeId {
        let p = Point3::new(x, y, z);
        body.edges()
            .find(|e| e.middle().is_some_and(|m| (m - p).length() < 1e-9))
            .unwrap()
            .id()
    }

    fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
        BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }
    }

    /// A bar 3 wide, 20 long and 40 high, its long edges along y.
    fn bar() -> Brep {
        block([[0.0, 3.0], [0.0, 20.0], [0.0, 40.0]])
    }

    /// A far edge in two pieces whose faces beyond differ: the bar's side is cut away below z = 35.5
    /// along the back half, and above z = 36.5 a rib leans out there. The round on the lower edge of
    /// what is left of the side runs off it and comes as far up as the far edge, but stands beside the
    /// piece the rib took over, and the piece the side still has it does not pass. Without the rib the one
    /// edge is the side's all along, and is taken.
    #[test]
    fn a_round_takes_the_piece_that_bounds_the_face_it_runs_off() {
        let below = block([[-1.0, 4.0], [10.0, 21.0], [-1.0, 35.5]]);
        let cut = with(&bar(), BooleanOp::Subtract, &below);
        // across y: (x, z) drawn on the plane y = 20, its normal -y
        let across = Frame::new(
            Point3::new(0.0, 20.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let rib = prism(
            &[[3.0, 36.5], [4.0, 36.5], [3.0, 40.0]],
            &across,
            [0.0, 10.0],
        );
        let ribbed = with(&cut, BooleanOp::Union, &rib);
        let tol = 1e-6;
        let takes = |body: &Brep, far: &[EdgeId], y: EdgeId| {
            let ask = round(vec![y], 4.6);
            let side = *(faces_of(body, y).iter())
                .find(|f| faces_of(body, far[0]).contains(f))
                .unwrap();
            let run = Run {
                edges: vec![y],
                off: vec![side],
                ask: Some(&ask),
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut walk = Walk::new(&mut budget, &stop);
            let mut shapes = Shapes::default();
            let mut of = |x: &EdgeId| {
                run.takes(body, side, *x, tol, &mut shapes, &mut walk)
                    .unwrap()
                    == Told::Yes
            };
            let beside = |x: &EdgeId| faces_of(body, *x).contains(&side);
            let taken = far.iter().any(&mut of);
            let passed = |x: &EdgeId| {
                let mut shapes = Shapes::default();
                shapes.abreast(body, [*x, y], tol, &mut walk).unwrap() == Told::Yes
                    && run.passes(body, [y, *x], &mut shapes, &mut walk).unwrap() == Told::Yes
            };
            let passed = far.iter().map(passed).collect::<Vec<_>>();
            (far.iter().map(beside).collect::<Vec<_>>(), passed, taken)
        };
        let y = edge(&ribbed, [3.0, 15.0, 35.5]);
        let far = [[3.0, 5.0, 40.0], [3.0, 15.0, 40.0]].map(|p| edge(&ribbed, p));
        // one piece bounds the side, the other is passed: neither is both
        assert_eq!(
            takes(&ribbed, &far, y),
            (vec![true, false], vec![false, true], false)
        );
        let (y, far) = (edge(&cut, [3.0, 15.0, 35.5]), edge(&cut, [3.0, 10.0, 40.0]));
        assert_eq!(takes(&cut, &[far], y), (vec![true], vec![true], true));
    }

    /// Arcs about one axis run side by side where they turn over the same part of it.
    #[test]
    fn arcs_are_abreast_where_their_turns_overlap() {
        let doc = Document::default();
        let o = Point2::new(0.0, 0.0);
        let (p, q) = (Point2::new(10.0, 0.0), Point2::new(-10.0, 0.0));
        let outline = vec![
            Segment::arc(o, p, q, Sense::Forward),
            Segment::arc(o, q, p, Sense::Forward),
        ];
        let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let span = Span {
            start: Length::from_mm(0.0),
            end: Length::from_mm(3.0),
        };
        let b = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let top = edge(&b, [0.0, 10.0, 3.0]);
        let under = edge(&b, [0.0, 10.0, 0.0]);
        let across = edge(&b, [0.0, -10.0, 0.0]);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut told = |y| {
            Shapes::default()
                .abreast(&b, [top, y], 1e-6, &mut Walk::new(&mut budget, &stop))
                .unwrap()
        };
        assert_eq!(told(under), Told::Yes);
        assert_eq!(told(across), Told::No);
    }

    /// [`give_up`] of one pick whose edge cannot be kept, `asked` picked in all.
    fn stands(body: &Brep, e: EdgeId, far: EdgeId, asked: &[EdgeId]) -> bool {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let off = *(faces_of(body, e).iter())
            .find(|f| faces_of(body, far).contains(f))
            .unwrap();
        let mut picks = [Pick {
            edge: e,
            ask: 0,
            far: Some(Far::Refused {
                by: InsertError::KeptEdge {
                    chain: 0,
                    cause: CreaseError::PastEnds,
                },
                off,
                edge: Some(far),
            }),
        }];
        let each = asked.iter().map(|&e| (e, 0));
        let corners = Corners::of(body, each, &mut Walk::new(&mut budget, &stop)).unwrap();
        let asked: BTreeSet<EdgeId> = asked.iter().copied().collect();
        let of = (&asked, &corners, &BlendOptions::default());
        give_up(body, &[], of, &mut picks, 1e-6, &mut budget, &stop).unwrap();
        picks[0].far.is_some()
    }

    /// The refusal of a far edge that cannot be kept stands unless that edge is taken: another pick
    /// on the same face is no reason to roll past.
    #[test]
    fn a_refusal_stands_beside_a_pick_elsewhere_on_the_face() {
        let b = bar();
        let [e, far] = [0.0, 3.0].map(|x| edge(&b, [x, 10.0, 40.0]));
        let end = edge(&b, [1.5, 0.0, 40.0]);
        assert!(stands(&b, e, far, &[e, end]));
        assert!(!stands(&b, e, far, &[e, far]));
    }

    /// The part without its walls is read for a far edge of ordinary picks, and not of a full round's, which
    /// owe none: nothing is read, so nothing is spent.
    #[test]
    fn a_full_round_owes_no_far_edge_without_its_walls_either() {
        let b = bar();
        let picks = [[0.0, 10.0, 40.0], [3.0, 10.0, 0.0]].map(|p| edge(&b, p));
        let asks = [round(picks.to_vec(), 5.0)];
        let run = |edge_overflow: EdgeOverflow| {
            let opts = BlendOptions {
                edge_overflow,
                ..BlendOptions::default()
            };
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let made =
                without_walls(&b, &asks, &BTreeSet::new(), &opts, &mut plain.cx(&doc)).unwrap();
            (made.map(|m| m.made.len()), plain.charged())
        };
        let (kept, spent) = run(EdgeOverflow::FeetDecided);
        assert_eq!(kept, Some(2));
        assert!(spent > 0);
        assert_eq!(run(EdgeOverflow::NoFarEdge), (None, 0));
    }

    /// A round prism of `n` sides: its uprights share no vertex, and none runs beside an edge of its top.
    fn many(n: u32) -> (Brep, Vec<EdgeId>, Vec<EdgeId>) {
        let points: Vec<[f64; 2]> = (0..n)
            .map(|i| {
                let t = core::f64::consts::TAU * f64::from(i) / f64::from(n);
                [
                    100.0 * scx_num::fmath::cos(t),
                    100.0 * scx_num::fmath::sin(t),
                ]
            })
            .collect();
        let b = prism(&points, &Frame::WORLD, [0.0, 3.0]);
        let at = |z: f64| -> Vec<EdgeId> {
            b.edges()
                .filter(|e| e.middle().is_some_and(|m| (m.z - z).abs() < 1e-9))
                .map(scx_brep::Edge::id)
                .collect()
        };
        let (ups, tops) = (at(1.5), at(3.0));
        (b, ups, tops)
    }

    /// `walk` on lists of 100 and 400 that hold no find: paid by the block as it goes, so linear; ended by a
    /// short grant where it runs out, and by a stop before it reads anything.
    fn paid(what: &str, walk: impl Fn(u32, &mut Budget, &Stop) -> Result<(), InsertError>) {
        let used = [100, 400].map(|n| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            walk(n, &mut budget, &stop).unwrap();
            assert!(
                budget.used() >= u64::from(n) / 16,
                "{what}: {}",
                budget.used()
            );
            let mut few = Budget::new(3);
            let spent = walk(n, &mut few, &stop).unwrap_err();
            assert_eq!(spent.kind(), ErrorKind::Exhausted, "{what}");
            assert_eq!(few.used(), 4, "{what}: it went on past its grant");
            stop.set();
            let mut free = Budget::unlimited();
            let ended = walk(n, &mut free, &stop).unwrap_err();
            assert_eq!(ended.kind(), ErrorKind::Cancelled, "{what}");
            assert_eq!(free.used(), 1, "{what}: it read on after the stop");
            budget.used()
        });
        assert!(used[1] <= 5 * used[0], "{what}: {used:?}");
    }

    #[test]
    fn a_walk_that_finds_nothing_is_paid_for_as_it_is_read() {
        let bodies = [100, 400].map(many);
        let of = |n: u32| &bodies[usize::from(n == 400)];
        paid("a face's edges", |n, budget, stop| {
            let (b, _, tops) = of(n);
            let top = *(faces_of(b, tops[0]).iter())
                .find(|f| faces_of(b, tops[1]).contains(f))
                .unwrap();
            Walk::new(budget, stop).face_edges(b, top).map(drop)
        });
        paid("a long run beside the far edge", |n, budget, stop| {
            let (b, ups, tops) = of(n);
            let side = faces_of(b, tops[0])[0];
            let run = Run {
                edges: ups.clone(),
                off: vec![side],
                ask: None,
            };
            let mut walk = Walk::new(budget, stop);
            let mut shapes = Shapes::default();
            assert_eq!(
                run.takes(b, side, tops[0], 1e-6, &mut shapes, &mut walk)?,
                Told::No
            );
            Ok(())
        });
        paid("picks with no corner between them", |n, budget, stop| {
            let (b, ups, _) = of(n);
            assert!(concave_pairs(b, ups, budget, stop)?.is_empty());
            Ok(())
        });
        paid("the picks left", |n, budget, stop| {
            let (b, ups, _) = of(n);
            let asks = [round(ups.clone(), 1.0)];
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let earlier = Earlier::default();
            let plan = crate::insert::checked_plan(
                b,
                &asks,
                &BlendOptions::default(),
                earlier,
                doc.resolution().approx(),
                &plain.cx(&doc),
                &mut Budget::unlimited(),
            )?;
            let kept = Vec::new();
            let left = left_of(&asks, &Judged { kept, plan }, &mut Walk::new(budget, stop))?;
            assert_eq!(left[0].1.len(), n as usize);
            Ok(())
        });
        paid("what a pick hangs on", |n, budget, stop| {
            let (b, ups, tops) = of(n);
            let asked: BTreeSet<EdgeId> = ups.iter().copied().collect();
            let corners = Corners::of(
                b,
                ups.iter().map(|&e| (e, 0)),
                &mut Walk::new(&mut Budget::unlimited(), &Stop::new()),
            )?;
            let runs = [Run {
                edges: ups.clone(),
                off: faces_of(b, tops[0]),
                ask: None,
            }];
            let opts = BlendOptions::default();
            give_up(
                b,
                &runs,
                (&asked, &corners, &opts),
                &mut [],
                1e-6,
                budget,
                stop,
            )
        });
    }

    /// A corner asked by name gives up the edges of the picks that meet at it, and of no other: a setback, a
    /// swept turn or a style at the outside corner of an L-shaped plate, with a third pick across the plate.
    #[test]
    fn a_named_corner_gives_up_the_edges_that_meet_there_alone() {
        let whole = block([[0.0, 40.0], [0.0, 40.0], [0.0, 3.0]]);
        let quarter = block([[20.0, 41.0], [20.0, 41.0], [-1.0, 4.0]]);
        let b = with(&whole, BooleanOp::Subtract, &quarter);
        let picks = [[20.0, 0.0, 3.0], [0.0, 20.0, 3.0], [30.0, 20.0, 3.0]].map(|p| edge(&b, p));
        let [front, left, far] = picks;
        let asks = [round(picks.to_vec(), 5.0)];
        let shared = |a: EdgeId, b_: EdgeId| {
            ends_of(&b, a)
                .into_iter()
                .find(|v| ends_of(&b, b_).contains(v))
        };
        let v = shared(front, left).unwrap();
        assert!(shared(front, far).is_none() && shared(left, far).is_none());
        let kept = |opts: BlendOptions| -> Vec<EdgeId> {
            let opts = BlendOptions {
                edge_overflow: EdgeOverflow::KeepGrooveRim,
                ..opts
            };
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let mut cx = plain.cx(&doc);
            judge(
                &b,
                &asks,
                &BTreeSet::new(),
                &opts,
                &mut Budget::unlimited(),
                &mut cx,
            )
            .unwrap()
            .map_or_else(Vec::new, |of| of.kept.iter().map(|k| k.0).collect())
        };
        assert_eq!(kept(BlendOptions::default()), picks);
        let setback = |vertex| BlendOptions {
            setbacks: vec![crate::SetBack {
                edge: front,
                vertex: Some(vertex),
                distance: Length::from_mm(6.0),
            }],
            ..BlendOptions::default()
        };
        assert_eq!(kept(setback(v)), [far]);
        // at its other end, where no pick meets it, it asks for no corner
        let other = ends_of(&b, front).into_iter().find(|x| *x != v).unwrap();
        assert_eq!(kept(setback(other)), picks);
        let mut turn = crate::EdgeTurn::new(left, TurnChoice::Swept, 0);
        turn.vertex = Some(v);
        assert_eq!(
            kept(BlendOptions {
                edge_turns: vec![turn],
                ..BlendOptions::default()
            }),
            [far]
        );
    }

    /// The mitre past an inside corner: its strips and its Booleans are on the one balance, which ends it
    /// wherever it runs out, and a stop ends it before the first.
    #[test]
    fn the_mitre_is_made_on_what_the_budget_has_left() {
        let whole = block([[0.0, 40.0], [0.0, 40.0], [0.0, 3.0]]);
        let quarter = block([[20.0, 41.0], [20.0, 41.0], [-1.0, 4.0]]);
        let b = with(&whole, BooleanOp::Subtract, &quarter);
        let picks = [[30.0, 20.0, 3.0], [20.0, 30.0, 3.0]].map(|p| edge(&b, p));
        let asks = [round(picks.to_vec(), 5.0)];
        let opts = BlendOptions {
            edge_overflow: EdgeOverflow::KeepGrooveRim,
            ..BlendOptions::default()
        };
        let doc = Document::default();
        let of = judge(
            &b,
            &asks,
            &BTreeSet::new(),
            &opts,
            &mut Budget::unlimited(),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .unwrap();
        let v = ends_of(&b, picks[0])
            .into_iter()
            .find(|v| ends_of(&b, picks[1]).contains(v))
            .unwrap();
        let refused = |cause| InsertError::KeptEdge { chain: 0, cause };
        let run = |limit: u64, stop: &Stop| {
            let settings = Settings::new();
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let mut budget = Budget::new(limit);
            let pair = [&*of.kept[0].2, &*of.kept[1].2];
            let made = past_corner(&b, v, pair, &refused, &mut budget, &mut cx);
            (made.map(|m| m.is_some()), budget.used())
        };
        let stop = Stop::new();
        let (made, all) = run(u64::MAX, &stop);
        assert!(made.unwrap());
        for limit in [0, all / 4, all / 2, all - 1] {
            let (made, used) = run(limit, &stop);
            assert_eq!(made.unwrap_err().kind(), ErrorKind::Exhausted, "{limit}");
            assert!(used <= all, "{limit}: {used} of {all}");
        }
        assert!(run(all, &stop).0.unwrap());
        stop.set();
        let (made, used) = run(u64::MAX, &stop);
        assert_eq!(made.unwrap_err().kind(), ErrorKind::Cancelled);
        assert_eq!(used, 0);
    }

    /// Two rounds that keep their edges at the two ends of a trough, nothing in common: every strip and
    /// every Boolean is on the one balance, so what is enough for either alone ends both, and what they
    /// spent is reported.
    #[test]
    fn kept_rounds_apart_are_cut_on_one_balance() {
        let whole = block([[0.0, 40.0], [0.0, 20.0], [0.0, 40.0]]);
        let inside = block([[3.0, 37.0], [-1.0, 21.0], [5.0, 41.0]]);
        let b = with(&whole, BooleanOp::Subtract, &inside);
        let picks = [[0.0, 10.0, 40.0], [40.0, 10.0, 40.0]].map(|p| edge(&b, p));
        let asks = [round(picks.to_vec(), 4.6)];
        let opts = BlendOptions {
            edge_overflow: EdgeOverflow::KeepGrooveRim,
            ..BlendOptions::default()
        };
        let doc = Document::default();
        let judged = || {
            let mut own = PlainCx::new();
            let (mut budget, none) = (Budget::unlimited(), BTreeSet::new());
            judge(&b, &asks, &none, &opts, &mut budget, &mut own.cx(&doc))
                .unwrap()
                .unwrap()
        };
        let run = |of: &Judged, limit: u64| {
            let (settings, stop) = (Settings::new(), Stop::new());
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut budget = Budget::new(limit);
            let made = cut(&b, of, &mut budget, &mut cx).map(|_| ());
            // nothing is left in no report, and nothing is noted that is not on the balance
            assert_eq!(scratch.unreported(), 0, "{limit}");
            assert!(scratch.charged() <= budget.used(), "{limit}");
            (made, budget.used())
        };
        let of = judged();
        assert_eq!(of.kept.len(), 2);
        let alone = [0, 1].map(|i| {
            let mut one = judged();
            let kept = one.kept.swap_remove(i);
            one.kept = vec![kept];
            let (made, used) = run(&one, u64::MAX);
            made.unwrap();
            run(&one, used).0.unwrap();
            used
        });
        let enough = alone[0].max(alone[1]);
        let (made, all) = run(&of, u64::MAX);
        made.unwrap();
        assert!(
            all > enough && all > alone[0] + alone[1] / 2,
            "{all} of {alone:?}"
        );
        for limit in [enough, all / 4, all / 2, all - 1] {
            let (made, used) = run(&of, limit);
            assert_eq!(made.unwrap_err().kind(), ErrorKind::Exhausted, "{limit}");
            assert!(used <= all, "{limit}: {used} of {all}");
        }
        run(&of, all).0.unwrap();
        let opts = BlendOptions {
            edge_overflow: EdgeOverflow::KeepEdges,
            ..BlendOptions::default()
        };
        let made = crate::blend_with(&b, &asks, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
        assert!(
            made.done.report.work >= all,
            "{} of {all}",
            made.done.report.work
        );
    }

    /// The top of a strip with a far edge in two pieces, and beyond a neck a curved edge that crosses their
    /// line where three even samples of it stand. It is no piece of the far edge: a pick of it takes
    /// nothing away. The second piece is one, and a pick of it does.
    #[test]
    fn a_curve_that_crosses_the_far_line_is_no_piece_of_the_far_edge() {
        let doc = Document::default();
        let p = |[x, y]: [f64; 2]| Point2::new(x, y);
        // (20 + t, t (t - 1/3) (t - 2/3))
        let bend = [
            [20.0, 0.0],
            [20.0 + 1.0 / 3.0, 2.0 / 27.0],
            [20.0 + 2.0 / 3.0, -5.0 / 27.0],
            [21.0, 2.0 / 9.0],
        ]
        .map(p);
        let before = [
            [21.0, 8.0],
            [10.0, 8.0],
            [10.0, 3.0],
            [0.0, 3.0],
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 1.0],
            [6.0, 1.0],
            [6.0, 0.0],
            [10.0, 0.0],
            [10.0, -4.0],
            [20.0, -4.0],
        ]
        .map(p);
        let mut outline = vec![
            Segment::cubic(bend[0], bend[1], bend[2], bend[3]),
            Segment::line(bend[3], before[0]),
        ];
        outline.extend(before.windows(2).map(|w| Segment::line(w[0], w[1])));
        outline.push(Segment::line(before[11], bend[0]));
        let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let span = Span {
            start: Length::from_mm(0.0),
            end: Length::from_mm(40.0),
        };
        let b = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let e = edge(&b, [5.0, 3.0, 40.0]);
        let far = [[2.0, 0.0, 40.0], [8.0, 0.0, 40.0]].map(|p| edge(&b, p));
        let curved = b
            .edges()
            .find(|x| {
                let ends = [x.start().point(), x.end().point()];
                ends.iter()
                    .all(|p| p.x > 19.0 && p.z > 39.0 && p.y.abs() < 1.0)
            })
            .unwrap()
            .id();
        // the three samples all stand on it
        assert!(crate::outline::one_curve(&b, curved, far[0]));
        let top = *(faces_of(&b, e).iter())
            .find(|f| faces_of(&b, far[0]).contains(f))
            .unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let refused = || Far::Refused {
            by: InsertError::Full,
            off: top,
            edge: Some(far[0]),
        };
        let mut shapes = Shapes::default();
        {
            let mut walk = Walk::new(&mut budget, &stop);
            let mut told = |x| shapes.piece_of(&b, [x, far[0]], &mut walk).unwrap();
            assert_eq!(told(curved), Told::No);
            assert_eq!(told(far[1]), Told::Yes);
            assert_eq!(told(e), Told::No);
            let beside = shapes.abreast(&b, [e, curved], 1e-6, &mut walk).unwrap();
            assert_eq!(beside, Told::Undecided);
            let mut pieces = far_pieces(&b, e, &refused(), 1e-6, &mut shapes, &mut walk).unwrap();
            pieces.sort_unstable();
            let mut both = far.to_vec();
            both.sort_unstable();
            assert_eq!(pieces, both);
        }
        let mut keeps = |other: EdgeId| {
            let mut picks = vec![Pick {
                edge: e,
                ask: 0,
                far: Some(refused()),
            }];
            let asked = BTreeSet::from([e, other]);
            let each = [(e, 0), (other, 0)].into_iter();
            let corners = Corners::of(&b, each, &mut Walk::new(&mut budget, &stop)).unwrap();
            let opts = BlendOptions::default();
            let request = (&asked, &corners, &opts);
            give_up(&b, &[], request, &mut picks, 1e-6, &mut budget, &stop).unwrap();
            picks[0].far.is_some()
        };
        assert!(keeps(curved));
        assert!(!keeps(far[1]));
    }

    /// An edge's poles are paid for once, however often it is compared.
    #[test]
    fn a_curve_s_poles_are_read_once_and_paid_for() {
        let doc = Document::default();
        let poles: Vec<Point2> = (0..8_u32)
            .map(|i| Point2::new(f64::from(i), f64::from(i % 2)))
            .collect();
        let (first, last) = (poles[0], poles[7]);
        let corner = Point2::new(0.0, 9.0);
        let outline = vec![
            Segment::bezier(&poles).unwrap(),
            Segment::line(last, corner),
            Segment::line(corner, first),
        ];
        let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let span = Span {
            start: Length::from_mm(0.0),
            end: Length::from_mm(3.0),
        };
        let b = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let many = b
            .edges()
            .find(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve: Curve::Nurbs(n), .. }
                    if n.points().len() == 8)
            })
            .unwrap()
            .id();
        let stop = Stop::new();
        // on `kinds` new tables, `times` on each
        let read = |kinds: usize, times: usize, limit: u64| {
            let mut budget = Budget::new(limit);
            let mut walk = Walk::new(&mut budget, &stop);
            let made = (0..kinds).try_for_each(|_| {
                let mut shapes = Shapes::default();
                (0..times).try_for_each(|_| shapes.of(&b, many, &mut walk).map(|_| ()))
            });
            (made.map_err(|e| e.kind()), budget.used())
        };
        // 1 + 8 items, then one a look: 16 to a unit
        assert_eq!(read(16, 1, u64::MAX), (Ok(()), 9));
        assert_eq!(read(1, 104, u64::MAX), (Ok(()), 7));
        assert_eq!(read(16, 1, 8).0, Err(ErrorKind::Exhausted));
    }

    /// Which picks are on feet is paid for by the pick, hit or miss, on the caller's balance.
    #[test]
    fn picks_on_feet_are_looked_up_on_one_balance() {
        let b = bar();
        let e = edge(&b, [0.0, 10.0, 40.0]);
        let ask = round(vec![e], 1.0);
        let (none, on) = (BTreeSet::new(), BTreeSet::from([e]));
        let other = BTreeSet::from([edge(&b, [3.0, 10.0, 40.0])]);
        let stop = Stop::new();
        let hits = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let picks = (0..1600).map(|_| (&ask, e));
            let any = any_past_outer(&b, picks, &on, &mut budget, stop);
            (any.map_err(|e| e.kind()), budget.used())
        };
        assert_eq!(hits(u64::MAX, &stop), (Ok(false), 100));
        assert_eq!(hits(50, &stop).0, Err(ErrorKind::Exhausted));
        let now = [e; 16];
        let mut budget = Budget::unlimited();
        let picks = || (0..100).map(|_| (e, &now[..]));
        assert_eq!(feet_now(picks(), &on, &mut budget, &stop).unwrap(), on);
        assert_eq!(budget.used(), 107);
        assert_eq!(feet_now(picks(), &none, &mut budget, &stop).unwrap(), none);
        assert_eq!(budget.used(), 107);
        assert_eq!(feet_now(picks(), &other, &mut budget, &stop).unwrap(), none);
        assert_eq!(budget.used(), 114);
        stop.set();
        assert_eq!(hits(u64::MAX, &stop).0, Err(ErrorKind::Cancelled));
        assert!(feet_now(picks(), &on, &mut budget, &stop).is_err());
    }
}
