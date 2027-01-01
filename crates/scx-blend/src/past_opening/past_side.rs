// Written for solidcorex. Apache-2.0.
//! A round of a varying radius law whose rail runs past the far edge of a flat face it rolls on,
//! on a chain the crease trim does not take (row `PF10879`, the case lab's `variable_fillets`: a
//! plate's front top line and its two arcs, the law's middle radius wider than the top is deep).
//!
//! The ball of a law rolls on the planes of its two faces, carried on past their edges, and the
//! part's other faces cut the round. So the body is the one the round makes of the part with
//! the flat face carried on over the passed edge, cut again at the face past that edge. It is built
//! so, by the parent module's steps: a column stood on the face past the edge, filled with the
//! material behind the round's two faces (a concave round: behind either), the asks blended on the
//! filled part, and the column cut away again but for what the part had in it. Every edge passed
//! gets its column before the one blend. A constant round is cut the same way by the crease trim
//! ([`crate::crease`]), whose regions are of one size along each edge; it takes a law on a single
//! edge too, but not on the two or more links a law cuts its edge into at its breaks.
//!
//! **Decided from the geometry**, before anything is built ([`carried`]): on a chain of two links or
//! more (a law cut at its breaks among them) sized by a law that varies, a foot of the ball stands
//! past a flat face across a straight edge of the round's own flat face. Between two flat faces, or
//! a flat one and a cylinder square to it, a foot is at the law's setback from the edge, so no
//! trace is needed; beside another wall the rail is traced where it may come so far, and the
//! contact chosen as the pass's highest is proved to stand past the plane. That chooses the route
//! and sizes the column; it proves no global highest contact. A law with several peaks is read at
//! its stations and refined about the highest of each link, so a pass narrower than the stations
//! can be missed: the ordinary plan then answers as it did before this route. The result is held
//! apart from that: a blend that comes on a column's own face gives no body.
//! The feet are read and not the plan's overflows: where the rail is off
//! its face at the joint of two links, the plan reads no crossing. Not taken: feet past the near wall
//! of a hole or a notch, where most of the flat face goes on beyond it, or past the chain's own end
//! face up to that end, a plan with another chain's overflow, and a face passed that
//! another asked edge is on.
//!
//! **The column.** Along the passed edge it reaches from one side of the contacts past it to the
//! other. A side stands between the first contact short of the edge and the edge's own end,
//! halfway, or half the largest radius on where that is nearer. Where the contacts are past it up
//! to the chain's free end, the end face there is carried on with it and bounds the fill.
//!
//! **Flat faces written as nets** are read as the planes they are, and a pass on one, or past one,
//! by more than the resolution is refused: the column is of planes, and the law is placed on the
//! edges' own parameters, which putting the nets on their planes would change.
//!
//! **One column deep.** The blend on the filled part is told so ([`PastSide::Filled`]): where its
//! rail still passes an edge the column was too small, and it is refused.
//!
//! **Other blends.** The column stands higher and further out than the round, so another blend of
//! the call may add material in it, under a ledge behind the part. A piece of that which hangs
//! together with no fill is left out of the cut ([`short_of_others`]). A blend that comes on a fill
//! itself is one with it, and the pass is refused ([`reached`]).
//!
//! **Refused by name**: feet past a face along an arc of the chain, a pass on a net, a column too
//! small and a step that gives nothing ([`RollWhy::Partway`]). A step's defect is the answer, with
//! its cause ([`InsertError::OverOpening`]). The refusal of a law too
//! steep for a ball to roll is the blend's own.
//!
//! **Sampled: how wide.** The stations choose the column's extent, no part of the answer: where the
//! blend comes on one of the column's own faces, or beside it, no body is given.

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report, settle};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, KeptIndex, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Law;
use scx_surface::{Plane, Surface};

use super::past_face::contacts_along;
use super::{
    Columns, CutBlends, FIND, Meter, OUTSIDE, PastOpening, Quadric, Step, Support, alone,
    border_paid, columns, edge_middle, new_faces, short_of_others, support, then,
};
use crate::carry_on::{own, stops};
use crate::insert::{Blended, InsertError, MadeFace, OverOpeningWhy};
use crate::made_corner::MadeCorner;
use crate::plan::{Earlier, Overflow, Plan};
use crate::trace::At;
use crate::{
    Bend, BlendAsk, BlendOptions, EdgeLaw, PastSide, RollWhy, Size, TraceError, law_at_wedge,
};

/// The intervals an edge is read over for the column's extent.
const STATIONS: u32 = 64;

/// The sine between a cylinder's axis and a plane's normal under which its wall stands square on
/// the plane, for how far out feet are looked for.
const OFF_SQUARE: f64 = 1e-9;

/// The rounding of a foot at its setback from the edge, as a share of its coordinates.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// How far the column reaches past the contacts read, in largest radii of the law.
const PAST: f64 = 0.5;

/// How many contacts are read for one payment and one look at the stop. A pass over them pays one
/// a contact, for all it asks of it: its place over the edge and what is kept of those before.
const BLOCK: usize = 64;

/// One contact of a chain's rail on a flat face.
#[derive(Clone, Copy)]
struct Foot {
    at: Point3,
    /// The point of its link's edge it belongs to.
    from: Point3,
    /// The other face of its link.
    other: FaceId,
    /// Its link (its place in the list), its place on the link and how far to the stations beside
    /// it.
    link: usize,
    t: f64,
    step: f64,
    /// Whether its link is a straight edge.
    straight: bool,
    /// The free end of the chain it is at.
    end: Option<VertexId>,
}

/// An edge a rail passes, and where.
struct Pass {
    /// The face the round rolls on and the one past the edge.
    on: FaceId,
    past: FaceId,
    /// The frame on the face past the edge: z out of the part, x along the edge.
    frame: Frame,
    /// The column's extent along x.
    along: [f64; 2],
    /// The end faces it is bounded by.
    ends: Vec<FaceId>,
    /// The other faces of the round where it passes the edge.
    others: BTreeSet<FaceId>,
    /// The contacts past the edge.
    feet: Vec<Point3>,
    /// The highest of them over the face past the edge, and its height.
    top: (Point3, f64),
    /// Its link and its place there.
    at: (usize, f64),
}

/// Charges `work` and asks the stop.
fn pay(budget: &mut Budget, work: usize, cx: &Cx<'_>) -> Result<(), InsertError> {
    #[cfg(test)]
    tests::sets_the_stop(cx.stop);
    budget.charge(u64::try_from(work).unwrap_or(u64::MAX))?;
    cx.stop.check().map_err(|_| InsertError::Stopped)
}

/// The `faces` of an edge's uses, those past the second paid for one by one with `pay`: the first
/// two go with the edge.
fn uses_paid(
    faces: impl Iterator<Item = FaceId>,
    mut pay: impl FnMut() -> Result<(), InsertError>,
) -> Result<Vec<FaceId>, InsertError> {
    let mut out = Vec::new();
    for (k, f) in faces.enumerate() {
        if k >= 2 {
            pay()?;
        }
        out.push(f);
    }
    Ok(out)
}

/// The faces of `e`'s uses ([`uses_paid`]).
fn faces_beside(
    body: &Brep,
    e: EdgeId,
    pay: impl FnMut() -> Result<(), InsertError>,
) -> Result<Vec<FaceId>, InsertError> {
    let fins = body.edge(e).into_iter().flat_map(scx_brep::Edge::fins);
    uses_paid(fins.map(|f| f.face), pay)
}

/// The two faces of an edge of two uses, each of another face; `None` for any other edge.
fn pair_of(e: scx_brep::Edge<'_>) -> Option<[FaceId; 2]> {
    let mut fins = e.fins();
    match (fins.next(), fins.next(), fins.next()) {
        (Some(a), Some(b), None) if a.face != b.face => Some([a.face, b.face]),
        _ => None,
    }
}

/// The numbers a curve is held by, for what a read of it costs.
fn size_of(curve: &Curve) -> usize {
    match curve {
        Curve::Nurbs(n) => n.points().len(),
        _ => 1,
    }
}

/// The faces about a chain, each read once: its supports and the faces across an edge of those.
struct Flats {
    /// The faces of the chain's edges.
    supports: BTreeSet<FaceId>,
    /// The flat ones among all of them, each with its plane, and whether it is written as a net:
    /// those are read as planes and stay nets.
    planes: BTreeMap<FaceId, (Plane, bool)>,
    /// Whether any is such a net.
    nets: bool,
    /// The edges of each support to one other face, with that face.
    sides: BTreeMap<FaceId, Vec<(EdgeId, FaceId)>>,
}

impl Flats {
    // perf: PF10879: a law's chain walks the edges of each of its faces once, and recognises each
    // NURBS face about it once
    fn about(
        body: &Brep,
        edges: &[EdgeId],
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Self, InsertError> {
        let (mut supports, mut about) = (BTreeSet::new(), BTreeSet::new());
        for &e in edges {
            pay(budget, 1, cx)?;
            for f in faces_beside(body, e, || pay(budget, 1, cx))? {
                supports.insert(f);
                about.insert(f);
            }
        }
        let mut sides: BTreeMap<FaceId, Vec<(EdgeId, FaceId)>> = BTreeMap::new();
        for &f in &supports {
            for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                pay(budget, 1, cx)?;
                let e = u.edge().id();
                about.extend(faces_beside(body, e, || pay(budget, 1, cx))?);
                if let Some([a, b]) = pair_of(u.edge()) {
                    let past = if a == f { b } else { a };
                    sides.entry(f).or_default().push((e, past));
                }
            }
        }
        let tol = cx.doc.resolution().approx().mm();
        let (mut planes, mut nets) = (BTreeMap::new(), false);
        for f in about {
            pay(budget, 1, cx)?;
            match body.face(f).map(scx_brep::Face::surface) {
                Some(Surface::Plane(p)) => {
                    planes.insert(f, (*p, false));
                }
                Some(Surface::Nurbs(_)) => {
                    let plane = crate::flat::whole_plane(body, f, tol, budget, cx.stop)?;
                    nets |= plane.is_some();
                    planes.extend(plane.map(|(p, _)| (f, (p, true))));
                }
                _ => {}
            }
        }
        Ok(Self {
            supports,
            planes,
            nets,
            sides,
        })
    }

    /// The plane `f` is on: its own, or its net's.
    fn plane(&self, f: FaceId) -> Option<Plane> {
        self.planes.get(&f).map(|(p, _)| *p)
    }

    /// Whether `f` is such a net.
    fn is_net(&self, f: FaceId) -> bool {
        self.planes.get(&f).is_some_and(|(_, net)| *net)
    }
}

/// What the rails of an operation's chains pass ([`found`]).
struct Found {
    /// Each pass with its law's largest size and its chain's bend.
    passes: Vec<(Pass, f64, Bend)>,
    /// The first of them, as a refusal names it.
    first: Overflow,
    /// The edges of the chains that pass.
    own: BTreeSet<EdgeId>,
}

/// `asks` blended past the flat faces the law's rails pass (module docs).
/// `None` where the route does not apply.
///
/// # Errors
///
/// [`InsertError::Unrolled`] naming the face passed where a step gives nothing, or where the part
/// is one already filled ([`PastSide::Filled`]); [`InsertError::OverOpening`] with its cause where
/// a step fails with a defect; the budget's, a stop's and a defect of the blend on the filled
/// part.
pub(crate) fn carried(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    (opts, earlier): (&BlendOptions, Earlier<'_>),
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Step<Blended> {
    // the ends another pass's chamfer meets are of this body's vertices
    if !earlier.ends.is_empty() {
        return Ok(None);
    }
    let Some(Found { passes, first, own }) = found(body, plan, asks, cx, budget)? else {
        return Ok(None);
    };
    let refused = || InsertError::Unrolled {
        overflow: Box::new(first),
        why: RollWhy::Partway,
    };
    // on the filled part no edge is passed any more, unless the column was too small
    if opts.past_side == PastSide::Filled {
        return Err(refused());
    }
    // every box of the body is made on the first read of one
    pay(budget, body.faces().len() + body.edges().len(), cx)?;
    let Some(ext) = body.bounding_box() else {
        return Err(refused());
    };
    let near = ext.min().distance(ext.max()) * FIND;
    let mut plans = Vec::with_capacity(passes.len());
    for (p, reach, bend) in &passes {
        pay(budget, 1, cx)?;
        if p.along.iter().any(|x| x.is_nan()) {
            return Err(refused());
        }
        let Some(planned) = column_of(body, p, (*reach, near), *bend, cx, budget)? else {
            return Err(refused());
        };
        plans.push(planned);
    }
    let mark = cx.scratch.owed_mark();
    let wall = passes.first().map(|(p, ..)| p.past);
    let mut meter = Meter::new(cx, budget.used(), true, wall)?;
    let done = whole_after(body, (asks, &own), &plans, (opts, earlier), &mut meter, cx);
    budget.record(meter.used().saturating_sub(budget.used()));
    let (mut done, whole) = done?.ok_or_else(refused)?;
    if !whole {
        let edge = asks.first().and_then(|a| a.edges.first().copied());
        return Err(edge.map_or_else(refused, |edge| InsertError::Unrolled {
            overflow: Box::new(first),
            why: RollWhy::Loose { edge },
        }));
    }
    let work = meter.used();
    let warnings = settle(&mut done.done.body, cx.scratch, mark);
    let Blended {
        done,
        made,
        corners,
        ends: _,
    } = done;
    let report = Report::new(warnings, Vec::new(), Vec::new(), work);
    Ok(Some(Blended::new(
        Done::new(done.body, done.changes, report),
        made,
        corners,
    )))
}

/// [`on_columns_built`], and whether the part is in as many solids after as before.
fn whole_after(
    body: &Brep,
    asks: (&[BlendAsk], &BTreeSet<EdgeId>),
    plans: &[PastOpening],
    with: (&BlendOptions, Earlier<'_>),
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<(Blended, bool)> {
    let Some(done) = on_columns_built(body, asks, plans, with, m, cx)? else {
        return Ok(None);
    };
    let mut solids = [0_usize; 2];
    for (count, b) in solids.iter_mut().zip([body, &done.done.body]) {
        for r in b.regions() {
            walk(m, 1, cx)?;
            *count += usize::from(r.is_solid());
        }
    }
    Ok(Some((done, solids[0] == solids[1])))
}

/// What the rails of the plan's chains under a varying law pass, read before anything is built;
/// `None` where that is nothing, or another route's.
///
/// # Errors
///
/// [`InsertError::Unrolled`] for a pass on a flat face written as a net; the budget's and a stop's.
fn found(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Step<Found> {
    let mut found: Vec<(Pass, f64, Bend)> = Vec::new();
    let mut passing: BTreeSet<usize> = BTreeSet::new();
    let mut first = None;
    let mut own: BTreeSet<EdgeId> = BTreeSet::new();
    // the faces passed
    let mut past: BTreeSet<FaceId> = BTreeSet::new();
    for (c, chain) in plan.chains().iter().enumerate() {
        // the size's kind first: a constant round has nothing read for this
        pay(budget, 0, cx)?;
        let Some(ask) = asks.get(chain.ask()) else {
            continue;
        };
        let Size::Law(law) = &ask.size else {
            continue;
        };
        pay(budget, law.pieces(), cx)?;
        if law.constant().is_some() {
            continue;
        }
        let mut edges: Vec<EdgeId> = Vec::new();
        for e in chain.chain().links().iter().flat_map(|l| l.pieces().iter()) {
            pay(budget, 1, cx)?;
            edges.push(e);
        }
        if edges.len() < 2 {
            continue;
        }
        let reach = law.largest();
        let flats = Flats::about(body, &edges, cx, budget)?;
        let Some(passes) = passes(body, &edges, ask, (law, reach), &flats, cx, budget)? else {
            return Ok(None);
        };
        let (Some(p), Some(&edge)) = (passes.first(), edges.first()) else {
            continue;
        };
        let off = Overflow::Off {
            chain: c,
            edge,
            face: p.on,
        };
        if flats.nets {
            // the column is of planes: a pass no thicker than the resolution is the plan's
            let least = cx.doc.resolution().approx().mm();
            let (mut on_net, mut thick) = (false, false);
            for p in &passes {
                pay(budget, 1, cx)?;
                thick |= p.top.1 > least;
                let of = [p.on, p.past].into_iter().chain(p.ends.iter().copied());
                on_net |= of.into_iter().any(|f| flats.is_net(f));
                for &f in &p.others {
                    pay(budget, 1, cx)?;
                    on_net |= flats.is_net(f);
                }
            }
            if on_net && !thick {
                return Ok(None);
            }
            if on_net {
                return Err(InsertError::Unrolled {
                    overflow: Box::new(off),
                    why: RollWhy::Partway,
                });
            }
        }
        first.get_or_insert(off);
        passing.insert(c);
        for &e in &edges {
            pay(budget, 1, cx)?;
            own.insert(e);
        }
        for p in passes {
            pay(budget, 1, cx)?;
            past.insert(p.past);
            found.push((p, reach, chain.bend()));
        }
    }
    let Some(first) = first else {
        return Ok(None);
    };
    // an overflow of a chain that passes no edge so is another route's
    for o in plan.overflows() {
        pay(budget, 1, cx)?;
        let ours = matches!(o, Overflow::Leaves { chain, .. }
            | Overflow::Off { chain, .. }
            | Overflow::Unsettled { chain, .. } if passing.contains(chain));
        if !ours {
            return Ok(None);
        }
    }
    // a face passed that another pick rounds is no plain wall to cut the round at
    for &e in asks.iter().flat_map(|a| &a.edges) {
        pay(budget, 1, cx)?;
        let of = faces_beside(body, e, || pay(budget, 1, cx))?;
        if of.iter().any(|f| past.contains(f)) {
            return Ok(None);
        }
    }
    Ok(Some(Found {
        passes: found,
        first,
        own,
    }))
}

/// The edges the rails of the round along `chain` pass, on each of its flat faces. `None` where a
/// contact past an edge is not over it. A pass along an arc has an extent that is no number.
fn passes(
    body: &Brep,
    chain: &[EdgeId],
    ask: &BlendAsk,
    (law, reach): (&EdgeLaw, f64),
    flats: &Flats,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Step<Vec<Pass>> {
    let least = cx.doc.resolution().approx().mm();
    let Some(mut links) = links_of(body, chain, law, flats, cx, budget)? else {
        return Ok(None);
    };
    let mut stars = Stars::default();
    let near = edges_about(body, &links, (flats, least), &mut stars, cx, budget)?;
    if near.is_empty() {
        return Ok(Some(Vec::new()));
    }
    // the rail beside a wall not square to its flat face is traced where it may pass an edge;
    // a part with flat nets has none traced: a pass there is refused
    // perf: PF10879: with 65 sections, unproved, and only there
    let mut rims: Option<crate::closed::Rims<'_>> = None;
    for link in &mut links {
        pay(budget, 1, cx)?;
        if link.square {
            continue;
        }
        let mut may = false;
        if !flats.nets {
            for n in &near {
                pay(budget, link.stations.len(), cx)?;
                if n.may_pass(link, least) {
                    may = true;
                    break;
                }
            }
        }
        if may {
            if rims.is_none() {
                pay(budget, body.faces().len() + body.edges().len(), cx)?;
            }
            let rims = rims.get_or_insert_with(|| crate::closed::Rims::new(body));
            let at: Vec<f64> = link.stations.iter().map(|s| s.t).collect();
            // none where the trace refuses: the plan answers that link
            let traced = sections(body, link.edge, chain, ask, &at, rims, cx, budget)?;
            link.stations = traced.unwrap_or_default();
            link.traced = true;
        } else {
            // it comes near no edge, or its pass is refused on the nets beside it
            link.stations.clear();
        }
    }
    let Feet { on: feet, ends } = feet_of(body, chain, &links, &mut stars, cx, budget)?;
    let mut out = Vec::new();
    for n in &near {
        pay(budget, 1, cx)?;
        let height = |at: Point3| n.height(at);
        let on = feet.get(&n.on).map_or(&[][..], Vec::as_slice);
        // a foot passes the edge from this side of it: the far wall of a hole has the round's
        // own edge past it too
        let mut feet: Vec<Foot> = Vec::new();
        let mut tops: BTreeMap<usize, Foot> = BTreeMap::new();
        for block in on.chunks(BLOCK) {
            pay(budget, block.len(), cx)?;
            for f in block.iter().filter(|f| height(f.from) <= least) {
                feet.push(*f);
                top_of(f, height, &mut tops);
            }
        }
        if feet.is_empty() {
            continue;
        }
        let [p, q] = n.ends;
        let Some(frame) = Frame::new(p, n.n, q - p) else {
            return Ok(None);
        };
        let Some(tops) = near_tops(body, tops, height, &links, cx, budget)? else {
            return Ok(None);
        };
        let mut solve = |k: usize, at: &[f64]| match (links.get(k), &rims) {
            (Some(l), _) if l.square => l.read(body, at, cx, budget).map(Some),
            (Some(l), Some(rims)) if l.traced => {
                sections(body, l.edge, chain, ask, at, rims, cx, budget)
            }
            _ => Ok(None),
        };
        let Some(more) = peaks(n.on, tops, height, &mut solve)? else {
            return Ok(None);
        };
        feet.extend(more);
        let pass = pass_over(n, &frame, &feet, reach, (least, flats), &ends, cx, budget)?;
        let Some(pass) = pass else {
            continue;
        };
        // the one that decides: past the plane by more than the rounding of its setback, or than
        // its proof's bound where it is traced
        let (k, t) = pass.at;
        let shown = match (links.get(k), &rims) {
            (Some(l), _) if l.square => {
                pass.top.1 > ROUNDING * (p.distance(Point3::ORIGIN) + (q - p).length() + reach)
            }
            (Some(l), Some(rims)) => {
                // the trace makes the chain anew
                pay(budget, chain.len(), cx)?;
                let proved = contacts_along(body, l.edge, chain, ask, &[t], rims, cx, budget);
                read(proved)?.is_some_and(|c| {
                    c.iter().any(|c| {
                        let on = c.faces.iter().zip(c.feet).find(|(f, _)| **f == n.on);
                        on.is_some_and(|(_, at)| height(at) > c.bound)
                    })
                })
            }
            _ => false,
        };
        if shown && behind(body, n, flats, cx, budget)? {
            out.push(pass);
        }
    }
    Ok(Some(out))
}

/// Whether most of the flat face lies behind the edge passed, as at its border; past a hole's or a
/// notch's near wall the face goes on, and the plan is as it was.
fn behind(
    body: &Brep,
    near: &Near,
    flats: &Flats,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, InsertError> {
    let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
    for &(e, _) in flats.sides.get(&near.on).into_iter().flatten() {
        pay(budget, 1, cx)?;
        if let Some(mid) = edge_middle(body, e) {
            let h = near.height(mid);
            (lo, hi) = (lo.min(h), hi.max(h));
        }
    }
    Ok(-lo > hi)
}

/// The feet of the links' stations.
struct Feet {
    /// On each face.
    on: BTreeMap<FaceId, Vec<Foot>>,
    /// The faces at each free end of the chain.
    ends: BTreeMap<VertexId, Rc<Around>>,
}

/// The [`Feet`] of `links`.
fn feet_of(
    body: &Brep,
    chain: &[EdgeId],
    links: &[Link],
    stars: &mut Stars,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Feet, InsertError> {
    let mut ends: BTreeMap<VertexId, usize> = BTreeMap::new();
    for &e in chain {
        pay(budget, 1, cx)?;
        for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            *ends.entry(v).or_default() += 1;
        }
    }
    let mut free = BTreeMap::new();
    for (v, uses) in ends {
        pay(budget, 1, cx)?;
        if uses == 1 {
            free.insert(v, stars.around(body, v, cx, budget)?);
        }
    }
    let mut on: BTreeMap<FaceId, Vec<Foot>> = BTreeMap::new();
    for (k, link) in links.iter().enumerate() {
        pay(budget, link.stations.len(), cx)?;
        for s in &link.stations {
            let end = link.ends.iter().find(|(t, _)| *t == s.t).map(|(_, v)| *v);
            for (at, face, other) in [
                (s.feet[0], s.faces[0], s.faces[1]),
                (s.feet[1], s.faces[1], s.faces[0]),
            ] {
                on.entry(face).or_default().push(Foot {
                    at,
                    from: s.edge,
                    other,
                    link: k,
                    t: s.t,
                    step: link.step,
                    straight: link.straight,
                    end: end.filter(|v| free.contains_key(v)),
                });
            }
        }
    }
    Ok(Feet { on, ends: free })
}

/// The faces around a vertex, in the order its edges first name them.
#[derive(Default)]
struct Around {
    order: Vec<FaceId>,
    all: BTreeSet<FaceId>,
}

/// The faces around the vertices asked for, each vertex read once.
#[derive(Default)]
struct Stars(BTreeMap<VertexId, Rc<Around>>);

impl Stars {
    /// The faces around `v`, paid for edge by edge and use by use.
    fn around(
        &mut self,
        body: &Brep,
        v: VertexId,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Rc<Around>, InsertError> {
        if let Some(known) = self.0.get(&v) {
            return Ok(Rc::clone(known));
        }
        let mut found = Around::default();
        for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
            pay(budget, 1, cx)?;
            for f in e.fins() {
                pay(budget, 1, cx)?;
                if found.all.insert(f.face) {
                    found.order.push(f.face);
                }
            }
        }
        let found = Rc::new(found);
        self.0.insert(v, Rc::clone(&found));
        Ok(found)
    }
}

/// A link of the chain with the feet of its balls.
struct Link {
    edge: EdgeId,
    /// The law on it.
    law: Law,
    /// Its ends' parameters and vertices, and how far apart its stations are.
    ends: [(f64, VertexId); 2],
    step: f64,
    /// Whether it is a straight edge.
    straight: bool,
    /// Whether its two faces are flat, or one and a cylinder square to it: then a ball's foot on
    /// a flat one is at the setback from the edge, square to it, and no trace is needed.
    square: bool,
    /// Whether its stations are the trace's.
    traced: bool,
    stations: Vec<Section>,
}

impl Link {
    /// The balls' feet at the setbacks of the law at the parameters `at`; a station that does not
    /// read, or whose ball is wider than the cylinder it rolls inside, is left out.
    fn read(
        &self,
        body: &Brep,
        at: &[f64],
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Vec<Section>, InsertError> {
        let mut out = Vec::with_capacity(at.len());
        for &t in at {
            // a miss is paid for as a read
            pay(budget, 1, cx)?;
            let Some(r) = read(crate::chain::read(body, self.edge, t, budget, cx.stop))? else {
                continue;
            };
            let wedge = fmath::acos(r.into[0].dot(r.into[1]).clamp(-1.0, 1.0));
            let Ok(size) = law_at_wedge(&self.law, self.edge, t, wedge) else {
                continue;
            };
            let [a, b] = size.setbacks;
            let rolls = |(f, into, back): (FaceId, Vec3, f64)| {
                match body.face(f).map(scx_brep::Face::surface) {
                    // the direction into the flat face beside it runs to the axis or from it
                    Some(Surface::Cylinder(c)) => {
                        let to_axis = c.frame().origin() - r.p;
                        let inside = to_axis.dot(into) > 0.0;
                        !inside || back < c.radius().mm()
                    }
                    _ => true,
                }
            };
            if rolls((r.faces[0], r.into[1], b)) && rolls((r.faces[1], r.into[0], a)) {
                out.push(Section {
                    t,
                    edge: r.p,
                    faces: r.faces,
                    feet: [r.p + r.into[0] * a, r.p + r.into[1] * b],
                });
            }
        }
        Ok(out)
    }
}

/// The links of `chain` with a flat face, each read at its stations. `None` where one or the law
/// on it does not read.
fn links_of(
    body: &Brep,
    chain: &[EdgeId],
    law: &EdgeLaw,
    flats: &Flats,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Step<Vec<Link>> {
    let least = cx.doc.resolution().approx().mm();
    let mut out = Vec::with_capacity(chain.len());
    for &e in chain {
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let Some((curve, [t0, t1])) = read(crate::chain::curve_of(body, e))? else {
            return Ok(None);
        };
        // the law's places, one an edge of the chain, its pieces, and the curve read for a line
        pay(budget, chain.len() + law.pieces() + size_of(curve), cx)?;
        // no ball rolls on another edge than one of two faces: it has no station
        let Some(of) = pair_of(edge) else { continue };
        let planes: Vec<Plane> = of.iter().filter_map(|&f| flats.plane(f)).collect();
        let [plane, ..] = planes[..] else { continue };
        let wall = |f: &FaceId| match body.face(*f).map(scx_brep::Face::surface) {
            Some(Surface::Cylinder(c)) => {
                let (z, n): (Vec3, Vec3) = (c.frame().z().into(), plane.frame().z().into());
                z.cross(n).length() <= OFF_SQUARE
            }
            _ => false,
        };
        let square = planes.len() == 2 || of.iter().any(wall);
        let Ok(law) = law.on(e, curve, [t0, t1], edge.ends()) else {
            return Ok(None);
        };
        let within = Extent1d::new(t0.min(t1), t0.max(t1));
        let straight = within.is_some_and(|x| crate::flat::line_of(curve, x, least).is_some());
        let step = (t1 - t0) / f64::from(STATIONS);
        let mut at: Vec<f64> = (0..STATIONS).map(|i| t0 + step * f64::from(i)).collect();
        at.push(t1);
        let [from, to] = edge.ends();
        let mut link = Link {
            edge: e,
            law,
            ends: [(t0, from), (t1, to)],
            step,
            straight,
            square,
            traced: false,
            stations: Vec::new(),
        };
        link.stations = link.read(body, &at, cx, budget)?;
        out.push(link);
    }
    Ok(Some(out))
}

/// A straight edge of a flat face the round rolls on, the part falling away over it.
struct Near {
    /// The face the round rolls on and the one past the edge.
    on: FaceId,
    past: FaceId,
    /// The edge's ends, the faces at each, and the normal of the face past it.
    ends: [Point3; 2],
    corners: [Rc<Around>; 2],
    n: Vec3,
}

impl Near {
    /// Whether a foot of `link` may be over the edge ([`Section::reach_on`]), its own edge short of
    /// it to `least`.
    fn may_pass(&self, link: &Link, least: f64) -> bool {
        link.stations.iter().any(|s| {
            let at = s.reach_on(self.on, link.square);
            self.height(s.edge) <= least && at.is_some_and(|at| self.height(at) > 0.0)
        })
    }

    /// How far `p` is past the edge.
    fn height(&self, p: Point3) -> f64 {
        (p - self.ends[0]).dot(self.n)
    }
}

/// The box of points, for a bound on how far they reach in a direction.
struct Bounds {
    low: [f64; 3],
    high: [f64; 3],
    /// The longest way from one station to the next: a contact between two stations stands higher
    /// than both by less ([`peaks`]).
    way: f64,
}

impl Bounds {
    const NONE: Self = Self {
        low: [f64::INFINITY; 3],
        high: [f64::NEG_INFINITY; 3],
        way: 0.0,
    };

    fn add(&mut self, p: Point3) {
        for ((lo, hi), x) in self.low.iter_mut().zip(&mut self.high).zip([p.x, p.y, p.z]) {
            *lo = lo.min(x);
            *hi = hi.max(x);
        }
    }

    /// At least how far a contact at or between the stations is along `n` from `p`.
    fn past(&self, p: Point3, n: Vec3) -> f64 {
        let ends = self.low.iter().zip(&self.high);
        ends.zip([p.x, p.y, p.z])
            .zip([n.x, n.y, n.z])
            .map(|(((lo, hi), p), n)| ((lo - p) * n).max((hi - p) * n))
            .sum::<f64>()
            + self.way
    }
}

/// The straight edges of the flat faces of `links` to a flat face no edge of the chain is on, where
/// the part falls away and the box of the feet comes past the edge between its two ends.
fn edges_about(
    body: &Brep,
    links: &[Link],
    (flats, least): (&Flats, f64),
    stars: &mut Stars,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Vec<Near>, InsertError> {
    let mut reached: BTreeMap<FaceId, Bounds> = BTreeMap::new();
    for link in links {
        pay(budget, link.stations.len(), cx)?;
        let steps = link.stations.iter().zip(link.stations.iter().skip(1));
        let way = steps.fold(0.0_f64, |way, (a, b)| way.max(a.edge.distance(b.edge)));
        for s in &link.stations {
            for f in s.faces.into_iter().filter(|f| flats.plane(*f).is_some()) {
                if let Some(at) = s.reach_on(f, link.square) {
                    let bounds = reached.entry(f).or_insert(Bounds::NONE);
                    bounds.add(s.edge);
                    bounds.add(at);
                    bounds.way = bounds.way.max(way);
                }
            }
        }
    }
    let mut out = Vec::new();
    for (&on, bounds) in &reached {
        for &(e, past) in flats.sides.get(&on).into_iter().flatten() {
            pay(budget, 1, cx)?;
            if flats.supports.contains(&past) {
                continue;
            }
            let (Some(plane), Some(edge)) = (flats.plane(past), body.edge(e)) else {
                continue;
            };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
            let Some(n) = crate::cliff::outward_on(body, past, &Surface::Plane(plane), ends[0])
            else {
                continue;
            };
            let Some(along) = (ends[1] - ends[0]).normalized().map(Vec3::from) else {
                continue;
            };
            // the feet come past its plane, and between its two ends
            if bounds.past(ends[0], n) <= 0.0
                || bounds.past(ends[0], along) < -least
                || bounds.past(ends[1], -along) < -least
            {
                continue;
            }
            pay(budget, size_of(curve), cx)?;
            if crate::flat::line_of(curve, *interval, least).is_none() {
                continue;
            }
            // the part falls away over the edge: the face there lies behind the plane past it
            let mid = 0.5 * (interval.min() + interval.max());
            pay(budget, 1, cx)?;
            let Some(r) = read(crate::chain::read(body, e, mid, budget, cx.stop))? else {
                continue;
            };
            let into = r.faces.iter().zip(r.into).find(|(f, _)| **f == on);
            if into.is_none_or(|(_, into)| into.dot(n) >= 0.0) {
                continue;
            }
            let [low, high] = edge.ends();
            let corners = [
                stars.around(body, low, cx, budget)?,
                stars.around(body, high, cx, budget)?,
            ];
            out.push(Near {
                on,
                past,
                ends,
                corners,
                n,
            });
        }
    }
    Ok(out)
}

/// Takes `f` into `tops`, the highest foot on each straight link by `height`, by link: the first of
/// those level.
fn top_of(f: &Foot, height: impl Fn(Point3) -> f64, tops: &mut BTreeMap<usize, Foot>) {
    if f.straight {
        let top = tops.entry(f.link).or_insert(*f);
        if height(f.at) > height(top.at) {
            *top = *f;
        }
    }
}

/// Those of `tops` within a step of the edge or past it, in link order, each with its link's
/// interval. `None` where a link has no curve.
fn near_tops(
    body: &Brep,
    tops: BTreeMap<usize, Foot>,
    height: impl Fn(Point3) -> f64,
    links: &[Link],
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Step<Vec<(Foot, Extent1d)>> {
    let mut out = Vec::new();
    for top in tops.into_values() {
        pay(budget, 1, cx)?;
        let edge = links.get(top.link).and_then(|l| body.edge(l.edge));
        let Some(EdgeShape::Curve { curve, interval }) = edge.map(scx_brep::Edge::shape) else {
            return Ok(None);
        };
        let way = (curve.point(top.t + top.step) - curve.point(top.t)).length();
        if height(top.at) >= -way {
            out.push((top, *interval));
        }
    }
    Ok(Some(out))
}

/// The contacts about the highest foot on each straight link by `height` ([`near_tops`]), sought on
/// between its neighbours by golden sections: a law that peaks at a joint of two links, or between two stations, passes the edge between them. The
/// height rises by less than the way along the link, since no ball of the law holds the next. Only
/// the highest station of a link is refined: of several peaks between stations the others are read
/// at the stations alone.
fn peaks(
    on: FaceId,
    tops: Vec<(Foot, Extent1d)>,
    height: impl Fn(Point3) -> f64,
    read: &mut impl FnMut(usize, &[f64]) -> Step<Vec<Section>>,
) -> Step<Vec<Foot>> {
    const GOLDEN: f64 = 0.618_033_988_749_894_9;
    let mut out = Vec::new();
    for (top, interval) in tops {
        let mut a = (top.t - top.step).max(interval.min());
        let mut b = (top.t + top.step).min(interval.max());
        // 40 sections shrink two steps to 1e-8 of them
        for _ in 0..40 {
            let (x, y) = (b - (b - a) * GOLDEN, a + (b - a) * GOLDEN);
            let Some(got) = read(top.link, &[x, y])? else {
                return Ok(None);
            };
            let foot = |c: &Section| {
                let (at, other) = c.foot_on(on)?;
                Some(Foot {
                    at,
                    from: c.edge,
                    t: c.t,
                    other,
                    end: None,
                    ..top
                })
            };
            let [Some(p), Some(q)] = [got.first(), got.get(1)].map(|c| c.and_then(foot)) else {
                break;
            };
            if height(p.at) > height(q.at) {
                b = y;
            } else {
                a = x;
            }
            out.extend([p, q]);
        }
    }
    Ok(Some(out))
}

/// The ball's section at a parameter of a link, without its proof: the point of the edge, the
/// faces and the feet on them.
struct Section {
    t: f64,
    edge: Point3,
    faces: [FaceId; 2],
    feet: [Point3; 2],
}

impl Section {
    /// The foot on the face `f`, and the other face.
    fn foot_on(&self, f: FaceId) -> Option<(Point3, FaceId)> {
        let ([g, h], [p, q]) = (self.faces, self.feet);
        match (g == f, h == f) {
            (true, _) => Some((p, h)),
            (_, true) => Some((q, g)),
            _ => None,
        }
    }

    /// The farthest the foot on the face `f` may be: where it is, or, where the link is not
    /// `square`, at twice the setback its two faces give where they meet, which their bend past
    /// there does not reach.
    fn reach_on(&self, f: FaceId, square: bool) -> Option<Point3> {
        let (at, _) = self.foot_on(f)?;
        Some(if square {
            at
        } else {
            self.edge + (at - self.edge) * 2.0
        })
    }
}

/// The [`Section`]s at the parameters `at` of the link `e` of `chain`; a station with none is left
/// out. `None` where the trace refuses them.
// perf: PF10879: with its proof every station of a net costs tens of milliseconds
#[allow(clippy::too_many_arguments)] // the trace's reads
fn sections(
    body: &Brep,
    e: EdgeId,
    chain: &[EdgeId],
    ask: &BlendAsk,
    at: &[f64],
    rims: &crate::closed::Rims<'_>,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Step<Vec<Section>> {
    let Some((curve, _)) = read(crate::chain::curve_of(body, e))? else {
        return Ok(None);
    };
    // the trace makes the chain anew
    pay(budget, chain.len(), cx)?;
    let mut out = Vec::with_capacity(at.len());
    let mut asked = at.iter();
    let stations: Vec<Option<f64>> = at.iter().map(|&t| Some(t)).collect();
    let got = crate::trace::sections_along(
        body,
        chain,
        e,
        &ask.size,
        ask.section,
        cx.doc.resolution().approx(),
        &stations,
        budget,
        cx.stop,
        rims,
        |s| {
            if let (Some(&t), At::Contact(c)) = (asked.next(), s) {
                out.push(Section {
                    t,
                    edge: curve.point(t),
                    faces: c.faces,
                    feet: c.near.feet,
                });
            }
            true
        },
    );
    Ok(read(got)?.map(|_| out))
}

/// What a read of the trace gives; `None` where it refuses, which leaves the plan as it was.
fn read<T>(got: Result<T, TraceError>) -> Step<T> {
    match got {
        Ok(got) => Ok(Some(got)),
        Err(TraceError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(TraceError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// A side of a pass along the edge: the place of the outermost contact over the edge and the way out
/// (its sign), the nearest contact past it that is short of the edge, and the chain's free end where
/// one over the edge is there.
#[derive(Clone, Copy)]
struct Side {
    outer: f64,
    sign: f64,
    next: Option<f64>,
    free: Option<VertexId>,
}

/// Where the contacts `feet` on the face `on` pass its edge from `p` to `q` onto the plane of
/// `past`, in whose `frame` x runs along the edge; `None` where none is past it.
#[allow(clippy::too_many_arguments)] // the edge, the feet and what they are paid from
fn pass_over(
    near: &Near,
    frame: &Frame,
    feet: &[Foot],
    reach: f64,
    (least, flats): (f64, &Flats),
    round_ends: &BTreeMap<VertexId, Rc<Around>>,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Step<Pass> {
    let Near {
        on,
        past,
        ends: [p, q],
        ref corners,
        ..
    } = *near;
    let (x, z): (Vec3, Vec3) = (frame.x().into(), frame.z().into());
    let length = (q - p).dot(x);
    let height = |f: &Foot| (f.at - p).dot(z);
    let along = |f: &Foot| (f.at - p).dot(x);
    // over the edge itself: past its plane beside it, the contact is not across this edge. One at
    // the chain's free end may stand level with the edge's own end, where another does stand over
    // it
    // (an end of the chain lies in its end face's plane, to rounding)
    let is_past = |f: &Foot| height(f) > if f.end.is_some() { least } else { 0.0 };
    let inside = |f: &Foot| along(f) > least && along(f) < length - least;
    let beside = |f: &Foot| along(f) >= -least && along(f) <= length + least;
    // past the chain's own end face up to that end: the end's cut, not a pass
    let ends_on = |f: &Foot| {
        let around = f.end.and_then(|v| round_ends.get(&v));
        around.is_some_and(|a| a.all.contains(&past))
    };
    // the feet over the edge; the last of the highest, the outermost, whether one is inside its
    // ends, at such an end or on an arc
    let mut over: Vec<Point3> = Vec::new();
    let mut others: BTreeSet<FaceId> = BTreeSet::new();
    let mut highest: Option<(f64, Foot)> = None;
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut within, mut at_end, mut bent) = (false, false, false);
    for block in feet.chunks(BLOCK) {
        pay(budget, block.len(), cx)?;
        for f in block.iter().filter(|f| is_past(f)) {
            let over_it = inside(f) || (f.end.is_some() && beside(f));
            if !over_it {
                continue;
            }
            let (h, x) = (height(f), along(f));
            if highest.is_none_or(|(top, _)| h.total_cmp(&top).is_ge()) {
                highest = Some((h, *f));
            }
            (lo, hi) = (lo.min(x), hi.max(x));
            within |= inside(f);
            at_end |= ends_on(f);
            bent |= !f.straight;
            others.insert(f.other);
            over.push(f.at);
        }
    }
    let Some((top, highest)) = highest.filter(|_| within && !at_end) else {
        return Ok(None);
    };
    // on each side the first contact short of the edge past the outermost one over it, and the
    // chain's free end where one over it is there
    let mut sides = [(lo, -1.0), (hi, 1.0)].map(|(outer, sign)| Side {
        outer,
        sign,
        next: None,
        free: None,
    });
    for block in feet.chunks(BLOCK) {
        pay(budget, block.len(), cx)?;
        for f in block {
            let (x, past) = (along(f), is_past(f));
            for s in &mut sides {
                if past {
                    if s.free.is_none() && beside(f) && (x - s.outer).abs() <= least {
                        s.free = f.end;
                    }
                } else if (x - s.outer) * s.sign >= 0.0
                    && s.next.is_none_or(|n| (x - n) * s.sign < 0.0)
                {
                    s.next = Some(x);
                }
            }
        }
    }
    let mut ends = Vec::new();
    let mut side = |s: Side| -> Result<f64, InsertError> {
        let Side {
            sign, next, free, ..
        } = s;
        let corner = if sign > 0.0 { length } else { 0.0 };
        if let Some(v) = free {
            // past the edge up to the chain's end: its end face is carried on
            let [low, high] = corners;
            let here = if sign > 0.0 { high } else { low };
            for &f in round_ends.get(&v).into_iter().flat_map(|a| &a.order) {
                pay(budget, 1, cx)?;
                if f != on && flats.plane(f).is_some() && here.all.contains(&f) {
                    ends.push(f);
                    return Ok(corner + sign * reach * PAST);
                }
            }
            return Ok(f64::NAN);
        }
        Ok(match next {
            Some(x) if (corner - x) * sign > least => {
                x + sign * (reach * PAST).min(0.5 * (corner - x) * sign)
            }
            _ => f64::NAN,
        })
    };
    let [low, high] = sides;
    let mut extent = [side(low)?, side(high)?];
    if bent {
        extent = [f64::NAN; 2];
    }
    Ok(Some(Pass {
        on,
        past,
        frame: *frame,
        along: extent,
        ends,
        others,
        feet: over,
        top: (highest.at, top),
        at: (highest.link, highest.t),
    }))
}

/// The column of the pass `p`: along the edge its own extent; out of the face past it, half the
/// largest radius over the highest contact; across, the whole of the ball's reach.
fn column_of(
    body: &Brep,
    p: &Pass,
    (reach, near): (f64, f64),
    bend: Bend,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Step<PastOpening> {
    let past = reach * PAST;
    let (o, y, z): (Point3, Vec3, Vec3) =
        (p.frame.origin(), p.frame.y().into(), p.frame.z().into());
    let x: Vec3 = p.frame.x().into();
    let Some(out) = crate::cliff::outward_at(body, p.on, p.top.0) else {
        return Ok(None);
    };
    // the round lies on the material's side of its face, a concave one on the other
    let away = match bend {
        Bend::Convex => [-(reach + past), past],
        Bend::Concave => [-past, reach + past],
    };
    let mut across = [0.0_f64; 2];
    for block in p.feet.chunks(BLOCK) {
        pay(budget, block.len(), cx)?;
        for f in block {
            for h in away {
                let v = (*f + out * h - o).dot(y);
                across = [across[0].min(v), across[1].max(v)];
            }
        }
    }
    let top = p.top.1 + past;
    let [x0, x1] = p.along;
    let [y0, y1] = across;
    let at = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|[x, y]| Point2::new(x, y));
    let sides: Vec<Segment> = at
        .iter()
        .zip(at.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(*a, *b))
        .collect();
    let Ok(profile) = Region::new(sides, Vec::new(), cx.doc.resolution()) else {
        return Ok(None);
    };
    let corners: Vec<Point3> = at
        .iter()
        .flat_map(|q| [0.0, top].map(|h| o + x * q.x + y * q.y + z * h))
        .collect();
    let (Some(first), Some(last)) = (corners.first(), corners.last()) else {
        return Ok(None);
    };
    let wide = first.distance(*last) + x1 - x0 + top + reach;
    let behind = |f: FaceId| {
        let Some(Quadric::Plane { origin, .. }) = Quadric::of(body, f) else {
            return None;
        };
        support(body, f, origin, &corners, wide)
    };
    let Some(held) = behind(p.on) else {
        return Ok(None);
    };
    // an end face a side at most
    let lids: Option<Vec<Support>> = p.ends.iter().map(|&f| behind(f)).collect();
    let Some(mut lids) = lids else {
        return Ok(None);
    };
    // a convex round's part lies behind its other face too
    if bend == Bend::Convex {
        for &f in &p.others {
            pay(budget, 1, cx)?;
            let Some(lid) = behind(f) else {
                return Ok(None);
            };
            lids.push(lid);
        }
    }
    Ok(Some(PastOpening {
        frame: p.frame,
        profile,
        levels: [0.0, top],
        cut_levels: [None; 2],
        exits: BTreeSet::new(),
        stands: Vec::new(),
        supports: [held.clone(), held],
        lids,
        // over the highest contact, clear of the face past the edge however low that stands
        beyond: p.top.0 + z * (0.5 * past),
        tolerance: near,
        walls: vec![p.past],
        // one support, and what bounds it among the lids
        both: true,
        caps: Vec::new(),
        rest: Vec::new(),
        gives: Vec::new(),
    }))
}

/// The asks blended on the part filled within the `plans`' columns, the columns cut away again but
/// for what the part had there; `None` where a step gives nothing.
fn on_columns_built(
    body: &Brep,
    asks: (&[BlendAsk], &BTreeSet<EdgeId>),
    plans: &[PastOpening],
    (opts, earlier): (&BlendOptions, Earlier<'_>),
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<Blended> {
    let (asks, own_edges) = asks;
    let Columns::Made(cols) = columns(body, plans, true, m, cx)? else {
        return Ok(None);
    };
    let mut filled = body.clone();
    let mut before: Option<Changes> = None;
    let mut solids = Vec::with_capacity(cols.len());
    let mut tools = Vec::with_capacity(cols.len());
    let mut all_fills = Vec::with_capacity(cols.len());
    for c in cols {
        for fill in &c.fills {
            let Some(joined) = m.op(&filled, fill, BooleanOp::Union, cx)? else {
                return Ok(None);
            };
            before = Some(then(before, joined.changes, &joined.body));
            filled = joined.body;
        }
        solids.push(c.col);
        tools.push(c.tool);
        all_fills.push(c.fills);
    }
    let mut picked: BTreeSet<VertexId> = BTreeSet::new();
    for &e in asks.iter().flat_map(|a| &a.edges) {
        walk(m, 1, cx)?;
        picked.extend(filled.edge(e).into_iter().flat_map(scx_brep::Edge::ends));
    }
    let Some((filled, merges)) = made_whole(filled, &solids, &picked, m, cx)? else {
        return Ok(None);
    };
    let before = then(before, merges, &filled);
    // the law is placed on the asked edges by their own parameters: they are as they were
    let same = |e: EdgeId| {
        let interval = |b: &Brep| match b.edge(e).map(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve { interval, .. }) => Some([interval.min(), interval.max()]),
            _ => None,
        };
        interval(body).is_some() && interval(body) == interval(&filled)
    };
    for &e in asks.iter().flat_map(|a| &a.edges) {
        walk(m, 1, cx)?;
        if !same(e) {
            return Ok(None);
        }
    }
    // the columns' own sides and tops: the flat faces no face of the part went to
    let index = before.faces.kept_index(|n| walk(m, n, cx))?;
    let went = went_to(body, &index, m, cx)?;
    let mut sides = Vec::new();
    for f in filled.faces() {
        walk(m, 1, cx)?;
        if matches!(f.surface(), Surface::Plane(_)) && !went.contains(&f.id()) {
            sides.push(f.id());
        }
    }
    let mut faces: Vec<FaceId> = Vec::new();
    for &f in earlier.faces {
        walk(m, 1, cx)?;
        for now in index.of(f) {
            walk(m, 1, cx)?;
            faces.push(now);
        }
    }
    let earlier = Earlier::of(opts, &faces, &[]);
    // no column stands on a column: a rail that still passes an edge there is refused ([`carried`])
    let on_filled = BlendOptions {
        past_side: PastSide::Filled,
        ..opts.clone()
    };
    let blended = m.run(
        cx,
        |cx| crate::insert::blend_after(&filled, asks, &on_filled, earlier, cx),
        |r| r.as_ref().map_or(0, |b| b.done.report.work),
    )?;
    #[cfg(test)]
    let blended = if super::tests::fails_here(cx.stop, "blend") {
        Err(InsertError::Full)
    } else {
        blended
    };
    let Blended {
        done,
        mut made,
        mut corners,
        ends: _,
    } = match blended {
        Ok(done) => done,
        // a stop, the budget's end or a defect is the answer
        Err(e) if stops(e.kind()) || e.kind() == scx_num::error::ErrorKind::Defect => {
            return Err(e);
        }
        // the law is too steep for a ball to roll, on this part as on the other: the edges are
        // the same
        Err(e @ InsertError::Geom { .. }) => return Err(e),
        Err(_) => return Ok(None),
    };
    if !clear_of(&sides, &filled, &done.body, &done.changes, m, cx)? {
        return Ok(None);
    }
    if reached(
        &done.body,
        (&made, &corners),
        (&filled, own_edges),
        &all_fills,
        m,
        cx,
    )? {
        return Ok(None);
    }
    let mut size = 0.0_f64;
    for a in asks {
        walk(m, 1, cx)?;
        size = size.max(a.size.scale().mm());
    }
    let faces = new_faces(&filled, &done.body, (&made, &corners), size, m, cx)?;
    let mut changes = before.then(done.changes, &done.body, |o| o);
    let mut out = done.body;
    // every cut is judged before the first is made
    let mut cuts = Vec::with_capacity(tools.len());
    for (i, tool) in tools.into_iter().enumerate() {
        walk(m, faces.len(), cx)?;
        if alone(&filled, &faces, &tool) {
            cuts.push(tool);
            continue;
        }
        // nothing shortens the cut here: no column of a side has a level to be cut at
        let blends = CutBlends::default();
        let Some(short) = short_of_others(&out, tool, &all_fills, (plans, i), &blends, m, cx)?
        else {
            return Ok(None);
        };
        cuts.extend(short);
    }
    for tool in &cuts {
        let Some(cut) = m.op(&out, tool, BooleanOp::Subtract, cx)? else {
            return Ok(None);
        };
        crate::keep_features::carry_made(&mut made, &mut corners, &cut.changes, &cut.body);
        changes = changes.then(cut.changes, &cut.body, |o| o);
        out = cut.body;
    }
    let Some((whole, merges)) = made_whole(out, &solids, &BTreeSet::new(), m, cx)? else {
        return Ok(None);
    };
    crate::keep_features::carry_made(&mut made, &mut corners, &merges, &whole);
    let changes = changes.then(merges, &whole, |o| o);
    if made.is_empty() {
        return Ok(None);
    }
    let changes = own(changes, &made);
    let report = Report::new(Vec::new(), Vec::new(), Vec::new(), m.used());
    Ok(Some(Blended::new(
        Done::new(whole, changes, report),
        made,
        corners,
    )))
}

/// `work` done outside any step, on the balance, and the stop asked.
fn walk(m: &mut Meter, work: usize, cx: &mut Cx<'_>) -> Result<(), InsertError> {
    #[cfg(test)]
    tests::sets_the_stop(cx.stop);
    m.charge(u64::try_from(work).unwrap_or(u64::MAX), cx)?;
    cx.stop.check().map_err(|_| InsertError::Stopped)
}

/// The faces those of `body` went to.
fn went_to(
    body: &Brep,
    index: &KeptIndex<FaceId>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, InsertError> {
    let mut out = BTreeSet::new();
    for f in body.faces() {
        walk(m, 1, cx)?;
        for now in index.of(f.id()) {
            walk(m, 1, cx)?;
            out.insert(now);
        }
    }
    Ok(out)
}

/// Whether each face of `own` is in `after` whole, no face beside it (over an edge or at a corner)
/// one that `changes` made: then the blend reached none of them.
fn clear_of(
    own: &[FaceId],
    before: &Brep,
    after: &Brep,
    changes: &Changes,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let index = changes.faces.kept_index(|n| walk(m, n, cx))?;
    let went = went_to(before, &index, m, cx)?;
    for &f in own {
        let mut now = index.of(f);
        let (Some(now), None) = (now.next(), now.next()) else {
            return Ok(false);
        };
        let Some(face) = after.face(now) else {
            return Ok(false);
        };
        for u in face.uses() {
            let e = u.edge();
            walk(m, 1, cx)?;
            let of = faces_beside(after, e.id(), || walk(m, 1, cx))?;
            if !of.iter().all(|g| went.contains(g)) {
                return Ok(false);
            }
            for v in e.ends().into_iter().filter_map(|v| after.vertex(v)) {
                for beside in v.edges() {
                    walk(m, 1, cx)?;
                    let of = faces_beside(after, beside.id(), || walk(m, 1, cx))?;
                    if !of.iter().all(|g| went.contains(g)) {
                        return Ok(false);
                    }
                }
            }
        }
    }
    Ok(true)
}

/// Whether a blend of another chain than the ones on the edges `own` of `filled` comes on one of the
/// `fills`: an edge of its new faces runs in or on it. What it adds there is one with the fill, and
/// the cut would take it too. Each edge is asked at its middle: where a new face meets a face of the
/// fill the body has an edge between the two, which lies on the fill whole.
fn reached(
    out: &Brep,
    (made, corners): (&[MadeFace], &[MadeCorner]),
    (filled, own): (&Brep, &BTreeSet<EdgeId>),
    fills: &[Vec<Brep>],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let mut others: Vec<FaceId> = Vec::new();
    for f in made {
        walk(m, 1, cx)?;
        if !own.contains(&f.edge) {
            others.push(f.face);
        }
    }
    if !corners.is_empty() {
        // the edges once for the stars
        walk(m, filled.edges().len(), cx)?;
    }
    for c in corners {
        walk(m, 1, cx)?;
        let mut ours = false;
        for e in filled
            .vertex(c.vertex())
            .into_iter()
            .flat_map(scx_brep::Vertex::edges)
        {
            walk(m, 1, cx)?;
            ours |= own.contains(&e.id());
        }
        if ours {
            continue;
        }
        for &f in &c.faces {
            walk(m, 1, cx)?;
            others.push(f);
        }
    }
    for f in others {
        let Some(face) = out.face(f) else {
            continue;
        };
        border_paid(face, m, cx)?;
        let reach = face.bounding_box();
        for fill in fills.iter().flatten() {
            walk(m, 1, cx)?;
            if let (Some(a), Some(b)) = (reach, fill.bounding_box())
                && a.are_disjoint(&b, 0.0)
            {
                continue;
            }
            for u in face.uses() {
                walk(m, 1, cx)?;
                let Some(mid) = edge_middle(out, u.edge().id()) else {
                    continue;
                };
                if m.class(fill, mid, cx)?.is_none_or(|c| c != OUTSIDE) {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// `body` with the faces and curves the `columns` parted made one again, but at the vertices of
/// `keep`.
// perf: PF10879: each merge and each join reads the draft's edges, so each is paid for by them; only
// the edges and vertices on a column that can go are tried
fn made_whole(
    body: Brep,
    columns: &[Brep],
    keep: &BTreeSet<VertexId>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<(Brep, Changes)> {
    let none = BTreeSet::new();
    let table = body.edges().len();
    let mut on = Vec::new();
    for e in body.edges() {
        walk(m, 1, cx)?;
        if parts_one_surface(&body, e)
            && let Some(mid) = edge_middle(&body, e.id())
            && in_any(columns, mid, m, cx)?
        {
            on.push(e.id());
        }
    }
    walk(m, table, cx)?;
    let mut draft = body.edit();
    let mut any = false;
    for e in on {
        // the uses of the two faces, and the edges once for the stars; an edge a merge before took
        // away stays as it is
        walk(m, 2 * table, cx)?;
        any |= draft.merge_faces_across(e, &none, cx.doc).is_ok();
    }
    let Some((merged, merges)) = finished(body, draft, any, m, cx)? else {
        return Ok(None);
    };
    let table = merged.edges().len();
    let mut on = Vec::new();
    for v in merged.vertices() {
        walk(m, 1, cx)?;
        if !keep.contains(&v.id()) && runs_on(v) && in_any(columns, v.point(), m, cx)? {
            on.push(v.id());
        }
    }
    walk(m, table, cx)?;
    let mut draft = merged.edit();
    let mut any = false;
    for v in on {
        // a join the two curves refuse leaves the vertex
        walk(m, table, cx)?;
        let mut joined = draft.join_edges_at(v, &none, cx.doc).is_ok();
        if !joined {
            // the edges once more, and the draft kept to be put back
            walk(m, 2 * table, cx)?;
            joined = draft.join_curves_at(v, cx.doc).is_ok();
        }
        any |= joined;
    }
    let Some((joined, joins)) = finished(merged, draft, any, m, cx)? else {
        return Ok(None);
    };
    let changes = merges.then(joins, &joined, |o| o);
    Ok(Some((joined, changes)))
}

/// Whether `p` is in or on one of the `columns`.
fn in_any(
    columns: &[Brep],
    p: Point3,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    for col in columns {
        if m.class(col, p, cx)?.is_some_and(|c| c != OUTSIDE) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `e` parts two faces on one surface: no other edge can go in a merge.
fn parts_one_surface(body: &Brep, e: scx_brep::Edge<'_>) -> bool {
    let on = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    pair_of(e).is_some_and(|[a, b]| on(a) == on(b))
}

/// Whether two edges and no more meet at `v`, beside the same faces and of two uses at most: any
/// other vertex stays as it is.
fn runs_on(v: scx_brep::Vertex<'_>) -> bool {
    let mut edges = v.edges();
    let (Some(a), Some(b), None) = (edges.next(), edges.next(), edges.next()) else {
        return false;
    };
    // no more than three uses are read of an edge, however many it has
    let faces = |e: scx_brep::Edge<'_>| -> Option<BTreeSet<FaceId>> {
        let of: Vec<FaceId> = e.fins().take(3).map(|f| f.face).collect();
        (of.len() <= 2).then(|| of.into_iter().collect())
    };
    faces(a).is_some_and(|a| faces(b) == Some(a))
}

/// The `draft` of `body` finished where `any` edit went into it, else `body` as it is; a defect of
/// the finish is the answer, with its cause.
fn finished(
    body: Brep,
    draft: scx_brep::Draft,
    any: bool,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<(Brep, Changes)> {
    #[cfg(test)]
    if super::tests::fails_here(cx.stop, "merge") {
        let edge = body.edges().next().unwrap().id();
        let cause = scx_brep::FinishCause::MissingCurve { edge };
        return m.failed(cause.kind(), || OverOpeningWhy::Merge(cause), cx);
    }
    if !any {
        return Ok(Some((body, Changes::default())));
    }
    walk(m, body.edges().len(), cx)?;
    match draft.finish(cx.doc) {
        Ok(done) => Ok(Some(done)),
        Err(e) => m.failed(e.kind(), || OverOpeningWhy::Merge(e.cause), cx),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_make::{SewEdge, SewFace, SewSurface, Span, extrude, sew};
    use scx_num::budget::Stop;
    use scx_num::cert::Proofs;
    use scx_num::error::ErrorKind;
    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    use scx_surface::blend::{LawRound, Measure, Section as Kind};

    use super::super::tests::{fail_after, shapes};
    use super::*;

    /// The stop (by address) set at a payment of this route, and how many payments go first.
    static STOPS: std::sync::Mutex<Option<(usize, usize)>> = std::sync::Mutex::new(None);

    fn key(stop: &Stop) -> usize {
        core::ptr::from_ref(stop).addr()
    }

    pub(super) fn sets_the_stop(stop: &Stop) {
        let mut at = STOPS.lock().unwrap();
        match &mut *at {
            Some((k, 0)) if *k == key(stop) => {
                stop.set();
                *at = None;
            }
            Some((k, left)) if *k == key(stop) => *left -= 1,
            _ => {}
        }
    }

    /// A plate 10 thick, its front the line from (5, 0) to (35, 0) in `parts` between arcs of
    /// radius 5 up to y = 5. Its back is the line there, or with `teeth` a zigzag of so many from
    /// y = 30 to 40, with as many holes, triangles, along y = 25.
    fn plate(parts: u32, teeth: u32) -> Brep {
        let p = Point2::new;
        let lines = |at: &[Point2]| -> Vec<Segment> {
            at.windows(2).map(|w| Segment::line(w[0], w[1])).collect()
        };
        let even = |k: u32, of: u32| f64::from(k) / f64::from(of);
        let front: Vec<Point2> = (0..=parts)
            .map(|k| p(5.0 + 30.0 * even(k, parts), 0.0))
            .collect();
        let mut back = vec![p(40.0, 5.0)];
        let mut holes = Vec::new();
        if teeth > 0 {
            back.push(p(40.0, 30.0));
            for k in 0..teeth {
                back.push(p(
                    40.0 - 40.0 * (even(k, teeth) + 0.5 / f64::from(teeth)),
                    40.0,
                ));
                back.push(p(40.0 - 40.0 * even(k + 1, teeth), 30.0));
                let (x, w) = (40.0 * even(k, teeth) + 0.1, 20.0 / f64::from(teeth));
                let [a, b, c] = [p(x, 25.0), p(x, 25.0 + w), p(x + w, 25.0)];
                holes.push(lines(&[a, b, c, a]));
            }
        }
        back.push(p(0.0, 5.0));
        let mut outer = vec![Segment::arc(
            p(5.0, 5.0),
            p(0.0, 5.0),
            p(5.0, 0.0),
            Sense::Forward,
        )];
        outer.extend(lines(&front));
        outer.push(Segment::arc(
            p(35.0, 5.0),
            p(35.0, 0.0),
            p(40.0, 5.0),
            Sense::Forward,
        ));
        outer.extend(lines(&back));
        let doc = Document::default();
        let region = Region::new(outer, holes, doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// The front's top edges asked with the radius 2 to `peak` at 0.47 of them and back, straight.
    fn front(body: &Brep, peak: f64) -> Vec<BlendAsk> {
        let top = |v: VertexId| {
            let p = body.vertex(v).unwrap().point();
            (p.z > 9.0 && p.y < 5.1).then_some(p)
        };
        let edges = body.edges().filter(|e| {
            let [a, b] = e.ends().map(top);
            a.zip(b).is_some_and(|(a, b)| a.y.min(b.y) < 1.0)
        });
        let from = body.vertices().find(|v| {
            let p = v.point();
            p.distance(Point3::new(0.0, 5.0, 10.0)) < 1e-9
        });
        asked(
            edges.map(scx_brep::Edge::id).collect(),
            from.unwrap().id(),
            peak,
        )
    }

    /// `edges` asked with the radius 2 to `peak` at 0.47 of them from `from`, and back, straight.
    fn asked(edges: Vec<EdgeId>, from: VertexId, peak: f64) -> Vec<BlendAsk> {
        let law = EdgeLaw::bspline(
            Measure::Radius,
            LawRound::RollingBall,
            1,
            &[0.0, 0.0, 0.47, 1.0, 1.0],
            &[2.0, peak, 2.0].map(Length::from_mm),
            from,
        );
        vec![BlendAsk {
            edges,
            size: Size::Law(std::sync::Arc::new(law.unwrap())),
            section: Kind::Circle,
        }]
    }

    /// A block 40 x 5 x 10 whose upright edge under its top corner (40, 5, 10) is a fan of `n`
    /// triangles from that corner to an arc of radius 3 on the bottom; its front top edge asked as
    /// [`asked`]. The top's back edge and its right one both end at the corner.
    fn fanned(n: u32, peak: f64) -> (Brep, Vec<BlendAsk>, VertexId) {
        let p = Point3::new;
        let plane = |at: &[Point3]| {
            let next = at.iter().cycle().skip(1);
            let edges = at.iter().zip(next).map(|(&a, &b)| SewEdge::Line { a, b });
            SewFace {
                loops: vec![edges.collect()],
                surface: SewSurface::Plane,
                probe: None,
            }
        };
        let (a, b, c, d) = (
            p(0.0, 0.0, 0.0),
            p(40.0, 0.0, 0.0),
            p(0.0, 5.0, 0.0),
            p(40.0, 5.0, 10.0),
        );
        let up = Vec3::new(0.0, 0.0, 10.0);
        let arc: Vec<Point3> = (0..=n)
            .map(|k| {
                let q = core::f64::consts::FRAC_PI_2 * f64::from(k) / f64::from(n);
                p(37.0 + 3.0 * fmath::cos(q), 2.0 + 3.0 * fmath::sin(q), 0.0)
            })
            .collect();
        let (first, last) = (arc[0], arc[arc.len() - 1]);
        let mut under = vec![a, c];
        under.extend(arc.iter().rev());
        under.push(b);
        let mut faces = vec![
            plane(&under),
            plane(&[a + up, b + up, d, c + up]),
            plane(&[a, b, b + up, a + up]),
            plane(&[c, a, a + up, c + up]),
            plane(&[b, first, d, b + up]),
            plane(&[last, c, c + up, d]),
        ];
        faces.extend(arc.windows(2).map(|w| plane(&[w[0], w[1], d])));
        let doc = Document::default();
        let body = sew(&faces, Length::from_mm(1e-6), &PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let at = |q: Point3| {
            let v = body.vertices().find(|v| v.point().distance(q) < 1e-9);
            v.unwrap().id()
        };
        let (from, to, corner) = (at(a + up), at(b + up), at(d));
        let edge = body
            .edges()
            .find(|e| e.ends().contains(&from) && e.ends().contains(&to));
        let asks = asked(vec![edge.unwrap().id()], from, peak);
        (body, asks, corner)
    }

    /// The faces around a corner of many: the ones [`faces_at`] names, in its order, for a payment
    /// an edge and a use, and nothing the second time; a grant or a stop short of it ends the read.
    /// In the search a law just short of the back edge reads the corner and finds nothing, for a
    /// work that grows with the fan.
    #[test]
    fn a_large_fan_at_the_corner_is_read_once() {
        let doc = Document::default();
        let read = |body: &Brep, v: VertexId, limit: u64, stop_after: Option<usize>| {
            let settings = Settings::new();
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            if let Some(k) = stop_after {
                *STOPS.lock().unwrap() = Some((key(&stop), k));
            }
            let (mut budget, mut stars) = (Budget::new(limit), Stars::default());
            let first = stars.around(body, v, &cx, &mut budget);
            let once = budget.used();
            if first.is_ok() {
                stars.around(body, v, &cx, &mut budget).unwrap();
                assert_eq!(budget.used(), once);
            }
            (first.map(|a| a.order.clone()), once)
        };
        let mut works = Vec::new();
        for n in [64, 128, 256] {
            let (body, asks, corner) = fanned(n, 4.99);
            let (faces, once) = read(&body, corner, u64::MAX, None);
            assert_eq!(faces.unwrap(), super::super::faces_at(&body, corner));
            // n + 1 edges down and two on the top, each of two uses
            assert_eq!(once, 3 * (u64::from(n) + 3));
            let (short, used) = read(&body, corner, once / 2, None);
            assert!(matches!(short, Err(InsertError::Exhausted(_))));
            assert_eq!(used, once / 2 + 1);
            let (stopped, used) = read(&body, corner, u64::MAX, Some(100));
            assert!(matches!(stopped, Err(InsertError::Stopped)));
            assert_eq!(used, 101);
            let (got, work) = finds_asked(&body, &asks, u64::MAX, None);
            assert_eq!(got.unwrap(), 0);
            assert!(work > once, "{work}: the corner was not read");
            let (short, used) = finds_asked(&body, &asks, work - 1, None);
            assert!(matches!(short, Err(InsertError::Exhausted(_))));
            assert!(used <= work);
            works.push(work);
        }
        // twice the fan is one corner more, not two candidates' and not its square
        let [a, b, c] = works[..] else { panic!() };
        assert_eq!((b - a, c - b), (3 * 64, 3 * 128), "{works:?}");
        let (body, asks, _) = fanned(64, 5.5);
        assert_eq!(finds_asked(&body, &asks, u64::MAX, None).0.unwrap(), 1);
    }

    /// [`pass_over`] on 10,000 contacts of as many links over an edge: of two equally high the last
    /// is the top, and the extent runs halfway to the first contact short of the edge on each side,
    /// for two a contact. A stop set after the pass over them, or within the second, is met at the
    /// next block, and so is a grant that ends there.
    #[test]
    fn a_long_list_of_contacts_is_polled_to_its_end() {
        const N: usize = 10_000;
        let doc = Document::default();
        let body = plate(1, 0);
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let [on, past, other] = faces[..3] else {
            panic!()
        };
        let (p, q) = (Point3::ORIGIN, Point3::new(100.0, 0.0, 0.0));
        let near = Near {
            on,
            past,
            ends: [p, q],
            corners: [Rc::default(), Rc::default()],
            n: Vec3::Z,
        };
        let frame = Frame::new(p, Vec3::Z, Vec3::X).unwrap();
        let foot = |k: usize, x: f64, h: f64| Foot {
            at: Point3::new(x, 0.0, h),
            from: Point3::new(x, 0.0, -1.0),
            other,
            link: k,
            t: 0.5,
            step: 0.1,
            straight: true,
            end: None,
        };
        let mut feet: Vec<Foot> = (0..N)
            .map(|k| foot(k, 20.0 + 60.0 * k as f64 / N as f64, 1.0))
            .collect();
        feet[7] = foot(7, 30.0, 2.0);
        feet[N / 2] = foot(N / 2, 50.0, 2.0);
        feet.extend(
            [(5.0, N), (10.0, N + 1), (90.0, N + 2), (95.0, N + 3)].map(|(x, k)| foot(k, x, -1.0)),
        );
        let empty = BTreeSet::new();
        let flats = Flats {
            supports: empty,
            planes: BTreeMap::new(),
            nets: false,
            sides: BTreeMap::new(),
        };
        let over = |limit: u64, stop_after: Option<usize>| {
            let settings = Settings::new();
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            if let Some(k) = stop_after {
                *STOPS.lock().unwrap() = Some((key(&stop), k));
            }
            let mut budget = Budget::new(limit);
            let ends = BTreeMap::new();
            let got = pass_over(
                &near,
                &frame,
                &feet,
                100.0,
                (1e-5, &flats),
                &ends,
                &cx,
                &mut budget,
            );
            (got, budget.used())
        };
        let (got, work) = over(u64::MAX, None);
        let got = got.unwrap().unwrap();
        assert_eq!((got.at.0, got.top.1, got.feet.len()), (N / 2, 2.0, N));
        assert_eq!(got.along, [5.0, 95.0]);
        assert_eq!(work, 2 * feet.len() as u64);
        let blocks = feet.len().div_ceil(BLOCK);
        for k in [blocks - 1, blocks, blocks + 1, 2 * blocks - 1] {
            let (got, used) = over(u64::MAX, Some(k));
            assert!(matches!(got, Err(InsertError::Stopped)), "{k}");
            let read = (k / blocks) * feet.len() + (k % blocks + 1) * BLOCK;
            assert!(used <= read as u64, "{k}: {used}");
        }
        let limit = feet.len() as u64 + 500;
        let (got, used) = over(limit, None);
        assert!(matches!(got, Err(InsertError::Exhausted(_))));
        assert!(used <= limit + BLOCK as u64, "{used}");
    }

    /// The uses of an edge of 1,000: those past the second are paid for one by one, and a stop or
    /// a grant that ends among them ends the read there. An edge of two costs nothing more.
    #[test]
    fn the_uses_of_an_edge_of_many_are_paid_one_by_one() {
        let (doc, settings) = (Document::default(), Settings::new());
        let face = plate(1, 0).faces().next().unwrap().id();
        let read = |uses: usize, limit: u64, stop_after: Option<usize>| {
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            if let Some(k) = stop_after {
                *STOPS.lock().unwrap() = Some((key(&stop), k));
            }
            let mut budget = Budget::new(limit);
            let got = uses_paid(std::iter::repeat_n(face, uses), || pay(&mut budget, 1, &cx));
            (got.map(|f| f.len()), budget.used())
        };
        assert!(matches!(read(2, 0, None), (Ok(2), 0)));
        assert!(matches!(read(1000, u64::MAX, None), (Ok(1000), 998)));
        let stopped = read(1000, u64::MAX, Some(900));
        assert!(matches!(stopped, (Err(InsertError::Stopped), 901)));
        let short = read(1000, 500, None);
        assert!(matches!(short, (Err(InsertError::Exhausted(_)), 501)));
    }

    /// The front of a plate cut into 40 pieces of one plane, its back a zigzag of 40 teeth, made whole within a column
    /// along the front: 39 merges and the joins of their edges' ends above and below, each paid by
    /// the edges it reads. A grant or a stop short of it ends within them.
    #[test]
    fn many_merges_and_joins_are_paid_one_by_one() {
        let doc = Document::default();
        let body = {
            let whole = plate(1, 40);
            let at: Vec<Surface> = (1..40)
                .map(|k| {
                    let o = Point3::new(5.0 + 0.75 * f64::from(k), 0.0, 0.0);
                    Surface::Plane(Plane::new(Frame::new(o, Vec3::X, Vec3::Y).unwrap()))
                })
                .collect();
            let tools: Vec<_> = at.iter().map(scx_boolean::Tool::Surface).collect();
            let front = whole.faces().find(|f| match f.surface() {
                Surface::Plane(p) => {
                    p.frame().z().y.abs() > 0.9 && p.frame().origin().y.abs() < 1e-9
                }
                _ => false,
            });
            let front = [front.unwrap().id()];
            scx_boolean::split_faces(&whole, &front, &tools, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let slab = {
            let p = Point2::new;
            let at = [p(5.5, -1.0), p(34.5, -1.0), p(34.5, 1.0), p(5.5, 1.0)];
            let next = at.iter().cycle().skip(1);
            let sides = at.iter().zip(next).map(|(a, b)| Segment::line(*a, *b));
            let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
            let span = Span::new(Length::from_mm(-1.0), Length::from_mm(11.0));
            extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let whole = |limit: u64, stop_after: Option<usize>| {
            let settings = Settings::new()
                .with_proofs(Proofs::Sample)
                .with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            if let Some(k) = stop_after {
                *STOPS.lock().unwrap() = Some((key(&stop), k));
            }
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut m = Meter::new(&cx, 0, true, None).unwrap();
            let columns = std::slice::from_ref(&slab);
            let got = made_whole(body.clone(), columns, &BTreeSet::new(), &mut m, &mut cx);
            assert_eq!(m.used(), scratch.charged());
            (got.map(|b| b.unwrap().0), m.used())
        };
        let (made, work) = whole(u64::MAX, None);
        let made = made.unwrap();
        let (n, e) = (39, body.edges().len());
        assert_eq!(made.faces().len(), body.faces().len() - n);
        assert_eq!(made.edges().len(), e - 3 * n);
        // each merge twice the edges, each join the edges left once
        let least = 2 * n * e + 2 * n * (e - n);
        assert!(work > least as u64, "{work}, {least}");
        // the merges end the first of the two lists of payments, the joins the second
        let payments = e + 1 + n;
        for stop_after in [
            e + 5,
            payments - 5,
            payments + 1 + body.vertices().len() + 10,
        ] {
            let (got, used) = whole(u64::MAX, Some(stop_after));
            assert!(matches!(got, Err(InsertError::Stopped)), "{stop_after}");
            assert!(used < work, "{stop_after}: {used}");
        }
        for limit in [work / 4, work * 3 / 4, work - 1] {
            let (got, used) = whole(limit, None);
            assert!(matches!(got, Err(InsertError::Exhausted(_))), "{limit}");
            assert!(used <= limit + 2 * e as u64, "{limit}: {used}");
        }
    }

    /// [`found`] on its own under `limit` units, the stop set at its payment after `stop_after`
    /// more: how many passes, and the work.
    fn finds(
        body: &Brep,
        peak: f64,
        limit: u64,
        stop_after: Option<usize>,
    ) -> (Result<usize, InsertError>, u64) {
        finds_asked(body, &front(body, peak), limit, stop_after)
    }

    /// [`finds`] for `asks`.
    fn finds_asked(
        body: &Brep,
        asks: &[BlendAsk],
        limit: u64,
        stop_after: Option<usize>,
    ) -> (Result<usize, InsertError>, u64) {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        // as the blend asks it: the edges cut at the law's breaks, the law placed on them
        let cut = crate::law_split::cut(body, asks, &mut cx).unwrap().unwrap();
        let tol = Length::from_mm(doc.resolution().approx().mm());
        let mut free = Budget::unlimited();
        let plan = crate::plan::plan(&cut.body, &cut.asks, tol, &mut free, &stop).unwrap();
        if let Some(k) = stop_after {
            *STOPS.lock().unwrap() = Some((key(&stop), k));
        }
        let mut budget = Budget::new(limit);
        let got = found(&cut.body, &plan, &cut.asks, &cx, &mut budget);
        let passes = got.map(|f| f.map_or(0, |f| f.passes.len()));
        (passes, budget.used())
    }

    /// The blend under `limit` units and `opts`, the step past the column of the kind `fails`, after
    /// so many others of it, failing with a defect: its work, which is all the call charged.
    fn blends(
        body: &Brep,
        peak: f64,
        opts: &BlendOptions,
        limit: u64,
        stop: &Stop,
    ) -> Result<u64, InsertError> {
        blended(body, peak, opts, limit, stop).map(|(work, _)| work)
    }

    /// [`blends`], with what came of it: the faces' surfaces and the edges' shapes, the accuracy
    /// each edge and vertex states with its basis, and what is owed.
    fn blended(
        body: &Brep,
        peak: f64,
        opts: &BlendOptions,
        limit: u64,
        stop: &Stop,
    ) -> Result<(u64, Vec<String>), InsertError> {
        blended_by(body, &front(body, peak), opts, limit, stop)
    }

    /// [`blended`] by `asks`.
    fn blended_by(
        body: &Brep,
        asks: &[BlendAsk],
        opts: &BlendOptions,
        limit: u64,
        stop: &Stop,
    ) -> Result<(u64, Vec<String>), InsertError> {
        let doc = Document::default();
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_budget(limit);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let done = crate::blend_step(body, asks, opts, &mut cx)?;
        let (made, report) = (&done.done.body, &done.done.report);
        assert_eq!(report.work, scratch.charged());
        assert!(report.work <= limit, "{} of {limit}", report.work);
        let mut out = shapes(made);
        out.extend(made.edges().map(|e| format!("{:?}", e.accuracy())));
        out.extend(made.vertices().map(|v| format!("{:?}", v.accuracy())));
        out.push(format!("{:?}", report.warnings));
        Ok((report.work, out))
    }

    fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
        let p = Point2::new;
        let at = [
            p(lo[0], lo[1]),
            p(hi[0], lo[1]),
            p(hi[0], hi[1]),
            p(lo[0], hi[1]),
        ];
        let sides = (0..4).map(|k| Segment::line(at[k], at[(k + 1) % 4]));
        let doc = Document::default();
        let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(lo[2]), Length::from_mm(hi[2]));
        extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// The plate on a base before a wall at y 9 with a ledge at z 13, and the chamfer of 3.5 asked
    /// between those two.
    fn before_a_ledge() -> (Brep, BlendAsk) {
        let doc = Document::default();
        let mut body = plate(1, 0);
        for part in [
            cuboid([-5.0, -5.0, -5.0], [45.0, 14.0, 0.0]),
            cuboid([-5.0, 9.0, -5.0], [45.0, 14.0, 18.0]),
            cuboid([-5.0, 5.5, 13.0], [45.0, 14.0, 18.0]),
        ] {
            let mut plain = PlainCx::new();
            let done = scx_boolean::boolean(&body, &part, BooleanOp::Union, &mut plain.cx(&doc));
            body = done.unwrap().body;
        }
        let edge = body.edges().find(|e| {
            let on = |v| {
                let p = body.vertex(v).unwrap().point();
                (p.y - 9.0).abs() < 1e-9 && (p.z - 13.0).abs() < 1e-9
            };
            e.ends().into_iter().all(on)
        });
        let ask = BlendAsk {
            edges: vec![edge.unwrap().id()],
            size: Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(3.5))),
            section: Kind::Chord,
        };
        (body, ask)
    }

    /// Beside a ledge's chamfer the cut is made short of it. The work reported is all the call
    /// charged; a grant well short of it runs out, and a stop at any payment is the answer.
    #[test]
    fn a_cut_short_of_a_ledges_chamfer_is_paid_for() {
        let (body, other) = before_a_ledge();
        let mut asks = front(&body, 5.5);
        asks.push(other);
        let opts = BlendOptions::default();
        let run = |limit, stop: &Stop| blended_by(&body, &asks, &opts, limit, stop);
        let (work, made) = run(u64::MAX, &Stop::new()).unwrap();
        assert_eq!(run(work + work / 2, &Stop::new()).unwrap().1, made);
        for limit in [work / 3, work * 3 / 4, work * 9 / 10] {
            let e = run(limit, &Stop::new()).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
        }
        let stop = Stop::new();
        let steps = super::super::tests::steps(&stop, "pay", || {
            run(u64::MAX, &stop).unwrap();
        });
        for k in [0, steps / 2, steps - 1] {
            let stop = Stop::new();
            let _set = fail_after(&stop, ("pay", k));
            let e = run(u64::MAX, &stop).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Cancelled, "{k} of {steps}: {e:?}");
        }
    }

    /// The ledge's chamfer against fills in three places: one an edge of it runs in, one it only passes and
    /// one far off, in either order. Only the first is reached, and not by a chain's own blend. The
    /// look runs on the grant it uses, not on one less, and a stop ends it.
    #[test]
    fn a_fill_another_blend_comes_on_is_told() {
        let (body, other) = before_a_ledge();
        let edge = other.edges[0];
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let opts = BlendOptions::default();
        let got = crate::blend_step(&body, &[other], &opts, &mut plain.cx(&doc)).unwrap();
        let (out, made, corners) = (&got.done.body, &got.made, &got.corners);
        let into = cuboid([10.0, 8.0, 2.0], [30.0, 9.5, 12.0]);
        let under = cuboid([10.0, 5.0, 2.0], [20.0, 8.25, 10.0]);
        let far = cuboid([10.0, -20.0, 2.0], [20.0, -15.0, 10.0]);
        let look = |fills: &[Brep], own: &[EdgeId], limit: u64, stop: &Stop| {
            let settings = Settings::new().with_budget(limit);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let mut m = Meter::new(&cx, 0, true, None).unwrap();
            let own = own.iter().copied().collect();
            let fills = [fills.to_vec()];
            let told = reached(out, (made, corners), (&body, &own), &fills, &mut m, &mut cx);
            (told, m.used())
        };
        let free = |fills: &[Brep], own: &[EdgeId]| look(fills, own, u64::MAX, &Stop::new());
        let all = [under.clone(), far.clone(), into.clone()];
        let back = [into, far.clone(), under.clone()];
        assert!(free(&all, &[]).0.unwrap() && free(&back, &[]).0.unwrap());
        assert!(!free(&all, &[edge]).0.unwrap());
        let clear = [under, far];
        let (told, work) = free(&clear, &[]);
        assert!(!told.unwrap());
        assert!(!look(&clear, &[], work, &Stop::new()).0.unwrap());
        let e = look(&clear, &[], work - 1, &Stop::new()).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
        let stop = Stop::new();
        stop.set();
        let e = look(&clear, &[], u64::MAX, &stop).0.unwrap_err();
        assert!(matches!(e, InsertError::Stopped), "{e:?}");
        let stop = Stop::new();
        *STOPS.lock().unwrap() = Some((key(&stop), 3));
        let (got, used) = look(&clear, &[], u64::MAX, &stop);
        assert_eq!(got.unwrap_err().kind(), ErrorKind::Cancelled);
        assert!(used < work, "{used} of {work}");
    }

    /// A top with 2 `n` slanted sides, whose lines the rail's feet pass, and `n` holes, but no foot
    /// over an edge: looked for at each, and nothing is found. Twice the sides cost twice the work;
    /// so do twice the links on the one top, which is read once.
    #[test]
    fn a_late_miss_costs_by_the_sides_and_the_links() {
        let work = |parts, teeth| {
            let (got, work) = finds(&plate(parts, teeth), 5.5, u64::MAX, None);
            assert_eq!(got.unwrap(), 0);
            work as f64
        };
        let [a, b, c] = [16, 32, 64].map(|n| work(1, n));
        assert!(c - b < 2.2 * (b - a), "{a} {b} {c}");
        let [a, b, c] = [4, 8, 16].map(|n| work(n, 4));
        assert!(c - b < 2.6 * (b - a), "{a} {b} {c}");
    }

    /// Under each lesser grant the search ends as exhausted, at most one block past it, and a stop
    /// set at any of its payments ends it there.
    #[test]
    fn a_short_grant_or_a_stop_ends_the_search() {
        for (body, passes) in [(plate(1, 0), 1), (plate(1, 6), 0)] {
            let (got, work) = finds(&body, 5.5, u64::MAX, None);
            assert_eq!(got.unwrap(), passes);
            assert_eq!(finds(&body, 5.5, work, None).0.unwrap(), passes);
            for k in 0..6 {
                let limit = work * k / 6;
                let (got, used) = finds(&body, 5.5, limit, None);
                let e = got.unwrap_err();
                assert!(matches!(e, InsertError::Exhausted(_)), "{limit}: {e:?}");
                assert!(used < limit + 500, "{limit}: {used}");
            }
            for k in [0, 5, 60, 300] {
                let (got, used) = finds(&body, 5.5, u64::MAX, Some(k));
                assert!(matches!(got, Err(InsertError::Stopped)), "{k}: {got:?}");
                assert!(used < work, "{k}: {used}");
            }
        }
    }

    /// The work reported is all the call charged ([`blends`]), where the round is carried on, where
    /// nothing is passed and where the search found nothing late; a grant short of it runs out.
    #[test]
    fn the_balance_holds_when_the_route_declines_too() {
        let opts = BlendOptions::default();
        for (body, peak) in [(plate(1, 0), 5.5), (plate(1, 0), 4.0), (plate(1, 6), 5.5)] {
            let work = blends(&body, peak, &opts, u64::MAX, &Stop::new()).unwrap();
            blends(&body, peak, &opts, work + work / 2, &Stop::new()).unwrap();
            for limit in [work / 3, work * 3 / 4] {
                let e = blends(&body, peak, &opts, limit, &Stop::new()).unwrap_err();
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
            }
        }
    }

    /// The work reported need not suffice as a grant (row PF11318: the blend on the filled part
    /// spends more where less is left): on it, on one less, and on a few near it, the round is the
    /// same with the same debts, for no more than the grant, or the grant is exhausted.
    #[test]
    fn a_grant_near_the_reported_work_gives_the_same_round_or_runs_out() {
        let (body, opts) = (plate(1, 0), BlendOptions::default());
        let (work, round) = blended(&body, 5.5, &opts, u64::MAX, &Stop::new()).unwrap();
        let near = [work - 1, work, work + work / 100, work + work / 20];
        let got = near.map(
            |limit| match blended(&body, 5.5, &opts, limit, &Stop::new()) {
                Ok((_, made)) => {
                    assert_eq!(made, round, "{limit} of {work}: another round");
                    true
                }
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {work}: {e:?}");
                    false
                }
            },
        );
        println!("grants of {work}: {got:?}");
        assert!(got[3], "a twentieth over {work} is enough");
        let (_, wide) = blended(&body, 5.5, &opts, work + work / 2, &Stop::new()).unwrap();
        assert_eq!(wide, round);
    }

    /// On a part said to be filled already a rail that passes an edge is refused by name, and no
    /// second column is made; one that passes none is blended.
    #[test]
    fn no_column_is_made_on_a_filled_part() {
        let filled = BlendOptions {
            past_side: PastSide::Filled,
            ..BlendOptions::default()
        };
        let stop = Stop::new();
        let column = fail_after(&stop, ("make", 0));
        let e = blends(&plate(1, 0), 5.5, &filled, u64::MAX, &stop).unwrap_err();
        assert!(column.waits(), "a column was made");
        assert!(
            matches!(
                e,
                InsertError::Unrolled {
                    why: RollWhy::Partway,
                    ..
                }
            ),
            "{e:?}"
        );
        blends(&plate(1, 0), 4.0, &filled, u64::MAX, &Stop::new()).unwrap();
    }

    /// The steps past the column failing in turn with a defect: the defect is the answer, with its
    /// cause, not a refusal of the round and not another route's body.
    #[test]
    fn a_defect_at_each_step_is_the_answer() {
        let (body, opts) = (plate(1, 0), BlendOptions::default());
        let fails = |what: &'static str, after: usize| {
            let stop = Stop::new();
            let step = fail_after(&stop, (what, after));
            let got = blends(&body, 5.5, &opts, u64::MAX, &stop);
            if step.waits() {
                got.unwrap();
                return false;
            }
            let e = got.unwrap_err();
            let named = match &e {
                InsertError::OverOpening { cause, .. } => match **cause {
                    OverOpeningWhy::Boolean(_) => "boolean",
                    OverOpeningWhy::Make(_) => "make",
                    OverOpeningWhy::Bodyq(_) => "bodyq",
                    OverOpeningWhy::Merge(_) => "merge",
                    OverOpeningWhy::Plan(_) => "plan",
                },
                InsertError::Full => "blend",
                _ => "another",
            };
            assert_eq!(named, what, "{after}: {e:?}");
            true
        };
        assert!(fails("blend", 0) && fails("bodyq", 0));
        // each of the others in turn: the solids, the Booleans before and after the blend, and the
        // merges of the filled part and of the cut one
        for (what, least) in [("make", 1), ("boolean", 3), ("merge", 4)] {
            let count = (0..100).take_while(|&k| fails(what, k)).count();
            assert!(count >= least, "{what}: {count}");
        }
    }
}
