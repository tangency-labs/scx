// Written for solidcorex. Apache-2.0.
//! The solids of a body that a blend's tool can reach and no pick is on, set aside while the tool
//! joins to or cuts the rest, and put back as they were (row `PF8811`).
//!
//! A tool takes what stands in it, whoever's it is. So the solids whose box meets a tool's are
//! parted from the body first ([`apart`]), the tool works on what is left, and they are joined
//! beside the result ([`Parts::put_back`]), each face, edge and vertex told as the one it was.
//!
//! **Nothing goes unsaid.** [`scx_brep::Brep::part`] keeps solids alone: a sheet, a wire or a lone
//! vertex in space is on neither side of a split (row `PF8677`). So every face, edge and vertex of
//! the body is looked for on one side or the other, and where one is on neither the answer is
//! [`Apart::Loose`], for the caller to refuse by name; so also where such a one is in a tool's reach
//! itself. With all of them clear of the tools, the body is worked on whole.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, PointClass, classify_point_under};
use scx_boolean::{BooleanDefect, BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, EntityChanges, FaceSide, Origin, Origins, PartError,
    RegionId, ShellId, ShellRecord, VertexId, VertexRecord,
};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Exhausted};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;

use crate::balance::{nested, noted, on_balance};
use crate::crease::CreaseError;
use crate::insert::{Blended, InsertError};

/// What [`apart`] answers.
pub(crate) enum Apart {
    /// Nothing but the picked solids is in the tools' reach: the body is worked on as it is.
    Whole,
    /// The others in reach are set aside.
    Aside(Box<Parts>),
    /// One in reach touches a solid that is not, or shares a cavity with it, or the body lists what
    /// an import left out, which each side of a split would list again.
    Joined,
    /// A sheet, a wire or a lone vertex is in reach, or would be lost by the split.
    Loose,
}

/// What stands in the way of a blend's tools ([`in_the_way`]).
pub(crate) enum Way {
    /// No other solid stands in one.
    Clear,
    /// Those near one are set aside.
    Aside(Box<Parts>),
    /// One does and is not set aside ([`Apart::Joined`], [`Apart::Loose`]).
    Held,
}

/// Which solids of `body` with no `picked` edge stand in one of `tools`, set aside where one does.
/// One that only has its box in reach leaves the body whole, its ids as they are.
///
/// perf: PF9243: a body of one solid is counted and no more; of several, their boxes are read, and
/// where one meets a tool's, one part of the body and one Boolean of it a tool.
///
/// The Booleans are on `budget` ([`crate::balance`]).
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn in_the_way(
    body: &Brep,
    picked: &impl Fn(EdgeId) -> bool,
    tools: &[&Brep],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Way, BooleanError> {
    if body.lumps().nth(1).is_none() {
        return Ok(Way::Clear);
    }
    let tol = cx.doc.resolution().zone().mm();
    let boxes: Vec<_> = tools.iter().map(|t| t.bounding_box()).collect();
    let apart_from = |at: Option<Extent3d>, tool: Option<Extent3d>| matches!((at, tool), (Some(at), Some(tool)) if at.are_disjoint(&tool, tol));
    let near = |at| boxes.iter().any(|&tool| !apart_from(at, tool));
    let reached: Vec<RegionId> = reached(body, picked, near).into_iter().collect();
    if reached.is_empty() {
        return Ok(Way::Clear);
    }
    let Ok((others, _)) = body.part(&reached, cx.doc) else {
        return Ok(Way::Held);
    };
    let mut stands = false;
    for tool in tools {
        stands = match booled((&others, tool, BooleanOp::Intersect), budget, cx) {
            Ok(met) => met.body.faces().next().is_some(),
            Err(e) if crate::carry_on::stops(e.kind()) => return Err(e),
            // not told: as one that does
            Err(_) => true,
        };
        if stands {
            break;
        }
    }
    if !stands {
        return Ok(Way::Clear);
    }
    Ok(match apart(body, picked, &boxes, cx) {
        Apart::Whole => Way::Clear,
        Apart::Aside(parts) => Way::Aside(parts),
        Apart::Joined | Apart::Loose => Way::Held,
    })
}

/// `tool`, made for the pick `edge`, cut from the solid that edge is on: another that stands in it is
/// set aside meanwhile and put back as it was. `None` where it cannot be ([`Way::Held`]).
///
/// # Errors
///
/// The Boolean's.
pub(crate) fn cut(
    body: &Brep,
    edge: EdgeId,
    tool: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<NoItems>>, BooleanError> {
    cut_of(body, &|e| e == edge, tool, budget, cx)
}

/// `a` with `b` by `op`, on `budget`.
///
/// # Errors
///
/// The Boolean's.
fn booled(
    (a, b, op): (&Brep, &Brep, BooleanOp),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    on_balance(
        budget,
        cx,
        |cx| boolean(a, b, op, cx),
        |r| r.as_ref().map_or(0, |d| d.report.work),
    )
    .map_err(|Exhausted { limit }| BooleanError::Exhausted { limit })?
}

/// [`cut`] from the solid the `picked` edges are on, its Booleans on `budget`.
///
/// # Errors
///
/// The Boolean's.
pub(crate) fn cut_of(
    body: &Brep,
    picked: &impl Fn(EdgeId) -> bool,
    tool: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<NoItems>>, BooleanError> {
    let op = BooleanOp::Subtract;
    let parts = match in_the_way(body, picked, &[tool], budget, cx)? {
        Way::Clear => return booled((body, tool, op), budget, cx).map(Some),
        Way::Held => return Ok(None),
        Way::Aside(parts) => parts,
    };
    let mut done = booled((&parts.part, tool, op), budget, cx)?;
    Ok(match parts.put_back(&done.body, &mut done.changes, cx) {
        Ok(body) => {
            done.body = body;
            Some(done)
        }
        // no one body of the two: as one that cannot be set aside
        Err(_) => None,
    })
}

/// What a route builds (`again`) of `body` without the solids no `picked` edge is on that its tools'
/// `boxes` reach, those put back as they were; `None` where there is none to set aside, and the
/// route goes on as it is. Its tools take what stands in them out and join it back, made anew: here
/// it stays itself.
///
/// What cannot be set aside ([`Apart::Joined`], [`Apart::Loose`]) goes the route's own way, and is
/// read once the blend is made ([`others_stay`]); so does a piece of the picked edge itself, where the
/// blend `adds` material over an opening ([`goes_on`]).
///
/// perf: PF9243: a body of several solids only: the tools' boxes against theirs, and where one is
/// met, a foot an edge of it on each pick, and the route planned again on the rest; one Boolean more where the blend `adds` material.
///
/// # Errors
///
/// `again`'s; [`InsertError::InTheWay`] where what the blend adds runs into one set aside.
#[allow(clippy::option_option)] // nothing to set aside / the route gives nothing / its blend
pub(crate) fn around(
    body: &Brep,
    picked: &[EdgeId],
    boxes: &[Option<Extent3d>],
    adds: bool,
    cx: &mut Cx<'_>,
    again: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Option<Blended>, InsertError>,
) -> Result<Option<Option<Blended>>, InsertError> {
    if body.lumps().nth(1).is_none() {
        return Ok(None);
    }
    let Apart::Aside(parts) = apart(body, &|e| picked.contains(&e), boxes, cx) else {
        return Ok(None);
    };
    if adds && goes_on(body, picked, &parts.rest, cx)? {
        return Ok(None);
    }
    let Some(mut made) = again(&parts.part, cx)? else {
        return Ok(Some(None));
    };
    if adds && let Some(&edge) = picked.first() {
        let blocked = Err(InsertError::InTheWay { edge });
        // on what the blend left, and in its report
        let mut budget = cx.budget();
        budget.record_counted(made.done.report.work);
        let met = nested(&mut budget, cx, |cx| {
            boolean(&made.done.body, &parts.rest, BooleanOp::Intersect, cx)
        });
        made.done.report.work = budget.charged();
        match met {
            Ok(met) if met.body.faces().next().is_none() => {}
            Err(e) if crate::carry_on::stops(e.kind()) => {
                return Err(crate::carry_on::stopped(e.kind(), cx));
            }
            Ok(_) | Err(_) => return blocked,
        }
    }
    made.done.body = parts.put_back(&made.done.body, &mut made.done.changes, cx)?;
    Ok(Some(Some(made)))
}

/// Whether an edge of `rest` lies on the curve of a `picked` edge of `body` carried on, by its
/// middle: a piece of the edge the opening parts, a sliver between two bites (row `PF8589`), which
/// the route reads for itself and refuses by name where nobody picked it.
///
/// # Errors
///
/// A spent budget or a stop.
fn goes_on(
    body: &Brep,
    picked: &[EdgeId],
    rest: &Brep,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    noted(&mut cx.budget(), cx, |budget, cx| {
        for &e in picked {
            let Some(EdgeShape::Curve { curve, .. }) = body.edge(e).map(scx_brep::Edge::shape)
            else {
                continue;
            };
            for at in rest.edges().map(scx_brep::Edge::id) {
                // an edge collapsed to a point is no piece of one
                let Some(at) = crate::past_opening::edge_middle(rest, at) else {
                    continue;
                };
                match curve.invert_within(at, None, budget, cx.stop) {
                    Ok(inv) if inv.foot().distance > tol => {}
                    Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                    Err(CurveError::Stopped) => return Err(InsertError::Stopped),
                    // not told: as one that does
                    Ok(_) | Err(_) => return Ok(true),
                }
            }
        }
        Ok(false)
    })
}

/// Whether all that no `picked` edge is on is in `out`, a blend of `body`, as it was: the
/// sheets, wires and lone vertices in space ([`keeps_loose`]), and each solid that touches no other,
/// as a solid with the corners and as many faces it had.
///
/// Read by places, not by ids: a route that cuts a solid out and joins it back makes it anew.
///
/// **A last look, no proof.** What keeps a solid is that it is set aside. Not seen here: a solid that
/// touches another, one of the same faces, corners and box but another curved shape, and which of
/// two alike stands for which; so also a sheet or a wire beside one with the same box.
///
/// perf: PF9243: every finished blend: its solids counted; of several, the faces and corners of
/// those with no pick read before, and of all after.
pub(crate) fn others_stay(body: &Brep, picked: &impl Fn(EdgeId) -> bool, out: &Brep) -> bool {
    if !keeps_loose(body, picked, out) {
        return false;
    }
    if body.lumps().nth(1).is_none() {
        return true;
    }
    let tol = body.resolution().approx().mm();
    let touching: BTreeSet<RegionId> = body
        .region_contacts()
        .iter()
        .flat_map(|c| c.regions)
        .collect();
    let others = reached(body, picked, |_| true);
    let mut now: Vec<Shape> = Vec::new();
    for r in others.difference(&touching) {
        let was = Shape::of(body, *r);
        if now.is_empty() {
            now = out.lumps().map(|r| Shape::of(out, r)).collect();
        }
        if !now.iter().any(|n| was.is(n, tol)) {
            return false;
        }
    }
    true
}

/// A solid's faces counted, its box and its corners.
struct Shape {
    faces: usize,
    at: Option<Extent3d>,
    corners: Vec<Point3>,
}

impl Shape {
    fn of(body: &Brep, lump: RegionId) -> Self {
        let mut faces = 0;
        let mut at = None;
        let mut on = BTreeSet::new();
        for (f, _) in body
            .region(lump)
            .into_iter()
            .flat_map(scx_brep::Region::shells)
            .flat_map(scx_brep::Shell::faces)
        {
            let b = f.bounding_box();
            at = if faces == 0 {
                b
            } else {
                at.zip(b).map(|(a, b): (Extent3d, Extent3d)| a.union(b))
            };
            faces += 1;
            on.extend(f.uses().flat_map(|u| u.edge().ends()));
        }
        let corners = on
            .into_iter()
            .filter_map(|v| body.vertex(v).map(scx_brep::Vertex::point))
            .collect();
        Self { faces, at, corners }
    }

    /// Whether `other` is this one, each corner within `tol` of one of its.
    fn is(&self, other: &Self, tol: f64) -> bool {
        let near = |a: Point3, b: Point3| a.distance(b) <= tol;
        self.faces == other.faces
            && self.corners.len() == other.corners.len()
            && match (self.at, other.at) {
                (Some(a), Some(b)) => near(a.min(), b.min()) && near(a.max(), b.max()),
                (a, b) => a.is_none() && b.is_none(),
            }
            && self
                .corners
                .iter()
                .all(|p| other.corners.iter().any(|q| near(*p, *q)))
    }
}

/// Whether `out` has a sheet, wire or lone vertex in the box of each one `body` has in space: a Boolean writes them anew, under new ids. Not what hangs together with a `picked` edge: the
/// sheet a blend is on is what it changes.
///
/// perf: PF9243: a body with nothing in space is looked through once; another walks its edges and
/// faces once.
fn keeps_loose(body: &Brep, picked: &impl Fn(EdgeId) -> bool, out: &Brep) -> bool {
    if in_space(body, &BTreeSet::new()).next().is_none() {
        return true;
    }
    let own = connected(body, picked);
    let mut had = in_space(body, &own);
    let tol = body.resolution().approx().mm();
    let now: Vec<Option<Extent3d>> = in_space(out, &BTreeSet::new()).collect();
    let is = |was: Option<Extent3d>, now: &Option<Extent3d>| match (was, now) {
        (Some(a), Some(b)) => a.min().distance(b.min()) <= tol && a.max().distance(b.max()) <= tol,
        (a, b) => a.is_none() && b.is_none(),
    };
    had.all(|was| now.iter().any(|now| is(was, now)))
}

/// Whether `f` is a sheet's: no solid on either side.
fn in_no_solid(f: &scx_brep::Face<'_>) -> bool {
    !FaceSide::BOTH
        .iter()
        .any(|&s| f.shell(s).region().is_solid())
}

/// A body in two.
pub(crate) struct Parts {
    /// The body without the solids set aside.
    pub(crate) part: Brep,
    /// Those.
    pub(crate) rest: Brep,
}

/// The lone vertices in the space about a body's solids and in their hollows, set aside while a tool
/// cuts.
pub(crate) struct Points {
    /// The body without them.
    pub(crate) part: Brep,
    /// Those, each with whether it is in a hollow.
    points: Vec<(VertexId, VertexRecord, bool)>,
}

/// `body` without the lone vertices in the space about it and in its hollows, and those; `None` where
/// there is none. A tool that cuts goes on past the material into that space, and a vertex there
/// bounds none of it.
///
/// perf: a unit for each shell of the body and for each [`SLOTS`] ids of one, removed ones too, one for
/// each vertex taken out, and the copy ([`copied`]).
///
/// # Errors
///
/// [`InsertError::Finish`], where the body without them does not finish; a spent budget or a stop.
pub(crate) fn points(
    body: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Points>, InsertError> {
    let mut shells = Vec::new();
    for slot in 0..body.shell_slots() {
        if slot % SLOTS == 0 {
            cx.stop.check()?;
            budget.charge(1)?;
        }
        let Some(s) = body.shell(ShellId::from_raw(slot as u32)) else {
            continue;
        };
        cx.stop.check()?;
        budget.charge(1)?;
        if !s.region().is_solid() && s.lone_vertices().len() != 0 {
            shells.push(s);
        }
    }
    if shells.is_empty() {
        return Ok(None);
    }
    let mut points = Vec::new();
    for s in &shells {
        let hollow = !s.region().is_outside();
        for v in s.lone_vertices() {
            cx.stop.check()?;
            budget.charge(1)?;
            points.push((v.id(), v.record().clone(), hollow));
        }
    }
    copied(body, budget, cx)?;
    let mut draft = body.edit();
    for s in shells {
        if s.faces().next().is_none() && s.wires().len() == 0 {
            draft.remove_shell(s.id());
        } else if let Some(rec) = draft.shell_mut(s.id()) {
            rec.lone_vertices.clear();
        }
    }
    for (v, _, _) in &points {
        draft.remove_vertex(*v);
    }
    let (part, _) = draft
        .finish(cx.doc)
        .map_err(crate::pole_fault::unfinished(cx.doc.resolution()))?;
    Ok(Some(Points { part, points }))
}

impl Points {
    /// `done`, cut from the part by `changes`, with the vertices again, each told in `changes` as the
    /// one it was. Space only grows in a cut, so they are in it still; one in a hollow is looked up,
    /// as a hollow may have another id now, for the blend of `chain`. `None` where that finds no space
    /// at one.
    ///
    /// # Errors
    ///
    /// [`InsertError::Full`] and [`InsertError::Finish`], where the two are not made one body; a spent
    /// budget, a stop or a defect of the look.
    pub(crate) fn put_back(
        self,
        done: &Brep,
        changes: &mut Changes,
        chain: usize,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Brep>, InsertError> {
        copied(done, budget, cx)?;
        let mut draft = done.edit();
        let mut now = BTreeMap::new();
        for (was, rec, hollow) in self.points {
            cx.stop.check()?;
            budget.charge(1)?;
            let region = if hollow {
                let Some(r) = space_at(done, rec.point, chain, budget, cx)? else {
                    return Ok(None);
                };
                r
            } else {
                RegionId::OUTSIDE
            };
            let v = draft.add_vertex(rec).map_err(|_| InsertError::Full)?;
            let mut shell = ShellRecord::new(region);
            shell.lone_vertices.push(v);
            draft.add_shell(shell).map_err(|_| InsertError::Full)?;
            now.insert(was, v);
        }
        let (body, _) = draft
            .finish(cx.doc)
            .map_err(crate::pole_fault::unfinished(cx.doc.resolution()))?;
        let ids = now.keys().copied();
        moved(
            &mut changes.vertices,
            ids,
            |v| now.get(&v).copied(),
            Origin::Vertex,
        );
        Ok(Some(body))
    }
}

/// The slots of a table one unit pays for: one whose entity was removed is only passed over.
const SLOTS: usize = 64;

/// Pays for a copy of `body`'s tables and the check of what is made of them: a unit for each entity, and
/// for each [`SLOTS`] ids, removed ones too.
fn copied(body: &Brep, budget: &mut Budget, cx: &Cx<'_>) -> Result<(), InsertError> {
    let tables = [
        (body.regions().len(), body.region_slots()),
        (body.shells().len(), body.shell_slots()),
        (body.faces().len(), body.face_slots()),
        (body.edges().len(), body.edge_slots()),
        (body.vertices().len(), body.vertex_slots()),
    ];
    for (live, slots) in tables {
        cx.stop.check()?;
        budget.charge((live + slots.div_ceil(SLOTS)) as u64)?;
    }
    Ok(())
}

/// The region with no material that `p` lies in, or that a face it lies on bounds; `None` in material
/// on an edge or a corner, and where
/// that is not told.
fn space_at(
    body: &Brep,
    p: Point3,
    chain: usize,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<RegionId>, InsertError> {
    let space = |r: scx_brep::Region<'_>| (!r.is_solid()).then(|| r.id());
    match classify_point_under(body, p, cx.settings.proofs, budget, cx.stop) {
        Ok(PointClass::In(r)) => Ok(body.region(r).and_then(space)),
        Ok(PointClass::On(Entity::Face(f))) => Ok(body.face(f).and_then(|f| {
            let mut sides = FaceSide::BOTH.iter();
            sides.find_map(|&s| space(f.shell(s).region()))
        })),
        Err(BodyqError::Exhausted { limit }) => Err(InsertError::Exhausted(Exhausted { limit })),
        Err(BodyqError::Cancelled) => Err(InsertError::Stopped),
        Err(cause @ BodyqError::Defect(_)) => Err(InsertError::Crease {
            chain,
            cause: CreaseError::Boolean(BooleanError::Defect(BooleanDefect::Query(cause))),
        }),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// `body` without the solids that no `picked` edge is on and whose box meets one of `tools`' boxes,
/// and those (module docs). A tool with no box (`None`) may be anywhere.
pub(crate) fn apart(
    body: &Brep,
    picked: &impl Fn(EdgeId) -> bool,
    tools: &[Option<Extent3d>],
    cx: &Cx<'_>,
) -> Apart {
    let tol = cx.doc.resolution().zone().mm();
    let near = |at: Option<Extent3d>| {
        tools.iter().any(|tool| match (at, tool) {
            (Some(at), Some(tool)) => !at.are_disjoint(tool, tol),
            _ => true,
        })
    };
    if in_space(body, &BTreeSet::new()).any(near) {
        return Apart::Loose;
    }
    let reached = reached(body, picked, near);
    if reached.is_empty() {
        return Apart::Whole;
    }
    let is = |r: RegionId| reached.contains(&r);
    let touching = body
        .region_contacts()
        .iter()
        .any(|c| is(c.regions[0]) != is(c.regions[1]));
    // a cavity one of each stands on: neither is outside the other
    let nested = body
        .regions()
        .filter(|r| !r.is_solid() && !r.is_outside())
        .any(|r| {
            let mut walls = r
                .shells()
                .flat_map(scx_brep::Shell::faces)
                .map(|(f, side)| is(f.shell(side.other()).region().id()));
            walls
                .next()
                .is_some_and(|first| walls.any(|other| other != first))
        });
    if touching || nested || !body.removed().is_empty() {
        return Apart::Joined;
    }
    let kept: Vec<RegionId> = body.lumps().filter(|&r| !is(r)).collect();
    let reached: Vec<RegionId> = reached.into_iter().collect();
    let (Ok((part, _)), Ok((rest, _))) = (body.part(&kept, cx.doc), body.part(&reached, cx.doc))
    else {
        return Apart::Joined;
    };
    let parts = Parts { part, rest };
    if parts.hold_all(body) {
        Apart::Aside(Box::new(parts))
    } else {
        Apart::Loose
    }
}

/// The solids of `body` that no `picked` edge is on.
pub(crate) fn unpicked(body: &Brep, picked: &impl Fn(EdgeId) -> bool) -> BTreeSet<RegionId> {
    // (no box is asked for: each would walk every face of a solid far off)
    let on = |r: RegionId| {
        (body.region(r).into_iter())
            .flat_map(scx_brep::Region::shells)
            .flat_map(scx_brep::Shell::faces)
            .any(|(f, _)| f.uses().any(|u| picked(u.edge().id())))
    };
    body.lumps().filter(|r| !on(*r)).collect()
}

/// The solids of `body` that no `picked` edge is on and whose box is `near`.
fn reached(
    body: &Brep,
    picked: &impl Fn(EdgeId) -> bool,
    near: impl Fn(Option<Extent3d>) -> bool,
) -> BTreeSet<RegionId> {
    let on = |lump: RegionId| {
        body.region(lump)
            .into_iter()
            .flat_map(scx_brep::Region::shells)
            .flat_map(scx_brep::Shell::faces)
            .map(|(f, _)| f)
    };
    // the box of the whole solid: it may hold a tool that no face of it meets
    let whole = |r: RegionId| {
        on(r)
            .map(scx_brep::Face::bounding_box)
            .reduce(|a, b| Some(a?.union(b?)))
            .flatten()
    };
    body.lumps()
        .filter(|&r| !on(r).any(|f| f.uses().any(|u| picked(u.edge().id()))) && near(whole(r)))
        .collect()
}

/// The vertices that hang together with the `picked` edges of `body`, over edges and faces.
fn connected(body: &Brep, picked: &impl Fn(EdgeId) -> bool) -> BTreeSet<VertexId> {
    let mut links: BTreeMap<VertexId, Vec<VertexId>> = BTreeMap::new();
    let mut link = |[a, b]: [VertexId; 2]| {
        links.entry(a).or_default().push(b);
        links.entry(b).or_default().push(a);
    };
    for e in body.edges() {
        link(e.ends());
    }
    // a face's loops hang together
    for f in body.faces() {
        if let Some(first) = corners(f).next() {
            corners(f).for_each(|v| link([first, v]));
        }
    }
    let mut own = BTreeSet::new();
    let mut next: Vec<VertexId> = body
        .edges()
        .filter(|e| picked(e.id()))
        .flat_map(scx_brep::Edge::ends)
        .collect();
    while let Some(v) = next.pop() {
        if own.insert(v) {
            next.extend(links.get(&v).into_iter().flatten());
        }
    }
    own
}

/// The vertices of `f`'s loops.
fn corners(f: scx_brep::Face<'_>) -> impl Iterator<Item = VertexId> + '_ {
    f.uses().flat_map(|u| u.edge().ends())
}

/// The boxes of what `body` has in space with no solid: its sheets' faces, its wires and its lone
/// vertices, `None` for one with no box; not those with a vertex in `but`.
fn in_space<'a>(
    body: &'a Brep,
    but: &'a BTreeSet<VertexId>,
) -> impl Iterator<Item = Option<Extent3d>> + 'a {
    let sheets = body
        .faces()
        .filter(in_no_solid)
        .filter(|f| !corners(*f).any(|v| but.contains(&v)))
        .map(scx_brep::Face::bounding_box);
    let space = || body.shells().filter(|s| !s.region().is_solid());
    let wires = space()
        .flat_map(scx_brep::Shell::wires)
        .filter(|e| !e.ends().iter().any(|v| but.contains(v)))
        .map(scx_brep::Edge::bounding_box);
    let points = space()
        .flat_map(scx_brep::Shell::lone_vertices)
        .filter(|v| !but.contains(&v.id()))
        .map(scx_brep::Vertex::bounding_box);
    sheets.chain(wires).chain(points)
}

impl Parts {
    /// Whether every face, edge and vertex of `body` is on one side or the other: a part keeps ids.
    fn hold_all(&self, body: &Brep) -> bool {
        let sides = [&self.part, &self.rest];
        body.faces()
            .all(|f| sides.iter().any(|b| b.face(f.id()).is_some()))
            && body
                .edges()
                .all(|e| sides.iter().any(|b| b.edge(e.id()).is_some()))
            && body
                .vertices()
                .all(|v| sides.iter().any(|b| b.vertex(v.id()).is_some()))
    }

    /// `done`, made of the part by `changes`, with what was set aside beside it again: each of its
    /// faces, edges and vertices has a new id and is told in `changes` as the one it was. `done`'s
    /// own ids stay. Nothing here looks whether the two are apart.
    ///
    /// # Errors
    ///
    /// [`InsertError::Full`] and [`InsertError::Finish`], where the two are not made one body.
    pub(crate) fn put_back(
        &self,
        done: &Brep,
        changes: &mut Changes,
        cx: &Cx<'_>,
    ) -> Result<Brep, InsertError> {
        let rest = &self.rest;
        let (body, maps) = scx_brep::compound(&[done, rest], cx.doc).map_err(|e| match e {
            PartError::Unfinished(u) => crate::pole_fault::unfinished(cx.doc.resolution())(u),
            // a table run out: it takes no region and removes none
            _ => InsertError::Full,
        })?;
        if let Some(map) = maps.get(1) {
            let faces = rest.faces().map(scx_brep::Face::id);
            moved(&mut changes.faces, faces, |f| map.face(f), Origin::Face);
            let edges = rest.edges().map(scx_brep::Edge::id);
            moved(&mut changes.edges, edges, |e| map.edge(e), Origin::Edge);
            let vertices = rest.vertices().map(scx_brep::Vertex::id);
            moved(
                &mut changes.vertices,
                vertices,
                |v| map.vertex(v),
                Origin::Vertex,
            );
        }
        Ok(body)
    }
}

/// Each of `ids` told in `c` as gone, and as the origin of the one `now` says it is.
fn moved<I: Copy + Ord>(
    c: &mut EntityChanges<I>,
    ids: impl Iterator<Item = I>,
    now: impl Fn(I) -> Option<I>,
    origin: impl Fn(I) -> Origin,
) {
    for was in ids {
        if let Some(now) = now(was) {
            c.removed.push(was);
            c.created.push((now, Origins::new(vec![origin(was)])));
        }
    }
    c.removed.sort_unstable();
    c.created.sort_unstable();
}

#[cfg(test)]
mod tests;
