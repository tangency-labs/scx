// Written for solidcorex. Apache-2.0.
//! A blend whose band reaches a closed cavity opens into it (row `PF7217`, the pin's
//! `blend/past_voids.rs`, #34856, solidcraft#34666).
//!
//! The part is blended as it is drawn: the blend of the part before the cavity was cut, the
//! cavity then cut again. With `V` the cavity and `B0` the body with `V` filled, the result is
//! `blend(B0) \ V`. Where the band reaches into `V`, the cavity opens into the blend's face;
//! elsewhere the cut gives its walls back where they were.
//!
//! **Decided before the blend** ([`ahead`]), where the pin blends first and takes this route on
//! its refusal ([`crate::BreaksThrough`]). A cavity is taken where its box comes within the
//! blend's reach of an asked edge's box. The reach is how far the two feet lie from the edge at
//! its middle ([`reach`]). It chooses a route and proves nothing: a cavity taken and not
//! touched comes back whole from the cut, and one passed over that the band does meet is
//! refused by the room check ([`crate::room`]) as before.
//!
//! **What a cavity is** here: a region of empty space bounded by one shell, that shell's faces
//! being the whole of the material's shell behind them, and no asked edge on them. A hollow
//! open to the outside is no such region. One that holds material of its own (a ball loose
//! inside) has two shells and stays in the body blended: the pin refuses the blend outright
//! where any cavity of the part holds material; here only a blend that reaches that cavity is
//! refused: by the room check where its band crosses a wall, by the shells' places where it takes
//! the cavity whole ([`crate::nested`], row `PF7378`), as is any cavity passed over.
//!
//! Filling needs no Boolean (the pin's join): the cavity's shells are dropped from the body,
//! and the tool is the same faces with the space they bound made solid. Every id is the
//! body's, so the walls the cut gives back name the walls they were.
//!
//! [`Voids::Keep`] is the pin's `with_voids_kept`: a blend that reaches a cavity is refused, for
//! a caller that answers the refusal with a smaller blend.

use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, Draft, EdgeId, EntityChanges, FaceId, FaceSide, Origin, Region, RegionId,
    ShellId, Tracked, VertexId,
};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Vec3;

use crate::balance::nested;
use crate::keep_features::{KeepError, carry_made, operand_origins};
use crate::pole_fault::unfinished;
use crate::size::Chamfer;
use crate::{BlendAsk, Blended, InsertError, Size};

/// What a blend does where its band reaches a closed cavity inside the part.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum Voids {
    /// The cavity opens into the blend's face.
    #[default]
    Open,
    /// The blend is refused as [`InsertError::BreaksThrough`], naming a size that fits where
    /// one is known: for a caller that answers with a smaller or a tapered blend, and for
    /// designs saved with one.
    Keep,
}

/// A closed cavity: the region, its shell, the material's shell behind it and what they hold.
struct Void {
    region: RegionId,
    /// The cavity's shell, then the material's.
    shells: [ShellId; 2],
    faces: BTreeSet<FaceId>,
    edges: BTreeSet<EdgeId>,
    vertices: BTreeSet<VertexId>,
}

/// The cavities a blend is taken past, in region order; never empty.
pub(crate) struct Reached(Vec<Void>);

/// The cavities of `body` within reach of `asks` (module docs); `None` where there is none.
///
/// # Errors
///
/// A spent budget and a stop, from reading an asked edge.
pub(crate) fn ahead(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &Cx<'_>,
) -> Result<Option<Reached>, InsertError> {
    ahead_along(body, asks, &[], &mut cx.budget(), cx.stop)
}

/// [`ahead`] of a blend that also goes straight on past the ends of its edges, the unit way of each of
/// `runs`, to the end of the part ([`crate::straight_on`]).
///
/// # Errors
///
/// As [`ahead`].
pub(crate) fn ahead_along(
    body: &Brep,
    asks: &[BlendAsk],
    runs: &[(EdgeId, Vec3)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Reached>, InsertError> {
    let hollows: Vec<(RegionId, Extent3d)> = body
        .regions()
        .filter_map(|r| Some((r.id(), hollow(r)?)))
        .collect();
    if hollows.is_empty() {
        return Ok(None);
    }
    let mut near = vec![false; hollows.len()];
    for ask in asks {
        for &edge in &ask.edges {
            let Some(whole) = body.edge(edge).and_then(scx_brep::Edge::bounding_box) else {
                continue;
            };
            let reach = match crate::query::outward(body, edge, budget, stop) {
                Ok([(_, a), (_, b)]) => reach(ask, a.dot(b)),
                Err(crate::TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
                // an edge with no such reading is the blend's to refuse
                Err(_) => f64::INFINITY,
            };
            let whole = runs
                .iter()
                .filter(|(e, _)| *e == edge)
                .fold(whole, |w, &(_, way)| carried_on(body, w, way));
            for ((_, bx), near) in hollows.iter().zip(&mut near) {
                *near |= !whole.are_disjoint(bx, reach);
            }
        }
    }
    // only what is near is read as a cavity: that asks every face of the body
    let reached: Vec<Void> = hollows
        .into_iter()
        .zip(near)
        .filter(|&(_, near)| near)
        .filter_map(|((r, _), _)| void(body, body.region(r)?))
        .filter(|v| {
            !asks
                .iter()
                .any(|a| a.edges.iter().any(|e| v.edges.contains(e)))
        })
        .collect();
    Ok((!reached.is_empty()).then_some(Reached(reached)))
}

/// The box `of` with all that lies along `way` from it within `body`'s own box across.
fn carried_on(body: &Brep, of: Extent3d, way: Vec3) -> Extent3d {
    let across = body
        .bounding_box()
        .map_or(0.0, |b| (b.max() - b.min()).length());
    let by = way * across;
    Extent3d::hull([of.min(), of.max(), of.min() + by, of.max() + by]).unwrap_or(of)
}

/// How far from the edge a blend of `ask` reaches between flat faces whose outward normals make
/// the angle of cosine `along`. With `f` half that angle, a ball of radius `r` rests `r tan f`
/// from the edge, a chord of width `w` ends at `w / (2 cos f)`, setbacks are the distance itself
/// and offsets reach at most `d / cos f`: all within `size / cos f`. A chamfer given by an
/// angle, whose second distance the size does not say, and faces folded back on each other
/// reach without bound.
pub(crate) fn reach(ask: &BlendAsk, along: f64) -> f64 {
    if matches!(ask.size, Size::Chamfer(Chamfer::DistanceAngle { .. })) {
        return f64::INFINITY;
    }
    let half = (0.5 * (1.0 + along)).max(0.0).sqrt();
    if half > 0.0 {
        ask.size.scale().mm() / half
    } else {
        f64::INFINITY
    }
}

/// The box of `r`, an empty space inside the body; `None` where it is none, or a face of it has no
/// box.
fn hollow(r: Region<'_>) -> Option<Extent3d> {
    if r.is_solid() || r.is_outside() {
        return None;
    }
    let mut faces = r.shells().flat_map(scx_brep::Shell::faces);
    let first = faces.next()?.0.bounding_box()?;
    faces.try_fold(first, |w, (f, _)| Some(w.union(f.bounding_box()?)))
}

/// `r`, an empty space ([`hollow`]), as a closed cavity (module docs).
fn void(body: &Brep, r: Region<'_>) -> Option<Void> {
    let mut shells = r.shells();
    let (inner, None) = (shells.next()?, shells.next()) else {
        return None;
    };
    let mut faces = BTreeSet::new();
    let mut edges = BTreeSet::new();
    let mut vertices = BTreeSet::new();
    let mut behind = None;
    for (f, side) in inner.faces() {
        let other = f.shell(match side {
            FaceSide::Front => FaceSide::Back,
            FaceSide::Back => FaceSide::Front,
        });
        if !other.region().is_solid() || *behind.get_or_insert_with(|| other.id()) != other.id() {
            return None;
        }
        faces.insert(f.id());
        for u in f.uses() {
            edges.insert(u.edge().id());
            vertices.extend(u.edge().ends());
        }
    }
    let behind = body.shell(behind?)?;
    let bare = |s: scx_brep::Shell<'_>| s.wires().len() == 0 && s.lone_vertices().len() == 0;
    // nothing else on the material's shell, and no face elsewhere on the cavity's edges or
    // corners
    if !bare(inner)
        || !bare(behind)
        || behind.faces().any(|(f, _)| !faces.contains(&f.id()))
        || body.faces().any(|f| {
            !faces.contains(&f.id())
                && f.uses()
                    .any(|u| u.edge().ends().iter().any(|v| vertices.contains(v)))
        })
    {
        return None;
    }
    Some(Void {
        region: r.id(),
        shells: [inner.id(), behind.id()],
        faces,
        edges,
        vertices,
    })
}

/// Drops `v`'s faces, edges and vertices from `d`.
fn drop_walls(d: &mut Draft, v: &Void) {
    for &f in &v.faces {
        d.remove_face(f);
    }
    for &e in &v.edges {
        d.remove_edge(e);
    }
    for &p in &v.vertices {
        d.remove_vertex(p);
    }
}

fn finished(d: Draft, cx: &Cx<'_>) -> Result<Brep, InsertError> {
    d.finish(cx.doc)
        .map(|(b, _)| b)
        .map_err(unfinished(cx.doc.resolution()))
}

/// `body` with each of `voids` filled.
fn filled(body: &Brep, voids: &[Void], cx: &Cx<'_>) -> Result<Brep, InsertError> {
    let mut d = body.edit();
    for v in voids {
        drop_walls(&mut d, v);
        for s in v.shells {
            d.remove_shell(s);
        }
        d.remove_region(v.region);
    }
    finished(d, cx)
}

/// The cavity `v` of `body` as a solid: its walls alone, the space they bound made solid and
/// the material's side the outside.
fn tool(body: &Brep, v: &Void, cx: &Cx<'_>) -> Result<Brep, InsertError> {
    let mut d = body.edit();
    for f in body.faces().filter(|f| !v.faces.contains(&f.id())) {
        d.remove_face(f.id());
    }
    for e in body.edges().filter(|e| !v.edges.contains(&e.id())) {
        d.remove_edge(e.id());
    }
    for p in body.vertices().filter(|p| !v.vertices.contains(&p.id())) {
        d.remove_vertex(p.id());
    }
    for s in body.shells().filter(|s| !v.shells.contains(&s.id())) {
        d.remove_shell(s.id());
    }
    if let Some(s) = d.shell_mut(v.shells[1]) {
        s.region = RegionId::OUTSIDE;
    }
    if let Some(r) = d.region_mut(v.region) {
        r.solid = true;
    }
    for r in body.regions().filter(|r| r.id() != v.region) {
        d.remove_region(r.id());
    }
    finished(d, cx)
}

/// `body` with `asks` blended by `blend` on it with `reached` filled, and the cavities cut again
/// (module docs).
///
/// # Errors
///
/// `blend`'s, [`InsertError::Kept`] where a cut does not finish, and [`InsertError::Finish`]
/// where the filled body or a cavity's solid is not one.
pub(crate) fn blend_past(
    body: &Brep,
    reached: &Reached,
    blend: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Blended, InsertError>,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let on = filled(body, &reached.0, cx)?;
    let Blended {
        done,
        mut made,
        mut corners,
        ends: _,
    } = blend(&on, cx)?;
    let (mut at, mut changes, mut report) = (done.body, done.changes, done.report);
    // perf: PF7217: one Boolean per cavity in reach, whether the band meets it or not; the
    // pin joins each, blends twice and cuts each again, only where its first blend is refused
    let mut left = cx.budget();
    for v in &reached.0 {
        let first = v.faces.first().copied().unwrap_or(FaceId::from_raw(0));
        let tool = tool(body, v, cx)?;
        let cut = nested(&mut left, cx, |cx| {
            boolean(&at, &tool, BooleanOp::Subtract, cx).map_err(|e| InsertError::Kept {
                face: first,
                cause: KeepError::Boolean(e),
            })
        })?;
        // the tool's walls are the body's own: gone where the cut remade them, and what it
        // made of them comes from them
        let mut mapped =
            operand_origins(cut.changes, |e| vec![Origin::of(e).unwrap_or(Origin::Free)]);
        gone(&mut mapped, v);
        carry_made(&mut made, &mut corners, &mapped, &cut.body);
        changes = changes.then(mapped, &cut.body, |o| o);
        report = report.then(cut.report.kind());
        at = cut.body;
    }
    Ok(Blended::new(Done::new(at, changes, report), made, corners))
}

/// Lists `v`'s walls among what `c` removed: the filled body never held them, so neither the
/// blend's record nor the cut's says so.
fn gone(c: &mut Changes, v: &Void) {
    fn add<I: Tracked + Ord + Copy>(c: &mut EntityChanges<I>, ids: &BTreeSet<I>) {
        c.removed.extend(ids);
        c.removed.sort_unstable();
        c.removed.dedup();
    }
    add(&mut c.faces, &v.faces);
    add(&mut c.edges, &v.edges);
    add(&mut c.vertices, &v.vertices);
}
