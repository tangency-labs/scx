// Written for solidcorex. Apache-2.0.
//! A solid with cavities offset shell by shell (the pin's `offset_executive::by_shell`,
//! tangency-labs/solidcore#3526; row `PF1901`).
//!
//! An offset grows a body by a ball. It is the space outside the body shrunk by the ball and
//! turned inside out. The space outside a solid with cavities is the outside of its outer
//! shell plus the cavities, each apart from the others. A ball (connected) that fits in that
//! space fits in one of its parts, so the space shrinks part by part. The offset is
//! therefore the outer shell's solid offset by the distance, less each cavity's solid offset
//! by minus the distance:
//! - a cavity that shrinks to nothing leaves no hole (its offset is refused as collapsing,
//!   so it is passed over, as the pin passes over an empty one);
//! - a cavity that grows through the outer wall opens it, as the difference makes it;
//! - a difference that leaves nothing is [`OffsetError::NoSolid`].
//!
//! Offsetting every face at once instead moves a cavity's walls past the outer shell's and
//! builds the two inside out: a hollow cube shrunk past half its wall came out as a "solid"
//! of negative volume.
//!
//! **When.** Every face is asked, once, at one distance. The body is one lump (one material
//! region besides the outside) and at least one void. Each void is bounded by one shell, and
//! the material's side of that shell's faces is one shell. That one holds other faces too where
//! the cavity touches a pocket or another cavity along an edge: four faces meet there, and the
//! material goes from the one's walls to the other's across it. No shell has wires or lone
//! vertices. Any other body is offset face by face, as before.
//!
//! **Some faces of a body whose cavity touches** another cavity or the outside at a corner or
//! along an edge, where a face asked ends there (the pin's `by_shell::offset_faces_by_shell`,
//! #39167, row `PF8954`): the two corners at the touch go two ways, and a move of the whole body
//! keeps the one vertex they share. Every shell's solid is moved by itself there too, each face by its
//! own distance. The pin moves the body whole again where that fails; here its refusal stands. Where the
//! cavity then runs along an edge of the other shell the move is refused by both edges
//! ([`parts_from_lines`], row `PF9302`).
//!
//! **Lineage.** The outer solid and each cavity's solid are edits of the body, so they keep
//! its ids. The outer solid's offset follows the body's ids through the edit. A cavity face
//! the difference takes from a cavity's offset is the offset of the body's face it stands
//! for, as the shell's Boolean names its cavity (`crate::shell::own_lineage`).
//!
//! perf: a body with cavities is offset as `1 + cavities` bodies plus a Boolean difference
//! for each cavity that stays. The pin does the same. A body without voids pays one scan of
//! its regions.
//!
//! **A shell inward** is taken shell by shell too ([`shell_by_shell`], the pin's
//! `by_shell::shell_by_shell`, solidcraft#32524, pin #32578, row `PF4579`): inset with every
//! face at once, the wall kept the region between the outer shell's inset and the cavity's,
//! the cavity's own walls were not in the result, and the cavity came back full of material.
//! perf: such a shell is the outer solid's shell, one offset, one intersection and one union
//! per cavity, and one difference per cavity, as in the pin.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanError, BooleanOp, BooleanUnsupported, boolean};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, Fin, Origin, RegionId, ShellId, VertexId,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::edges_meet;
use crate::error::{OffsetDefect, OffsetError};
use crate::faces::asked_faces;
use crate::join::{Join, Offset, offset_faces_by};
use crate::shell::{Shelled, offset_origins, operands_as, solid_boolean};

/// One cavity: its void region, its shell, and the material's shell across its faces.
pub(crate) struct Cavity {
    pub(crate) region: RegionId,
    shell: ShellId,
    inner: ShellId,
    pub(crate) faces: BTreeSet<FaceId>,
}

/// [`cavities_on`] a budget of the settings' limit, its reads noted in the scratch.
pub(crate) fn cavities(body: &Brep, cx: &mut Cx<'_>) -> Result<Vec<Cavity>, OffsetError> {
    let mut budget = cx.budget();
    let found = cavities_on(body, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used());
    found
}

/// The cavities of `body` when it is one lump with voids this takes (module docs); empty
/// otherwise. A body with no void pays nothing for one look at its regions; any other a unit for each void,
/// shell and face, before it is listed, and the stop is polled at each.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
pub(crate) fn cavities_on(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Cavity>, OffsetError> {
    use crate::between::read;
    let mut material = 0_usize;
    let mut voids = Vec::new();
    for r in body.regions() {
        if r.is_outside() {
            continue;
        }
        if r.is_solid() {
            material += 1;
        } else {
            read(budget, 1, stop)?;
            voids.push(r.id());
        }
    }
    if material != 1 || voids.is_empty() {
        return Ok(Vec::new());
    }
    // the shells of each void, and which void a shell is of
    let mut shells: BTreeMap<RegionId, Vec<ShellId>> = BTreeMap::new();
    for s in body.shells() {
        read(budget, 1, stop)?;
        if !s.record().wires.is_empty() || !s.record().lone_vertices.is_empty() {
            return Ok(Vec::new());
        }
        shells.entry(s.region().id()).or_default().push(s.id());
    }
    let mut walls: BTreeMap<ShellId, (BTreeSet<FaceId>, BTreeSet<ShellId>)> = BTreeMap::new();
    for v in &voids {
        match shells.get(v).map(Vec::as_slice) {
            Some(&[shell]) => walls.insert(shell, Default::default()),
            _ => return Ok(Vec::new()),
        };
    }
    for f in body.faces() {
        read(budget, 1, stop)?;
        let [front, back] = f.record().sides;
        for (own, other) in [(front, back), (back, front)] {
            if let Some((faces, inner)) = walls.get_mut(&own) {
                if own == other {
                    return Ok(Vec::new());
                }
                faces.insert(f.id());
                inner.insert(other);
            }
        }
    }
    let mut found = Vec::new();
    for region in voids {
        let shell = shells.get(&region).and_then(|s| s.first()).copied();
        let Some((shell, (faces, inner))) = shell.and_then(|s| walls.remove_entry(&s)) else {
            return Ok(Vec::new());
        };
        let [inner] = inner.into_iter().collect::<Vec<_>>()[..] else {
            return Ok(Vec::new());
        };
        found.push(Cavity {
            region,
            shell,
            inner,
            faces,
        });
    }
    Ok(found)
}

/// Removes from `draft` every edge no face of `faces` (the faces kept) uses, and every vertex
/// no kept edge ends at.
fn drop_unused(draft: &mut scx_brep::Draft, body: &Brep, faces: &BTreeSet<FaceId>) {
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    for f in body.faces().filter(|f| faces.contains(&f.id())) {
        edges.extend(
            f.record()
                .loops
                .iter()
                .flat_map(|l| &l.uses)
                .map(|u| u.edge),
        );
    }
    let mut vertices: BTreeSet<VertexId> = BTreeSet::new();
    for e in body.edges() {
        if edges.contains(&e.id()) {
            vertices.extend(e.geometry().ends);
        } else {
            draft.remove_edge(e.id());
        }
    }
    for v in body.vertices() {
        if !vertices.contains(&v.id()) {
            draft.remove_vertex(v.id());
        }
    }
}

/// `body` without the solid pieces `gone`, each with its faces: their faces, shells and regions
/// removed in one edit, what lies beside them untouched. `None` where a face of them bounds two
/// solids, or a shell of the space beside them is not their own.
///
/// What it reads and edits is charged to `budget`, and the stop polled between the scans.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`]; [`OffsetDefect::Finish`].
pub(crate) fn without_lumps(
    body: &Brep,
    gone: &BTreeMap<RegionId, BTreeSet<FaceId>>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, OffsetError> {
    let own: BTreeSet<FaceId> = gone.values().flatten().copied().collect();
    let mut shells: BTreeSet<ShellId> = BTreeSet::new();
    let mut kept: BTreeSet<FaceId> = BTreeSet::new();
    for f in body.faces() {
        crate::between::read(budget, 1, cx.stop)?;
        if !own.contains(&f.id()) {
            kept.insert(f.id());
            continue;
        }
        let sides = [scx_brep::FaceSide::Front, scx_brep::FaceSide::Back];
        let solid = sides.map(|side| f.shell(side).region().is_solid());
        if solid[0] == solid[1] {
            return Ok(None);
        }
        shells.extend(f.record().sides);
    }
    for f in body.faces() {
        crate::between::read(budget, 1, cx.stop)?;
        if kept.contains(&f.id()) && f.record().sides.iter().any(|s| shells.contains(s)) {
            return Ok(None);
        }
    }
    // The edit reads every edge and vertex, and the finish all that is left.
    let all = body.faces().len() + body.edges().len() + body.vertices().len();
    crate::between::read(budget, all, cx.stop)?;
    let mut d = body.edit();
    for &f in &own {
        d.remove_face(f);
    }
    for &s in &shells {
        d.remove_shell(s);
    }
    for &lump in gone.keys() {
        d.remove_region(lump);
    }
    drop_unused(&mut d, body, &kept);
    crate::between::read(budget, kept.len(), cx.stop)?;
    let made = d.finish(cx.doc);
    made.map(Some)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))
}

/// The solid `body`'s outer shell bounds: every cavity's faces, shells and region removed.
pub(crate) fn outer(
    body: &Brep,
    cavities: &[Cavity],
    cx: &Cx<'_>,
) -> Result<(Brep, Changes), OffsetError> {
    let mut d = body.edit();
    let gone: BTreeSet<FaceId> = cavities
        .iter()
        .flat_map(|c| c.faces.iter().copied())
        .collect();
    for &f in &gone {
        d.remove_face(f);
    }
    // a cavity that touches the outside along an edge has the material's shell in common with it
    let shared: BTreeSet<ShellId> = body
        .faces()
        .filter(|f| !gone.contains(&f.id()))
        .flat_map(|f| f.record().sides)
        .collect();
    let inner: BTreeSet<ShellId> = cavities.iter().map(|c| c.inner).collect();
    for &s in inner.difference(&shared) {
        d.remove_shell(s);
    }
    for c in cavities {
        d.remove_shell(c.shell);
        d.remove_region(c.region);
    }
    let kept: BTreeSet<FaceId> = body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !gone.contains(f))
        .collect();
    drop_unused(&mut d, body, &kept);
    d.finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))
}

/// Cavity `c` of `body` as a solid of its own: its faces alone, its void made material and
/// the material's shell across it a shell of the outside.
pub(crate) fn cavity_solid(body: &Brep, c: &Cavity, cx: &Cx<'_>) -> Result<Brep, OffsetError> {
    let mut d = body.edit();
    for f in body.faces() {
        if !c.faces.contains(&f.id()) {
            d.remove_face(f.id());
        }
    }
    for s in body.shells() {
        if s.id() != c.shell && s.id() != c.inner {
            d.remove_shell(s.id());
        }
    }
    for r in body.regions() {
        if !r.is_outside() && r.id() != c.region {
            d.remove_region(r.id());
        }
    }
    if let Some(r) = d.region_mut(c.region) {
        r.solid = true;
    }
    if let Some(s) = d.shell_mut(c.inner) {
        s.region = RegionId::OUTSIDE;
    }
    drop_unused(&mut d, body, &c.faces);
    d.finish(cx.doc)
        .map(|(b, _)| b)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))
}

/// The one distance of `asks` when they name every face of `body` once; `None` otherwise.
pub(crate) fn one_distance(body: &Brep, asks: &[(FaceId, Length)]) -> Option<Length> {
    let (_, d) = *asks.first()?;
    let named: BTreeSet<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    let every = named.len() == asks.len()
        && named.len() == body.faces().len()
        && body.faces().all(|f| named.contains(&f.id()));
    (every && asks.iter().all(|&(_, x)| x == d)).then_some(d)
}

/// Whether the offset's refusal says the solid offset leaves nothing.
const fn vanishes(e: &OffsetError) -> bool {
    matches!(e, OffsetError::Collapses { .. } | OffsetError::NoSolid)
}

/// Inward past a round's radius (or a strip's width), the faces whose offsets collapse drop
/// and the offset is that of the body without them, as the shell's cavity is (the pin's
/// executive collapsed-face drop, WR-346/WR-464/WR-567, PF1090: `crate::drop`), decided up
/// front from the faces' closed forms; `whole` where nothing drops. Every face of `body` is
/// asked at `d`.
fn dropping(
    body: &Brep,
    asks: &[(FaceId, Length)],
    d: Length,
    join: Join,
    cx: &mut Cx<'_>,
    whole: impl FnOnce(&mut Cx<'_>) -> Result<Done<Offset>, OffsetError>,
) -> Result<Done<Offset>, OffsetError> {
    if join != Join::Extend || d.mm() >= 0.0 {
        return whole(cx);
    }
    let dropped = crate::drop::dropped(body, asks, cx)?;
    crate::shell::after_reading(dropped.read, cx, |cx| {
        if dropped.is_empty() {
            whole(cx)
        } else {
            crate::drop::offset_dropped(body, &dropped, d, cx)
        }
    })
}

/// One shell's solid (the outer solid, or a cavity's turned material) offset whole by `d`:
/// [`dropping`] first, as the pin's executive drops within each shell's offset, else face by
/// face.
fn shell_offset(
    body: &Brep,
    asks: &[(FaceId, Length)],
    d: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    dropping(body, asks, d, join, cx, |cx| {
        offset_faces_by(body, asks, join, cx)
    })
}

/// Whether a cavity of `found` shares a vertex with a face of another shell where a face of
/// `asks` ends (the pin's `by_shell::touches_where_moved`).
fn touch_where_moved(body: &Brep, found: &[Cavity], asks: &[(FaceId, Length)]) -> bool {
    if found.is_empty() {
        return false;
    }
    let mut at: BTreeMap<VertexId, BTreeSet<FaceId>> = BTreeMap::new();
    for e in body.edges() {
        for v in e.geometry().ends {
            at.entry(v).or_default().extend(e.fins().map(|f| f.face));
        }
    }
    let asked: BTreeSet<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    at.values().any(|there| {
        !there.is_disjoint(&asked)
            && found
                .iter()
                .any(|c| !there.is_disjoint(&c.faces) && !there.is_subset(&c.faces))
    })
}

/// One shell's solid with its faces `asks` moved: as it is where none is asked.
fn part_moved(
    part: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    if asks.is_empty() {
        return Ok(Done::new(
            part.clone(),
            Changes::default(),
            Report::empty(0),
        ));
    }
    match one_distance(part, asks) {
        Some(d) => shell_offset(part, asks, d, join, cx),
        None => offset_faces_by(part, asks, join, cx),
    }
}

/// `body` offset as [`offset_faces_by`] does, shell by shell where it is a solid with
/// cavities and every face is asked at one distance, or a face is asked where a cavity touches
/// another shell (module docs). A body without cavities
/// so asked inward with [`Join::Extend`] that is proved the intersection of its faces' sides
/// is the intersection of the moved sides (`crate::terms::inset`, PF1947); one whose faces
/// collapse there drops them first (`crate::drop`, PF1090), as does each shell's solid of a
/// body with cavities.
pub(crate) fn offset_faces_by_shell(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let whole = one_distance(body, asks);
    let found = cavities(body, cx)?;
    if whole.is_none() && !touch_where_moved(body, &found, asks) {
        return offset_faces_by(body, asks, join, cx);
    }
    if let Some(d) = whole
        && found.is_empty()
    {
        return dropping(body, asks, d, join, cx, |cx| {
            // A body proved to be the intersection of its faces' sides, moved inward with the
            // faces extended, is the intersection of the moved sides (PF1947, `crate::terms`).
            // perf: the reading's certificate and the moved term are Booleans: a body the join
            // built before costs about 8x main here (block in ball at 0.5: 33.8M -> 280.7M
            // instructions; cut ball: 3.6M -> 27.6M), still under 0.01x the pin's solid offset.
            if join == Join::Extend
                && d.mm() < 0.0
                && let Some(done) = crate::terms::inset(body, d.mm(), cx)?
            {
                return Ok(done);
            }
            offset_faces_by(body, asks, join, cx)
        });
    }
    // each part below is asked for its own faces only, so a face that is none is refused here
    asked_faces(body, asks).map_err(OffsetError::Faces)?;
    let (solid, cut) = outer(body, &found, cx)?;
    // those of `asks` on the part's own faces, turned for a cavity's solid
    let of = |b: &Brep, turn: f64| -> Vec<(FaceId, Length)> {
        let own = asks.iter().filter(|(f, _)| b.face(*f).is_some());
        own.map(|&(f, d)| (f, Length::from_mm(turn * d.mm())))
            .collect()
    };
    let grown = part_moved(&solid, &of(&solid, 1.0), join, cx)?;
    let mut report: Report<Offset> = grown.report.kind();
    let mut changes = cut.then(grown.changes, &grown.body, |o| o);
    let mut made = grown.body;
    for c in &found {
        let room = cavity_solid(body, c, cx)?;
        let own = of(&room, -1.0);
        let every = room.faces().all(|f| own.iter().any(|a| a.0 == f.id()));
        let shrunk = match part_moved(&room, &own, join, cx) {
            Err(e) if vanishes(&e) && every => continue,
            other => other?,
        };
        report = report.then(shrunk.report.kind());
        let done =
            boolean(&made, &shrunk.body, BooleanOp::Subtract, cx).map_err(OffsetError::Boolean)?;
        report = report.then(done.report.kind());
        let own = operands_as(done.changes, |x| offset_origins(&shrunk.changes, x));
        changes = changes.then(own, &done.body, |o| o);
        made = done.body;
        parts_from_lines(body, &made, &changes, c)?;
        if made.faces().len() == 0 {
            return Err(OffsetError::NoSolid);
        }
    }
    Ok(Done::new(made, changes, report))
}

/// Refuses `made`, which `changes` lead to from `body`, where the last cavity taken out, `c`, touches
/// another shell along a line (row `PF9302`). Where the material either side of the line is joined
/// elsewhere the line would have to open into two edges, and it ends inside a wall, where nothing
/// opens it (`PF9030`): the refusal is the one a cavity gets that stood clear before
/// ([`edges_meet`], `PF9027`), by the input's two edges. Joined elsewhere is read on the cavity's own two
/// walls at the line: each bounds one of the two sides, so they are joined where a way leads from one wall
/// to the other over edges of two faces. A line that alone holds a part stays
/// [`BooleanUnsupported::NonManifold`].
fn parts_from_lines(
    body: &Brep,
    made: &Brep,
    changes: &Changes,
    c: &Cavity,
) -> Result<(), OffsetError> {
    let Some(line) = made.edges().find(|e| e.fins().len() > 2) else {
        return Ok(());
    };
    let faces_from = |f: FaceId| -> Vec<FaceId> {
        changes.faces.origins(f).map_or_else(
            || vec![f],
            |of| {
                let face = |o: &Origin| match *o {
                    Origin::Face(f) | Origin::Offset(Entity::Face(f)) => Some(f),
                    _ => None,
                };
                of.iter().filter_map(face).collect()
            },
        )
    };
    let own: Vec<FaceId> = line
        .fins()
        .map(|f| f.face)
        .filter(|&f| faces_from(f).iter().any(|o| c.faces.contains(o)))
        .collect();
    let joined = matches!(own[..], [one, other] if leads(made, one, other));
    if !joined {
        return Err(OffsetError::Boolean(BooleanError::Unsupported(
            BooleanUnsupported::NonManifold {
                at: Entity::Edge(line.id()),
            },
        )));
    }
    // each shell's own edge at the line is the one its two faces there share in the input
    let others = line.fins().map(|f| f.face).filter(|f| !own.contains(f));
    let others: Vec<FaceId> = others.flat_map(&faces_from).collect();
    let shared = |faces: &[FaceId]| {
        let mut on = body.edges().filter(|e| {
            let fins: Vec<Fin> = e.fins().collect();
            matches!(fins[..], [f, g] if f.face != g.face
                && faces.contains(&f.face)
                && faces.contains(&g.face))
        });
        let edge = on.next().map(scx_brep::Edge::id);
        // more than one: none is told apart
        edge.filter(|_| on.next().is_none())
    };
    let walls: Vec<FaceId> = own.iter().flat_map(|&f| faces_from(f)).collect();
    let edges = [shared(&walls), shared(&others)];
    let round = line.fins().flat_map(|f| faces_from(f.face)).collect();
    Err(edges_meet::meet(body, edges, round))
}

/// Whether a way leads from the face `from` of `b` to `to` over edges of two faces.
fn leads(b: &Brep, from: FaceId, to: FaceId) -> bool {
    let mut beside: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for e in b.edges() {
        if let [f, g] = e.fins().map(|f| f.face).collect::<Vec<_>>()[..] {
            beside.entry(f).or_default().push(g);
            beside.entry(g).or_default().push(f);
        }
    }
    let (mut seen, mut next) = (BTreeSet::from([from]), vec![from]);
    while let Some(f) = next.pop() {
        for &g in beside.get(&f).into_iter().flatten() {
            if seen.insert(g) {
                next.push(g);
            }
        }
    }
    seen.contains(&to)
}

/// What the skin's entity `x` stands for in the body: the skin is the Boolean of a cavity's
/// solid grown (whose changes are `grown`, an edit of the cavity's solid, which keeps the
/// body's ids) and the outer solid (an edit of the body that keeps its ids), as its operand.
/// An entity of the grown cavity is the offset of the body's entity it stands for
/// ([`offset_origins`]); one the Boolean took from the outer solid is a piece of the body's
/// entity of that id; one the Boolean made stands for what it was made from.
fn skin_origins(skin: &Changes, grown: &Changes, x: Entity) -> Vec<Origin> {
    let made = match x {
        Entity::Face(f) => skin.faces.origins(f),
        Entity::Edge(e) => skin.edges.origins(e),
        Entity::Vertex(v) => skin.vertices.origins(v),
        Entity::Region(_) | Entity::Shell(_) => return vec![Origin::Free],
    };
    let Some(made) = made else {
        return offset_origins(grown, x);
    };
    made.iter()
        .flat_map(|&o| match o {
            Origin::Face(f) => offset_origins(grown, Entity::Face(f)),
            Origin::Edge(e) => offset_origins(grown, Entity::Edge(e)),
            Origin::Vertex(v) => offset_origins(grown, Entity::Vertex(v)),
            Origin::Operand(_, y) => Origin::of(y).into_iter().collect(),
            o @ (Origin::Offset(_) | Origin::Free) => vec![o],
        })
        .collect()
}

/// Whether every point of the edge `now` is proved within `zone` of the edge `was`, and then whether
/// the two run against each other; `None` where it is not proved.
///
/// Two lines are read from their own origins and directions, about the old one's origin: each end
/// of `now` in one distance to the nearest point of the old segment, the rounding added, and what
/// lies between the ends is no farther. Of one curve otherwise, what `now` has past an end of `was`
/// lies within `zone` of that end.
fn along(now: &EdgeShape, was: &EdgeShape, zone: f64) -> Option<bool> {
    let (
        EdgeShape::Curve { curve, interval },
        EdgeShape::Curve {
            curve: old,
            interval: over,
        },
    ) = (now, was)
    else {
        return None;
    };
    if let (Curve::Line(l), Curve::Line(o)) = (curve, old) {
        let (d, e, off) = (l.direction(), o.direction(), l.origin() - o.origin());
        let size = |v: Vec3| v.x.abs().max(v.y.abs()).max(v.z.abs());
        let near = |t: f64| {
            let run = d * t;
            let at = off + run;
            // any place on the old segment bounds the distance from above
            let foot = e * (at.dot(e) / e.dot(e)).clamp(over.min(), over.max());
            let rounding = gamma(8) * (size(off) + size(run) + size(foot));
            (at - foot).length() * (1.0 + gamma(8)) + 2.0 * rounding <= zone
        };
        let turn = d.dot(e);
        // an edge hardly longer than the zone may lie across the old one
        let told = turn.abs() > 0.5 * d.length() * e.length();
        return (told && near(interval.min()) && near(interval.max())).then_some(turn < 0.0);
    }
    if curve != old {
        return None;
    }
    let near = |end: f64, a: f64, b: f64| {
        let (Some((from, r)), Some((hull, s))) =
            (curve.hull_points(end, end), curve.hull_points(a, b))
        else {
            return false;
        };
        from.first().is_some_and(|&from| {
            let far = |q: &Point3| (*q - from).length() * (1.0 + gamma(8)) + 2.0 * (r + s);
            hull.iter().all(|q| far(q) <= zone)
        })
    };
    let low = interval.min() >= over.min() || near(over.min(), interval.min(), over.min());
    let high = interval.max() <= over.max() || near(over.max(), over.max(), interval.max());
    (low && high).then_some(false)
}

/// Whether `made`'s edge `e` is a piece of `body`'s edge `old`: on it over its whole length
/// ([`along`]), and with the same uses, each by what `changes` made of the same face, and no other.
/// A piece that is longer, a merge that lost a face, or a curve that cannot be read along the old
/// one is none.
fn piece_of(body: &Brep, made: &Brep, changes: &Changes, e: EdgeId, old: EdgeId) -> bool {
    let (Some(e), Some(old)) = (made.edge(e), body.edge(old)) else {
        return false;
    };
    let Some(against) = along(e.shape(), old.shape(), body.resolution().zone().mm()) else {
        return false;
    };
    let from = |f: FaceId, o: FaceId| match changes.faces.origins(f) {
        Some(of) => of.iter().any(|x| *x == Origin::Face(o)),
        None => f == o,
    };
    let mut left: Vec<Fin> = e.fins().collect();
    old.fins().all(|o| {
        let same = left
            .iter()
            .position(|n| (n.sense == o.sense) != against && from(n.face, o.face));
        same.map(|i| left.swap_remove(i)).is_some()
    }) && left.is_empty()
}

/// Refuses `made`, which `changes` lead to from `body`, where it touches itself along an edge that
/// is no piece ([`piece_of`]) of one `body` touches itself along (the pin's `Expect::touching`,
/// #38821, takes any). A cavity that touches a pocket along an edge still does once the walls are
/// there.
///
/// Paid out of `look`: the ids of `made`'s edges, and for each edge it touches itself along the edges it
/// came from, with their walls matched against its own.
///
/// # Errors
///
/// The contact, and [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], which are none.
pub(crate) fn touches_as_before(
    body: &Brep,
    made: &Brep,
    changes: &Changes,
    look: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetError> {
    let lines = scx_local::touching_edges(made, look, stop).map_err(OffsetError::of_read)?;
    for e in lines {
        let from: Vec<EdgeId> = changes.edges.origins(e).map_or_else(
            || vec![e],
            |from| {
                (from.iter())
                    .filter_map(|o| match o {
                        Origin::Edge(b) => Some(*b),
                        _ => None,
                    })
                    .collect()
            },
        );
        let walls = |b: &Brep, e: EdgeId| b.edge(e).map_or(0, |e| e.fins().len());
        let mut kept = false;
        for old in from {
            stop.check().map_err(|_| OffsetError::Stopped)?;
            let held = walls(body, old);
            // the two curves are compared over all they store
            let stored = |b: &Brep, e: EdgeId| match b.edge(e).map(scx_brep::Edge::shape) {
                Some(EdgeShape::Curve { curve, .. }) => curve.stored_len(),
                _ => 0,
            };
            let units = 1 + held * walls(made, e) + stored(body, old) + stored(made, e);
            let units = u64::try_from(units).unwrap_or(u64::MAX);
            look.charge(units).map_err(|_| OffsetError::Exhausted)?;
            kept = held > 2 && piece_of(body, made, changes, e, old);
            if kept {
                break;
            }
        }
        if !kept {
            return Err(crate::features::contact(e));
        }
    }
    Ok(())
}

/// `body` shelled with a wall inward (`thickness` < 0) shell by shell, `open` its faces left
/// open (the pin's `offset_executive::by_shell::shell_by_shell`, solidcraft#32524, pin
/// #32578, row `PF4579`). The material that stays is what lies within the wall of a face
/// that stays: the outer shell's solid shelled by itself, and round each cavity a skin of
/// the wall's thickness (the cavity's solid grown by the wall), as far as the outer solid
/// reaches; then every cavity is taken out again, after every skin is there, since the skin
/// of one cavity reaches into another nearer than the wall. `None` for a wall outward, a body
/// without cavities or with cavities this does not take ([`cavities`]), and an open face that
/// is a cavity's wall or not the body's: those shell as before.
///
/// **Lineage.** The outer solid's shell follows the body's ids through the edit, as
/// [`offset_faces_by_shell`] does. A skin face is the offset of the cavity wall it grew from,
/// or a piece of the outer solid's face it met; a cavity wall the last difference takes back
/// is a piece of the body's wall of that id.
///
/// # Errors
///
/// Those of the outer solid ([`outer`]), its shell ([`crate::shell`]), the cavities' solids
/// and offsets, and the Booleans ([`OffsetError::Boolean`]).
pub(crate) fn shell_by_shell(
    body: &Brep,
    open: &[FaceId],
    thickness: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let wall = Length::from_mm(-thickness.mm());
    if wall.mm() <= 0.0 {
        return Ok(None);
    }
    let found = cavities(body, cx)?;
    if found.is_empty()
        || open
            .iter()
            .any(|f| body.face(*f).is_none() || found.iter().any(|c| c.faces.contains(f)))
    {
        return Ok(None);
    }
    // the solid inside the outer shell, every cavity wall removed; it keeps the open faces'
    // ids
    let (solid, cut) = outer(body, &found, cx)?;
    let shelled = crate::shell(&solid, open, thickness, join, cx)?;
    let mut report: Report<Shelled> = shelled.report;
    let mut changes = cut.then(shelled.changes, &shelled.body, |o| o);
    let mut made = shelled.body;
    let mut rooms = Vec::with_capacity(found.len());
    for c in &found {
        // the cavity as a solid, grown by the wall, as far as the outer solid reaches
        let room = cavity_solid(body, c, cx)?;
        let every: Vec<(FaceId, Length)> = room.faces().map(|f| (f.id(), wall)).collect();
        let grown = shell_offset(&room, &every, wall, join, cx)?;
        report = report.then(grown.report.kind());
        let skin = solid_boolean(&grown.body, &solid, BooleanOp::Intersect, cx)
            .map_err(OffsetError::Boolean)?;
        report = report.then(skin.report.kind());
        if skin.body.faces().len() != 0 {
            let done = solid_boolean(&made, &skin.body, BooleanOp::Union, cx)
                .map_err(OffsetError::Boolean)?;
            report = report.then(done.report.kind());
            let own = operands_as(done.changes, |x| {
                skin_origins(&skin.changes, &grown.changes, x)
            });
            changes = changes.then(own, &done.body, |o| o);
            made = done.body;
        }
        rooms.push(room);
    }
    // every cavity goes after every skin is there: the skin of one cavity reaches into another
    // that is nearer than the wall, and would fill part of it again
    for room in &rooms {
        let done = boolean(&made, room, BooleanOp::Subtract, cx).map_err(OffsetError::Boolean)?;
        report = report.then(done.report.kind());
        let own = operands_as(done.changes, |x| Origin::of(x).into_iter().collect());
        changes = changes.then(own, &done.body, |o| o);
        made = done.body;
        let looked = cx.own_budget(|look, cx| {
            touches_as_before(body, &made, &changes, look, cx.stop)?;
            Ok::<_, OffsetError>(look.used())
        })?;
        report.extend(Report::empty(looked));
    }
    Ok(Some(Done::new(made, changes, report)))
}

#[cfg(test)]
mod tests {
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{Document, Origins};
    use scx_curve::{Circle, Line};
    use scx_num::budget::Stop;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::math::Affine;

    use super::*;

    /// [`super::touches_as_before`] on a budget of its own.
    fn touches_as_before(b: &Brep, made: &Brep, changes: &Changes) -> Result<(), OffsetError> {
        let look = &mut Budget::unlimited();
        super::touches_as_before(b, made, changes, look, &Stop::new())
    }

    fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    /// A block with a hollow whose edge from (6, 5, 4) up to y = 8.5 a pocket from the front
    /// touches as far as y = `to`. The ids are the same for every `to` short of 8.5.
    fn touching(to: f64) -> Brep {
        let made = |lo: [f64; 3], hi: [f64; 3]| {
            let frame = Frame::new(
                Point3::new(lo[0], lo[1], lo[2]),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
            with_cx(|cx| scx_make::block(&frame, size, cx).unwrap().body)
        };
        let cut =
            |a: &Brep, b: &Brep| with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx).unwrap().body);
        let hollow = made([3.5, 5.0, 3.0], [6.0, 8.5, 4.0]);
        let pocket = made([6.0, -9.0, 4.0], [10.0, to, 99.0]);
        cut(&cut(&made([0.0; 3], [28.0, 24.0, 8.0]), &hollow), &pocket)
    }

    fn touch(b: &Brep) -> (EdgeId, f64) {
        let on: Vec<_> = b.edges().filter(|e| e.fins().len() > 2).collect();
        let [e] = on[..] else {
            panic!("{} edges of more than two faces", on.len());
        };
        let ends = e.geometry().ends.map(|v| b.vertex(v).unwrap().point());
        (e.id(), (ends[1] - ends[0]).length())
    }

    /// A touch stays where it is a piece of the old one, and no longer.
    #[test]
    fn a_touch_past_the_old_ones_end_is_refused() {
        let (short, long) = (touching(6.0), touching(6.5));
        let ((e, a), (f, b)) = (touch(&short), touch(&long));
        assert_eq!(e, f);
        assert!((a - 1.0).abs() < 1e-9 && (b - 1.5).abs() < 1e-9, "{a} {b}");
        let same = Changes::default();
        assert!(touches_as_before(&short, &short, &same).is_ok());
        assert!(touches_as_before(&long, &short, &same).is_ok());
        assert!(touches_as_before(&short, &long, &same).is_err());
    }

    /// The same edge turned out of its place is not the old touch.
    #[test]
    fn a_touch_that_moved_is_refused() {
        let b = touching(6.5);
        let axis = Vec3::new(1.0, 2.0, 0.5) * (1.0 / 5.25_f64.sqrt());
        let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), axis, 0.7).unwrap();
        let (turned, changes) = with_cx(|cx| {
            let mut d = b.edit();
            d.transform(&turn, cx.doc).unwrap();
            d.finish(cx.doc).unwrap()
        });
        assert!(touches_as_before(&b, &turned, &changes).is_err());
        assert!(touches_as_before(&turned, &turned, &Changes::default()).is_ok());
    }

    /// Moved by 0.9 of the zone along itself and as much aside, the touch's end is 1.27 zones off
    /// the old one's: neither part of the way may take the whole zone for itself.
    #[test]
    fn a_touch_moved_past_the_zone_in_two_directions_is_refused() {
        let b = touching(6.5);
        let by = |d: f64| {
            with_cx(|cx| {
                let mut e = b.edit();
                e.transform(&Affine::translation(Vec3::new(d, d, 0.0)), cx.doc)
                    .unwrap();
                e.finish(cx.doc).unwrap()
            })
        };
        let (off, changes) = by(9e-6);
        assert!(touches_as_before(&b, &off, &changes).is_err());
        let (near, changes) = by(5e-6);
        assert!(touches_as_before(&b, &near, &changes).is_ok());
    }

    fn piece(curve: Curve, from: f64, to: f64) -> EdgeShape {
        EdgeShape::Curve {
            curve,
            interval: Extent1d::new(from, to).unwrap(),
        }
    }

    /// A line 15000 long that leaves the old one by 0.00015 at its end, near the origin and so
    /// far from it that the points of the line no longer show its direction.
    #[test]
    fn a_line_that_leaves_the_old_one_far_from_the_origin_is_refused() {
        for x in [0.0, 268_435_466.0] {
            let line = |dx: f64, dy: f64, from: f64, to: f64| {
                let l = Line::new(Point3::new(x, 0.0, 0.0), Vec3::new(dx, dy, 0.0)).unwrap();
                piece(Curve::Line(l), from, to)
            };
            let old = line(0.0, 1.0, 0.0, 15_000.0);
            assert_eq!(along(&line(-1e-8, 1.0, 0.0, 15_000.0), &old, 1e-5), None);
            assert_eq!(along(&old, &old, 1e-5), Some(false));
            // the same place written from the other side
            let back = line(0.0, -1.0, -15_000.0, -1.0);
            assert_eq!(along(&back, &old, 1e-5), Some(true));
            assert_eq!(along(&line(0.0, 1.0, 1.0, 15_000.1), &old, 1e-5), None);
        }
    }

    /// Past the end of a circle of radius 100000 by an angle that is nothing beside its
    /// interval, and five zones long.
    #[test]
    fn an_arc_past_the_old_ones_end_is_measured_in_space() {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let arc = |from: f64, to: f64| {
            let c = Circle::new(frame, Length::from_mm(1e5), Sense::Forward).unwrap();
            piece(Curve::Circle(c), from, to)
        };
        let old = arc(0.0, 1.0);
        assert_eq!(along(&arc(0.0, 1.0 + 5e-10), &old, 1e-5), None);
        assert_eq!(along(&arc(-5e-10, 1.0), &old, 1e-5), None);
        assert_eq!(along(&arc(0.0, 1.0 + 5e-11), &old, 1e-5), Some(false));
        assert_eq!(along(&arc(0.25, 0.75), &old, 1e-5), Some(false));
    }

    /// An edge in the old place between other faces is not the old touch.
    #[test]
    fn a_touch_of_another_face_is_refused() {
        let b = touching(6.5);
        let (e, _) = touch(&b);
        let first = b.edge(e).unwrap().fins().next().unwrap().face;
        let far = b
            .faces()
            .map(scx_brep::Face::id)
            .find(|&f| b.edge(e).unwrap().fins().all(|x| x.face != f))
            .unwrap();
        let named = |now: FaceId, was: FaceId| -> Changes {
            let mut c = Changes::default();
            c.faces
                .created
                .push((now, Origins::new(vec![Origin::Face(was)])));
            c
        };
        assert!(touches_as_before(&b, &b, &named(first, first)).is_ok());
        assert!(touches_as_before(&b, &b, &named(first, far)).is_err());
    }
}
