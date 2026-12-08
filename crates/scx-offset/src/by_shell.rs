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
//! the material's side of that shell's faces is one shell holding exactly those faces. No
//! shell has wires or lone vertices. Any other body is offset face by face, as before.
//!
//! **Lineage.** The outer solid and each cavity's solid are edits of the body, so they keep
//! its ids. The outer solid's offset follows the body's ids through the edit. A cavity face
//! the difference takes from a cavity's offset is the offset of the body's face it stands
//! for, as the shell's Boolean names its cavity (`crate::shell::own_lineage`).
//!
//! perf: a body with cavities is offset as `1 + cavities` bodies plus a Boolean difference
//! for each cavity that stays. The pin does the same. A body without voids pays one scan of
//! its regions.

use std::collections::BTreeSet;

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, EdgeId, FaceId, RegionId, ShellId, VertexId};
use scx_num::units::Length;

use crate::error::{OffsetDefect, OffsetError};
use crate::join::{Join, Offset, offset_faces_by};
use crate::shell::{offset_origins, operands_as, solid_boolean};

/// One cavity: its void region, its shell, and the material's shell across its faces.
struct Cavity {
    region: RegionId,
    shell: ShellId,
    inner: ShellId,
    faces: BTreeSet<FaceId>,
}

/// The cavities of `body` when it is one lump with voids this takes (module docs); empty
/// otherwise.
fn cavities(body: &Brep) -> Vec<Cavity> {
    let mut material = 0_usize;
    let mut voids = Vec::new();
    for r in body.regions() {
        if r.is_outside() {
            continue;
        }
        if r.is_solid() {
            material += 1;
        } else {
            voids.push(r.id());
        }
    }
    if material != 1 || voids.is_empty() {
        return Vec::new();
    }
    if body
        .shells()
        .any(|s| !s.record().wires.is_empty() || !s.record().lone_vertices.is_empty())
    {
        return Vec::new();
    }
    let mut found = Vec::new();
    for v in voids {
        let Some(region) = body.region(v) else {
            return Vec::new();
        };
        let shells: Vec<ShellId> = region.shells().map(scx_brep::Shell::id).collect();
        let [shell] = shells[..] else {
            return Vec::new();
        };
        let mut faces = BTreeSet::new();
        let mut inner = BTreeSet::new();
        for f in body.faces() {
            let sides = f.record().sides;
            if sides.contains(&shell) {
                if sides == [shell, shell] {
                    return Vec::new();
                }
                faces.insert(f.id());
                inner.extend(sides.iter().copied().filter(|&s| s != shell));
            }
        }
        let [inner] = inner.into_iter().collect::<Vec<_>>()[..] else {
            return Vec::new();
        };
        // The material's shell across the cavity holds exactly the cavity's faces.
        let holds = body
            .faces()
            .filter(|f| f.record().sides.contains(&inner))
            .count();
        if holds != faces.len() || faces.is_empty() {
            return Vec::new();
        }
        found.push(Cavity {
            region: v,
            shell,
            inner,
            faces,
        });
    }
    found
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

/// The solid `body`'s outer shell bounds: every cavity's faces, shells and region removed.
fn outer(body: &Brep, cavities: &[Cavity], cx: &Cx<'_>) -> Result<(Brep, Changes), OffsetError> {
    let mut d = body.edit();
    let gone: BTreeSet<FaceId> = cavities
        .iter()
        .flat_map(|c| c.faces.iter().copied())
        .collect();
    for &f in &gone {
        d.remove_face(f);
    }
    for c in cavities {
        d.remove_shell(c.shell);
        d.remove_shell(c.inner);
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
fn cavity_solid(body: &Brep, c: &Cavity, cx: &Cx<'_>) -> Result<Brep, OffsetError> {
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
fn one_distance(body: &Brep, asks: &[(FaceId, Length)]) -> Option<Length> {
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
/// front from the faces' closed forms: `None` where nothing drops, every face of `body` being
/// asked at `d`.
fn dropping(
    body: &Brep,
    asks: &[(FaceId, Length)],
    d: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    if join != Join::Extend || d.mm() >= 0.0 {
        return Ok(None);
    }
    let dropped = crate::drop::dropped(body, asks, cx)?;
    if dropped.is_empty() {
        return Ok(None);
    }
    crate::drop::offset_dropped(body, &dropped, d, cx).map(Some)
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
    match dropping(body, asks, d, join, cx)? {
        Some(done) => Ok(done),
        None => offset_faces_by(body, asks, join, cx),
    }
}

/// `body` offset as [`offset_faces_by`] does, shell by shell where it is a solid with
/// cavities and every face is asked at one distance (module docs). A body without cavities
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
    let Some(d) = one_distance(body, asks) else {
        return offset_faces_by(body, asks, join, cx);
    };
    let found = cavities(body);
    if found.is_empty() {
        if let Some(done) = dropping(body, asks, d, join, cx)? {
            return Ok(done);
        }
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
        return offset_faces_by(body, asks, join, cx);
    }
    let (solid, cut) = outer(body, &found, cx)?;
    let every =
        |b: &Brep, d: Length| -> Vec<(FaceId, Length)> { b.faces().map(|f| (f.id(), d)).collect() };
    let grown = shell_offset(&solid, &every(&solid, d), d, join, cx)?;
    let mut work = grown.report.work;
    let mut changes = cut.then(grown.changes, &grown.body, |o| o);
    let mut made = grown.body;
    let minus = Length::from_mm(-d.mm());
    for c in &found {
        let room = cavity_solid(body, c, cx)?;
        let shrunk = match shell_offset(&room, &every(&room, minus), minus, join, cx) {
            Err(e) if vanishes(&e) => continue,
            other => other?,
        };
        work = work.saturating_add(shrunk.report.work);
        let done = solid_boolean(&made, &shrunk.body, BooleanOp::Subtract, cx)
            .map_err(OffsetError::Boolean)?;
        work = work.saturating_add(done.report.work);
        let own = operands_as(done.changes, |x| offset_origins(&shrunk.changes, x));
        changes = changes.then(own, &done.body, |o| o);
        made = done.body;
        if made.faces().len() == 0 {
            return Err(OffsetError::NoSolid);
        }
    }
    Ok(Done::new(made, changes, Report::empty(work)))
}
