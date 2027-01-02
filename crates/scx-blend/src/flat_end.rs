// Written for solidcorex. Apache-2.0.
//! A blend's flat end behind a wall on a curved face, read back from the body (row `PF9454`).
//!
//! Where a blend's edge ends on a curved face that stops at the wall it runs into (a block's
//! upright edge over a log cut flush with it), the end is closed by that face carried on, or by
//! its tangent plane at the wall ([`crate::SurfaceExtension`]). The second leaves a flat face of
//! its own that belongs to the blend: on the body without the blend it has no place, and the gap
//! does not close round it. Whoever takes the blend off takes the flat with it, and whoever puts
//! it back reads the choice here: a flat, [`crate::SurfaceExtension::Tangent`].
//!
//! **What is taken for one.** A plane beside the blend's end, none of its supports, with one loop:
//!
//! - one edge meets a curved face smoothly, and goes straight on from the foot of one support, the
//!   wall, at a vertex the blend ends at. The wall has no edge on the plane;
//! - every other edge is the blend's, or lies on the plane of the other support (the face itself,
//!   or a second face in that plane: a log's end beside the block's), or is on a face that both
//!   supports end on (the block's top, where the plane climbs out through it).
//!
//! Those edges leave the plane no room but the corner the blend took, on the tangent plane the
//! blend's own end lies on. A flat drawn on the part reaches out past the corner or has other
//! faces about it; so has an end that a later operation cut. Neither is read, and the caller does
//! what it did before.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, Tangency, tangent_all_along};
use scx_brep::op::{Cx, Done, Warning, WarningKind};
use scx_brep::{Brep, Edge, EdgeId, Entity, FaceId, VertexId};
use scx_curve::CurveError;
use scx_local::blend::Recognised;
use scx_local::{LocalDefect, LocalError, TANGENT_ANGLE};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::general::Implicit;
use scx_surface::Surface;

use crate::runout::leaving;

/// A blend's flat end, and the curved face it goes straight on from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct FlatEnd {
    /// The flat face.
    pub face: FaceId,
    /// The curved face whose tangent plane it is.
    pub from: FaceId,
}

/// The flat ends of the face `blend` of `body`, a blend of the edge of `supports`, by face (module
/// docs). A tangency is proved only for a plane that stands as a flat end does.
///
/// # Errors
///
/// [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`] of that proof; one that is not
/// decided is no flat end.
pub fn flat_ends(
    body: &Brep,
    blend: FaceId,
    supports: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FlatEnd>, BodyqError> {
    let ends: BTreeSet<FaceId> = about(body, blend)
        .filter(|f| !supports.contains(f))
        .collect();
    let mut out = Vec::new();
    for face in ends {
        let Some((from, junction)) = stands_as_one(body, blend, (supports, face), budget, stop)?
        else {
            continue;
        };
        match tangent_all_along(body, junction, TANGENT_ANGLE, budget, stop) {
            Ok(Tangency::Tangent { .. }) => out.push(FlatEnd { face, from }),
            Err(e @ (BodyqError::Cancelled | BodyqError::Exhausted { .. })) => return Err(e),
            Ok(_) | Err(_) => {}
        }
    }
    Ok(out)
}

/// `faces` with the flat ends of the rounds and the square ends of the blends among them
/// ([`crate::square_ends_of`]): what comes off `body` when those blends do. [`say_ends_gone`] tells
/// the caller which they were.
/// A face is read as a round only where a flat could go on from a curved face beside it
/// ([`may_end_flat`]), and then by [`scx_local::blend::identify`], which names its supports.
///
/// The search for such places looks at each edge at the vertices of `faces` and has one allowance of
/// `cx` for all of them. Where that runs out, the rounds not yet read add nothing. That allowance is
/// the search's alone and no cap on the whole call: each round found is then identified as a step of
/// its own, and the reading of its ends, their proof included, has a fresh allowance.
///
/// # Errors
///
/// [`LocalError::Stopped`]; [`Ambiguous`](scx_local::DeleteUnsupported::Ambiguous) for a gap that one
/// band alone could close, left by a blend whose support passes for its end but for the smooth way
/// between them; a spent budget in the read of the square ends and of that gap, as without it nothing
/// tells whether such a blend is there. A round or a flat end that is not read adds nothing.
pub fn with_flat_ends(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Vec<FaceId>, LocalError> {
    with_ends_that(body, faces, |_| true, cx)
}

/// [`with_flat_ends`] of a person's pick: a chord chamfer's own end goes with it only where both faces
/// beside the chamfer are proved to cover it whole ([`scx_local::chord_ends`], rows `PF9761` and
/// `PF9234`). One that is not stays, and the deletion that then fails names it. A chord chamfer that
/// is a plain net has no such proof, so its ends stay too ([`cut_straight`]).
///
/// With them the ends that stay, each with its blend. Where there is one no body may be made of the
/// pick, whatever closure is found: [`name_ends_left`] names it, or [`ends_stay`].
///
/// # Errors
///
/// Those of [`with_flat_ends`], and a spent budget in the read of a pick's chord chamfers.
pub fn with_flat_ends_covered(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<(Vec<FaceId>, BTreeMap<FaceId, FaceId>), LocalError> {
    let chords = chords_of(body, faces, cx)?;
    let tol = cx.doc.resolution().zone().mm();
    let mut left = BTreeMap::new();
    let goes = |end: &crate::SquareEnd| {
        let goes = proved(body, end, (faces, &chords), tol);
        if !goes {
            left.insert(end.face, end.blend);
        }
        goes
    };
    let gone = with_ends_that(body, faces, goes, cx)?;
    Ok((gone, left))
}

/// The refusal of a pick with the ends `left` ([`with_flat_ends_covered`]) whose gaps all close: the
/// first of those ends and its blend, by name. `None` without one.
#[must_use]
pub fn ends_stay(left: &BTreeMap<FaceId, FaceId>) -> Option<LocalError> {
    let (&face, &by) = left.iter().next()?;
    Some(scx_local::DeleteUnsupported::BevelEndStays { face, by }.into())
}

/// Whether the square end `end` may go with the pick `faces`: any but a chord chamfer's, and of that
/// one proved covered.
fn proved(
    body: &Brep,
    end: &crate::SquareEnd,
    (faces, chords): (&[FaceId], &scx_local::ChordEnds),
    tol: f64,
) -> bool {
    let chord = chords.chamfers.contains(&end.blend) || cut_straight(body, end, tol);
    !chord || faces.contains(&end.face) || chords.covered.contains(&end.face)
}

/// [`scx_local::chord_ends`] of the pick `faces` with the last pieces of its chamfers
/// ([`crate::SquareEnd::over`]): such a piece is the chamfer's own, not an end of it, and the ends are
/// covered by the faces beside the whole chamfer.
fn chords_of(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<scx_local::ChordEnds, LocalError> {
    let picked = scx_local::chord_ends(body, faces, cx)?;
    if picked.chamfers.is_empty() {
        return Ok(picked);
    }
    let ends = match crate::square_ends_of(body, faces, &mut cx.budget(), cx.stop) {
        Ok(ends) => ends,
        Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
        Err(_) => return Ok(picked),
    };
    let mut whole = faces.to_vec();
    whole.extend(ends.iter().filter_map(|end| end.over));
    whole.sort_unstable();
    whole.dedup();
    if whole.iter().all(|f| faces.contains(f)) {
        return Ok(picked);
    }
    scx_local::chord_ends(body, &whole, cx)
}

/// `refused`, the refusal of deleting `gone`, the pick `picked` with its ends
/// ([`with_flat_ends_covered`]), or where the gap that failed is that of a chamfer an end of which was
/// not proved covered and stayed, the refusal that names the two
/// ([`BevelEndStays`](scx_local::DeleteUnsupported::BevelEndStays)). The ends are read again, on a
/// refusal alone; nothing is deleted.
#[must_use]
pub fn name_ends_left(
    body: &Brep,
    picked: &[FaceId],
    gone: &[FaceId],
    refused: LocalError,
    cx: &mut Cx<'_>,
) -> LocalError {
    if refused.spent() {
        return refused;
    }
    let ends = match crate::square_ends_of(body, picked, &mut cx.budget(), cx.stop) {
        Ok(ends) if !ends.is_empty() => ends,
        Err(BodyqError::Cancelled) => return LocalError::Stopped,
        Ok(_) | Err(_) => return refused,
    };
    let chords = match chords_of(body, picked, cx) {
        Ok(chords) => chords,
        Err(e) => return e,
    };
    let tol = cx.doc.resolution().zone().mm();
    let left = ends
        .iter()
        .filter(|end| !proved(body, end, (picked, &chords), tol));
    let staying = left.map(|end| (end.face, end.blend)).collect();
    scx_local::name_ends_left(body, gone, staying, refused, cx)
}

/// Whether the blend of `end` is a chamfer that no closed form gives: neither plane nor cone, and
/// cut by its end in straight edges. A round's is an arc there.
fn cut_straight(body: &Brep, end: &crate::SquareEnd, tol: f64) -> bool {
    let Some(blend) = body.face(end.blend) else {
        return false;
    };
    let last = end.over.unwrap_or(end.blend);
    let mut cuts = body
        .face(end.face)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .map(scx_brep::Use::edge)
        .filter(|e| e.fins().any(|n| n.face == last));
    !blend.surface().is_analytic()
        && plane_of(blend.surface(), tol).is_none()
        && cuts.all(|e| crate::side_trim::straight(body, e.id(), tol))
}

/// [`with_flat_ends`], of the square ends those that `goes` tells.
///
/// A blend that only the smooth way it leaves its flat support tells from one that ends there keeps the
/// support. Where a single band could close its gap then, nothing tells a right one from a false one,
/// and it is refused (row `PF11365`, until `PF11418` tells them apart). That is no promise for every
/// radius: where the blend's two last arcs lean to different sides of the support, or one to neither, the
/// read ends before it asks how smoothly they leave it, and the gap is not looked at here.
fn with_ends_that(
    body: &Brep,
    faces: &[FaceId],
    mut goes: impl FnMut(&crate::SquareEnd) -> bool,
    cx: &mut Cx<'_>,
) -> Result<Vec<FaceId>, LocalError> {
    // the blends are read and their gaps looked at on one balance
    let mut budget = cx.budget();
    let read = crate::square_end::ends_and_supports_of(body, faces, &mut budget, cx.stop);
    let read = read.map_err(|e| match e {
        BodyqError::Cancelled => LocalError::Stopped,
        BodyqError::Exhausted { limit } => CurveError::Exhausted(Exhausted { limit }).into(),
        // the two errors of that read are above
        _ => LocalDefect::Boundary.into(),
    });
    let out = read.and_then(|(ends, on_supports)| {
        let out = ends_read(body, faces, ends.iter().filter(|e| goes(e)), cx)?;
        match scx_local::one_band_alone(body, &out, &on_supports, &mut budget, cx.stop)? {
            Some(faces) => Err(scx_local::DeleteUnsupported::Ambiguous { faces }.into()),
            None => Ok(out),
        }
    });
    cx.scratch.note_charged(budget.uncounted());
    out
}

/// `faces` with the square ends `ends` and with their own flat ends.
fn ends_read<'a>(
    body: &Brep,
    faces: &[FaceId],
    ends: impl Iterator<Item = &'a crate::SquareEnd>,
    cx: &mut Cx<'_>,
) -> Result<Vec<FaceId>, LocalError> {
    let mut out = faces.to_vec();
    for face in ends.flat_map(crate::SquareEnd::faces) {
        if !out.contains(&face) {
            out.push(face);
        }
    }
    let mut budget = cx.budget();
    for &f in faces {
        match may_end_flat(body, f, &mut budget, cx.stop) {
            Ok(true) => {}
            Ok(false) => continue,
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(_) => return Ok(out),
        }
        let chain = match scx_local::blend::identify(body, f, cx) {
            Ok(Recognised::Found(chain)) => chain,
            Err(LocalError::Stopped) => return Err(LocalError::Stopped),
            Ok(_) | Err(_) => continue,
        };
        let of = chain.faces().iter().zip(chain.supports());
        for sides in of.filter(|(g, _)| **g == f).map(|(_, s)| s) {
            let mut each = sides.iter().copied();
            let (Some(a), Some(b), None) = (each.next(), each.next(), each.next()) else {
                continue;
            };
            match flat_ends(body, f, [a, b], &mut cx.budget(), cx.stop) {
                Ok(ends) => {
                    let new = ends.iter().map(|e| e.face).filter(|e| !out.contains(e));
                    let new: Vec<FaceId> = new.collect();
                    out.extend(new);
                }
                Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
                Err(_) => {}
            }
        }
    }
    Ok(out)
}

/// `done`, the deletion of `picked` from `body` with the ends `gone` holds besides
/// ([`with_flat_ends`]), saying each such end and the picked blend it went with.
#[must_use]
pub fn say_ends_gone<K>(
    mut done: Done<K>,
    body: &Brep,
    picked: &[FaceId],
    gone: &[FaceId],
) -> Done<K> {
    for &end in gone.iter().filter(|f| !picked.contains(f)) {
        // the flat behind a blend's last piece touches that piece alone
        let beside = about(body, end).find(|f| picked.contains(f)).or_else(|| {
            about(body, end)
                .filter(|f| gone.contains(f))
                .find_map(|last| about(body, last).find(|f| picked.contains(f)))
        });
        let Some(blend) = beside else {
            continue;
        };
        done.report.warnings.push(Warning {
            entity: Entity::Face(end),
            kind: WarningKind::EndWentWithBlend { blend },
        });
    }
    done.report.warnings.sort();
    done
}

/// Whether a flat could go on from a curved face at an end of `blend`, whatever its supports: at a
/// vertex of `blend`, an edge between a plane of one loop and a curved face runs straight on from
/// another edge of the curved face. Every flat end has such a place ([`goes_on_from`]).
///
/// One unit of work for each edge at a vertex, and for each pair of edges set against each other; the
/// stop flag is asked at each vertex and each such pair.
fn may_end_flat(
    body: &Brep,
    blend: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let poll = || stop.check().map_err(|_| BodyqError::Cancelled);
    let tol = body.resolution().approx().mm();
    let uses = body.face(blend).into_iter().flat_map(scx_brep::Face::uses);
    let mut seen: BTreeSet<VertexId> = BTreeSet::new();
    for v in uses.flat_map(|u| u.edge().ends()) {
        poll()?;
        if !seen.insert(v) {
            continue;
        }
        let Some(vertex) = body.vertex(v) else {
            continue;
        };
        // the edges here by their faces, and those between a flat and a curved face
        let mut of: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
        let mut on: Vec<(EdgeId, FaceId)> = Vec::new();
        for x in vertex.edges() {
            budget.charge(1)?;
            let fins: Vec<FaceId> = x.fins().map(|n| n.face).collect();
            for &g in &fins {
                of.entry(g).or_default().push(x.id());
            }
            let &[p, q] = fins.as_slice() else {
                continue;
            };
            for (end, curved) in [(p, q), (q, p)] {
                if end != blend && curved != blend && is_flat(body, end) && !is_flat(body, curved) {
                    on.push((x.id(), curved));
                }
            }
        }
        for (x, curved) in on {
            let Some(ahead) = leaving(body, x, v) else {
                continue;
            };
            for &foot in of.get(&curved).into_iter().flatten().filter(|&&e| e != x) {
                poll()?;
                budget.charge(1)?;
                if leaving(body, foot, v).is_some_and(|back| straight_on(ahead, back))
                    && (body.face(curved)).is_some_and(|f| plane_of(f.surface(), tol).is_none())
                {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Whether `f` is on a plane written as one, and has one loop.
fn is_flat(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)) && f.loops().len() == 1)
}

/// Whether two edges that leave a vertex along `on` and `back` run straight on from one another.
fn straight_on(on: Vec3, back: Vec3) -> bool {
    on.cross(back).length() <= TANGENT_ANGLE && on.dot(back) < 0.0
}

/// The curved face `end` would go on from, and the edge between the two, where all but the
/// tangency is a flat end's. One unit of work for each edge of `end`, charged before they are
/// collected, one more for each edge then inspected, and one for each edge of the face across it
/// where that face's own neighbours are read. The stop flag is asked before each inspection, not
/// while the edges are collected.
fn stands_as_one(
    body: &Brep,
    blend: FaceId,
    (supports, end): ([FaceId; 2], FaceId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, EdgeId)>, BodyqError> {
    let Some(face) = body.face(end).filter(|_| is_flat(body, end)) else {
        return Ok(None);
    };
    budget.charge(face.uses().count() as u64)?;
    let sides: Option<Vec<(EdgeId, FaceId)>> = face
        .uses()
        .map(|u| {
            let e = u.edge();
            let mut over = e.fins().map(|f| f.face).filter(|&f| f != end);
            match (over.next(), over.next()) {
                (Some(f), None) => Some((e.id(), f)),
                _ => None,
            }
        })
        .collect();
    let Some(sides) = sides else {
        return Ok(None);
    };
    let [a, b] = supports;
    let mut found = None;
    for (wall, other) in [(a, b), (b, a)] {
        if sides.iter().any(|&(_, over)| over == wall) {
            continue;
        }
        let mut from = None;
        let mut only = true;
        for &(e, over) in &sides {
            stop.check().map_err(|_| BodyqError::Cancelled)?;
            budget.charge(1)?;
            if over == blend || over == other || in_plane_of(body, over, other, e) {
                continue;
            }
            if goes_on_from(body, blend, (wall, over), e) {
                only = from.replace((over, e)).is_none();
            } else {
                budget.charge(body.face(over).map_or(0, |f| f.uses().count() as u64))?;
                let beside: BTreeSet<FaceId> = about(body, over).collect();
                only = beside.contains(&wall) && beside.contains(&other);
            }
            if !only {
                break;
            }
        }
        if let Some(one) = from.filter(|_| only)
            && found.replace(one).is_some()
        {
            return Ok(None);
        }
    }
    Ok(found)
}

/// Whether the edge `e`, between a plane and the curved face `curved`, goes straight on from
/// `wall`'s foot on `curved`, at a vertex `blend` ends at.
fn goes_on_from(body: &Brep, blend: FaceId, (wall, curved): (FaceId, FaceId), e: EdgeId) -> bool {
    let tol = body.resolution().approx().mm();
    if body
        .face(curved)
        .is_none_or(|f| plane_of(f.surface(), tol).is_some())
    {
        return false;
    }
    let at = |v: VertexId| -> Option<bool> {
        let vertex = body.vertex(v)?;
        let holds = |x: &Edge<'_>, f: FaceId| x.fins().any(|n| n.face == f);
        if !vertex.edges().any(|x| holds(&x, blend)) {
            return None;
        }
        let on = leaving(body, e, v)?;
        let foot = vertex
            .edges()
            .find(|x| holds(x, wall) && holds(x, curved))?;
        let back = leaving(body, foot.id(), v)?;
        Some(straight_on(on, back))
    };
    body.edge(e)
        .is_some_and(|x| x.ends().into_iter().any(|v| at(v) == Some(true)))
}

/// The faces across `f`'s edges.
pub(crate) fn about(body: &Brep, f: FaceId) -> impl Iterator<Item = FaceId> + '_ {
    body.face(f)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
        .filter(move |&n| n != f)
}

/// Whether the faces `f` and `g` are both planar and one plane holds them where the edge `e` of
/// `f` is.
fn in_plane_of(body: &Brep, f: FaceId, g: FaceId, e: EdgeId) -> bool {
    let tol = body.resolution().approx().mm();
    let plane = |f: FaceId| plane_of(body.face(f)?.surface(), tol);
    let (Some((_, m)), Some((o, n)), Some(edge)) = (plane(f), plane(g), body.edge(e)) else {
        return false;
    };
    m.cross(n).length() <= TANGENT_ANGLE
        && [edge.start(), edge.end()]
            .iter()
            .all(|v| (v.point() - o).dot(n).abs() <= tol)
}

/// Whether `s` is a plane, or a net that lies within `tol` of one all over ([`plane_of`]): a unit before the
/// surface is looked at, and a net's control points before each walk over them, the stop heard with every payment.
///
/// # Errors
///
/// [`GeomError::Exhausted`](crate::GeomError::Exhausted) and [`GeomError::Stopped`](crate::GeomError::Stopped).
pub(crate) fn is_flat_paid(
    s: &Surface,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, crate::GeomError> {
    use crate::GeomError;
    #[cfg(test)]
    crate::end_unread::note_flat_read(stop);
    let mut pay = |units: u64| {
        stop.check().map_err(|_| GeomError::Stopped)?;
        budget.charge(units).map_err(GeomError::Exhausted)
    };
    pay(1)?;
    let Surface::Nurbs(net) = s else {
        return Ok(matches!(s, Surface::Plane(_)));
    };
    let form = Implicit::planar_paid(s, &net.domain(), &mut pay)?;
    Ok(form
        .and_then(|f| f.plane())
        .is_some_and(|(_, _, within)| within <= tol))
}

/// A point and the unit normal of the plane `s` is, or, a net, lies within `tol` of all over.
pub(crate) fn plane_of(s: &Surface, tol: f64) -> Option<(Point3, Vec3)> {
    match s {
        Surface::Plane(p) => Some((p.frame().origin(), p.frame().z().as_vec())),
        Surface::Nurbs(net) => {
            let form = Implicit::planar(s, &net.domain())?;
            let (o, n, within) = form.plane()?;
            (within <= tol).then_some((o, n))
        }
        _ => None,
    }
}
