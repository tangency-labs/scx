// Written for solidcorex. Apache-2.0.
//! A blend's square end, read back from the body (row `PF9234`, Brett D166).
//!
//! Where the part goes on past the end of a picked edge, the blend stops on the plane through that
//! end, square to the edge ([`crate::EndsNow::Square`]). The plane leaves a flat face of its own, which
//! belongs to the blend: on the body without the blend it has no place. Whoever takes the blend off
//! takes the face with it, and the blend put back makes its own again. Where the blend has no such
//! face at an end past which the part goes on, it was run on there ([`crate::EndStyle::RunOn`]).
//!
//! **What is taken for one.** The body carries no record of the blend's ends, and an imported one
//! never had any, so the face is read from the geometry alone. It is a plane of one loop, on which
//!
//! - one run of edges is the blend's, between the feet of its two supports;
//! - the rest runs from foot to foot over one vertex, the tip, where the sharp edge goes on away from
//!   the blend, within the tangency the builder ends a blend square by;
//! - the tip lies on the surfaces of both supports, and the plane is square there to the line the two
//!   meet in: the tip is the old end of the edge, and the plane the builder's own. Where a support ends
//!   at the tip in a crease that leans over the blend, the builder turns the plane to hold that crease,
//!   and the plane so turned is taken for one too (`built_plane`);
//! - both feet lie into the supports from the tip, a cut's on the material of a convex edge and a
//!   fill's on the walls of a concave one, and the plane faces back or on as that leaves it.
//!
//! **Two faces before the flat.** Where the plane leans on the line one support ends in, the rail
//! reaches that line before the plane, and the last of the blend stands on the face the support goes
//! on into, smoothly: a face of its own between the blend and its flat ([`SquareEnd::over`]). It is
//! told from another blend beside it by the edge between the two, which goes from the one support to
//! the line the other two meet in, and by the tip, which lies on the first support still.
//!
//! An end wall drawn on the part has no sharp edge going on through it, and a face that a later
//! operation cut has lost its foot or its tip. Neither is read, and the caller does what it did before.

use std::collections::BTreeSet;

use scx_bodyq::BodyqError;
use scx_brep::{Brep, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Surface, SurfaceError};

use crate::flat_end::{about, plane_of};
use crate::runout::leaving;

/// A blend's square end ([`square_ends`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SquareEnd {
    /// The flat face the blend stops in.
    pub face: FaceId,
    /// The blend.
    pub blend: FaceId,
    /// The faces the blend stands on there.
    pub supports: [FaceId; 2],
    /// Where the edge blended ended, and the sharp edge goes on.
    pub tip: VertexId,
    /// Where that is.
    pub at: Point3,
    /// The unit direction out of the blend there, the end's normal.
    pub away: Vec3,
    /// How far from the tip the blend's rail on each support ends: a chamfer's setbacks.
    pub setbacks: [f64; 2],
    /// The last piece of the blend, between it and the flat, where a support goes on smoothly into
    /// another face just before the end (module docs).
    pub over: Option<FaceId>,
}

impl SquareEnd {
    /// The faces that come and go with the blend: the flat, and the piece before it.
    pub fn faces(&self) -> impl Iterator<Item = FaceId> + use<> {
        std::iter::once(self.face).chain(self.over)
    }
}

/// The square ends of the face `blend` of `body`, a blend of the edge of `supports`, by face (module
/// docs).
///
/// # Errors
///
/// [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`]. An end that is not read is no square end.
pub fn square_ends(
    body: &Brep,
    blend: FaceId,
    supports: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<SquareEnd>, BodyqError> {
    let mut out = Vec::new();
    for (face, last) in ends_about(body, blend) {
        if supports.contains(&face) || supports.contains(&last) {
            continue;
        }
        if let Some(mut end) = whole(body, face, last, budget, stop)?
            && end.blend == blend
        {
            let [a, b] = supports;
            if end.supports == [b, a] {
                end.supports.swap(0, 1);
                end.setbacks.swap(0, 1);
            }
            if end.supports == supports {
                out.push(end);
            }
        }
    }
    Ok(out)
}

/// The square ends of whichever blends are among `faces`, that stand on none of `faces` themselves:
/// what comes off `body` when those do, each with the blend it is of. A chamfer is read as a round is,
/// by its end alone.
///
/// # Errors
///
/// As [`square_ends`].
pub fn square_ends_of(
    body: &Brep,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<SquareEnd>, BodyqError> {
    let mut out: Vec<SquareEnd> = Vec::new();
    for &blend in faces {
        for (end, last) in ends_about(body, blend) {
            if let Some(one) = whole(body, end, last, budget, stop)?
                && one.blend == blend
                && !one.supports.iter().any(|s| faces.contains(s))
                && !out.iter().any(|o| o.face == end)
            {
                out.push(one);
            }
        }
    }
    Ok(out)
}

/// The square end that the face `end` of `body` is, whichever face beside it is the blend. `None`
/// where it is none, or could be the end of more than one.
///
/// # Errors
///
/// As [`square_ends`].
pub fn square_end_at(
    body: &Brep,
    end: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SquareEnd>, BodyqError> {
    let mut found = None;
    for blend in about(body, end).collect::<BTreeSet<_>>() {
        if let Some(one) = whole(body, end, blend, budget, stop)?
            && found.replace(one).is_some()
        {
            return Ok(None);
        }
    }
    Ok(found)
}

/// The faces that can be a square end of `blend`, each with the face of the blend it would end: those
/// beside it, and those past a last piece of four edges beside it.
fn ends_about(body: &Brep, blend: FaceId) -> BTreeSet<(FaceId, FaceId)> {
    let beside: BTreeSet<FaceId> = about(body, blend).collect();
    let piece = |f: &FaceId| {
        body.face(*f)
            .is_some_and(|x| x.loops().len() == 1 && x.uses().count() == 4)
    };
    let mut out: BTreeSet<(FaceId, FaceId)> = beside.iter().map(|&f| (f, blend)).collect();
    for &last in beside.iter().filter(|f| piece(f)) {
        let past = about(body, last).filter(|f| *f != blend && !beside.contains(f));
        out.extend(past.map(|f| (f, last)));
    }
    out
}

/// Whether `blend` and its last piece `last` meet in an edge from the support `kept` to the line in
/// which the other two meet: where the rail goes over from one to the other.
fn rolls(
    body: &Brep,
    (blend, last): (FaceId, FaceId),
    kept: FaceId,
    [from, onto]: [FaceId; 2],
) -> bool {
    let touches =
        |v: scx_brep::Vertex<'_>, f: FaceId| v.edges().any(|e| e.fins().any(|n| n.face == f));
    let uses = body.face(last).into_iter().flat_map(scx_brep::Face::uses);
    uses.map(scx_brep::Use::edge)
        .filter(|e| e.fins().any(|n| n.face == blend))
        .any(|e| {
            let over = |v| touches(v, from) && touches(v, onto);
            (touches(e.start(), kept) && over(e.end()))
                || (touches(e.end(), kept) && over(e.start()))
        })
}

/// `end` read as a square end of the blend whose last face is `last`: that face, or the one before it
/// where `last` is its last piece ([`SquareEnd::over`]).
fn whole(
    body: &Brep,
    end: FaceId,
    last: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SquareEnd>, BodyqError> {
    let Some(one) = read(body, end, last, budget, stop)? else {
        return Ok(None);
    };
    let tol = body.resolution().approx().mm();
    let mut found: Option<SquareEnd> = None;
    let before = about(body, last).filter(|f| *f != end && !one.supports.contains(f));
    for blend in before.collect::<BTreeSet<_>>() {
        let sides: BTreeSet<FaceId> = about(body, blend).collect();
        let [a, b] = one.supports;
        let [i, j] = one.setbacks;
        for (kept, onto, setbacks) in [(a, b, [i, j]), (b, a, [j, i])] {
            if !sides.contains(&kept) {
                continue;
            }
            let next: BTreeSet<FaceId> = about(body, onto)
                .filter(|f| sides.contains(f) && ![kept, last, end, blend].contains(f))
                .collect();
            for from in next
                .into_iter()
                .filter(|&f| rolls(body, (blend, last), kept, [f, onto]))
            {
                let mut out = |f: FaceId| -> Result<Option<Vec3>, BodyqError> {
                    let natural = natural_normal(body, f, one.at, tol, budget, stop)?;
                    Ok(natural.and_then(|n| crate::chain::outward(body, f, n)))
                };
                // the tip on the support the rail left, and that one smooth there with the next
                let (Some(p), Some(q)) = (out(from)?, out(onto)?) else {
                    continue;
                };
                if !crate::chain::within_tangency(p, q) {
                    continue;
                }
                let rolled = SquareEnd {
                    blend,
                    supports: [kept, from],
                    setbacks,
                    over: Some(last),
                    ..one
                };
                if found.replace(rolled).is_some() {
                    return Ok(None);
                }
            }
        }
    }
    Ok(Some(found.unwrap_or(one)))
}

/// `end` read as a square end of `blend` (module docs). The work is that of reading a curved support's
/// surface, at the tip alone; a plane's costs none.
fn read(
    body: &Brep,
    end: FaceId,
    blend: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SquareEnd>, BodyqError> {
    stop.check().map_err(|_| BodyqError::Cancelled)?;
    let tol = body.resolution().approx().mm();
    let Some(face) = body.face(end) else {
        return Ok(None);
    };
    let loops = face.loops();
    if loops.len() != 1 {
        return Ok(None);
    }
    let Some((_, n)) = plane_of(face.surface(), tol) else {
        return Ok(None);
    };
    // the blend's one run of edges, from its first use to its last
    let on_blend = |u: scx_brep::Use<'_>| u.edge().fins().any(|f| f.face == blend);
    let Some(seed) = body
        .face(blend)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .find_map(|u| u.edge().uses_on(|f| f.id() == end).next())
    else {
        return Ok(None);
    };
    let (mut first, mut last) = (seed, seed);
    while on_blend(first.prev()) {
        first = first.prev();
        if first.edge().id() == seed.edge().id() {
            return Ok(None);
        }
    }
    while on_blend(last.next()) {
        last = last.next();
    }
    let feet = [last.end().id(), first.start().id()];
    // the rail that ends at each foot: the support across it, and the way it leaves
    let mut rails: [Option<(FaceId, Vec3)>; 2] = [None; 2];
    for (foot, rail) in feet.iter().zip(&mut rails) {
        let Some(vertex) = body.vertex(*foot) else {
            return Ok(None);
        };
        for e in vertex.edges() {
            let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            if !fins.contains(&blend) || fins.contains(&end) {
                continue;
            }
            let (Some(&on), Some(back)) = (
                fins.iter().find(|&&f| f != blend),
                leaving(body, e.id(), *foot),
            ) else {
                return Ok(None);
            };
            if rail.replace((on, back)).is_some() {
                return Ok(None);
            }
        }
    }
    let [Some((a, back)), Some((b, other))] = rails else {
        return Ok(None);
    };
    if a == b || back.dot(n) * other.dot(n) <= 0.0 {
        return Ok(None);
    }
    let away = if back.dot(n) > 0.0 { -n } else { n };
    // The vertex the sharp edge goes on from, from the first foot on. All of the end up to there lies
    // on that support's surface, so on a plane the walk stops at the first corner that does not: a
    // wide face beside the blend is passed by at a look. The surfaces are read only where some edge
    // leads away from the end.
    let goes_on = |v: scx_brep::Vertex<'_>, along: &dyn Fn(Vec3) -> bool| {
        v.edges()
            .filter(|e| !e.fins().any(|f| f.face == end))
            .filter_map(|e| leaving(body, e.id(), v.id()))
            .any(along)
    };
    let flat = |f: FaceId| plane_of(body.face(f)?.surface(), tol);
    let on = flat(a);
    let mut at_use = last.next();
    loop {
        let v = at_use.end();
        if v.id() == feet[1] {
            return Ok(None);
        }
        let at = v.point();
        if on.is_some_and(|(o, n)| (at - o).dot(n).abs() > tol) {
            return Ok(None);
        }
        at_use = at_use.next();
        if !goes_on(v, &|way| way.dot(away) > scx_local::TANGENT_ANGLE) {
            continue;
        }
        let mut outward = |f: FaceId| -> Result<Option<Vec3>, BodyqError> {
            let natural = natural_normal(body, f, at, tol, budget, stop)?;
            Ok(natural.and_then(|n| crate::chain::outward(body, f, n)))
        };
        let (Some(p), Some(q), Some(m)) = (outward(a)?, outward(b)?, outward(end)?) else {
            continue;
        };
        let Some(line) = p.cross(q).normalized() else {
            continue;
        };
        let line = if line.as_vec().dot(away) < 0.0 {
            -line.as_vec()
        } else {
            line.as_vec()
        };
        if !goes_on(v, &|way| crate::chain::within_tangency(way, line)) {
            continue;
        }
        let Some((built, setbacks)) = built_plane(
            body,
            (end, blend),
            [(a, feet[0]), (b, feet[1])],
            (at, line),
            tol,
        ) else {
            continue;
        };
        // The feet lie into the supports from the sharp edge, one like the other: a cut's off a convex
        // edge, its end facing back over the blend, a fill's in a concave one, its end facing on. A face
        // that has a foot out beyond the edge is no blend of it: a wall leaning out past a corner.
        let turned = [(feet[0], q), (feet[1], p)]
            .map(|(foot, n)| body.vertex(foot).map_or(0.0, |f| (f.point() - at).dot(n)));
        let fills = m.dot(away) > 0.0;
        if !turned.iter().all(|&t| t != 0.0 && (t > 0.0) == fills) {
            continue;
        }
        // the builder's plane within the resolution over the end's own size
        let size = setbacks.iter().copied().fold(0.0, f64::max);
        if built.cross(n).length() * size <= tol {
            return Ok(Some(SquareEnd {
                face: end,
                blend,
                supports: [a, b],
                tip: v.id(),
                at,
                away,
                setbacks,
                over: None,
            }));
        }
    }
}

/// The normal of the plane the builder ends the blend on at `at`, `line` the edge's direction there,
/// and how far from the edge each of its `feet` is. Square to the edge, but that a support which ends
/// at the tip in a crease leaning over the blend has its rail end on that crease, and the plane turns
/// to hold it (`corner::held`, row `PF922`): the foot is off the square plane and the crease goes on
/// from it. `None` where a foot is off the square plane for no such crease.
fn built_plane(
    body: &Brep,
    (end, blend): (FaceId, FaceId),
    feet: [(FaceId, VertexId); 2],
    (at, line): (Point3, Vec3),
    tol: f64,
) -> Option<(Vec3, [f64; 2])> {
    let mut setbacks = [0.0; 2];
    let mut held: Vec<Vec3> = Vec::new();
    for ((support, foot), back) in feet.into_iter().zip(&mut setbacks) {
        let foot = body.vertex(foot)?;
        let from = foot.point() - at;
        let past = from.dot(line);
        *back = (from - line * past).length();
        if past.abs() <= tol {
            continue;
        }
        let crease = |e: scx_brep::Edge<'_>| {
            let on = |face: FaceId| e.fins().any(|f| f.face == face);
            on(support)
                && !on(end)
                && !on(blend)
                && leaving(body, e.id(), foot.id()).is_some_and(|way| way.dot(from) > 0.0)
        };
        if !foot.edges().any(crease) {
            return None;
        }
        held.push(from.normalized()?.as_vec());
    }
    let n = match held.as_slice() {
        [] => line,
        [d] => line - *d * line.dot(*d),
        [d, e, ..] => d.cross(*e),
    };
    Some((n.normalized()?.as_vec(), setbacks))
}

/// The unit normal of `face`'s surface at `p`, on its natural side, that of a flat one's plane past its
/// end too; `None` where `p` is off it by more than `tol` or it has none there.
fn natural_normal(
    body: &Brep,
    face: FaceId,
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, BodyqError> {
    let Some(surface) = body.face(face).map(scx_brep::Face::surface) else {
        return Ok(None);
    };
    if let Surface::Plane(plane) = surface {
        let n = plane.frame().z().as_vec();
        let on = (p - plane.frame().origin()).dot(n).abs() <= tol;
        return Ok(on.then_some(n));
    }
    // A flat net need not reach the tip: a support's may end at the blend's foot, short of the edge
    // the blend took. Its plane goes on.
    if let Surface::Nurbs(net) = surface
        && let Some((o, n)) = plane_of(surface, tol)
    {
        let middle = net.domain().mid();
        let natural = surface.normal(middle, [Approach::Above; 2]);
        let on = (p - o).dot(n).abs() <= tol;
        return Ok(natural
            .filter(|_| on)
            .map(|m| if m.as_vec().dot(n) < 0.0 { -n } else { n }));
    }
    let foot = match surface.invert(p, None, None, budget, stop) {
        Ok(i) => i.foot().at,
        Err(SurfaceError::Exhausted(x)) => return Err(x.into()),
        Err(SurfaceError::Stopped) => return Err(BodyqError::Cancelled),
        Err(_) => return Ok(None),
    };
    if (surface.point(foot) - p).length() > tol {
        return Ok(None);
    }
    Ok(surface
        .normal(foot, [Approach::Above; 2])
        .map(UnitVec3::as_vec))
}
