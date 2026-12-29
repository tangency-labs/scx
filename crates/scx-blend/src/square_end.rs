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
//! **Up to a stop.** On a round part whose rim runs into a slanting wall, the stop, the edge ends at
//! the stop, and between the plane square to it there and the stop a sliver of the part is left. Two
//! ends of the kind are read (row `PF10396`, first found and described in pull request #832):
//!
//! - the stop cuts the end's own arc: it takes the sharp edge off first, and the blend runs on under
//!   it to where it comes closest, the plane square to the line of the stop and the other support. One
//!   foot lies on the stop, and the end stands on the stop and on one support. It is an end of the
//!   blend on both supports where the blend's edge on the stop leads from that foot to its rail on the
//!   other one, and the tip is not outside that one ([`square_ends`], which is told the supports);
//! - the end is a triangle that touches the stop at the tip alone, as after the wall is turned, or
//!   along its side from the wall's foot to the tip, where the stop holds a line of the wall. No sharp
//!   edge goes on from the tip: both supports end there on the one stop (`stops_at`). Its plane is
//!   the builder's own, or leans on it where a support was turned since.
//!
//! An end wall drawn on the part has no sharp edge going on through it, and a face that a later
//! operation cut has lost its foot or its tip. Neither is read, and the caller does what it did before.

use std::collections::BTreeSet;

use scx_bodyq::BodyqError;
use scx_brep::{Brep, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Inversion};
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
    /// How far from the sharp edge the blend's foot on each support is, square to the edge: a chamfer's
    /// setbacks. Where a stop cuts the arc and [`square_ends`] names the support instead of the stop,
    /// the foot is still the one on the stop, and this is its distance, not that of the support's rail.
    pub setbacks: [f64; 2],
    /// The last piece of the blend, between it and the flat, where a support goes on smoothly into
    /// another face just before the end (module docs).
    pub over: Option<FaceId>,
}

/// What a flat beside a blend was read as.
#[derive(Debug, Clone, Copy)]
enum Read {
    /// The blend's square end.
    End(SquareEnd),
    /// A support of the blend, that passes for its end but for the smooth way the blend's edges leave
    /// it ([`leads_off`]). To which side they do is rounding, so on another radius it may not pass: there
    /// it is not read at all.
    Support(SquareEnd),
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
        if let Some(Read::End(mut end)) = whole(body, face, last, budget, stop)?
            && end.blend == blend
        {
            if let Some(on) = cut_by_stop(body, &end, supports, budget, stop)? {
                end.supports = on;
            }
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

/// The supports of `end` with the stop that cuts its arc put back for the one of `supports` it
/// stands in for (module docs, *Up to a stop*); `None` where the end is not cut so. Only the name is
/// put back: the feet and [`SquareEnd::setbacks`] stay as read, one of them on the stop.
fn cut_by_stop(
    body: &Brep,
    end: &SquareEnd,
    supports: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[FaceId; 2]>, BodyqError> {
    let tol = body.resolution().approx().mm();
    let [a, b] = end.supports;
    for (kept, cuts) in [(b, a), (a, b)] {
        let Some(&own) = supports.iter().find(|&&f| f != kept) else {
            continue;
        };
        if !supports.contains(&kept) || supports.contains(&cuts) {
            continue;
        }
        let mut step = |n| paid(budget, stop, n);
        if runs_under(body, end, (cuts, own), &mut step)?
            && within(body, own, end.at, tol, budget, stop)?
        {
            return Ok(Some(if kept == b { [own, b] } else { [a, own] }));
        }
    }
    Ok(None)
}

/// A step of a walk: takes the units of its work, or tells to end it.
type Step<'a> = dyn FnMut(u64) -> Result<(), BodyqError> + 'a;

/// The step of a walk under `budget` and `stop`.
fn paid(budget: &mut Budget, stop: &Stop, work: u64) -> Result<(), BodyqError> {
    stop.check().map_err(|_| BodyqError::Cancelled)?;
    Ok(budget.charge(work)?)
}

/// Whether the edge `e` is between the faces `a` and `b`. One unit for the edge and one a fin.
fn between(
    e: scx_brep::Edge<'_>,
    [a, b]: [FaceId; 2],
    step: &mut Step<'_>,
) -> Result<bool, BodyqError> {
    let mut on = [false; 2];
    step(1)?;
    for fin in e.fins() {
        step(1)?;
        on = [on[0] || fin.face == a, on[1] || fin.face == b];
        if on == [true; 2] {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `a` and `b` meet in an edge at `v`. One unit an edge and a fin looked at, a wire too.
fn meet_at(
    v: scx_brep::Vertex<'_>,
    on: [FaceId; 2],
    step: &mut Step<'_>,
) -> Result<bool, BodyqError> {
    for e in v.edges() {
        if between(e, on, step)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the blend of `end` runs on under the stop `cuts`: whether its edge on the stop leads from
/// its foot on the end to its rail on the support `own`. Read from the feet on, so the rest of the
/// blend's rim costs nothing. One unit an edge and a fin looked at, misses too.
fn runs_under(
    body: &Brep,
    end: &SquareEnd,
    (cuts, own): (FaceId, FaceId),
    step: &mut Step<'_>,
) -> Result<bool, BodyqError> {
    let uses = body
        .face(end.face)
        .into_iter()
        .flat_map(scx_brep::Face::uses);
    for arc in uses.map(scx_brep::Use::edge) {
        step(1)?;
        if !between(arc, [end.blend, end.face], step)? {
            continue;
        }
        for foot in [arc.start(), arc.end()] {
            for e in foot.edges() {
                if !between(e, [end.blend, cuts], step)? {
                    continue;
                }
                let far = if e.start().id() == foot.id() {
                    e.end()
                } else {
                    e.start()
                };
                if meet_at(far, [end.blend, own], step)? {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Whether `p` is on the surface of `face` or on the side of it where the material is.
fn within(
    body: &Brep,
    face: FaceId,
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let Some(surface) = body.face(face).map(scx_brep::Face::surface) else {
        return Ok(false);
    };
    let foot = match surface.invert(p, None, None, budget, stop) {
        Ok(i) => i.foot().at,
        Err(SurfaceError::Exhausted(x)) => return Err(x.into()),
        Err(SurfaceError::Stopped) => return Err(BodyqError::Cancelled),
        Err(_) => return Ok(false),
    };
    let out = surface
        .normal(foot, [Approach::Above; 2])
        .and_then(|n| crate::chain::outward(body, face, n.as_vec()));
    Ok(out.is_some_and(|n| (p - surface.point(foot)).dot(n) <= tol))
}

/// Whether both of `supports`, each with its foot, end by `v`, a corner of the triangle `end`, on one
/// and the same plane that goes through it: the stop the blended edge ended at (module docs, *Up to a
/// stop*). A support ends on it at `v` itself, or at its foot where the end's side from there to `v`
/// is on the stop.
///
/// One unit a fin looked at, and for a net as the stop one a control point.
fn stops_at(
    body: &Brep,
    end: FaceId,
    v: scx_brep::Vertex<'_>,
    supports: [(FaceId, VertexId); 2],
    step: &mut Step<'_>,
) -> Result<bool, BodyqError> {
    if body.face(end).is_none_or(|f| f.uses().take(4).count() != 3) || v.edges().take(5).count() > 4
    {
        return Ok(false);
    }
    let tol = body.resolution().approx().mm();
    let mut beside = BTreeSet::new();
    for fin in v.edges().flat_map(scx_brep::Edge::fins) {
        step(1)?;
        beside.insert(fin.face);
    }
    let mut found = false;
    for s in beside {
        if s == end || supports.iter().any(|(f, _)| *f == s) {
            continue;
        }
        let mut both = true;
        for (f, foot) in supports {
            both = meet_at(v, [f, s], step)?
                || match body.vertex(foot) {
                    Some(x) => {
                        meet_at(v, [end, s], step)?
                            && meet_at(x, [f, s], step)?
                            && meet_at(x, [end, s], step)?
                    }
                    None => false,
                };
            if !both {
                break;
            }
        }
        let Some(surface) = body.face(s).map(scx_brep::Face::surface).filter(|_| both) else {
            continue;
        };
        if let Surface::Nurbs(net) = surface {
            step(net.points().points().len() as u64)?;
        }
        if plane_of(surface, tol).is_none() {
            continue;
        }
        if found {
            return Ok(false);
        }
        found = true;
    }
    Ok(found)
}

/// Whether a support of the blend is seen to fold back along `end`: from the tip, a side of the end and
/// another edge of the support it stands on run one on the other. The blend then took the end's side
/// off the support and left the edge it lies on whole, so the support's outline goes out and back
/// along it, and bounds nothing there.
///
/// A screen to refuse by: the middle and the far end of the shorter edge are held to half the
/// resolution of the longer. That is no proof that they overlap all along.
///
/// # Errors
///
/// [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`]. One unit an edge and a fin looked at at the
/// tip, and for each of the two feet the control points of both edges' curves.
pub fn folds_back(
    body: &Brep,
    end: &SquareEnd,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    folds(body, end, &mut |work| paid(budget, stop, work))
}

/// [`folds_back`], paid by `step`.
fn folds(body: &Brep, end: &SquareEnd, step: &mut Step<'_>) -> Result<bool, BodyqError> {
    let Some(tip) = body.vertex(end.tip) else {
        return Ok(false);
    };
    // each edge at the tip on a support: which, and whether the end is on it too
    let mut sides = Vec::new();
    let mut others = Vec::new();
    for e in tip.edges() {
        step(1)?;
        let (mut on, mut of_end) = (Vec::new(), false);
        for fin in e.fins() {
            step(1)?;
            of_end |= fin.face == end.face;
            if end.supports.contains(&fin.face) {
                on.push(fin.face);
            }
        }
        if of_end {
            sides.push((e, on));
        } else {
            others.push((e, on));
        }
    }
    let long = |e: scx_brep::Edge<'_>| e.start().point().distance(e.end().point());
    for (side, on) in &sides {
        for (other, at) in &others {
            step(1)?;
            if !on.iter().any(|f| at.contains(f)) {
                continue;
            }
            let (short, whole) = if long(*side) <= long(*other) {
                (*side, *other)
            } else {
                (*other, *side)
            };
            if lies_on(body, short, whole, end.tip, step)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether the middle of `short` and its end away from `tip` are on `whole`, to half the resolution.
fn lies_on(
    body: &Brep,
    short: scx_brep::Edge<'_>,
    whole: scx_brep::Edge<'_>,
    tip: VertexId,
    step: &mut Step<'_>,
) -> Result<bool, BodyqError> {
    let (
        EdgeShape::Curve { curve, interval },
        EdgeShape::Curve {
            curve: along,
            interval: over,
        },
    ) = (short.shape(), whole.shape())
    else {
        return Ok(false);
    };
    // a look at a net's curve walks its spans
    let price = |c: &Curve| match c {
        Curve::Nurbs(net) => net.points().len() as u64,
        _ => 1,
    };
    let tol = body.resolution().approx().mm();
    let far = if short.start().id() == tip {
        interval.max()
    } else {
        interval.min()
    };
    for t in [interval.mid(), far] {
        step(price(curve) + price(along))?;
        let on = matches!(
            along.invert(curve.point(t), Some(over)),
            Ok(Inversion::Inside(foot)) if foot.distance <= tol
        );
        if !on {
            return Ok(false);
        }
    }
    Ok(true)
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
    ends_and_supports_of(body, faces, budget, stop).map(|(ends, _)| ends)
}

/// Whether one of `supports` is among `faces`, which are made a set in `among` when that is first
/// asked: a unit a face, before it is put in, and nothing where no end is found to ask it of.
fn on_asked(
    supports: [FaceId; 2],
    faces: &[FaceId],
    among: &mut Option<BTreeSet<FaceId>>,
    step: &mut Step<'_>,
) -> Result<bool, BodyqError> {
    if among.is_none() {
        let mut set = BTreeSet::new();
        for &f in faces {
            step(1)?;
            set.insert(f);
        }
        *among = Some(set);
    }
    Ok((among.iter()).any(|set| supports.iter().any(|s| set.contains(s))))
}

/// [`square_ends_of`], and those of `faces` with a flat support that only the smooth way they leave it
/// tells from an end ([`leads_off`]).
pub(crate) fn ends_and_supports_of(
    body: &Brep,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<SquareEnd>, Vec<FaceId>), BodyqError> {
    let mut out: Vec<SquareEnd> = Vec::new();
    let mut on_supports = Vec::new();
    let mut among = None;
    let mut known: BTreeSet<FaceId> = BTreeSet::new();
    for &blend in faces {
        stop.check().map_err(|_| BodyqError::Cancelled)?;
        for (end, last) in ends_about(body, blend) {
            let Some(read) = whole(body, end, last, budget, stop)? else {
                continue;
            };
            let (Read::End(one) | Read::Support(one)) = read;
            if one.blend != blend
                || on_asked(one.supports, faces, &mut among, &mut |n| {
                    paid(budget, stop, n)
                })?
            {
                continue;
            }
            if matches!(read, Read::Support(_)) {
                on_supports.push(blend);
            } else if known.insert(end) {
                out.push(one);
            }
        }
    }
    Ok((out, on_supports))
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
        if let Some(Read::End(one)) = whole(body, end, blend, budget, stop)?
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
) -> Result<Option<Read>, BodyqError> {
    let Some(read) = read(body, end, last, budget, stop)? else {
        return Ok(None);
    };
    let (Read::End(one) | Read::Support(one)) = read;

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
    let one = found.unwrap_or(one);
    Ok(Some(match read {
        Read::End(_) => Read::End(one),
        Read::Support(_) => Read::Support(one),
    }))
}

/// Whether an edge that sets out from a flat of normal `n` along the unit `way` leaves it: whether its
/// first tangent, followed for `long`, the distance between its two ends, comes away from the flat by
/// more than `tol`. That is not how far the edge itself gets, which a curved one does later. If not, it
/// leaves the flat smoothly, as the two edges a round ends in leave the round's own support, which is no
/// end of it; to which side is rounding alone.
fn leads_off(way: Vec3, long: f64, n: Vec3, tol: f64) -> bool {
    way.dot(n).abs() * long > tol
}

/// `end` read as a square end of `blend` (module docs). The work is that of reading a curved support's
/// surface, at the tip alone; a plane's costs none.
fn read(
    body: &Brep,
    end: FaceId,
    blend: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Read>, BodyqError> {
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
    // the rail that ends at each foot: the support across it, and to which side of the end it leaves
    let mut rails: [Option<(FaceId, f64)>; 2] = [None; 2];
    let mut leaves = true;
    for (foot, rail) in feet.iter().zip(&mut rails) {
        let Some(vertex) = body.vertex(*foot) else {
            return Ok(None);
        };
        for e in vertex.edges() {
            let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            if !fins.contains(&blend) || fins.contains(&end) {
                continue;
            }
            let long = e.start().point().distance(e.end().point());
            let (Some(&on), Some(back)) = (
                fins.iter().find(|&&f| f != blend),
                leaving(body, e.id(), *foot),
            ) else {
                return Ok(None);
            };
            leaves &= leads_off(back, long, n, tol);
            let back = back.dot(n);
            if rail.replace((on, back)).is_some() {
                return Ok(None);
            }
        }
    }
    let [Some((a, back)), Some((b, other))] = rails else {
        return Ok(None);
    };
    if a == b || back * other <= 0.0 {
        return Ok(None);
    }
    let away = if back > 0.0 { -n } else { n };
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
        let on = [(a, feet[0]), (b, feet[1])];
        let stopped = stops_at(body, end, v, on, &mut |n| paid(budget, stop, n))?;
        if !stopped && !goes_on(v, &|way| crate::chain::within_tangency(way, line)) {
            continue;
        }
        // the builder's plane within the resolution over the end's own size
        let built = built_plane(body, (end, blend), on, (at, line), tol)
            .filter(|(built, back)| built.cross(n).length() * back[0].max(back[1]) <= tol)
            .map(|(_, back)| back);
        // Up to a stop the plane may lean: where a support was turned since, the blend is made again on
        // it and cut by the plane as it was. The tip is still where both supports meet the stop, so
        // without the two the edge ends at a corner that is there already.
        // The setbacks are square to the edge, as the builder's own are (`built_plane`): a chamfer is
        // made again from them.
        let setback = |foot| {
            let from = body.vertex(foot)?.point() - at;
            Some((from - line * from.dot(line)).length())
        };
        let leaning = || Some([setback(feet[0])?, setback(feet[1])?]);
        let Some(setbacks) = built.or_else(|| stopped.then(leaning).flatten()) else {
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
        let one = SquareEnd {
            face: end,
            blend,
            supports: [a, b],
            tip: v.id(),
            at,
            away,
            setbacks,
            over: None,
        };
        return Ok(Some(if leaves {
            Read::End(one)
        } else {
            Read::Support(one)
        }));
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

#[cfg(test)]
mod tests {
    #![allow(
        clippy::unwrap_used,
        clippy::expect_used,
        clippy::indexing_slicing,
        clippy::panic
    )]
    use super::{SquareEnd, leads_off, runs_under, square_ends, stops_at};
    use scx_bodyq::BodyqError;
    use scx_brep::{Brep, Document, FaceId, op::PlainCx};
    use scx_num::budget::{Budget, Stop};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Surface;

    fn solid(corners: &[[f64; 3]], rings: &[Vec<usize>]) -> Brep {
        let corners: Vec<Point3> = corners.iter().map(|&p| Point3::from(p)).collect();
        scx_make::polyhedron(
            &corners,
            rings,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    }

    /// The face with just these corners.
    fn face(b: &Brep, corners: &[[f64; 3]]) -> FaceId {
        let is = |p: Point3| corners.iter().any(|&c| p.distance(Point3::from(c)) < 1e-9);
        b.faces()
            .find(|f| f.uses().count() == corners.len() && f.uses().all(|u| is(u.start().point())))
            .unwrap()
            .id()
    }

    const TIP: [f64; 3] = [0.0; 3];
    const FEET: [[f64; 3]; 2] = [[1.0, 0.0, 0.5], [0.0, 1.0, 0.25]];

    /// The corner x, y >= 0 of a block under the slanting stop z = 2(x + y), its upright edge chamfered
    /// 1 by 1 up to a plane that leans: z = x/2 + y/4.
    fn corner() -> Brep {
        let at = [
            TIP,
            FEET[0],
            FEET[1],
            [1.0, 0.0, -5.0],
            [0.0, 1.0, -5.0],
            [4.0, 0.0, -5.0],
            [4.0, 4.0, -5.0],
            [0.0, 4.0, -5.0],
            [4.0, 0.0, 8.0],
            [4.0, 4.0, 16.0],
            [0.0, 4.0, 8.0],
        ];
        let rings = [
            vec![1, 2, 4, 3],
            vec![0, 2, 1],
            vec![0, 8, 9, 10],
            vec![0, 1, 3, 5, 8],
            vec![4, 2, 0, 10, 7],
            vec![3, 4, 7, 6, 5],
            vec![5, 6, 9, 8],
            vec![6, 7, 10, 9],
        ];
        solid(&at, &rings)
    }

    /// The faces of `corner`: the end, the chamfer, the supports y = 0 and x = 0, the stop.
    fn named(b: &Brep) -> (FaceId, FaceId, [FaceId; 2], FaceId) {
        let [p, q] = FEET;
        let low = |x, y| [x, y, -5.0];
        let far = [[4.0, 0.0, 8.0], [0.0, 4.0, 8.0]];
        (
            face(b, &[TIP, p, q]),
            face(b, &[p, q, low(0.0, 1.0), low(1.0, 0.0)]),
            [
                face(b, &[TIP, p, low(1.0, 0.0), low(4.0, 0.0), far[0]]),
                face(b, &[TIP, q, low(0.0, 1.0), low(0.0, 4.0), far[1]]),
            ],
            face(b, &[TIP, far[0], [4.0, 4.0, 16.0], far[1]]),
        )
    }

    /// Every shorter grant, and a stop at every step, ends `walk` with that answer. Gives its steps.
    fn ends_early(
        mut walk: impl FnMut(&mut super::Step<'_>) -> Result<bool, BodyqError>,
        answer: bool,
    ) -> u64 {
        let mut costs = Vec::new();
        let got = walk(&mut |n| {
            costs.push(n);
            Ok(())
        });
        assert_eq!(got.unwrap(), answer);
        let whole: u64 = costs.iter().sum();
        let go = Stop::new();
        for grant in 0..whole {
            let mut budget = Budget::new(grant);
            let got = walk(&mut |n| super::paid(&mut budget, &go, n));
            assert!(matches!(got, Err(BodyqError::Exhausted { .. })), "{grant}");
        }
        for at in 0..costs.len() {
            let (stop, mut budget, mut used) = (Stop::new(), Budget::unlimited(), 0);
            let got = walk(&mut |n| {
                if used == at {
                    stop.set();
                }
                used += 1;
                super::paid(&mut budget, &stop, n)
            });
            assert!(matches!(got, Err(BodyqError::Cancelled)), "{at}");
            assert_eq!(used, at + 1);
        }
        whole
    }

    /// A long list of faces is made a set where an end is found to ask it of, a unit each: with the
    /// chamfer last, and with its support last, which makes the end none of theirs. Out of money, or
    /// stopped, on the way, that is the answer and no more of it is read. With no end nothing is made
    /// or paid, and the stop is asked all the same.
    #[test]
    fn a_long_list_of_faces_is_paid_where_an_end_asks_it() {
        const N: u32 = 200;
        let b = corner();
        let (end, chamfer, [support, _], _) = named(&b);
        let absent: Vec<FaceId> = (0..N).map(|k| FaceId::from_raw(1000 + k)).collect();
        let list = |last: &[FaceId]| [&absent, last].concat();
        for (faces, found) in [
            (list(&[chamfer]), vec![end]),
            (list(&[chamfer, support]), vec![]),
            (list(&[]), vec![]),
        ] {
            let go = Stop::new();
            let mut all = Budget::new(u64::MAX);
            let ends = super::square_ends_of(&b, &faces, &mut all, &go).unwrap();
            assert_eq!(ends.iter().map(|e| e.face).collect::<Vec<_>>(), found);
            if faces.contains(&chamfer) {
                assert!(all.used() >= faces.len() as u64);
            } else {
                assert_eq!(all.used(), 0);
            }
            for grant in 0..all.used() {
                let short = super::square_ends_of(&b, &faces, &mut Budget::new(grant), &go);
                assert!(
                    matches!(short, Err(BodyqError::Exhausted { .. })),
                    "{grant}"
                );
            }
            let halt = Stop::new();
            halt.set();
            let halted = super::square_ends_of(&b, &faces, &mut Budget::new(u64::MAX), &halt);
            assert!(matches!(halted, Err(BodyqError::Cancelled)));
        }
        // and at every entry of the set in turn
        for (faces, hit) in [(list(&[support]), true), (list(&[]), false)] {
            let on = [support, chamfer];
            let ask = |step: &mut super::Step<'_>| super::on_asked(on, &faces, &mut None, step);
            assert_eq!(ends_early(ask, hit), faces.len() as u64);
        }
        // made once: asked again it costs nothing
        let mut among = None;
        for costs in [u64::from(N), 0] {
            let mut paid = 0;
            let miss = super::on_asked([end, chamfer], &absent, &mut among, &mut |n| {
                paid += n;
                Ok(())
            });
            assert!(!miss.unwrap());
            assert_eq!(paid, costs);
        }
    }

    /// Row PF10396. A chamfer of 1 by 1 whose end leans reads as 1 by 1, whichever support is named
    /// first: its feet are 1.118 and 1.031 from the tip.
    #[test]
    fn a_leaning_end_tells_the_chamfers_own_setbacks() {
        let b = corner();
        let (end, blend, [a, c], _) = named(&b);
        for supports in [[a, c], [c, a]] {
            let read = square_ends(&b, blend, supports, &mut Budget::unlimited(), &Stop::new());
            let read = read.unwrap();
            assert_eq!(read.len(), 1);
            assert_eq!((read[0].face, read[0].supports), (end, supports));
            for back in read[0].setbacks {
                assert!((back - 1.0).abs() < 1e-12, "{back}");
            }
        }
    }

    /// The look for the stop pays for each fin, and for a net as the stop its control points first.
    #[test]
    fn the_look_for_the_stop_is_paid_and_stopped() {
        let b = corner();
        let (end, _, supports, top) = named(&b);
        let cost = |b: &Brep| {
            let at = |p: [f64; 3]| {
                b.vertices()
                    .find(|v| v.point().distance(Point3::from(p)) < 1e-9)
                    .unwrap()
            };
            let on = [
                (supports[0], at(FEET[0]).id()),
                (supports[1], at(FEET[1]).id()),
            ];
            ends_early(|step| stops_at(b, end, at(TIP), on, step), true)
        };
        let plain = cost(&b);
        let mut draft = b.clone().into_draft();
        let net = {
            let f = b.face(top).unwrap();
            f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap()
        };
        let points = net.points().points().len() as u64;
        draft.face_mut(top).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
        let (b, _) = draft.finish(&Document::default()).unwrap();
        assert_eq!(cost(&b), plain + points);
    }

    /// The blend's edge on the stop is looked for from the end's feet: a foot where 200 edges meet is
    /// paid edge by edge when none of them is it, and a rim of 200 edges elsewhere costs nothing.
    #[test]
    fn a_late_miss_under_the_stop_is_paid_and_a_long_rim_is_not_walked() {
        let n = 200;
        let mut at = vec![[0.0, 0.0, 30.0]];
        at.extend((0..n).map(|i| {
            let (s, c) =
                scx_num::fmath::sin_cos(core::f64::consts::TAU * f64::from(i) / f64::from(n));
            [50.0 * c, 50.0 * s, 0.0]
        }));
        let n = at.len() - 1;
        let next = |i: usize| i % n + 1;
        let mut rings: Vec<Vec<usize>> = (1..=n).map(|i| vec![0, i, next(i)]).collect();
        rings.push((1..=n).rev().collect());
        let b = solid(&at, &rings);
        let side = |i: usize| face(&b, &[at[0], at[i], at[next(i)]]);
        let base = face(&b, &at[1..]);
        let end = |end: FaceId, blend: FaceId| SquareEnd {
            face: end,
            blend,
            supports: [base, side(50)],
            tip: b.vertices().next().unwrap().id(),
            at: Point3::ORIGIN,
            away: Vec3::Z,
            setbacks: [1.0; 2],
            over: None,
        };
        let late = end(side(1), side(2));
        let on = (side(100), base);
        let cost = ends_early(|step| runs_under(&b, &late, on, step), false);
        assert!(cost >= 2 * n as u64, "{cost}");
        // the base is a blend with a rim of 200 edges here
        let rim = end(side(1), base);
        let on = (side(100), side(50));
        let cost = ends_early(|step| runs_under(&b, &rim, on, step), false);
        assert!(cost < 40, "{cost}");
    }

    /// The screen for a support that folds back pays for each edge and fin at the tip, a miss as well.
    #[test]
    fn the_screen_for_a_fold_is_paid_and_stopped() {
        let n = 60;
        let mut at = vec![[0.0, 0.0, 30.0]];
        at.extend((0..n).map(|i| {
            let (s, c) =
                scx_num::fmath::sin_cos(core::f64::consts::TAU * f64::from(i) / f64::from(n));
            [50.0 * c, 50.0 * s, 0.0]
        }));
        let n = at.len() - 1;
        let next = |i: usize| i % n + 1;
        let mut rings: Vec<Vec<usize>> = (1..=n).map(|i| vec![0, i, next(i)]).collect();
        rings.push((1..=n).rev().collect());
        let b = solid(&at, &rings);
        let side = |i: usize| face(&b, &[at[0], at[i], at[next(i)]]);
        let tip = b.vertices().find(|v| v.point().z > 20.0).unwrap().id();
        let end = SquareEnd {
            face: side(1),
            blend: side(30),
            supports: [side(2), side(n)],
            tip,
            at: Point3::ORIGIN,
            away: Vec3::Z,
            setbacks: [1.0; 2],
            over: None,
        };
        let cost = ends_early(|step| super::folds(&b, &end, step), false);
        assert!(cost >= 3 * n as u64, "{cost}");
    }

    /// The limit is what an edge gains on the flat over its own length. The same small angle counts on
    /// a long edge and is smooth on a short one, and a very short edge square to the flat counts.
    #[test]
    fn an_edge_leads_off_a_flat_by_more_than_the_resolution_over_its_length() {
        let tol = 2e-5;
        let way = |angle: f64| {
            Vec3::X * scx_num::fmath::cos(angle) + Vec3::Z * scx_num::fmath::sin(angle)
        };
        for (angle, long, off) in [
            (1.01e-4, 0.2, true),
            (0.99e-4, 0.2, false),
            (0.99e-4, 2.0, true),
            (core::f64::consts::FRAC_PI_2, 1e-4, true),
            (0.0, 1e3, false),
        ] {
            for side in [1.0, -1.0] {
                let got = leads_off(way(side * angle), long, Vec3::Z, tol);
                assert_eq!(got, off, "{angle} over {long}");
            }
        }
    }
}
