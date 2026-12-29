// Written for solidcorex. Apache-2.0.
//! Prepare one selection and require every carried blend on the new supports.
use super::{
    AskSize, BlendWhy, Brep, Carried, Cx, Done, EdgeShape, FaceId, Length, Moves, OffsetError,
    Picks, Section, Surface, flat_end, found, identified, rebuild, unsupported,
};
use crate::read_nets::OwnSurfaces;
use scx_blend::MixedPatch;
use scx_brep::UvSide;
use scx_curve::{AxialRange, Curve, CurveError};
use scx_local::{LocalError, Offsetting, blend::Recognised};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{SurfaceError, recognize};
use std::collections::{BTreeMap, BTreeSet, btree_map::Entry};

mod end_bevel;
pub(super) mod mixed;
mod reclip;
mod stop;
use super::mitre::{Mitred, Neighbour, rounding, stored};
use super::onward::{self, Allowance, Opened};
use super::relied::{Claim, Relied};
use super::resting::Rest;
pub(crate) use reclip::Recut;
pub(crate) use stop::a_round_stops;

/// A fixed selection during a drag. The original body stays borrowed by
/// the caller, so this cannot be reused with a different set of faces.
#[derive(Debug, Clone)]
pub(crate) struct Turn {
    carried: Vec<Carried>,
    sharp: Done<scx_local::Deleted>,
    corner: Option<mixed::Corner>,
}

/// Whether the edit leaves a face on its surface.
pub(crate) type Stays<'a> = &'a mut dyn FnMut(FaceId, &mut Cx<'_>) -> Result<bool, OffsetError>;

/// The blends that follow a move of `faces`, taken off, but a cut round ([`super::cuts`]) whose faces
/// all stay ([`Stays`], asked only of those): it is where it belongs, and what cuts it may be in
/// the way of taking it off. A net round beside them that is not
/// among those is refused by name: as an ordinary face it would stay where it is. With geometry
/// promotion off no net is read as a round, and that plain cut is the answer (row `PF8350`).
/// A cylinder or torus that would stay is the caller's to ask for ([`left_behind`]).
pub(crate) fn prepare_turn(
    body: &Brep,
    faces: &[FaceId],
    chamfers: &[FaceId],
    stays: Stays<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Turn>, OffsetError> {
    let mut budget = cx.budget();
    let turn = cx.metered(&mut budget, |cx| take_off(body, faces, chamfers, stays, cx))?;
    let carried = turn.as_ref().map_or(&[][..], |t| &t.carried);
    if cx.promotes() {
        cx.metered(&mut budget, |cx| all_read(body, faces, carried, cx))?;
    }
    Ok(turn)
}

/// A solid's smooth blend must continue the material normal. The
/// unsigned seam test alone also recognises the two sides of a cusp:
/// e.g. a plane that has just cut into the mouth of a rounded slot.
/// Exclude a rail only with a witness of opposite outward directions
/// on every shared edge. No orientation is inferred for sheets.
pub(crate) fn faces_back(body: &Brep, a: FaceId, b: FaceId) -> bool {
    use scx_brep::{Face, FaceSide, UseGeom};
    let (Some(first), Some(second)) = (body.face(a), body.face(b)) else {
        return false;
    };
    let normal = |face: Face<'_>, geom: &UseGeom| {
        let solid = |side| face.shell(side).region().is_solid();
        if solid(FaceSide::Front) == solid(FaceSide::Back) {
            return None;
        }
        let UseGeom::Pcurve { curve, interval } = geom else {
            return None;
        };
        let (lo, hi) = (interval.min(), interval.max());
        if lo >= hi {
            return None;
        }
        let uv = curve.enclose_over(lo, hi);
        let over = Extent2d::from_bounds(uv.x.lo, uv.y.lo, uv.x.hi, uv.y.hi)?;
        let n = face.surface().normal_direction_over(over)?;
        Some(if solid(FaceSide::Front) { -n } else { n })
    };
    let mut met = false;
    for x in first.uses() {
        for y in x.edge().uses_on(|face| face.id() == b) {
            let Some((n, m)) = normal(first, x.geom()).zip(normal(second, y.geom())) else {
                return false;
            };
            if n.dot(m).hi < 0.0 {
                met = true;
            } else {
                return false;
            }
        }
    }
    met
}

/// Refuse a net beside one of `faces` that is no blend of `carried` and runs on smoothly both
/// into that face and into another, the two not smooth with each other
/// ([`BlendWhy::Unread`]). Where they are, the net and the other are pieces of one wall that
/// the moved face all but touches: a flat just inside a bar.
///
/// Two faces with no shared edge are never read as smooth, so the middle one of three smooth
/// strips of one wall is refused too, though it is no round.
///
/// perf: the tangency proofs of each net beside a moved face that is not carried.
pub(super) fn all_read(
    body: &Brep,
    faces: &[FaceId],
    carried: &[Carried],
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let near: BTreeSet<_> = faces.iter().flat_map(|&id| beside(body, id)).collect();
    let mut budget = cx.budget();
    for net in near {
        if faces.contains(&net)
            || carried.iter().any(|c| c.face == net)
            || !body
                .face(net)
                .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
        {
            continue;
        }
        let peers = beside(body, net);
        for &moved in peers.iter().filter(|p| faces.contains(p)) {
            if !smooth(body, net, moved, cx, &mut budget)? || faces_back(body, net, moved) {
                continue;
            }
            for &other in peers.iter().filter(|&&p| p != moved) {
                if smooth(body, net, other, cx, &mut budget)?
                    && !faces_back(body, net, other)
                    && !smooth(body, moved, other, cx, &mut budget)?
                {
                    return Err(unsupported(net, BlendWhy::Unread));
                }
            }
        }
    }
    Ok(())
}

/// The rounds beside `faces` that `turn` does not carry, each with the one of `faces` it rolls on
/// ([`rolls_on`]): cylinders and tori, where a net is refused by [`prepare_turn`]. A bar out of a
/// block's side whose top cuts the round over that side gives the round a third face along its
/// rails, so it is read as no round, and it would stay at its height while the lid and its other
/// rounds moved (row `PF9819`). With them, named rounds cut at a mitre ([`cut_at_mitre`]).
///
/// perf: a walk over the faces beside `faces`, and the tangency proofs of each cylinder or torus
/// that looks like a round and is not carried. Without one nothing is charged.
pub(crate) fn left_behind(
    body: &Brep,
    faces: &[FaceId],
    turn: Option<&Turn>,
    cx: &mut Cx<'_>,
) -> Result<LeftBehind, OffsetError> {
    let carried = turn.map_or(&[][..], |t| &t.carried);
    let run: Vec<_> = carried.iter().map(Neighbour::of).collect();
    let mut budget = cx.budget();
    let (mut relied, mut on_edges) = (Vec::new(), Vec::new());
    Ok(LeftBehind {
        pairs: cx.metered(&mut budget, |cx| {
            uncarried(body, faces, carried, (&mut relied, &mut on_edges), cx)
        })?,
        mitred: cx.metered(&mut budget, |cx| {
            cut_at_mitre(body, faces, &run, &mut relied, cx)
        })?,
        relied,
        on_edges,
    })
}

/// A round that rests on an edge, and the faces past that edge, each with the edge's pieces which
/// bound it.
pub(crate) type OnEdge = (FaceId, BTreeMap<FaceId, Vec<scx_brep::EdgeId>>);

/// What an edit of some faces may leave behind; which of it does is told by the edit.
#[derive(Debug, Clone, Default)]
pub(crate) struct LeftBehind {
    /// A round that is not carried, and a named face it rolls on.
    pub(crate) pairs: Vec<(FaceId, FaceId)>,
    pub(crate) mitred: Vec<Mitred>,
    /// A round that rests on an edge of a named face, once, and the faces past that edge, each with
    /// the edge's pieces which bound it.
    pub(crate) on_edges: Vec<OnEdge>,
    /// What the walls the edit builds are to be held to ([`Relied::hold`]).
    pub(crate) relied: Vec<Relied>,
}

/// [`left_behind`]'s pairs, given the blends that are carried. The rounds that rest on an edge of one of
/// `faces`, a face past the edge, on a ledge the body tells go to `on_edges`: moving that face takes the
/// edge from under the ball.
pub(super) fn uncarried(
    body: &Brep,
    faces: &[FaceId],
    carried: &[Carried],
    (relied, on_edges): (&mut Vec<Relied>, &mut Vec<OnEdge>),
    cx: &mut Cx<'_>,
) -> Result<Vec<(FaceId, FaceId)>, OffsetError> {
    let mut budget = cx.budget();
    let mut left = Vec::new();
    // how each round beside them rests, read once
    let mut rests: BTreeMap<FaceId, Option<Rest>> = BTreeMap::new();
    let mut under: BTreeSet<FaceId> = BTreeSet::new();
    for &side in faces {
        for round in beside(body, side) {
            if carried.iter().any(|c| c.face == round)
                || !body.face(round).is_some_and(|f| {
                    matches!(f.surface(), Surface::Cylinder(_) | Surface::Torus(_))
                })
            {
                continue;
            }
            let stays = cx.metered(&mut budget, |cx| {
                if faces.contains(&round) {
                    cut_off(body, round, side, faces, relied, cx)
                } else {
                    if rolls_on(body, round, side, relied, cx)? {
                        return Ok(true);
                    }
                    // or rests on an edge, with no second face to be tangent to (row PF11200)
                    let rest = match rests.entry(round) {
                        Entry::Occupied(o) => o.into_mut(),
                        Entry::Vacant(v) => {
                            let mut budget = cx.budget();
                            v.insert(charged(cx, &mut budget, |budget, stop| {
                                super::resting::read(body, round, budget, stop)
                            })?)
                        }
                    };
                    let Some(rest) = rest else {
                        return Ok(false);
                    };
                    if rest.ledge.is_some() && rest.past.contains_key(&side) {
                        under.insert(round);
                    }
                    Ok(rest.wall == side)
                }
            })?;
            if stays {
                left.push((round, side));
            }
        }
    }
    // (each was read above, for more than this)
    charged(cx, &mut budget, |budget, stop| {
        for round in under {
            super::feet::pay((&mut *budget, stop))?;
            if let Some(rest) = rests.remove(&round).flatten() {
                on_edges.push((round, rest.past));
            }
        }
        Ok(())
    })?;
    Ok(left)
}

/// The faces with an edge on `id`.
fn beside(body: &Brep, id: FaceId) -> BTreeSet<FaceId> {
    body.face(id)
        .into_iter()
        .flat_map(|f| f.uses().flat_map(|u| u.edge().fins()))
        .map(|n| n.face)
        .filter(|&n| n != id)
        .collect()
}

fn smooth(
    body: &Brep,
    a: FaceId,
    b: FaceId,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    cx.metered(budget, |cx| {
        scx_local::blend::smooth_between(body, a, b, cx)
    })
    .map_err(OffsetError::Local)
}

/// Whether `a` and `b` share an edge along the whole of which they are tangent: exactly, as
/// [`scx_local::blend::identify`] reads a cylinder's or a torus's rails, and within the pin's 5
/// degrees beside a net ([`smooth`]). A wall that is an arc 2 degrees off its end is no round, and
/// stays where it is.
fn runs_on(
    body: &Brep,
    a: FaceId,
    b: FaceId,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    let net = |id: FaceId| {
        body.face(id)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    if net(a) || net(b) {
        return smooth(body, a, b, cx, budget);
    }
    let Some(face) = body.face(a) else {
        return Ok(false);
    };
    for e in face.uses().map(scx_brep::Use::edge) {
        if a != b
            && e.fins().any(|n| n.face == b)
            && charged(cx, budget, |budget, stop| {
                crate::standing::tangent_within(body, e.id(), budget, stop)
            })?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The rounds among `faces` that are read as none, that a face cuts and that are mitred with a round
/// of `run`: whether a cut reaches the mitre is told by where the edit puts it ([`Mitred::meets`]).
pub(crate) fn cut_at_mitre(
    body: &Brep,
    faces: &[FaceId],
    run: &[Neighbour],
    relied: &mut Vec<Relied>,
    cx: &mut Cx<'_>,
) -> Result<Vec<Mitred>, OffsetError> {
    let mut budget = cx.budget();
    let mut left = Vec::new();
    for &id in faces {
        let Some(face) = body.face(id) else {
            continue;
        };
        let near = beside(body, id);
        let (with, others): (Vec<_>, Vec<_>) = near
            .into_iter()
            .partition(|n| run.iter().any(|c| c.face == *n));
        if with.is_empty() || !matches!(face.surface(), Surface::Cylinder(_) | Surface::Torus(_)) {
            continue;
        }
        // every one of them: a caller lets off a face that stays, and that says nothing of the
        // round's other face
        let mut rolls = Vec::new();
        for &side in faces.iter().filter(|s| others.contains(s)) {
            if cx.metered(&mut budget, |cx| rolls_on(body, id, side, relied, cx))? {
                rolls.push(side);
            }
        }
        if rolls.is_empty() {
            continue;
        }
        let read = cx.metered(&mut budget, |cx| identified(body, id, cx))?;
        if matches!(read, Recognised::Found(_)) {
            continue;
        }
        let (mut on, mut cuts) = (BTreeSet::new(), Vec::new());
        for other in others {
            if runs_on(body, id, other, cx, &mut budget)? {
                on.insert(other);
            } else {
                cuts.push(other);
            }
        }
        let mut mitres = Vec::new();
        for n in with {
            // one that runs on smoothly has no mitre to move
            if !runs_on(body, id, n, cx, &mut budget)? {
                mitres.extend(run.iter().find(|c| c.face == n).cloned());
            }
        }
        if !cuts.is_empty() && !mitres.is_empty() {
            left.push(Mitred::new(id, rolls, on, cuts, mitres));
        }
    }
    Ok(left)
}

/// A range that holds every point of `edges` along the axis through `origin`, read to within `tol`
/// and widened by it ([`AxialRange::outward`]). `None` where one cannot be read, and of none.
pub(crate) fn reach_of<'a>(
    edges: impl Iterator<Item = scx_brep::Edge<'a>>,
    (origin, axis): (Point3, UnitVec3),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, OffsetError> {
    let Some(mut range) = AxialRange::new(origin, axis, tol) else {
        return Ok(None);
    };
    for e in edges {
        let read = match e.shape() {
            EdgeShape::Curve { curve, interval } => range.add(curve, *interval),
            EdgeShape::Collapsed => range.add_point(e.start().point()),
        };
        if read.is_none() {
            return Ok(None);
        }
    }
    range.outward(budget, stop).map_err(unread_range)
}

/// The error of an [`AxialRange::outward`] that was stopped or ran out.
pub(super) fn unread_range(e: CurveError) -> OffsetError {
    match e {
        CurveError::Stopped => OffsetError::Stopped,
        _ => OffsetError::Exhausted,
    }
}

/// `f` on `budget`, its work noted in the scratch, by which the callers' own budgets are charged.
pub(crate) fn charged<T>(
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    f: impl FnOnce(&mut Budget, &Stop) -> Result<T, OffsetError>,
) -> Result<T, OffsetError> {
    let before = budget.used();
    let made = f(budget, cx.stop);
    cx.scratch.note_charged(budget.used() - before);
    made
}

/// One face of a walk over many: a unit of `budget`, and `stop` polled.
pub(super) fn step(budget: &mut Budget, stop: &Stop) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    budget.charge(1).map_err(|_| OffsetError::Exhausted)
}

/// [`super::rail_normal`], or `None` where it cannot be read: that says nothing of the body, and
/// the proofs decide. A stop is an error.
fn normal_at(
    body: &Brep,
    round: FaceId,
    other: FaceId,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Vec3>, OffsetError> {
    step(budget, cx.stop)?;
    match super::rail_normal(body, round, other, cx) {
        Ok(n) => Ok(Some(n)),
        Err(e @ (OffsetError::Stopped | OffsetError::Exhausted)) => Err(e),
        Err(_) => Ok(None),
    }
}

/// Whether the cylinder or torus `round` runs on smoothly into `side` along its rulings, and so
/// into another face at an angle with it: a round between the two, though a third face may cut
/// its rails, so that it is not read as one ([`contacts`]). Between parallel faces it is the end of
/// a slot, and no round.
///
/// A face is proved tangent only where its normal at the rail says it may be ([`may_run_on`]), so
/// that nothing is charged for a body without such a round.
pub(crate) fn rolls_on(
    body: &Brep,
    round: FaceId,
    side: FaceId,
    relied: &mut Vec<Relied>,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    Ok(!contacts(body, round, side, relied, cx)?.is_empty())
}

/// Whether `round`, moved with `side` among `faces`, is what a feature left of a round that has its
/// other half elsewhere: `round` itself meets `side` alone, and the piece or the face the rest of
/// it runs on into stays.
fn cut_off(
    body: &Brep,
    round: FaceId,
    side: FaceId,
    faces: &[FaceId],
    relied: &mut Vec<Relied>,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let found = contacts(body, round, side, relied, cx)?;
    let whole = found.iter().any(|c| c.piece == round && !c.covered);
    let stays = |c: &Contact| !faces.contains(&c.other) && (c.covered || !faces.contains(&c.piece));
    Ok(!whole && found.iter().any(stays))
}

/// The other face a round runs on into, besides the one it was asked for.
struct Contact {
    /// The round, or another piece of it.
    piece: FaceId,
    other: FaceId,
    /// No edge is left between the two: a feature covers the whole rail.
    covered: bool,
}

/// The faces at an angle with `side` that `round`, which runs on smoothly into `side`, runs on into
/// besides. A bar as long as the round leaves it in two pieces, one on each of the two faces, and
/// they are read together ([`pieces`]); one over the whole rail leaves a single piece and no edge to
/// the other face, which is found by its surface ([`touches`]). That face is asked for wherever no
/// edge is proved tangent: a face across an edge along the round, such as the top of the bar itself,
/// is no other side of it for being there. Empty where `round` is not on `side`.
/// A cylinder that turns through more than half a circle between the two, as the large end of a link
/// does, rounds no corner of theirs and is none of these.
fn contacts(
    body: &Brep,
    round: FaceId,
    side: FaceId,
    relied: &mut Vec<Relied>,
    cx: &mut Cx<'_>,
) -> Result<Vec<Contact>, OffsetError> {
    let mut budget = cx.budget();
    let budget: &mut Budget = &mut budget;
    if !along(body, round).contains(&side) || !may_run_on(body, round, side, cx, budget)? {
        return Ok(Vec::new());
    }
    let on = normal_at(body, round, side, cx, budget)?;
    let corner = |on: Vec3, n: Vec3| {
        super::at_an_angle([on, n])
            && match body.face(round).map(|f| (f, f.surface())) {
                Some((f, Surface::Cylinder(c))) => {
                    !super::link::turns_past_half(f, c, (on + n) * c.sense().sign())
                }
                _ => true,
            }
    };
    let solid = charged(cx, budget, |budget, stop| {
        same_solid(body, round, budget, stop)
    })?;
    let mut may = Vec::new();
    let same = charged(cx, budget, |budget, stop| {
        pieces(body, round, &solid, budget, stop)
    })?;
    for &piece in &same {
        for other in along(body, piece) {
            if other == side || !may_run_on(body, piece, other, cx, budget)? {
                continue;
            }
            let n = normal_at(body, piece, other, cx, budget)?;
            if on.zip(n).is_none_or(|(on, n)| corner(on, n)) {
                may.push((piece, other));
            }
        }
    }
    // the proofs are asked only where the surfaces say there is another side
    let mut hidden = None;
    if may.is_empty() {
        let found = covered(
            body,
            round,
            side,
            (on, &corner),
            (&solid, &same),
            relied,
            cx,
            budget,
        )?;
        if found.is_empty() {
            return Ok(found);
        }
        hidden = Some(found);
    }
    if !runs_on(body, round, side, cx, budget)? {
        return Ok(Vec::new());
    }
    let mut found = Vec::new();
    for (piece, other) in may {
        if runs_on(body, piece, other, cx, budget)? && !runs_on(body, side, other, cx, budget)? {
            found.push(Contact {
                piece,
                other,
                covered: false,
            });
        }
    }
    match hidden {
        Some(hidden) => Ok(hidden),
        None if found.is_empty() => covered(
            body,
            round,
            side,
            (on, &corner),
            (&solid, &same),
            relied,
            cx,
            budget,
        ),
        None => Ok(found),
    }
}

/// The faces of `solid` that the whole surface of `round` touches at an angle with `side` and that
/// have no edge along it: a feature covers the rail from end to end. `on` is the normal at `side`,
/// and `corner` whether two normals are those of a corner's two sides. A net that cannot be told from
/// the hidden side counts as it, unless a side is there to be seen ([`runs_out`]) and none is hidden.
fn covered(
    body: &Brep,
    round: FaceId,
    side: FaceId,
    (on, corner): (Option<Vec3>, &dyn Fn(Vec3, Vec3) -> bool),
    (solid, same): (&BTreeSet<FaceId>, &[FaceId]),
    relied: &mut Vec<Relied>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Vec<Contact>, OffsetError> {
    let (Some(on), Some(face)) = (on, body.face(round)) else {
        return Ok(Vec::new());
    };
    let zone = body.resolution().zone().mm();
    // The hidden side need not be near by its edges: a slot along the rail and round the corners
    // leaves two faces between. Of a straight round it is beside the run, along the axis.
    let axis = match face.surface() {
        Surface::Cylinder(c) => Some((c.frame().origin(), c.frame().z())),
        _ => None,
    };
    let span = |f: scx_brep::Face<'_>, budget: &mut Budget, stop: &Stop| match axis {
        Some(axis) => reach_of(f.uses().map(scx_brep::Use::edge), axis, zone, budget, stop),
        None => Ok(None),
    };
    // one with an edge along the round is not hidden: the proofs have its answer
    let known = along(body, round);
    let (mut hidden, open) = charged(cx, budget, |budget, stop| {
        let (mut hidden, mut open) = (Vec::new(), Vec::new());
        let mut run = None;
        for &other in solid {
            step(budget, stop)?;
            if other == round || other == side || known.contains(&other) {
                continue;
            }
            let Some(beyond) = body.face(other) else {
                continue;
            };
            let of = |t: &Touch| match t {
                Touch::At(n) => corner(on, *n),
                Touch::Unknown => true,
                Touch::No | Touch::Past(_) => false,
            };
            // the closed forms first, a net after the reading along the axis
            let net = match beyond.surface() {
                Surface::Nurbs(_) | Surface::Procedural(_) => true,
                s if of(&Touch::of(touches(face.surface(), s, zone))) => false,
                _ => continue,
            };
            let run = match run {
                Some(run) => run,
                None => *run.insert(span(face, budget, stop)?),
            };
            // both are widened by the zone; one that could not be read may be beside it
            let overlap = run
                .zip(span(beyond, budget, stop)?)
                .is_none_or(|(a, b)| a[1].min(b[1]) - a[0].max(b[0]) > 4.0 * zone);
            if !overlap {
                continue;
            }
            let contact = Contact {
                piece: round,
                other,
                covered: true,
            };
            if !net {
                hidden.push(contact);
                continue;
            }
            match freeform_touches(face, side, beyond, zone, budget, stop)? {
                Touch::Unknown => open.push(contact),
                Touch::Past(circle) => {
                    relied.push(Relied::new(round, other, Claim::Apart(circle, zone)));
                }
                t if of(&t) => hidden.push(contact),
                _ => {}
            }
        }
        Ok((hidden, open))
    })?;
    if !open.is_empty() && !runs_out(body, same, side, on, cx, budget)? {
        hidden.extend(open);
    }
    Ok(hidden)
}

/// Whether one of the pieces `same` of a round is proved to run on smoothly into a face other than
/// `side`, elsewhere than where the normal is `on`: the face at the end of a slot does into the
/// wall across it. The round then ends there, and no feature hides a side of it.
fn runs_out(
    body: &Brep,
    same: &[FaceId],
    side: FaceId,
    on: Vec3,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    for &piece in same {
        for other in along(body, piece) {
            if other == side || !may_run_on(body, piece, other, cx, budget)? {
                continue;
            }
            let n = normal_at(body, piece, other, cx, budget)?;
            // a face across the same rail as `side` is no end of it
            let apart = n.is_some_and(|n| (n - on).length() > 1e-3);
            if apart && runs_on(body, piece, other, cx, budget)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The faces of the solid or solids that `id` bounds, all their shells; of its own shells where it
/// bounds none. Another solid's face, however it lies, is no side of a round of this one.
fn same_solid(
    body: &Brep,
    id: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let own = body.face(id).map(|f| f.record().sides);
    let own: Vec<_> = own
        .into_iter()
        .flatten()
        .filter_map(|s| body.shell(s))
        .collect();
    let mut solids = own
        .iter()
        .map(|s| s.region())
        .filter(|r| r.is_solid())
        .peekable();
    let shells: Vec<_> = if solids.peek().is_some() {
        solids.flat_map(scx_brep::Region::shells).collect()
    } else {
        own.clone()
    };
    let mut faces = BTreeSet::new();
    for (f, _) in shells.into_iter().flat_map(scx_brep::Shell::faces) {
        step(budget, stop)?;
        faces.insert(f.id());
    }
    Ok(faces)
}

/// The normal where the whole surface of `round`, a cylinder or a torus, touches that of a plane or
/// a cylinder along a ruling, both facing the same way; `None` where they do not touch within
/// `zone`. perf: closed forms.
fn touches(round: &Surface, other: &Surface, zone: f64) -> Option<Vec3> {
    // the sine up to which two directions are one, a ruling's own test
    let one = |a: Vec3, b: Vec3| a.cross(b).length() <= scx_local::TANGENT_ANGLE;
    match (round, other) {
        (Surface::Cylinder(c), Surface::Plane(p)) => {
            let (n, z) = (p.frame().z().as_vec(), c.frame().z().as_vec());
            let high = (c.frame().origin() - p.frame().origin()).dot(n);
            let reach = c.sense().sign() * c.radius().mm();
            (n.dot(z).abs() <= scx_local::TANGENT_ANGLE && (high + reach).abs() <= zone)
                .then_some(n)
        }
        (Surface::Cylinder(c), Surface::Cylinder(k)) => {
            let z = c.frame().z().as_vec();
            let apart = c.frame().origin() - k.frame().origin();
            let apart = apart - z * apart.dot(z);
            let far = apart.length();
            if !one(z, k.frame().z().as_vec()) || far <= zone {
                return None;
            }
            // from the axis of `k` out through that of `c`, and the other way
            [apart * (1.0 / far), apart * (-1.0 / far)]
                .into_iter()
                .find_map(|e| {
                    let at = apart + e * c.radius().mm();
                    let level = at.dot(e);
                    let same = c.sense().sign() == k.sense().sign() * level.signum();
                    ((level.abs() - k.radius().mm()).abs() <= zone && same)
                        .then(|| e * c.sense().sign())
                })
        }
        (Surface::Torus(t), Surface::Plane(p)) => {
            let n = p.frame().z().as_vec();
            let high = (t.frame().origin() - p.frame().origin()).dot(n);
            let reach = t.sense().sign() * t.minor().mm();
            (one(n, t.frame().z().as_vec()) && (high + reach).abs() <= zone).then_some(n)
        }
        (Surface::Torus(t), Surface::Cylinder(k)) => {
            let z = t.frame().z().as_vec();
            let apart = t.frame().origin() - k.frame().origin();
            let apart = apart - z * apart.dot(z);
            let out = t.sense().sign() * k.sense().sign();
            let same = one(z, k.frame().z().as_vec()) && apart.length() <= zone;
            // the side at an angle with it is a plane across the axis: any radius stands for all
            (same && (t.major().mm() + out * t.minor().mm() - k.radius().mm()).abs() <= zone)
                .then(|| t.frame().x().as_vec())
        }
        _ => None,
    }
}

/// Whether the whole surface of a round touches another face's.
enum Touch {
    /// With the normal there.
    At(Vec3),
    No,
    /// Not on the surface it is on, nor anywhere [`onward::wall`] says a wall on it goes on to: the
    /// face the edit builds is still to be proved apart from this ball, whatever way it was
    /// continued ([`Relied::hold`]).
    Past(Circle),
    /// The face cannot be read, so it may be the hidden side.
    Unknown,
}

impl Touch {
    fn of(at: Option<Vec3>) -> Self {
        at.map_or(Self::No, Self::At)
    }
}

/// [`touches`] for a net or a procedural face. A net that is a plane or a cylinder over its own
/// domain is read as that where that touches the round. Where it does not, the net is no plane or
/// cylinder beyond its ends for that: it is ruled out where the net itself, gone on along its end
/// spans over all that a wall on it is continued over when a round comes off
/// ([`scx_local::wall_range`]), is proved not to touch the ball of the round half way along its edge
/// with `side` ([`clear_of`]), and that takes it past the ball.
///
/// Any other is read against that ball too. Where the
/// surface's nearest point to the centre touches the ball, so may the face. Else it may still be
/// what a feature that hides the rail left of the side, ended short of it: how the side went on is
/// not known, neither its slope nor its bend. The one thing that rules it out is a point of the face
/// itself inside the ball ([`enters`]): what is left of a side was all there when the ball rolled on
/// it, and a ball at rest has nothing of its side inside. A point of the surface that the face does
/// not hold says nothing, and neither does how far round the face goes. A ball that a side bulges
/// into away from the rail would be no such ball, so the surface must be clear of touching it
/// anywhere too.
///
/// What none of these tells is [`Touch::Unknown`].
fn freeform_touches(
    round: scx_brep::Face<'_>,
    side: FaceId,
    beyond: scx_brep::Face<'_>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Touch, OffsetError> {
    let other = beyond.surface();
    let failed = |e| match e {
        SurfaceError::Exhausted(_) => Err(OffsetError::Exhausted),
        SurfaceError::Stopped => Err(OffsetError::Stopped),
        _ => Ok(Touch::Unknown),
    };
    let rail = round
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| e.fins().any(|n| n.face == side) && super::rules(round.surface(), e.shape()));
    let Some(p) = rail.and_then(scx_brep::Edge::middle) else {
        return Ok(Touch::Unknown);
    };
    let Some(circle) = Circle::of(round.surface(), p) else {
        return Ok(match round.surface() {
            Surface::Cylinder(_) | Surface::Torus(_) => Touch::Unknown,
            _ => Touch::No,
        });
    };
    if let (Surface::Nurbs(net), Some(within)) = (other, Accuracy::new(Length::from_mm(zone))) {
        // whatever geometry promotion says: the body keeps its net
        match recognize(other, &net.domain(), within, budget, stop) {
            Ok(Some(read)) => {
                // the plane and the round are each held to `zone`
                if let Some(n) = touches(round.surface(), &read.surface, 2.0 * zone) {
                    return Ok(Touch::At(n));
                }
                if misses(other, &read.surface, &circle, zone, budget, stop)? {
                    return Ok(Touch::Past(circle));
                }
            }
            Ok(None) => {}
            Err(e) => return failed(e),
        }
    }
    let (centre, radius) = (circle.centre, circle.radius);
    let foot = match other.invert(centre, None, None, budget, stop) {
        Ok(foot) => foot.foot().at,
        Err(e) => return failed(e),
    };
    let Some(n) = other.normal(foot, [Approach::Above; 2]) else {
        return Ok(Touch::Unknown);
    };
    let n = n.as_vec();
    let nearest = other.point(foot);
    let to = centre - nearest;
    let high = to.dot(n);
    let gap = (to - n * high).length();
    if gap <= zone && (high + circle.sign * radius).abs() <= zone {
        return Ok(Touch::At(n));
    }
    let domain = other.domain();
    let (ParamDomain::Bounded(u), ParamDomain::Bounded(v)) = (domain.u, domain.v) else {
        return Ok(Touch::Unknown);
    };
    let all = Extent2d::from_intervals(u, v);
    if enters(beyond, foot, &circle, zone, budget, stop)?
        && clear_of(
            other,
            all,
            &circle,
            zone,
            &mut Allowance::new(),
            budget,
            stop,
        )?
    {
        return Ok(Touch::No);
    }
    Ok(Touch::Unknown)
}

/// Whether `net`, read as the plane or cylinder `read` over its own domain, is proved not to touch
/// the ball of `circle` anywhere a wall on it is continued to ([`onward::wall`]). That range has to
/// take it past the ball, and past the place of `read` nearest to it, so that the ball does not lie
/// beyond what is looked at.
fn misses(
    net: &Surface,
    read: &Surface,
    circle: &Circle,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let Some(place) = nearest_on(read, circle.centre, zone) else {
        return Ok(false);
    };
    let far = circle.radius + 2.0 * zone + circle.off;
    let ball = (circle.centre, far);
    // a wall no farther from `read` than this ball is touches it no farther from the place than so
    let miss = ((place - circle.centre).length() - circle.radius).abs() + 2.0 * zone + circle.off;
    let about = ((2.0 * circle.radius * miss).sqrt() + miss).min(far);
    let mut left = Allowance::new();
    let Some(to) = onward::wall(net, (place, about), &[ball], &mut left, budget, stop)? else {
        return Ok(false);
    };
    clear_of(net, to, circle, zone, &mut left, budget, stop)
}

/// The point of a plane or a cylinder nearest to `p`; `None` for one of no other kind, which
/// [`touches`] does not compare, and on the axis.
fn nearest_on(surface: &Surface, p: Point3, zone: f64) -> Option<Point3> {
    match surface {
        Surface::Plane(s) => {
            let n = s.frame().z().as_vec();
            Some(p - n * (p - s.frame().origin()).dot(n))
        }
        Surface::Cylinder(s) => {
            let (z, v) = (s.frame().z().as_vec(), p - s.frame().origin());
            let up = z * v.dot(z);
            let out = v - up;
            let far = out.length();
            (far > zone).then(|| s.frame().origin() + up + out * (s.radius().mm() / far))
        }
        _ => None,
    }
}

/// How often the way from the foot to the middle of the face is halved in [`enters`].
const STEPS: i32 = 12;

/// Whether `face` is proved to have a point inside the ball of `circle`: one within its loops, away
/// from them, and nearer to the centre than the radius by two zones, all that
/// its evaluation and the centre may be off counted against it. Looked for from `foot`, the
/// nearest point of the whole surface, on towards the middle of the face, for the foot may lie on
/// the face's boundary or off it. Which points are asked proves nothing, and none found is no proof
/// that there is none.
fn enters(
    face: scx_brep::Face<'_>,
    foot: Point2,
    circle: &Circle,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let Some(middle) = face.record().uv_extent().map(|e| e.mid()) else {
        return Ok(false);
    };
    let ways = std::iter::once(0.0).chain((0..=STEPS).rev().map(|k| fmath::powi(0.5, k)));
    for t in ways {
        step(budget, stop)?;
        let uv = Point2::new(
            foot.x + (middle.x - foot.x) * t,
            foot.y + (middle.y - foot.y) * t,
        );
        let at = Extent2d::from_corners(uv, uv).and_then(|at| face.surface().box_over(at));
        let most = circle.radius - 2.0 * zone - circle.off;
        let near = at.is_some_and(|b| b.max_distance_to_point(circle.centre) < most);
        if near && face.contains_uv(uv) == Some(UvSide::Inside) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The section of a round across its rails.
#[derive(Debug, Clone)]
pub(super) struct Circle {
    centre: Point3,
    radius: f64,
    /// How far the centre may be from the round's own, for the rounding of the world it is in.
    off: f64,
    /// The sign of the round's sense.
    sign: f64,
}

impl Circle {
    /// The section at `p`; `None` of a surface that is no cylinder or torus, and on a torus's axis.
    pub(super) fn of(round: &Surface, p: Point3) -> Option<Self> {
        let (o, centre, radius, sense) = match round {
            Surface::Cylinder(c) => {
                let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
                (o, o + z * (p - o).dot(z), c.radius().mm(), c.sense())
            }
            Surface::Torus(t) => {
                let (o, z) = (t.frame().origin(), t.frame().z().as_vec());
                let out = p - o;
                let out = (out - z * out.dot(z)).normalized()?.as_vec();
                (o, o + out * t.major().mm(), t.minor().mm(), t.sense())
            }
            _ => return None,
        };
        Some(Self {
            centre,
            radius,
            off: stored(o) + stored(p) + stored(centre) + rounding(p - o) + rounding(centre - o),
            sign: sense.sign(),
        })
    }
}

/// How often [`clear_of`] halves a face.
const HALVINGS: usize = 24;

/// Whether every point of `other` over `all`, past its ends too, is proved not to touch the ball of
/// `circle`: at one that did, `x` with the normal `n` the centre is `x - n` times the signed radius. Over a piece of the
/// face `n` is within a cone and `x` in a box, so a box away from where the cone's axis puts `x`
/// has none. `false` where some piece stays open.
pub(super) fn clear_of(
    other: &Surface,
    all: Extent2d,
    circle: &Circle,
    zone: f64,
    left: &mut Allowance,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let room = 2.0 * zone + circle.off;
    let mut open = vec![(all, 0)];
    while let Some((uv, depth)) = open.pop() {
        let spans = match left.open(other, uv, budget, stop)? {
            Opened::Whole(spans) => spans,
            Opened::Cut(parts) => {
                open.extend(parts.map(|p| (p, depth)));
                continue;
            }
            Opened::Spent => return Ok(false),
        };
        let held = other.box_over(uv);
        let far = |p: Point3| held.as_ref().map(|b| b.min_distance_to_point(p));
        let apart = far(circle.centre).is_some_and(|d| d > circle.radius + room);
        // the cone walks the same spans again
        if !apart && !left.takes(spans, budget, stop)? {
            return Ok(false);
        }
        let clear = apart
            || other.normal_cone_over(uv).is_some_and(|(axis, half)| {
                // the axis comes at any length
                let at = circle.centre + axis * (circle.sign * circle.radius / axis.length());
                far(at).is_some_and(|d| d > circle.radius * half + room)
            });
        if clear {
            continue;
        }
        if depth >= HALVINGS {
            return Ok(false);
        }
        let (lo, mid, hi) = (uv.min(), uv.mid(), uv.max());
        let halves = if depth % 2 == 0 {
            [
                (lo, Point2::new(mid.x, hi.y)),
                (Point2::new(mid.x, lo.y), hi),
            ]
        } else {
            [
                (lo, Point2::new(hi.x, mid.y)),
                (Point2::new(lo.x, mid.y), hi),
            ]
        };
        for (lo, hi) in halves {
            let Some(half) = Extent2d::from_corners(lo, hi) else {
                return Ok(false);
            };
            open.push((half, depth + 1));
        }
    }
    Ok(true)
}

/// The faces along the rulings of `round`; one across its end is no contact.
fn along(body: &Brep, round: FaceId) -> BTreeSet<FaceId> {
    let Some(face) = body.face(round) else {
        return BTreeSet::new();
    };
    face.uses()
        .map(scx_brep::Use::edge)
        .filter(|e| super::rules(face.surface(), e.shape()))
        .flat_map(|e| e.fins().map(|n| n.face))
        .filter(|&n| n != round)
        .collect()
}

/// `round` and the faces of `solid` on the same cylinder as it, facing the same way: what a feature
/// right across a round leaves of it.
fn pieces(
    body: &Brep,
    round: FaceId,
    solid: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, OffsetError> {
    let mut all = vec![round];
    let Some(Surface::Cylinder(c)) = body.face(round).map(|f| f.surface().clone()) else {
        return Ok(all);
    };
    let zone = body.resolution().zone().mm();
    let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
    let off = |p: Point3| {
        let v = p - o;
        (v - z * v.dot(z)).length()
    };
    for f in solid.iter().filter_map(|&f| body.face(f)) {
        step(budget, stop)?;
        let Surface::Cylinder(k) = f.surface() else {
            continue;
        };
        let (q, reach) = (k.frame().origin(), k.frame().z().as_vec());
        if f.id() != round
            && (k.radius().mm() - c.radius().mm()).abs() <= zone
            && k.sense() == c.sense()
            && off(q) <= zone
            && f.uses().all(|u| {
                let at = u.start().point();
                off(q + reach * (at - q).dot(reach)) <= zone
            })
        {
            all.push(f.id());
        }
    }
    Ok(all)
}

/// Whether the normals of `round` and `other` let them be tangent along an edge they share: read at
/// its middle, and no where they are a thousandth of a radian or more off there on each. Beside a
/// net it is left to the proofs.
fn may_run_on(
    body: &Brep,
    round: FaceId,
    other: FaceId,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    let (Some(face), Some(beside)) = (body.face(round), body.face(other)) else {
        return Ok(false);
    };
    let net = |s: &Surface| matches!(s, Surface::Nurbs(_) | Surface::Procedural(_));
    if net(face.surface()) || net(beside.surface()) {
        return Ok(true);
    }
    let edges = face.uses().map(scx_brep::Use::edge);
    for e in edges.filter(|e| e.fins().any(|n| n.face == other)) {
        let Some(p) = e.middle() else { continue };
        // closed forms on both
        let [a, b] = charged(cx, budget, |budget, stop| {
            Ok([
                super::normal_near(face.surface(), p, budget, stop)?,
                super::normal_near(beside.surface(), p, budget, stop)?,
            ])
        })?;
        if a.zip(b).is_none_or(|(a, b)| a.cross(b).length() < 1e-3) {
            return Ok(true);
        }
    }
    Ok(false)
}

fn take_off(
    body: &Brep,
    faces: &[FaceId],
    chamfers: &[FaceId],
    stays: Stays<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Turn>, OffsetError> {
    let mark = cx.scratch.owed_mark();
    let asks: Vec<_> = faces.iter().map(|&id| (id, Length::ZERO)).collect();
    let mut budget = cx.budget();
    let picks = if chamfers.is_empty() {
        mixed::candidate(body, faces)
    } else {
        Picks::Not
    };
    let mut carried = cx.metered(&mut budget, |cx| {
        found(
            body,
            &OwnSurfaces::new(),
            &asks,
            Moves::Turned,
            (picks, &BTreeSet::new()),
            cx,
        )
    })?;
    let mut still = BTreeSet::new();
    for c in &carried {
        if super::cuts::walls(body, c).is_empty() {
            continue;
        }
        let mut all = true;
        for side in c.supports.iter().filter(|s| faces.contains(s)) {
            all = all && cx.metered(&mut budget, |cx| stays(*side, cx))?;
        }
        if all {
            still.insert(c.face);
        }
    }
    carried.retain(|c| !still.contains(&c.face));
    let cut = super::cuts::first_cut(body, &carried);
    for &id in chamfers {
        if faces.contains(&id) || carried.iter().any(|c| c.face == id) {
            return Err(unsupported(id, BlendWhy::Supports));
        }
        carried.push(bevel(body, id, faces).ok_or_else(|| unsupported(id, BlendWhy::Size))?);
    }
    if let Picks::Corner { round, .. } = picks
        && !carried.iter().any(|r| r.face == round)
    {
        return Err(unsupported(round, BlendWhy::NotExact));
    }
    if carried.is_empty() {
        return Ok(None);
    }
    if chamfers.is_empty()
        && let Some(mut turn) = mixed::prepare(body, faces, &carried, cx, &mut budget)?
    {
        turn.sharp.settle(cx.scratch, mark);
        return Ok(Some(turn));
    }
    if let Picks::Corner { patch, .. } = picks {
        return Err(unsupported(patch, BlendWhy::Chain));
    }
    charged(cx, &mut budget, |budget, halt| {
        stop::collect_ends(body, faces, &mut carried, (budget, halt))
    })?;
    cx.metered(&mut budget, |cx| {
        stop::under_square_ends(body, faces, &mut carried, &asks, cx)
    })?;
    let stop::Layers {
        outer,
        middle,
        inner,
    } = stop::layers(body, &carried, cx)?;
    // The end triangles of nested bevels stay until their own layer.
    // Refuse an explicitly picked triangle before any layer is removed.
    let between = with_ends(body, &middle, faces, cx)?;
    let inside = with_ends(body, &inner, faces, cx)?;
    if let Some(&end) = between.iter().find(|id| inside.contains(id)) {
        return Err(unsupported(end, BlendWhy::Supports));
    }
    let mut gone = swept_ends(body, &outer);
    stop::include(body, &outer, faces, &mut gone)?;
    flat_end::include(body, &outer, faces, &mut gone, cx)?;
    // The upright round of two that meet runs up to the cap and the rim round ends on it: the
    // flat's own move would swap which of them passes the other, and is not built (row PF7933).
    let swaps = |b: &Brep, rounds: &[Carried], gone: &[FaceId]| {
        meeting_rounds(b, rounds, gone)
            .filter(|&(_, _, flat, over)| !over && faces.contains(&flat))
            .map_or(Ok(()), |(_, side, ..)| {
                Err(unsupported(side, BlendWhy::Chain))
            })
    };
    swaps(body, &outer, &gone)?;
    let mut remove = |b: &Brep, ids: &[FaceId]| {
        crate::direct::stage(
            cx,
            &mut budget,
            |cx| scx_local::delete_picks_alone(b, ids, cx).map_err(OffsetError::Local),
            |d| Some(&d.report),
        )
        .map_err(|e| super::cuts::not_off(cut, e))
    };
    let mut sharp = peel(body, &outer, &gone, &mut remove)?;
    // Under a chamfer they are the next layer, and read once it is off.
    if middle.is_empty() {
        swaps(&sharp.body, &inner, &inside)?;
    } else {
        swaps(&sharp.body, &middle, &between)?;
        if inner.len() == 2 {
            let bare = remove(&sharp.body, &between)?;
            swaps(&bare.body, &inner, &inside)?;
        }
    }
    // A square end can hide a round on a split tangent rail. With
    // a bevel under another blend the rail is still split after
    // the first removal. Read it on the stock below that bevel.
    if let [bevel] = inner.as_ref()
        && middle.is_empty()
        && inside.len() > 1
    {
        let mut layer = vec![bevel.clone()];
        let bare = remove(&sharp.body, &inside)?;
        cx.metered(&mut budget, |cx| {
            stop::uncover(&sharp.body, &bare.body, &mut layer, &asks, cx)
        })?;
        if layer.len() == 2 {
            carried.push(layer.remove(0));
        }
    }
    if gone.len() > 1 {
        cx.metered(&mut budget, |cx| {
            stop::uncover(body, &sharp.body, &mut carried, &asks, cx)
        })?;
    }
    sharp.settle(cx.scratch, mark);
    Ok(Some(Turn {
        carried,
        sharp,
        corner: None,
    }))
}

// The faces that come off with a layer: its own, the triangles its bevels end on, and its rounds'
// flat ends.
fn with_ends(
    body: &Brep,
    layer: &[Carried],
    picks: &[FaceId],
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, OffsetError> {
    let mut ids = layer.iter().map(|c| c.face).collect();
    stop::include(body, layer, picks, &mut ids)?;
    flat_end::include(body, layer, picks, &mut ids, cx)?;
    Ok(ids)
}

// One layer of rounds taken off: `gone` together, or two that meet one after the other.
fn peel(
    body: &Brep,
    layer: &[Carried],
    gone: &[FaceId],
    mut remove: impl FnMut(&Brep, &[FaceId]) -> Result<Done<scx_local::Deleted>, OffsetError>,
) -> Result<Done<scx_local::Deleted>, OffsetError> {
    let Some((rim, side, ..)) = meeting_rounds(body, layer, gone) else {
        return remove(body, gone);
    };
    let first = remove(body, &[rim])?;
    let kept = first.changes.faces.kept(side);
    let [next] = kept.as_slice() else {
        return Err(unsupported(side, BlendWhy::Supports));
    };
    let second = remove(&first.body, &[*next])?;
    Ok(first.then(second))
}

// One layer taken off, `step` done on what is under it, and the layer put back.
fn strip<K>(
    stock: &Brep,
    layer: &[Carried],
    gone: &[FaceId],
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Option<Done<K>>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let mark = cx.scratch.owed_mark();
    let off = peel(stock, layer, gone, |b, ids| {
        scx_local::delete_picks_alone(b, ids, cx).map_err(OffsetError::Local)
    })?;
    let laid = (&[][..], Offsetting::Faces, MixedPatch::Current);
    let mut done = rebuild(
        stock,
        &OwnSurfaces::new(),
        layer,
        off.kind(),
        laid,
        cx,
        step,
    )?;
    done.settle(cx.scratch, mark);
    Ok(done)
}

// A rim round running into a round along the flat of a cylinder.
// Taken together their boundary has five runs (the flat occurs twice).
// Taking off the rim first leaves the upright round alone between its
// supports and the cap. Each removal can then extend the original supports.
// Gives the rim round, the upright round, the flat, and whether the rim runs on over the
// upright round's end rather than end on it.
fn meeting_rounds(
    body: &Brep,
    outer: &[Carried],
    gone: &[FaceId],
) -> Option<(FaceId, FaceId, FaceId, bool)> {
    let [a, b] = outer else { return None };
    if gone.len() != 2
        || !a.linked
        || !b.linked
        || !gone.contains(&a.face)
        || !gone.contains(&b.face)
    {
        return None;
    }
    let (AskSize::Radius(r), AskSize::Radius(s)) = (&a.size, &b.size) else {
        return None;
    };
    if r != s {
        return None;
    }
    let (rim, side) = if matches!(body.face(a.face)?.surface(), Surface::Torus(_)) {
        (a, b)
    } else {
        (b, a)
    };
    let Surface::Torus(t) = body.face(rim.face)?.surface() else {
        return None;
    };
    if t.major() <= t.minor() || !matches!(body.face(side.face)?.surface(), Surface::Cylinder(_)) {
        return None;
    }
    let supports = |c: &Carried| {
        let [x, y] = c.supports;
        match (body.face(x)?.surface(), body.face(y)?.surface()) {
            (Surface::Cylinder(_), Surface::Plane(_)) => Some((x, y)),
            (Surface::Plane(_), Surface::Cylinder(_)) => Some((y, x)),
            _ => None,
        }
    };
    let (wall, cap) = supports(rim)?;
    let (shared, flat) = supports(side)?;
    if wall != shared || cap == flat {
        return None;
    }
    // Match the openings by incidence, independently of sense and loop start.
    let neighbours = |id| {
        let f = body.face(id)?;
        if f.loops().len() != 1 {
            return None;
        }
        f.uses()
            .map(|u| {
                let e = u.edge();
                if e.fins().len() != 2 {
                    return None;
                }
                Some(e.fins().find(|k| k.face != id)?.face)
            })
            .collect::<Option<Vec<_>>>()
    };
    let stop = neighbours(side.face)?
        .into_iter()
        .find(|id| ![wall, cap, flat, rim.face].contains(id))?;
    if !matches!(body.face(stop)?.surface(), Surface::Plane(_)) {
        return None;
    }
    let bounded = |id, mut by: Vec<FaceId>| {
        let mut around = neighbours(id)?;
        around.sort_unstable();
        by.sort_unstable();
        Some(around == by)
    };
    // Where the wall meets the flat at a blunt angle the rim runs on over the upright's end to
    // the flat. Where the flat passes the axis, or nearly, the angle is sharp: the upright runs
    // up to the cap and the rim ends on it.
    let over = bounded(rim.face, vec![wall, cap, flat, flat, side.face])?
        && bounded(side.face, vec![wall, flat, rim.face, stop])?;
    let under = bounded(rim.face, vec![wall, cap, flat, side.face])?
        && bounded(side.face, vec![wall, flat, rim.face, stop, cap])?;
    if !over && !under {
        return None;
    }
    Some((rim.face, side.face, flat, over))
}

// A swept corner can end both neighbouring cylinders at a single point.
// The horn between them is not itself a two-support round. Remove it with
// those rounds only if both are carried around the very same planar cap.
fn swept_ends(body: &Brep, carried: &[Carried]) -> Vec<FaceId> {
    use std::collections::{BTreeMap, BTreeSet};
    let faces: BTreeMap<_, _> = carried.iter().map(|c| (c.face, c)).collect();
    let mut gone: BTreeSet<_> = faces.keys().copied().collect();
    for c in carried {
        let Some(f) = body.face(c.face) else { continue };
        let Surface::Cylinder(side) = f.surface() else {
            continue;
        };
        for u in f.uses() {
            for fin in u.edge().fins() {
                if gone.contains(&fin.face) {
                    continue;
                }
                let Some(corner) = body.face(fin.face) else {
                    continue;
                };
                let Surface::Torus(t) = corner.surface() else {
                    continue;
                };
                if t.major() != t.minor() || t.minor() != side.radius() || t.pole().is_none() {
                    continue;
                }
                let peers: BTreeSet<_> = corner
                    .uses()
                    .flat_map(|u| u.edge().fins())
                    .map(|other| other.face)
                    .filter(|&id| id != fin.face)
                    .collect();
                if peers.len() != 3 || !peers.contains(&c.face) {
                    continue;
                }
                for &cap in &c.supports {
                    if !peers.contains(&cap)
                        || !body
                            .face(cap)
                            .is_some_and(|p| matches!(p.surface(), Surface::Plane(_)))
                    {
                        continue;
                    }
                    let paired = peers.iter().any(|&id| {
                        id != c.face
                            && id != cap
                            && faces.get(&id).is_some_and(|other| other.supports.contains(&cap))
                            && body.face(id).is_some_and(|g| {
                                matches!(g.surface(), Surface::Cylinder(s) if s.radius() == side.radius())
                            })
                    });
                    if paired {
                        gone.insert(fin.face);
                    }
                }
            }
        }
    }
    gone.into_iter().collect()
}

impl Turn {
    /// Whether a cut round follows ([`super::cuts`]).
    pub(crate) fn takes_a_cut_one(&self, body: &Brep) -> bool {
        super::cuts::first_cut(body, &self.carried).is_some()
    }

    pub(crate) fn set_radius(&mut self, face: FaceId, radius: Length) -> Result<(), OffsetError> {
        let c = self
            .carried
            .iter_mut()
            .find(|c| c.face == face && matches!(c.size, AskSize::Radius(_)))
            .ok_or_else(|| unsupported(face, BlendWhy::Chain))?;
        // A changed radius may join a neighbouring equal-size group.
        // Keep the mitre when that happens, including on a later edit.
        c.linked = true;
        c.size = AskSize::Radius(radius);
        Ok(())
    }

    /// The sharp prism and reach needed to roll a constant round on
    /// just the chosen lid. Mixed corners and layered chains stay on
    /// their ordinary reblend route.
    pub(crate) fn rounded_lid(&self, lid: FaceId) -> Option<(&Brep, f64)> {
        if self.corner.is_some() {
            return None;
        }
        let mut reach = 0_f64;
        for c in &self.carried {
            let AskSize::Radius(radius) = c.size else {
                return None;
            };
            if !c.supports.contains(&lid)
                || c.section != Section::Circle
                || c.picked
                || c.stretches.is_some()
            {
                return None;
            }
            reach = reach.max(radius.mm());
        }
        (reach > 0.).then_some((&self.sharp.body, reach))
    }

    /// Only a round on a proved inner contour may disappear when
    /// opening a bore through the floor. An outer rim (or an
    /// ambiguous contact) keeps its original all-supports contract.
    pub(crate) fn on_openings(&self, body: &Brep, lid: FaceId) -> bool {
        let Some(face) = body.face(lid) else {
            return false;
        };
        if face.loops().nth(1).is_none() {
            return false;
        }
        let rounds: BTreeSet<_> = self.carried.iter().map(|c| c.face).collect();
        let mut inner = BTreeSet::new();
        for lp in face.loops() {
            let inside = lp.record().is_outer(face.surface()) == Some(false);
            for fin in lp.uses().flat_map(|u| u.edge().fins()) {
                if rounds.contains(&fin.face) {
                    if !inside {
                        return false;
                    }
                    inner.insert(fin.face);
                }
            }
        }
        inner == rounds
    }

    /// On a prism with a single rolled lid, an entire wall may
    /// already have left the stock. Keep the original removal and
    /// its history, but roll only on walls still in the section.
    pub(crate) fn cropped(
        &self,
        body: &Brep,
        lid: FaceId,
        mut outside: impl FnMut(scx_brep::Face<'_>, &Surface, &BTreeMap<FaceId, Length>) -> bool,
    ) -> Option<(Self, BTreeSet<FaceId>)> {
        let mut radii = BTreeMap::new();
        for c in &self.carried {
            let &id = c.supports.iter().find(|&&id| id != lid)?;
            let AskSize::Radius(radius) = c.size else {
                return None;
            };
            // Repeated or divided supports need their individual
            // stretches, not a single envelope for the whole wall.
            if radii.insert(id, radius).is_some() {
                return None;
            }
        }
        let mut walls = BTreeSet::new();
        for c in &self.carried {
            let &id = c.supports.iter().find(|&&id| id != lid)?;
            let side = self.sharp.body.face(id)?;
            if self.sharp.changes.faces.kept(id) == [id]
                && outside(side, body.face(c.face)?.surface(), &radii)
            {
                walls.insert(id);
            }
        }
        if walls.is_empty() || walls.len() == self.carried.len() {
            return None;
        }
        let mut short = self.clone();
        short
            .carried
            .retain(|c| !c.supports.iter().any(|id| walls.contains(id)));
        Some((short, walls))
    }

    pub(crate) fn apply(
        &self,
        body: &Brep,
        cx: &mut Cx<'_>,
        step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
    ) -> Result<Done<scx_local::Moved>, OffsetError> {
        move_turn(
            body,
            &self.carried,
            self.sharp.clone(),
            self.corner,
            cx,
            step,
        )
    }

    pub(crate) fn once(
        self,
        body: &Brep,
        cx: &mut Cx<'_>,
        step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
    ) -> Result<Done<scx_local::Moved>, OffsetError> {
        move_turn(body, &self.carried, self.sharp, self.corner, cx, step)
    }
}

fn move_turn(
    body: &Brep,
    carried: &[Carried],
    sharp: Done<scx_local::Deleted>,
    corner: Option<mixed::Corner>,
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
) -> Result<Done<scx_local::Moved>, OffsetError> {
    let patch = corner.map(|c| c.patch);
    let mut out = apply_turn(
        body,
        carried,
        sharp.kind(),
        (patch.as_slice(), MixedPatch::Current),
        cx,
        |b, cx| step(b, cx).map(Some),
    )?;
    if let Some(c) = corner {
        c.restore(&mut out)
            .ok_or_else(|| unsupported(c.patch, BlendWhy::Supports))?;
    }
    Ok(out)
}

/// A valid sharp crease is still a failed direct edit. Require the
/// descendants on *both* supports, including after a change of topology.
fn apply_turn<K>(
    body: &Brep,
    carried: &[Carried],
    sharp: Done<K>,
    (bridges, mixed_patch): (&[FaceId], MixedPatch),
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Option<Done<K>>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let stop::Layers {
        outer,
        middle,
        inner,
    } = stop::layers(body, carried, cx)?;
    let laid = (bridges, Offsetting::Faces, mixed_patch);
    let mut out = rebuild(
        body,
        &OwnSurfaces::new(),
        &outer,
        sharp,
        laid,
        cx,
        |stock, cx| {
            if inner.is_empty() {
                return step(stock, cx);
            }
            // Recognize stops on the original body, just as restore does.
            // Removing an outer blend can change the shape of a neighbour.
            // perf: each layer is a removal of its own. Where the walls are nets its cut can take
            // minutes in scx-boolean's edge and face contacts: seen on a block with four blends
            // in a chain, an edit that was refused at once while the bevel's size was misread.
            let inside = with_ends(body, &inner, &[], cx)?;
            if middle.is_empty() {
                return strip(stock, &inner, &inside, cx, step).map(Some);
            }
            let between = with_ends(body, &middle, &[], cx)?;
            strip(stock, &middle, &between, cx, |base, cx| {
                strip(base, &inner, &inside, cx, step).map(Some)
            })
            .map(Some)
        },
    )?;
    for c in carried {
        stop::restore(body, c, &mut out, cx)?;
        let mut found = false;
        for id in out.changes.faces.kept(c.face) {
            let Some(face) = out.body.face(id) else {
                continue;
            };
            for support in c.supports {
                let peers = out.changes.faces.kept(support);
                if !face.uses().any(|u| {
                    u.edge()
                        .fins()
                        .any(|n| n.face != id && peers.contains(&n.face))
                }) {
                    return Err(unsupported(c.face, BlendWhy::Supports));
                }
            }
            found = true;
        }
        if !found {
            return Err(unsupported(c.face, BlendWhy::NoEdge));
        }
    }
    Ok(out)
}

/// A flat face has no intrinsic chamfer tag. When named, read a pair
/// of parallel straight rails. The distance from one to the opposite
/// plane divided by the sine of the wedge angle is its setback.
fn bevel(body: &Brep, id: FaceId, picks: &[FaceId]) -> Option<Carried> {
    let f = body.face(id)?;
    if !matches!(f.surface(), Surface::Plane(_)) || f.loops().count() != 1 {
        return None;
    }
    let rails: Vec<_> = f
        .uses()
        .filter_map(|u| {
            let e = u.edge();
            let EdgeShape::Curve {
                curve: Curve::Line(line),
                interval,
            } = e.shape()
            else {
                return None;
            };
            let other = e.fins().find(|n| n.face != id)?.face;
            let Surface::Plane(p) = body.face(other)?.surface() else {
                return None;
            };
            // The stored vertex can be off the exact line by its
            // recorded accuracy, especially at a tangential contact.
            // Read both direction and setback on the straight rail.
            Some((
                other,
                p.frame(),
                line.point(interval.mid()),
                line.direction().normalized()?.as_vec(),
            ))
        })
        .collect();
    let mut result = None;
    for &(a, p, x, u) in &rails {
        if !picks.contains(&a) {
            continue;
        }
        for &(b, q, y, v) in &rails {
            if a == b
                || (picks.contains(&b) && a > b)
                || u.cross(v).length() > scx_local::TANGENT_ANGLE
            {
                continue;
            }
            let n = p.z().as_vec();
            let m = q.z().as_vec();
            let sine = n.cross(m).length();
            if sine <= scx_local::TANGENT_ANGLE {
                continue;
            }
            let left = (x - q.origin()).dot(m).abs() / sine;
            let right = (y - p.origin()).dot(n).abs() / sine;
            let tol = body.resolution().zone().mm();
            if left <= tol || (left - right).abs() > tol {
                continue;
            }
            if result.is_some() {
                return None;
            }
            result = Some(Carried {
                face: id,
                supports: [a, b],
                size: AskSize::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(left))),
                section: Section::Chord,
                route: super::Route::Reblend,
                linked: false,
                picked: false,
                stretches: None,
            });
        }
    }
    result
}

// A complete upright round between two rims has two planar side rails
// and one return patch at each end. Only take this path for an exact
// selection. A neighbouring patch must not stand in for a missing end.
fn upright(body: &Brep, faces: &[FaceId]) -> Option<(FaceId, [FaceId; 2])> {
    use std::collections::BTreeSet;
    let [_, _, _] = faces else { return None };
    let mut walls = faces.iter().copied().filter(|&id| {
        body.face(id)
            .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_)))
    });
    let wall = walls.next()?;
    if walls.next().is_some() {
        return None;
    }
    let adjacent = |id| {
        Some(
            body.face(id)?
                .uses()
                .flat_map(|u| u.edge().fins())
                .map(|n| n.face)
                .filter(|&n| n != id)
                .collect::<BTreeSet<_>>(),
        )
    };
    let planar = |&id: &FaceId| {
        body.face(id)
            .is_some_and(|p| matches!(p.surface(), Surface::Plane(_)))
    };
    let sides = adjacent(wall)?;
    if sides.len() != 4 || sides.iter().copied().filter(planar).count() != 2 {
        return None;
    }
    let mut caps = BTreeSet::new();
    for &end in faces.iter().filter(|&&id| id != wall) {
        if !sides.contains(&end)
            || !matches!(
                body.face(end)?.surface(),
                Surface::Torus(_) | Surface::Procedural(_)
            )
        {
            return None;
        }
        let mut planes = adjacent(end)?.into_iter().filter(planar);
        let cap = planes.next()?;
        if planes.next().is_some() || !caps.insert(cap) {
            return None;
        }
    }
    Some((wall, [*caps.first()?, *caps.last()?]))
}

/// [`heal`] of a user's pick: the bare ends of a bevel across a round's
/// end arc go with it and are said ([`end_bevel`]), so is the flat a blend
/// stopped in ([`scx_blend::say_ends_gone`]), and so are the triangles at
/// the ends of a chord chamfer that close
/// ([`scx_local::delete_picks_and_ends`]). A chord chamfer's end goes only
/// where it is proved covered, whichever reads it, and is said once: the
/// blend's own flat as that, any other as used up. A step inside another
/// operation asks [`heal`] itself, which says nothing of them.
pub(crate) fn heal_picked(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<scx_local::Deleted>, OffsetError> {
    let mut picks = faces.to_vec();
    let ends = end_bevel::include(body, &mut picks, cx.stop)?;
    let mut gone = Vec::new();
    match heal_with(body, &picks, &mut gone, By::Person, cx) {
        Ok(done) => Ok(scx_blend::say_ends_gone(
            ends.say(done),
            body,
            &picks,
            &gone,
        )),
        Err(OffsetError::Local(error)) => {
            let error = ends.name(body, error);
            Err(OffsetError::Local(scx_blend::name_ends_left(
                body, &picks, &gone, error, cx,
            )))
        }
        Err(error) => Err(error),
    }
}

pub(crate) fn heal(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<scx_local::Deleted>, OffsetError> {
    heal_with(body, faces, &mut Vec::new(), By::Step, cx)
}

/// Whose pick is healed, where it is no upright's: with which of the blends' own ends, and how it is
/// deleted.
#[derive(Clone, Copy)]
enum By {
    /// A person's: an end of a chord chamfer goes only where it is proved covered.
    Person,
    /// A step's inside another operation.
    Step,
}

impl By {
    /// `faces` and those of the blends' own ends that go with them.
    /// With them those that stay, each with its blend.
    fn ends(
        self,
        b: &Brep,
        faces: &[FaceId],
        cx: &mut Cx<'_>,
    ) -> Result<(Vec<FaceId>, BTreeMap<FaceId, FaceId>), LocalError> {
        match self {
            Self::Person => scx_blend::with_flat_ends_covered(b, faces, cx),
            Self::Step => Ok((scx_blend::with_flat_ends(b, faces, cx)?, BTreeMap::new())),
        }
    }

    /// The deletion of `faces`.
    fn delete(
        self,
        b: &Brep,
        faces: &[FaceId],
        cx: &mut Cx<'_>,
    ) -> Result<Done<scx_local::Deleted>, LocalError> {
        match self {
            Self::Person => scx_local::delete_picks_and_ends(b, faces, cx),
            Self::Step => scx_local::delete_picks_alone(b, faces, cx),
        }
    }
}

/// [`heal`] `by` whom, `gone` left with the faces deleted where the blends' own ends were read:
/// `faces` and those ends.
fn heal_with(
    body: &Brep,
    faces: &[FaceId],
    gone: &mut Vec<FaceId>,
    by: By,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_local::Deleted>, OffsetError> {
    if let Some(off) = super::Aside::off(body, faces, &[], cx)? {
        return off.back(body, Offsetting::Faces, cx, |b, cx| {
            heal_with(b, faces, gone, by, cx).map(Some)
        });
    }
    let Some((wall, caps)) = upright(body, faces) else {
        let (taken, left) = by.ends(body, faces, cx).map_err(OffsetError::Local)?;
        *gone = taken;
        let done = by.delete(body, gone, cx).map_err(OffsetError::Local)?;
        // an end that is not shown to close stays, whatever closure was found
        return match scx_blend::ends_stay(&left) {
            Some(stays) => Err(OffsetError::Local(stays)),
            None => Ok(done),
        };
    };
    let lost = || unsupported(wall, BlendWhy::Supports);
    let mut budget = cx.budget();
    let mut turn = cx
        .metered(&mut budget, |cx| {
            take_off(body, &caps, &[], &mut |_, _| Ok(false), cx)
        })?
        .ok_or_else(lost)?;
    // The rims must be off already. Where a blend stands on one of them
    // only that blend is, and the heal below would meet the round itself.
    if !stop::layers(body, &turn.carried, cx)?.inner.is_empty() {
        return Err(unsupported(wall, BlendWhy::Chain));
    }
    let mut patches = Vec::new();
    for &cap in &caps {
        let mut ends = turn
            .carried
            .iter()
            .filter(|c| c.supports.contains(&wall) && c.supports.contains(&cap));
        let end = ends.next().ok_or_else(lost)?;
        if ends.next().is_some()
            || !faces.contains(&end.face)
            || end.section != Section::Circle
            || !matches!(end.size, AskSize::Radius(_))
        {
            return Err(lost());
        }
        patches.push(end.face);
    }
    // Both patches have already gone with their rims. The upright
    // now ends on planes and the local heal can extend the side walls.
    turn.carried.retain(|c| !patches.contains(&c.face));
    let mapped = turn.sharp.changes.faces.kept(wall);
    let [pick] = mapped.as_slice() else {
        return Err(lost());
    };
    let deleted = crate::direct::stage(
        cx,
        &mut budget,
        |cx| {
            scx_local::delete_picks_alone(&turn.sharp.body, &[*pick], cx)
                .map_err(OffsetError::Local)
        },
        |d| Some(&d.report),
    )?;
    let sharp = turn.sharp.then(deleted);
    cx.metered(&mut budget, |cx| {
        apply_turn(
            body,
            &turn.carried,
            sharp,
            (&patches, MixedPatch::Current),
            cx,
            |_, _| Ok(None),
        )
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::{Allowance, OffsetError, Touch, freeform_touches, onward, recognize, rolls_on};
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, FaceId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_num::{fmath, frame::Frame, units::Length, vector2d::Point2};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_planar::{Region, Segment, Sense};
    use scx_surface::Surface;

    /// A block upright on its outline, its corner at x 10 and y 0 rounded by 2.5.
    fn block() -> (Brep, FaceId, FaceId) {
        let p = Point2::new;
        let outline = vec![
            Segment::line(p(0.0, 0.0), p(7.5, 0.0)),
            Segment::arc(p(7.5, 2.5), p(7.5, 0.0), p(10.0, 2.5), Sense::Forward),
            Segment::line(p(10.0, 2.5), p(10.0, 20.0)),
            Segment::line(p(10.0, 20.0), p(0.0, 20.0)),
            Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
        ];
        let doc = Document::default();
        let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::ZERO, Length::from_mm(20.0));
        let cx = &mut PlainCx::new();
        let body = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx.cx(&doc)).unwrap();
        let body = body.body;
        let round = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let side = body
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().x > 9.9));
        let (round, side) = (round.unwrap().id(), side.unwrap().id());
        (body, round, side)
    }

    /// A block upright over the wall `y` between `x` and `x + long`, material above it, and the
    /// wall's face, a net: facing down y, it is smooth with the round of [`block`] at x 7.5 where
    /// `y` is `[0, 0]` there. `y` gives the height and the slope of a cubic.
    fn over(y: &dyn Fn(f64) -> [f64; 2], x: f64, long: f64) -> (Brep, FaceId) {
        let p = Point2::new;
        let (a, b) = (x, x + long);
        let ([ya, sa], [yb, sb]) = (y(a), y(b));
        let third = long / 3.0;
        let outline = vec![
            Segment::cubic(
                p(a, ya),
                p(a + third, ya + third * sa),
                p(b - third, yb - third * sb),
                p(b, yb),
            ),
            Segment::line(p(b, yb), p(b, 30.0)),
            Segment::line(p(b, 30.0), p(a, 30.0)),
            Segment::line(p(a, 30.0), p(a, ya)),
        ];
        let body = upright(outline);
        let wall = low(&body);
        if matches!(body.face(wall).unwrap().surface(), Surface::Nurbs(_)) {
            return (body, wall);
        }
        let twin = scx_bodyq::nurbs_twin_of(&body, &[wall]).unwrap().body;
        let wall = low(&twin);
        assert!(matches!(
            twin.face(wall).unwrap().surface(),
            Surface::Nurbs(_)
        ));
        (twin, wall)
    }

    /// The wall: every other face reaches up to y 30.
    fn low(b: &Brep) -> FaceId {
        let mut low = b
            .faces()
            .filter(|f| f.uses().all(|u| u.start().point().y < 20.0));
        let found = low.next().unwrap().id();
        assert!(low.next().is_none());
        found
    }

    fn upright(outline: Vec<Segment>) -> Brep {
        let doc = Document::default();
        let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::ZERO, Length::from_mm(20.0));
        let cx = &mut PlainCx::new();
        scx_make::extrude(&region, &Frame::WORLD, span, &mut cx.cx(&doc))
            .unwrap()
            .body
    }

    /// The reader's answer, a net ruled out as far as a wall on it goes on among the ruled out.
    fn as_no(read: Result<Touch, OffsetError>) -> Result<Touch, OffsetError> {
        read.map(|t| match t {
            Touch::Past(_) => Touch::No,
            t => t,
        })
    }

    /// What is read of `wall` against the round of [`block`].
    fn read((body, wall): &(Brep, FaceId)) -> Touch {
        let (round_of, round, side) = block();
        let round = round_of.face(round).unwrap();
        let wall = body.face(*wall).unwrap();
        let budget = &mut Budget::unlimited();
        as_no(freeform_touches(
            round,
            side,
            wall,
            1e-5,
            budget,
            &Stop::new(),
        ))
        .unwrap()
    }

    fn bent(bend: f64, lift: f64, end: f64) -> (Brep, FaceId) {
        let y = |x: f64| [lift + bend * (x - 7.5) * (x - 7.5), 2.0 * bend * (x - 7.5)];
        over(&y, 0.0, end)
    }

    /// The side a feature hides may be a net, flat or bent, that ends short of the rail. It is not
    /// ruled out by how sharply it would have to bend: at 0.15 the wall bends by 0.3 at most, less
    /// than the round's 0.4, and at 7.3 its tangent plane misses the round by 0.0015.
    #[test]
    fn a_net_that_ends_short_of_the_rail_is_found() {
        for bend in [0.0, 0.05, -0.05, 0.125, 0.15, 0.18] {
            for end in [9.0, 7.5, 7.3, 6.5] {
                match read(&bent(bend, 0.0, end)) {
                    Touch::At(n) => assert!(n.dot(Vec3::Y).abs() > 0.99, "{n:?}"),
                    Touch::Unknown => {}
                    Touch::No | Touch::Past(_) => panic!("bend {bend}, end {end}"),
                }
            }
        }
    }

    /// A wall with a point of its own inside the round's ball is no side of it. One outside the
    /// ball that is not flat may have gone on to it in any way.
    #[test]
    fn a_net_inside_the_ball_is_not_taken_for_its_side() {
        for bend in [0.0, 0.05, -0.05] {
            for (lift, end) in [(0.1, 9.0), (0.1, 7.3), (0.5, 6.5)] {
                let read = read(&bent(bend, lift, end));
                assert!(
                    matches!(read, Touch::No),
                    "bend {bend}, lift {lift}, end {end}"
                );
            }
        }
        assert!(matches!(read(&bent(0.0, -0.1, 7.5)), Touch::No));
        for bend in [0.05, -0.05] {
            assert!(matches!(read(&bent(bend, -0.1, 7.5)), Touch::Unknown));
        }
    }

    /// The wall `y = 0.15 u² + 0.1 u³`, `u = 7.5 - x`, kept from u 0.2 to 0.3: smooth with the round
    /// at u 0, and both ends of what is kept clear of the ball by 0.0012 and 0.0019. Its surface may
    /// end there or run on to u 1, 0.038 inside the ball. The face is the same, and so is the answer.
    /// The short one is a cylinder to 1e-5, and that cylinder does not touch the round.
    #[test]
    fn a_part_of_a_net_that_its_face_does_not_hold_says_nothing() {
        let y = |x: f64| {
            let u = 7.5 - x;
            [(0.15 + 0.1 * u) * u * u, -(0.3 + 0.3 * u) * u]
        };
        let short = over(&y, 7.2, 0.1);
        let (long, _) = over(&y, 6.5, 0.8);
        let doc = Document::default();
        let cx = &mut PlainCx::new();
        let at = Frame::new(Point3::new(6.0, -1.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let tool = scx_make::block(
            &at,
            [1.2, 40.0, 22.0].map(Length::from_mm),
            &mut cx.cx(&doc),
        )
        .unwrap()
        .body;
        let op = scx_boolean::BooleanOp::Subtract;
        let long = scx_boolean::boolean(&long, &tool, op, &mut cx.cx(&doc)).unwrap();
        let long = (long.body.clone(), low(&long.body));
        let centre = Point3::new(7.5, 2.5, 10.0);
        let mut reach = Vec::new();
        for (name, wall) in [("short", &short), ("long", &long)] {
            let face = wall.0.face(wall.1).unwrap();
            for u in face.uses() {
                let p = u.start().point();
                assert!((7.2 - 1e-9..=7.3 + 1e-9).contains(&p.x), "{p:?}");
                assert!(Point3::new(p.x, p.y, 10.0).distance(centre) > 2.501);
            }
            let budget = &mut Budget::unlimited();
            let foot = face
                .surface()
                .invert(centre, None, None, budget, &Stop::new());
            reach.push(foot.unwrap().foot().distance);
            assert!(matches!(read(wall), Touch::Unknown), "{name}");
        }
        // the one surface stays out of the ball and the other does not
        assert!(reach[0] > 2.501 && reach[1] < 2.47, "{reach:?}");
    }

    /// The sheet of the section `points`, of `degree` on `knots`, run along Z over 0 to 20, its
    /// normal down y whichever way the section runs along x: it faces as the round's side does.
    /// `turned` runs both parameters the other way, which leaves the face as it is.
    fn sheet(
        (degree, knots): (usize, &[f64]),
        points: &[[f64; 2]],
        weights: &[f64],
        turned: bool,
    ) -> (Brep, FaceId) {
        let mut knots = knots.to_vec();
        let mut rows: Vec<_> = points.iter().zip(weights).collect();
        let mut ends = [0.0, 20.0];
        if rows[rows.len() - 1].0[0] < rows[0].0[0] {
            ends.reverse();
        }
        if turned {
            knots = knots.iter().rev().map(|k| 0.0 - k).collect();
            rows.reverse();
            ends.reverse();
        }
        let across = KnotVector::new(degree, knots).unwrap();
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = rows
            .iter()
            .flat_map(|([x, y], _)| ends.map(|z| [*x, *y, z]))
            .collect();
        let held = rows.iter().flat_map(|(_, w)| [**w; 2]).collect();
        let net = Net::new(rows.len(), 2, net).unwrap();
        let held = Net::new(rows.len(), 2, held).unwrap();
        let net = NurbsSurface::new(across, along, net, Some(held)).unwrap();
        let doc = Document::default();
        let cx = &mut PlainCx::new();
        let made = scx_make::nurbs_sheet(net, None, &mut cx.cx(&doc)).unwrap();
        let face = made.body.faces().next().unwrap().id();
        (made.body, face)
    }

    /// A wall of two spans 0.001 under the ball's lowest point, over x 0 to 7.002. The last span,
    /// 0.002 long, stays level or turns up by the cubic that is level at x 7.5 and y 0: gone on, it
    /// touches the ball there, though the whole net is a plane to 5e-8 and that plane does not.
    /// The same from the other side of the ball, and with the parameters run the other way.
    #[test]
    fn a_net_goes_on_along_its_own_end_span() {
        let h = 0.002;
        let f = h / 0.5;
        let knots = [
            0.0,
            0.0,
            0.0,
            0.0,
            7.0,
            7.0,
            7.0 + h,
            7.0 + h,
            7.0 + h,
            7.0 + h,
        ];
        let x = [
            0.0,
            7.0 / 3.0,
            14.0 / 3.0,
            7.0 + h / 3.0,
            7.0 + 2.0 * h / 3.0,
            7.0 + h,
        ];
        let up = [
            0.0,
            0.0,
            0.0,
            0.0,
            1e-3 * f * f,
            1e-3 * f * f * (3.0 - 2.0 * f),
        ];
        for (turns, far, turned) in [
            (true, false, false),
            (true, false, true),
            (true, true, false),
            (true, true, true),
            (false, false, false),
            (false, false, true),
            (false, true, false),
            (false, true, true),
        ] {
            let points: Vec<_> = (x.iter().zip(up))
                .map(|(&x, up)| {
                    let y = if turns { up - 1e-3 } else { -1e-3 };
                    [if far { 15.0 - x } else { x }, y]
                })
                .collect();
            let wall = sheet((3, &knots), &points, &[1.0; 6], turned);
            let held = wall.0.face(wall.1).unwrap().surface();
            let within = scx_num::units::Accuracy::new(Length::from_mm(1e-5)).unwrap();
            let budget = &mut Budget::unlimited();
            let Surface::Nurbs(net) = held else {
                panic!("no net")
            };
            let flat = recognize(held, &net.domain(), within, budget, &Stop::new());
            let flat = flat.unwrap().unwrap();
            assert!(matches!(flat.surface, Surface::Plane(_)) && flat.deviation.mm() < 1e-7);
            let ruled_out = matches!(read(&wall), Touch::No);
            assert_eq!(ruled_out, !turns, "far {far}, turned {turned}");
        }
    }

    /// A wall that dips out of the ball's reach past its end, comes back within the same end span and
    /// touches the ball at x 7.5: the parameters by its end may have a clear side all round, and say
    /// nothing of that. From both sides of the ball, with the parameters run both ways. The net with
    /// the longest end span is ruled out where it stays level, so it is the contact that keeps the
    /// other open. With an end span of 2^-11 the enclosure is too wide to tell a level net either.
    #[test]
    fn a_net_that_comes_back_to_the_ball_is_not_ruled_out() {
        let short = |k| fmath::powi(0.5, k);
        for (h, dip, ruled_out) in [
            (short(9), None, true),
            (short(11), None, false),
            (short(9), Some(1.25), false),
            (short(12), Some(48.0), false),
            (short(13), Some(48.0), false),
        ] {
            let (knots, points) = onward::returning::section(h, dip);
            for (far, turned) in [(false, false), (false, true), (true, false), (true, true)] {
                let at = |&[x, y]: &[f64; 2]| [if far { 15.0 - x } else { x }, y];
                let points: Vec<_> = points.iter().map(at).collect();
                let wall = sheet((4, &knots), &points, &[1.0; 8], turned);
                let got = matches!(read(&wall), Touch::No);
                assert_eq!(got, ruled_out, "h {h}, {dip:?}, far {far}, turned {turned}");
            }
        }
    }

    /// A flat wall 0.001 under the ball in `n` equal spans of degree one.
    fn dense(n: u32) -> (Brep, FaceId) {
        let x = |k: u32| 15.0 * f64::from(k) / f64::from(n);
        let mut knots = vec![0.0];
        knots.extend((0..=n).map(x));
        knots.push(15.0);
        let points: Vec<_> = (0..=n).map(|k| [x(k), -1e-3]).collect();
        sheet((1, &knots), &points, &vec![1.0; points.len()], false)
    }

    /// The clearance of [`dense`] over its own domain, on `budget`.
    fn walk(wall: &(Brep, FaceId), budget: &mut Budget, stop: &Stop) -> Result<bool, OffsetError> {
        let net = wall.0.face(wall.1).unwrap().surface();
        let Surface::Nurbs(n) = net else {
            panic!("no net")
        };
        let plane = [Vec3::new(0.0, -1e-3, 0.0), Vec3::new(0.0, -1.0, 0.0)];
        let left = &mut Allowance::new();
        let off = onward::departs(net, n.domain(), plane, 1e-5, left, budget, stop)?;
        Ok(off.is_some_and(|off| off < 1e-12))
    }

    /// Every knot span that is enclosed is paid for, a stop is seen between two batches of them, and
    /// one unit too few is the caller's exhaustion and not an answer.
    #[test]
    fn a_dense_net_is_charged_by_its_spans() {
        for n in [64, 512, 4096, 32768] {
            let budget = &mut Budget::unlimited();
            assert!(walk(&dense(n), budget, &Stop::new()).unwrap());
            let used = budget.used();
            assert!(
                used >= u64::from(n) && used <= 4 * u64::from(n),
                "{n}: {used}"
            );
            let short = &mut Budget::new(used - 1);
            let short = walk(&dense(n), short, &Stop::new());
            assert!(matches!(short, Err(OffsetError::Exhausted)), "{n}");
        }
        let wall = dense(32768);
        let during = (0..50).any(|_| {
            let (stop, budget) = (Stop::new(), &mut Budget::unlimited());
            let out = std::thread::scope(|s| {
                s.spawn(|| {
                    std::thread::sleep(std::time::Duration::from_millis(2));
                    stop.set();
                });
                walk(&wall, budget, &stop)
            });
            budget.used() > 0 && matches!(out, Err(OffsetError::Stopped))
        });
        assert!(during);
    }

    /// The whole question about such a wall: its answer, one unit too few, a stop, and an allowance
    /// of its own that is spent, which leaves the wall unread.
    #[test]
    fn a_dense_net_beside_the_ball_is_ruled_out_at_its_cost() {
        let (block, round, side) = block();
        let ask = |wall: &(Brep, FaceId), budget: &mut Budget, stop: &Stop| {
            let round = block.face(round).unwrap();
            let wall = wall.0.face(wall.1).unwrap();
            as_no(freeform_touches(round, side, wall, 1e-5, budget, stop))
        };
        let mut before = 0;
        for n in [64, 512, 4096] {
            let budget = &mut Budget::unlimited();
            let wall = dense(n);
            assert!(
                matches!(ask(&wall, budget, &Stop::new()), Ok(Touch::No)),
                "{n}"
            );
            let used = budget.used();
            assert!(used >= 4 * before && used >= u64::from(n), "{n}: {used}");
            before = used;
            let short = ask(&wall, &mut Budget::new(used - 1), &Stop::new());
            assert!(matches!(short, Err(OffsetError::Exhausted)), "{n}");
            let stop = Stop::new();
            stop.set();
            let stopped = ask(&wall, &mut Budget::unlimited(), &stop);
            assert!(matches!(stopped, Err(OffsetError::Stopped)), "{n}");
        }
        let much = ask(&dense(150_000), &mut Budget::unlimited(), &Stop::new());
        assert!(matches!(much, Ok(Touch::Unknown)));
    }

    /// An exact arc of radius 10 whose circle passes 0.1 under the ball, or cuts 0.1 into it, kept
    /// from 10 to 40 degrees to one side of the ball: its net goes on round the circle to the ball.
    #[test]
    fn an_arc_goes_on_round_its_circle() {
        for lift in [-0.1, 0.1] {
            for side in [-1.0, 1.0] {
                let at = |degrees: f64, r: f64| {
                    let a = degrees.to_radians();
                    [
                        7.5 + side * r * fmath::sin(a),
                        lift - 10.0 + r * fmath::cos(a),
                    ]
                };
                let w = fmath::cos(15.0_f64.to_radians());
                let points = [at(40.0, 10.0), at(25.0, 10.0 / w), at(10.0, 10.0)];
                let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
                let wall = sheet((2, &knots), &points, &[1.0, w, 1.0], false);
                assert!(matches!(read(&wall), Touch::No), "lift {lift}, side {side}");
            }
        }
    }

    /// A block upright over `x` 0 and up whose far wall is bent, or flat; the round is `r` 2.5.
    fn rounded(outline: Vec<Segment>) -> (Brep, FaceId) {
        let body = upright(outline);
        let round = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
        let rounds: Vec<_> = body.faces().filter(round).map(scx_brep::Face::id).collect();
        assert_eq!(rounds.len(), 1);
        (body, rounds[0])
    }

    fn level(b: &Brep, y: f64) -> FaceId {
        let mut on = b
            .faces()
            .filter(|f| f.uses().all(|u| (u.start().point().y - y).abs() < 1e-9));
        on.next().unwrap().id()
    }

    fn rolls(b: &Brep, round: FaceId, side: FaceId) -> bool {
        let doc = Document::default();
        let cx = &mut PlainCx::new();
        rolls_on(b, round, side, &mut Vec::new(), &mut cx.cx(&doc)).unwrap()
    }

    /// A cylinder smooth with the side at one end and sharp at the other, 45 degrees round. With flat
    /// walls about it, it rounds nothing. A bent wall across the block has nothing to do with it, but
    /// nothing says so: the edit is refused by the cylinder's name.
    #[test]
    fn a_cylinder_with_a_sharp_end_beside_a_bent_wall_is_refused() {
        let p = Point2::new;
        let (c, s) = (2.5 * 0.5_f64.sqrt(), 2.5 * 0.5_f64.sqrt());
        let end = p(7.5 + s, 2.5 - c);
        for bent in [false, true] {
            let far = if bent {
                Segment::cubic(p(end.x, 20.0), p(6.0, 23.0), p(3.0, 23.0), p(0.0, 20.0))
            } else {
                Segment::line(p(end.x, 20.0), p(0.0, 20.0))
            };
            let (b, round) = rounded(vec![
                Segment::line(p(0.0, 0.0), p(7.5, 0.0)),
                Segment::arc(p(7.5, 2.5), p(7.5, 0.0), end, Sense::Forward),
                Segment::line(end, p(end.x, 20.0)),
                far,
                Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
            ]);
            let side = level(&b, 0.0);
            assert_eq!(rolls(&b, round, side), bent);
            let doc = Document::default();
            let cx = &mut PlainCx::new();
            let by = scx_local::Motion::Translate(Vec3::Y * 0.3);
            let out = crate::direct::move_faces(&b, &[side], by, &mut cx.cx(&doc));
            let named = matches!(
                &out,
                Err(OffsetError::Unsupported(crate::OffsetUnsupported::Blend {
                    face,
                    why: crate::BlendWhy::Unread,
                })) if *face == round
            );
            assert_eq!(named, bent, "{:?}", out.map(|_| ()));
        }
    }

    /// The end of a slot runs on smoothly into both its walls, so nothing hides a side of it: a bent
    /// wall across the block is none.
    #[test]
    fn the_end_of_a_slot_beside_a_bent_wall_hides_no_side() {
        let p = Point2::new;
        let (b, end) = rounded(vec![
            Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
            Segment::cubic(p(20.0, 0.0), p(23.0, 5.0), p(23.0, 15.0), p(20.0, 20.0)),
            Segment::line(p(20.0, 20.0), p(0.0, 20.0)),
            Segment::line(p(0.0, 20.0), p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(7.5, 10.0)),
            Segment::arc(p(7.5, 7.5), p(7.5, 10.0), p(7.5, 5.0), Sense::Reversed),
            Segment::line(p(7.5, 5.0), p(0.0, 5.0)),
            Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
        ]);
        for y in [5.0, 10.0] {
            assert!(!rolls(&b, end, level(&b, y)), "{y}");
        }
    }
}
