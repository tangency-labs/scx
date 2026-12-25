// Written for solidcorex. Apache-2.0.
//! Planar ends pulled back into the stock past a face they become
//! flush with: the end of a post pushed past the face it stands on.
//!
//! Each end keeps its own footprint through the contact (row PF7643,
//! ruling D129). The prism under the footprint is subtracted, so it takes
//! only the material there and leaves a pocket or a step. The face it met,
//! which nobody picked, stays, and so does the stock behind a hole
//! through the post that ends where the post does. Past the end of any
//! other hole in the end the stock under it would stand as a post: a
//! body of planes takes the hole's floor along ([`crate::planar::past_ends`],
//! before this rule), and any other is refused for now (row PF8500), read
//! from the sides of the cut that still stand ([`advance_over`]). A pull that ends flush leaves one joined face.
//!
//! The rule is chosen from the input: every wall beside an end is square
//! to it, and one end at least reaches a parallel face across a wall: one
//! that faces as the end does, or the walls' far end, as it is once a
//! first pull has passed the faces beside the end. The cut is the
//! footprint's sweep through the lump the end belongs to, and across its
//! gaps; another lump in the way was not picked and stays, also where the
//! pull uses up the end's whole lump. A pull that uses up the whole body
//! is refused. One that parts the lump, a slot's floor pushed out through
//! the underside, gives both pieces by the face offset; the direct move
//! refuses it, as the local move does, unless the end passes a face that
//! faces as it does on the way ([`parted`]). A round at the foot
//! between the wall and that face is used up with the post. Where
//! the rounds stand on that face inside one closed outline, what is
//! inside it goes down to the end, or to the face past it. Where the foot
//! is open (a post beside the block) the rounds are taken off first and
//! the corner made sharp. A post whose plane walls lean is left to the
//! winding route, which runs the walls on ([`leans`]). Anything else is
//! left to the local edit and the winding route. The direct move and the
//! face offset both come here, so they agree on all but the parting.
//!
//! perf: a body with a NURBS face among those read is read again as its
//! analytic faces, whole, on every pull of such a face, where the
//! context lets an operation recognise them. A face offset past flush
//! costs a prism and a Boolean, three to four times what its own route
//! took where that built the body.
use super::shoulder::{
    Levels, Piece, advance, advance_over, cut, level, lumps, neighbours, own_faces, passed, pieces,
    prism,
};
use super::{BTreeSet, Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface};
use crate::thin::outward_plane;
use scx_brep::{Face, Origin};
use scx_local::blend::Recognised;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::{budget::Budget, frame::Frame, math::Affine};

/// A round between a wall beside an end and a face parallel to the end.
struct Round {
    face: FaceId,
    /// How far behind the end it begins, and that face is.
    from: f64,
    to: f64,
}

/// The rounds at the foot of one end that its pull reaches.
struct Foot {
    rounds: Vec<Round>,
    /// Their outline on the face they stand on, where it is closed.
    outline: Option<Vec<Piece>>,
}

impl Foot {
    fn from(&self) -> f64 {
        self.rounds
            .iter()
            .map(|r| r.from)
            .fold(f64::INFINITY, f64::min)
    }

    fn to(&self) -> f64 {
        self.rounds.iter().map(|r| r.to).fold(0., f64::max)
    }
}

/// The foot of `end`, `None` where a pull by `travel` reaches no round of
/// it, or stops within the rounds of an open one.
fn foot(b: &Brep, end: FaceId, travel: f64, cx: &mut Cx<'_>) -> Result<Option<Foot>, OffsetError> {
    let zone = b.resolution().zone().mm();
    let Some((face, (p, out))) = b.face(end).and_then(|f| Some((f, outward_plane(f)?))) else {
        return Ok(None);
    };
    let near = neighbours(face);
    let beyond: BTreeSet<FaceId> = near
        .iter()
        .filter_map(|&w| b.face(w))
        .flat_map(neighbours)
        .filter(|g| *g != end && !near.contains(g))
        .collect();
    let mut rounds = Vec::new();
    let mut treads = BTreeSet::new();
    for id in beyond {
        let Some(round) = b.face(id) else { continue };
        if matches!(round.surface(), Surface::Plane(_)) {
            continue;
        }
        let from = round
            .uses()
            .map(|u| (p - u.start().point()).dot(out))
            .fold(f64::INFINITY, f64::min);
        if travel + zone < from {
            continue;
        }
        let tread = neighbours(round)
            .into_iter()
            .filter_map(|g| Some((g, outward_plane(b.face(g)?)?)))
            .filter(|(_, (_, n))| n.cross(out).length() <= 64. * f64::EPSILON && n.dot(out) > 0.)
            .map(|(g, (q, _))| (g, (p - q).dot(out)))
            .filter(|(_, z)| *z > from + zone)
            .min_by(|x, y| x.1.total_cmp(&y.1));
        let Some((g, to)) = tread else { continue };
        if let Recognised::Found(_) =
            scx_local::blend::identify(b, id, cx).map_err(OffsetError::Local)?
        {
            rounds.push(Round { face: id, from, to });
            treads.insert(g);
        }
    }
    if rounds.is_empty() {
        return Ok(None);
    }
    let own: BTreeSet<FaceId> = rounds.iter().map(|r| r.face).collect();
    // The patch where two rounds turn a corner of the post touches no
    // wall, so it is found on the outline.
    let corner = |f: FaceId| {
        b.face(f).is_some_and(|f| {
            !matches!(f.surface(), Surface::Plane(_))
                && neighbours(f).intersection(&own).count() == 2
        })
    };
    let mut outline = None;
    if let (Some(&tread), 1) = (treads.first(), treads.len())
        && let Some(face) = b.face(tread)
    {
        for ring in face.loops() {
            let across: BTreeSet<FaceId> = ring
                .uses()
                .flat_map(|u| u.edge().fins())
                .map(|f| f.face)
                .filter(|&f| f != tread)
                .collect();
            if own.is_subset(&across) && across.difference(&own).all(|&f| corner(f)) {
                outline = Some(pieces(ring.uses()));
                break;
            }
        }
    }
    let made = Foot { rounds, outline };
    Ok((made.outline.is_some() || travel + zone >= made.to()).then_some(made))
}

/// `body` with its NURBS faces read as the analytic surfaces they are,
/// where one of them is an end or two faces from it; `None` where none is
/// or none may be.
fn read(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    if !cx.promotes() {
        return Ok(None);
    }
    let net = |f: &FaceId| {
        body.face(*f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    let around = |f: FaceId| body.face(f).map_or_default(neighbours);
    let near = asks.iter().any(|&(f, _)| {
        net(&f)
            || around(f)
                .into_iter()
                .any(|w| net(&w) || around(w).iter().any(net))
    });
    if !near {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let before = budget.used();
    let made = scx_boolean::with_analytics(body, cx.doc, cx.settings.proofs, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used() - before);
    made.map_err(|e| match e.kind() {
        ErrorKind::Cancelled => OffsetError::Stopped,
        ErrorKind::Exhausted => OffsetError::Exhausted,
        _ => OffsetError::Boolean(e),
    })
}

/// [`past_flush`] for the face offset, where an end may have a chamfer that
/// its pull uses up: on a cylinder, with the pull reaching its far end, the
/// chamfer is taken out first (row PF7789), as the direct move does for any
/// pull past it.
pub(crate) fn offset_past_flush(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    let healed = match asks {
        // One distance, which a request can say.
        &[(_, d), ..] if d.mm() < 0. && asks.iter().all(|a| a.1 == d) => {
            let ends: Vec<FaceId> = asks.iter().map(|a| a.0).collect();
            let request = Request::Motion(Motion::Offset(d));
            super::rim::heal(body, &ends, (request, true), cx, &mut budget)?
        }
        _ => None,
    };
    let Some(healed) = healed else {
        return cx.metered(&mut budget, |cx| past_flush(body, asks, cx));
    };
    let made = cx.metered(&mut budget, |cx| past_flush(&healed.body, asks, cx))?;
    Ok(made.map(|made| healed.then(made)))
}

/// `body` with each end of `asks` moved by its distance, all into the
/// stock, by the module's rule; `None` where it does not hold.
///
/// # Errors
///
/// The rounds' removal, the Booleans and the crossing check.
pub(crate) fn past_flush(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let zone = body.resolution().zone().mm();
    let inward = |d: Length| d.mm().is_finite() && d.mm() < -zone;
    if asks.is_empty() || !asks.iter().all(|&(_, d)| inward(d)) {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let analytic = cx.metered(&mut budget, |cx| read(body, asks, cx))?;
    let b = analytic.as_ref().unwrap_or(body);
    let picks: BTreeSet<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    let mut feet: Vec<Option<Foot>> = Vec::new();
    let mut reached = false;
    for &(id, d) in asks {
        let travel = -d.mm();
        let Some(end) = b.face(id) else {
            return Ok(None);
        };
        let Some(Levels { next, .. }) = level(end, b, -1.) else {
            return Ok(None);
        };
        // An end whose walls lead to another end ahead of it moves with
        // it. Two that part, a slot's, each cut their own way.
        let Some((p, out)) = outward_plane(end) else {
            return Ok(None);
        };
        let parts = |g: FaceId| {
            b.face(g).and_then(outward_plane).is_some_and(|(q, n)| {
                n.cross(out).length() <= 64. * f64::EPSILON && (q - p).dot(out) > zone
            })
        };
        let across = neighbours(end).into_iter().filter_map(|w| b.face(w));
        if across
            .flat_map(neighbours)
            .any(|g| g != id && picks.contains(&g) && !parts(g))
        {
            return Ok(None);
        }
        let foot = cx.metered(&mut budget, |cx| foot(b, id, travel, cx))?;
        reached |= foot.is_some() || travel + zone >= next;
        feet.push(foot);
    }
    if !reached {
        return Ok(None);
    }
    let open: BTreeSet<FaceId> = feet
        .iter()
        .flatten()
        .filter(|f| f.outline.is_none())
        .flat_map(|f| f.rounds.iter().map(|r| r.face))
        .collect();
    let mut made: Option<Done<Moved>> = None;
    if !open.is_empty() {
        let off: Vec<FaceId> = open.into_iter().collect();
        let healed = super::stage(
            cx,
            &mut budget,
            |cx| crate::blends::heal(b, &off, cx),
            |d| Some(&d.report),
        )?;
        made = Some(healed.kind());
    }
    for (&(id, d), foot) in asks.iter().zip(&feet) {
        let travel = landed(b, id, -d.mm(), foot.as_ref());
        let ring = foot
            .as_ref()
            .and_then(|f| Some((f.outline.as_ref()?, f.from(), f.to())));
        // Within the rounds the end widens to their outline.
        let own = match ring {
            Some((_, from, to)) if travel <= to => from,
            _ => travel,
        };
        let stock = b.face(id).map_or_default(|end| own_faces(b, end));
        made = Some(step(b, made, (id, &stock), |b, end| {
            advance(b, end, -own, cx, &mut budget)
        })?);
        let Some((outline, from, to)) = ring else {
            continue;
        };
        let (p, out) = b
            .face(id)
            .and_then(outward_plane)
            .ok_or_else(|| super::topology(&[id]))?;
        let within = travel <= to;
        let outline = level_with(outline, out, (p, if within { from } else { to }))
            .ok_or_else(|| super::topology(&[id]))?;
        made = Some(if within {
            if travel - from <= zone {
                continue;
            }
            step(b, made, (id, &stock), |b, end| {
                advance_over(b, end, &outline, from - travel, cx, &mut budget)
            })?
        } else {
            let Some(before) = made else {
                return Err(super::topology(&[id]));
            };
            let after = less(
                &before.body,
                (id, &carried(&before, &stock)),
                &outline,
                (p - out * to, out),
                to - from,
                cx,
                &mut budget,
            )?;
            before.then(after)
        });
    }
    let Some(mut made) = made else {
        return Ok(None);
    };
    let ends: Vec<_> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    made.report.closed = passed(b, &ends, &made);
    cx.metered(&mut budget, |cx| crate::join::gate_moved(&made.body, cx))?;
    Ok(Some(made))
}

/// The one end of `asks`, moved in past the floors of holes in it and past nothing at its outline: the
/// end comes to each floor in turn, the two are one face there, and that face goes on. So no post is
/// left under a hole. `None` where the ask is not such a one.
///
/// Each stage is a cut of the footprint there ([`advance`]), so an end of a hole that is no parallel
/// face, and would leave a post, is refused as in any other pull.
///
/// perf: a prism and a Boolean for each level passed.
///
/// # Errors
///
/// The Booleans, the crossing check, and [`scx_local::MoveRefusal::PassesEnd`].
pub(super) fn through_holes(
    b: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let &[(id, d)] = asks else {
        return Ok(None);
    };
    let Some(end) = b.face(id).filter(|_| only_in_holes(b, asks)) else {
        return Ok(None);
    };
    let zone = b.resolution().zone().mm();
    let stock = own_faces(b, end);
    let mut budget = cx.budget();
    let mut made: Option<Done<Moved>> = None;
    let mut left = -d.mm();
    for _ in 0..=b.faces().len() {
        if left <= zone {
            break;
        }
        let kept = made.as_ref().map(|m| m.changes.faces.kept(id));
        let at = match kept.as_deref() {
            None => id,
            Some(&[at]) => at,
            Some(_) => return Err(super::topology(&[id])),
        };
        let own = made
            .as_ref()
            .map_or_else(|| stock.clone(), |m| carried(m, &stock));
        let on = made.as_ref().map_or(b, |m| &m.body);
        let next = on.face(at).and_then(|f| level(f, on, -1.));
        let Some(Levels { next, .. }) = next else {
            return Err(super::topology(&[id]));
        };
        let go = if left + zone < next { left } else { next };
        let after = advance(on, (at, &own), -go, cx, &mut budget)?;
        // Compared before it is taken off: the difference can round to above the zone.
        left = if left <= go + zone { 0. } else { left - go };
        made = Some(match made {
            None => after,
            Some(m) => join_steps(m, at, after),
        });
    }
    let Some(mut made) = made.filter(|_| left <= zone) else {
        return Err(super::topology(&[id]));
    };
    made.report.closed = passed(b, &[(id, d.mm())], &made);
    cx.metered(&mut budget, |cx| crate::join::gate(&made.body, cx))?;
    Ok(Some(made))
}

/// `first`, which left the end as `cap`, and then `step`. Where a step takes the cap into a floor, the
/// composition alone would name what the cap came from as material of the floor. The faces that
/// travelled whole as the cap are the floor from there on, so a selection follows it.
fn join_steps(first: Done<Moved>, cap: FaceId, step: Done<Moved>) -> Done<Moved> {
    let before = &first.changes.faces;
    let onto = step.changes.faces.merged.iter();
    let onto = onto
        .filter(|m| m.absorbed.contains(&cap))
        .map(|m| m.survivor);
    let transfer = onto.zip(before.origins(cap)).next().map(|(on, origins)| {
        let whole = origins.iter().filter_map(|&o| match o {
            Origin::Face(f) if before.kept(f) == [cap] => Some(f),
            _ => None,
        });
        (on, whole.collect::<BTreeSet<_>>())
    });
    let mut result = first.then(step);
    let faces = &mut result.changes.faces;
    if let Some((on, whole)) = transfer
        && let Some(m) = faces.merged.iter_mut().find(|m| m.survivor == on)
    {
        m.taken
            .retain(|o| !matches!(o, Origin::Face(f) if whole.contains(f)));
        faces.removed.retain(|f| !whole.contains(f));
        m.absorbed.extend(whole);
        m.absorbed.sort_unstable();
        m.absorbed.dedup();
    }
    result
}

/// Whether the ends of `asks`, all moved in, pass a parallel face only across the walls of holes in
/// them, one at least well past it, and reach nothing at their outlines.
fn only_in_holes(b: &Brep, asks: &[(FaceId, Length)]) -> bool {
    let zone = b.resolution().zone().mm();
    let mut any = false;
    for &(id, d) in asks {
        let travel = -d.mm();
        let Some((end, (p, out))) = b.face(id).and_then(|f| Some((f, outward_plane(f)?))) else {
            return false;
        };
        // How far behind the end a face parallel to it lies.
        let behind = |f: Face<'_>| {
            let (q, n) = outward_plane(f)?;
            let z = (p - q).dot(out);
            (n.cross(out).length() <= 64. * f64::EPSILON && z > zone).then_some(z)
        };
        for l in end.loops() {
            let hole = l.record().is_outer(end.surface()) == Some(false);
            let walls: BTreeSet<FaceId> = l
                .uses()
                .flat_map(|u| u.edge().fins().map(|f| f.face).collect::<Vec<_>>())
                .filter(|&w| w != id)
                .collect();
            let across = walls.iter().filter_map(|&w| b.face(w)).flat_map(neighbours);
            for f in across.filter(|&g| g != id).filter_map(|g| b.face(g)) {
                if hole {
                    any |= behind(f).is_some_and(|z| z < travel - zone);
                    continue;
                }
                // A round at the foot counts as the face it runs to.
                let round = !matches!(f.surface(), Surface::Plane(_));
                let foot = || neighbours(f).into_iter().filter_map(|g| b.face(g));
                if behind(f).is_some_and(|z| z <= travel + zone)
                    || (round && foot().filter_map(behind).any(|z| z <= travel + zone))
                {
                    return false;
                }
            }
        }
    }
    any
}

/// The ends of `asks` whose pull in `made` left their lump of `b` in more
/// than one piece and came past no face that faces as the end does: a
/// slot's floor through the underside, a lid through the roof of a channel
/// under it. One that passes such a face, a shelf beside the lid, is a
/// post's, and gives the pieces.
pub(super) fn parted(b: &Brep, asks: &[(FaceId, Length)], made: &Done<Moved>) -> Vec<FaceId> {
    let zone = b.resolution().zone().mm();
    let parts = |&(id, d): &(FaceId, Length)| {
        let end = b.face(id)?;
        let passes =
            level(end, b, -1.).is_some_and(|l| l.treads.iter().any(|z| *z <= zone - d.mm()));
        // An end stands on one lump, and each piece keeps a face of it.
        let left = lumps(&made.body, &carried(made, &own_faces(b, end)));
        (!passes && left.len() > 1).then_some(id)
    };
    asks.iter().filter_map(parts).collect()
}

/// The faces that `made` leaves of `stock`.
fn carried(made: &Done<Moved>, stock: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    let kept = |&f: &FaceId| made.changes.faces.kept(f);
    stock.iter().flat_map(kept).collect()
}

/// `op` on the end `id` of `b` and the faces `stock` of its lump as `made`
/// leaves them, after `made`. They are carried by history, not found again
/// from the end: a cut may leave the lump in pieces, and the end gone.
fn step(
    b: &Brep,
    made: Option<Done<Moved>>,
    (id, stock): (FaceId, &BTreeSet<FaceId>),
    op: impl FnOnce(&Brep, (FaceId, &BTreeSet<FaceId>)) -> Result<Done<Moved>, OffsetError>,
) -> Result<Done<Moved>, OffsetError> {
    let Some(made) = made else {
        return op(b, (id, stock));
    };
    let [at] = made.changes.faces.kept(id)[..] else {
        return Err(super::topology(&[id]));
    };
    let after = op(&made.body, (at, &carried(&made, stock)))?;
    Ok(made.then(after))
}

/// `outline` slid along `out` to the plane `depth` behind `p`.
fn level_with(outline: &[Piece], out: Vec3, (p, depth): (Point3, f64)) -> Option<Vec<Piece>> {
    let at = outline.first()?.0.point(outline.first()?.1.min());
    let slide = Affine::translation(out * ((p - at).dot(out) - depth));
    outline
        .iter()
        .map(|(c, on)| Some((c.transformed(&slide).ok()?.0, *on)))
        .collect()
}

/// `b` less the prism `height` high along the second of `on` over
/// `outline`, in the plane through the first.
fn less(
    b: &Brep,
    (id, own): (FaceId, &BTreeSet<FaceId>),
    outline: &[Piece],
    (at, out): (Point3, Vec3),
    height: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    let frame =
        Frame::toward_first(at, out, &[Vec3::X, Vec3::Y]).ok_or_else(|| super::topology(&[id]))?;
    let span = scx_make::Span::new(Length::from_mm(0.), Length::from_mm(height));
    let tool = prism(b, id, outline, &frame, span, cx, budget)?;
    let (made, _) = cut(b, (id, own), &tool, [&[]], cx, budget)?;
    Ok(super::own(made))
}

/// Whether an end of `asks` passes a parallel face across a plane wall
/// that leans, every wall beside the ends plane or square to them: the
/// winding route runs such walls on into the stock.
pub(super) fn leans(b: &Brep, asks: &[(FaceId, Length)]) -> bool {
    let zone = b.resolution().zone().mm();
    let mut past = false;
    for &(id, d) in asks {
        let Some((end, (p, out))) = b.face(id).and_then(|f| Some((f, outward_plane(f)?))) else {
            return false;
        };
        if d.mm() >= -zone {
            return false;
        }
        let mut leaning = false;
        let mut met = false;
        for wall in neighbours(end).into_iter().filter_map(|w| b.face(w)) {
            match wall.surface() {
                Surface::Plane(s) => {
                    leaning |= s.frame().z().as_vec().dot(out).abs() > 64. * f64::EPSILON;
                }
                Surface::Cylinder(c)
                    if c.frame().z().as_vec().cross(out).length() <= 64. * f64::EPSILON => {}
                _ => return false,
            }
            met |= neighbours(wall)
                .into_iter()
                .filter(|&g| g != id)
                .filter_map(|g| outward_plane(b.face(g)?))
                .any(|(q, n)| {
                    let z = (p - q).dot(out);
                    n.cross(out).length() <= 64. * f64::EPSILON
                        && n.dot(out) > 0.
                        && z > zone
                        && z + zone < -d.mm()
                });
        }
        past |= leaning && met;
    }
    past
}

/// `travel`, or the level within the zone of it that the end lands on: a
/// face it becomes flush with, or the far end of its walls.
fn landed(b: &Brep, id: FaceId, travel: f64, foot: Option<&Foot>) -> f64 {
    let zone = b.resolution().zone().mm();
    let Some((end, (p, out))) = b.face(id).and_then(|f| Some((f, outward_plane(f)?))) else {
        return travel;
    };
    neighbours(end)
        .into_iter()
        .filter_map(|w| b.face(w))
        .flat_map(neighbours)
        .filter(|&g| g != id)
        .filter_map(|g| outward_plane(b.face(g)?))
        .filter(|(_, n)| n.cross(out).length() <= 64. * f64::EPSILON)
        .map(|(q, _)| (p - q).dot(out))
        .chain(foot.map(Foot::to))
        .filter(|z| (z - travel).abs() <= zone)
        .min_by(|x, y| (x - travel).abs().total_cmp(&(y - travel).abs()))
        .unwrap_or(travel)
}
