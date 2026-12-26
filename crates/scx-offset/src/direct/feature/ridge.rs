// Written for solidcorex. Apache-2.0.
//! A hollow ball can cut one notch across a ridge or two separate
//! windows. Changing between the two loses or creates a pair of
//! corners, so tracing just the old boundary cannot carry the edit.

use super::super::{Motion, Request, own, stage, tick, topology};
use super::{Brep, Cx, Done, FaceId, FaceSide, Length, Moved, OffsetError, Surface};
use scx_brep::{EdgeShape, Origin, Origins, Use, VertexId, op::Report};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Sphere;
use std::collections::{BTreeMap, BTreeSet};

fn target(id: FaceId, old: &Sphere, request: Request<'_>) -> Option<Sphere> {
    match request {
        Request::Supports([(key, Surface::Sphere(s))]) if id == *key => Some(*s),
        Request::Motion(Motion::Offset(d)) => Sphere::new(
            *old.frame(),
            Length::from_mm(old.radius().mm() - d.mm()),
            old.sense(),
        )
        .ok(),
        Request::Motion(by) => {
            let (Surface::Sphere(s), _) = Surface::Sphere(*old).transformed(&by.rigid()?).ok()?
            else {
                return None;
            };
            Some(s)
        }
        Request::Supports(_) => None,
    }
}

/// First read the lines of the surviving pieces. Check the finite
/// segments on the healed stock before committing to the cut.
fn crosses(
    body: &Brep,
    old: &Sphere,
    new: &Sphere,
    finite: bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    let zone = body.resolution().zone().mm();
    for edge in body.edges() {
        tick(cx, budget)?;
        let Some((p, axis, length)) = segment(edge) else {
            continue;
        };
        let length = finite.then_some(length);
        let (before, after) = (gap(old, p, axis, length), gap(new, p, axis, length));
        if (before < -zone && after > zone) || (before > zone && after < -zone) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// How the ball stands to a wall or a ridge `gap` away from its surface
/// (negative where the ball reaches past it).
fn touches(gap: f64, zone: f64) -> bool {
    gap.abs() <= zone
}

/// Whether every face near either ball is a plane with both centres on
/// its material side. The rest of the body, its other features and other
/// solids, does not matter. `None` for any other body. Otherwise whether
/// the new ball only touches one of the walls.
///
/// With [`ridges`] this makes the stock convex about each of its boundary
/// points in the ball, so each piece of it there is convex (Tietze and
/// Nakajima). Each holds the centre, which is inside all its walls: there
/// is one piece, and the old recess was the whole ball in it.
fn walls(
    body: &Brep,
    id: FaceId,
    balls: [&Sphere; 2],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<bool>, OffsetError> {
    let zone = body.resolution().zone().mm();
    let mut grazed = false;
    for wall in body.faces().filter(|f| f.id() != id) {
        tick(cx, budget)?;
        let near = |s: &Sphere| {
            wall.bounding_box().is_none_or(|b| {
                let far = b.min_distance_to_point(s.frame().origin()) > s.radius().mm() + zone;
                !far
            })
        };
        if !balls.into_iter().any(near) {
            continue;
        }
        let Some((p, n)) = crate::thin::outward_plane(wall) else {
            return Ok(None);
        };
        let depth = balls.map(|s| (p - s.frame().origin()).dot(n));
        let out = |(h, s): (f64, &Sphere)| h > s.radius().mm() + zone;
        // The plane itself is out of reach of both.
        if depth.into_iter().zip(balls).all(out) {
            continue;
        }
        if depth.into_iter().any(|h| h.is_nan() || h <= zone) {
            return Ok(None);
        }
        let [_, new] = balls;
        grazed |= near(new) && touches(depth[1] - new.radius().mm(), zone);
    }
    Ok(Some(grazed))
}

/// Whether every edge of the stock in reach of either ball is a straight
/// convex ridge and every corner is out of reach. Losing a corner can
/// separate a second piece of the ball from the one the caller selected.
/// `None` for any other stock. Otherwise whether the new ball only
/// touches one of the ridges.
fn ridges(
    stock: &Brep,
    balls: [&Sphere; 2],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<bool>, OffsetError> {
    let zone = stock.resolution().zone().mm();
    for v in stock.vertices() {
        tick(cx, budget)?;
        if balls
            .iter()
            .any(|s| v.point().distance(s.frame().origin()) <= s.radius().mm() + zone)
        {
            return Ok(None);
        }
    }
    let mut grazed = false;
    for edge in stock.edges() {
        tick(cx, budget)?;
        if let Some((p, axis, length)) = segment(edge) {
            let gaps = balls.map(|s| gap(s, p, axis, Some(length)));
            if gaps.iter().all(|&g| g > zone) {
                continue;
            }
            if !matches!(
                scx_bodyq::convex_mid(stock, edge.id(), scx_num::math::EFF_ZERO_RAD),
                Ok(scx_bodyq::Convexity::Convex)
            ) {
                return Ok(None);
            }
            grazed |= touches(gaps[1], zone);
        } else if matches!(edge.shape(), EdgeShape::Collapsed) {
            // A pole is its corner, read above.
        } else if balls.iter().any(|s| {
            edge.bounding_box().is_none_or(|b| {
                let far = b.min_distance_to_point(s.frame().origin()) > s.radius().mm() + zone;
                !far
            })
        }) {
            return Ok(None);
        }
    }
    Ok(Some(grazed))
}

/// Whether the new ball would cut a solid nobody picked: the recess is
/// moved off its own and into another. The stock in the ball is one piece
/// that holds the centre, or there is none ([`walls`]), so the solid the
/// centre lies in is the only one the ball can cut. Out in the open the
/// recess is healed and no solid is cut.
///
/// perf: one point is placed against the stock, and only in a body of
/// more than one solid.
fn elsewhere(
    body: &Brep,
    id: FaceId,
    stock: &Brep,
    new: &Sphere,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    use super::super::shoulder::lump;
    use scx_bodyq::{BodyqError, PointClass, classify_point_under};

    if stock.lumps().take(2).count() < 2 {
        return Ok(false);
    }
    // The walls of the old recess keep their ids and their solid.
    let own = body
        .face(id)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .flat_map(|u| u.edge().fins())
        .filter(|f| f.face != id)
        .find_map(|f| stock.face(f.face).and_then(lump))
        .ok_or_else(|| topology(&[id]))?;
    cx.rest_on_nets(stock);
    let before = budget.used();
    let at = classify_point_under(
        stock,
        new.frame().origin(),
        cx.settings.proofs,
        budget,
        cx.stop,
    );
    cx.scratch.note_charged(budget.used() - before);
    match at {
        Ok(PointClass::In(r)) => Ok(r != own && stock.lumps().any(|l| l == r)),
        Err(BodyqError::Exhausted { .. }) => Err(OffsetError::Exhausted),
        Err(BodyqError::Cancelled) => Err(OffsetError::Stopped),
        _ => Err(topology(&[id])),
    }
}

/// The start, direction and length of a straight edge.
fn segment(edge: scx_brep::Edge<'_>) -> Option<(Point3, Vec3, f64)> {
    let EdgeShape::Curve {
        curve: scx_curve::Curve::Line(_),
        ..
    } = edge.shape()
    else {
        return None;
    };
    let p = edge.start().point();
    let span = edge.end().point() - p;
    Some((p, *span.normalized()?, span.length()))
}

/// How far the ball stays from the line through `p`, or from its first
/// `length`: negative where it reaches past it.
fn gap(s: &Sphere, p: Point3, axis: Vec3, length: Option<f64>) -> f64 {
    let v = s.frame().origin() - p;
    let t = v.dot(axis);
    let h = length.map_or(t, |l| t.clamp(0., l));
    (v - axis * h).length() - s.radius().mm()
}

mod shift;

/// A hollow ball and the straight ridges of its stock. The ball can
/// move across a ridge, or the selected planes can carry their ridges
/// across a stationary ball. Discover the change before following any
/// of the old intersections.
///
/// perf: scan the faces and test the lines of possible crossings.
/// Restore the stock only for a candidate crossing. Check the finite
/// ridges on the restored stock before making the new cut.
pub(in crate::direct) fn recut(
    body: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let [id] = ids else {
        return shift::recut(body, ids, request, cx, budget);
    };
    let face = body.face(*id).ok_or_else(|| topology(ids))?;
    let Surface::Sphere(old) = face.surface() else {
        return shift::recut(body, ids, request, cx, budget);
    };
    if face.shell(FaceSide::Front).region().is_solid() != (old.sense().sign() > 0.) {
        return Ok(None);
    }
    let Some(new) = target(*id, old, request) else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    if new.radius().mm() <= zone || !crosses(body, old, &new, false, cx, budget)? {
        return Ok(None);
    }
    let Some(grazed) = walls(body, *id, [old, &new], cx, budget)? else {
        return Ok(None);
    };
    let doc = *cx.doc;
    let Some(base) = super::super::end::scan(cx, budget, |pay| stock(body, *id, doc, pay))? else {
        return Ok(None);
    };
    if !crosses(&base.body, old, &new, true, cx, budget)? {
        return Ok(None);
    }
    let Some(met) = ridges(&base.body, [old, &new], cx, budget)? else {
        return Ok(None);
    };
    // A ball that only touches a wall or a ridge leaves a rim or a
    // neck below the resolution.
    if grazed || met || elsewhere(body, *id, &base.body, &new, cx, budget)? {
        return Err(topology(ids));
    }
    carve(body, ids, (*id, new), base, cx, budget)
}

fn carve(
    body: &Brep,
    ids: &[FaceId],
    (id, new): (FaceId, Sphere),
    base: Done<Moved>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let tool = cx
        .metered(budget, |cx| scx_make::sphere(new.frame(), new.radius(), cx))
        .map_err(|e| super::construction(&e))?;
    let cut = stage(
        cx,
        budget,
        |cx| {
            scx_boolean::boolean(&base.body, &tool.body, scx_boolean::BooleanOp::Subtract, cx)
                .map_err(OffsetError::Boolean)
        },
        |d| Some(&d.report),
    )?;
    let Some(mut made) = cx.metered(budget, |cx| {
        super::contact::accept(&base.body, &cut.body, &cut.changes, ids, cx)?;
        super::finish_on(&[(id, Surface::Sphere(new))], base.then(cut.kind()), cx)
    })?
    else {
        return Ok(None);
    };
    super::super::end::scan(cx, budget, |pay| {
        carry_walls(body, &mut made, pay)?;
        carry_ridges(body, &mut made, pay)?;
        carry_windows(body, id, &mut made, pay)
    })?
    .ok_or_else(|| topology(ids))?;
    Ok(Some(own(made)))
}

/// A wall the old ball had parted is one face of the stock for a while.
/// Where the new ball parts it again, each piece comes from the old piece
/// it shares a corner with: the corners of the stock are out of reach of
/// both balls and keep their ids, and each piece of a parted wall has one.
/// Where the wall's id went to another piece than the one it was on, or a
/// piece shares no corner, the record stays as it is and names them all.
fn carry_walls(
    body: &Brep,
    made: &mut Done<Moved>,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    let faces = &mut made.changes.faces;
    for mut merge in std::mem::take(&mut faces.merged) {
        pay()?;
        let wall = merge.survivor;
        let Some(split) = faces.split_of(wall) else {
            faces.merged.push(merge);
            continue;
        };
        let mut corners = BTreeMap::new();
        for &old in merge.absorbed.iter().chain([&wall]) {
            for u in body.face(old)?.uses() {
                pay()?;
                corners.insert(u.start().id(), old);
            }
        }
        let mut from = BTreeMap::new();
        for &piece in &split.pieces {
            let mut olds = BTreeSet::new();
            for u in made.body.face(piece)?.uses() {
                pay()?;
                olds.extend(corners.get(&u.start().id()).copied());
            }
            from.insert(piece, olds);
        }
        if from.values().any(BTreeSet::is_empty) || !from.get(&wall)?.contains(&wall) {
            faces.merged.push(merge);
            continue;
        }
        for (&piece, olds) in &from {
            if piece == wall {
                continue;
            }
            let i = faces.created.binary_search_by_key(&piece, |x| x.0).ok()?;
            let (_, sources) = faces.created.get_mut(i)?;
            let others = sources.iter().copied().filter(|&o| o != Origin::Face(wall));
            *sources = Origins::new(
                others
                    .chain(olds.iter().map(|&f| Origin::Face(f)))
                    .collect(),
            );
        }
        let i = faces.split.binary_search_by_key(&wall, |x| x.from).ok()?;
        let pieces = &mut faces.split.get_mut(i)?.pieces;
        pieces.retain(|p| from.get(p).is_some_and(|olds| olds.contains(&wall)));
        if pieces.len() < 2 {
            faces.split.remove(i);
        }
        let stays = from.get(&wall)?;
        let (kept, gone) = merge.absorbed.iter().partition(|&f| stays.contains(f));
        merge.absorbed = kept;
        let gone: Vec<FaceId> = gone;
        faces.removed.extend(gone);
        if !(merge.absorbed.is_empty() && merge.taken.is_empty()) {
            faces.merged.push(merge);
        }
    }
    faces.removed.sort_unstable();
    Some(())
}

/// An interrupted ridge may stay interrupted while another one
/// opens. Its two pieces never met in the actual edit. The outer
/// endpoint of each finite trim survives on its own side of the gap.
fn carry_ridges(
    body: &Brep,
    made: &mut Done<Moved>,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    let mut tips = BTreeMap::new();
    let edges = &mut made.changes.edges;
    for merge in std::mem::take(&mut edges.merged) {
        pay()?;
        let left = merge.survivor;
        let Some(split) = edges.split_of(left) else {
            edges.merged.push(merge);
            continue;
        };
        let ([right], [a, b], []) = (
            merge.absorbed.as_slice(),
            split.pieces.as_slice(),
            merge.taken.as_slice(),
        ) else {
            return None;
        };
        let other = if *a == left {
            *b
        } else if *b == left {
            *a
        } else {
            return None;
        };
        let (lo, hi) = (body.edge(left)?, body.edge(*right)?);
        let (start, end) = (made.body.edge(left)?, made.body.edge(other)?);
        if start.start().id() != lo.start().id() || end.end().id() != hi.end().id() {
            return None;
        }
        let i = edges.created.binary_search_by_key(&other, |x| x.0).ok()?;
        edges.created.get_mut(i)?.1 = Origins::new(vec![Origin::Edge(*right)]);
        edges.removed.push(*right);
        for (old, new) in [(lo.end(), start.end()), (hi.start(), end.start())] {
            tips.insert(old.id(), new.id());
            inherit(
                &mut made.changes.vertices.created,
                new.id(),
                &[Origin::Vertex(old.id())],
            )?;
        }
    }
    edges.removed.sort_unstable();
    carry_notches(body, made, &tips, pay)
}

/// On a plane a notch runs between two straight trims, possibly in several arcs
/// where the sphere's seam cuts the plane. A window has no such ends.
/// Another feature's arcs can run so too: only a run between two of
/// the ball's own ridge ends is followed.
fn notches<'a>(
    wall: scx_brep::Face<'a>,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<Vec<Use<'a>>>> {
    let arc = |u: Use<'_>| {
        matches!(
            u.edge().shape(),
            EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(_),
                ..
            }
        )
    };
    let mut runs = Vec::new();
    for mut u in wall.loops().next()?.uses() {
        pay()?;
        if !arc(u) || arc(u.prev()) {
            continue;
        }
        let mut run = vec![u];
        while arc(u.next()) {
            pay()?;
            u = u.next();
            run.push(u);
        }
        runs.push(run);
    }
    Some(runs)
}

/// Follow the same ordered pair of ridge ends on the same wall.
/// A second notch on this wall can appear, disappear or split the
/// wall. Do not substitute that notch for the one we are tracking.
fn carry_notches(
    body: &Brep,
    made: &mut Done<Moved>,
    tips: &BTreeMap<VertexId, VertexId>,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    if tips.is_empty() {
        return Some(());
    }
    for wall in body.faces() {
        pay()?;
        let Some(after) = made.body.face(wall.id()) else {
            continue;
        };
        if !matches!(wall.surface(), Surface::Plane(_)) || wall.surface() != after.surface() {
            continue;
        }
        let mut from = BTreeMap::new();
        for run in notches(wall, pay)? {
            let (Some(&a), Some(&b)) = (
                tips.get(&run.first()?.start().id()),
                tips.get(&run.last()?.end().id()),
            ) else {
                continue;
            };
            from.insert((a, b), run);
        }
        if from.is_empty() {
            continue;
        }
        for new in notches(after, pay)? {
            let key = (new.first()?.start().id(), new.last()?.end().id());
            let Some(old) = from.remove(&key) else {
                continue;
            };
            let Some(mut joins) = common_seams(body, &old, &made.body, &new) else {
                continue;
            };
            // Within a span bounded by surviving vertices we can
            // carry one edge to many, or many to one. If both
            // partitions changed there is no unique association.
            joins.push((old.len(), new.len()));
            let (mut i, mut j) = (0, 0);
            for (a, b) in joins {
                let before = old.get(i..a)?;
                let next = new.get(j..b)?;
                if before.len() == 1 || next.len() == 1 {
                    let sources: Vec<_> =
                        before.iter().map(|u| Origin::Edge(u.edge().id())).collect();
                    for u in next {
                        pay()?;
                        inherit(&mut made.changes.edges.created, u.edge().id(), &sources)?;
                    }
                }
                if let (Some(u), Some(v)) = (old.get(a), new.get(b)) {
                    inherit(
                        &mut made.changes.vertices.created,
                        v.start().id(),
                        &[Origin::Vertex(u.start().id())],
                    )?;
                }
                (i, j) = (a, b);
            }
        }
    }
    Some(())
}

/// The plane of a meridian meets the wall along a line. Its two
/// crossings of the rim lie on opposite sides of the foot from the
/// centre. Use this distinction only for the same sphere chart and
/// transverse crossings, never pair seam vertices by list position.
fn common_seams(
    body: &Brep,
    old: &[Use<'_>],
    out: &Brep,
    new: &[Use<'_>],
) -> Option<Vec<(usize, usize)>> {
    let zone = body.resolution().zone().mm();
    if old.len() == 1 || new.len() == 1 {
        return Some(Vec::new());
    }
    let crossings = |b: &Brep, run: &[Use<'_>]| {
        let first = run.first()?;
        let Surface::Plane(p) = first.face().surface() else {
            return None;
        };
        let sphere = first
            .edge()
            .fins()
            .find_map(|f| match b.face(f.face)?.surface() {
                Surface::Sphere(s) => Some(s),
                _ => None,
            })?;
        let frame = sphere.frame();
        let axis = p.frame().z().as_vec().cross(frame.y().as_vec());
        let mut at = BTreeMap::new();
        for (i, u) in run.iter().enumerate().skip(1) {
            let v = u.start().point() - frame.origin();
            let side = v.dot(axis);
            if side.abs() <= zone
                || v.dot(frame.y().as_vec()).abs() > zone
                || v.dot(frame.x().as_vec()) <= zone
                || at.insert(side > 0., i).is_some()
            {
                return None;
            }
        }
        Some((frame.x(), frame.z(), at))
    };
    let (old_x, old_z, a) = crossings(body, old)?;
    let (new_x, new_z, b) = crossings(out, new)?;
    if old_x != new_x || old_z != new_z {
        return None;
    }
    let mut joins: Vec<_> = a
        .into_iter()
        .filter_map(|(side, i)| Some((i, *b.get(&side)?)))
        .collect();
    joins.sort_unstable();
    (!joins.is_empty() && joins.iter().map(|&(_, j)| j).is_sorted()).then_some(joins)
}

/// A wall has at most one whole loop from the ball, whatever other
/// holes it has: the ball's section of its plane is one circle.
/// A complete window that stays open keeps its wall. Transfer its
/// rim across the temporary closure, never to a different wall or to
/// the outer boundary of a notch.
fn carry_windows(
    body: &Brep,
    sphere: FaceId,
    made: &mut Done<Moved>,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    // The faces of the new ball; a corner cut free can hold a second one.
    let balls = made.changes.faces.kept(sphere);
    let mut walls = BTreeSet::new();
    for u in body.face(sphere)?.uses() {
        for f in u.edge().fins() {
            pay()?;
            if f.face != sphere {
                walls.insert(f.face);
            }
        }
    }
    for id in walls {
        let Some(after) = made.body.face(id) else {
            continue;
        };
        let old = windows(body.face(id)?, &[sphere], pay)?;
        let new = windows(after, &balls, pay)?;
        let ([old], [new]) = (old.as_slice(), new.as_slice()) else {
            continue;
        };
        // A chart seam can split a circle. Only assign individual
        // pieces if the old or the new rim is a single edge.
        if old.len() != 1 && new.len() != 1 {
            continue;
        }
        let mut edges = Vec::new();
        let mut vertices = Vec::new();
        for u in old.uses() {
            pay()?;
            edges.push(Origin::Edge(u.edge().id()));
            vertices.push(Origin::Vertex(u.start().id()));
        }
        for u in new.uses() {
            pay()?;
            inherit(&mut made.changes.edges.created, u.edge().id(), &edges)?;
            inherit(
                &mut made.changes.vertices.created,
                u.start().id(),
                &vertices,
            )?;
        }
    }
    Some(())
}

/// The loops of `wall` that run along `balls` alone.
fn windows<'a>(
    wall: scx_brep::Face<'a>,
    balls: &[FaceId],
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<scx_brep::Loop<'a>>> {
    let mut found = Vec::new();
    for lp in wall.loops() {
        let mut whole = true;
        for u in lp.uses() {
            pay()?;
            whole &= u.edge().fins().any(|f| balls.contains(&f.face));
        }
        if whole {
            found.push(lp);
        }
    }
    Some(found)
}

fn inherit<I: Ord + Copy>(created: &mut [(I, Origins)], id: I, from: &[Origin]) -> Option<()> {
    let index = created.binary_search_by_key(&id, |x| x.0).ok()?;
    let (_, sources) = created.get_mut(index)?;
    *sources = Origins::new(sources.iter().chain(from).copied().collect());
    Some(())
}

/// The two surviving pieces of each interrupted ridge must be
/// trims of the same line. Extend that line between its original
/// endpoints. No new plane, line or vertex is fitted here.
fn stock(
    body: &Brep,
    id: FaceId,
    doc: scx_brep::Document,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<Done<Moved>> {
    let mut draft = body.edit();
    let mut rim = BTreeSet::new();
    let mut tips = BTreeSet::new();
    let mut walls = BTreeSet::new();
    for u in body.face(id)?.uses() {
        pay()?;
        tips.insert(u.start().id());
        rim.insert(u.edge().id());
        for f in u.edge().fins() {
            pay()?;
            if f.face != id {
                walls.insert(f.face);
            }
        }
    }
    let mut lines = BTreeMap::new();
    let mut removed = BTreeMap::new();
    let mut pieces = Vec::new();
    for v in &tips {
        pay()?;
        for e in body.vertex(*v)?.edges() {
            pay()?;
            if rim.contains(&e.id()) {
                continue;
            }
            let EdgeShape::Curve {
                curve: scx_curve::Curve::Line(l),
                interval,
            } = e.shape()
            else {
                return None;
            };
            if e.geometry().accuracy.is_some()
                || tips.contains(&e.end().id()) && tips.contains(&e.start().id())
            {
                return None;
            }
            pieces.push((e, *l, *interval));
        }
    }
    for &(left, line, i) in &pieces {
        if !tips.contains(&left.end().id()) {
            continue;
        }
        let mut mate = None;
        for &(right, other, j) in &pieces {
            pay()?;
            if other == line && tips.contains(&right.start().id()) && i.max() < j.min() {
                if mate.is_some() {
                    return None;
                }
                mate = Some((right, j));
            }
        }
        let (right, j) = mate?;
        if removed.insert(right.id(), left.id()).is_some() {
            return None;
        }
        let g = draft.edge_mut(left.id())?;
        g.ends[1] = right.end().id();
        let EdgeShape::Curve { interval, .. } = &mut g.shape else {
            return None;
        };
        *interval = Extent1d::new(i.min(), j.max())?;
        lines.insert(left.id(), g.clone());
    }
    if 2 * removed.len() != pieces.len() {
        return None;
    }
    draft.remove_face(id)?;
    // A single plane can have split into islands. Walk what is left of
    // the loops the ball cut once, requiring one closed circuit.
    while let Some(wall) = walls.pop_first() {
        let face = body.face(wall)?;
        let mut next = BTreeMap::new();
        let mut group = vec![wall];
        // Loops the ball does not cut stay as they are, holes included.
        let mut loops = Vec::new();
        let mut first = None;
        for &other in &walls {
            pay()?;
            let f = body.face(other)?;
            if face.surface() == f.surface() && face.record().sides == f.record().sides {
                group.push(other);
            }
        }
        for f in group {
            if f != wall {
                walls.remove(&f);
                draft.merge_face(f, wall)?;
            }
            for lp in &body.face(f)?.record().loops {
                let mut cut = false;
                for u in &lp.uses {
                    pay()?;
                    cut |= rim.contains(&u.edge);
                }
                if !cut {
                    loops.push(lp.clone());
                    continue;
                }
                for u in &lp.uses {
                    pay()?;
                    if rim.contains(&u.edge) || removed.contains_key(&u.edge) {
                        continue;
                    }
                    first.get_or_insert(loops.len());
                    let g = lines.get(&u.edge).unwrap_or(body.edge(u.edge)?.geometry());
                    if next
                        .insert(g.start(u.sense), (g.end(u.sense), u.clone()))
                        .is_some()
                    {
                        return None;
                    }
                }
            }
        }
        if let (Some(&start), Some(place)) = (next.keys().next(), first) {
            let mut at = start;
            let mut uses = Vec::new();
            while let Some((end, u)) = next.remove(&at) {
                uses.push(u);
                at = end;
            }
            if !next.is_empty() || at != start {
                return None;
            }
            loops.insert(place, scx_brep::LoopRecord::new(uses));
        }
        if loops.is_empty() {
            return None;
        }
        draft.edit_face(wall, |r| r.loops = loops)?;
        draft.write_pcurves(wall, &doc).ok()?;
    }
    for e in rim {
        draft.remove_edge(e)?;
    }
    for (lost, keep) in removed {
        draft.merge_edge(lost, keep)?;
    }
    for v in tips {
        draft.remove_vertex(v)?;
    }
    let (stock, changes) = draft.finish(&doc).ok()?;
    Some(Done::new(stock, changes, Report::empty(0)))
}
