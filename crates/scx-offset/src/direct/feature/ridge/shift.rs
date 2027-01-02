// Written for solidcorex. Apache-2.0.
//! A plane carried past the rim of a stationary ball can part a notch
//! into two windows, or connect them. Restore the straight stock once,
//! move all selected planes together, then trim by the original ball.

use super::{
    Brep, Budget, Cx, Done, FaceId, FaceSide, Motion, Moved, OffsetError, Request, Sphere, Surface,
    stage,
};
use crate::direct::{end::scan, parallel_target};
use crate::thin::outward_plane;
use scx_num::math::{Affine, Point3, Vec3};
use std::collections::BTreeMap;

type Walls = BTreeMap<FaceId, Surface>;

fn targets(
    body: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<(Walls, Option<Affine>)> {
    let motion = match request {
        Request::Motion(by) => by.rigid(),
        Request::Supports(_) => None,
    };
    let mut walls = Walls::new();
    for (i, &id) in ids.iter().enumerate() {
        pay()?;
        let wall = body.face(id)?;
        let (_, n) = outward_plane(wall)?;
        let to = match request {
            Request::Motion(by) => {
                let map = match by {
                    Motion::Offset(d) => Affine::translation(n * d.mm()),
                    _ => motion?,
                };
                wall.surface().transformed(&map).ok()?.0
            }
            Request::Supports(with) => {
                let (face, plane @ Surface::Plane(_)) = with.get(i)? else {
                    return None;
                };
                if *face != id {
                    return None;
                }
                plane.clone()
            }
        };
        if walls.insert(id, to).is_some() {
            return None;
        }
    }
    Some((walls, motion))
}

// Measure each side with its own normal, including after a turn.
// A replacement chart can face either way. Choose the side that
// continues the old outside, leaving a square turn to the local edit.
fn target_plane(
    face: scx_brep::Face<'_>,
    walls: &Walls,
    motion: Option<&Affine>,
) -> Option<(Point3, Vec3)> {
    let (p, n) = outward_plane(face)?;
    let Some(Surface::Plane(plane)) = walls.get(&face.id()) else {
        return Some((p, n));
    };
    // A rigid motion carries the outside with it, even through a right
    // angle. The face may use the back of its plane.
    if let Some(map) = motion {
        return Some((plane.frame().origin(), map.apply_vec(n)));
    }
    let m = plane.frame().z().as_vec();
    let dot = n.dot(m);
    (dot.abs() > 64. * f64::EPSILON).then(|| (plane.frame().origin(), m * dot.signum()))
}

fn crossed(a: f64, b: f64, zone: f64) -> bool {
    (a < -zone && b > zone) || (b < -zone && a > zone)
}

// Reject ordinary edits before healing. For a centre at depths u, v
// behind two unit normals with dot product c, the squared distance to
// their line is u² + (v - cu)² / (1 - c²). This is only a filter:
// check the finite edges on both actual stocks below.
fn candidate(
    body: &Brep,
    walls: &Walls,
    motion: Option<&Affine>,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<(FaceId, Sphere)> {
    let mut ball = None;
    for f in body.faces() {
        pay()?;
        match f.surface() {
            Surface::Plane(_) => {}
            Surface::Sphere(s)
                if ball.is_none()
                    && f.shell(FaceSide::Front).region().is_solid() == (s.sense().sign() > 0.) =>
            {
                ball = Some((f.id(), *s));
            }
            _ => return None,
        }
    }
    let (id, s) = ball?;
    let z = body.resolution().zone().mm();
    let o = s.frame().origin();
    let r = s.radius().mm();
    let depths = |i| {
        let face = body.face(i)?;
        let depth = |(p, n): (Point3, Vec3)| (n, (p - o).dot(n));
        Some((
            depth(outward_plane(face)?),
            depth(target_plane(face, walls, motion)?),
        ))
    };
    let gap = |(n, u): (Vec3, f64), (m, v): (Vec3, f64)| {
        let h = n.cross(m).length();
        (h > 0.).then(|| scx_num::fmath::hypot(u, (v - n.dot(m) * u) / h) - r)
    };
    for &f in walls.keys() {
        pay()?;
        let (before, after) = depths(f)?;
        if before.1.min(after.1) > r + z {
            continue;
        }
        for edge in body.face(f)?.uses() {
            pay()?;
            let other = edge.edge().fins().find(|x| x.face != f)?.face;
            if other == id {
                continue;
            }
            let (old, new) = depths(other)?;
            if let (Some(a), Some(b)) = (gap(before, old), gap(after, new))
                && crossed(a, b, z)
            {
                return Some((id, s));
            }
        }
    }
    None
}

// The stock must remain convex around the centre, with the same
// straight ridges and their end corners outside the ball. Only then
// can a sign change on a finite ridge join or part its two openings.
fn event(
    before: &Brep,
    after: &Brep,
    ball: &Sphere,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    let z = before.resolution().zone().mm();
    let o = ball.frame().origin();
    let r = ball.radius().mm();
    if before.edges().len() != after.edges().len() || before.faces().len() != after.faces().len() {
        return None;
    }
    for stock in [before, after] {
        for f in stock.faces() {
            pay()?;
            let (p, n) = outward_plane(f)?;
            let depth = (p - o).dot(n);
            if depth <= z || (depth - r).abs() <= z {
                return None;
            }
        }
        for v in stock.vertices() {
            pay()?;
            if v.point().distance(o) <= r + z {
                return None;
            }
        }
    }
    let mut changed = false;
    for e in before.edges() {
        pay()?;
        let next = after.edge(e.id())?;
        if e.geometry().ends != next.geometry().ends {
            return None;
        }
        let distance = |edge| {
            let (p, n, length) = super::segment(edge)?;
            Some(super::gap(ball, p, n, Some(length)))
        };
        let a = distance(e)?;
        let b = distance(next)?;
        if a.abs() <= z || b.abs() <= z {
            return None;
        }
        changed |= crossed(a, b, z);
    }
    changed.then_some(())
}

// A scale can turn the implicit resolution of every straight trim
// into an explicit measured allowance. A widened record is no proof
// for continuing a ridge. Only use the resolution after checking the
// actual curve against both walls and both vertices. Nothing is fitted.
// Keep every certificate and debt, and every vertex on a curved edge.
fn measured_lines(
    body: &Brep,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    use scx_brep::{
        EdgeShape,
        need::{Unsettled, edge_need},
        op::{Report, rewrite},
    };
    use scx_curve::Curve;
    use scx_num::Basis;

    let res = body.resolution();
    let z = res.zone().mm();
    let mut draft = body.edit();
    let mut corners = std::collections::BTreeSet::new();
    let mut other = std::collections::BTreeSet::new();
    let mut any = false;
    for e in body.edges() {
        super::tick(cx, budget)?;
        let EdgeShape::Curve {
            curve: c @ Curve::Line(_),
            interval,
        } = e.shape()
        else {
            other.extend(e.ends());
            continue;
        };
        if !e
            .accuracy()
            .is_some_and(|r| matches!(r.basis, Basis::Measured))
        {
            other.extend(e.ends());
            continue;
        }
        for (v, t) in [(e.start(), interval.min()), (e.end(), interval.max())] {
            if !scx_surface::vertex_curve_gap(v.point(), c, t).is_ok_and(|g| g.upper() <= z) {
                return Ok(None);
            }
            if v.accuracy()
                .is_some_and(|r| matches!(r.basis, Basis::Measured))
            {
                corners.insert(v.id());
            }
        }
        let prior = budget.used();
        let need = edge_need(e, res, z, budget, cx.stop);
        cx.scratch.note_charged(budget.used() - prior);
        match need {
            Err(Unsettled::Stopped) => return Err(OffsetError::Stopped),
            Err(Unsettled::Exhausted(_)) => return Err(OffsetError::Exhausted),
            Ok(Some(n)) if n <= z => {}
            _ => return Ok(None),
        }
        let Some(g) = draft.edge_mut(e.id()) else {
            return Ok(None);
        };
        rewrite(&mut g.accuracy, None);
        any = true;
    }
    if !any {
        return Ok(Some(Done::new(
            body.clone(),
            scx_brep::Changes::default(),
            Report::empty(0),
        )));
    }
    for &id in corners.difference(&other) {
        super::tick(cx, budget)?;
        let Some(v) = draft.vertex_mut(id) else {
            return Ok(None);
        };
        rewrite(&mut v.accuracy, None);
    }
    Ok(draft
        .finish(cx.doc)
        .ok()
        .map(|(b, c)| Done::new(b, c, Report::empty(0))))
}

/// The walls to move on the healed stock. The ball may have parted a wall
/// into pieces that are one face there: all of them are picked and go to one
/// plane, or the edit is not this one. A pick of one piece leaves a step.
///
/// The planes of the pieces may lie apart within the resolution, or on other
/// frames. The wall takes that of the piece it is in the stock, the least id
/// of them, for the cut and for its chart after it: the order of the picks
/// says nothing. Returns the walls to move, and every picked piece with the
/// plane its wall takes.
fn whole(
    base: &Done<Moved>,
    mut walls: Walls,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<(Walls, Walls)> {
    let mut charts = walls.clone();
    for merge in &base.changes.faces.merged {
        pay()?;
        let to = walls.get(&merge.survivor).cloned();
        for piece in &merge.absorbed {
            pay()?;
            match (&to, walls.remove(piece)) {
                (None, None) => {}
                (Some(to), Some(own)) if parallel_target(&base.body, &own, to, Vec3::ZERO) => {
                    charts.insert(*piece, to.clone());
                }
                _ => return None,
            }
        }
        if to.is_some() && !merge.taken.is_empty() {
            return None;
        }
    }
    for &i in walls.keys() {
        pay()?;
        base.body.face(i)?;
    }
    Some((walls, charts))
}

/// Whether the convex `stock` keeps its corners and their walls where the
/// walls of `with` go to their planes. Each corner a moved wall takes along
/// is of three planes, and in its new place inside every other one. Then
/// the moved stock has the same ridges: from each corner they lead to the
/// same neighbours. Where a wall or a ridge would go, the healed stock
/// cannot be moved, and the edit of the body as it is may still be.
fn stands(
    stock: &Brep,
    with: &Walls,
    motion: Option<&Affine>,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    let zone = stock.resolution().zone().mm();
    let mut planes = BTreeMap::new();
    for f in stock.faces() {
        pay()?;
        planes.insert(f.id(), target_plane(f, with, motion)?);
    }
    for v in stock.vertices() {
        let mut at = std::collections::BTreeSet::new();
        for e in v.edges() {
            pay()?;
            at.extend(e.fins().map(|f| f.face));
        }
        let corner = if at.iter().any(|f| with.contains_key(f)) {
            let own: Vec<_> = at.iter().filter_map(|f| planes.get(f)).collect();
            let &[&(p, a), &(q, b), &(r, c)] = own.as_slice() else {
                return None;
            };
            // From the old corner, so that its distance from the origin
            // does not round the new one.
            let o = v.point();
            let sum = b.cross(c) * (p - o).dot(a)
                + c.cross(a) * (q - o).dot(b)
                + a.cross(b) * (r - o).dot(c);
            let det = a.dot(b.cross(c));
            if det == 0. {
                return None;
            }
            o + sum * (1. / det)
        } else {
            v.point()
        };
        if !corner.is_finite() {
            return None;
        }
        for (f, &(p, n)) in &planes {
            pay()?;
            let inside = (corner - p).dot(n) < -zone;
            if !at.contains(f) && !inside {
                return None;
            }
        }
    }
    Some(())
}

pub(super) fn recut(
    body: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let doc = *cx.doc;
    let Some((id, ball, walls, motion)) = scan(cx, budget, |pay| {
        let (walls, motion) = targets(body, ids, request, pay)?;
        let (id, ball) = candidate(body, &walls, motion.as_ref(), pay)?;
        Some((id, ball, walls, motion))
    })?
    else {
        return Ok(None);
    };
    let Some(checked) = measured_lines(body, cx, budget)? else {
        return Ok(None);
    };
    let Some((base, with, charts)) = scan(cx, budget, |pay| {
        let base = super::stock(&checked.body, id, doc, pay)?;
        let (with, charts) = whole(&base, walls, pay)?;
        if !crate::polygons::convex(&base.body) {
            return None;
        }
        stands(&base.body, &with, motion.as_ref(), pay)?;
        Some((base, with.into_iter().collect::<Vec<_>>(), charts))
    })?
    else {
        return Ok(None);
    };
    let moved = stage(
        cx,
        budget,
        |cx| match request {
            Request::Motion(by) => {
                let picks = with.iter().map(|(i, _)| *i).collect::<Vec<_>>();
                // A step of the move, which has its own word on the ends it passes.
                let how = scx_local::MoveOptions::from(cx.settings.walls_on)
                    .past_end(scx_local::PastEnd::AsBefore);
                scx_local::move_faces_with(&base.body, &picks, by, how, cx)
                    .map_err(OffsetError::Local)
            }
            Request::Supports(_) => scx_local::replace_faces(&base.body, &with, cx)
                .map(Done::kind)
                .map_err(OffsetError::Local),
        },
        |d| Some(&d.report),
    )?;
    if !crate::polygons::convex(&moved.body)
        || scan(cx, budget, |pay| event(&base.body, &moved.body, &ball, pay))?.is_none()
    {
        return Ok(None);
    }
    let Some(mut made) = super::carve(
        body,
        ids,
        (id, ball),
        checked.then(base).then(moved.kind()),
        cx,
        budget,
    )?
    else {
        return Ok(None);
    };
    // The boolean may turn a plane to face outwards. Restore the
    // requested chart on each surviving piece, including a reversal.
    if let Request::Supports(_) = request {
        made = crate::direct::support_charts(made, &charts, cx, budget)?;
    }
    Ok(Some(made))
}
