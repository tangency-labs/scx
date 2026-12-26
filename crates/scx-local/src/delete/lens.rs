// Written for solidcorex. Apache-2.0.
//! A lens (the pin's `offset_executive/empty_lens.rs`, which deletes such a face and mates its
//! neighbours across it): a gap whose one cycle runs over two neighbours `N1` and `N2`, the
//! cut a face takes off the rim between them (a flat across a cylinder's top edge).
//!
//! **The closure.** Each junction carries one spoke on `N1 ∩ N2`, two edges of one closed
//! curve the lens cut short (the rest of the rim, split at the seam's vertex). The first
//! runs on along the curve to the second's junction and merges into it. `N1` and `N2` then
//! meet along the curve alone. Each spoke keeps its own curve, which lies on both neighbours
//! exactly; only the foot of the far junction on it is computed.
//!
//! **Across a seam** (research 88 "offset port slice 17 as built"). A lens across a
//! neighbour's own seam holds the seam's vertex inside that neighbour's run. The seam runs
//! on along its curve to where it hits the other neighbour, which must lie on the spokes'
//! curves; each spoke runs on from its junction to that point, and both junctions and the
//! seam's vertex merge there. Where the rim left is one edge, the spoke at both junctions,
//! it runs on round its whole period from that point; where it is two (a second lens on the
//! rim deleted first, research 88 "offset port slice 18 as built"), each runs on to it.
//!
//! **Round the whole turn** (PF3649). One spoke at both junctions with no seam inside a run
//! (a flat past the axis of a whole cone, its apex cut away): the rim left is one arc of a
//! circle, and each neighbour's loop is its run and that arc alone. The arc runs on round
//! its whole period from its start, where the other junction merges, and each neighbour is
//! then bounded by the whole circle: a plane is its disc, and a cone, the circle one of its
//! parallels, runs on round its whole turn to its apex, where it narrows over the face, along
//! a new seam (the ruling through the merged vertex to a new collapsed edge at the apex, as
//! [`super::extended::pole`] runs a whole-turn cone to its apex). The pin builds the same body
//! through its extended-surface rebuild (`heal_extending_curved`, `ext_surface_rebuild`): its
//! cone's ring is the carrier's whole stored turn (`analytic_extended_sides`, the step domain
//! a whole turn, so no turn is left open to cap), less the face; scx's analytic surfaces
//! carry no stored domain, so [`super::extended`] grows a ring by the face's own box and
//! cannot close round. Any other neighbour (a cylinder or a widening cone, which run on
//! without end; a sphere, owed), a cone with more loops than one, or a circle that is not a
//! parallel of its cone: `None`, as before.
//!
//! **Not a lens.** A NURBS or procedural neighbour: `None`, for the extended-surface rebuild.
//!
//! **Two planes** (PF9090). They meet in one line and both junctions lie on it, so that line
//! from the one to the other closes the gap, whether they grow or shrink ([`mated`]): a post
//! on the edge of the face it stands on, or hanging over it, its underside deleted with it.
//!
//! **Mated across** (row PF7686). Spokes on two curves, or on a curve with no period (a bore
//! breaking out of a torus: their section is traced, each spoke on its own piece of it), where
//! the lens is concave to the one neighbour and convex to the other ([`half_hollow`]): the one
//! grows over the gap and the other shrinks, which the extended rebuild cannot do, its rings
//! holding only what lies outside a face. Any other such lens is that rebuild's. The neighbours
//! are mated by their own section from the one junction to the other
//! ([`mated`], the pin's `OffsetExecutive::eliminate_empty_lenses`). Spoke, new edge and spoke
//! are then one smooth section, and are joined into one edge at the junctions
//! ([`Plan::smooth`]): nothing but the edge itself says where a vertex inside it stands, so an
//! offset of the body after it could put one past the section's own ends.
//!
//! **Not built.** More than one vertex inside the runs: [`DeleteUnsupported::NeighbourCount`]
//! with a count of two, as before.

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, CurveError, Line};
use scx_num::budget::Exhausted;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::invert::Inversion;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_ssi::analytic::Contact;
use scx_surface::{Cone, Surface};
use std::collections::{BTreeMap, BTreeSet};

use super::ball_gap::{self, Closed};
use super::{
    Cut, DeleteUnsupported, Ins, NewEdge, Plan, Run, arc_near, bound_use, collapse_reach,
    edge_middle, extend, face_curves, gap_edge, grown_reach, growth, nth, on_axis, piece_through,
    placed, shared_ok, spoke_growth,
};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{NewCurve, Work, absent, is_analytic};

/// Plans the closure of a two-run cycle (module docs); `None` where it is not a lens whose
/// two spokes lie on one closed curve.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    given: (&BTreeMap<FaceId, Length>, bool),
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let [r0, r1] = runs else { return Ok(None) };
    if r0.face == r1.face {
        return Err(DeleteUnsupported::RepeatedNeighbour { face: r0.face }.into());
    }
    // A ball's gap beside another flat, its seam or a pole in it.
    match ball_gap::close(work, faces, runs, given.0, plan)? {
        Closed::Patch(patch) => return Ok(Some(patch)),
        Closed::Tie => return Ok(None),
        Closed::Other => {}
    }
    for r in runs {
        let s = body
            .face(r.face)
            .ok_or_else(|| absent(r.face.into()))?
            .surface();
        // A NURBS or procedural neighbour is not a lens's: the pin's extended-surface rebuild
        // takes the cycle ([`super::extended`], a face round its whole turn among others,
        // PF1239).
        if matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
            return Ok(None);
        }
        if !is_analytic(s) {
            return Err(DeleteUnsupported::Surface { face: r.face }.into());
        }
    }
    // At most one vertex inside a run: where a neighbour's own seam meets the gap. A vertex
    // whose every edge borders a deleted face (a deleted face's own seam ending on the run,
    // PF1764's pocket wall) goes with the gap and holds nothing.
    let mut inner = Vec::new();
    for r in runs {
        for b in r.bounds.iter().skip(1) {
            let vx = body.vertex(b.from).ok_or_else(|| absent(b.from.into()))?;
            if vx
                .edges()
                .any(|e| !e.fins().any(|f| gone.contains(&f.face)))
            {
                inner.push((r.face, b.from));
            }
        }
    }
    if inner.len() > 1 {
        return Ok(None);
    }
    // The spoke at each junction: one edge off the gap, between the two neighbours.
    let mut spokes = Vec::with_capacity(2);
    for v in [r0.junction, r1.junction] {
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let off: Vec<_> = vx
            .edges()
            .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
            .map(scx_brep::Edge::id)
            .collect();
        let [s] = off[..] else { return Ok(None) };
        let fins = work.fins(s)?;
        if !(fins == [r0.face, r1.face] || fins == [r1.face, r0.face])
            || !shared_ok(body, plan, s, v)?
        {
            return Ok(None);
        }
        spokes.push((s, v));
    }
    let [(sa, ja), (sb, jb)] = spokes[..] else {
        return Ok(None);
    };
    let shape = |e| -> Result<_, LocalError> {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(None);
        };
        Ok(Some((curve, *interval, edge.start().id(), edge.end().id())))
    };
    let Some((curve, old, start, end)) = shape(sa)? else {
        return Ok(None);
    };
    let period = curve.domain().period();
    if inner.is_empty() {
        let one = match shape(sb)? {
            Some((other, ..)) => other == curve,
            None => return Ok(None),
        };
        if period.is_none() || !one {
            // Two planes have one line in common, both junctions on it, so nothing else can close
            // the gap. Other neighbours that both grow over it are the extended rebuild's.
            if !two_planes(work, runs) && !half_hollow(work, runs)? {
                return Ok(None);
            }
            return mated(work, faces, runs, [sa, sb], given.0, plan);
        }
    }
    let Some(per) = period else {
        return Ok(None);
    };
    if let [(face, v)] = inner[..] {
        return across_seam(
            work,
            faces,
            runs,
            (face, v),
            [(sa, ja), (sb, jb)],
            given,
            plan,
        );
    }
    // One spoke at both junctions: round the whole turn, or not a lens.
    if sa == sb {
        return whole_turn(
            work,
            faces,
            runs,
            (sa, curve, old, [start, end]),
            given,
            plan,
        );
    }
    // The first runs on along the curve to the second's junction, and merges into it.
    // The far junction's foot taken within a period of the near end, beyond it.
    let p = body.vertex(jb).ok_or_else(|| absent(jb.into()))?.point();
    let t = work.foot_on(curve, p)?.foot().at;
    let new = if ja == start {
        let t = t - ((t - old.min()) / per).ceil() * per;
        Extent1d::new(t, old.max())
    } else if ja == end {
        let t = t + ((old.max() - t) / per).ceil() * per;
        Extent1d::new(old.min(), t)
    } else {
        None
    }
    .ok_or(LocalDefect::Boundary)?;
    if new.max() - new.min() >= per {
        return Ok(None);
    }
    let mut patch: Option<Extent3d> = None;
    let mut grown = Vec::new();
    for (lo, hi, part) in growth(work, curve, new, old)? {
        patch = Some(patch.map_or(part, |p| p.union(part)));
        grown.push((sa, curve.clone(), lo, hi));
    }
    let patch = patch.ok_or(LocalDefect::NoBox)?;
    collapse_reach(work, faces, runs, &grown, &[], given.0)?;
    // Both arcs bound the gap, even though only one runs on.
    // Let the normal heal join them at the surviving junction.
    // A seam and a whole turn have their own closures above.
    if matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
        plan.open.insert(sb);
    }
    plan.merges.insert(ja, jb);
    plan.spokes.insert(sa, (curve.clone(), new));
    take_runs(runs, plan);
    Ok(Some(patch))
}

/// Plans a lens whose one spoke `s` (its curve, interval and ends) stands at both junctions,
/// no seam inside a run, round the whole turn (module docs); `None` where a neighbour does
/// not close so.
fn whole_turn(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    (s, curve, old, [start, end]): (EdgeId, &Curve, Extent1d, [VertexId; 2]),
    given: (&BTreeMap<FaceId, Length>, bool),
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let Curve::Circle(circle) = curve else {
        return Ok(None);
    };
    let Some(per) = curve.domain().period() else {
        return Ok(None);
    };
    // The merged vertex, where the whole circle starts and ends, and the ruling through it.
    let at = body
        .vertex(start)
        .ok_or_else(|| absent(start.into()))?
        .point();
    let mut cones: Vec<(usize, Cone)> = Vec::new();
    for (i, r) in runs.iter().enumerate() {
        let face = body.face(r.face).ok_or_else(|| absent(r.face.into()))?;
        let first = nth(&r.bounds, 0)?;
        let lp = face
            .record()
            .loops
            .get(first.lp)
            .ok_or(LocalDefect::Boundary)?;
        // The loop is the run and the spoke alone.
        if r.bounds.iter().any(|b| b.lp != first.lp)
            || lp.uses.len() != r.bounds.len() + 1
            || !lp.uses.iter().any(|u| u.edge == s)
        {
            return Ok(None);
        }
        match face.surface() {
            Surface::Plane(_) => {}
            // A parallel of the cone (centred on its axis, square to it), the face on the
            // apex's side of it: read at the middle of the run's first edge.
            Surface::Cone(k)
                if face.record().loops.len() == 1
                    && on_axis(k.frame(), circle.frame()).is_some() =>
            {
                let e = bound_use(body, first)?.edge;
                let EdgeShape::Curve { curve: c, interval } = &body
                    .edge(e)
                    .ok_or_else(|| absent(e.into()))?
                    .geometry()
                    .shape
                else {
                    return Ok(None);
                };
                let mid = c.point(0.5 * (interval.min() + interval.max()));
                let (o, z) = (k.frame().origin(), k.frame().z().as_vec());
                let height = |p: Point3| (p - o).dot(z);
                let rim = height(at);
                if (height(mid) - rim) * (height(k.pole().point) - rim) <= 0.0 {
                    return Ok(None);
                }
                cones.push((i, *k));
            }
            _ => return Ok(None),
        }
    }
    // The circle from its start round its whole period, back to it.
    let new = Extent1d::new(old.min(), old.min() + per).ok_or(LocalDefect::Boundary)?;
    let mut patch: Option<Extent3d> = None;
    let mut grown = Vec::new();
    for (lo, hi, part) in growth(work, curve, new, old)? {
        patch = Some(patch.map_or(part, |p| p.union(part)));
        grown.push((curve.clone(), lo, hi));
    }
    let mut patch = patch.ok_or(LocalDefect::NoBox)?;
    // Each cone's ruling from the circle to its apex, and the band it closes: the cone over
    // its whole turn from the circle's parallel to the apex.
    let mut rulings: Vec<(usize, Curve, Point3)> = Vec::with_capacity(cones.len());
    for (i, k) in &cones {
        let foot = k.invert(at, None).foot().at;
        let apex = k.pole();
        let line = Line::through(k.point(foot), apex.point)?;
        let band = Extent2d::from_corners(
            Point2::new(0.0, foot.y.min(apex.v)),
            Point2::new(1.0, foot.y.max(apex.v)),
        )
        .ok_or(LocalDefect::NoBox)?;
        let reach = work
            .held
            .surface(&Surface::Cone(*k), band)
            .ok_or(LocalDefect::NoBox)?;
        patch = patch.union(reach);
        rulings.push((*i, Curve::Line(line), apex.point));
    }
    // A neighbour given a reach grows from its old boundary to the circle's new arc and, a
    // cone, to its apex along the ruling.
    if runs.iter().any(|r| given.0.contains_key(&r.face)) {
        let mut each = Vec::with_capacity(runs.len());
        for (i, r) in runs.iter().enumerate() {
            let mut pieces = grown.clone();
            for (_, line, _) in rulings.iter().filter(|(j, ..)| *j == i) {
                pieces.push((line.clone(), 0.0, 1.0));
            }
            each.push((r.face, face_curves(body, r.face)?, pieces));
        }
        grown_reach(work, faces, &each, given.0)?;
    }
    plan.merges.insert(end, start);
    plan.spokes.insert(s, (curve.clone(), new));
    take_runs(runs, plan);
    // The new seam in each cone's loop where its run stood: up the ruling, the apex, back.
    for (i, line, apex) in rulings {
        let r = nth(runs, i)?;
        let b = nth(&r.bounds, 0)?;
        let idx = plan.edges.len();
        let ivl = Extent1d::new(0.0, 1.0).ok_or(LocalDefect::Boundary)?;
        plan.edges.push((line, ivl, [start; 2]));
        plan.fresh.push((apex, vec![(idx, 1)]));
        let pole = plan.poles.len();
        plan.poles.push((idx, 1));
        plan.edits
            .entry((r.face, b.lp))
            .or_default()
            .new
            .entry(b.pos)
            .or_default()
            .extend([
                (Ins::New(idx), Sense::Forward),
                (Ins::Pole(pole), Sense::Forward),
                (Ins::New(idx), Sense::Reversed),
            ]);
    }
    Ok(Some(patch))
}

/// Whether both neighbours are planes (a post on the edge of the face it stands on, the wall
/// below it the other neighbour).
fn two_planes(work: &Work<'_, '_>, runs: &[Run]) -> bool {
    runs.iter().all(|r| {
        work.body
            .face(r.face)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    })
}

/// Whether one of the two runs is proved concave and the other convex, each edge along its whole
/// length: the neighbour of the one grows over the gap and the other's shrinks.
fn half_hollow(work: &mut Work<'_, '_>, runs: &[Run]) -> Result<bool, LocalError> {
    let body = work.body;
    let mut found = Vec::with_capacity(2);
    for r in runs {
        let mut along = None;
        for b in &r.bounds {
            let e = bound_use(body, b)?.edge;
            let turn = match convex_along(body, e, EFF_ZERO_RAD, work.budget, work.stop) {
                Ok(turn @ (ConvexAlong::Convex | ConvexAlong::Concave)) => turn,
                Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
                Err(BodyqError::Exhausted { limit }) => {
                    return Err(CurveError::Exhausted(Exhausted { limit }).into());
                }
                // Another turn, or one not shown.
                _ => return Ok(false),
            };
            if along.replace(turn).is_some_and(|was| was != turn) {
                return Ok(false);
            }
        }
        found.push(along);
    }
    Ok(matches!(
        found[..],
        [Some(ConvexAlong::Convex), Some(ConvexAlong::Concave)]
            | [Some(ConvexAlong::Concave), Some(ConvexAlong::Convex)]
    ))
}

/// Plans a lens whose spokes `spokes` lie on no one periodic curve: the neighbours mated by
/// their section from junction to junction across the lens (module docs, **Mated across**);
/// `None` where they touch rather than cross, or no piece of the section joins the junctions
/// off the spokes.
fn mated(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    spokes: [EdgeId; 2],
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let [r0, r1] = runs else { return Ok(None) };
    // One edge takes each run's place, so each run lies on one loop.
    if runs.iter().any(|r| {
        r.bounds
            .iter()
            .any(|b| Some(b.lp) != r.bounds.first().map(|x| x.lp))
    }) {
        return Ok(None);
    }
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    // The first run goes from the second's junction to its own.
    let ends = [r1.junction, r0.junction];
    let (from, to) = (point(ends[0])?, point(ends[1])?);
    let corners = work.work_box(&BTreeSet::new())?;
    let NewCurve::Pieces(pieces, _) =
        work.section(gap_edge(body, r0)?, r0.face, r1.face, &corners)?
    else {
        return Ok(None);
    };
    let Some(pc) = piece_through(work, &pieces, &[(from, tol), (to, tol)])? else {
        return Ok(None);
    };
    if pc.contact == Contact::Tangent {
        return Ok(None);
    }
    let near = [
        edge_middle(body, gap_edge(body, r0)?)?,
        edge_middle(body, gap_edge(body, r1)?)?,
    ];
    let Some((curve, ivl)) = arc_near(work, &pc.curve, from, to, &near)? else {
        return Ok(None);
    };
    // Across the lens, not back over a spoke.
    let mid = curve.point(ivl.mid());
    for s in spokes {
        let edge = body.edge(s).ok_or_else(|| absent(s.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(None);
        };
        let foot = work.foot_within(curve, mid, Some(interval))?;
        if matches!(foot, Inversion::Inside(_)) && foot.foot().distance <= tol {
            return Ok(None);
        }
    }
    let edge = NewEdge {
        curve,
        cuts: vec![Cut {
            ivl,
            ends,
            at: [0, 0],
        }],
        runs: [0, 1],
    };
    let edges = [edge];
    collapse_reach(work, faces, runs, &[], &edges, reach)?;
    // One spoke at both junctions closes on itself, and a closed edge keeps one vertex.
    plan.smooth.insert(r0.junction);
    if spokes[0] != spokes[1] {
        plan.smooth.insert(r1.junction);
    }
    take_runs(runs, plan);
    let [edge] = edges;
    Ok(Some(edge.write(work.held, runs, plan)?))
}

/// Takes the runs' bounds out of their faces' loops.
fn take_runs(runs: &[Run], plan: &mut Plan) {
    for r in runs {
        plan.touched.insert(r.face);
        for b in &r.bounds {
            plan.edits
                .entry((r.face, b.lp))
                .or_default()
                .out
                .insert(b.pos);
        }
    }
}

/// A lens across `seam.0`'s own seam, which meets the gap at vertex `seam.1` inside its run
/// (module docs). The seam runs on along its curve to the other neighbour, where the spokes'
/// curves must pass; each spoke runs on from its junction to that point (one spoke at both
/// junctions, the long way round: its whole period ending there), and the junctions and the
/// seam's vertex merge at it.
fn across_seam(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    (face, v): (FaceId, VertexId),
    spokes: [(EdgeId, VertexId); 2],
    given: (&BTreeMap<FaceId, Length>, bool),
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
    let off: Vec<_> = vx
        .edges()
        .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
        .map(scx_brep::Edge::id)
        .collect();
    let [seam] = off[..] else { return Ok(None) };
    if work.fins(seam)? != [face, face] || !shared_ok(body, plan, seam, v)? {
        return Ok(None);
    }
    let curve_of =
        |e: EdgeId| -> Result<Option<(Curve, Extent1d, VertexId, VertexId)>, LocalError> {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                return Ok(None);
            };
            Ok(Some((
                curve.clone(),
                *interval,
                edge.start().id(),
                edge.end().id(),
            )))
        };
    let Some((line, ..)) = curve_of(seam)? else {
        return Ok(None);
    };
    let other = runs
        .iter()
        .map(|r| r.face)
        .find(|&f| f != face)
        .ok_or(LocalDefect::Boundary)?;
    let corners = work.work_box(&BTreeSet::new())?;
    let far = work.surface_of(other)?.clone();
    let Some(p) = work.hit(&line, &far, vx.point(), &corners)? else {
        return Ok(None);
    };
    // Each spoke's new interval, running on from its junction to `p`.
    let [(sa, ja), (sb, jb)] = spokes;
    let mut runs_on = Vec::with_capacity(2);
    for (s, j) in if sa == sb {
        vec![(sa, ja)]
    } else {
        vec![(sa, ja), (sb, jb)]
    } {
        let Some((curve, old, start, end)) = curve_of(s)? else {
            return Ok(None);
        };
        let Some(per) = curve.domain().period() else {
            return Ok(None);
        };
        let inv = work.foot_on(&curve, p)?;
        let (at, distance) = (inv.foot().at, inv.foot().distance);
        if distance > work.tol {
            return Ok(None);
        }
        let new = if sa == sb {
            // The turn ending at the seam's point, past the spoke's end, holding the old spoke.
            let end = at + ((old.max() - at) / per).ceil() * per;
            Extent1d::new(end - per, end).filter(|n| n.min() <= old.min())
        } else if j == start {
            Extent1d::new(at - ((at - old.min()) / per).ceil() * per, old.max())
        } else if j == end {
            Extent1d::new(old.min(), at + ((old.max() - at) / per).ceil() * per)
        } else {
            None
        };
        let Some(new) = new else { return Ok(None) };
        if new.max() - new.min() > per + work.tol {
            return Ok(None);
        }
        runs_on.push((s, curve, new, old));
    }
    let prior = placed(plan);
    let moved = BTreeMap::from([(v, p)]);
    let Some(extended) = extend(work, &[(seam, line)], &moved, &prior)? else {
        return Ok(None);
    };
    let mut patch: Option<Extent3d> = None;
    let mut grown = Vec::new();
    for (s, curve, new, old) in &runs_on {
        for (lo, hi, part) in growth(work, curve, *new, *old)? {
            patch = Some(patch.map_or(part, |q| q.union(part)));
            grown.push((*s, curve.clone(), lo, hi));
        }
    }
    let mut patch = patch.ok_or(LocalDefect::NoBox)?;
    for (e, (c, i)) in extended {
        if let Some(more) = spoke_growth(body, work.held, e, &c, i, None)? {
            patch = patch.union(more);
        }
        plan.spokes.insert(e, (c, i));
    }
    collapse_reach(work, faces, runs, &grown, &[], given.0)?;
    plan.merges.insert(ja, v);
    plan.merges.insert(jb, v);
    plan.points.insert(v, p);
    for (s, curve, new, _) in runs_on {
        plan.spokes.insert(s, (curve, new));
    }
    take_runs(runs, plan);
    Ok(Some(patch))
}
