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
//! **Not a lens.** A NURBS or procedural neighbour: `None`, for the extended-surface rebuild.
//!
//! **Not built.** One spoke at both junctions without a seam inside a run, more than one
//! vertex inside the runs, spokes on two curves or on a curve with no period:
//! [`DeleteUnsupported::NeighbourCount`] with a count of two, as before. The pin then mates
//! the neighbours by their section across the lens; that is owed.

use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use std::collections::{BTreeMap, BTreeSet};

use super::{
    DeleteUnsupported, Plan, Run, collapse_reach, extend, growth, placed, shared_ok, spoke_growth,
};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{Work, absent, is_analytic};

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
    for r in runs {
        let s = body
            .face(r.face)
            .ok_or_else(|| absent(r.face.into()))?
            .surface();
        // A NURBS or procedural neighbour is not a lens's: the pin's extended-surface rebuild
        // takes the cycle ([`super::extended`], a face round its whole turn among others,
        // PF1239).
        if matches!(
            s,
            scx_surface::Surface::Nurbs(_) | scx_surface::Surface::Procedural(_)
        ) {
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
    let Some(per) = curve.domain().period() else {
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
    // The first runs on along the curve to the second's junction, and merges into it.
    if sa == sb {
        return Ok(None);
    }
    let Some((other, ..)) = shape(sb)? else {
        return Ok(None);
    };
    if other != curve {
        return Ok(None);
    }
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
    plan.merges.insert(ja, jb);
    plan.spokes.insert(sa, (curve.clone(), new));
    take_runs(runs, plan);
    Ok(Some(patch))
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
        if let Some(more) = spoke_growth(body, work.held, e, &c, i)? {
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
