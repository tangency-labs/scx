// Written for solidcorex. Apache-2.0.
//! The dome or the tip of a pin deleted: the pin ends flat where the deleted faces met it
//! (the pin's `heal_by_flat_cap` over `solidcore-local/src/flat_cap.rs`, row `PF14092`).
//!
//! A cylinder runs on without end past the dome on it, so the neighbours close nothing. Where the
//! deleted faces stand on one closed rim in a plane, they are cut off there: the rim keeps its edges
//! and takes a flat face ([`Rebuild::PlanarCap`]). Asked only once the neighbours are refused, as the
//! pin asks: a cone that narrows still runs on to its point, and a flat rim round the dome still
//! covers it.
//!
//! Not cut off, each keeping the refusal it had:
//!
//! - a deleted face in the rim's plane: the flat top of a pin would come back as it was;
//! - a kept face beside the rim in that plane, which the flat would only run on;
//! - deleted faces on both sides of the plane;
//! - a hollow: the round end of a blind hole. The flat would fill it and not cut anything off.
//!
//! Where the faces lie is read at their corners and at a few points inside
//! ([`FaceRecord::inner_uvs_by`](scx_brep::FaceRecord::inner_uvs_by)); the pin reads the corners and one point. That says which picks
//! the rule is for. It is no part of the closed body, whose flat lies in a plane proved to hold the
//! rim and is kept clear of the other faces by the gate every cap passes.
//!
//! The pin cuts with a box over the rim, so it refuses where the deleted faces reach more than a
//! hundredth of the rim past it. Nothing is cut here, so a ball wider than its pin goes too. And it
//! takes one rim; here each of several picked domes has its own.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::CurveError;
use scx_curve::plane_of::{PlaneOf, plane_of};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::vector3d::Vec3;

use super::{
    Bound, DeleteUnsupported, Deleted, Distances, Facing, Rebuild, bound_use, bounds, counted,
    cycles, delete_facing, face_points, gap_face, nth, pieces, planning, underside,
};
use crate::error::{LocalCause, LocalError, LocalRefusal};
use crate::replace::absent;

/// One closed rim some of the picks stand on, and the way from it to them.
struct Rim {
    /// An edge of it.
    edge: EdgeId,
    /// The deleted faces that stand on it.
    on: Vec<FaceId>,
    /// The unit normal of its plane toward them.
    toward: Vec3,
}

/// `body` less `faces`, whose deletion was `refused`: where what is refused is a dome or a tip that
/// stands on one closed rim in a plane, it is cut off there and the rim takes a flat face (module
/// docs). Of several groups of picks that meet nowhere, each is closed by its neighbours where they
/// close it and cut off flat where they don't.
///
/// For a person's picks, after every other closure: an operation built on a deletion reads its
/// refusal instead. The result owes [`Owed::PinRetry`], as the pin asks this after its own refusal.
///
/// # Errors
///
/// `refused` itself where no such rim is there or the flat does not fit;
/// [`LocalError::Stopped`], a spent budget or a defect of this closure as it is.
pub fn delete_cut_flat(
    body: &Brep,
    faces: &[FaceId],
    refused: LocalError,
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    let of_the_gap = match &refused {
        // an end of a chamfer that is not shown to close stays, whatever closure is found
        LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::BevelEndStays {
            ..
        })) => false,
        LocalError::Unsupported(LocalCause::Delete(_))
        | LocalError::Refused(LocalRefusal::Delete(_)) => true,
        _ => false,
    };
    if !of_the_gap {
        return Err(refused);
    }
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut budget = cx.budget();
    let found = match counted(&mut budget, cx, |b, stop| rims(body, &gone, b, stop)) {
        Ok(found) => found,
        Err(e) if e.refused() => return Err(refused),
        Err(e) => return Err(e),
    };
    let Some((mut found, groups)) = found else {
        return Err(refused);
    };
    let mark = cx.scratch.owed_mark();
    if groups > 1 {
        // `refused` tells of one group at the most, so each is asked on its own.
        // perf: one deletion more for each of them.
        let mut open = Vec::with_capacity(found.len());
        for rim in found {
            let tried = heal(body, &rim.on, &[], &mut budget, cx);
            cx.scratch.take_owed(mark);
            match tried {
                Ok(_) => {}
                Err(e) if e.refused() => open.push(rim),
                Err(e) => return Err(e),
            }
        }
        found = open;
    }
    if found.is_empty() {
        return Err(refused);
    }
    let caps: Vec<(EdgeId, Rebuild)> = (found.iter())
        .map(|r| (r.edge, Rebuild::PlanarCap))
        .collect();
    let mut done = match heal(body, faces, &caps, &mut budget, cx) {
        Ok(done) => done,
        Err(e) if e.refused() => {
            cx.scratch.take_owed(mark);
            return Err(refused);
        }
        Err(e) => return Err(e),
    };
    let cut = counted(&mut budget, cx, |b, stop| {
        cut_off(body, &done, &found, b, stop)
    })?;
    if !cut {
        cx.scratch.take_owed(mark);
        return Err(refused);
    }
    // retry: the pin's flat cap after its other heals refused (RD116)
    cx.scratch.owe(Owed::PinRetry, None);
    done.settle(cx.scratch, mark);
    Ok(done)
}

/// Whether the flat on every one of `rims` looks toward the faces that stood there, so that they were
/// cut off and no hollow was filled.
fn cut_off(
    body: &Brep,
    done: &Done<Deleted>,
    rims: &[Rim],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let kept = done.changes.edges.kept_index(|n| pay(budget, stop, n))?;
    for rim in rims {
        pay(budget, stop, 1)?;
        // where a seam of the deleted faces cut the rim, its pieces are one edge now
        let flat = (kept.of(rim.edge))
            .filter_map(|e| done.body.edge(e))
            .flat_map(|e| e.fins().map(|fin| fin.face).collect::<Vec<_>>())
            .find(|&f| body.face(f).is_none());
        let out = flat.and_then(|f| underside::outward(&done.body, f));
        if !out.is_some_and(|(_, n)| n.dot(rim.toward) > 0.0) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The deletion of `faces` with the rims of `caps` capped and every other closed by its neighbours.
fn heal(
    body: &Brep,
    faces: &[FaceId],
    caps: &[(EdgeId, Rebuild)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    let way = (Facing::Out, Distances::Shorter);
    let rebuild = (Rebuild::Extend, caps);
    cx.metered(budget, |cx| {
        delete_facing(body, faces, &BTreeMap::new(), true, rebuild, way, cx)
    })
    .map(|(done, _)| done)
}

/// The rims of `gone` that a flat may close, and how many groups joined by shared edges `gone` is in;
/// `None` for no such rim.
fn rims(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Vec<Rim>, usize)>, LocalError> {
    let res = body.resolution();
    let work = planning(
        body,
        (res, res.xsect().mm()),
        budget,
        stop,
        Distances::Shorter,
    );
    let group = pieces(body, gone)?;
    let mut by_group: BTreeMap<usize, Vec<Vec<Bound>>> = BTreeMap::new();
    for c in cycles(&bounds(&work, gone)?.0)? {
        let g = gap_face(body, gone, *nth(&c, 0)?)?;
        let p = *group.get(&g).ok_or_else(|| absent(g.into()))?;
        by_group.entry(p).or_default().push(c);
    }
    let mut found = Vec::new();
    for (p, cycles) in &by_group {
        let [c] = cycles.as_slice() else { continue };
        let on: Vec<FaceId> = (group.iter())
            .filter(|(_, q)| *q == p)
            .map(|(f, _)| *f)
            .collect();
        found.extend(rim(body, c, on, budget, stop)?);
    }
    Ok((!found.is_empty()).then_some((found, by_group.len())))
}

/// The rim `c` the deleted faces `on` stand on, where a flat may close it (module docs).
fn rim(
    body: &Brep,
    c: &[Bound],
    on: Vec<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Rim>, LocalError> {
    let mut curves = Vec::with_capacity(c.len());
    for b in c {
        pay(budget, stop, 1)?;
        let e = bound_use(body, b)?.edge;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        if let EdgeShape::Curve {
            curve, interval, ..
        } = edge.shape()
        {
            curves.push((curve, *interval));
        }
    }
    let Ok(Some(plane)) = plane_of(&curves, body.resolution().xsect().mm()) else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let beside: BTreeSet<FaceId> = c.iter().map(|b| b.face).collect();
    for f in beside {
        let (lo, hi) = heights(body, f, &plane, budget, stop)?;
        if lo >= -zone && hi <= zone {
            return Ok(None);
        }
    }
    let (mut above, mut below) = (false, false);
    for &f in &on {
        let (lo, hi) = heights(body, f, &plane, budget, stop)?;
        if lo >= -zone && hi <= zone {
            return Ok(None);
        }
        above |= hi > zone;
        below |= lo < -zone;
    }
    if above == below {
        return Ok(None);
    }
    let n = plane.normal.as_vec();
    Ok(Some(Rim {
        edge: bound_use(body, nth(c, 0)?)?.edge,
        on,
        toward: if above { n } else { -n },
    }))
}

/// The least and the greatest height over `plane` of the corners of face `f` and of a few points
/// inside it.
fn heights(
    body: &Brep,
    f: FaceId,
    plane: &PlaneOf,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    pay(budget, stop, 1 + face.uses().count())?;
    face.read_region_within(budget, stop)?;
    let inside = face.record().inner_uvs_by(|units| {
        stop.check().map_err(|_| LocalError::Stopped)?;
        budget.charge(units).map_err(CurveError::Exhausted)?;
        Ok::<(), LocalError>(())
    })?;
    let inside = inside.into_iter().map(|uv| face.surface().point(uv));
    let n = plane.normal.as_vec();
    Ok(face_points(body, f)?
        .into_iter()
        .chain(inside)
        .map(|p| (p - plane.origin).dot(n))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| {
            (lo.min(h), hi.max(h))
        }))
}

/// `units` of work, the stop read first.
fn pay(budget: &mut Budget, stop: &Stop, units: usize) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    budget.charge(units as u64).map_err(CurveError::Exhausted)?;
    Ok(())
}
