// Written for solidcorex. Apache-2.0.
//! A flat on a taper that touches the rim at the taper's other end in one point.
//!
//! The flat's two edges on the wall meet at that point, where the end's own rim passes. The
//! point is the rim's and stays, and what the flat took off is closed at the end it crosses:
//!
//! - **One flat alone** ([`alone`]): the wall is one face, slit from the crossed end to the
//!   point. The crossed end's rim runs on over the gap, and the wall goes round whole again, so
//!   it takes a seam: the ruling from the point down to that rim.
//! - **Beside another flat** ([`beside`]): the other flat cuts the wall in two at the point. It
//!   and the crossed end run on to the corner the two make with the wall, the rim to the corner
//!   too, and the wall's two parts are one across the edge the flat left on one of them.
//!
//! (With another flat elsewhere the wall is in two parts and nothing meets the gap but them and
//! the end: [`super::fuse_tip`].) The pin extends the wall, the end and the other flat and keeps
//! the pieces on the gap (`ext_surface_rebuild`), which gives the same faces.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::across_seam::run_on;
use super::{
    Bound, Ins, Plan, Run, bound_use, extend, nth, placed, planned_reach, put_run, runs_of,
    shared_ok, straight,
};
use crate::error::LocalError;
use crate::replace::{Work, absent};

/// Plans the closure of cycle `c` where it is one of the two (module docs); `None` for any other.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    c: &[Bound],
    limits: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let [flat] = faces else { return Ok(None) };
    if !matches!(work.surface_of(*flat)?, Surface::Plane(_)) {
        return Ok(None);
    }
    let Some(runs) = runs_of(c) else {
        return Ok(None);
    };
    match &runs[..] {
        [a, b] => {
            for (wall, end) in [(a, b), (b, a)] {
                if let Some(patch) = alone(work, faces, (wall, end), limits, plan)? {
                    return Ok(Some(patch));
                }
            }
            Ok(None)
        }
        [_, _, _, _] => beside(work, faces, &runs, limits, plan),
        _ => Ok(None),
    }
}

/// The edges at `v` on none of `gone`.
fn kept_edges(
    work: &Work<'_, '_>,
    v: VertexId,
    gone: &[FaceId],
) -> Result<Vec<EdgeId>, LocalError> {
    let vx = work.body.vertex(v).ok_or_else(|| absent(v.into()))?;
    Ok(vx
        .edges()
        .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
        .map(scx_brep::Edge::id)
        .collect())
}

fn is_circle(work: &Work<'_, '_>, e: EdgeId) -> bool {
    work.body.edge(e).is_some_and(|e| {
        matches!(
            e.shape(),
            scx_brep::EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            }
        )
    })
}

/// The rim's edges at the point `tip`, and the plane end they bound with `wall`'s faces: every
/// edge there but the flat's, each a circle. `None` for anything else.
fn rim_at(
    work: &Work<'_, '_>,
    tip: VertexId,
    faces: &[FaceId],
    wall: [FaceId; 2],
) -> Result<Option<(Vec<EdgeId>, FaceId)>, LocalError> {
    let rim = kept_edges(work, tip, faces)?;
    let mut end = None;
    for &e in &rim {
        let fins = work.fins(e)?;
        let other = match fins {
            [a, b] if wall.contains(&a) && !wall.contains(&b) => b,
            [a, b] if wall.contains(&b) && !wall.contains(&a) => a,
            _ => return Ok(None),
        };
        if !is_circle(work, e) || end.replace(other).is_some_and(|x| x != other) {
            return Ok(None);
        }
    }
    let Some(end) = end else { return Ok(None) };
    Ok(matches!(work.surface_of(end)?, Surface::Plane(_)).then_some((rim, end)))
}

/// The one edge at `v` off the gap, where it lies between `a` and `b` and no other closure has
/// moved it.
fn spoke(
    work: &Work<'_, '_>,
    (v, faces): (VertexId, &[FaceId]),
    (a, b): (FaceId, FaceId),
    plan: &Plan,
) -> Result<Option<(EdgeId, Curve)>, LocalError> {
    let [e] = kept_edges(work, v, faces)?[..] else {
        return Ok(None);
    };
    let fins = work.fins(e)?;
    if (fins != [a, b] && fins != [b, a]) || !shared_ok(work.body, plan, e, v)? {
        return Ok(None);
    }
    let edge = work.body.edge(e).ok_or_else(|| absent(e.into()))?;
    Ok(match edge.shape() {
        scx_brep::EdgeShape::Curve { curve, .. } => Some((e, curve.clone())),
        scx_brep::EdgeShape::Collapsed => None,
    })
}

/// The arc `over` of `curve` in two at `foot`, a parameter of the closed curve at any turn: the
/// foot within the arc, and the parts below and above it. `None` where the foot is off the arc or
/// no farther than `tol` from one of its ends: a part that short is no edge, and the vertex there
/// is the end's already.
fn parted(curve: &Curve, over: Extent1d, foot: f64, tol: f64) -> Option<(f64, [Extent1d; 2])> {
    let turn = curve.domain().period()?;
    let foot = over.min() + (foot - over.min()).rem_euclid(turn);
    // Strictly inside: an interval may have its two ends the same.
    if !(over.min() < foot && foot < over.max()) {
        return None;
    }
    let q = curve.point(foot);
    if [over.min(), over.max()]
        .iter()
        .any(|&t| curve.point(t).distance(q) <= tol)
    {
        return None;
    }
    let parts = [
        Extent1d::new(over.min(), foot)?,
        Extent1d::new(foot, over.max())?,
    ];
    Some((foot, parts))
}

/// One flat alone (module docs): the wall's run from the end's rim up to the point and down.
fn alone(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    (wall, end): (&Run, &Run),
    limits: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    if !matches!(work.surface_of(wall.face)?, Surface::Cone(_))
        || !matches!(work.surface_of(end.face)?, Surface::Plane(_))
    {
        return Ok(None);
    }
    // The point: the one place inside the wall's run something else meets.
    let mut tip = None;
    for (i, b) in wall.bounds.iter().enumerate().skip(1) {
        if !kept_edges(work, b.from, faces)?.is_empty() && tip.replace(i).is_some() {
            return Ok(None);
        }
    }
    let Some(at) = tip else { return Ok(None) };
    let tip = nth(&wall.bounds, at)?.from;
    let Some((rim, top)) = rim_at(work, tip, faces, [wall.face; 2])? else {
        return Ok(None);
    };
    let (from, to) = (nth(&wall.bounds, 0)?.from, wall.junction);
    let (Some((s, curve)), Some((r, _))) = (
        spoke(work, (from, faces), (wall.face, end.face), plan)?,
        spoke(work, (to, faces), (wall.face, end.face), plan)?,
    ) else {
        return Ok(None);
    };
    let prior = placed(plan);
    if top == end.face
        || !matches!(curve, Curve::Circle(_))
        || [from, to, tip].iter().any(|v| prior.contains_key(v))
    {
        return Ok(None);
    }
    let Some((curve, over, ends, sense)) = straight(work, s, &curve, from, to)? else {
        return Ok(None);
    };
    // The ruling through the point meets the rim at its nearest point to it: the rim is a circle
    // about the cone's axis, as the plane end square to the axis cuts it, so the nearest point
    // stands at the point's own azimuth.
    let p = body.vertex(tip).ok_or_else(|| absent(tip.into()))?.point();
    let foot = work.foot_on(&curve, p)?.foot().at;
    let Some((foot, [low, high])) = parted(&curve, over, foot, work.tol) else {
        return Ok(None);
    };
    let q = curve.point(foot);
    let ruling = Curve::Line(Line::through(q, p)?);
    let long = work.foot_on(&ruling, p)?.foot().at;
    let Some(up) = Extent1d::new(0.0, long) else {
        return Ok(None);
    };
    // The rim's two parts, the first from the curve's lower end, both ending at the new point;
    // then the ruling from it.
    let idx = plan.edges.len();
    let [v0, v1] = ends;
    let made = [idx, idx + 1, idx + 2];
    let mut patch = work
        .held
        .hull([p])
        .ok_or(crate::error::LocalDefect::NoBox)?;
    for (c, i, ends) in [
        (curve.clone(), low, [v0, v0]),
        (curve, high, [v1, v1]),
        (ruling, up, [tip, tip]),
    ] {
        patch = patch.union(work.held.curve(&c, i.min(), i.max())?);
        plan.edges.push((c, i, ends));
    }
    plan.fresh
        .push((q, vec![(idx, 1), (idx + 1, 0), (idx + 2, 0)]));
    let grown = [
        (vec![wall.face], made.to_vec()),
        (vec![end.face], vec![idx, idx + 1]),
    ];
    planned_reach(work, faces, (&grown, &BTreeSet::new()), limits, plan)?;
    // Along the wall's run, from `from`: to the new point, up; and down, to `to`.
    let ([a, b], back) = match sense {
        Sense::Forward => ([idx, idx + 1], sense.reversed()),
        Sense::Reversed => ([idx + 1, idx], sense.reversed()),
    };
    let ruling = idx + 2;
    let ed = plan
        .edits
        .entry((wall.face, nth(&wall.bounds, 0)?.lp))
        .or_default();
    ed.out.extend(wall.bounds.iter().map(|x| x.pos));
    ed.new
        .entry(nth(&wall.bounds, 0)?.pos)
        .or_default()
        .extend([(Ins::New(a), sense), (Ins::New(ruling), Sense::Forward)]);
    ed.new
        .entry(nth(&wall.bounds, at)?.pos)
        .or_default()
        .extend([(Ins::New(ruling), Sense::Reversed), (Ins::New(b), sense)]);
    plan.touched.insert(wall.face);
    put_run(plan, end, vec![(Ins::New(b), back), (Ins::New(a), back)])?;
    plan.open.extend(rim);
    plan.open.extend([s, r]);
    plan.ridges.insert(top);
    Ok(Some(patch))
}

/// Beside another flat (module docs): the wall's two parts, then the crossed end and the other
/// flat, in either order.
fn beside(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    limits: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let mut found = None;
    for i in 0..4 {
        let (a, b) = (nth(runs, i)?, nth(runs, (i + 1) % 4)?);
        if a.face != b.face
            && matches!(work.surface_of(a.face)?, Surface::Cone(_))
            && work.surface_of(a.face)? == work.surface_of(b.face)?
        {
            if found.is_some() {
                return Ok(None);
            }
            found = Some((a, b, nth(runs, (i + 2) % 4)?, nth(runs, (i + 3) % 4)?));
        }
    }
    let Some((a, b, x, y)) = found else {
        return Ok(None);
    };
    for r in [x, y] {
        if !matches!(work.surface_of(r.face)?, Surface::Plane(_)) {
            return Ok(None);
        }
    }
    if x.face == y.face {
        return Ok(None);
    }
    for r in runs {
        for w in r.bounds.iter().skip(1) {
            if !kept_edges(work, w.from, faces)?.is_empty() {
                return Ok(None);
            }
        }
    }
    let Some((rim, top)) = rim_at(work, a.junction, faces, [a.face, b.face])? else {
        return Ok(None);
    };
    // The part whose other side is the crossed end, met along its rim: before the point (its
    // run comes from the end) or after it.
    let (Some(sa), Some(sb), Some(sc)) = (
        spoke(work, (y.junction, faces), (a.face, y.face), plan)?,
        spoke(work, (b.junction, faces), (b.face, x.face), plan)?,
        spoke(work, (x.junction, faces), (x.face, y.face), plan)?,
    ) else {
        return Ok(None);
    };
    let before = matches!(sa.1, Curve::Circle(_));
    let ((near, far), (end, other), (sn, sf), (jn, jf)) = if before {
        ((a, b), (y, x), (sa, sb), (y.junction, b.junction))
    } else if matches!(sb.1, Curve::Circle(_)) {
        ((b, a), (x, y), (sb, sa), (b.junction, y.junction))
    } else {
        return Ok(None);
    };
    let prior = placed(plan);
    if top == end.face
        || top == other.face
        || runs.iter().any(|r| prior.contains_key(&r.junction))
        || [&sn, &sf, &sc]
            .iter()
            .any(|s| plan.spokes.contains_key(&s.0))
    {
        return Ok(None);
    }
    // The corner: the edge between the end and the other flat run on to the wall.
    let wall = work.surface_of(near.face)?.clone();
    let jc = x.junction;
    let old = body.vertex(jc).ok_or_else(|| absent(jc.into()))?.point();
    let corners = work.work_box(&BTreeSet::new())?;
    let Some(p) = work.hit(&sc.1, &wall, old, &corners)? else {
        return Ok(None);
    };
    if work.foot_on(&sf.1, p)?.foot().distance > work.tol {
        return Ok(None);
    }
    let Some(on) = run_on(work, sn.0, jn, (Some(jc), p))? else {
        return Ok(None);
    };
    let moved: BTreeMap<VertexId, Point3> = [(jf, p), (jc, p)].into();
    let Some(spokes) = extend(work, &[sf.clone(), sc.clone()], &moved, &prior)? else {
        return Ok(None);
    };
    let mut patch = work.held.curve(&on.curve, on.ivl.min(), on.ivl.max())?;
    for (c, i) in spokes.values() {
        patch = patch.union(work.held.curve(c, i.min(), i.max())?);
    }
    let idx = plan.edges.len();
    let there = on.sense;
    plan.edges.push(on.edge());
    plan.merges.insert(jf, jc);
    plan.points.insert(jc, p);
    let moving: BTreeSet<EdgeId> = spokes.keys().copied().collect();
    plan.spokes.extend(spokes);
    let grown = [
        (vec![near.face, far.face], vec![idx]),
        (vec![end.face], vec![idx]),
        (vec![other.face], Vec::new()),
    ];
    planned_reach(work, faces, (&grown, &moving), limits, plan)?;
    // The far part takes the near one's edges the other way, and the rim's run on to the corner.
    let mut back = Vec::with_capacity(near.bounds.len() + 1);
    for w in near.bounds.iter().rev() {
        let u = bound_use(body, w)?;
        back.push((Ins::Old(u.edge), u.sense.reversed()));
        plan.kept.insert(u.edge);
    }
    let run = |sense| (Ins::New(idx), sense);
    if before {
        back.push(run(there));
        put_run(plan, end, vec![run(there.reversed())])?;
    } else {
        back.insert(0, run(there.reversed()));
        put_run(plan, end, vec![run(there)])?;
    }
    put_run(plan, far, back)?;
    put_run(plan, other, Vec::new())?;
    plan.touched.insert(near.face);
    plan.open.extend([sn.0, sf.0, sc.0]);
    plan.open.extend(rim);
    plan.ridges.insert(top);
    plan.fuse.push((near.face, far.face));
    Ok(Some(patch))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use scx_curve::Circle;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;

    use super::*;

    /// A foot on an end of the arc, the last step inside it, and nearer it than the tolerance part
    /// nothing; past the tolerance and in the middle there are two parts, each longer than it. The
    /// same on the circle turned over, where the arc runs the other way.
    #[test]
    fn an_arc_is_parted_only_well_inside_its_ends() {
        const TOL: f64 = 1e-5;
        const R: f64 = 11.0;
        for (z, [lo, hi]) in [(Vec3::Z, [0.4, 1.3]), (-Vec3::Z, [-1.3, -0.4])] {
            let f = Frame::new(Point3::ORIGIN, z, Vec3::X).unwrap();
            let c = Curve::Circle(Circle::new(f, Length::from_mm(R), Sense::Forward).unwrap());
            let turn = c.domain().period().unwrap();
            let over = Extent1d::new(lo, hi).unwrap();
            let at = |t: f64| parted(&c, over, t, TOL);
            for t in [
                lo,
                hi,
                lo.next_up(),
                hi.next_down(),
                lo.next_down(),
                hi.next_up(),
            ] {
                assert_eq!(at(t), None, "{t}");
                assert_eq!(at(t + turn), None, "{t} a turn on");
            }
            let near = 0.9 * TOL / R;
            assert_eq!((at(lo + near), at(hi - near)), (None, None));
            assert_eq!((at(lo - 0.1), at(hi + 0.1)), (None, None));
            for t in [lo + 1.1 * TOL / R, 0.5 * (lo + hi), hi - 1.1 * TOL / R] {
                for t in [t, t - turn] {
                    let (foot, [low, high]) = at(t).unwrap();
                    assert_eq!((low.min(), low.max()), (lo, foot));
                    assert_eq!((high.min(), high.max()), (foot, hi));
                    assert!(low.length() * R > TOL && high.length() * R > TOL);
                }
            }
        }
    }
}
