// Written for solidcorex. Apache-2.0.
//! Translate a spherical recess and the plane containing its lip together.

use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface, Vec3, end};
use scx_brep::{EdgeShape, FaceSide};

/// A lip which was wholly inside a supporting wall now crosses it.
/// The lip follows the two selected surfaces rigidly, so test its
/// actual arcs, not the full circle or the sphere's bounding box.
fn crossing(
    b: &Brep,
    cap: FaceId,
    ball: FaceId,
    v: Vec3,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<FaceId> {
    let zone = b.resolution().zone().mm();
    let mut walls = std::collections::BTreeSet::new();
    let mut arcs = Vec::new();
    for u in b.face(cap)?.uses() {
        tick()?;
        let e = u.edge();
        let next = e.fins().find(|f| f.face != cap)?.face;
        if next == ball {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            arcs.push((curve, *interval));
        } else {
            walls.insert(next);
        }
    }
    if arcs.is_empty() {
        return None;
    }
    let mut crossed = None;
    for wall in walls {
        tick()?;
        let (p, n) = crate::thin::outward_plane(b.face(wall)?)?;
        let by = v.dot(n);
        if by <= zone {
            continue;
        }
        let mut high = f64::NEG_INFINITY;
        let mut low = f64::INFINITY;
        for &(curve, span) in &arcs {
            tick()?;
            let (a, z) = scx_curve::circle_gap::distance_range(curve, span, p, n)?;
            high = high.max(z);
            low = low.min(a);
        }
        if high < -zone && high + by > zone && low + by < -zone && crossed.replace(wall).is_some() {
            return None;
        }
    }
    let wall = crossed?;
    // Only a single recess in otherwise convex planar stock. Extending
    // a re-entrant wall could change material on its other side.
    for f in b.faces() {
        tick()?;
        if f.id() != ball && !matches!(f.surface(), Surface::Plane(_)) {
            return None;
        }
    }
    for e in b.edges() {
        tick()?;
        if !e.fins().any(|f| f.face == ball)
            && scx_bodyq::convex_mid(b, e.id(), scx_num::math::EFF_ZERO_RAD).ok()?
                != scx_bodyq::Convexity::Convex
        {
            return None;
        }
    }
    Some(wall)
}

pub(super) fn carry(
    b: &Brep,
    ids: [FaceId; 2],
    v: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let [a, z] = ids;
    let pair = |cap, ball| {
        let face = b.face(ball)?;
        let Surface::Sphere(s) = face.surface() else {
            return None;
        };
        (matches!(b.face(cap)?.surface(), Surface::Plane(_))
            && face.shell(FaceSide::Front).region().is_solid() == (s.sense().sign() > 0.))
            .then_some((cap, ball))
    };
    let Some((cap, ball)) = pair(a, z).or_else(|| pair(z, a)) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    let Some(wall) = end::scan(cx, &mut budget, |tick| crossing(b, cap, ball, v, tick))? else {
        return Ok(None);
    };
    // Keep the old incidence for the translation, then section at
    // the original wall. The ordinary cap planner must prove that the
    // section clears the rest of the stock. No guessed tool depth.
    let moved = super::stage(
        cx,
        &mut budget,
        |cx| {
            scx_local::move_faces(b, &[cap, ball, wall], Motion::Translate(v), cx)
                .map_err(OffsetError::Local)
        },
        |m| Some(&m.report),
    )?;
    let invalid = || super::topology(&ids);
    let kept = moved.changes.faces.kept(wall);
    let [id] = kept.as_slice() else {
        return Err(invalid());
    };
    let target = b.face(wall).ok_or_else(invalid)?.surface();
    let with = [(*id, target.clone())];
    let cut = cx
        .metered(&mut budget, |cx| {
            end::recess(&moved.body, *id, Request::Supports(&with), Some(target), cx)
        })?
        .ok_or_else(invalid)?;
    let mut result = moved.then(super::own(cut));
    result.report = scx_brep::op::Report {
        work: budget.used(),
        ..result.report
    };
    Ok(Some(result))
}
