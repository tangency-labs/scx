// Written for solidcorex. Apache-2.0.
//! Translate a spherical recess and the plane containing its lip together.

use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface, Vec3, end};
use scx_brep::{EdgeShape, FaceSide};
use scx_num::vector3d::Point3;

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
    // A crossing no deeper than the lip's own recorded accuracy (more than
    // a zone on a body scaled up) is none: the section reads the arc past
    // the wall and the wall's plane as one there.
    let mut held = zone;
    for u in b.face(cap)?.uses() {
        tick()?;
        let e = u.edge();
        held = held.max(e.accuracy().map_or(0., |a| a.acc.length().mm()));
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
        // The roundoff of the heights read against the plane.
        let far = p.to_vec().length() + v.length();
        let held = held + 64. * f64::EPSILON * far;
        let mut high = f64::NEG_INFINITY;
        let mut low = f64::INFINITY;
        for &(curve, span) in &arcs {
            tick()?;
            let (a, z) = scx_curve::circle_gap::distance_range(curve, span, p, n)?;
            high = high.max(z);
            low = low.min(a);
        }
        if high < -held && high + by > held && low + by < -held && crossed.replace(wall).is_some() {
            return None;
        }
    }
    let wall = crossed?;
    // Only a single recess in otherwise convex planar stock. Extending
    // a re-entrant wall could change material on its other side.
    let Surface::Sphere(s) = b.face(ball)?.surface() else {
        return None;
    };
    let (mid, r) = (s.frame().origin() + v, s.radius().mm());
    let held = held + 64. * f64::EPSILON * (mid.to_vec().length() + r);
    // Walls the recess is open to before the move.
    let mut open = std::collections::BTreeSet::new();
    for u in b.face(ball)?.uses() {
        tick()?;
        open.extend(u.edge().fins().map(|f| f.face));
    }
    // The stock of the first stage: the top and the crossed wall have moved.
    let mut stage = Vec::new();
    for f in b.faces() {
        tick()?;
        if f.id() != ball {
            let (p, n) = crate::thin::outward_plane(f)?;
            let on = f.id() == cap || f.id() == wall;
            stage.push((f.id(), if on { p + v } else { p }, n));
        }
    }
    // The translation keeps every rim, so the ball has to open the same walls
    // before and after it. One it newly breaks through, or draws back from, is
    // the other routes' to build. Meeting a wall's plane is not enough: a ball
    // can meet it beside the face, above the moved top say.
    for &(f, ..) in &stage {
        if f == cap || f == wall {
            continue;
        }
        let was = open.contains(&f);
        let held = if was { held } else { -held };
        if opens(&stage, f, (mid, r), held, tick)? != was {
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

/// Whether the ball opens the face `id` of the convex stock with these
/// outward planes: the circle it cuts there reaches inside the face's own
/// polygon by more than `held`, or where that is negative comes that near.
/// The disc of the section is asked, not its arcs and corners: a section
/// wholly inside the face counts, wherever it stands on it.
fn opens(
    planes: &[(FaceId, Point3, Vec3)],
    id: FaceId,
    (mid, r): (Point3, f64),
    held: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    let &(_, p, n) = planes.iter().find(|f| f.0 == id)?;
    let high = (mid - p).dot(n);
    if high.abs() + held >= r {
        return Some(false);
    }
    let round = (r * r - high * high).sqrt();
    let foot = mid - n * high;
    // A square about the circle, cut by the other planes, holds all of the
    // face the circle can reach.
    let x = n.any_perp().as_vec();
    let y = n.cross(x);
    let mut ring: Vec<_> = [(-1., -1.), (1., -1.), (1., 1.), (-1., 1.)]
        .map(|(i, j)| foot + x * (2. * r * i) + y * (2. * r * j))
        .into();
    let mut inside = true;
    for &(other, p, m) in planes {
        tick()?;
        // The ball can part a wall into faces of one plane.
        if other == id || m.cross(n).length() <= 64. * f64::EPSILON {
            continue;
        }
        let depth = |q: Point3| (p - q).dot(m) - held.min(0.);
        inside &= depth(foot) > held;
        let mut kept = Vec::with_capacity(ring.len() + 1);
        for (&q, &next) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            tick()?;
            let (d, e) = (depth(q), depth(next));
            if d > 0. {
                kept.push(q);
            }
            if (d > 0.) != (e > 0.) {
                kept.push(q + (next - q) * (d / (d - e)));
            }
        }
        ring = kept;
        if ring.is_empty() {
            return Some(false);
        }
    }
    if inside {
        return Some(true);
    }
    for (&q, &next) in ring.iter().zip(ring.iter().cycle().skip(1)) {
        tick()?;
        if scx_num::line::distance_to_segment(foot, q, next) + held < round {
            return Some(true);
        }
    }
    Some(false)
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
            // A step of the move, which has its own word on the ends it passes.
            let how = scx_local::MoveOptions::from(cx.settings.walls_on)
                .past_end(scx_local::PastEnd::AsBefore);
            scx_local::move_faces_with(b, &[cap, ball, wall], Motion::Translate(v), how, cx)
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
